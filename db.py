"""SQLite storage. Everything the website shows is read from here.

  targets          rewritten wholesale by the updater every cycle
  ephemeris_cache  raw MPC responses keyed by a signature of the object's
                   NEOCP row, so an ephemeris is re-requested only when new
                   observations actually change the solution
  ds42_scores      written once per object, never updated
  night_archive    one row per finished night, for the replay
  skyframe_cache   tonight's precomputed replay frames
  meta             how the last cycle went

The website only reads. Nothing a visitor does is stored: there are no
accounts and no per-visitor state.

Some data is about the object and some is about the object *as seen from
L01*. The latter -- targets, ephemeris_cache, night_archive, skyframe_cache
and most of meta -- carries a site_id column, always config.SITE.id (1). The
column dates from when the board served several observatories and is kept
rather than migrated away; every function that touches one of those tables
takes a `site`, and passing none means config.SITE.

Databases created before accounts and observatory switching were removed
still hold users, observer_state, sites, site_members and site_settings
tables. Nothing creates, reads or drops them any more; they are left exactly
as they were.
"""

import gzip
import json
import os
import sqlite3
from datetime import datetime, timezone

import config

SCHEMA = """
CREATE TABLE IF NOT EXISTS targets (
    -- An object's altitude, window, exposure and discard reasons are all
    -- statements about L01's sky, not about the object. site_id is always 1.
    site_id              INTEGER NOT NULL DEFAULT 1,
    desig                TEXT NOT NULL,
    score                INTEGER,
    ra_deg               REAL,
    dec_deg              REAL,
    vmag                 REAL,
    hmag                 REAL,
    nobs                 INTEGER,
    arc_days             REAL,
    not_seen_days        REAL,
    update_note          TEXT,
    is_new               INTEGER,
    note_flag            TEXT,
    mpc_flag             TEXT,
    discovery_code       TEXT,
    obs_codes            TEXT,

    q                    REAL,
    e                    REAL,
    incl                 REAL,

    -- MPC's own variant-orbit scores, from the hourly table at
    -- NEOCP_CLASSES_URL. mb_score is what decides the map's dark blue, so
    -- the main-belt call is MPC's rather than an a/e cut of ours. mpc_h is a
    -- median over the variant orbits and is the better H for the distance
    -- calculation: it disagrees with neocp.txt's hmag by about half a
    -- magnitude, which is a quarter of the distance.
    mpc_h                REAL,
    mb_score             REAL,
    tro_score            REAL,
    neo_score            REAL,
    sky_unc_sqdeg        REAL,

    max_alt              REAL,
    max_alt_ts           REAL,
    max_alt_utc          TEXT,
    max_alt_az           REAL,
    mask_flags           TEXT,
    exposure_min         REAL,
    frames               INTEGER,
    frame_sec            INTEGER,
    frame_motion         REAL,
    window_minutes       REAL,
    window_start_ts      REAL,
    window_end_ts        REAL,

    cur_alt              REAL,
    cur_az               REAL,
    cur_motion           REAL,
    cur_moon_dist        REAL,
    cur_sun_alt          REAL,
    cur_vmag             REAL,
    cur_ts               REAL,
    live_row_is_now      INTEGER,

    scat_ra              INTEGER,
    scat_dec             INTEGER,
    scattered_warn       INTEGER,
    observed_from_site   INTEGER,

    eph_rows_total       INTEGER,
    eph_rows_usable      INTEGER,
    eph_error            TEXT,
    eph_report           TEXT,
    map_url              TEXT,
    offsets_url          TEXT,

    score_total          REAL,
    score_digest2        REAL,
    score_arc            REAL,
    score_magnitude      REAL,

    observable           INTEGER,
    discard_reasons      TEXT,
    crosscheck           TEXT,
    plan_block           TEXT,

    first_seen_utc       TEXT,
    last_updated_utc     TEXT,

    PRIMARY KEY (site_id, desig)
);

-- MPC generates an ephemeris for one observatory code, L01's. Measured at
-- ~1.1 fetches per cycle.
CREATE TABLE IF NOT EXISTS ephemeris_cache (
    site_id     INTEGER NOT NULL DEFAULT 1,
    desig       TEXT NOT NULL,
    signature   TEXT,
    fetched_utc TEXT,
    payload     TEXT,
    PRIMARY KEY (site_id, desig)
);

-- ds42 scores. Deliberately its OWN table rather than a column on targets or
-- a key in the ephemeris cache, because both of those are destroyed on a
-- schedule: targets is rewritten every cycle, and prune_cache drops an
-- object the moment it leaves NEOCP. A score stored in either would vanish
-- exactly when it became interesting -- which is after the object resolves
-- and we can finally ask whether ds42 was right.
--
-- Written once per object and never updated. p_neo is a function of the
-- discovery tracklet, and ds42 truncates to the first two hours of the first
-- night, so it does not move as follow-up accumulates: across two banked
-- nights, all 60 objects present on both scored identically. Re-scoring
-- would spend the model load to arrive at the same number. See ds42.md.
--
-- The provenance columns are not decoration. A p_neo means nothing without
-- the code revision, the model hash and the configuration that produced it,
-- and deploy/DS42.md explains why the revision has to be resolved at scoring
-- time rather than read from ds42.__version__.
CREATE TABLE IF NOT EXISTS ds42_scores (
    desig           TEXT PRIMARY KEY,
    scored_utc      TEXT NOT NULL,
    p_neo           REAL,
    log_lr          REAL,
    status          TEXT,
    n_obs           INTEGER,
    arc_h           REAL,
    obscode         TEXT,
    vmag            REAL,
    ds42_rev        TEXT,
    ds42_dirty      INTEGER,
    model_sha256    TEXT,
    config_json     TEXT
);

-- "Which night is it", "did the last cycle work", "where is the plan file"
-- are answers about L01's last cycle and sit on its site_id, 1. A handful of
-- keys are about the deployment (whether the one-off ds42 history backfill
-- has run), and those sit on site_id 0.
CREATE TABLE IF NOT EXISTS meta (
    site_id INTEGER NOT NULL DEFAULT 0,
    key     TEXT NOT NULL,
    value   TEXT,
    PRIMARY KEY (site_id, key)
);

-- One row per night, written once at rollover (see archive_night). Ephemeris
-- tracks are the only thing that would otherwise be lost: prune_cache drops
-- an object's cache entry once it rolls off NEOCP, and unlike targets there
-- is no other record of where it actually was.
CREATE TABLE IF NOT EXISTS night_archive (
    site_id      INTEGER NOT NULL DEFAULT 1,
    night        TEXT NOT NULL,
    archived_utc TEXT,
    start_ts     REAL,
    end_ts       REAL,
    payload      TEXT,
    PRIMARY KEY (site_id, night)
);

-- Tonight's replay frames, precomputed by the updater -- see skyframes.py.
-- One row, replaced wholesale every cycle, and the only table here that is
-- pure cache: every byte of it is regenerable from targets and
-- ephemeris_cache, so unlike night_archive it is never migrated, never
-- archived, and safe to be missing. With no row the board simply falls back
-- to server-rendered frames, which is what it did before this existed.
--
-- The payload is gzipped JSON in a BLOB rather than TEXT: a busy night at
-- two-minute steps is a few hundred kilobytes of very repetitive numbers,
-- and compressing it keeps a table that is rewritten every ten minutes
-- from dominating the database file.
CREATE TABLE IF NOT EXISTS skyframe_cache (
    site_id   INTEGER NOT NULL PRIMARY KEY,
    night     TEXT NOT NULL,
    built_utc TEXT NOT NULL,
    start_ts  REAL,
    end_ts    REAL,
    step_s    REAL,
    payload   BLOB NOT NULL
);

CREATE INDEX IF NOT EXISTS idx_targets_seq
    ON targets(site_id, observable DESC, max_alt_ts ASC);
"""

_COLS = [
    "site_id",
    "desig", "score", "ra_deg", "dec_deg", "vmag", "hmag", "nobs", "arc_days",
    "not_seen_days", "update_note", "is_new", "note_flag", "mpc_flag",
    "discovery_code", "obs_codes",
    "q", "e", "incl",
    "mpc_h", "mb_score", "tro_score", "neo_score", "sky_unc_sqdeg",
    "max_alt", "max_alt_ts", "max_alt_utc", "max_alt_az", "mask_flags",
    "exposure_min", "frames", "frame_sec", "frame_motion", "window_minutes",
    "window_start_ts", "window_end_ts",
    "cur_alt", "cur_az", "cur_motion", "cur_moon_dist", "cur_sun_alt",
    "cur_vmag", "cur_ts", "live_row_is_now",
    "scat_ra", "scat_dec", "scattered_warn", "observed_from_site",
    "eph_rows_total", "eph_rows_usable", "eph_error", "eph_report",
    "map_url", "offsets_url",
    "score_total", "score_digest2", "score_arc", "score_magnitude",
    "observable", "discard_reasons", "crosscheck", "plan_block",
    "first_seen_utc", "last_updated_utc",
]


# The per-site tables that hold state nothing can regenerate, so a database
# written before site_id existed has them rebuilt to gain it rather than
# dropped. `targets` is absent on purpose: the updater rewrites it every
# cycle, so it is dropped and rebuilt instead.
_PER_SITE_TABLES = ("ephemeris_cache", "night_archive", "meta")

# meta keys that describe L01's last cycle rather than the deployment.
# Anything not listed here stays global, on site_id 0 -- which is
# the right answer for the one-off flags, and the safe answer for a key added
# later and forgotten about, since a global key read per-site would simply
# come back empty rather than come back wrong.
_SITE_META_KEYS = (
    "night", "last_update_utc", "last_update_count", "last_update_observable",
    "last_update_timings", "last_update_ok", "last_error",
    "crosscheck_mismatches", "plan_path",
)


def _site(site):
    """The site to work on. None means config.SITE, L01."""
    return config.SITE if site is None else site


def utcnow():
    return datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S")


def connect(path=None):
    path = path or config.DB_PATH
    os.makedirs(os.path.dirname(path), exist_ok=True)
    conn = sqlite3.connect(path, timeout=15)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA journal_mode=WAL")  # website reads while updater writes
    conn.execute("PRAGMA synchronous=NORMAL")
    return conn


def init(conn):
    # Drop a stale `targets` BEFORE running the schema. The schema indexes
    # columns an older table does not have, so creating it first fails
    # outright and the migration never gets a chance to run. `targets` is
    # rewritten every cycle so dropping it costs nothing; ephemeris_cache and
    # night_archive are never dropped -- they hold state the updater cannot
    # regenerate.
    #
    # Tables this code no longer uses (users, observer_state, sites,
    # site_members, site_settings, from when the board had accounts and an
    # observatory switcher) are neither created nor touched.
    have = {r[1] for r in conn.execute("PRAGMA table_info(targets)")}
    if have and have != set(_COLS):
        conn.execute("DROP INDEX IF EXISTS idx_targets_seq")
        conn.execute("DROP TABLE targets")

    # Gaining site_id changes each of these tables' PRIMARY KEY, which SQLite
    # cannot do with ALTER, so they are renamed aside, recreated from SCHEMA
    # below, and copied back. Done here rather than after executescript
    # because CREATE TABLE IF NOT EXISTS is a no-op against the old table and
    # would leave it, unchanged and unnoticed, forever.
    pending = _tables_predating_site_id(conn)
    for table in pending:
        conn.execute(f"ALTER TABLE {table} RENAME TO {table}_pre_site")

    conn.executescript(SCHEMA)
    _adopt_pre_site_rows(conn, pending)
    conn.commit()


def _tables_predating_site_id(conn):
    """Per-site tables that exist but were written before site_id did."""
    out = []
    for table in _PER_SITE_TABLES:
        cols = {r[1] for r in conn.execute(f"PRAGMA table_info({table})")}
        if cols and "site_id" not in cols:
            out.append(table)
    return out


def _adopt_pre_site_rows(conn, pending):
    """Copy the renamed tables' rows into the new ones, as L01's.

    Every row that existed before site_id is L01's, so they all take its id.

    This cannot lose anything: it is a pure column addition, one old row to
    exactly one new row. The count is checked rather than assumed, and only
    then is the old table dropped -- the whole point of these tables is that
    nothing can fetch them back.
    """
    site_id = config.SITE.id
    for table in pending:
        old = f"{table}_pre_site"
        cols = sorted(r[1] for r in conn.execute(f"PRAGMA table_info({old})"))
        names = ",".join(cols)
        if table == "meta":
            # meta is the one table whose rows do not all belong to a site:
            # the per-cycle keys are L01's, everything else describes the
            # deployment itself.
            marks = ",".join("?" * len(_SITE_META_KEYS))
            conn.execute(
                f"INSERT INTO meta ({names}, site_id) SELECT {names}, "
                f"CASE WHEN key IN ({marks}) THEN ? ELSE 0 END FROM {old}",
                (*_SITE_META_KEYS, site_id))
        else:
            conn.execute(f"INSERT INTO {table} ({names}, site_id) "
                         f"SELECT {names}, ? FROM {old}", (site_id,))
        before = conn.execute(f"SELECT count(*) FROM {old}").fetchone()[0]
        after = conn.execute(f"SELECT count(*) FROM {table}").fetchone()[0]
        if before != after:
            raise RuntimeError(
                f"site_id migration of {table} would lose rows: "
                f"{before} before, {after} after -- refusing to drop {old}")
        conn.execute(f"DROP TABLE {old}")


# --- ephemeris cache -------------------------------------------------------

def load_cache(conn, site=None):
    return {r["desig"]: (r["signature"], json.loads(r["payload"]))
            for r in conn.execute(
                "SELECT desig, signature, payload FROM ephemeris_cache "
                "WHERE site_id=?", (_site(site).id,))}


def load_offsets(conn, desig, site=None):
    """Uncertainty-map points for one object, or None if not cached."""
    row = conn.execute(
        "SELECT payload FROM ephemeris_cache WHERE site_id=? AND desig=?",
        (_site(site).id, desig)).fetchone()
    if not row:
        return None
    pts = json.loads(row["payload"]).get("offsets")
    return [tuple(p) for p in pts] if pts else None


def load_tracks(conn, desigs, site=None):
    """Cached ephemeris lines for several objects, as {desig: [line, ...]}.

    Feeds the sky map, which is redrawn on each page load so its positions
    are current rather than up to a cycle stale. Reading raw lines back out of
    the cache costs no network and no astronomy.
    """
    want = list(desigs)
    if not want:
        return {}
    out = {}
    marks = ",".join("?" * len(want))
    for r in conn.execute(
            f"SELECT desig, payload FROM ephemeris_cache "
            f"WHERE site_id=? AND desig IN ({marks})",
            (_site(site).id, *want)):
        lines = json.loads(r["payload"]).get("lines")
        if lines:
            out[r["desig"]] = lines
    return out


def load_gap_fill_lines(conn, desig, site=None):
    """The same object's ephemeris with no altitude floor, cached
    specifically to patch holes the normal (oalt=20) fetch leaves in the
    altitude plot. See ephemeris.fetch_gap_fill and update_neocp.py's
    _fetch_object.
    None if this object was never stale since that fetch was added, or the
    fetch itself failed."""
    row = conn.execute(
        "SELECT payload FROM ephemeris_cache WHERE site_id=? AND desig=?",
        (_site(site).id, desig)).fetchone()
    if not row:
        return None
    return json.loads(row["payload"]).get("gap_fill_lines") or None


def archive_night(conn, night, site=None):
    """Snapshot a just-ended night into night_archive, once.

    Called from the update loop at the moment it notices the night label has
    rolled over -- at that instant targets and ephemeris_cache still hold the
    OUTGOING night's last-known state, because this cycle's
    replace_targets/prune_cache have not run yet. One cycle later that state
    is gone: targets is rewritten wholesale, and any object that has since
    resolved and left NEOCP is pruned from the cache with no other record of
    where it actually was. This is the only chance to keep it.

    Returns False (nothing to archive, or already archived) or True.
    """
    s = _site(site)
    rows = conn.execute("""
        SELECT desig, score, vmag, window_start_ts, window_end_ts
        FROM targets
        WHERE site_id = ?
          AND observable = 1
          AND window_start_ts IS NOT NULL AND window_end_ts IS NOT NULL
        ORDER BY desig
    """, (s.id,)).fetchall()
    if not rows:
        return False

    tracks = load_tracks(conn, [r["desig"] for r in rows], s)
    start = min(r["window_start_ts"] for r in rows)
    end = max(r["window_end_ts"] for r in rows)

    payload = {
        "targets": [
            {"desig": r["desig"], "score": r["score"], "vmag": r["vmag"],
             "lines": tracks.get(r["desig"], [])}
            for r in rows
        ],
    }

    with conn:
        cur = conn.execute(
            "INSERT OR IGNORE INTO night_archive "
            "(site_id, night, archived_utc, start_ts, end_ts, payload) "
            "VALUES (?,?,?,?,?,?)",
            (s.id, night, utcnow(), start, end, json.dumps(payload)))
    return cur.rowcount > 0


def save_skyframes(conn, night, blob, site=None):
    """Replace this site's precomputed replay frames. See skyframes.py.

    Replace rather than accumulate: the payload describes tonight, and a
    night that has ended is replayed from night_archive by the server-rendered
    path instead. Keeping old ones would grow the database for nothing.
    """
    with conn:
        conn.execute(
            "INSERT INTO skyframe_cache "
            "(site_id, night, built_utc, start_ts, end_ts, step_s, payload) "
            "VALUES (?,?,?,?,?,?,?) ON CONFLICT(site_id) DO UPDATE SET "
            "night=excluded.night, built_utc=excluded.built_utc, "
            "start_ts=excluded.start_ts, end_ts=excluded.end_ts, "
            "step_s=excluded.step_s, payload=excluded.payload",
            (_site(site).id, night, utcnow(),
             blob["grid"][0] if blob["grid"] else None,
             blob["grid"][-1] if blob["grid"] else None,
             blob["step"], gzip.compress(
                 json.dumps(blob, separators=(",", ":")).encode(), 6)))


def load_skyframes(conn, site=None):
    """This site's precomputed replay frames, or None.

    None is a normal answer, not an error: a fresh database, a night the
    updater has not reached yet, or a cycle whose precompute failed. Every
    caller has to be able to fall back to rendering frames on demand.
    """
    row = conn.execute(
        "SELECT night, built_utc, step_s, payload FROM skyframe_cache "
        "WHERE site_id=?", (_site(site).id,)).fetchone()
    if not row:
        return None
    blob = json.loads(gzip.decompress(row["payload"]))
    blob["night"] = row["night"]
    blob["built_utc"] = row["built_utc"]
    return blob


def load_archived_night(conn, night, site=None):
    """A previously archived night's targets/tracks/bounds, or None."""
    row = conn.execute(
        "SELECT start_ts, end_ts, payload FROM night_archive "
        "WHERE site_id=? AND night=?",
        (_site(site).id, night)).fetchone()
    if not row:
        return None
    d = json.loads(row["payload"])
    d["start_ts"] = row["start_ts"]
    d["end_ts"] = row["end_ts"]
    return d


def list_archived_nights(conn, site=None):
    """Archived nights, most recent first, as [{night, start_ts, end_ts}, ...]."""
    return [dict(r) for r in conn.execute(
        "SELECT night, start_ts, end_ts FROM night_archive "
        "WHERE site_id=? ORDER BY night DESC", (_site(site).id,))]


def save_cache(conn, entries, site=None):
    """entries: {desig: (signature, payload dict)}"""
    now = utcnow()
    site_id = _site(site).id
    with conn:
        conn.executemany(
            "INSERT INTO ephemeris_cache "
            "(site_id,desig,signature,fetched_utc,payload) "
            "VALUES (?,?,?,?,?) ON CONFLICT(site_id,desig) DO UPDATE SET "
            "signature=excluded.signature, fetched_utc=excluded.fetched_utc, "
            "payload=excluded.payload",
            [(site_id, d, sig, now, json.dumps(p))
             for d, (sig, p) in entries.items()])


def prune_cache(conn, keep_desigs, site=None):
    """Drop cached ephemerides for objects no longer on NEOCP."""
    site_id = _site(site).id
    keep = set(keep_desigs)
    have = [r["desig"] for r in conn.execute(
        "SELECT desig FROM ephemeris_cache WHERE site_id=?", (site_id,))]
    gone = [(site_id, d) for d in have if d not in keep]
    if gone:
        with conn:
            conn.executemany(
                "DELETE FROM ephemeris_cache WHERE site_id=? AND desig=?", gone)
    return len(gone)


# --- targets ---------------------------------------------------------------

def replace_targets(conn, rows, site=None):
    """Rewrite the targets, keeping each object's first_seen_utc."""
    now = utcnow()
    site_id = _site(site).id
    first_seen = {r["desig"]: r["first_seen_utc"]
                  for r in conn.execute(
                      "SELECT desig, first_seen_utc FROM targets "
                      "WHERE site_id=?", (site_id,))}

    payload = []
    for r in rows:
        d = dict(r)
        d["site_id"] = site_id
        sc = d.get("scatteredness")
        d["scat_ra"] = sc[0] if sc else None
        d["scat_dec"] = sc[1] if sc else None
        d["scattered_warn"] = int(bool(d.get("scattered_warn")))
        obs_site = d.get("observed_from_site")
        d["observed_from_site"] = None if obs_site is None else int(bool(obs_site))
        d["discard_reasons"] = json.dumps(d.get("discard_reasons") or [])
        d["mask_flags"] = json.dumps(d.get("mask_flags") or [])
        d["eph_report"] = json.dumps(d.get("eph_report") or {})
        d["obs_codes"] = json.dumps(d["obs_codes"]) if d.get("obs_codes") else None
        d["crosscheck"] = json.dumps(d.get("crosscheck")) if d.get("crosscheck") else None
        d["observable"] = int(bool(d.get("observable")))
        d["live_row_is_now"] = int(bool(d.get("live_row_is_now")))
        d["is_new"] = int(bool(d.get("is_new")))
        d["first_seen_utc"] = first_seen.get(d["desig"], now)
        d["last_updated_utc"] = now
        payload.append(tuple(d.get(c) for c in _COLS))

    placeholders = ",".join("?" * len(_COLS))
    with conn:
        conn.execute("DELETE FROM targets WHERE site_id=?", (site_id,))
        conn.executemany(
            f"INSERT INTO targets ({','.join(_COLS)}) VALUES ({placeholders})",
            payload)
    return len(payload)


def load_targets(conn, include_discarded=True, site=None):
    """Every target, with its ds42 score attached. The same for every
    visitor: nothing about the board depends on who is reading it."""
    sql = """
        SELECT t.*,
               -- ds42's posterior, and the status that says what kind of
               -- number it is. Both, always: p_neo alone cannot distinguish
               -- a computed 1.0 from a policy-assigned one, and NULL from
               -- "not scored yet" from "scored, undefined".
               d.p_neo                      AS p_neo,
               d.status                     AS ds42_status,
               d.n_obs                      AS ds42_n_obs
        FROM targets t
        -- ds42 joins on desig alone, deliberately: a score is a property of
        -- the discovery tracklet, not of where it is seen from.
        LEFT JOIN ds42_scores d ON d.desig = t.desig
        WHERE t.site_id = ?
    """
    rows = []
    for r in conn.execute(sql, (_site(site).id,)):
        d = dict(r)
        d["discard_reasons"] = json.loads(d["discard_reasons"] or "[]")
        d["mask_flags"] = json.loads(d["mask_flags"] or "[]")
        d["eph_report"] = json.loads(d["eph_report"] or "{}")
        d["obs_codes"] = json.loads(d["obs_codes"]) if d["obs_codes"] else None
        d["crosscheck"] = json.loads(d["crosscheck"]) if d["crosscheck"] else None
        d["scatteredness"] = ((d["scat_ra"], d["scat_dec"])
                              if d["scat_ra"] is not None else None)
        rows.append(d)

    if not include_discarded:
        rows = [r for r in rows if r["observable"]]
    return rows


# --- ds42 scores ------------------------------------------------------------

def unscored_desigs(conn, desigs):
    """Which of these have no ds42 score yet.

    The filter that makes scoring one-shot. Everything already in the table
    is skipped, so a cycle only ever pays for objects it has not seen.
    """
    want = [d for d in desigs if d]
    if not want:
        return []
    have = set()
    # Chunked: SQLite's variable limit is 999 by default and NEOCP has run to
    # several hundred objects.
    for i in range(0, len(want), 500):
        chunk = want[i:i + 500]
        marks = ",".join("?" * len(chunk))
        have.update(r[0] for r in conn.execute(
            f"SELECT desig FROM ds42_scores WHERE desig IN ({marks})", chunk))
    return [d for d in want if d not in have]


def save_ds42_scores(conn, scores, prov):
    """Insert scores that are not already there. Never overwrites.

    INSERT OR IGNORE rather than REPLACE: a score already stored was produced
    by a known revision and model, and silently replacing it with one from a
    different revision would make the table's provenance columns a lie.
    """
    if not scores:
        return 0
    cfg = json.dumps(prov.get("config") or {}, sort_keys=True)
    rows = [(d, utcnow(), s.get("p_neo"), s.get("log_lr"), s.get("status"),
             s.get("n_obs"), s.get("arc_h"), s.get("obscode"), s.get("vmag"),
             prov.get("ds42_rev"), 1 if prov.get("ds42_dirty") else 0,
             prov.get("model_sha256"), cfg)
            for d, s in sorted(scores.items())]
    with conn:
        cur = conn.executemany(
            "INSERT OR IGNORE INTO ds42_scores (desig, scored_utc, p_neo, "
            "log_lr, status, n_obs, arc_h, obscode, vmag, ds42_rev, "
            "ds42_dirty, model_sha256, config_json) "
            "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)", rows)
    return cur.rowcount


def load_ds42_scores(conn, desigs=None):
    """{desig: row dict}, for the whole table or a subset."""
    if desigs is None:
        rows = conn.execute("SELECT * FROM ds42_scores").fetchall()
    else:
        want = [d for d in desigs if d]
        if not want:
            return {}
        rows = []
        for i in range(0, len(want), 500):
            chunk = want[i:i + 500]
            marks = ",".join("?" * len(chunk))
            rows.extend(conn.execute(
                f"SELECT * FROM ds42_scores WHERE desig IN ({marks})", chunk))
    return {r["desig"]: dict(r) for r in rows}


def count_ds42_scores(conn):
    return conn.execute("SELECT count(*) FROM ds42_scores").fetchone()[0]


def set_meta(conn, key, value, site=None):
    """Record a key. `site` None means the deployment rather than L01's last
    cycle -- unlike every other function here, which defaults to L01."""
    site_id = 0 if site is None else site.id
    with conn:
        conn.execute(
            "INSERT INTO meta (site_id,key,value) VALUES (?,?,?) "
            "ON CONFLICT(site_id,key) DO UPDATE SET value=excluded.value",
            (site_id, key, str(value)))


def clear_meta(conn, key, site=None):
    """Forget a key; `site` as in set_meta."""
    site_id = 0 if site is None else site.id
    with conn:
        conn.execute("DELETE FROM meta WHERE site_id=? AND key=?",
                     (site_id, key))


def get_meta(conn, key, default=None, site=None):
    """Read a key. `site` None means the deployment rather than L01; see
    set_meta."""
    site_id = 0 if site is None else site.id
    row = conn.execute("SELECT value FROM meta WHERE site_id=? AND key=?",
                       (site_id, key)).fetchone()
    return row["value"] if row else default
