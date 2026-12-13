"""NEOCP update cycle for L01. Run every 10 minutes; the website only reads
the DB.

All astronomy, filtering and ordering happens here precisely so that page
loads do no computation and stay fast.

Network cost is kept down three ways: everything is computed for one
observatory, L01 (config.SITE), so each object's ephemeris is asked of MPC
once; objects rejected by the cheap NEOCP-level filters never trigger a
per-object request at all; and ephemerides are cached against a signature of
the object's NEOCP row so they are re-requested only when new observations
change the solution.

And MPC is asked politely, always. Every request goes through mpchttp.py:
one at a time, at least config.MPC_MIN_GAP_S apart. A cycle whose NEOCP list
says nothing new about any object (neocp.list_fingerprint) asks for nothing
else unless it is due on its own clock -- the hourly variant-orbit table, or
an ephemeris that has run out of night -- and still recomputes everything
local, so the board reflects the current time. Any sign of trouble (429, 5xx, a timeout) ends the cycle
at once and starts a backoff that lasts across cycles; see run_cycle() for
the exit codes the GitHub workflow reads.

Each cycle's freshly fetched, freshly parsed NEOCP list is also handed
straight to neocp_history.record_cycle() to build the longitudinal history
database (see that module) -- rather than neocp_history.py fetching an
identical copy of the same list again on its own separate schedule, this is
now the only place that list gets requested. Run neocp_history.py's own
--loop only as a standalone fallback, never alongside this one.
"""

import argparse
import json
import logging
import sys
import time

import config
import db
import ds42score
import ephemeris
import mpchttp
import neocp
import neocp_history
import output
import pipeline
import ranking
import skyframes


def setup_logging(verbose=False):
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.INFO,
        format="%(asctime)s %(levelname)-7s %(message)s",
        handlers=[logging.FileHandler(config.LOG_PATH),
                  logging.StreamHandler(sys.stdout)])


def cheap_reject(t, site=None):
    """Filters needing no network. Ordered cheapest first."""
    s = config.SITE if site is None else site
    out = []
    if t["score"] < s.min_score:
        out.append("LOW_SCORE")
    if t["arc_days"] < s.min_arc_days:
        out.append("SHORT_ARC")
    if t["not_seen_days"] > s.max_not_seen_days:
        out.append("NOT_SEEN")
    if t["desig"] in s.blacklist:
        out.append("BLACKLISTED")
    if s.neo_only and t.get("q") is not None and t.get("e") is not None:
        if not (t["q"] < s.neo_q_max or t["e"] > s.neo_e_min):
            out.append("NOT_NEO")
    return out


def needs_refetch(entry, target, now):
    """Whether this object's cached ephemeris has to be requested again.

    `entry` is (signature, payload) from the cache, or None.

    Two independent reasons, and missing either one produces a board that is
    confidently wrong:

    1. **The solution changed.** New astrometry moves the object, so the
       signature no longer matches. This is the usual case.

    2. **The window ran out.** MPC computes an ephemeris over a fixed span
       beginning when we ask, roughly a day. The signature says nothing about
       that span, so an object attracting no new observations is never
       re-requested and its cached ephemeris eventually stops covering
       tonight. usable_rows() then returns LAST night's window without
       complaint -- peak time, azimuth, exposure, the whole plan, a day stale.
       Measured on the live board: 15 of 38 observable targets, one of them 14
       hours past the end of its ephemeris, showing a position most of the sky
       away from the truth.

    Reason 2 is the shadow of an earlier fix. `not_seen_days` was removed from
    the signature because it advances with the wall clock and so invalidated
    every entry on every cycle -- correct, but it was also the only
    time-varying term, and taking it out left nothing watching the calendar.
    The answer is not to put it back but to ask the precise question: does this
    ephemeris still say anything about the rest of tonight?

    The backoff keeps an object that genuinely never rises again from being
    re-requested every cycle, since a fresh fetch would end in the past too.
    """
    if entry is None:
        return True
    signature, payload = entry
    if signature != ephemeris.signature(target):
        return True
    # Backfill entries cached before a field existed. A key being absent means
    # never fetched; present-but-null means MPC had nothing, which must not
    # trigger a refetch every cycle.
    if any(k not in payload for k in
           ("offsets", "obs_codes", "last_row_ts", "fetched_ts")):
        return True
    # A parser fix changes what the same page yields, and the signature cannot
    # see that -- it tracks the object's astrometry, not our bugs. The schema
    # version does, so a bump refetches everything once.
    if payload.get("cache_schema") != ephemeris.CACHE_SCHEMA:
        return True

    last = payload.get("last_row_ts")
    if last is None or last >= now:
        return False
    return now - (payload.get("fetched_ts") or 0) > \
        config.EPHEMERIS_REFETCH_BACKOFF_S


def _wrong_step(payload):
    step = payload.get("eph_step_s")
    return step is not None and step != config.MPC_STEP_S


def _missing_offsets(payload):
    return (payload.get("scatteredness") is None
            and bool(payload.get("offsets_url")) and bool(payload.get("lines"))
            and not payload.get("error"))


def needs_topup(entry, now):
    """Whether a cached entry wants one part of it asked for again, without
    the full refetch that new astrometry brings:

    - rows fetched at another step than config.MPC_STEP_S -- in practice
      during the days the board asked MPC for 10-minute rows, whose ten-hour
      reach often missed the night entirely (no eph_step_s means an older
      30-minute fetch, which is fine);
    - no offsets although MPC links them: the fetch came back empty, and the
      object would stay on the board with its scatter unknown, never judged
      TOO_SCATTERED.

    Each costs one request, and an entry is not asked again within
    EPHEMERIS_REFETCH_BACKOFF_S of the last try, so a page MPC keeps
    failing to serve is not requested every cycle.
    """
    if entry is None:
        return False
    payload = entry[1]
    if now - (payload.get("topup_tried_ts") or 0) < \
            config.EPHEMERIS_REFETCH_BACKOFF_S:
        return False
    return _wrong_step(payload) or _missing_offsets(payload)


def _topup(entry, desig, site, now):
    """Ask again for what needs_topup found missing; keep everything else."""
    sig, payload = entry
    payload = dict(payload, topup_tried_ts=now)
    if _wrong_step(payload):
        e = ephemeris.fetch(desig, site=site)
        if not e.error and e.rows:
            payload.update(lines=[r.line for r in e.rows], fetched_ts=now,
                           eph_step_s=config.MPC_STEP_S,
                           last_row_ts=max(r.ts for r in e.rows),
                           map_url=e.map_url or payload.get("map_url"),
                           offsets_url=e.offsets_url
                           or payload.get("offsets_url"))
    elif _missing_offsets(payload):
        pts = ephemeris.offsets(payload["offsets_url"])
        if pts:
            payload.update(offsets=pts, scatteredness=ephemeris.spread(pts))
    return sig, payload


def _score_new_objects(conn, cache):
    """Score, with ds42, every cached object that has astrometry and no score.

    One subprocess for the whole batch, never one per object: the model load
    is 1.5 s of the ~4.8 s it takes to score a full night.

    Entirely best effort. Wrapped so that nothing here -- a missing install, a
    broken model, a timeout -- can fail an update cycle whose actual job is
    telling an observer where to point a telescope.
    """
    if not ds42score.available():
        return
    try:
        with_records = {d: (payload.get("obs_records") or [])
                        for d, (_sig, payload) in cache.items()
                        if payload.get("obs_records")}
        todo = db.unscored_desigs(conn, list(with_records))
        if not todo:
            return
        batch = {d: with_records[d] for d in todo}
        scores = ds42score.score_records(batch)
        if not scores:
            return
        written = db.save_ds42_scores(conn, scores, ds42score.provenance())
        ok = sum(1 for s in scores.values() if s.get("status") == "ok")
        logging.info("ds42 scored %d new object(s), %d ok, %d stored",
                     len(scores), ok, written)
    except Exception:
        logging.exception("ds42 scoring step failed; continuing")


def _backfill_history_once(conn, hist_conn):
    """Bring objects ds42 has already scored into the history, once.

    ds42 began scoring before this history existed, and MPC's archive still
    lists outcomes going back weeks -- so those labels can be recovered
    instead of waited for. Guarded by a meta flag rather than a check for
    emptiness: the history legitimately becomes non-empty on the first normal
    cycle, and re-running the backfill every cycle would mean re-fetching the
    archive forever.
    """
    if hist_conn is None or db.get_meta(conn, "ds42_history_backfilled"):
        return
    try:
        scored = [r[0] for r in conn.execute("SELECT desig FROM ds42_scores")]
        if not scored:
            return
        inserted, resolved = neocp_history.backfill_from_scores(hist_conn,
                                                                scored)
        db.set_meta(conn, "ds42_history_backfilled", db.utcnow())
        logging.info("history backfill: %d object(s) added, %d resolved",
                     inserted, resolved)
    except mpchttp.MPCTrouble:
        raise
    except Exception:
        # Left unflagged so the next cycle retries -- this is a one-off whose
        # only cost is a single archive fetch.
        logging.exception("history backfill failed; will retry next cycle")


def run_update(conn, hist_conn=None, source=None, site=None):
    """One cycle: the work that is about the objects, then L01's half.

    The NEOCP list, its orbital parameters, the ds42 scores and the
    longitudinal history are properties of the objects themselves. The
    ephemeris is about the object as seen from L01 -- MPC computes it for one
    observatory code -- and so is the analysis that follows from it; that
    half is _run_site().

    `site` is config.SITE unless a test hands in a modified copy.

    Returns (shared timings, L01's result). A failure is raised, not
    swallowed: main() records it against L01 so /status shows it.
    """
    site = config.SITE if site is None else site
    shared = {}
    t0 = time.perf_counter()

    def mark(stage):
        nonlocal t0
        shared[stage] = round((time.perf_counter() - t0) * 1000, 1)
        t0 = time.perf_counter()

    raw = open(source).read() if source else neocp.fetch_neocp()
    base = neocp.parse_neocp(raw)
    if not base:
        raise RuntimeError("NEOCP returned no parseable targets")
    # The same objects, with the same astrometry, as the last complete cycle
    # saw? Then MPC is asked for nothing that depends on them. Not the same
    # bytes: MPC rewrites every line's position every few minutes (see
    # list_fingerprint). Recorded only once this cycle has gone all the way
    # through.
    fingerprint = neocp.list_fingerprint(base)
    quiet = fingerprint == db.get_meta(conn, "neocp_list_fingerprint")
    mark("fetch_list")

    # The same parsed list the analysis below uses -- not a `source` test
    # fixture, and only when the caller actually wants history recorded (see
    # main()'s --no-history) -- fed straight to neocp_history's own database
    # instead of it fetching an identical copy of this list itself. Nothing
    # can have left the board since a list of the same objects, so a quiet
    # cycle does not ask MPC's archive about outcomes.
    if hist_conn is not None and source is None:
        neocp_history.record_cycle(hist_conn, base, resolve=not quiet)
    mark("history")

    orbits = _orbits(conn, quiet)
    mark("fetch_orbits")
    classes = _classes(conn, quiet)
    mark("fetch_classes")

    for t in base:
        o = orbits.get(t["desig"]) or {}
        t["q"], t["e"], t["incl"] = o.get("q"), o.get("e"), o.get("incl")
        c = classes.get(t["desig"]) or {}
        for field in ("mpc_h", "mb_score", "tro_score", "neo_score",
                      "sky_unc_sqdeg"):
            t[field] = c.get(field)

    # One instant for the whole cycle, so every stage below answers the same
    # question rather than questions a few seconds apart.
    now = time.time()

    result, cache = _run_site(conn, site, base, orbits, now, quiet=quiet)

    t0 = time.perf_counter()
    _score_new_objects(conn, cache)
    # After scoring, so the first run already has this cycle's new scores to
    # backfill rather than leaving them for the next one.
    _backfill_history_once(conn, hist_conn)
    mark("ds42")

    db.set_meta(conn, "neocp_list_fingerprint", fingerprint)
    result["quiet"] = quiet
    shared["total"] = round(
        sum(shared.values()) + result["timings"]["total"], 1)
    return shared, result


def _orbits(conn, quiet):
    """neocp_info's orbital parameters (q, e, i) for everything on NEOCP.

    MPC fits these from each object's astrometry -- the same observations
    whose count and arc neocp.txt lists, and whose arrival puts an "Updated"
    note on the object's line there; a new or departed object changes the
    list too. So while the list's fingerprint is unchanged (see
    neocp.list_fingerprint) the table has nothing new to say, and the copy
    kept from the last fetch stands in for it. A failure is not fatal (the
    q/e filters go quiet), but MPC trouble is.
    """
    stored = db.get_meta(conn, "neocp_info_json")
    if quiet and stored is not None:
        return json.loads(stored)
    try:
        orbits = neocp.parse_neocp_info(neocp.fetch_neocp_info())
    except mpchttp.MPCTrouble:
        raise
    except Exception as e:
        logging.warning("neocp_info unavailable (%s); q/e filters inactive", e)
        return {}
    db.set_meta(conn, "neocp_info_json", json.dumps(orbits))
    return orbits


def _classes(conn, quiet):
    """MPC's own variant-orbit scores: the main-belt call the sky map
    colours by, and a median H better than neocp.txt's.

    MPC recomputes the table hourly, so while the list is unchanged it is
    asked for at most once an hour. Beta, and a plain HTML table, so its
    absence degrades the colours to "unknown" and changes nothing else.
    """
    stored = db.get_meta(conn, "neocp_classes_json")
    age = time.time() - float(db.get_meta(conn, "neocp_classes_ts", 0) or 0)
    if quiet and stored is not None and age < config.NEOCP_CLASSES_MAX_AGE_S:
        return json.loads(stored)
    try:
        classes = neocp.parse_neocp_classes(neocp.fetch_neocp_classes())
    except mpchttp.MPCTrouble:
        raise
    except Exception as e:
        logging.warning("neocp class table unavailable (%s); distance "
                        "colours will read unknown", e)
        return {}
    db.set_meta(conn, "neocp_classes_json", json.dumps(classes))
    db.set_meta(conn, "neocp_classes_ts", time.time())
    return classes


def _build_skyframes(conn, ordered, site, night):
    """Precompute and store tonight's replay frames.

    The span is the observable night the board itself draws -- the same
    min(window_start_ts) to max(window_end_ts) over observable rows that
    app.night_strip() computes for the "Tonight" strip and that the replay
    slider's stops come from. Deriving it here again from `ordered` rather
    than reading it back keeps the updater from depending on the web app.

    Returns False when there is nothing to build: no observable target has a
    window yet, which is the ordinary state of a fresh database or an
    afternoon. The stale row from the last night that did have one is cleared
    rather than left, so nothing can serve yesterday's frames as tonight's.
    """
    obs = [t for t in ordered if t.get("observable")]
    spans = [t for t in obs
             if t.get("window_start_ts") and t.get("window_end_ts")]
    if not spans:
        with conn:
            conn.execute("DELETE FROM skyframe_cache WHERE site_id=?",
                         (site.id,))
        return False
    # Every observable target, not only the ones that set the span. The web
    # filters the map by `observable` alone, so a target with no window would
    # otherwise be visible and uncovered -- which correctly disables the fast
    # path for the whole night rather than losing one marker, but disables it
    # for no reason.
    tracks = {d: ephemeris.track(lines) for d, lines in db.load_tracks(
        conn, [t["desig"] for t in obs], site).items()}
    blob = skyframes.build(obs, tracks,
                           min(t["window_start_ts"] for t in spans),
                           max(t["window_end_ts"] for t in spans), site)
    db.save_skyframes(conn, night, blob, site)
    return True


def _fetch_object(t, site, now, gap_fill=True):
    """Everything asked of MPC about one object, one request at a time:
    its ephemeris, then the uncertainty offsets, its astrometry and the
    gap-fill ephemeris. Returns (signature, payload) for the cache.

    `gap_fill` False leaves the last out and marks it due, for a later
    cycle to catch up on (see _run_site); so does an ephemeris that failed,
    since the same request without the altitude floor would fail too.
    """
    e = ephemeris.fetch(t["desig"], site=site)
    # Every refetch reads the astrometry again: L01's own observations are
    # how an object leaves the board, so this must never lag the list.
    # One fetch serves both: the spread feeds the filter cascade, the
    # points let the detail page draw the uncertainty map itself.
    pts = ephemeris.offsets(e.offsets_url)
    # One fetch of the astrometry serves the already-observed check, the
    # discovering observatory, and -- since the records were being parsed
    # and thrown away anyway -- the records themselves, which are what
    # ds42 scores and the only copy we will ever have of them.
    obs = ephemeris.observations(e.observations_url, site=site) or {}
    payload = {
        "lines": [r.line for r in e.rows],
        "gap_fill_lines": None,
        # When this was fetched, and how far forward it reaches. Together
        # these are what let is_stale() notice an ephemeris that has run
        # out of night without waiting for new astrometry to arrive.
        "fetched_ts": now,
        "eph_step_s": config.MPC_STEP_S,
        "last_row_ts": max((r.ts for r in e.rows), default=None),
        "cache_schema": ephemeris.CACHE_SCHEMA,
        "offsets_url": e.offsets_url,
        "map_url": e.map_url,
        "observations_url": e.observations_url,
        "offsets": pts,
        "scatteredness": ephemeris.spread(pts),
        "observed_from_site": obs.get("observed_from_site"),
        "discovery_code": obs.get("discovery_code"),
        "obs_codes": obs.get("codes"),
        # The raw 80-column astrometry. Kept because it is unrecoverable
        # once MPC drops the object from NEOCP, and because it is ds42's
        # input. ~0.8 KB per object, ~62 KB a night. See ds42.md.
        "obs_records": obs.get("records"),
        "error": e.error,
    }
    if gap_fill and not e.error:
        # No altitude floor, scoped only to filling holes in the altitude
        # plot -- see fetch_gap_fill's own docstring for why this is safe
        # to loosen here without touching the normal fetch above.
        payload["gap_fill_lines"] = [
            r.line for r in ephemeris.fetch_gap_fill(t["desig"], site=site).rows]
    elif not e.error:
        payload["gap_fill_due"] = True
    return ephemeris.signature(t), payload


def _run_site(conn, site, base, orbits, now, quiet=False):
    """L01's half of a cycle: ephemerides, analysis, ranking, the plan file
    and the board. Returns (result, the ephemeris cache).

    Works on its OWN copy of the target dicts: analyze() annotates them in
    place with altitudes, windows, exposures and discard reasons, every one
    of which is a statement about L01's sky rather than about the object, and
    the caller's list stays the plain NEOCP parse.
    """
    timings = {}
    t0 = time.perf_counter()

    def mark(stage):
        nonlocal t0
        timings[stage] = round((time.perf_counter() - t0) * 1000, 1)
        t0 = time.perf_counter()

    targets = [dict(t) for t in base]

    # Archive the outgoing night the moment the night label rolls over,
    # before anything below overwrites it. targets/ephemeris_cache still hold
    # last cycle's (i.e. the night that just ended) state at this point --
    # this cycle's replace_targets/prune_cache haven't run yet, and after they
    # do there is no other record of where a resolved-and-removed object
    # actually was.
    outgoing_night = db.get_meta(conn, "night", site=site)
    incoming_night = pipeline.night_label(time.time(), site)
    if outgoing_night and outgoing_night != incoming_night:
        try:
            db.archive_night(conn, outgoing_night, site)
        except Exception:
            # Logged and swallowed: a failed archive costs a night of replay,
            # and taking the updater down over it would cost the board. But it
            # is silent by the same token, so the first real rollover after
            # this ships is worth watching in the log rather than assuming.
            logging.exception("failed to archive night %s for %s",
                              outgoing_night, site.obscode)
    # Billed as its own stage rather than folded into fetch_list: archiving
    # serialises every observable target's whole track, and hiding that inside
    # a network timing is how a slow one becomes impossible to spot.
    mark("archive")

    for t in targets:
        t["cheap_reject"] = cheap_reject(t, site)

    cache = db.load_cache(conn, site)
    # Nothing cached at all: a new deployment, or the published copy after
    # GitHub evicted its cache. Every candidate is due, so this cycle asks
    # for no gap-fill ephemerides at all (they only patch holes in a target
    # page's altitude plot -- about a quarter of a cold start's requests).
    cold = not cache
    candidates = [t for t in targets if not t["cheap_reject"]]

    stale = [t for t in candidates if needs_refetch(cache.get(t["desig"]), t, now)]
    # Gap-fills are capped per cycle, so a burst of refetches never asks for
    # everything at once: the first few refetched objects get theirs now,
    # the rest are marked due and caught up a few at a time later -- only
    # in a cycle whose list changed, so a quiet cycle stays one request.
    budget = 0 if cold else config.GAP_FILL_BACKLOG_PER_CYCLE
    stale_desigs = {t["desig"] for t in stale}
    backlog = [] if quiet else [
        t["desig"] for t in candidates
        if t["desig"] not in stale_desigs and t["desig"] in cache
        and cache[t["desig"]][1].get("gap_fill_due")
    ][:max(0, budget - len(stale))]

    # Strictly one request at a time, with mpchttp's pause between them.
    # Each object is kept the moment it is complete, so a cycle stopped by
    # MPC trouble -- or killed -- never has to ask for it again.
    def keep(desig, entry):
        db.save_cache(conn, {desig: entry}, site)
        cache[desig] = entry

    # Objects not reached within the budget stay due, and the next cycle
    # starts with them -- quiet or not, since they have no current entry.
    deadline = mpchttp.clock() + config.MPC_FETCH_BUDGET_S
    deferred = 0
    for i, t in enumerate(stale):
        if mpchttp.clock() >= deadline:
            deferred = len(stale) - i
            backlog = []
            logging.warning("fetch budget of %d s spent: %d of %d objects "
                            "left for the next cycle",
                            config.MPC_FETCH_BUDGET_S, deferred, len(stale))
            break
        keep(t["desig"], _fetch_object(t, site, now, gap_fill=i < budget))
    # Repairs of entries fetched at another step, a few per cycle.
    if not deferred:
        due = [t["desig"] for t in candidates
               if t["desig"] not in stale_desigs
               and needs_topup(cache.get(t["desig"]), now)]
        for d in due[:config.EPHEMERIS_TOPUP_PER_CYCLE]:
            if mpchttp.clock() >= deadline:
                break
            keep(d, _topup(cache[d], d, site, now))
    mark("fetch_ephemerides")
    for d in backlog:
        sig, payload = cache[d]
        rows = ephemeris.fetch_gap_fill(d, site=site).rows
        payload = dict(payload, gap_fill_lines=[r.line for r in rows])
        payload.pop("gap_fill_due", None)
        keep(d, (sig, payload))
    mark("fetch_aux")

    for t in targets:
        if t["cheap_reject"]:
            t.update(discard_reasons=t["cheap_reject"], observable=False,
                     max_alt=None, max_alt_ts=None, max_alt_az=None,
                     mask_flags=[], exposure_min=None, live_row_is_now=False,
                     frames=None, frame_sec=None, frame_motion=None,
                     window_minutes=0.0, eph_rows_total=0, eph_rows_usable=0,
                     eph_error=None, eph_report={}, map_url=None,
                     offsets_url=None, scatteredness=None,
                     observed_from_site=None, max_alt_row=None,
                     nearest_row=None, interp_row=None, mpc_flag=None,
                     discovery_code=None, obs_codes=None)
            continue

        entry = cache.get(t["desig"])
        payload = entry[1] if entry else {}
        eph = ephemeris.from_lines(
            t["desig"], payload.get("lines", []), payload.get("offsets_url"),
            payload.get("map_url"), payload.get("observations_url"))
        eph.error = payload.get("error")
        sc = payload.get("scatteredness")
        t["scatteredness"] = tuple(sc) if sc else None
        t["observed_from_site"] = payload.get("observed_from_site")
        t["discovery_code"] = payload.get("discovery_code")
        t["obs_codes"] = payload.get("obs_codes")
        pipeline.analyze(t, eph, orbits.get(t["desig"]), now=now, site=site)
    mark("analyze")

    pipeline.crosscheck_all(targets, now + site.interpolate_ahead_s, site)
    mark("crosscheck")

    ranking.rank(targets, site)
    ordered = ranking.sort_targets(targets, site=site)
    for t in ordered:
        t["max_alt_utc"] = (time.strftime("%Y-%m-%d %H:%M",
                                          time.gmtime(t["max_alt_ts"]))
                            if t.get("max_alt_ts") else None)
        row = t.get("interp_row") or t.get("nearest_row")
        t["cur_alt"] = row.alt if row else None
        t["cur_az"] = row.az if row else None
        t["cur_motion"] = row.motion if row else None
        t["cur_moon_dist"] = row.moon_dist if row else None
        t["cur_sun_alt"] = row.sun_alt if row else None
        t["cur_vmag"] = row.vmag if row else None
        t["cur_ts"] = row.ts if row else None
        t["plan_block"] = output.plan_entry(t) if t.get("observable") else None
    mark("rank")

    night = pipeline.night_label(now, site)
    plan_path = None
    if config.WRITE_NIGHTLY_PLAN:
        plan_path = output.write_plan(ordered, night)
    mark("plan")

    n = db.replace_targets(conn, ordered, site)
    db.prune_cache(conn, [t["desig"] for t in targets], site)
    mark("database")

    # Tonight's replay frames, so the slider and the play button can animate
    # without a request per frame -- see skyframes.py. Here rather than in
    # Flask because the moon is the expensive part and page loads do no
    # astronomy; and after replace_targets, so the frames are built from the
    # same queue the board is about to serve.
    #
    # Swallowed on failure, deliberately. A missing payload costs smoothness
    # and nothing else: /skyframes.json answers "unavailable" and the board
    # falls back to rendering each frame on demand, exactly as it did before
    # this existed. Taking the update cycle down over a cache would be the
    # wrong trade.
    try:
        _build_skyframes(conn, ordered, site, night)
    except Exception:
        logging.exception("failed to precompute replay frames for %s",
                          site.obscode)
    mark("skyframes")

    n_obs = sum(1 for t in ordered if t["observable"])
    mismatches = sum(1 for t in ordered
                     if t.get("crosscheck") and not t["crosscheck"].get("ok"))
    timings["total"] = round(sum(timings.values()), 1)

    db.set_meta(conn, "last_update_utc", db.utcnow(), site=site)
    db.set_meta(conn, "last_update_count", n, site=site)
    db.set_meta(conn, "last_update_observable", n_obs, site=site)
    db.set_meta(conn, "last_update_timings", json.dumps(timings), site=site)
    db.set_meta(conn, "last_update_ok", "1", site=site)
    # A clean cycle ends whatever trouble the last one reported; left in
    # place, the board kept showing a long-over MPC timeout beside "ok".
    db.clear_meta(conn, "last_error", site=site)
    db.set_meta(conn, "night", night, site=site)
    db.set_meta(conn, "crosscheck_mismatches", mismatches, site=site)
    if plan_path:
        db.set_meta(conn, "plan_path", plan_path, site=site)

    return ({"site": site, "timings": timings, "n": n, "n_obs": n_obs,
             "n_fetched": len(stale) - deferred, "n_deferred": deferred,
             "n_gap_fill": len(backlog),
             "cold": cold, "mismatches": mismatches}, cache)


# --- The cycle as a process, and what its exit code means -------------------
#
#   0   EXIT_OK           a clean cycle; the database is the board.
#   75  EXIT_MPC_TROUBLE  MPC answered 429 or 5xx, or did not answer, and the
#                         cycle stopped -- or a backoff from an earlier such
#                         cycle is still running and no request was made at
#                         all. The database is consistent (every write is a
#                         transaction) and carries the backoff, so it must be
#                         kept; the board in it is not this cycle's.
#   anything else         a crash. Nothing about the database is promised.
#
# The GitHub workflow keeps (caches) the data after 0 and 75, publishes only
# after 0, and after anything else keeps neither.
EXIT_OK = 0
EXIT_MPC_TROUBLE = 75     # EX_TEMPFAIL


def backoff_left(conn, now=None):
    """Seconds until MPC may be asked anything again; 0 if it may now."""
    now = time.time() if now is None else now
    until = float(db.get_meta(conn, "mpc_backoff_until", 0) or 0)
    return max(0.0, until - now)


def record_trouble(conn, trouble, now=None):
    """Start, or lengthen, the backoff after MPC trouble. Returns its end.

    30 minutes the first time, doubling while the trouble repeats, up to 4
    hours; longer if MPC's own Retry-After asks for longer.
    """
    now = time.time() if now is None else now
    prev = float(db.get_meta(conn, "mpc_backoff_s", 0) or 0)
    length = (min(config.MPC_BACKOFF_MAX_S, prev * 2) if prev
              else config.MPC_BACKOFF_START_S)
    until = now + max(length, trouble.retry_after_s or 0)
    db.set_meta(conn, "mpc_backoff_s", length)
    db.set_meta(conn, "mpc_backoff_until", until)
    return until


def clear_backoff(conn):
    """A clean cycle: the next trouble starts the backoff from 30 minutes."""
    if db.get_meta(conn, "mpc_backoff_s") not in (None, "0"):
        db.set_meta(conn, "mpc_backoff_s", 0)
        db.set_meta(conn, "mpc_backoff_until", 0)


def _utc(ts):
    return time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime(ts))


def run_cycle(conn, hist_conn=None, source=None, now=None):
    """One cycle as main() and the workflow see it. Returns the exit code.

    Inside a backoff it makes no request at all. MPC trouble stops the cycle
    where it happened -- no retry -- and starts or lengthens the backoff.
    Any other failure is raised for main() to record.
    """
    now = time.time() if now is None else now
    left = backoff_left(conn, now)
    if left > 0 and source is None:
        logging.warning(
            "MPC backoff: no request to MPC until %s (%.0f min from now) "
            "after earlier trouble; this cycle makes none and publishes "
            "nothing", _utc(now + left), left / 60)
        return EXIT_MPC_TROUBLE

    mpchttp.reset()
    try:
        shared, r = run_update(conn, hist_conn, source)
        if mpchttp.trouble():
            # Caught and swallowed somewhere it should not have been; the
            # helper refused every request after it, so treat it the same.
            raise mpchttp.MPCTrouble(mpchttp.trouble())
    except mpchttp.MPCTrouble as e:
        until = record_trouble(conn, e, now)
        db.set_meta(conn, "last_update_ok", "0", site=config.SITE)
        db.set_meta(conn, "last_error",
                    f"MPC trouble ({e.reason}); no request until "
                    f"{_utc(until)}", site=config.SITE)
        logging.error(
            "MPC trouble after %d request(s): %s. Cycle stopped, no retry; "
            "no request to MPC until %s (%.0f min)", mpchttp.requests_made,
            e.reason, _utc(until), (until - now) / 60)
        return EXIT_MPC_TROUBLE
    clear_backoff(conn)

    t = r["timings"]
    logging.info(
        "%s: %d targets, %d observable, %d ephemerides fetched (%d left "
        "for the next cycle), %d gap-fills caught up, %d crosscheck "
        "mismatches, %.1f s "
        "(list %.0f, history %.0f, orbits %.0f, archive %.0f, "
        "eph %.0f, aux %.0f, analyze %.0f, xcheck %.0f, rank %.0f, "
        "plan %.0f, db %.0f, ds42 %.0f ms)",
        r["site"].obscode, r["n"], r["n_obs"], r["n_fetched"],
        r["n_deferred"], r["n_gap_fill"], r["mismatches"],
        shared["total"] / 1000,
        shared["fetch_list"], shared["history"],
        shared["fetch_orbits"], t["archive"], t["fetch_ephemerides"],
        t["fetch_aux"], t["analyze"], t["crosscheck"], t["rank"],
        t["plan"], t["database"], shared["ds42"])
    logging.info("MPC requests this cycle: %d (%s)", mpchttp.requests_made,
                 "cold start" if r["cold"] else
                 "NEOCP list unchanged" if r["quiet"] else
                 "NEOCP list changed")
    return EXIT_OK


def main():
    ap = argparse.ArgumentParser(description="Update the NEOCP target database")
    ap.add_argument("--source", help="read NEOCP text from a local file")
    ap.add_argument("--loop", action="store_true",
                    help=f"run forever, every {config.UPDATE_INTERVAL_S}s")
    ap.add_argument("--no-history", action="store_true",
                    help="don't also record this cycle's list into "
                         "neocp_history.py's database")
    ap.add_argument("-v", "--verbose", action="store_true")
    args = ap.parse_args()

    setup_logging(args.verbose)
    conn = db.connect()
    db.init(conn)
    hist_conn = None if args.no_history else neocp_history.ensure_db()

    while True:
        try:
            code = run_cycle(conn, hist_conn, args.source)
        except Exception as e:
            # Recorded against L01's last cycle, which is what /status and
            # the board's "Last update" read.
            logging.exception("update failed: %s", e)
            db.set_meta(conn, "last_update_ok", "0", site=config.SITE)
            db.set_meta(conn, "last_error", str(e), site=config.SITE)
            code = 1

        if not args.loop:
            return code
        time.sleep(config.UPDATE_INTERVAL_S)


if __name__ == "__main__":
    sys.exit(main())
