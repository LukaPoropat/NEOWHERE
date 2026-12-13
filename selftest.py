"""Verification checks for the parsers and the astronomy.

Two of these guard against mistakes that would otherwise be invisible:

  test_analytic_matches_astropy  -- the 24h window scan uses a fast analytic
      alt/az path while instantaneous values use astropy's full transform.
      If they diverge, observing windows are silently wrong.

  test_ephemeris_azimuth_convention -- MPC reports azimuth from south, not
      north. Getting this wrong rotates every target 180 degrees through the
      dome mask, so blocked northern sky reads as open southern sky.

Run: python3 selftest.py
"""

import dataclasses
import importlib
import json
import os
import re
import sqlite3
import sys
import time

import numpy as np
import astropy.units as u
from astropy.time import Time
from astropy.coordinates import SkyCoord, AltAz, TETE, get_body

import config
import db
import ephemeris
import neocp
import observability
import output
import pipeline
import ranking
import moonplot
import neodistance
import skymap
import update_neocp

FAILURES = []

# A real ephemeris row, taken verbatim from the MPC CGI.
SAMPLE_EPH = ("2026 09 10 2000   02 30 34.7 +36 47 19 118.3  16.4   391.9  "
              "047.2  240  +23   -26    0.00  115  -28   Map/Offsets   !!")


def check(name, condition, detail=""):
    if condition:
        print(f"  PASS  {name}")
    else:
        print(f"  FAIL  {name}  {detail}")
        FAILURES.append(name)


def test_site():
    loc = observability.earth_location()
    check("site latitude ~45.2909 N", abs(loc.lat.deg - 45.2909) < 0.001,
          f"got {loc.lat.deg:.4f}")
    check("site longitude ~13.7493 E", abs(loc.lon.deg - 13.74930) < 0.001,
          f"got {loc.lon.deg:.5f}")
    check("site height ~381 m", abs(loc.height.to(u.m).value - 381) < 15,
          f"got {loc.height.to(u.m).value:.0f}")


def test_horizon_mask():
    for az, expected in [(0, np.inf), (10, np.inf), (350, np.inf), (45, 20.0),
                         (90, 20.0), (180, 20.0), (225, 30.0), (270, 40.0),
                         (315, 40.0)]:
        got = float(observability.min_altitude_for_azimuth(az))
        ok = (np.isinf(got) and np.isinf(expected)) or got == expected
        check(f"mask az={az:3.0f} -> {expected}", ok, f"got {got}")


def test_analytic_matches_astropy():
    loc = observability.earth_location()
    t = Time("2026-09-08 22:48:00")
    lst = t.sidereal_time("apparent", longitude=loc.lon).deg
    rng = np.random.default_rng(0)
    ras, decs = rng.uniform(0, 360, 40), rng.uniform(-30, 80, 40)

    coords = SkyCoord(ra=ras * u.deg, dec=decs * u.deg)
    aa = coords.transform_to(AltAz(obstime=t, location=loc))
    app = coords.transform_to(TETE(obstime=t))
    ha = ((lst - app.ra.deg + 180.0) % 360.0) - 180.0
    alt_a, az_a = observability._altaz_from_hour_angle(ha, app.dec.deg, loc.lat.deg)

    d_alt = np.abs(alt_a - aa.alt.deg).max()
    high = aa.alt.deg < 88
    d_az = np.abs(((az_a - aa.az.deg + 180) % 360) - 180)[high].max()
    check("analytic vs astropy altitude within 0.5 deg", d_alt < 0.5,
          f"max diff {d_alt:.3f}")
    check("analytic vs astropy azimuth within 0.5 deg", d_az < 0.5,
          f"max diff {d_az:.3f}")


def test_neocp_list_parse():
    line = ("TR0006  100 2026 09 04.9  21.8863 -14.6396 17.3 "
            "Added Sept. 8.89 UT              3   0.01 18.5  3.975")
    rows = neocp.parse_neocp(line)
    check("parses one NEOCP line", len(rows) == 1)
    if rows:
        r = rows[0]
        check("designation", r["desig"] == "TR0006", r["desig"])
        check("digest2 score", r["score"] == 100, r["score"])
        check("RA -> degrees", abs(r["ra_deg"] - 328.2945) < 1e-6, r["ra_deg"])
        check("V magnitude", r["vmag"] == 17.3, r["vmag"])
        check("not-seen days", r["not_seen_days"] == 3.975, r["not_seen_days"])


def test_neocp_info_column_collision():
    """e and a run together when a is large; both carry three decimals.

    The legacy planner splits on whitespace and requires 13 fields, so it
    silently drops exactly these rows -- the most extreme orbits on the page.
    """
    normal = "6J93321    23.5  19 -40 18.9 119  0.14  0.5  11.2 0.316   1.093  12/12  0.27"
    merged = "A11GrOJ    10.1   1 -32 19.7 142  0.03  1.7 126.0 0.9982411.744   4/4   0.37"

    a = neocp.parse_neocp_info(normal)
    check("normal row parses", "6J93321" in a)
    if a:
        v = a["6J93321"]
        check("  e", abs(v["e"] - 0.316) < 1e-9, v["e"])
        check("  a", abs(v["a"] - 1.093) < 1e-9, v["a"])
        check("  q = a(1-e)", abs(v["q"] - 1.093 * (1 - 0.316)) < 1e-9, v["q"])

    b = neocp.parse_neocp_info(merged)
    check("collided row still parses", "A11GrOJ" in b,
          "this is the row the legacy parser drops")
    if b:
        v = b["A11GrOJ"]
        check("  e recovered as 0.998", abs(v["e"] - 0.998) < 1e-9, v["e"])
        check("  a recovered as 2411.744", abs(v["a"] - 2411.744) < 1e-9, v["a"])

    check("naive whitespace split would have dropped it",
          len(merged.split()) != 13, f"{len(merged.split())} fields")


def test_ephemeris_row():
    r = ephemeris.Row(SAMPLE_EPH)
    check("altitude", r.alt == 23.0, r.alt)
    check("sun altitude", r.sun_alt == -26.0, r.sun_alt)
    check("motion", r.motion == 391.9, r.motion)
    check("V magnitude", r.vmag == 16.4, r.vmag)
    check("moon distance", r.moon_dist == 115.0, r.moon_dist)
    check("elongation", r.elong == 118.3, r.elong)
    check("MPC flag captured", r.flag == "!!", r.flag)
    check("RA -> degrees", abs(r.ra_deg - (2 + 30 / 60 + 34.7 / 3600) * 15) < 1e-6,
          r.ra_deg)
    check("Dec -> degrees", abs(r.dec_deg - (36 + 47 / 60 + 19 / 3600)) < 1e-6,
          r.dec_deg)


def test_ephemeris_azimuth_convention():
    """MPC measures azimuth from south; we store compass bearings."""
    r = ephemeris.Row(SAMPLE_EPH)
    check("raw MPC azimuth preserved", r.az_mpc == 240.0, r.az_mpc)
    check("converted to compass bearing", r.az == 60.0, r.az)
    check("plan file writes MPC's convention back out",
          " 240 " in output.ephemeris_line(r).replace("  ", " "),
          output.ephemeris_line(r))


def test_exposure_rule():
    """minutes = 10 + (V - 18) * 5, floored."""
    for vmag, expected in [(18.0, 10.0), (20.0, 20.0), (21.6, 28.0), (19.0, 15.0)]:
        r = ephemeris.Row(SAMPLE_EPH)
        r.vmag = vmag
        got = r.exposure_minutes()
        check(f"V={vmag} -> {expected} min", abs(got - expected) < 1e-9, got)
    r = ephemeris.Row(SAMPLE_EPH)
    r.vmag = 12.5  # would be -17.5 minutes unclamped
    check("bright target clamped to the floor, not negative",
          r.exposure_minutes() == config.SITE.exposure_floor_min,
          r.exposure_minutes())


def test_night_bounds():
    """A night runs 11:00 UT to 11:00 UT, so evening and the small hours of
    the next morning belong to the same night."""
    evening = calendar_utc("2026-09-10 22:00")
    after_midnight = calendar_utc("2026-09-11 02:00")
    morning = calendar_utc("2026-09-11 12:00")

    check("evening and after-midnight share a night",
          pipeline.night_label(evening) == pipeline.night_label(after_midnight),
          f"{pipeline.night_label(evening)} vs {pipeline.night_label(after_midnight)}")
    check("night is labelled by its evening date",
          pipeline.night_label(evening) == "2026-09-10",
          pipeline.night_label(evening))
    check("after the 11:00 rollover a new night starts",
          pipeline.night_label(morning) == "2026-09-11",
          pipeline.night_label(morning))


def calendar_utc(s):
    import calendar as _c
    import datetime as _dt
    return _c.timegm(_dt.datetime.strptime(s, "%Y-%m-%d %H:%M").timetuple())


def test_chronological_sort():
    rows = [
        dict(desig="late", observable=True, max_alt_ts=300, score_total=9.0),
        dict(desig="early", observable=True, max_alt_ts=100, score_total=1.0),
        dict(desig="down", observable=False, max_alt_ts=50, score_total=9.9),
    ]
    order = [r["desig"] for r in ranking.sort_targets(rows, "chronological")]
    check("earliest peak first, unobservable last",
          order == ["early", "late", "down"], order)
    order = [r["desig"] for r in ranking.sort_targets(rows, "score")]
    check("score mode ranks by value instead",
          order == ["late", "early", "down"], order)


def test_upcoming_cards_look_forward():
    """The 'up next' cards must not advertise a peak that already happened.

    Sorting by peak time is right for the night's plan, but midway through
    the night the earliest-peaking targets have long since peaked.
    """
    import app
    now = time.time()
    rows = [
        dict(desig="peaked_early", observable=True, max_alt_ts=now - 4 * 3600),
        dict(desig="peaked_recently", observable=True, max_alt_ts=now - 600),
        dict(desig="soon", observable=True, max_alt_ts=now + 1800),
        dict(desig="later", observable=True, max_alt_ts=now + 7200),
        dict(desig="not_up", observable=False, max_alt_ts=now + 60),
    ]
    picked = [r["desig"] for r in app.pick_upcoming(rows, n=3)]
    check("still-to-peak targets come first",
          picked[:2] == ["soon", "later"], picked)
    check("unobservable target never appears in the cards",
          "not_up" not in picked, picked)
    check("past-peak targets are flagged, not silently shown as upcoming",
          all(r.get("past_peak") for r in rows if r["max_alt_ts"] < now
              and r["desig"] in picked) or "peaked_early" not in picked[:2],
          picked)

    # Late in the night nothing is still to peak; the cards should fall back
    # rather than go empty.
    late = [dict(desig="a", observable=True, max_alt_ts=now - 3600),
            dict(desig="b", observable=True, max_alt_ts=now - 1800)]
    got = app.pick_upcoming(late, n=3)
    check("falls back to past-peak targets when none remain ahead",
          len(got) == 2 and all(r.get("past_peak") for r in got),
          [r["desig"] for r in got])


def test_cache_signature_ignores_the_clock():
    """The ephemeris cache key must not move on its own.

    not_seen_days is the age of the last observation, so it advances with the
    wall clock. Including it invalidated every cached ephemeris on every
    cycle -- the cache silently did nothing and updates took 80 s instead of
    2, which looked fine from outside for two days.
    """
    base = dict(nobs=4, arc_days=0.04, not_seen_days=0.081)
    later = dict(nobs=4, arc_days=0.04, not_seen_days=0.084)   # only time passed
    check("signature is stable as not_seen_days ticks up",
          ephemeris.signature(base) == ephemeris.signature(later),
          f"{ephemeris.signature(base)} vs {ephemeris.signature(later)}")

    more_obs = dict(nobs=5, arc_days=0.04, not_seen_days=0.081)
    check("signature changes when new observations arrive",
          ephemeris.signature(base) != ephemeris.signature(more_obs))
    longer_arc = dict(nobs=4, arc_days=0.09, not_seen_days=0.081)
    check("signature changes when the arc extends",
          ephemeris.signature(base) != ephemeris.signature(longer_arc))


def test_plan_file_survives_dawn():
    """An empty plan must not overwrite a night's record.

    Nothing is observable after dawn, but the night label does not roll over
    until 11:00 UT, so every cycle in between rewrites that night's file.
    """
    import tempfile

    with tempfile.TemporaryDirectory() as d:
        full = [dict(desig="T1", observable=True, score=90, nobs=5,
                     arc_days=0.5, not_seen_days=0.1, vmag=20.0,
                     exposure_min=20.0, q=0.9, e=0.6, sun_elong_deg=120.0,
                     scatteredness=(4, 5), map_url=None, max_alt_row=None,
                     nearest_row=None, interp_row=None)]
        p = output.write_plan(full, "2026-09-11", d)
        size_with_content = os.path.getsize(p)
        check("a plan with targets is written", size_with_content > len(output.HEADER))

        # Dawn: same night label, nothing observable any more.
        output.write_plan([dict(desig="T1", observable=False)], "2026-09-11", d)
        check("an empty plan does not wipe the night's record",
              os.path.getsize(p) == size_with_content,
              f"{os.path.getsize(p)} vs {size_with_content}")

        # A genuinely empty night should still produce a file.
        p2 = output.write_plan([dict(desig="X", observable=False)], "2026-09-12", d)
        check("a night with no targets still writes a file",
              os.path.exists(p2))


def test_mpc_markers():
    """! / !! are fast-motion markers from the ephemeris; S / B are warnings
    from the NEOCP Note column. Neither may change the running order."""
    flagged = ("A11GMT0  98 2026 09 13.2  22.9499 -12.2595 18.4 "
               "Updated Sept. 13.51 UT     S     8   0.30 28.1  0.164")
    plain = ("P12pZCB  91 2026 09 13.5   1.8368  -9.6186 20.7 "
             "Updated Sept. 13.64 UT           4   0.04 20.2  0.095")

    a = neocp.parse_neocp(flagged)[0]
    b = neocp.parse_neocp(plain)[0]
    check("S flag extracted from the note column", a["note_flag"] == "S", a["note_flag"])
    check("no flag when the note column is empty", b["note_flag"] is None, b["note_flag"])
    check("the flag does not corrupt nobs", (a["nobs"], b["nobs"]) == (8, 4),
          (a["nobs"], b["nobs"]))
    check("arc still parsed correctly alongside a flag",
          abs(a["arc_days"] - 0.30) < 1e-9, a["arc_days"])

    # Object-level badge is the strongest marker over observable rows.
    def row(flag):
        r = ephemeris.Row(SAMPLE_EPH)
        r.flag = flag
        return r
    for rows, expected in ([[row(""), row("")], None],
                           [[row(""), row("!")], "!"],
                           [[row("!"), row("!!")], "!!"]):
        got = ("!!" if any(x.flag == "!!" for x in rows)
               else "!" if any(x.flag == "!" for x in rows) else None)
        check(f"rows {[x.flag for x in rows]} -> badge {expected!r}", got == expected, got)

    # Explicitly pinned: markers are informational until Luka has seen them.
    now = time.time()
    rows = [dict(desig="flagged_late", observable=True, max_alt_ts=now + 7200,
                 mpc_flag="!!", score_total=1.0),
            dict(desig="plain_early", observable=True, max_alt_ts=now + 600,
                 mpc_flag=None, score_total=1.0)]
    order = [r["desig"] for r in ranking.sort_targets(rows, "chronological")]
    check("a !! marker does not jump the chronological queue",
          order == ["plain_early", "flagged_late"], order)


def test_observatory_identification():
    """Real observatory codes out of the astrometry, and readable names for
    them from the vendored tables. No Find_Orb execution involved."""
    import observatories as O

    def rec(code, discovery=False):
        line = list(" " * 80)
        line[5:12] = "P22pP3n"
        line[12] = "*" if discovery else " "
        line[77:80] = code
        return "".join(line)

    text = "\n".join([rec("F51", discovery=True), rec("F51"), rec("F51"),
                      rec("474"), rec("474"), "short line, ignored"])
    got = ephemeris.parse_observations(text, "L01")
    check("counts records per observatory",
          got["codes"] == {"F51": 3, "474": 2}, got["codes"])
    check("finds the discovery site from the column-13 asterisk",
          got["discovery_code"] == "F51", got["discovery_code"])
    check("our own site is correctly absent",
          got["observed_from_site"] is False)

    # The records themselves, kept for ds42 -- see ds42.md. The parse already
    # walks every line to count codes, so this costs nothing to return, and
    # it is the only copy that will exist: MPC stops serving an object's
    # astrometry once it leaves NEOCP.
    check("the records come back with the summary",
          len(got["records"]) == 5, got.get("records"))
    check("the short line is excluded, as it is from the counts",
          all(len(r) >= 80 for r in got["records"]))
    check("records keep their fixed-width columns",
          all(r[77:80].strip() in ("F51", "474") for r in got["records"]),
          [r[77:80] for r in got["records"]])
    check("the discovery asterisk survives in column 13",
          sum(1 for r in got["records"] if r[12] == "*") == 1)
    check("records are in the order MPC gave them",
          [r[77:80].strip() for r in got["records"]]
          == ["F51", "F51", "F51", "474", "474"])
    check("our own site is detected when present",
          ephemeris.parse_observations(text + "\n" + rec("L01"),
                                       "L01")["observed_from_site"] is True)
    check("no asterisk falls back to the earliest record",
          ephemeris.parse_observations(rec("703"), "L01")["discovery_code"] == "703")
    check("empty astrometry yields nothing rather than a blank record",
          ephemeris.parse_observations("", "L01") is None)

    sites, details = O.count()
    check("vendored details parsed", details > 400, details)

    # ObsCodes has two layouts: parallax fields run together on some lines and
    # are space-padded on others. A regex tuned to the first silently dropped
    # 1418 of 2361 lines, and went unnoticed because the codes being tested
    # happened to use that form. Assert almost every line parses.
    raw = sum(1 for line in open(
        os.path.join(os.path.dirname(os.path.abspath(O.__file__)),
                     "mpcdata", "ObsCodes.htm"), encoding="utf-8",
        errors="replace") if re.match(r"^[A-Z0-9]{3}[ \d]", line))
    check("nearly every ObsCodes line parses",
          sites >= raw * 0.98, f"{sites} parsed of {raw} code lines")

    check("compressed-layout code resolves (F51)",
          "Pan-STARRS" in (O.site_name("F51") or ""), O.site_name("F51"))
    check("space-padded-layout code resolves (L51)",
          "Nauchnyi" in (O.site_name("L51") or ""), O.site_name("L51"))
    check("L01 resolves to Visnjan",
          "Visnjan" in (O.site_name("L01") or ""), O.site_name("L01"))
    check("L01 observers include Korlevic",
          "Korlevic" in (O.lookup("L01")["observers"] or ""),
          O.lookup("L01")["observers"])
    check("an automated survey has a telescope but no observers",
          O.lookup("G96")["telescope"] and not O.lookup("G96")["observers"],
          O.lookup("G96"))
    check("an unknown code degrades to nulls, not an exception",
          O.lookup("ZZZ")["name"] is None)

    check("the designation-prefix survey guess is gone",
          "survey" not in neocp.parse_neocp(
              "TR0006  100 2026 09 04.9  21.8863 -14.6396 17.3 "
              "Added Sept. 8.89 UT              3   0.01 18.5  3.975")[0])


def test_uncertainty_plot():
    """Coverage maths, and the scale decision that keeps the plot readable."""
    import uncertainty as U

    check("offsets parse out of the MPC page format",
          [(int(a), int(b)) for a, b in ephemeris._OFFSET_RE.findall(
              "      +0      +0      Ephemeris #    1\n"
              "      -4      +3      Ephemeris #    2\n")] == [(0, 0), (-4, 3)])

    tight = [(3, -2), (0, 0), (-5, 4), (10, -9)]
    check("a cloud inside the field is fully covered",
          U.coverage(tight, 2600) == 1.0, U.coverage(tight, 2600))
    check("extent is the half-width in each axis",
          U.extent(tight) == (10, 9), U.extent(tight))

    # Half these points sit outside a 2600" field.
    wide = [(0, 0), (5000, 0), (-5000, 0), (100, 100)]
    check("a cloud larger than the field is partly covered",
          abs(U.coverage(wide, 2600) - 0.5) < 1e-9, U.coverage(wide, 2600))

    check("spread matches MPC's scatteredness definition",
          ephemeris.spread(wide) == (10000, 100), ephemeris.spread(wide))

    # The field is drawn only when it would be visible beside the cloud.
    check("field box omitted when it dwarfs the cloud",
          "field 2600" not in U.render_svg(tight, 2600))
    check("field box drawn when the cloud overflows it",
          "field 2600" in U.render_svg(wide, 2600))

    svg = U.render_svg(tight, 2600)
    check("one circle per distinct position, plus the nominal marker",
          svg.count("<circle") == len(set(tight)) + 1, svg.count("<circle"))
    check("svg is well formed", svg.startswith("<svg") and svg.endswith("</svg>"))

    # MPC rounds offsets to whole arcseconds, so a small cloud collapses onto
    # a few grid points. Drawing one dot per variant stacks them invisibly and
    # looks far sparser than MPC's own picture.
    stacked = [(0, 0)] * 600 + [(0, 1)] * 300 + [(1, 0)] * 100
    check("duplicate positions collapse to one dot each",
          U.distinct(stacked) == 3, U.distinct(stacked))
    s2 = U.render_svg(stacked, 2600)
    check("1000 stacked variants draw 3 dots, not 1000",
          s2.count("<circle") == 4, s2.count("<circle"))

    radii = sorted(float(m) for m in re.findall(r'<circle[^>]*r="([\d.]+)"', s2)
                   if float(m) < 6.5)
    check("the busiest position is drawn largest",
          radii[-1] > radii[0], radii)
    check("each dot carries its share as a tooltip",
          s2.count("<title>") == 3, s2.count("<title>"))

    check("no points yields no plot rather than an empty frame",
          U.render_svg([]) is None and U.coverage([]) is None)


def test_env_prefix_fallback():
    """NEOWHERE_X wins; the old WHICHNEO_X still works; neither gives the
    default."""
    keys = ("NEOWHERE_ZZ_TEST", "WHICHNEO_ZZ_TEST")
    prev = {k: os.environ.pop(k, None) for k in keys}
    try:
        check("neither set gives the default",
              config.env("ZZ_TEST", "dflt") == "dflt"
              and config.env("ZZ_TEST") is None)
        os.environ["WHICHNEO_ZZ_TEST"] = "old"
        check("the old WHICHNEO_ name still works",
              config.env("ZZ_TEST", "dflt") == "old")
        os.environ["NEOWHERE_ZZ_TEST"] = "new"
        check("the NEOWHERE_ name wins when both are set",
              config.env("ZZ_TEST", "dflt") == "new")
        os.environ["NEOWHERE_ZZ_TEST"] = ""
        check("an empty NEOWHERE_ value is still a value",
              config.env("ZZ_TEST", "dflt") == "")
    finally:
        for k, v in prev.items():
            os.environ.pop(k, None)
            if v is not None:
                os.environ[k] = v


def test_schema_migration_from_older_db():
    """An existing database with an older `targets` must upgrade cleanly.

    The schema indexes columns an old table lacks, so creating it before
    dropping the stale table fails outright and the migration never runs --
    which is exactly what happened on the first real upgrade.
    """
    import sqlite3

    import db

    c = sqlite3.connect(":memory:")
    c.row_factory = sqlite3.Row
    c.executescript("""
        CREATE TABLE targets (desig TEXT PRIMARY KEY, score INTEGER, vmag REAL);
        CREATE TABLE observer_state (desig TEXT PRIMARY KEY, observed INTEGER,
            observed_at_utc TEXT, hidden INTEGER, priority_bump REAL, note TEXT);
        CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT);
        INSERT INTO targets VALUES ('OLD001', 90, 20.0);
        INSERT INTO observer_state (desig, observed) VALUES ('KEEPME', 1);
    """)
    c.commit()

    db.init(c)

    cols = {r[1] for r in c.execute("PRAGMA table_info(targets)")}
    check("stale targets table is rebuilt to the current schema",
          cols == set(db._COLS), f"{len(cols)} cols")
    # observer_state is from when the board had accounts. Nothing uses it
    # now, and nothing may drop or rewrite it either: an old database keeps
    # it exactly as it was.
    kept = c.execute(
        "SELECT observed FROM observer_state WHERE desig='KEEPME'").fetchone()
    check("a table the board no longer uses is left exactly as it was",
          kept is not None and kept["observed"] == 1, kept)
    check("the index is rebuilt", bool(c.execute(
        "SELECT 1 FROM sqlite_master WHERE type='index' "
        "AND name='idx_targets_seq'").fetchone()))

    db.init(c)  # must be idempotent
    check("init is idempotent on an already-current database",
          {r[1] for r in c.execute("PRAGMA table_info(targets)")} == set(db._COLS))


def test_site_id_migration_keeps_every_row():
    """Gaining site_id must not lose a row from the unregenerable tables.

    ephemeris_cache and night_archive hold state the updater cannot rebuild
    -- what MPC sent, and where objects were on a night that has ended.
    site_id changes each of their primary keys, which SQLite cannot do with
    ALTER, so they are rebuilt. A rebuild that silently drops rows is the
    failure to guard against, and the rows must land on L01 rather than on a
    null.

    observer_state is in the fixture because databases that old have one. It
    belonged to the accounts feature, which is gone; it must come through
    untouched -- no site_id, no rebuild, every row still there.
    """
    import sqlite3

    c = sqlite3.connect(":memory:")
    c.row_factory = sqlite3.Row
    # The pre-site shape, as a database from before observatory switching
    # has it: observer_state per account, nothing yet carrying site_id.
    c.executescript("""
        CREATE TABLE observer_state (
            desig TEXT NOT NULL, user_id INTEGER NOT NULL DEFAULT 0,
            observed INTEGER DEFAULT 0, observed_at_utc TEXT,
            hidden INTEGER DEFAULT 0, priority_bump REAL DEFAULT 0, note TEXT,
            PRIMARY KEY (desig, user_id));
        CREATE TABLE ephemeris_cache (desig TEXT PRIMARY KEY, signature TEXT,
            fetched_utc TEXT, payload TEXT);
        CREATE TABLE night_archive (night TEXT PRIMARY KEY, archived_utc TEXT,
            start_ts REAL, end_ts REAL, payload TEXT);
        INSERT INTO observer_state (desig, user_id, observed)
            VALUES ('MARKED', 7, 1), ('HIDDEN', 7, 0);
        INSERT INTO ephemeris_cache VALUES ('CACHED', 'sig', 'now', '{}');
        INSERT INTO night_archive VALUES ('2026-09-01', 'now', 1.0, 2.0, '{}');
    """)
    c.commit()

    db.init(c)

    want = config.SITE.id
    for table, n in (("ephemeris_cache", 1), ("night_archive", 1)):
        cols = {r[1] for r in c.execute(f"PRAGMA table_info({table})")}
        check(f"{table} gained site_id", "site_id" in cols)
        got = c.execute(f"SELECT count(*) FROM {table}").fetchone()[0]
        check(f"{table} kept all {n} row(s)", got == n, got)
        strays = c.execute(
            f"SELECT count(*) FROM {table} WHERE site_id IS NOT ?",
            (want,)).fetchone()[0]
        check(f"{table} rows all belong to site {want}", strays == 0, strays)
        check(f"{table}_pre_site is cleaned up after the copy is verified",
              not c.execute("SELECT 1 FROM sqlite_master WHERE type='table' "
                            "AND name=?", (f"{table}_pre_site",)).fetchone())

    cols = {r[1] for r in c.execute("PRAGMA table_info(observer_state)")}
    check("the retired observer_state is not migrated", "site_id" not in cols,
          sorted(cols))
    kept = c.execute("SELECT observed, user_id FROM observer_state "
                     "WHERE desig='MARKED'").fetchone()
    check("and every row in it is left exactly as it was",
          kept is not None and kept["observed"] == 1 and kept["user_id"] == 7
          and c.execute("SELECT count(*) FROM observer_state").fetchone()[0]
          == 2, dict(kept) if kept else None)

    db.init(c)  # must be idempotent, and must not re-migrate
    check("init is idempotent once site_id is present",
          c.execute("SELECT count(*) FROM ephemeris_cache").fetchone()[0] == 1
          and c.execute("SELECT count(*) FROM night_archive").fetchone()[0]
          == 1)


def test_l01_in_config_is_the_l01_we_had():
    """L01's settings went from config.py to sites/L01.toml and back to
    config.SITE, and must not have drifted on either trip.

    These numbers are written out here rather than read from config,
    deliberately: a test that compares config to itself would pass through
    any transcription slip. Every value below is what the board has used
    all along, and several of them decide where a telescope points.
    """
    s = config.SITE
    check("L01 is site one", s.id == 1, s.id)
    check("and keeps its observatory code", s.obscode == "L01", s.obscode)
    check("its name is the one the header shows",
          s.name == "Višnjan (Tičan)", s.name)
    check("so is its telescope",
          s.telescope == "1.0-m f/2.9 reflector + CCD", s.telescope)
    check("and its position, derived from the MPC parallax constants",
          s.coords_text == "45.2909°N 13.74930°E 381 m", s.coords_text)

    for name, want in [
            ("lon_deg", 13.74930), ("rho_cos_phi", 0.704742),
            ("rho_sin_phi", 0.707169), ("night_rollover_hour_ut", 11),
            ("min_alt", 15.0), ("mpc_server_min_alt", 20.0),
            ("fov_arcsec", 2600), ("interpolate_ahead_s", 600),
            ("max_mag", 21.6), ("sun_alt_max", -15.0), ("moon_sep_min", 20.0),
            ("min_score", 25), ("min_arc_days", 0.01),
            ("max_not_seen_days", 4.0), ("min_motion", 0.7),
            ("neo_q_max", 1.3), ("neo_e_min", 0.5),
            ("exposure_base_min", 10.0), ("exposure_ref_mag", 18.0),
            ("exposure_min_per_mag", 5.0), ("exposure_floor_min", 1.0),
            ("exposure_frames", 36), ("exposure_fastest_sec", 1),
            ("arc_saturate_days", 3.0), ("mag_bright", 15.0)]:
        got = getattr(s, name)
        check(f"L01 {name} is still {want}", got == want, got)

    check("display timezone is Visnjan's", s.display_tz == "Europe/Zagreb",
          s.display_tz)
    check("NEO-only filtering is still on", s.neo_only is True)
    check("already-observed objects are still skipped",
          s.skip_already_observed is True)
    check("default sort is still chronological",
          s.default_sort == "chronological", s.default_sort)
    check("rank weights unchanged",
          s.rank_weights == {"digest2": 2.0, "arc": 1.5, "magnitude": 1.5},
          s.rank_weights)
    check("scatteredness limits unchanged",
          s.max_scatteredness == (2000, 2000)
          and s.scatteredness_warn == (1000, 800),
          (s.max_scatteredness, s.scatteredness_warn))
    check("max altitude is still unset", s.max_altitude is None, s.max_altitude)

    # The two that would be dangerous to get wrong.
    check("the keep-out wedge is exactly the one wedge it was",
          s.keepout_wedges == ((247.5, 45.0, 70.0,
                                "mount/dome collision risk"),),
          s.keepout_wedges)
    # The first four fields are the ones that decide where the telescope may
    # point, and they are asserted exactly. The comparison is sliced rather
    # than whole so that adding a field to an entry -- stage D added the
    # reason -- is not mistaken for a change in the limits themselves.
    check("the horizon mask is the same eight soft sectors",
          tuple(e[:4] for e in s.horizon_mask) == (
              (337.5, 22.5, None, "soft"), (22.5, 67.5, 20.0, "soft"),
              (67.5, 112.5, 20.0, "soft"), (112.5, 157.5, 20.0, "soft"),
              (157.5, 202.5, 20.0, "soft"), (202.5, 247.5, 30.0, "soft"),
              (247.5, 292.5, 40.0, "soft"), (292.5, 337.5, 40.0, "soft")),
          tuple(e[:4] for e in s.horizon_mask))
    check("north is still discouraged at every altitude, not blocked",
          s.horizon_mask[0][2] is None and s.horizon_mask[0][3] == "soft")
    # A limit with no stated reason is one nobody can safely relax later.
    missing = [s.sector_names[i] for i, e in enumerate(s.horizon_mask)
               if not (len(e) > 4 and str(e[4]).strip())]
    check("every sector says why its limit exists", not missing, missing)
    check("and the north's reason is the light dome, not an obstruction",
          "Trieste" in s.horizon_mask[0][4], s.horizon_mask[0][4])
    check("the speed table is unchanged",
          s.exposure_speed_bands == ((5.0, 30), (25.0, 15), (50.0, 10),
                                     (100.0, 5), (200.0, 2)),
          s.exposure_speed_bands)
    check("its plan files still go where the legacy planner reads them",
          os.path.basename(config.PLAN_DIR) == "plans", config.PLAN_DIR)


NEOCP_TWO_OBJECTS = (
    "TR0006  100 2026 09 04.9  21.8863 -14.6396 17.3 "
    "Added Sept. 8.89 UT              3   0.01 18.5  3.975\n"
    "TR0007   90 2026 09 04.9  11.1111 +22.2222 18.1 "
    "Added Sept. 8.89 UT              4   0.02 19.0  2.500\n")


def test_one_cycle_builds_l01_s_board():
    """run_update end to end, with MPC stubbed out.

    The orbital parameters and ds42 are about the objects and are done once
    per cycle; the ephemeris is L01's. A cycle has to leave L01's board and
    L01's last-cycle record behind, on L01's site_id rather than on the
    deployment's -- /status and the board's "Last update" read it there.
    """
    import tempfile

    prev_db = config.DB_PATH
    d = tempfile.mkdtemp()
    config.DB_PATH = os.path.join(d, "targets.db")
    src = os.path.join(d, "neocp.txt")
    with open(src, "w") as f:
        f.write(NEOCP_TWO_OBJECTS)

    real_info = neocp.fetch_neocp_info
    real_classes = neocp.fetch_neocp_classes
    real_fetch = ephemeris.fetch
    real_score = update_neocp._score_new_objects
    real_plan = config.WRITE_NIGHTLY_PLAN
    calls = {"orbits": 0, "ephemeris": [], "ds42": 0, "site": None}

    def fake_info(*a, **k):
        calls["orbits"] += 1
        return ""

    def fake_fetch(desig, site=None, **k):
        calls["ephemeris"].append(desig)
        calls["site"] = site
        return ephemeris.ObjectEphemeris(desig, [])

    def fake_score(conn, cache):
        calls["ds42"] += 1

    try:
        neocp.fetch_neocp_info = fake_info
        neocp.fetch_neocp_classes = lambda *a, **k: ""
        ephemeris.fetch = fake_fetch
        update_neocp._score_new_objects = fake_score
        config.WRITE_NIGHTLY_PLAN = False

        conn = db.connect(config.DB_PATH)
        db.init(conn)
        shared, result = update_neocp.run_update(conn, None, src)

        check("the cycle ran for L01", result["site"] is config.SITE,
              result["site"])
        check("its ephemerides were asked for L01",
              calls["site"] is config.SITE, calls["site"])
        check("orbits and ds42 each ran once, and each object's ephemeris "
              "was asked for once",
              calls["orbits"] == calls["ds42"] == 1
              and sorted(calls["ephemeris"]) == ["TR0006", "TR0007"], calls)
        check("both objects reached the board",
              len(db.load_targets(conn)) == 2 and result["n"] == 2,
              result["n"])
        check("every row is on L01's site_id",
              conn.execute("SELECT count(*) FROM targets WHERE site_id != ?",
                           (config.SITE.id,)).fetchone()[0] == 0)
        check("the last-cycle record is L01's",
              db.get_meta(conn, "last_update_ok", site=config.SITE) == "1"
              and db.get_meta(conn, "night", site=config.SITE) is not None)
        check("and not the deployment's",
              db.get_meta(conn, "last_update_ok") is None,
              db.get_meta(conn, "last_update_ok"))
        check("the timings add up to a total",
              shared["total"] >= result["timings"]["total"] >= 0, shared)
        conn.close()
    finally:
        neocp.fetch_neocp_info = real_info
        neocp.fetch_neocp_classes = real_classes
        ephemeris.fetch = real_fetch
        update_neocp._score_new_objects = real_score
        config.WRITE_NIGHTLY_PLAN = real_plan
        config.DB_PATH = prev_db


HEADER_PAGES = ("/", "/history")


def test_every_page_carries_the_same_navigation():
    """Navigation has to exist in one place, or pages lose it one by one.

    Every template used to hand-roll its own header, which is how a page once
    ended up reachable from nowhere: there was no single place for a link to
    live, so each page invented its own back-link and nothing linked forward.
    """
    import importlib
    import tempfile

    import app as appmod

    prev_db = config.DB_PATH
    config.DB_PATH = os.path.join(tempfile.mkdtemp(), "targets.db")
    try:
        conn = db.connect(config.DB_PATH)
        db.init(conn)
        conn.close()
        importlib.reload(appmod)
        c = appmod.app.test_client()

        def nav_ok(body):
            return ('class="home" href="/"' in body
                    and 'class="nav-btn' in body
                    and 'href="/history"' in body)

        for path in HEADER_PAGES:
            body = c.get(path).data.decode()
            check(f"{path} links home and to the history", nav_ok(body))
            # There is one observatory and nothing to switch to.
            check(f"{path} offers no observatory switcher",
                  "sitemenu" not in body and 'href="/sites' not in body)

        # The target page is per-object rather than per-section, and is the
        # one people reach by clicking rather than by navigating, so it is
        # the easiest to forget. It needs a real row: an unknown designation
        # answers with a bare 404 string, which is not a page at all.
        conn = db.connect(config.DB_PATH)
        try:
            now = time.time()
            conn.execute(
                "INSERT INTO targets (site_id, desig, score, vmag, hmag,"
                " nobs, arc_days, not_seen_days, observable, score_total,"
                " discard_reasons, max_alt, max_alt_az, max_alt_ts,"
                " exposure_min, frames, frame_sec, frame_motion,"
                " window_minutes, window_start_ts, window_end_ts, cur_alt,"
                " cur_az, cur_motion, cur_moon_dist, cur_vmag, cur_sun_alt,"
                " cur_ts, incl, q, e)"
                " VALUES (?, 'NAVCHECK', 90, 20.0, 22.0, 3, 0.5, 0.2, 1, 3.0,"
                " '[]', 61.0, 180.0, ?, 20.5, 36, 30, 1.4, 120.0, ?, ?, 55.0,"
                " 175.0, 1.4, 55.0, 20.1, -20.0, ?, 12.5, 0.9, 0.6)",
                (config.SITE.id, now + 3600, now, now + 7200, now))
            conn.commit()
        finally:
            conn.close()
        body = c.get("/target/NAVCHECK").data.decode()
        check("even a target page keeps the navigation", nav_ok(body))
    finally:
        config.DB_PATH = prev_db
        importlib.reload(appmod)


def test_ranking_bounds():
    rows = [dict(score=100, arc_days=0.0, vmag=config.SITE.mag_bright),
            dict(score=0, arc_days=99.0, vmag=config.SITE.max_mag)]
    ranking.rank(rows)
    check("best possible target scores the maximum",
          abs(rows[0]["score_total"] - ranking.max_possible_score()) < 1e-9,
          rows[0]["score_total"])
    check("worst possible target scores zero",
          abs(rows[1]["score_total"]) < 1e-9, rows[1]["score_total"])


def test_row_rejection_reasons():
    far_future = 2 ** 40
    r = ephemeris.Row(SAMPLE_EPH)          # sun at -26, alt 23, motion 391.9
    check("clean row is accepted", pipeline.row_rejections(r, far_future) == [],
          pipeline.row_rejections(r, far_future))

    r2 = ephemeris.Row(SAMPLE_EPH)
    r2.sun_alt = 5.0
    check("daylight row rejected", "nearSun" in pipeline.row_rejections(r2, far_future))

    r3 = ephemeris.Row(SAMPLE_EPH)
    r3.motion = 0.1
    check("slow mover rejected", "tooSlow" in pipeline.row_rejections(r3, far_future))

    r4 = ephemeris.Row(SAMPLE_EPH)
    r4.moon_dist = 5.0
    check("row near the moon rejected",
          "nearMoon" in pipeline.row_rejections(r4, far_future))

    # The horizon mask must NOT delete anything while its sectors are soft.
    # An impactor discovered toward Trieste is still an impactor; the light
    # dome makes it a poor target, not an invisible one.
    r5 = ephemeris.Row(SAMPLE_EPH)
    r5.az, r5.alt = 0.0, 80.0              # due north, high
    check("north target survives the soft mask",
          pipeline.row_rejections(r5, far_future) == [],
          pipeline.row_rejections(r5, far_future))
    check("north target is flagged instead",
          any(f.startswith("azBlocked:") for f in pipeline.row_mask_flags(r5)),
          pipeline.row_mask_flags(r5))
    check("flag names the sector",
          pipeline.row_mask_flags(r5) == ["azBlocked:N"],
          pipeline.row_mask_flags(r5))

    r6 = ephemeris.Row(SAMPLE_EPH)
    # South-west, not west. The keep-out wedge now starts at 247.5, which is
    # the W sector's own western boundary, so the ENTIRE W sector below 70 deg
    # is refused outright and its soft 40-degree limit can never fire again.
    # Same for NW and N. SW is the nearest sector the advisory mask still
    # governs, so it is what exercises this behaviour now.
    r6.az, r6.alt = 225.0, 25.0            # south-west, under its 30 deg preference
    check("low south-western row kept but flagged",
          pipeline.row_rejections(r6, far_future) == []
          and pipeline.row_mask_flags(r6) == ["belowMask:SW"],
          (pipeline.row_rejections(r6, far_future), pipeline.row_mask_flags(r6)))

    # ...but a sector marked hard still refuses, which is the whole point of
    # keeping the distinction configurable.
    #
    # This used to mutate the global mask and reload two modules to make the
    # change visible, because the sector arrays were built once at import.
    # A site is passed in instead now -- a copy of config.SITE with the one
    # field changed -- so a hard north cannot leak out of this test into
    # whatever runs after it.
    hard_north = dataclasses.replace(
        config.SITE,
        horizon_mask=((337.5, 22.5, None, "hard"),)
        + tuple(config.SITE.horizon_mask[1:]))
    check("a sector marked hard does reject",
          "azBlocked" in pipeline.row_rejections(r5, far_future, hard_north),
          pipeline.row_rejections(r5, far_future, hard_north))
    check("mask restored to soft after the test",
          pipeline.row_rejections(r5, far_future) == [])


def test_replay_ts_never_takes_the_map_down():
    """?ts= must never turn /skymap.svg into a 500.

    float() accepting a value does not mean datetime can represent it:
    ?ts=99999999999999 parsed fine and then raised out of localt() building
    the response header -- "year 3170843 is out of range" -- on a public,
    unauthenticated endpoint the page polls every 20 seconds. nan and inf
    slipped through the same way.
    """
    import app
    now = time.time()

    check("a live request has no timestamp", app._replay_ts(None) is None)
    check("an empty value is live", app._replay_ts("") is None)

    ok = now - 3600
    got = app._replay_ts(str(ok))
    check("an instant inside the window is honoured",
          got is not None and abs(got - ok) < 1e-6, got)

    for bad, why in (("99999999999999", "the original crash"),
                     ("-99999999999999", "far past"),
                     ("nan", "not a number"),
                     ("inf", "infinite"),
                     ("-inf", "negative infinite"),
                     ("1e308", "enormous but finite"),
                     ("banana", "not a number at all"),
                     ("", "empty")):
        check("%-16s -> live, not a crash (%s)" % (bad, why),
              app._replay_ts(bad) is None, app._replay_ts(bad))

    # Anything accepted must survive the calls that previously blew up.
    for offset in (0, -3600, 3600, -86400, 86400):
        v = app._replay_ts(str(now + offset))
        if v is None:
            continue
        try:
            app.localt(v), app._tzabbr(v)
            fine = True
        except Exception as e:
            fine = "%s: %s" % (type(e).__name__, e)
        check("accepted ts %+7ds renders a header" % offset, fine is True, fine)

    check("beyond the window falls back to live",
          app._replay_ts(str(now + 2 * app._REPLAY_WINDOW_S)) is None)

    # An archived night carries its own bounds. Without them a night older
    # than _REPLAY_WINDOW_S would have every ?ts= rejected and the slider
    # would silently snap to the end of the night with nothing to explain it.
    old = now - 3 * app._REPLAY_WINDOW_S            # three years ago
    window = (old, old + 8 * 3600)
    mid = old + 4 * 3600
    check("a year-old night is still scrubbable with its own window",
          app._replay_ts(str(mid), window=window) is not None)
    check("the same instant is refused without a window",
          app._replay_ts(str(mid)) is None)
    check("outside the archived night falls back",
          app._replay_ts(str(old - 86400), window=window) is None)
    check("the window does not weaken the crash guards",
          all(app._replay_ts(b, window=window) is None
              for b in ("nan", "inf", "banana", "99999999999999")))


def test_night_archive_holds_one_row_per_target():
    """The archive holds each observable target of the night once.

    It is the only record of where objects were on a night that has ended --
    prune_cache drops an object's ephemeris once it leaves NEOCP -- so a
    target archived twice would be drawn twice on the replay, and one
    missing is a position nobody can recover.
    """
    import tempfile

    prev_db = config.DB_PATH
    config.DB_PATH = os.path.join(tempfile.mkdtemp(), "targets.db")
    try:
        conn = db.connect(config.DB_PATH)
        db.init(conn)

        conn.execute(
            "INSERT INTO targets (desig, score, vmag, observable, "
            "window_start_ts, window_end_ts) VALUES "
            "('P12aaaa', 90, 20.1, 1, 1000, 2000),"
            "('P12bbbb', 80, 21.0, 1, 1100, 2100),"
            "('P12cccc', 70, 22.0, 1, 1200, 2200),"
            "('P12dddd', 60, 22.5, 0, 1300, 2300)")     # not observable
        conn.commit()

        check("archiving reports it wrote", db.archive_night(conn, "2026-09-15"))
        got = db.load_archived_night(conn, "2026-09-15")
        desigs = [t["desig"] for t in got["targets"]]

        check("one row per observable target",
              len(desigs) == len(set(desigs)) == 3, desigs)
        check("a non-observable target is not archived",
              "P12dddd" not in desigs)
        by = {t["desig"]: t for t in got["targets"]}
        check("each keeps its score and magnitude",
              by["P12bbbb"]["score"] == 80 and by["P12bbbb"]["vmag"] == 21.0,
              by["P12bbbb"])
        # Nothing about who looked at it: there is nobody to record.
        check("the archive carries no per-observer fields",
              not any(k in t for t in got["targets"]
                      for k in ("observed", "observers")), got["targets"][0])

        check("the night's bounds span its targets",
              got["start_ts"] == 1000 and got["end_ts"] == 2200)
        check("archiving twice is a no-op",
              db.archive_night(conn, "2026-09-15") is False)
        check("it is listed",
              [n["night"] for n in db.list_archived_nights(conn)]
              == ["2026-09-15"])
        check("an unknown night is None",
              db.load_archived_night(conn, "1999-01-01") is None)
        conn.close()
    finally:
        config.DB_PATH = prev_db


def test_archived_replay_endpoint():
    """/skymap.svg?night= must serve the archive without disturbing live."""
    import importlib
    import tempfile

    import app as appmod

    prev_db = config.DB_PATH
    config.DB_PATH = os.path.join(tempfile.mkdtemp(), "targets.db")
    try:
        importlib.reload(appmod)

        conn = db.connect(config.DB_PATH)
        db.init(conn)

        # Built through archive_night itself rather than hand-inserted, so
        # this exercises the path the updater will actually take at rollover
        # -- the one step LemonSneeze's test plan left unchecked.
        eph_ts = ephemeris.Row(SAMPLE_EPH).ts
        start, end = eph_ts - 3600, eph_ts + 3600
        conn.execute(
            "INSERT INTO targets (desig, score, vmag, observable, "
            "window_start_ts, window_end_ts) VALUES (?,?,?,?,?,?)",
            ("P12aaaa", 90, 20.1, 1, start, end))
        conn.execute(
            "INSERT INTO ephemeris_cache (desig, signature, fetched_utc, "
            "payload) VALUES (?,?,?,?)",
            ("P12aaaa", "sig", db.utcnow(),
             json.dumps({"lines": [SAMPLE_EPH]})))
        conn.commit()
        check("the real archive path writes a night",
              db.archive_night(conn, "2026-09-14"))
        conn.close()

        c = appmod.app.test_client()
        r = c.get("/skymap.svg?night=2026-09-14")
        check("an archived night renders",
              r.status_code == 200 and b"<svg" in r.data, r.status_code)
        check("it is served as SVG",
              "image/svg" in r.headers.get("Content-Type", ""))
        check("an unknown night is a clean 404, not a crash",
              c.get("/skymap.svg?night=1999-01-01").status_code == 404)

        # The guard that the conflict resolution had to preserve.
        for bad in ("99999999999999", "nan", "inf", "banana"):
            check("live ?ts=%-16s still not a 500" % bad,
                  c.get("/skymap.svg?ts=" + bad).status_code == 200)
            check("archived ?ts=%-16s still not a 500" % bad,
                  c.get("/skymap.svg?night=2026-09-14&ts=" + bad
                        ).status_code == 200)

        mid = str((start + end) / 2)
        check("scrubbing inside the archived night works",
              c.get("/skymap.svg?night=2026-09-14&ts=" + mid).status_code == 200)

        # A night archived while the board still had accounts carries the
        # old per-observer fields. They are ignored, not choked on.
        conn = db.connect(config.DB_PATH)
        conn.execute(
            "INSERT INTO night_archive (site_id, night, archived_utc,"
            " start_ts, end_ts, payload) VALUES (?,?,?,?,?,?)",
            (config.SITE.id, "2026-09-13", db.utcnow(), start, end,
             json.dumps({"targets": [{
                 "desig": "P12aaaa", "score": 90, "vmag": 20.1,
                 "observed": True, "observers": ["ana"],
                 "lines": [SAMPLE_EPH]}]})))
        conn.commit()
        conn.close()
        old = c.get("/skymap.svg?night=2026-09-13")
        check("a night archived with observer marks still renders",
              old.status_code == 200 and b"<svg" in old.data, old.status_code)
        check("and names nobody", b"ana" not in old.data)
    finally:
        config.DB_PATH = prev_db
        importlib.reload(appmod)


def _eph_line(ts, az_deg, alt_deg, vmag=19.0):
    """One fabricated ephemeris line at a chosen instant and sky position.

    ephemeris.Row splits on whitespace, so this only has to get the field
    ORDER right rather than the column widths. Azimuth goes in the way MPC
    writes it -- measured from south -- because undoing that is Row's job and
    a test that skipped it would be testing the wrong convention.
    """
    import datetime
    d = datetime.datetime.fromtimestamp(ts, datetime.timezone.utc)
    return " ".join([
        "%04d" % d.year, "%02d" % d.month, "%02d" % d.day,
        "%02d%02d" % (d.hour, d.minute),
        "02", "30", "34.7", "+36", "47", "19",          # RA / Dec
        "118.3", "%.1f" % vmag, "391.9", "047.2",       # elong V motion PA
        "%.1f" % ((az_deg - 180.0) % 360.0),            # az, from south
        "%+.1f" % alt_deg,
        "-26", "0.00", "115", "-28", "Map/Offsets", "!!"])


def _skyframe_night(conn, site, desig="P12frm", az=120.0, alt=45.0,
                    minutes=40, step_min=10):
    """A one-target observable night in `conn`, as the updater would leave it.

    Returns (start_ts, end_ts). Anchored a little in the past and on a whole
    minute: /skymap.svg?ts= refuses instants more than a year from now, and
    an ephemeris line carries a time only to the minute.
    """
    start = (int(time.time()) // 60) * 60 - 3600
    end = start + minutes * 60
    lines = [_eph_line(start + k * step_min * 60, az, alt)
             for k in range(minutes // step_min + 1)]
    conn.execute(
        "INSERT INTO targets (site_id, desig, score, vmag, observable, "
        "window_start_ts, window_end_ts) VALUES (?,?,?,?,?,?,?)",
        (site.id, desig, 88, 19.0, 1, start, end))
    conn.execute(
        "INSERT INTO ephemeris_cache (site_id, desig, signature, "
        "fetched_utc, payload) VALUES (?,?,?,?,?)",
        (site.id, desig, "sig", db.utcnow(), json.dumps({"lines": lines})))
    conn.commit()
    return start, end


def test_precomputed_frames_match_the_live_route():
    """A precomputed frame must be the bytes the live route would send.

    This is the check the whole replay animation rests on. The browser no
    longer asks the server for a picture per frame -- it is handed the whole
    night up front and paints it locally -- so the one thing that could go
    wrong is the two paths drawing different maps for the same instant. That
    is not a cosmetic risk: which targets appear, which carry the poor-sky
    ring and which are removed outright are this observatory's own limits
    applied position by position by observability.keepout_violation and
    mask_violation, and an animation that disagreed with them would be a
    preview of sky the mount must not be sent to.

    So this does not compare approximately, or compare positions, or compare
    counts. It takes every instant of a precomputed night, fetches the same
    instant from /skymap.svg?ts=, and demands the precomputed frame be
    character for character what the route put inside its dynamic group --
    with the backdrop before it proven identical at every instant, which is
    what makes shipping the backdrop once legitimate.
    """
    import importlib
    import tempfile

    import app as appmod
    import pipeline
    import skyframes
    import update_neocp as upd

    prev_db = config.DB_PATH
    config.DB_PATH = os.path.join(tempfile.mkdtemp(), "targets.db")
    try:
        importlib.reload(appmod)
        site = config.SITE

        conn = db.connect(config.DB_PATH)
        db.init(conn)
        start, end = _skyframe_night(conn, site)
        ordered = [dict(r) for r in conn.execute(
            "SELECT * FROM targets WHERE site_id=?", (site.id,))]
        night = pipeline.night_label(time.time(), site)
        check("the updater precomputes the night",
              upd._build_skyframes(conn, ordered, site, night))
        conn.close()

        c = appmod.app.test_client()
        r = c.get("/skyframes.json")
        check("the frames endpoint answers", r.status_code == 200, r.status_code)
        data = json.loads(r.data)
        check("it offers a night", data.get("available") is True, data)
        check("on the two-minute grid",
              data["step"] == skyframes.GRID_STEP_S, data.get("step"))
        check("one frame per instant of the night",
              len(data["frames"]) == len(data["grid"]) > 1,
              (len(data["frames"]), len(data.get("grid", []))))

        opening = '<g class="%s">' % skymap.DYNAMIC_CLASS
        backdrops, mismatched = set(), []
        for i, ts in enumerate(data["grid"]):
            body = c.get("/skymap.svg?ts=%r" % ts).data.decode()
            head, _, tail = body.partition(opening)
            backdrops.add(head)
            if tail != data["frames"][i] + "</g></svg>":
                mismatched.append(i)
        check("every precomputed frame is the live route's own bytes",
              not mismatched,
              "%d of %d differ, first at %s"
              % (len(mismatched), len(data["grid"]), mismatched[:3]))
        check("the backdrop really is the same at every instant",
              len(backdrops) == 1, len(backdrops))
        check("and it is the one backdrop_svg() draws",
              backdrops.pop() == skymap.backdrop_svg(None, site))

        # The composition is not an accident of this night: render_svg() is
        # defined as the two halves joined, which is why a frame can be
        # swapped in on its own at all.
        marks = skymap.target_marks(ordered, {}, start, site)
        check("render_svg is exactly backdrop plus one dynamic layer",
              skymap.render_svg(marks, None, site=site)
              == (skymap.backdrop_svg(None, site) + opening
                  + skymap.dynamic_svg(marks, None, site=site)
                  + "</g></svg>"))
    finally:
        config.DB_PATH = prev_db
        importlib.reload(appmod)


def test_the_replay_falls_back_when_nothing_is_precomputed():
    """Every way the fast path can be unavailable must stay honest.

    The precompute is a cache, and a cache that guesses when it is stale
    draws a map that is wrong rather than slow. There are four ways it can
    have nothing to say -- no row at all, a row built for a night that has
    rolled over, a target that joined the queue since it was built, and an
    archived night, which the updater never revisits -- and each of them has
    to put the board back on the server-rendered path it used before any of
    this existed, with /skymap.svg?ts= still answering.
    """
    import importlib
    import tempfile

    import app as appmod
    import pipeline
    import skyframes
    import update_neocp as upd

    prev_db = config.DB_PATH
    config.DB_PATH = os.path.join(tempfile.mkdtemp(), "targets.db")
    try:
        importlib.reload(appmod)
        site = config.SITE
        c = appmod.app.test_client()

        conn = db.connect(config.DB_PATH)
        db.init(conn)
        check("a fresh database has no precomputed night",
              db.load_skyframes(conn, site) is None)
        start, end = _skyframe_night(conn, site)
        ordered = [dict(r) for r in conn.execute(
            "SELECT * FROM targets WHERE site_id=?", (site.id,))]
        conn.close()

        def offered():
            return json.loads(c.get("/skyframes.json").data)

        answer = offered()
        check("so the endpoint declines rather than erring",
              answer.get("available") is False, answer)
        check("and says why", "no precomputed" in answer.get("reason", ""),
              answer)
        r = c.get("/skymap.svg?ts=%r" % (start + 600))
        check("the server-rendered frame still works without it",
              r.status_code == 200 and b"<svg" in r.data, r.status_code)
        check("and still dates itself", bool(r.headers.get("X-Sky-Time")))

        conn = db.connect(config.DB_PATH)
        night = pipeline.night_label(time.time(), site)
        upd._build_skyframes(conn, ordered, site, night)
        conn.close()
        check("built for tonight, it is offered", offered().get("available"))

        # A night that has rolled over. The frames are still internally
        # consistent; they are simply not the night the slider is showing.
        conn = db.connect(config.DB_PATH)
        conn.execute("UPDATE skyframe_cache SET night='1999-01-01'")
        conn.commit()
        conn.close()
        answer = offered()
        check("a night that has rolled over is not served",
              answer.get("available") is False, answer)
        check("and says so", "not tonight" in answer.get("reason", ""), answer)

        # A target that joined the queue after the payload was built. Serving
        # the rest would draw fewer markers than /skymap.svg would.
        conn = db.connect(config.DB_PATH)
        conn.execute("UPDATE skyframe_cache SET night=?", (night,))
        _skyframe_night(conn, site, desig="P12new", az=150.0)
        conn.close()
        answer = offered()
        check("an uncovered target disables the fast path",
              answer.get("available") is False, answer)
        check("and names the reason",
              "not in the payload" in answer.get("reason", ""), answer)

        # An afternoon with nothing observable clears the row rather than
        # leaving last night's to be served as tonight's.
        conn = db.connect(config.DB_PATH)
        check("nothing observable means nothing to build",
              upd._build_skyframes(conn, [], site, night) is False)
        check("and the stale payload is gone",
              db.load_skyframes(conn, site) is None)
        conn.close()

        blob = {"version": skyframes.PAYLOAD_VERSION, "built_for": ["A", "B"]}
        check("a subset of the payload's targets is covered",
              skyframes.covers(blob, ["A"]))
        check("the whole set is covered", skyframes.covers(blob, ["A", "B"]))
        check("an unknown target is not",
              not skyframes.covers(blob, ["A", "C"]))
        check("neither is a payload from an older format",
              not skyframes.covers(dict(blob, version=0), ["A"]))
        check("nor no payload at all", not skyframes.covers(None, ["A"]))
    finally:
        config.DB_PATH = prev_db
        importlib.reload(appmod)


def test_the_browser_is_never_given_geometry_to_judge():
    """Marker state must reach the browser already decided.

    The failure this guards against is a second implementation of the
    observing rules in JavaScript: a client that got positions and a copy of
    the dome's limits could draw a marker in sky the mount must not be sent
    to, and would do it convincingly. So the payload deliberately carries no
    geometry at all -- no altitude, no azimuth, no wedge, no separation --
    only finished markup per instant, which leaves the browser nothing to
    judge even if it wanted to.

    Checked two ways: the payload's shape, and the behaviour that shape
    encodes. A target that crosses into a keep-out wedge has to vanish from
    the frames by the server's decision, while the payload never says where
    it was.
    """
    import importlib
    import tempfile

    import app as appmod
    import pipeline
    import skyframes
    import update_neocp as upd

    prev_db = config.DB_PATH
    config.DB_PATH = os.path.join(tempfile.mkdtemp(), "targets.db")
    try:
        importlib.reload(appmod)
        site = config.SITE

        conn = db.connect(config.DB_PATH)
        db.init(conn)
        _skyframe_night(conn, site)
        ordered = [dict(r) for r in conn.execute(
            "SELECT * FROM targets WHERE site_id=?", (site.id,))]
        upd._build_skyframes(conn, ordered, site,
                             pipeline.night_label(time.time(), site))
        conn.close()

        data = json.loads(appmod.app.test_client().get("/skyframes.json").data)
        check("the payload's shape is fixed",
              set(data) == {"available", "step", "grid", "frames",
                            "built_utc", "night"}, sorted(data))
        check("a frame is markup, not a position",
              all(isinstance(f, str) for f in data["frames"]))
        check("the grid is only instants",
              all(isinstance(t, (int, float)) for t in data["grid"]))
        check("nothing in it is a per-target structure the client could read",
              not any(isinstance(f, (dict, list)) for f in data["frames"]))

        # The server's decision, visible in the markup rather than derivable
        # from it. L01's keep-out wedge runs clockwise from 247.5 to 45
        # degrees below altitude 70, so the same target is drawn at azimuth
        # 120 and removed at azimuth 300 -- and the payload says only that.
        rows = [{"desig": "KO1", "vmag": 19.0, "score": 70}]
        t0 = (int(time.time()) // 60) * 60
        clear = [(t0 + 600 * k, 120.0, 45.0) for k in range(5)]
        inside = [(t0 + 600 * k, 300.0, 45.0) for k in range(5)]
        drawn = skyframes.build(rows, {"KO1": clear}, t0, t0 + 2400, site)
        gone = skyframes.build(rows, {"KO1": inside}, t0, t0 + 2400, site)
        frames_drawn = skyframes.frames(drawn, rows, site)
        frames_gone = skyframes.frames(gone, rows, site)
        check("clear sky earns a marker in every frame",
              all('data-desig="KO1"' in f for f in frames_drawn),
              sum('data-desig="KO1"' in f for f in frames_drawn))
        check("a keep-out violation is drawn nowhere",
              not any('data-desig="KO1"' in f for f in frames_gone))
        check("and the removed target is still listed as covered, so the "
              "fast path is not silently disabled",
              skyframes.covers(gone, ["KO1"]))
        check("the payload holds no position for the client to test",
              all(not m for m in gone["marks"]), gone["marks"][:1])

        # The page's whole drawing path is one assignment of that markup.
        # Nothing here builds or places a marker, which is the property the
        # payload's shape is there to make unavoidable.
        page = open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                 "templates", "index.html")).read()
        # The page's script, not the whole template: the legend beside the
        # map does render the site's keep-out wedges, in Jinja, as a caption.
        # Naming the limits in prose is the opposite of the problem -- what
        # must not happen is the SCRIPT deciding anything from them.
        script = page[page.rindex("<script>"):]
        check("the page paints a frame by assigning it",
              "layer.innerHTML = frag" in script)
        for forbidden in ("createElementNS",
                          "keepout", "moon_sep", "sector",
                          "Math.sin", "Math.cos", "Math.atan"):
            check("the script never reaches for %s" % forbidden,
                  forbidden not in script)

        # setAttribute is banned for the same reason as the rest -- placing a
        # marker means setting its coordinates -- with one exception that has
        # nothing to do with the map: patchRow() carries a table row's own
        # attributes across a poll. Scoped to that function rather than
        # dropped, so any new caller anywhere else still fails this.
        patch_row = re.search(r"\nfunction patchRow\(.*?\n\}", script, re.S)
        check("patchRow is where the one legitimate use lives",
              patch_row is not None)
        outside = script.replace(patch_row.group(0), "") if patch_row else script
        check("nothing else in the script sets an attribute",
              "setAttribute" not in outside)
        check("and patchRow never touches the sky map",
              patch_row is not None
              and "skyplot" not in patch_row.group(0)
              and "skydyn" not in patch_row.group(0))
    finally:
        config.DB_PATH = prev_db
        importlib.reload(appmod)


def test_the_replay_handle_never_opens_in_the_future():
    """The slider's right-hand stop is NOW, not the night's end.

    min/max came from night_strip's start_ts/end_ts and the handle opened at
    end_ts -- the last instant of the OBSERVABLE window, which for most of a
    night is still hours away. Opened during an evening demo that put the
    handle at the far right with 97 percent of the track in the future, and
    scrubbing "back" from there drew empty daylight sky, with 0 targets and
    no explanation, until it reached anything real.

    An archived night is all past, so it keeps its whole recorded span.
    """
    import importlib
    import tempfile

    import app as appmod

    prev_db = config.DB_PATH
    config.DB_PATH = os.path.join(tempfile.mkdtemp(), "targets.db")
    try:
        importlib.reload(appmod)

        conn = db.connect(config.DB_PATH)
        db.init(conn)
        now = time.time()
        # Two hours in, six still to run: the shape of a real evening.
        start, end = now - 2 * 3600, now + 6 * 3600
        conn.execute(
            "INSERT INTO targets (desig, score, vmag, hmag, nobs, arc_days, "
            "not_seen_days, observable, window_start_ts, window_end_ts, "
            "max_alt_ts, max_alt, max_alt_az, window_minutes, exposure_min, "
            "frames, frame_sec, cur_alt, cur_az, cur_motion, cur_moon_dist, "
            "score_total, mask_flags) VALUES "
            "(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
            ("P12aaaa", 90, 20.1, 22.0, 12, 0.5, 0.4, 1, start, end,
             now, 55.0, 180.0, 480.0, 12.0, 4, 180, 40.0, 170.0, 3.0, 90.0,
             90.0, "[]"))
        conn.commit()
        conn.close()

        html = appmod.app.test_client().get("/").data.decode()
        m = re.search(r'<input type="range" id="replaySlider"[^>]*>', html)
        check("the board renders a replay slider", m is not None)
        if m is None:
            return
        tag = m.group(0)
        got = {k: float(v) for k, v in
               re.findall(r'\b(min|max|value)="(-?\d+)"', tag)}
        check("the slider still opens at the start of the night",
              abs(got.get("min", 0) - start) < 120, got)
        # The whole point: both the stop and the handle are now, not end.
        check("the right-hand stop is now, not the end of the night",
              got.get("max", 0) <= now + 120 < end, got)
        check("and the handle opens on it, not in the future",
              got.get("value", 0) <= now + 120, got)
        check("the span is still the night that has happened, not a point",
              got.get("max", 0) - got.get("min", 0) > 3600, got)

        # An archived night has no future half to clamp away.
        eph_ts = ephemeris.Row(SAMPLE_EPH).ts
        conn = db.connect(config.DB_PATH)
        conn.execute("DELETE FROM targets")
        conn.execute(
            "INSERT INTO targets (desig, score, vmag, observable, "
            "window_start_ts, window_end_ts) VALUES (?,?,?,?,?,?)",
            ("P12bbbb", 90, 20.1, 1, eph_ts - 3600, eph_ts + 3600))
        conn.execute(
            "INSERT INTO ephemeris_cache (desig, signature, fetched_utc, "
            "payload) VALUES (?,?,?,?)",
            ("P12bbbb", "sig", db.utcnow(), json.dumps({"lines": [SAMPLE_EPH]})))
        conn.commit()
        db.archive_night(conn, "2026-09-14")
        conn.execute("DELETE FROM targets")          # the night has rolled over
        conn.commit()
        conn.close()

        html = appmod.app.test_client().get("/").data.decode()
        m = re.search(r'<input type="range" id="replaySlider"[^>]*>', html)
        check("a board with no live night still offers the archive", m is not None)
        if m is not None:
            got = {k: float(v) for k, v in
                   re.findall(r'\b(min|max|value)="(-?\d+)"', m.group(0))}
            check("an archived night keeps its whole recorded span",
                  abs(got.get("max", 0) - (eph_ts + 3600)) < 120, got)
    finally:
        config.DB_PATH = prev_db
        importlib.reload(appmod)


def test_a_bad_replay_url_cannot_replace_the_map_with_prose():
    """A 404's body is a sentence. It must never reach the plot.

    /skymap.svg?night=bogus answers 404 with "No archive for night bogus".
    Neither the replay fetch nor the 20-second poll checked resp.ok, so that
    sentence was written into #skyplot.innerHTML and the all-sky map became
    one line of text -- on the live board, from nothing more than a mistyped
    or stale link someone had shared.

    Two things had to be true, and both are checked here: the query keys the
    replay controls own are stripped out of the page URL so the poll can
    never carry them at all, and the fetch that CAN still receive an error
    refuses to paint it.
    """
    import importlib
    import tempfile

    import app as appmod

    prev_db = config.DB_PATH
    config.DB_PATH = os.path.join(tempfile.mkdtemp(), "targets.db")
    try:
        importlib.reload(appmod)
        conn = db.connect(config.DB_PATH)
        db.init(conn)
        conn.close()

        r = appmod.app.test_client().get("/skymap.svg?night=bogus")
        body = r.data.decode()
        check("an unknown night is a 404", r.status_code == 404, r.status_code)
        check("and its body is prose, not a map",
              "<svg" not in body and "No archive" in body, body[:80])

        # The page's own guards. Read from the template rather than a browser:
        # this has to hold on the observatory's host, which has no node.
        src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "templates", "index.html")).read()
        check("the page drops ?ts= from the polled query string",
              "params.delete('ts')" in src, None)
        check("and ?night= with it",
              "params.delete('night')" in src, None)

        # resp.ok has to be tested BEFORE anything is written to the plot,
        # not merely mentioned somewhere in the file.
        fn = re.search(r"async function loadSky\(ts\) \{.*?\n\}", src, re.S)
        check("loadSky is still there to guard", fn is not None)
        if fn is not None:
            b = fn.group(0)
            guard, paint = b.find("resp.ok"), b.find("innerHTML")
            check("loadSky refuses a non-ok response before painting",
                  0 <= guard < paint, (guard, paint))
            # And a stale reply cannot win a race it has already lost.
            seq, paint = b.find("seq !== skySeq"), b.find("innerHTML")
            check("and an out-of-date frame is dropped before painting",
                  0 <= seq < paint, (seq, paint))

        poll = re.search(r"async function refresh\(\) \{.*?\n\}", src, re.S)
        check("the 20-second poll checks its response too",
              poll is not None and "r.ok" in poll.group(0))
    finally:
        config.DB_PATH = prev_db
        importlib.reload(appmod)


def test_marks_never_cross_a_hole_in_the_ephemeris():
    """A position is drawn only from samples that really bracket the instant.

    MPC suppresses every row below the server floor, so a target that sets
    and rises again leaves a hole of hours in its track -- and the samples
    either side of that hole are still consecutive in the list. The coverage
    test only asked whether the NEAREST sample was within the median gap, so
    for the whole gap after a run ended _interpolate() blended that run's
    last sample with the NEXT NIGHT's first one: the marker crawled for half
    an hour of scrub time and then jumped. Measured on the live board,
    P12q6iW went azimuth 219 to 134 at 02:31 and gb00870 242 to 127 at 04:01,
    85 and 115 degrees, both inside the slider's own range.

    Off the ENDS of a track there is nothing to blend with -- _interpolate()
    clamps to the end sample -- so the old tolerance stays. An archived night
    can hold a single ephemeris line, and that one sample still covers the
    instant it was taken at.
    """
    import datetime

    # Pinned to an evening in UT so the hole genuinely straddles midnight --
    # which is the case the tick label has to survive.
    now = datetime.datetime(2026, 9, 18, 20, 0,
                            tzinfo=datetime.timezone.utc).timestamp()
    # A covered run ending at now, and the next night's run 12 hours later.
    tonight = [(now - 5400 + 1800 * k, 210.0 + 2.0 * k, 30.0) for k in range(4)]
    tomorrow = [(now + 12 * 3600 + 1800 * k, 120.0 + 2.0 * k, 25.0)
                for k in range(4)]
    track = tonight + tomorrow
    rows = [{"desig": "HOLE", "mask_flags": [],
             "vmag": 19.0, "score": 80}]

    check("the median gap is the run's spacing, not the hole's",
          skymap._spacing(track) == 1800.0, skymap._spacing(track))

    inside = skymap.target_marks(rows, {"HOLE": track}, now - 900)
    check("inside the covered run it is still a dot",
          len(inside) == 1 and inside[0]["up"], inside)

    # 900 s past the last sample of tonight's run: the old test passed here,
    # and the answer it gave was a blend with tomorrow.
    after = skymap.target_marks(rows, {"HOLE": track}, now + 900)
    check("just past the end of the run it is no longer a dot",
          len(after) == 1 and not after[0]["up"], after)
    check("and the tick points at the next run's first sample, honestly",
          after and after[0]["rise_ts"] == tomorrow[0][0], after)

    # The measurable version of the same thing: step through the hole and
    # make sure no drawn position ever appears between the two runs. Starts
    # after the run's own last sample, which is a real position, not a hole.
    drawn = []
    for k in range(300, 12 * 3600, 300):
        got = skymap.target_marks(rows, {"HOLE": track}, now + k)
        drawn += [m["az"] for m in got if m["up"]]
    check("no position is invented anywhere inside the hole", drawn == [],
          drawn[:6])

    # A lone sample is not a hole, and must still be drawn near its instant.
    lone = [(now, 200.0, 40.0)]
    check("a single-sample track covers its own instant",
          len(skymap.target_marks(rows, {"HOLE": lone}, now)) == 1)
    check("and an hour either side of it, as it always did",
          len(skymap.target_marks(rows, {"HOLE": lone}, now + 1800)) == 1)
    check("but not a day later",
          skymap.target_marks(rows, {"HOLE": lone}, now + 86400) == [])

    # A rise on another night has to be readable as one. The tick's label
    # named a bare clock time, so tomorrow's rise read as tonight's.
    def _at(ts):
        return datetime.datetime.fromtimestamp(ts, datetime.timezone.utc)

    fmt = lambda ts: _at(ts).strftime("%H:%M")
    fmtdt = lambda ts: _at(ts).strftime("%Y-%m-%d %H:%M")

    svg = skymap.render_svg(after, None, size=400, localt=fmt, localdt=fmtdt)
    check("a rise on the following night is labelled with its date",
          fmtdt(tomorrow[0][0]) in svg, svg[-300:])
    # Well before the run starts, so this is a tick and not a clamped dot,
    # and still the same calendar day.
    soon = skymap.target_marks(rows, {"HOLE": track}, tonight[0][0] - 7200)
    check("a rise later today is a tick too", soon and not soon[0]["up"], soon)
    svg = skymap.render_svg(soon, None, size=400, localt=fmt, localdt=fmtdt)
    check("and stays a plain clock time, with no date to read past",
          fmt(tonight[0][0]) in svg and fmtdt(tonight[0][0]) not in svg,
          svg[-300:])


def test_marks_are_filtered_by_the_site_they_are_given():
    """target_marks must judge a position against the site it is handed.

    render_svg() draws the wedges of the site it is given; target_marks()
    once took no site at all and filtered every marker against the default.
    For the live board those are the same object, L01, and nothing shows --
    but a map drawn for a variant of L01 (a test's hard sector, a wedge
    under consideration) would hatch the variant's limits while suppressing
    markers by the real ones.
    """
    now = 1_760_000_000.0
    rows = [{"desig": "S1", "mask_flags": [], "vmag": 19.0, "score": 80}]

    def at(az, alt, site):
        track = [(now - 60, az, alt), (now + 60, az, alt)]
        return skymap.target_marks(rows, {"S1": track}, now, site)

    base = config.SITE
    # Azimuth 300 at 40 degrees is inside L01's keep-out wedge -- the same
    # position test_keepout_wedge uses to prove nothing is plotted there.
    check("the position chosen really is blocked for L01",
          at(300.0, 40.0, None) == [], at(300.0, 40.0, None))

    open_sky = dataclasses.replace(base, id=901, obscode="Z91",
                                   keepout_wedges=())
    got = at(300.0, 40.0, open_sky)
    check("a site with no wedge there draws the target",
          len(got) == 1 and got[0]["up"], got)

    # And the other way: a wedge L01 does not have must be honoured.
    walled = dataclasses.replace(base, id=902, obscode="Z92",
                                 keepout_wedges=((160.0, 200.0, 70.0,
                                                  "a hill to the south"),))
    check("the same position is open for L01 in the south",
          len(at(180.0, 40.0, None)) == 1, at(180.0, 40.0, None))
    check("but a site walled to the south drops it",
          at(180.0, 40.0, walled) == [], at(180.0, 40.0, walled))

    # The advisory ring follows the given site's horizon mask, not L01's.
    idx = int(observability.sector_index(180.0))
    mask = list(base.horizon_mask)
    a0, a1, _minalt, _hard, _why = mask[idx]
    mask[idx] = (a0, a1, 60.0, "soft", "test fog")
    foggy = dataclasses.replace(base, id=903, obscode="Z93",
                                horizon_mask=tuple(mask))
    plain = at(180.0, 40.0, None)
    check("L01 does not ring a clear southern position",
          plain and not plain[0]["mask"], plain)
    hazed = at(180.0, 40.0, foggy)
    check("a site whose south is poor rings the same position",
          hazed and hazed[0]["mask"], hazed)

    # The lookahead tick is filtered by the site too, not just the dot.
    rising = [(now + 600, 300.0, 40.0), (now + 1200, 300.0, 41.0)]
    l01 = skymap.target_marks(rows, {"S1": rising}, now - 7200)
    check("a tick toward L01's wedge is suppressed for L01", l01 == [], l01)
    other = skymap.target_marks(rows, {"S1": rising}, now - 7200, open_sky)
    check("and offered to a site that can point there",
          len(other) == 1 and not other[0]["up"], other)


def test_skymap_orientation():
    """North up, east right, south down, west left.

    The ground truth is geographic: Trieste lies at bearing 3.0 deg true from
    L01, 41 km away, so it must land essentially at the top of the disc. Any
    mirrored or rotated projection fails this.
    """
    size, cx, cy, radius = 400, 200.0, 200.0, 180.0
    horizon = [("N", 0, cx, cy - radius), ("E", 90, cx + radius, cy),
               ("S", 180, cx, cy + radius), ("W", 270, cx - radius, cy)]
    for name, az, ex, ey in horizon:
        x, y = skymap.project(az, 0.0, cx, cy, radius)
        check(f"{name} (az {az}) projects to the expected edge",
              abs(x - ex) < 1e-6 and abs(y - ey) < 1e-6, f"got {x:.2f},{y:.2f}")

    tx, ty = skymap.project(3.0, 0.0, cx, cy, radius)
    check("Trieste at bearing 3.0 deg lands at the top of the disc",
          abs(tx - cx) < radius * 0.06 and ty < cy - radius * 0.99,
          f"got {tx:.1f},{ty:.1f} vs centre {cx},{cy}")

    zx, zy = skymap.project(123.0, 90.0, cx, cy, radius)
    check("zenith lands on the centre at any azimuth",
          abs(zx - cx) < 1e-9 and abs(zy - cy) < 1e-9, f"got {zx},{zy}")

    # Radius linear in altitude: 45 deg must sit exactly half way out.
    hx, hy = skymap.project(90.0, 45.0, cx, cy, radius)
    check("altitude 45 sits half way to the rim",
          abs((hx - cx) - radius / 2) < 1e-6, f"got {hx - cx:.3f}")

    # East on the RIGHT is the map convention, the mirror of a planisphere.
    ex, _ = skymap.project(90.0, 0.0, cx, cy, radius)
    wx, _ = skymap.project(270.0, 0.0, cx, cy, radius)
    check("east is right of west (map convention, not planisphere)",
          ex > cx > wx, f"east {ex:.1f}, west {wx:.1f}")


def test_skymap_mask_wedges():
    """Every sector wedge must cover the sector it claims, and no other."""
    svg = skymap.render_svg([], None, size=400)
    for name in config.SITE.sector_names:
        check(f"{name} wedge present in the map",
              f">{name} &mdash;" in svg or f">{name}</text>" in svg)

    idx = {n: i for i, n in enumerate(config.SITE.sector_names)}
    for name, az in [("N", 0), ("NE", 45), ("E", 90), ("SE", 135),
                     ("S", 180), ("SW", 225), ("W", 270), ("NW", 315)]:
        got = int(observability.sector_index(az))
        check(f"azimuth {az:3d} falls in sector {name}", got == idx[name],
              f"got {config.SITE.sector_names[got]}")

    # Sector boundaries: 337.5 is the first degree of N, 22.5 the first of NE.
    check("337.5 is the start of the north sector",
          int(observability.sector_index(337.5)) == 0)
    check("22.5 is the start of the north-east sector",
          int(observability.sector_index(22.5)) == 1)


def test_moon_exclusion_locus():
    """The lunar ring must be a true constant-separation locus.

    A fixed angular radius is not a fixed radius on this projection, so
    drawing a plain circle would be wrong away from the zenith. Every sampled
    point has to sit at exactly MOON_SEP_MIN from the moon.
    """
    for alt, az in [(70.0, 10.0), (35.0, 200.0), (5.0, 300.0)]:
        bearings = [360.0 * k / 72 for k in range(72)]
        alts, azs = observability.offset_position(
            alt, az, config.SITE.moon_sep_min, bearings)
        seps = observability.angular_separation(alt, az, np.array(alts),
                                                np.array(azs))
        worst = float(np.abs(seps - config.SITE.moon_sep_min).max())
        check(f"locus around alt={alt:.0f} is exactly "
              f"{config.SITE.moon_sep_min:.0f} deg wide", worst < 1e-8,
              f"worst error {worst:.2e} deg")

    # Radius is linear in zenith distance, so distance from the CENTRE is the
    # one thing the projection preserves. A locus around the zenith therefore
    # really is a circle, and the distortion grows toward the horizon -- which
    # is exactly where the moon usually sits when it matters.
    cx = cy = 200.0
    radius = 180.0
    bearings = [360.0 * k / 72 for k in range(72)]

    def projected_spread(moon_alt):
        alts, azs = observability.offset_position(
            moon_alt, 0.0, config.SITE.moon_sep_min, bearings)
        mx, my = skymap.project(0.0, moon_alt, cx, cy, radius)
        d = []
        for a_l, a_z in zip(list(alts), list(azs)):
            x, y = skymap.project(a_z, a_l, cx, cy, radius)
            d.append(((x - mx) ** 2 + (y - my) ** 2) ** 0.5)
        return max(d) - min(d)

    check("locus around the zenith projects to a true circle",
          projected_spread(88.0) < 0.1, f"spread {projected_spread(88.0):.2f} px")
    check("locus near the horizon is emphatically not a circle",
          projected_spread(10.0) > 10.0,
          f"spread only {projected_spread(10.0):.2f} px")
    check("distortion grows as the moon drops",
          projected_spread(10.0) > projected_spread(30.0)
          > projected_spread(60.0) > projected_spread(88.0))


def test_skymap_marks():
    """A target is a dot only when the ephemeris covers this instant."""
    now = 1_760_000_000.0
    track = [(now - 3600, 100.0, 30.0), (now, 110.0, 40.0),
             (now + 3600, 120.0, 50.0)]
    rows = [{"desig": "TEST01", "mask_flags": [],
             "vmag": 19.0, "score": 80}]

    up = skymap.target_marks(rows, {"TEST01": track}, now)
    check("target inside its ephemeris span is drawn as a dot",
          len(up) == 1 and up[0]["up"] and abs(up[0]["alt"] - 40.0) < 1e-6,
          up)

    # Six hours before the first row: not up, so a rim tick, not a dot at the
    # first row's position. Plotting the nearest row regardless is how a map
    # ends up showing the night's targets in the afternoon.
    early = skymap.target_marks(rows, {"TEST01": track}, now - 6 * 3600)
    check("target outside its span becomes a rim tick",
          len(early) == 1 and not early[0]["up"]
          and early[0]["rise_ts"] == now - 3600, early)

    after = skymap.target_marks(rows, {"TEST01": track}, now + 6 * 3600)
    check("target whose night is over is dropped entirely", after == [], after)

    # The map's ring is judged where the object is NOW, not from the stored
    # peak flag -- the peak deliberately prefers clean sky, so a peak-derived
    # ring would stay dark even for a target sitting in the light dome.
    # South-west, not north: the whole northern sector below 70 deg is inside
    # the keep-out wedge now, where targets are removed rather than ringed.
    # The SW sector is soft-masked below 30 deg and clear of the wedge, so it
    # still exercises the ring.
    poor = [(now - 60, 225.0, 20.0), (now + 60, 225.0, 20.0)]
    got = skymap.target_marks(
        [dict(rows[0], mask_flags=[])], {"TEST01": poor}, now)
    check("target in poor sky is ringed on the map despite a clean peak flag",
          got and got[0]["mask"], got)

    south = [(now - 60, 180.0, 55.0), (now + 60, 180.0, 55.0)]
    clear = skymap.target_marks(
        [dict(rows[0], mask_flags=["azBlocked:N"])], {"TEST01": south}, now)
    check("target in clear sky is not ringed despite a stale peak flag",
          clear and not clear[0]["mask"], clear)


def test_hostile_mpc_data_cannot_reach_the_page():
    """The published board shares an origin with the owner's whole site, so
    nothing scraped from MPC may arrive there as markup or as a live link."""
    import mpchttp
    good = ("C1JHP55  100 2026 09 04.9  21.8863 -14.6396 17.3 "
            "Added Sept. 8.89 UT              3   0.01 18.5  3.975")
    evil = good.replace("C1JHP55", '<img/src=x/onerror=alert(1)>')
    quote = good.replace("C1JHP55", 'x"onmouseover="alert(1)')
    rows = neocp.parse_neocp("\n".join([good, evil, quote]))
    check("only well-formed designations survive parsing",
          [r["desig"] for r in rows] == ["C1JHP55"], rows)

    now = 1_760_000_000.0
    track = [(now - 60, 180.0, 55.0), (now + 60, 180.0, 55.0)]
    bad = '<b x="1">&'
    marks = skymap.target_marks(
        [{"desig": bad, "mask_flags": [], "vmag": 19.0, "score": 80}],
        {bad: track}, now)
    svg = skymap.dynamic_svg(marks)
    check("the sky map escapes a designation wherever it writes one",
          marks and bad not in svg and "&lt;b x=&quot;1&quot;&gt;&amp;" in svg)

    link = ephemeris.mpc_link
    check("scraped MPC links are upgraded to https",
          link("http://cgi.minorplanetcenter.net/cgi-bin/x.cgi?Obj=A")
          == "https://cgi.minorplanetcenter.net/cgi-bin/x.cgi?Obj=A")
    check("and anything not on MPC is dropped",
          link("javascript:alert(1)") is None
          and link("https://evil.example/x") is None
          and link(" JavaScript:alert(1)") is None and link(None) is None)
    cached = ephemeris.from_lines(
        "C1JHP55", [], "http://cgi.minorplanetcenter.net/cgi-bin/o.cgi",
        "javascript:alert(1)", "https://evil.example/obs")
    check("links from an older cache are cleaned on the way back in",
          cached.offsets_url == "https://cgi.minorplanetcenter.net/cgi-bin/o.cgi"
          and cached.map_url is None and cached.observations_url is None)
    check("no plain-http host may be fetched",
          not any(h.startswith("http://") for h in config.ALLOWED_HOSTS))

    class _R:
        status_code, headers, content = 200, {}, b"ok"
        url = "https://evil.example/landing"
    saved = (mpchttp._send, mpchttp._tripped, mpchttp._last_end)
    mpchttp._send = lambda *a, **k: _R()
    mpchttp._tripped = mpchttp._last_end = None
    try:
        try:
            mpchttp.get(config.NEOCP_URL)
            off = False
        except mpchttp.MPCTrouble:
            off = True
        check("a redirect off MPC is refused", off)
        mpchttp._tripped = mpchttp._last_end = None
        _R.url = config.NEOCP_URL
        _R.content = b"x" * (mpchttp.MAX_RESPONSE_BYTES + 1)
        try:
            mpchttp.get(config.NEOCP_URL)
            big = False
        except mpchttp.MPCTrouble:
            big = True
        check("an oversized response is refused", big)
    finally:
        mpchttp._send, mpchttp._tripped, mpchttp._last_end = saved

    import app as appmod
    with appmod.app.test_request_context():
        r = appmod._plain("Unknown target <script>", 404)
    check("error pages that echo the request are plain text",
          r.mimetype == "text/plain" and r.status_code == 404)
    src = open(appmod.__file__, encoding="utf-8").read()
    check("the local server listens on this machine only by default",
          'config.env("HOST", "127.0.0.1")' in src)
    check("no route hands out the plan's path on disk",
          src.count('st.pop("plan_path", None)') >= 2)


def test_altaz_of_the_filled_in_rows_matches_astropy():
    """The rows between MPC's get their altitude and azimuth from their
    position, so that formula is held to astropy over the whole sky."""
    rng = np.random.default_rng(7)
    ts = 1_797_200_000.0
    ras, decs = rng.uniform(0, 360, 300), rng.uniform(-30, 85, 300)
    ref = observability.altaz_batch(ras, decs, ts)
    d_alt, d_az = [], []
    for ra, dec, o in zip(ras, decs, ref):
        if o["alt"] < 15:
            continue
        alt, az = ephemeris.altaz(ra, dec, ts)
        d_alt.append(abs(alt - o["alt"]))
        if o["alt"] < 88:
            d_az.append(abs(((az - o["az"] + 180) % 360) - 180))
    check("filled-in altitude within 0.05 deg of astropy",
          d_alt and max(d_alt) < 0.05, max(d_alt or [0]))
    check("and azimuth within 0.2 deg below 88 deg altitude",
          d_az and max(d_az) < 0.2, max(d_az or [0]))

    # The crosscheck must test MPC, not this code.
    src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "pipeline.py"), encoding="utf-8").read()
    body = src.split("def crosscheck_all")[1]
    check("the crosscheck reads MPC's own row, never a filled-in one",
          't["mpc_row"]' in body and "interp_row" not in body
          and "if not r.derived" in src)


def test_ten_minute_ephemerides_and_their_top_ups():
    """MPC is asked for 30-minute rows, which reach a whole night; the board
    fills in 10-minute rows between them, close to MPC's own."""
    import math
    here = os.path.dirname(os.path.abspath(__file__))
    src = open(os.path.join(here, "ephemeris.py"), encoding="utf-8").read()
    main = src.split("def _post(")[1].split("def parse(")[0]
    check("MPC is asked for 30-minute rows: at 10 its reply ends after ten "
          "hours, often before the night begins",
          '"int": config.EPHEMERIS_INT' in main and config.EPHEMERIS_INT == 1
          and config.MPC_STEP_S == 1800 and config.EPHEMERIS_STEP_S == 600)

    # Recorded 13 December 2026: the fastest target of the night, asked at
    # both steps. Our rows between MPC's 30-minute ones against MPC's own.
    rec = json.load(open(os.path.join(here, "testdata",
                                      "mpc_c46zw91_30_and_10min.json")))
    dense = {r.ts: r for r in ephemeris.from_lines(rec["desig"],
                                                   rec["30"]).rows}
    errs, alts = [], []
    for line in rec["10"]:
        m = ephemeris.Row(line)
        d = dense.get(m.ts)
        if d is None:
            continue
        errs.append(math.hypot(
            (d.ra_deg - m.ra_deg) * math.cos(math.radians(m.dec_deg)),
            d.dec_deg - m.dec_deg) * 3600)
        alts.append(abs(d.alt - m.alt))
    check("the board's rows are every ten minutes",
          len(errs) >= 50 and all(b.ts - a.ts == 600 for a, b in zip(
              sorted(dense.values(), key=lambda r: r.ts)[:6],
              sorted(dense.values(), key=lambda r: r.ts)[1:7])), len(errs))
    check("and within 3 arcsec of MPC's own 10-minute positions",
          errs and max(errs) < 3.0, max(errs or [0]))
    check("with altitude within MPC's whole-degree rounding",
          alts and max(alts) <= 1.0, max(alts or [0]))
    check("the 30-minute reply reaches past the 10-minute one",
          ephemeris.Row(rec["30"][-1]).ts > ephemeris.Row(rec["10"][-1]).ts)

    # A hole (the object below the floor) stays a hole.
    a, b = ephemeris.Row(rec["30"][0]), ephemeris.Row(rec["30"][1])
    far = ephemeris.Row(rec["30"][2]); far.ts = b.ts + 6 * 3600
    filled = ephemeris.densify([a, b, far])
    check("no rows are invented across a hole",
          not any(b.ts < r.ts < far.ts for r in filled)
          and sum(a.ts < r.ts < b.ts for r in filled) == 2)

    now = 1_760_000_000.0
    nt = update_neocp.needs_topup
    base = {"lines": ["x"], "fetched_ts": now - 3600, "last_row_ts": now,
            "error": None}
    check("entries fetched at 10 minutes are fetched again, even empty ones",
          nt(("s", dict(base, eph_step_s=600)), now)
          and nt(("s", dict(base, eph_step_s=600, lines=[])), now))
    check("30-minute entries, old or new, are left alone",
          not nt(("s", dict(base, eph_step_s=1800)), now)
          and not nt(("s", base), now))
    miss = dict(base, eph_step_s=1800, scatteredness=None,
                offsets_url="https://cgi.minorplanetcenter.net/x")
    check("an entry whose offsets came back empty is asked for them again",
          nt(("s", miss), now))
    check("but not within the backoff of the last try",
          not nt(("s", dict(miss, topup_tried_ts=now - 60)), now)
          and nt(("s", dict(miss, topup_tried_ts=now - 3600)), now))
    check("an entry with offsets, or with no offsets link, is left alone",
          not nt(("s", dict(miss, scatteredness=[3, 2])), now)
          and not nt(("s", dict(miss, offsets_url=None)), now))
    check("repairs are rationed per cycle",
          0 < config.EPHEMERIS_TOPUP_PER_CYCLE <= 12)

    usrc = open(os.path.join(here, "update_neocp.py"), encoding="utf-8").read()
    check("a clean cycle clears the last cycle's error",
          'db.clear_meta(conn, "last_error", site=site)' in usrc.split(
              'db.set_meta(conn, "last_update_ok", "1", site=site)')[1][:300])


def test_interpolate_clamps_to_the_right_end():
    """Past the end of a track, clamp to the LAST sample, not the first.

    Falling back to track[0] put a target that had just run off the end of its
    ephemeris back where it was when the ephemeris began -- a day earlier and
    most of the sky away. On the live board A11GP9t read azimuth 112 while it
    was actually near 76.
    """
    t0 = 1_760_000_000.0
    track = [(t0, 100.0, 20.0), (t0 + 1800, 110.0, 30.0), (t0 + 3600, 120.0, 40.0)]

    az, alt = skymap._interpolate(track, t0 + 900)
    check("interpolates inside the track", abs(az - 105.0) < 1e-6
          and abs(alt - 25.0) < 1e-6, (az, alt))

    az, alt = skymap._interpolate(track, t0 + 7200)
    check("past the end clamps to the last sample",
          (az, alt) == (120.0, 40.0), (az, alt))

    az, alt = skymap._interpolate(track, t0 - 7200)
    check("before the start clamps to the first sample",
          (az, alt) == (100.0, 20.0), (az, alt))

    # Azimuth still takes the short way round the wrap.
    wrap = [(t0, 350.0, 30.0), (t0 + 1800, 10.0, 30.0)]
    az, _ = skymap._interpolate(wrap, t0 + 900)
    check("azimuth wraps the short way", abs(az - 0.0) < 1e-6 or abs(az - 360.0) < 1e-6,
          az)


def test_ephemeris_refetched_when_its_window_runs_out():
    """The cache must notice an ephemeris that no longer covers tonight.

    The signature tracks the orbit solution, not the span MPC computed. An
    object attracting no new astrometry was therefore never re-requested, and
    its cached ephemeris silently became last night's -- 15 of 38 observable
    targets on the live board.
    """
    now = 1_760_000_000.0
    target = {"desig": "TEST01", "nobs": 12, "arc_days": 0.5}
    sig = ephemeris.signature(target)
    full = {"offsets": [], "obs_codes": {}, "fetched_ts": now - 600,
            "last_row_ts": now + 6 * 3600,
            "cache_schema": ephemeris.CACHE_SCHEMA}

    check("a covering ephemeris is left alone",
          not update_neocp.needs_refetch((sig, full), target, now))
    check("no cache entry means fetch",
          update_neocp.needs_refetch(None, target, now))
    check("a changed solution means fetch",
          update_neocp.needs_refetch(("99|9.9", full), target, now))

    # The case that was silently broken.
    ended = dict(full, last_row_ts=now - 14 * 3600, fetched_ts=now - 20 * 3600)
    check("an ephemeris whose window has ended is refetched",
          update_neocp.needs_refetch((sig, ended), target, now))

    # ...but not on every cycle, or an object that never rises again would be
    # requested forever: a fresh fetch would also end in the past.
    just_tried = dict(ended, fetched_ts=now - 60)
    check("but not again within the backoff",
          not update_neocp.needs_refetch((sig, just_tried), target, now))
    later = dict(ended, fetched_ts=now - config.EPHEMERIS_REFETCH_BACKOFF_S - 60)
    check("and is retried once the backoff expires",
          update_neocp.needs_refetch((sig, later), target, now))

    # Entries cached before these fields existed must backfill exactly once.
    old = {"offsets": [], "obs_codes": {}}
    check("entries predating the coverage fields are refetched once",
          update_neocp.needs_refetch((sig, old), target, now))

    # An object MPC returned nothing for must not spin.
    empty = dict(full, last_row_ts=None)
    check("an empty ephemeris does not spin the fetcher",
          not update_neocp.needs_refetch((sig, empty), target, now))


def _fake_eph(n=12, rising=True):
    """A synthetic ephemeris arc for the altitude plot."""
    base = 1_760_000_000.0
    out = []
    for i in range(n):
        r = ephemeris.Row(SAMPLE_EPH)
        r.ts = base + i * 1800
        frac = i / (n - 1)
        r.alt = 25.0 + 55.0 * (frac if rising else (1.0 - frac))
        r.moon_alt = -20.0 - 30.0 * frac
        r.sun_alt = -30.0
        r.moon_dist = 95.0
        out.append(r)
    return out


def test_priority_bump_is_fully_gone():
    """The manual up/down adjustment is removed everywhere, not just the UI.

    The arrows never worked in the default chronological view -- that sort key
    ignores the bump -- so a click stored a number and moved nothing. Removing
    only the buttons would have left ten stored values still skewing the
    by-value ordering, unreachable and invisible.
    """
    rows = [
        dict(desig="A", observable=True, score_total=2.0, priority_bump=0.0),
        dict(desig="B", observable=True, score_total=1.0, priority_bump=99.0),
    ]
    order = [r["desig"] for r in ranking.sort_targets(rows, "score")]
    check("a stored bump cannot reorder the by-value view",
          order == ["A", "B"], order)

    check("the sort key ignores the bump entirely",
          ranking.sort_key_score(rows[1]) == ranking.sort_key_score(
              dict(rows[1], priority_bump=0.0)))

    src = open(os.path.join(os.path.dirname(__file__), "app.py")).read()
    check("nothing in the app writes a bump",
          "priority_bump" not in src, "app.py still mentions priority_bump")
    check("and no longer handles up/down",
          '"up", "down"' not in src and "'up', 'down'" not in src)

    tpl = open(os.path.join(os.path.dirname(__file__),
                            "templates", "_rows.html")).read()
    check("the arrows are gone from the table",
          'value="up"' not in tpl and 'value="down"' not in tpl)
    check("the value column shows the bare score",
          "priority_bump" not in tpl, "template still reads priority_bump")

    # The column lived on observer_state, which went with accounts. An old
    # database keeps that table untouched; a new one never creates it.
    check("no table the board creates has the column",
          "priority_bump" not in db.SCHEMA and "observer_state" not in db.SCHEMA)


def test_offsets_parse_with_the_fast_motion_flag():
    """MPC appends ! or !! after the ephemeris number on fast movers.

    The pattern used to anchor `$` straight after the digits, so every line of
    a fast mover's offsets page failed and the object was recorded as having
    no uncertainty data. On a live board that was 40 of 103 objects, median
    motion 17.6 "/min against 2.4 for those that parsed -- the uncertainty was
    being stripped from exactly the objects whose uncertainty matters.

    Lines below are copied verbatim from ZTF10G9's page.
    """
    page = "\n".join([
        "      +0      +0      Ephemeris #    1 !!",
        "   +6581   +4822      Ephemeris #    2 !!",
        "   -2327   -1517      Ephemeris #    3 !!",
        "  +11175   +7757      Ephemeris #    4 !!",
    ])
    got = [(int(a), int(b)) for a, b in ephemeris._OFFSET_RE.findall(page)]
    check("all four flagged lines parse", len(got) == 4, got)
    check("values are read correctly",
          got[:2] == [(0, 0), (6581, 4822)], got[:2])

    # The unflagged and single-! forms must keep working.
    for line, want in (
            ("   +6581   +4822      Ephemeris #    2", (6581, 4822)),
            ("   +6581   +4822      Ephemeris #    2 !", (6581, 4822)),
            ("   -2327   -1517      Ephemeris #    3 !! ", (-2327, -1517))):
        m = ephemeris._OFFSET_RE.findall(line)
        check("parses %r" % line[-12:].strip(),
              m and (int(m[0][0]), int(m[0][1])) == want, m)

    # Header and decoration must still be ignored.
    check("a line without an ephemeris number is ignored",
          ephemeris._OFFSET_RE.findall("   +1   +2   some other text") == [])

    spread = ephemeris.spread(got)
    check("spread over the real ZTF10G9 sample is enormous",
          spread == (13502, 9274), spread)
    check("and a cloud that size dwarfs the telescope's field",
          spread[0] > config.SITE.fov_arcsec * 4,
          "%d\" vs %d\" field" % (spread[0], config.SITE.fov_arcsec))


def test_cache_schema_forces_one_refetch():
    """Bumping the payload schema must invalidate every cached entry once.

    Without it a parser fix never reaches objects already cached: their
    signature does not change until new astrometry arrives, so they keep
    serving the wrong result indefinitely.
    """
    now = 1_760_000_000.0
    target = {"desig": "T1", "nobs": 12, "arc_days": 0.5}
    sig = ephemeris.signature(target)
    current = {"offsets": [], "obs_codes": {}, "fetched_ts": now - 600,
               "last_row_ts": now + 3600,
               "cache_schema": ephemeris.CACHE_SCHEMA}
    check("an entry at the current schema is left alone",
          not update_neocp.needs_refetch((sig, current), target, now))

    old = dict(current, cache_schema=ephemeris.CACHE_SCHEMA - 1)
    check("an entry at an older schema is refetched",
          update_neocp.needs_refetch((sig, old), target, now))

    missing = {k: v for k, v in current.items() if k != "cache_schema"}
    check("an entry predating the field entirely is refetched",
          update_neocp.needs_refetch((sig, missing), target, now))

    # Adding a payload key without bumping the schema is the failure this
    # guards against, and it is silent: an entry cached at the old schema
    # passes every other test, is never refetched, and simply lacks the new
    # data forever. Measured live when gap_fill_lines was introduced -- 106 of
    # 114 objects kept a gapped altitude plot with nothing to indicate why.
    at_2 = dict(current, cache_schema=2)
    check("an entry cached before gap_fill_lines existed is refetched",
          update_neocp.needs_refetch((sig, at_2), target, now),
          "schema is %d; a payload at 2 has no gap_fill_lines"
          % ephemeris.CACHE_SCHEMA)
    check("the schema is past 2, so gap-fill data actually reaches objects",
          ephemeris.CACHE_SCHEMA > 2, ephemeris.CACHE_SCHEMA)

    # Every key _fetch_object writes should be one the staleness test knows
    # about, either by name or by the schema having moved since it was added.
    src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "update_neocp.py")).read()
    aux = src.split("def _fetch_object")[1].split("def _run_site")[0]
    written = set(re.findall(r'^\s+"(\w+)":', aux, re.M))
    expected = {"lines", "gap_fill_lines", "fetched_ts", "eph_step_s", "last_row_ts",
                "cache_schema", "offsets_url", "map_url", "observations_url",
                "offsets", "scatteredness", "observed_from_site",
                "discovery_code", "obs_codes", "obs_records", "error"}
    check("the payload's keys are the ones this test knows about",
          written == expected, sorted(written ^ expected))

    # Same guard again for obs_records, and it matters more here than it did
    # for gap_fill_lines: a gapped altitude plot can be repaired by refetching
    # whenever anyone notices, but astrometry cannot. MPC stops serving an
    # object's records once it leaves NEOCP, and 17 of 77 objects left
    # overnight between the two nights measured in ds42.md. An entry that
    # never refetches is a night of astrometry lost permanently.
    at_3 = dict(current, cache_schema=3)
    check("an entry cached before obs_records existed is refetched",
          update_neocp.needs_refetch((sig, at_3), target, now),
          "schema is %d; a payload at 3 has no obs_records"
          % ephemeris.CACHE_SCHEMA)
    check("the schema is past 3, so astrometry actually reaches objects",
          ephemeris.CACHE_SCHEMA > 3, ephemeris.CACHE_SCHEMA)


PREVDES_FIXTURE = """
<html><body><a name="prev"></a>
<ul>
<li>2026 RR<sub>39</sub> = 6JD1C21 (Sept. 16.48 UT) [see <a
    href="/mpec/K26/K26S09.html">MPEC 2026-S09</a>]
<li>2026 RS<sub>39</sub> = P22pRQ8 (Sept. 16.49 UT)
<li>ZTF10GC = SK000cT (Sept. 16.62 UT)
<li>A11GXkI was not a minor planet (Sept. 16.30 UT)
<li>S06001 was not confirmed (Sept. 15.90 UT)
<li>P99xxxx does not exist (Sept. 15.10 UT)
<li>Q88yyyy was suspected artificial (Sept. 14.80 UT)
</ul></body></html>
"""


def test_prevdes_parsing_keeps_what_ground_truth_needs():
    """MPC's archive, parsed for more than "it resolved".

    "confirmed" alone cannot answer the question ds42 is asked: a main-belt
    asteroid that lands on NEOCP is confirmed too. The permanent designation
    is what lets an orbit be looked up later and the object classified, so
    losing it means the archive records that something resolved without
    recording what it was.

    Note which side is which. An entry reads "2026 RR39 = 6JD1C21" -- the
    permanent designation on the LEFT, the NEOCP tracklet on the right -- and
    an entry can also link two tracklets with no permanent designation at all.
    """
    import neocp_history as H

    got = H.parse_prevdes(PREVDES_FIXTURE)

    check("a designated object keeps its designation",
          got["6JD1C21"]["linked_desig"] == "2026 RR39", got.get("6JD1C21"))
    check("and its MPEC", got["6JD1C21"]["mpec"] == "MPEC 2026-S09")
    check("the designation is found however the entry is ordered",
          got["P22pRQ8"]["linked_desig"] == "2026 RS39")
    check("an entry with no MPEC still resolves",
          got["P22pRQ8"]["status"] == "confirmed"
          and got["P22pRQ8"]["mpec"] is None)
    check("the permanent designation is itself lookupable",
          got["2026 RR39"]["status"] == "confirmed")

    # Two tracklets of the same object. Confirmed, but nothing is designated,
    # so there is no orbit to look up and no NEO verdict to reach.
    check("a tracklet merge confirms both sides",
          got["ZTF10GC"]["status"] == "confirmed"
          and got["SK000cT"]["status"] == "confirmed")
    check("but claims no designation for either",
          got["ZTF10GC"]["linked_desig"] is None
          and got["SK000cT"]["linked_desig"] is None)

    for d, st in (("A11GXkI", "not_minor_planet"), ("S06001", "not_confirmed"),
                  ("P99xxxx", "does_not_exist"),
                  ("Q88yyyy", "suspected_artificial")):
        check("%s -> %s" % (d, st), got[d]["status"] == st, got.get(d))
    check("a negative outcome designates nothing",
          all(got[d]["linked_desig"] is None
              for d in ("A11GXkI", "S06001", "P99xxxx", "Q88yyyy")))

    check("a page with no archive list yields nothing, rather than raising",
          H.parse_prevdes("<html><body>nothing here</body></html>") == {})


def test_archived_run_import():
    """Reconstructing past polls from the ds42 run archive.

    The history poller only started when it was deployed, and MPC keeps no
    archive of past NEOCP listings -- so those nights exist only where
    something else happened to record them. The ds42 runs did.

    Two daily samples are not five-minute polling, which is why every row is
    flagged: anything reasoning about cadence, or reading a column the
    archive never held, has to be able to exclude them.
    """
    import tempfile

    import neocp_history as H

    prev = H.DB_PATH
    H.DB_PATH = os.path.join(tempfile.mkdtemp(), "neocp_history.db")
    try:
        con = H.ensure_db()
        cols = {r[1] for r in con.execute("PRAGMA table_info(snapshots)")}
        check("snapshots can be flagged retrospective",
              "retrospective" in cols)

        meta = {"P12aaaa": {"score": 100, "vmag": 20.1, "nobs": 3, "arc": 0.02},
                "P12bbbb": {"score": 77, "vmag": 21.4, "nobs": 6, "arc": 0.05}}
        ts = "2026-09-15T01:19:47+00:00"
        rows, tracked = H.import_archived_run(con, "2026-09-15", meta, ts)
        check("one snapshot per object", rows == 2, rows)
        check("and each is tracked as an object", tracked == 2, tracked)

        got = con.execute("SELECT desig, score, vmag, nobs, arc_days, "
                          "retrospective, ra_deg FROM snapshots "
                          "ORDER BY desig").fetchall()
        check("what the archive held comes across",
              got[0][1] == 100 and abs(got[0][2] - 20.1) < 1e-9
              and got[0][3] == 3)
        check("every row is flagged retrospective",
              all(r[5] == 1 for r in got))
        check("a column the archive never held stays NULL",
              all(r[6] is None for r in got))

        # Re-running must not double the history.
        again = H.import_archived_run(con, "2026-09-15", meta, ts)
        check("importing the same night twice is a no-op", again == (0, 0),
              again)
        check("still one poll", con.execute(
            "SELECT count(DISTINCT snapshot_ts) FROM snapshots"
        ).fetchone()[0] == 1)

        # A later night must extend last_seen, not rewrite first_seen.
        later = "2026-09-16T14:34:00+00:00"
        H.import_archived_run(con, "2026-09-16", {"P12aaaa": meta["P12aaaa"]},
                              later)
        row = con.execute("SELECT first_seen_ts, last_seen_ts FROM objects "
                          "WHERE desig='P12aaaa'").fetchone()
        check("first seen stays at the earliest night", row[0] == ts, row)
        check("last seen moves to the latest", row[1] == later, row)
        check("two polls now", con.execute(
            "SELECT count(DISTINCT snapshot_ts) FROM snapshots"
        ).fetchone()[0] == 2)

        # Out of order: an older night imported afterwards must still win
        # first_seen, or an object looks younger than it is.
        older = "2026-09-14T00:00:00+00:00"
        H.import_archived_run(con, "2026-09-14", {"P12aaaa": meta["P12aaaa"]},
                              older)
        row = con.execute("SELECT first_seen_ts, last_seen_ts FROM objects "
                          "WHERE desig='P12aaaa'").fetchone()
        check("an older night imported later still wins first_seen",
              row[0] == older and row[1] == later, row)
        con.close()
    finally:
        H.DB_PATH = prev


def test_history_page_survives_missing_columns():
    """A NULL in any polled column must not take /history down.

    NEOCP omits columns for an object it knows little about, and a snapshot
    reconstructed from an archive carries only the fields that archive kept --
    a retrospective row has no not_seen_days at all. Jinja's format filter
    raises TypeError on None, so one missing number became a 500 for the whole
    page. It did, in production, the moment the archived runs were imported.
    """
    import importlib
    import tempfile

    import app as appmod
    import neocp_history as H

    prev_db, prev_hist = config.DB_PATH, H.DB_PATH
    d = tempfile.mkdtemp()
    config.DB_PATH = os.path.join(d, "targets.db")
    H.DB_PATH = os.path.join(d, "neocp_history.db")
    try:
        importlib.reload(appmod)
        con = H.ensure_db()
        now = H._now()
        # One fully-populated object, and one with every optional column NULL
        # -- which is exactly the shape import_archived_run writes.
        con.execute("INSERT INTO objects (desig, first_seen_ts, last_seen_ts) "
                    "VALUES ('FULL', ?, ?)", (now, now))
        con.execute("INSERT INTO objects (desig, first_seen_ts, last_seen_ts, "
                    "retrospective) VALUES ('SPARSE', ?, ?, 1)", (now, now))
        con.execute("INSERT INTO snapshots (desig, snapshot_ts, score, vmag, "
                    "nobs, arc_days, not_seen_days) "
                    "VALUES ('FULL', ?, 100, 20.1, 5, 0.03, 0.4)", (now,))
        con.execute("INSERT INTO snapshots (desig, snapshot_ts, score, vmag, "
                    "nobs, arc_days, retrospective) "
                    "VALUES ('SPARSE', ?, 77, 21.4, 6, 0.05, 1)", (now,))
        con.commit()
        con.close()

        c = appmod.app.test_client()
        r = c.get("/history")
        check("/history renders with a NULL in a formatted column",
              r.status_code == 200, r.status_code)
        check("/history/rows too", c.get("/history/rows").status_code == 200)
        body = r.data.decode()
        check("the sparse row is shown, not skipped", "SPARSE" in body)
        check("and its missing value reads as a dash", "&mdash;" in body
              or "\u2014" in body)
        check("the complete row still formats normally", "0.40" in body)
    finally:
        config.DB_PATH, H.DB_PATH = prev_db, prev_hist
        importlib.reload(appmod)


def test_target_history_section_survives_missing_columns():
    """The same NULL must not take a TARGET page down either.

    /history was fixed for this; the per-object history table on target.html
    is a second template with the same unguarded formats, and it was missed.
    Found on deploy: 65 of the 123 objects on the live board had at least one
    snapshot with no hmag or not_seen_days, so more than half the detail
    pages answered 500 while /history itself was fine.

    Both columns are exercised here, because they are NULL together in the
    real data and guarding only one would still leave the page down.
    """
    import importlib
    import tempfile

    import app as appmod
    import neocp_history as H

    prev_db, prev_hist = config.DB_PATH, H.DB_PATH
    d = tempfile.mkdtemp()
    config.DB_PATH = os.path.join(d, "targets.db")
    H.DB_PATH = os.path.join(d, "neocp_history.db")
    try:
        conn = db.connect(config.DB_PATH)
        db.init(conn)
        now = time.time()
        conn.execute(
            "INSERT INTO targets (desig, score, vmag, hmag, nobs, arc_days,"
            " not_seen_days, observable, score_total, discard_reasons,"
            " max_alt, max_alt_az, max_alt_ts, exposure_min, frames,"
            " frame_sec, frame_motion, window_minutes, cur_alt, cur_az,"
            " cur_motion, cur_moon_dist, cur_vmag, cur_sun_alt, cur_ts,"
            " window_start_ts, window_end_ts, incl, q, e)"
            " VALUES ('NULLHIST', 88, 20.1, 22.4, 3, 0.9, 0.4, 1, 3.2, '[]',"
            f" 61.0, 180.0, {now + 3600}, 20.5, 36, 30, 1.4, 120.0, 55.0,"
            f" 175.0, 1.4, 55.0, 20.1, -20.0, {now}, {now}, {now + 7200},"
            " 12.5, 0.9, 0.6)")
        conn.commit()
        conn.close()

        con = H.ensure_db()
        hnow = H._now()
        con.execute("INSERT INTO objects (desig, first_seen_ts, last_seen_ts) "
                    "VALUES ('NULLHIST', ?, ?)", (hnow, hnow))
        # One complete snapshot and one missing exactly what the archived runs
        # do not carry -- the shape that broke the page.
        con.execute("INSERT INTO snapshots (desig, snapshot_ts, score, vmag, "
                    "nobs, arc_days, hmag, not_seen_days) "
                    "VALUES ('NULLHIST', ?, 100, 20.1, 5, 0.03, 22.0, 0.40)",
                    (hnow,))
        con.execute("INSERT INTO snapshots (desig, snapshot_ts, score, vmag, "
                    "nobs, arc_days, retrospective) "
                    "VALUES ('NULLHIST', ?, 77, 21.4, 6, 0.05, 1)", (hnow,))
        con.commit()
        con.close()

        importlib.reload(appmod)
        r = appmod.app.test_client().get("/target/NULLHIST")
        check("a target page renders with NULL hmag and not_seen_days",
              r.status_code == 200, r.status_code)
        body = r.data.decode()
        check("the sparse snapshot is shown rather than skipped",
              "21.4" in body)
        check("its missing values read as a dash",
              "&mdash;" in body or "—" in body)
        check("the complete snapshot still formats normally",
              "22.0" in body and "0.40" in body)
    finally:
        config.DB_PATH, H.DB_PATH = prev_db, prev_hist
        importlib.reload(appmod)


def test_history_backfill_and_resolution():
    """Backfill recovers labels that already exist, and never overwrites.

    ds42 scored objects before this history existed, and MPC's archive still
    lists their outcomes -- so those labels are recoverable rather than lost.
    But a resolved_at means "when we learned this", so a later pass must not
    rewrite it.
    """
    import tempfile

    import neocp_history as H

    prev = H.DB_PATH
    H.DB_PATH = os.path.join(tempfile.mkdtemp(), "neocp_history.db")
    try:
        con = H.ensure_db()
        mode = con.execute("PRAGMA journal_mode").fetchone()[0]
        check("the history database uses WAL, like targets.db",
              mode.lower() == "wal", mode)

        cols = {r[1] for r in con.execute("PRAGMA table_info(objects)")}
        for c in ("linked_desig", "mpec", "is_neo", "perihelion_au",
                  "retrospective"):
            check("objects has %s" % c, c in cols)

        scored = ["6JD1C21", "P22pRQ8", "A11GXkI", "P12unknown"]
        entries = H.parse_prevdes(PREVDES_FIXTURE)
        inserted = 0
        now = H._now()
        known = {r[0] for r in con.execute("SELECT desig FROM objects")}
        for d in scored:
            if d not in known:
                con.execute("INSERT INTO objects (desig, first_seen_ts, "
                            "last_seen_ts, status, retrospective) "
                            "VALUES (?,?,?,'pending',1)", (d, now, now))
                inserted += 1
        con.commit()
        check("every scored object is tracked", inserted == 4)

        n = H.apply_resolutions(con, entries, now)
        check("the three the archive knows are resolved", n == 3, n)

        rows = {r[0]: r for r in con.execute(
            "SELECT desig, status, linked_desig, mpec, resolved_at, "
            "retrospective FROM objects")}
        check("a designated object records what it became",
              rows["6JD1C21"][2] == "2026 RR39" and rows["6JD1C21"][3]
              == "MPEC 2026-S09")
        check("a negative outcome is recorded as such",
              rows["A11GXkI"][1] == "not_minor_planet")
        check("an object the archive has never heard of stays pending",
              rows["P12unknown"][1] == "pending"
              and rows["P12unknown"][4] is None)
        check("backfilled rows are flagged retrospective",
              all(rows[d][5] == 1 for d in scored))

        # Re-running must be inert: resolved_at is when we learned, not when
        # we last looked.
        first_seen_at = rows["6JD1C21"][4]
        again = H.apply_resolutions(con, entries, "2099-01-01T00:00:00+00:00")
        after = con.execute("SELECT resolved_at FROM objects WHERE desig="
                            "'6JD1C21'").fetchone()[0]
        # Zero, not three: the default pass only looks at objects still
        # pending, so already-resolved ones are not even considered.
        check("a second pass resolves nothing new", again == 0, again)
        check("and does not rewrite when we learned it",
              after == first_seen_at, (first_seen_at, after))
        con.close()
    finally:
        H.DB_PATH = prev


def test_nothing_served_reaches_the_retired_tables():
    """Accounts and observatory switching are gone, and so is every way in.

    A database from before their removal still holds users (usernames, email
    addresses, password hashes), observer_state, sites, site_members and
    site_settings. They are left untouched rather than migrated away, so the
    guarantee has to come from the other side: no route reads them, no route
    hands out a database file, and the routes that wrote them are gone.

    The history's raw-database download went too. It sat behind a sign-in
    for bandwidth rather than secrecy -- it is public MPC data, and grows to
    gigabytes -- and with no sign-in left it would have been an anonymous
    endpoint handing out the whole file. The CSV carries the same data and
    stays open.
    """
    import importlib
    import tempfile

    import app as appmod

    prev_db = config.DB_PATH
    config.DB_PATH = os.path.join(tempfile.mkdtemp(), "targets.db")
    try:
        conn = db.connect(config.DB_PATH)
        # The retired tables as an old deployment has them, each carrying a
        # canary that must never appear in a response.
        conn.executescript("""
            CREATE TABLE users (id INTEGER PRIMARY KEY, username TEXT,
                email TEXT, password_hash TEXT, is_admin INTEGER);
            INSERT INTO users VALUES (1, 'canaryuser', 'canary@example.org',
                '$argon2id$canaryhash', 1);
            CREATE TABLE observer_state (desig TEXT, user_id INTEGER,
                observed INTEGER, note TEXT, PRIMARY KEY (desig, user_id));
            INSERT INTO observer_state VALUES ('CANARY1', 1, 1, 'canarynote');
            CREATE TABLE sites (id INTEGER PRIMARY KEY, obscode TEXT,
                name TEXT);
            INSERT INTO sites VALUES (2, 'Q99', 'Canary Site');
        """)
        db.init(conn)
        conn.execute(
            "INSERT INTO targets (site_id, desig, score, vmag, hmag, nobs,"
            " arc_days, not_seen_days, observable, score_total,"
            " discard_reasons, window_minutes) VALUES "
            "(1,'CANARY1', 85, 20.4, 22.1, 6, 0.4, 0.5, 1, 3.2, '[]', 180.0)")
        conn.commit()
        conn.close()
        importlib.reload(appmod)
        c = appmod.app.test_client()

        rules = sorted(r.rule for r in appmod.app.url_map.iter_rules())
        check("no route serves a database file",
              not any(r.endswith((".db", ".sqlite", ".sqlite3"))
                      for r in rules), rules)
        for path in ("/login", "/logout", "/register", "/forgot",
                     "/reset/abc.def", "/settings", "/sites", "/sites/new",
                     "/mark/CANARY1", "/history/download.db"):
            got = c.get(path).status_code
            check(f"GET {path} is gone", got == 404, got)
        for path in ("/login", "/register", "/forgot", "/settings",
                     "/sites/new", "/mark/CANARY1"):
            got = c.post(path, data={"action": "observed"}).status_code
            check(f"POST {path} is gone", got == 404, got)

        canaries = ("canaryuser", "canary@example.org", "canaryhash",
                    "canarynote", "Canary Site")
        for path in ("/", "/?site=Q99", "/rows", "/status", "/api/targets",
                     "/skymap.svg", "/skyframes.json", "/plan", "/history",
                     "/history/download.csv", "/target/CANARY1"):
            r = c.get(path)
            body = r.data.decode("utf-8", "replace")
            leaked = [k for k in canaries if k in body]
            check(f"{path} shows nothing from the retired tables",
                  not leaked, leaked)
            check(f"{path} sets no cookie", "Set-Cookie" not in r.headers,
                  r.headers.get("Set-Cookie"))

        check("the history dashboard is open to anyone",
              c.get("/history").status_code == 200)
        check("so is its CSV",
              c.get("/history/download.csv").status_code == 200)
        page = c.get("/?site=Q99").data.decode()
        check("?site= is ignored: the board is L01's",
              "L01" in page and "Q99" not in page)
        check("the app holds no signing key: nothing needs a session",
              not appmod.app.secret_key, appmod.app.secret_key)

        conn = db.connect(config.DB_PATH)
        try:
            check("and the retired tables are still there, untouched",
                  conn.execute("SELECT username FROM users").fetchone()[0]
                  == "canaryuser"
                  and conn.execute("SELECT note FROM observer_state"
                                   ).fetchone()[0] == "canarynote"
                  and "site_id" not in {r[1] for r in conn.execute(
                      "PRAGMA table_info(observer_state)")})
        finally:
            conn.close()
    finally:
        config.DB_PATH = prev_db
        importlib.reload(appmod)


def test_ds42_column():
    """The column, and the three states it has to keep apart.

    A posterior; a scored object with no posterior; and one never scored.
    Collapsing the last two would hide whether ds42 has an opinion or has
    simply not looked -- and roughly a third of the board is never looked at,
    because objects rejected before their astrometry is fetched never reach
    ds42 at all.

    Also checks the tooltip, which is not decoration here: p_neo is scored
    from the discovery tracklet and does not move as follow-up arrives, so a
    frozen number beside a moving digest2 score reads as a bug unless the
    column says what it is.
    """
    import importlib
    import tempfile

    import app as appmod

    prev_db = config.DB_PATH
    config.DB_PATH = os.path.join(tempfile.mkdtemp(), "targets.db")
    try:
        conn = db.connect(config.DB_PATH)
        db.init(conn)
        conn.execute(
            "INSERT INTO targets (desig, score, vmag, observable, not_seen_days,"
            " score_total, discard_reasons) VALUES "
            "('SCORED', 77, 21.4, 1, 0.5, 3.1, '[]'),"
            "('UNDEF',  100, 21.0, 1, 0.5, 3.0, '[]'),"
            "('NEVER',  40, 20.0, 1, 0.5, 2.0, '[]')")
        conn.commit()
        db.save_ds42_scores(conn, {
            "SCORED": {"p_neo": 0.0642, "log_lr": -2.0, "status": "ok",
                       "n_obs": 3, "arc_h": 0.23, "obscode": "F51",
                       "vmag": 21.4},
            "UNDEF": {"p_neo": None, "log_lr": None, "status": "empty_region",
                      "n_obs": 4, "arc_h": 0.14, "obscode": "I41",
                      "vmag": 21.0},
        }, {"ds42_rev": "a4bc848", "ds42_dirty": False,
            "model_sha256": "2b9d9d2a", "config": {}})
        conn.close()

        rows = {r["desig"]: r for r in db.load_targets(
            db.connect(config.DB_PATH))}
        check("a posterior reaches the row", rows["SCORED"]["p_neo"] == 0.0642)
        check("so does the status that qualifies it",
              rows["SCORED"]["ds42_status"] == "ok"
              and rows["SCORED"]["ds42_n_obs"] == 3)
        check("an undefined posterior is None with a status",
              rows["UNDEF"]["p_neo"] is None
              and rows["UNDEF"]["ds42_status"] == "empty_region")
        check("an unscored object has neither",
              rows["NEVER"]["p_neo"] is None
              and rows["NEVER"]["ds42_status"] is None)

        importlib.reload(appmod)
        page = appmod.app.test_client().get("/").data.decode()

        check("the header is there", ">ds42<" in page)
        check("the header explains it is the discovery tracklet",
              "DISCOVERY TRACKLET" in page)
        check("and that it does not move with follow-up",
              "does not change as follow-up" in page)
        check("the posterior renders to three decimals", ">0.064<" in page)
        check("its tooltip carries the full value and the count",
              "0.0642" in page and "3 observation(s)" in page)
        check("an undefined posterior is a dash, not a number",
              "could not compute a posterior: empty_region" in page)
        check("and says what empty_region means",
              "no bound orbit is consistent" in page)
        check("an unscored object is distinguishable from an undefined one",
              "Not scored by ds42" in page)

        # Sortable, using the same machinery as every other column.
        check("ds42 is a sortable column", "ds42" in ranking.SORTABLE_COLUMNS)
        check("it sorts on p_neo",
              ranking.SORTABLE_COLUMNS["ds42"]["field"] == "p_neo")
        ordered = ranking.sort_targets(list(rows.values()), "ds42_asc")
        vals = [r["p_neo"] for r in ordered if r["p_neo"] is not None]
        check("ascending really is ascending", vals == sorted(vals), vals)
        check("unscored objects sink rather than sorting as zero",
              ordered[-1]["p_neo"] is None)
        check("/?sort=ds42_desc renders",
              appmod.app.test_client().get(
                  "/?sort=ds42_desc").status_code == 200)

        # The table must not go ragged when a column is added.
        body = page.split('<tbody id="rows">')[1].split("</tbody>")[0]
        first = body.split("<tr")[1]
        head = page.split("<thead>")[1].split("</thead>")[0]
        check("header and body cell counts agree",
              head.count("<th") == first.count("<td"),
              (head.count("<th"), first.count("<td")))
    finally:
        config.DB_PATH = prev_db
        importlib.reload(appmod)


def test_ds42_score_parsing():
    """ds42's TSV, including the rows that are not a posterior.

    p_neo comes back as `nan` for an undefined result, and a nan must not
    reach storage: it survives into SQLite and JSON, and compares false
    against itself, so a stored nan is a value no query can ever match again.
    """
    import ds42score

    tsv = ("object_id\tn_obs\tarc_h\tepoch\tobscode\tV\tp_neo\tlog_lr\tstatus\n"
           "P12aaaa\t3\t0.2993\t2026-09-13T00:06:47Z\tW94\t19.94\t1\tinf\tok\n"
           "P12bbbb\t4\t0.4400\t2026-09-13T01:00:00Z\tF51\t20.10\t0.3058\t-1.2\tok\n"
           "ZTF10G2\t4\t0.1400\t2026-09-13T02:00:00Z\tI41\t21.00\tnan\tnan\tempty_region\n")
    got = ds42score._parse_scores(tsv)

    check("every row parses", sorted(got) == ["P12aaaa", "P12bbbb", "ZTF10G2"],
          sorted(got))
    check("a posterior survives intact",
          abs(got["P12bbbb"]["p_neo"] - 0.3058) < 1e-9)
    check("integer-looking p_neo becomes a float",
          got["P12aaaa"]["p_neo"] == 1.0)
    check("an undefined posterior stores None, never nan",
          got["ZTF10G2"]["p_neo"] is None and got["ZTF10G2"]["log_lr"] is None)
    check("its status says why",
          got["ZTF10G2"]["status"] == "empty_region")
    check("the observations ds42 actually used are recorded",
          got["P12bbbb"]["n_obs"] == 4 and abs(got["P12bbbb"]["arc_h"] - 0.44)
          < 1e-9)
    check("the observatory comes across", got["P12aaaa"]["obscode"] == "W94")

    check("a truncated row is skipped, not guessed at",
          ds42score._parse_scores(
              "object_id\tn_obs\tp_neo\nP12cccc\t3\n") == {})
    check("empty input is empty output", ds42score._parse_scores("") == {})


def test_ds42_never_breaks_an_update_cycle():
    """Everything about ds42 is best effort, and this proves it.

    The board's job is telling an observer where to point a telescope. A
    research score is not worth risking that, which is why ds42 runs as a
    subprocess rather than an import -- and why every failure below has to
    come back as an empty result rather than an exception.
    """
    import tempfile

    import ds42score

    prev = (config.DS42_ENABLED, config.DS42_BIN, config.DS42_MODEL,
            config.DS42_TIMEOUT_S)
    recs = {"P12aaaa": ["x" * 80]}
    try:
        config.DS42_ENABLED = False
        check("disabled means unavailable", not ds42score.available())
        check("and scoring is a no-op, not an error",
              ds42score.score_records(recs) == {})

        config.DS42_ENABLED = True
        config.DS42_BIN = "/nonexistent/ds42"
        check("a missing binary is unavailable", not ds42score.available())
        check("and still returns nothing rather than raising",
              ds42score.score_records(recs) == {})

        config.DS42_BIN = prev[1]
        config.DS42_MODEL = "/nonexistent/model.csv"
        check("a missing model is unavailable", not ds42score.available())

        config.DS42_MODEL = prev[2]
        # A binary that exists and fails, which is the case no amount of
        # existence-checking catches.
        broken = os.path.join(tempfile.mkdtemp(), "ds42")
        with open(broken, "w") as f:
            f.write("#!/bin/sh\necho 'model parse failed' >&2\nexit 3\n")
        os.chmod(broken, 0o755)
        config.DS42_BIN = broken
        check("a non-zero exit is handled, not raised",
              ds42score.score_records(recs) == {})

        # And one that hangs.
        hangs = os.path.join(tempfile.mkdtemp(), "ds42")
        with open(hangs, "w") as f:
            f.write("#!/bin/sh\nsleep 30\n")
        os.chmod(hangs, 0o755)
        config.DS42_BIN = hangs
        config.DS42_TIMEOUT_S = 2
        check("a hang is bounded by the timeout",
              ds42score.score_records(recs) == {})

        check("no records means no subprocess at all",
              ds42score.score_records({}) == {}
              and ds42score.score_records({"P12aaaa": []}) == {})
    finally:
        (config.DS42_ENABLED, config.DS42_BIN, config.DS42_MODEL,
         config.DS42_TIMEOUT_S) = prev


def test_ds42_scores_are_stored_once_and_survive_pruning():
    """The table has to outlive the things that get rewritten around it.

    targets is rebuilt every cycle and prune_cache drops an object the moment
    it leaves NEOCP -- which is exactly when its score becomes interesting,
    because that is when we can finally ask whether ds42 was right. A score
    kept in either place would be deleted at that moment.
    """
    import tempfile

    prev_db = config.DB_PATH
    config.DB_PATH = os.path.join(tempfile.mkdtemp(), "targets.db")
    try:
        conn = db.connect(config.DB_PATH)
        db.init(conn)

        prov = {"ds42_rev": "a4bc848", "ds42_dirty": False,
                "model_sha256": "2b9d9d2a", "config": {"variant": "All"}}
        scores = {
            "P12aaaa": {"p_neo": 0.75, "log_lr": 1.1, "status": "ok",
                        "n_obs": 3, "arc_h": 0.3, "obscode": "W94",
                        "vmag": 20.1},
            "ZTF10G2": {"p_neo": None, "log_lr": None,
                        "status": "empty_region", "n_obs": 4, "arc_h": 0.14,
                        "obscode": "I41", "vmag": 21.0},
        }
        check("both scores are written", db.save_ds42_scores(conn, scores, prov) == 2)
        check("counted", db.count_ds42_scores(conn) == 2)

        got = db.load_ds42_scores(conn)
        check("the posterior round-trips", got["P12aaaa"]["p_neo"] == 0.75)
        check("an undefined one stays NULL, not nan",
              got["ZTF10G2"]["p_neo"] is None)
        check("provenance is stored with the score",
              got["P12aaaa"]["ds42_rev"] == "a4bc848"
              and got["P12aaaa"]["model_sha256"] == "2b9d9d2a"
              and got["P12aaaa"]["ds42_dirty"] == 0)
        check("the configuration is stored too",
              json.loads(got["P12aaaa"]["config_json"]) == {"variant": "All"})

        # Scoring is one-shot. Re-running must not spend the model load, and
        # must not let a different revision overwrite a recorded one.
        check("already-scored objects are filtered out",
              db.unscored_desigs(conn, ["P12aaaa", "ZTF10G2", "P12new"])
              == ["P12new"])
        newer = {"P12aaaa": {"p_neo": 0.01, "status": "ok", "n_obs": 9,
                             "log_lr": 0, "arc_h": 1, "obscode": "F51",
                             "vmag": 20.0}}
        db.save_ds42_scores(conn, newer, dict(prov, ds42_rev="deadbee"))
        after = db.load_ds42_scores(conn)
        check("a second write never overwrites the first",
              after["P12aaaa"]["p_neo"] == 0.75
              and after["P12aaaa"]["ds42_rev"] == "a4bc848")

        # The point of the separate table.
        conn.execute("INSERT INTO targets (desig) VALUES ('P12aaaa')")
        conn.commit()
        db.replace_targets(conn, [])
        db.prune_cache(conn, [])
        check("scores survive targets being rewritten and the cache pruned",
              db.count_ds42_scores(conn) == 2)

        check("an empty batch writes nothing",
              db.save_ds42_scores(conn, {}, prov) == 0)
        check("asking about nothing returns nothing",
              db.unscored_desigs(conn, []) == []
              and db.load_ds42_scores(conn, []) == {})
        conn.close()
    finally:
        config.DB_PATH = prev_db


def test_frame_speed_table():
    """The observatory's own speed table, as given by Luka.

      0-5 "/min -> 30s, 5-25 -> 15s, 25-50 -> 10s,
      50-100    ->  5s, 100-200 -> 2s, 200+  ->  1s

    Upper bound inclusive. These are someone else's numbers for protecting
    someone else's detector, so they are pinned literally rather than derived.
    """
    def secs(motion):
        r = ephemeris.Row(SAMPLE_EPH)
        r.motion = motion
        return r.frame_seconds()

    for motion, expected in [
            (0.0, 30), (1.7, 30), (4.99, 30),
            (5.0, 30),                      # boundary: upper bound INCLUSIVE
            (5.01, 15), (14.6, 15), (25.0, 15),
            (25.01, 10), (43.4, 10), (50.0, 10),
            (50.01, 5), (64.5, 5), (100.0, 5),
            (100.01, 2), (179.1, 2), (200.0, 2),
            (200.01, 1), (231.0, 1), (5000.0, 1)]:
        check(f"{motion:>8.2f} \"/min -> {expected:2d} s", secs(motion) == expected,
              f"got {secs(motion)}")

    check("every band boundary takes the SHORTER-speed band",
          secs(5.0) == 30 and secs(25.0) == 15 and secs(200.0) == 2)

    r = ephemeris.Row(SAMPLE_EPH)
    r.motion = 8.5
    check("frame count is fixed for every target",
          r.frame_plan() == (config.SITE.exposure_frames, 15),
          r.frame_plan())

    # Real values from the night this was specified.
    for desig, motion, expected in [("P22pZo5", 5.03, 15), ("A11GP9t", 64.45, 5),
                                    ("ZTF10G9", 179.1, 2), ("P12pRQk", 1.0, 30)]:
        check(f"{desig} at {motion} \"/min -> {expected} s",
              secs(motion) == expected, f"got {secs(motion)}")


def test_plan_line_carries_the_frame_instruction():
    """Luka's format, literally: `* DESIG 36 x 02 sec score=...`"""
    row = ephemeris.Row(SAMPLE_EPH)
    t = dict(desig="ZTF10G9", score=100, nobs=4, arc_days=0.02,
             not_seen_days=0.667, exposure_min=9.0, frames=36, frame_sec=2,
             max_alt_row=row, nearest_row=row, interp_row=row,
             live_row_is_now=True)
    first = output.plan_entry(t).splitlines()[0]

    check("frames and seconds sit between the designation and score",
          first.startswith("* ZTF10G9 36 x 02 sec score=100,"), first)
    check("seconds are zero-padded to two digits",
          " x 02 sec " in first, first)
    check("obsExposure is still present and untouched",
          "obsExposure=9.0min" in first, first)

    t1 = dict(t, frame_sec=30)
    check("a two-digit value is not padded further",
          output.plan_entry(t1).splitlines()[0].startswith("* ZTF10G9 36 x 30 sec"),
          output.plan_entry(t1).splitlines()[0])

    # Without a frame plan the old layout is kept rather than emitting a
    # half-written instruction.
    t2 = dict(t, frames=None, frame_sec=None)
    check("no frame plan falls back to the original line",
          output.plan_entry(t2).splitlines()[0].startswith("* ZTF10G9    "),
          output.plan_entry(t2).splitlines()[0])

    check("the frame fields are stored for the board",
          all(c in db._COLS for c in ("frames", "frame_sec", "frame_motion")))


def test_keepout_wedge():
    """Sky the mount must not be pointed at. Hard, and never overridable.

    The arc runs clockwise, west -> north -> north-east. Read the other way
    round it covers the southern sky instead, which on a measured night cut
    87% of usable rows rather than 9% -- so the direction is pinned here.
    """
    far_future = 2 ** 40
    # Read the edges from config rather than hardcoding them. The boundary has
    # already moved once and will move again when the observatory gives us the
    # real mount limit; what must never change is the INVARIANT -- north is
    # inside, south is outside, and a low row in there is refused.
    start, end, min_alt, _reason = config.SITE.keepout_wedges[0]
    inside_az = (start + end) / 2.0 if start < end else ((start + 360.0 + end) / 2.0) % 360.0

    check("the arc runs clockwise and swallows the north",
          all(bool(observability.in_arc(a, start, end))
              for a in (start + 1.0, 315.0, 350.0, 0.0, 20.0, end - 1.0)),
          [a for a in (start + 1.0, 315.0, 350.0, 0.0, 20.0, end - 1.0)
           if not observability.in_arc(a, start, end)])
    check("and NOT the long way round through the south",
          not any(bool(observability.in_arc(a, start, end))
                  for a in (90.0, 135.0, 180.0, 200.0, start - 1.0)),
          [a for a in (90.0, 135.0, 180.0, 200.0, start - 1.0)
           if observability.in_arc(a, start, end)])

    check("just outside the western edge is clear",
          observability.keepout_violation(start - 1.0, 30.0) is None)
    check("just inside the western edge is not",
          observability.keepout_violation(start + 1.0, 30.0) is not None)
    check("just inside the north-eastern edge is not",
          observability.keepout_violation(end - 1.0, 30.0) is not None)
    check("just outside the north-eastern edge is clear",
          observability.keepout_violation(end + 1.0, 30.0) is None)
    check("high enough inside the wedge is allowed",
          observability.keepout_violation(inside_az, min_alt + 5.0) is None)
    check("but not a shade under the limit",
          observability.keepout_violation(inside_az, min_alt - 0.1) is not None)

    # The specific case that moved the edge: a target tracking down the
    # west-south-west used to slip under a due-west boundary for a whole
    # night. Its real position when it was reported is pinned here.
    check("a target at azimuth 259, altitude 33 is inside the wedge",
          observability.keepout_violation(259.1, 32.9) is not None,
          "P22pZo5 as reported; a due-west edge missed it entirely")

    # It rejects rows outright, and no view or flag can bring them back.
    r = ephemeris.Row(SAMPLE_EPH)
    r.az, r.alt = 300.0, 50.0
    check("a row in the wedge is rejected, not merely flagged",
          "keepOut" in pipeline.row_rejections(r, far_future),
          pipeline.row_rejections(r, far_future))
    check("and it carries no soft mask flag instead",
          "keepOut" in pipeline.row_rejections(r, far_future))

    r.alt = 75.0
    check("the same azimuth above the limit is usable",
          pipeline.row_rejections(r, far_future) == [],
          pipeline.row_rejections(r, far_future))

    # The southern sky, where the observatory actually works, is untouched.
    south = ephemeris.Row(SAMPLE_EPH)
    south.az, south.alt = 180.0, 30.0
    check("southern sky is unaffected",
          pipeline.row_rejections(south, far_future) == [],
          pipeline.row_rejections(south, far_future))

    # Clear early, blocked later: keep the early rows, lose the late ones.
    eph_rows = []
    for i, (az, alt) in enumerate([(200.0, 40.0), (240.0, 45.0),
                                   (280.0, 50.0), (300.0, 40.0)]):
        row = ephemeris.Row(SAMPLE_EPH)
        row.ts = 1_760_000_000.0 + i * 1800
        row.az, row.alt = az, alt
        eph_rows.append(row)
    usable, report = pipeline.usable_rows(
        ephemeris.ObjectEphemeris("T", eph_rows), far_future)
    check("a target clear early keeps its early rows", len(usable) == 2, len(usable))
    check("and loses the ones inside the wedge",
          report.get("keepOut") == 2, report)

    # The wedge fires even though the advisory mask stays soft.
    north = ephemeris.Row(SAMPLE_EPH)
    north.az, north.alt = 0.0, 40.0
    check("north below the limit is now rejected by the wedge",
          "keepOut" in pipeline.row_rejections(north, far_future),
          pipeline.row_rejections(north, far_future))
    north.alt = 80.0
    check("north high above it is allowed, mask still only advisory",
          pipeline.row_rejections(north, far_future) == [],
          pipeline.row_rejections(north, far_future))

    # Drawn on the map, and nothing is plotted inside it.
    svg = skymap.render_svg([], None, size=400)
    check("the wedge is drawn hatched", 'fill="url(#keepout)"' in svg)
    check("and labelled as a hard limit", "Keep out" in svg)

    now = 1_760_000_000.0
    inside = [(now - 60, 300.0, 40.0), (now + 60, 302.0, 40.0)]
    marks = skymap.target_marks(
        [{"desig": "T", "vmag": 19.0, "score": 80, "mask_flags": []}],
        {"T": inside}, now)
    check("a target inside the wedge is not drawn at all", marks == [], marks)


def test_plan_file_never_publishes_a_stale_pointing_line():
    """Exactly one uncommented line per target, and only when it means now.

    interpolate_at() clamps to the nearest usable row whenever now falls
    outside the usable span -- before the target rises, and again after its
    window shuts. The coordinates then describe a different moment, and the
    sky has turned since, so slewing to them points somewhere else. Measured
    live, 4 of 24 targets were publishing such a line.
    """
    row = ephemeris.Row(SAMPLE_EPH)
    base = dict(desig="T1", score=80, nobs=12, arc_days=0.5,
                not_seen_days=0.1, exposure_min=20.0, max_alt_row=row,
                nearest_row=row, interp_row=row)

    live = output.plan_entry(dict(base, live_row_is_now=True))
    body = [l for l in live.splitlines() if l.startswith("2026")]
    check("a genuinely current target gets one pointable line",
          len(body) == 1, body)

    stale = output.plan_entry(dict(base, live_row_is_now=False))
    body = [l for l in stale.splitlines() if l.startswith("2026")]
    check("a clamped one gets none", len(body) == 0, body)
    check("its coordinates are kept, commented, and marked",
          "do not slew" in stale and "// 2026" in stale, stale.splitlines()[-1])

    # The same flag drives the queue badge. A target whose window has closed,
    # or which has moved into a keep-out wedge, is still "observable tonight"
    # -- but badging it GO invites a slew at something unpointable.
    check("the flag that suppresses the line is stored for the board",
          "live_row_is_now" in db._COLS, db._COLS[-6:])

    check("the block is otherwise unchanged in shape",
          len(live.splitlines()) == len(stale.splitlines()),
          (len(live.splitlines()), len(stale.splitlines())))


def test_altitude_plot():
    """The staralt-style altitude plot, as brought over from #8."""
    rows = _fake_eph()
    svg = moonplot.render_svg(rows, rows[2].ts, rows[-3].ts,
                              localt=lambda ts: "L%d" % (ts % 100),
                              tzlabel="CEST")
    check("plot renders", svg and svg.startswith("<svg"), type(svg))

    # The board speaks observatory local time everywhere; UT belongs in the
    # hover text, not on the axis.
    check("axis is labelled with the local zone, not UT",
          ">time (CEST)<" in svg, re.search(r">time \([^)]*\)<", svg))
    check("axis ticks use the supplied local formatter",
          ">L" in svg and "UT<" not in svg)
    check("hover text still carries UT",
          "UT &#8212;" in svg or " UT" in svg)

    # MIN_ALT is dead -- oalt=20 means MPC never sends a row below 20, so a
    # line at 15 would imply a limit that can never apply.
    check("floor line draws MPC's real cutoff",
          f"MPC cutoff {config.SITE.mpc_server_min_alt:g}" in svg)
    check("and not the dead MIN_ALT threshold",
          f"min {config.SITE.min_alt:g}&#176;" not in svg)

    check("the usable window is shaded", "observable window" in svg)
    check("too few rows renders nothing rather than a broken axis",
          moonplot.render_svg(rows[:1]) is None)

    # Rising and setting targets crowd opposite corners, so the legend has to
    # move. Pinning it left hid the first hours of a setting target entirely.
    setting = moonplot.render_svg(_fake_eph(rising=False), tzlabel="CEST")
    rising = moonplot.render_svg(_fake_eph(rising=True), tzlabel="CEST")

    def legend_x(s):
        return float(re.search(r'<rect x="([\d.]+)" y="[\d.]+" width="132"',
                               s).group(1))

    check("the legend moves to the clearer corner for a setting target",
          legend_x(setting) > legend_x(rising),
          (legend_x(setting), legend_x(rising)))
def test_plan_sync_button_and_the_toolbar_it_merged_past():
    """The plan-sync control renders, and nothing it merged past regressed.

    This branch was cut 21 commits back and its version of the toolbar still
    had the plan-file link that #25 moved into the header. Resolving that
    hunk by taking its side would have quietly left two plan-file links,
    which raises nothing and just looks like someone else's styling bug.
    Hence checking for it here rather than trusting the merge.

    The toolbar also had a `hidden` chip, for rows an observer had hidden
    from their own list. Hiding went with accounts, and so did the chip.
    """
    import importlib
    import tempfile

    import app as appmod

    prev_db = config.DB_PATH
    config.DB_PATH = os.path.join(tempfile.mkdtemp(), "targets.db")
    try:
        importlib.reload(appmod)
        c = appmod.app.test_client()
        page = c.get("/").data.decode()

        check("the sync button renders", 'id="planSyncBtn"' in page)
        check("so does its status label", 'id="planSyncStatus"' in page)
        check("it sits with the plan file it syncs",
              page.index('class="plan-btn"') < page.index('id="planSyncBtn"')
              < page.index('class="live"'))

        # Four call sites, all wanted: on connect, on resume, on load, and
        # once per poll. A fifth would mean the refresh hook got duplicated
        # by the merge, which would double every write.
        check("syncPlanNow is called from exactly four places",
              page.count("await syncPlanNow();") == 4,
              page.count("await syncPlanNow();"))

        # The regressions this merge could have reintroduced.
        check("exactly one plan-file link on the page",
              len(re.findall(r'<a[^>]+href="/plan"', page)) == 1,
              re.findall(r'<a[^>]+href="/plan"', page))
        check("the per-observer hidden chip is gone",
              not re.search(r'<a class="chip[^"]*"[^>]*>hidden<', page))

        check("the plan route it syncs from still exists",
              c.get("/plan").status_code in (200, 404))
    finally:
        config.DB_PATH = prev_db
        importlib.reload(appmod)


def test_the_plan_can_be_saved_from_any_browser():
    """Getting the plan onto the observer's disk must not need one browser.

    The version this replaces disabled the button outright unless
    `window.showSaveFilePicker` existed, and labelled it "needs Chrome/Edge".
    That label was wrong far more often than it was right, and wrong in a way
    that cost a week: the File System Access spec declares its `partial
    interface Window` [SecureContext], so the property is *absent* on any
    origin that is not https, localhost or 127.0.0.1 -- and both deployment
    guides we ship tell observers to reach the board over plain http on the
    LAN (`http://<machine>:8080` in deploy/VISNJAN.md, `http://epyc:12600` in
    deploy/EPYC.md). So an observer in Chrome, on the origin our own docs
    hand them, got told to go and install Chrome.

    Hence the three things checked here: the button is never disabled, it
    tells apart "this origin cannot" from "this browser cannot", and the
    route it falls back to actually offers the file as a download. The
    browser half is read out of the template rather than driven in a browser,
    because this suite has to pass on the observatory's Windows box, which
    has no node -- same reason as the skymap guards above.
    """
    import importlib
    import tempfile

    import app as appmod

    prev_db = config.DB_PATH
    config.DB_PATH = os.path.join(tempfile.mkdtemp(), "targets.db")
    try:
        importlib.reload(appmod)
        conn = db.connect(config.DB_PATH)
        db.init(conn)
        conn.close()
        c = appmod.app.test_client()

        # ---- the server half: /plan gains a download form, and loses nothing.
        plan_dir = tempfile.mkdtemp()
        plan_path = os.path.join(plan_dir, "2026-09-19.txt")
        with open(plan_path, "w") as f:
            f.write("PLAN BODY\n")
        conn = db.connect(config.DB_PATH)
        db.set_meta(conn, "plan_path", plan_path, site=config.SITE)
        conn.commit()
        conn.close()

        plain = c.get("/plan")
        dl = c.get("/plan?download=1")
        check("the plain plan URL is unchanged", plain.status_code == 200
              and plain.headers["Content-Type"] == "text/plain; charset=utf-8",
              (plain.status_code, plain.headers.get("Content-Type")))
        # The control room's curl loop points at the bare URL. If it ever
        # starts arriving as an attachment, `curl -O` starts writing a
        # differently-named file and the loop silently stops updating the one
        # the dome reads.
        check("and still offers no attachment",
              plain.headers.get("Content-Disposition") is None,
              plain.headers.get("Content-Disposition"))
        check("?download=1 names the file after the night",
              dl.headers.get("Content-Disposition")
              == 'attachment; filename="neowhere-2026-09-19.txt"',
              dl.headers.get("Content-Disposition"))
        check("and changes not one byte of the body",
              dl.data == plain.data == b"PLAN BODY\n", dl.data)

        # The filename goes into a response header and comes from a database
        # value, so a quote or a newline in it would end the header and start
        # whatever followed. Dropped, not escaped.
        nasty = appmod._plan_download_name('/p/ev"il\r\nSet-Cookie: a=b.txt')
        check("a header-breaking plan path cannot break the header",
              '"' not in nasty and "\r" not in nasty and "\n" not in nasty,
              nasty)
        # At Tičan the board runs on Windows, so plan_path is a backslash path.
        check("a Windows plan path still yields a bare filename",
              appmod._plan_download_name(r"C:\NEOWHERE\plans\2026-09-19.txt")
              == "neowhere-2026-09-19.txt",
              appmod._plan_download_name(r"C:\NEOWHERE\plans\2026-09-19.txt"))
        check("a name that sanitises away still has a stem",
              appmod._plan_download_name("/p/š.txt") == "neowhere-plan.txt",
              appmod._plan_download_name("/p/š.txt"))
        for empty in ("", None):
            check("and so does %r" % (empty,),
                  appmod._plan_download_name(empty) == "neowhere-plan.txt",
                  appmod._plan_download_name(empty))

        # ---- the browser half, read from the template.
        page = c.get("/").data.decode()
        src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "templates", "index.html")).read()

        check("the button is never disabled any more",
              "planSyncBtn.disabled" not in src, None)
        check("and no longer tells anyone which browser to install",
              "sync to file (needs Chrome/Edge)" not in src, None)

        mode = re.search(r"function planSyncMode\(win\) \{.*?\n\}", src, re.S)
        check("planSyncMode is there to tell the two causes apart",
              mode is not None)
        if mode is not None:
            b = mode.group(0)
            picker, secure = b.find("showSaveFilePicker"), b.find("isSecureContext")
            # Order matters, and not only cosmetically: a secure context with
            # no picker (Firefox, Safari) and an insecure one (any browser)
            # need different words, and only the picker test can be first --
            # every origin that has the picker is secure, but not the reverse.
            check("it looks for the picker before blaming the origin",
                  0 <= picker < secure, (picker, secure))
            check("and returns all three tiers",
                  all(t in b for t in ("'file'", "'insecure'", "'unsupported'")),
                  b)

        # The URL comes from the app (url_for), so it follows the board under
        # a prefix; served, it is still the route's download form.
        fallback = re.search(r"function planDownload\(\) \{.*?\n\}", src, re.S)
        check("the fallback hands over the download form of the route",
              fallback is not None
              and "a.href = URLS.plan_download" in fallback.group(0)
              and '"plan_download": "/plan?download=1"' in page,
              fallback.group(0) if fallback else None)
        check("the help control and its panel render",
              'id="planSyncHelp"' in page and 'id="planSyncRecipe"' in page)
        check("the panel starts collapsed",
              re.search(r'id="planSyncRecipe"[^>]*\bhidden\b', page) is not None)
        # Filled in from location.origin, so the command is copy-pasteable on
        # whatever origin the observer actually reached the board on -- which
        # is the whole point, since the insecure one is where they need it.
        check("the panel has slots for this origin's plan URL",
              page.count('class="planUrl"') >= 2, page.count('class="planUrl"'))
        check("and fills them as text, not markup",
              "el.textContent = url" in src, None)
        check("the recipe writes via a temporary name",
              "mv ~/plan.tmp ~/plan.txt" in page and "Move-Item -Force" in page)

        # A download on a timer is the thing this must not quietly become:
        # it fills Downloads with numbered copies, none of them at the path
        # the dome reads, and browsers block the repeats anyway.
        check("nothing downloads on a timer",
              "planDownload" in src
              and re.search(r"setInterval\([^)]*planDownload", src) is None,
              None)
        poll = re.search(r"async function refresh\(\) \{.*?\n\}", src, re.S)
        check("and the poll does not either",
              poll is not None and "planDownload" not in poll.group(0))
    finally:
        config.DB_PATH = prev_db
        importlib.reload(appmod)


def test_moon_phase_geometry():
    """The drawn lune must enclose exactly the illuminated fraction.

    Caught a real inversion: the sweep flag was backwards, so a 13 percent
    crescent rendered as an 87 percent gibbous -- a plausible-looking moon
    that was simply the wrong one.
    """
    r = 8.0
    for illum in (0.0, 0.13, 0.25, 0.5, 0.75, 0.87, 1.0):
        rx, sweep = skymap.lune(illum, r)
        got = skymap.lit_fraction(rx, sweep, r)
        check(f"phase {illum:.2f} draws {illum * 100:.0f}% of the disc",
              abs(got - illum) < 1e-9, f"got {got:.4f}")

    check("new moon encloses nothing",
          abs(skymap.lit_fraction(*skymap.lune(0.0, r), r)) < 1e-9)
    check("full moon encloses the whole disc",
          abs(skymap.lit_fraction(*skymap.lune(1.0, r), r) - 1.0) < 1e-9)
    check("a crescent subtracts, a gibbous adds",
          skymap.lune(0.2, r)[1] == 0 and skymap.lune(0.8, r)[1] == 1)


def test_ephemeris_track_matches_row():
    """track() must agree with Row, including the south-to-north azimuth flip.

    They are two parsers of the same line. A second, drifting copy of the
    azimuth convention would rotate the entire map by 180 degrees without
    anything raising.
    """
    row = ephemeris.Row(SAMPLE_EPH)
    got = ephemeris.track([SAMPLE_EPH])
    check("track returns one entry for one row", len(got) == 1, got)
    ts, az, alt, delta = got[0]
    check("track timestamp matches Row", ts == row.ts, (ts, row.ts))
    check("track azimuth matches Row (compass, not MPC south)",
          abs(az - row.az) < 1e-9, (az, row.az))
    check("track altitude matches Row", abs(alt - row.alt) < 1e-9, (alt, row.alt))
    check("track azimuth really is the flipped one",
          abs(az - (row.az_mpc + 180.0) % 360.0) < 1e-9, (az, row.az_mpc))

    # Without an absolute magnitude there is nothing to derive a distance
    # from, and the sample says so rather than carrying a fabricated number.
    check("no absolute magnitude means no distance", delta is None, delta)

    with_h = ephemeris.track([SAMPLE_EPH], h=20.0)
    check("given one, the sample carries a distance",
          with_h[0][3] is not None, with_h[0])
    check("and it agrees with solving from the row directly",
          abs(with_h[0][3]
              - neodistance.solve(row.vmag, 20.0, row.elong)) < 1e-12,
          (with_h[0][3], neodistance.solve(row.vmag, 20.0, row.elong)))


_UNREGENERABLE = ("night_archive", "users", "observer_state", "sites",
                  "site_members", "site_settings")


def _live_db_fingerprint():
    """What the deployment's database looks like, for before/after comparison.

    Returns None when there is no database yet -- a fresh clone, which is the
    normal case off the observatory host.
    """
    import hashlib

    path = config.DB_PATH
    if not os.path.exists(path):
        return None
    conn = db.connect(path)
    try:
        counts = {}
        for (name,) in conn.execute(
                "SELECT name FROM sqlite_master WHERE type='table' "
                "ORDER BY name"):
            counts[name] = conn.execute(f"SELECT count(*) FROM '{name}'"
                                        ).fetchone()[0]
        # The rows nothing can regenerate: the archived nights, and the
        # tables left over from accounts, which must stay exactly as they
        # were. Digested rather than counted, so a changed row shows too.
        rows = []
        for name in _UNREGENERABLE:
            if name in counts:
                rows += conn.execute(f"SELECT * FROM '{name}'").fetchall()
        digest = hashlib.sha256(
            repr(sorted(tuple(r) for r in rows)).encode()).hexdigest()[:16]
    except sqlite3.Error:
        return None
    finally:
        conn.close()
    return counts, digest


def test_a_poll_patches_the_table_instead_of_rebuilding_it():
    """The twenty-second poll must not rebuild ~2700 cells to move a few.

    It used to do `#rows.innerHTML = html` every tick: ~230 KB parsed, every
    cell destroyed and rebuilt, any text selection in the table lost. Patching
    only what changed needs a stable key per row, and data-desig cannot be it
    -- that attribute is only present while the target is observable, so a row
    would lose its identity exactly when it set behind the horizon.

    The equivalence of the patched DOM to a plain innerHTML is checked in a
    real DOM outside this suite; what is checked here is the contract the
    patching depends on -- that every row arrives keyed, and that the keys are
    unique and stable across reordering and filtering.
    """
    import importlib
    import re
    import tempfile

    import app as appmod

    rows_src = open(os.path.join(os.path.dirname(__file__),
                                 "templates", "_rows.html")).read()
    opens = re.findall(r"<tr\b[^>]*>", rows_src, re.S)
    check("every kind of row in the template carries a key",
          len(opens) == 3 and all("data-row=" in t for t in opens),
          [t[:60] for t in opens if "data-row=" not in t])

    prev_db = config.DB_PATH
    config.DB_PATH = os.path.join(tempfile.mkdtemp(), "targets.db")
    try:
        conn = db.connect(config.DB_PATH)
        db.init(conn)
        conn.execute(
            "INSERT INTO targets (desig, score, vmag, hmag, nobs, arc_days,"
            " observable, not_seen_days, score_total, discard_reasons,"
            " max_alt, max_alt_ts) VALUES "
            # Scores deliberately run against the clock, or sorting by score
            # would give back the chronological order and prove nothing.
            "('P11aaaa', 55, 20.0, 22.0, 5, 0.1, 1, 0.4, 1.0, '[]', 55.0, ?),"
            "('P11bbbb', 90, 21.5, 23.0, 4, 0.2, 1, 0.3, 3.0, '[]', 40.0, ?),"
            "('P11cccc', 70, 19.0, 21.0, 9, 0.4, 0, 0.6, 2.0, '[]', 20.0, ?)",
            (time.time() + 900, time.time() + 1800, time.time() + 2700))
        conn.commit()
        conn.close()
        importlib.reload(appmod)
        client = appmod.app.test_client()

        def keys(url):
            body = client.get(url).data.decode()
            return re.findall(r'<tr\b[^>]*\bdata-row="([^"]*)"', body), body

        base, body = keys("/rows")
        trs = re.findall(r"<tr\b", body)
        check("every rendered row carries a key",
              len(base) == len(trs) and len(base) > 0,
              f"{len(base)} keyed of {len(trs)} rows")
        check("and no two rows share one",
              len(set(base)) == len(base), sorted(base))

        # A row that is not observable carries no data-desig, which is exactly
        # why the key has to be a separate attribute.
        unobservable = re.search(r'<tr\b[^>]*data-row="P11cccc"[^>]*>', body)
        check("an unobservable row is still keyed", unobservable is not None)
        check("even though it has no designation attribute to key on",
              unobservable is not None
              and "data-desig=" not in unobservable.group(0),
              unobservable.group(0) if unobservable else None)

        # Plan rows share the table with target rows, so their keys must live
        # in a namespace that cannot collide with a designation.
        check("plan rows are keyed apart from target rows",
              'data-row="plan-{{ r.desig }}"' in rows_src)
        check("and no target designation reaches into that namespace",
              not any(k.startswith("plan-") and k[5:] in base for k in base),
              sorted(base))

        resorted, _ = keys("/rows?sort=score")
        check("reordering the table moves keys without inventing any",
              sorted(resorted) == sorted(base), (sorted(base), sorted(resorted)))
        check("and it really did reorder", resorted != base or len(base) < 2)

        filtered, _ = keys("/rows?range=mag:19.5:21.0")
        check("filtering can only ever remove keys",
              set(filtered) <= set(base), sorted(set(filtered) - set(base)))
    finally:
        config.DB_PATH = prev_db
        importlib.reload(appmod)

    # The hover highlight ran two document-wide queries per mouse event, on a
    # document of ~5100 elements, to find at most a handful of nodes. Both
    # mouseover and mouseout fire on every element boundary the pointer
    # crosses, so sweeping the table cost four full scans per cell.
    page_src = open(os.path.join(os.path.dirname(__file__),
                                 "templates", "index.html")).read()
    body = re.search(r"function linkHover\(.*?\n\}", page_src, re.S)
    check("linkHover is still there", body is not None)
    check("but it no longer searches the document",
          body is not None and "querySelectorAll" not in body.group(0),
          body.group(0) if body else None)
    check("it reads an index instead", body is not None
          and "hoverIndex.get" in body.group(0))

    # The replay repaints the map's moving layer ~24 times a second, and those
    # markers carry data-desig. Rebuilding the index there would put the
    # per-frame document scan back on the hottest path in the page, so it is
    # only marked stale and rebuilt by the next hover, if one comes at all.
    paint = re.search(r"function paintFrame\(.*?\n\}", page_src, re.S)
    check("playing the replay does not rebuild the index per frame",
          paint is not None and "buildHoverIndex()" not in paint.group(0),
          paint.group(0) if paint else None)
    check("it marks it stale instead",
          paint is not None and "hoverIndexStale = true" in paint.group(0))
    check("and a hover rebuilds it before reading it",
          body is not None and "hoverIndexStale" in body.group(0))

    # An index is only correct while it matches the DOM, so it has to be
    # rebuilt everywhere the rows or the map are replaced.
    check("the index is built when the page loads",
          re.search(r"^buildHoverIndex\(\);", page_src, re.M) is not None)
    refresh = re.search(r"async function refresh\(\).*?\n\}", page_src, re.S)
    check("the poll rebuilds it", refresh is not None
          and "buildHoverIndex()" in refresh.group(0))
    loadsky = re.search(r"async function loadSky\(.*?\n\}", page_src, re.S)
    check("so does redrawing the map for a replay", loadsky is not None
          and "buildHoverIndex()" in loadsky.group(0))

    check("the poll patches the table rather than replacing it",
          refresh is not None and "applyRows(rows)" in refresh.group(0)
          and "getElementById('rows').innerHTML" not in refresh.group(0),
          refresh.group(0) if refresh else None)

    # Unkeyed markup must degrade to the old behaviour, not drop rows.
    apply_rows = re.search(r"function applyRows\(.*?\n\}", page_src, re.S)
    check("unkeyed markup falls back to a plain replace",
          apply_rows is not None
          and "host.innerHTML = html" in apply_rows.group(0))


def test_every_page_carries_the_origin_notice():
    """One footer, every page -- for the same reason there is one header.

    The "Based upon whichNEO" credit must not be missing from any page the
    owner has not thought to look at.
    """
    import importlib
    import tempfile

    import app as appmod

    prev_db = config.DB_PATH
    config.DB_PATH = os.path.join(tempfile.mkdtemp(), "targets.db")
    try:
        conn = db.connect(config.DB_PATH)
        db.init(conn)
        # A fully populated row: a target page formats magnitudes and counts
        # without guarding every one, so a row carrying only a designation
        # 500s for reasons that have nothing to do with the footer. The live
        # board has no NULL in any of these columns.
        conn.execute(
            "INSERT INTO targets (site_id, desig, score, vmag, hmag, nobs,"
            " arc_days, not_seen_days, observable, score_total,"
            " discard_reasons, window_minutes) VALUES "
            "(1,'P11aaaa', 85, 20.4, 22.1, 6, 0.4, 0.5, 1, 3.2, '[]', 180.0)")
        conn.commit()
        conn.close()
        importlib.reload(appmod)
        c = appmod.app.test_client()

        for path in list(HEADER_PAGES) + ["/target/P11aaaa"]:
            resp = c.get(path)
            check(f"{path} renders", resp.status_code == 200, resp.status_code)
            body = resp.data.decode()
            check(f"{path} carries the origin notice",
                  'class="origin-note"' in body and "whichNEO" in body)

        # Every template, not merely every route this list happens to name.
        here = os.path.dirname(os.path.abspath(__file__))
        missing = []
        for name in os.listdir(os.path.join(here, "templates")):
            if name.startswith("_") or not name.endswith(".html"):
                continue
            src = open(os.path.join(here, "templates", name)).read()
            if "</body>" in src and "_footer.html" not in src:
                missing.append(name)
        check("no full page template was missed", not missing, missing)
    finally:
        config.DB_PATH = prev_db
        importlib.reload(appmod)


def test_no_pointing_line_is_invented_across_a_gap():
    """An ephemeris hole must produce no pointable line, not a smooth lie.

    MPC suppresses every row below the server floor, so a target that sets and
    rises again leaves hours of nothing in the middle while the samples either
    side stay consecutive in the list. Interpolating across that blends the
    end of one night with the start of the next into a position that is
    smooth, plausible and invented -- and because the blended row is stamped
    with the requested instant, live_row_is_now reads it as current and the
    plan file publishes it as the one line to slew to.

    Measured on the live board at 15:05 UT: or09023 published a pointing line
    at altitude +35 with the sun at -33, blended across the daylight hole
    between 02:30 and 22:00. The MPC's own row for that instant says -31 and
    astropy agrees to half a degree. It was five in the afternoon.

    skymap._covers() already refuses this for markers, which is why the map
    went dark for those targets while the plan file did not.
    """
    import output

    t0 = 1_760_000_000.0
    STEP = 1800.0
    HOLE = 19 * 3600.0

    def row(ts, alt, az):
        r = ephemeris.Row(SAMPLE_EPH)
        r.ts, r.alt, r.az = ts, alt, az
        return r

    # Two runs, half an hour between samples inside each and nineteen hours
    # between them: the shape MPC returns for a target that sets and rises.
    first = [row(t0, 40.0, 100.0), row(t0 + STEP, 38.0, 110.0)]
    second = [row(t0 + HOLE, 20.0, 260.0), row(t0 + HOLE + STEP, 25.0, 270.0)]
    eph = ephemeris.ObjectEphemeris("GAPPY", first + second)

    inside = eph.interpolate_at(t0 + STEP / 2)
    # Altitude is computed from the interpolated position (ephemeris.altaz),
    # so these hand-made rows, whose altitudes match no position, only show
    # that a row for that instant is produced.
    check("inside a run it still interpolates",
          inside is not None and inside.ts == t0 + STEP / 2
          and inside.derived,
          None if inside is None else inside.ts)

    mid = eph.interpolate_at(t0 + HOLE / 2)
    check("in the hole it refuses instead of inventing a position",
          mid is None, None if mid is None else (mid.alt, mid.az))

    # The sample beside a hole is still itself -- nothing is blended into it,
    # so the last usable instant of a run keeps its position.
    edge = eph.interpolate_at(t0 + STEP)
    check("landing on the sample beside the hole returns that sample",
          edge is not None and edge.alt == 38.0,
          None if edge is None else edge.alt)

    # Clamping off either end is unchanged: there is nothing to blend with.
    check("before the first sample still clamps",
          eph.interpolate_at(t0 - 7200) is first[0])
    check("after the last sample still clamps",
          eph.interpolate_at(t0 + HOLE + 7200) is second[-1])

    # What the refusal is for. A target whose ephemeris says nothing about now
    # must not carry an uncommented line, because that line is what gets
    # slewed to.
    at = t0 + HOLE / 2
    target = {
        "desig": "GAPPY", "observable": True,
        "score": 100, "nobs": 6, "arc_days": 0.95, "not_seen_days": 1.4,
        "interp_row": eph.interpolate_at(at),
        "nearest_row": min(first + second, key=lambda r: abs(r.ts - at)),
    }
    target["live_row_is_now"] = (
        target["interp_row"] is not None
        and abs(target["interp_row"].ts - at) < 60.0)
    check("so nothing about that instant counts as pointable",
          target["live_row_is_now"] is False)

    block = output.plan_entry(target)
    pointable = [ln for ln in block.splitlines()
                 if ln and not ln.startswith(("*", "//", "   "))]
    check("and the plan entry publishes no uncommented pointing line",
          not pointable, pointable)
    check("while still showing the nearest real row, commented",
          "// " in block and "not now, do not slew" in block, block)

    # A run sampled evenly must be unaffected, or this would refuse every
    # ordinary interpolation and quietly empty the plan file.
    even = ephemeris.ObjectEphemeris(
        "EVEN", [row(t0 + i * STEP, 30.0 + i, 100.0 + i) for i in range(8)])
    got = [even.interpolate_at(t0 + i * STEP + STEP / 2) for i in range(7)]
    check("an evenly sampled run interpolates at every step",
          all(g is not None for g in got),
          [i for i, g in enumerate(got) if g is None])


def test_a_refused_target_is_refused_everywhere():
    """Keep-out is a safety limit, so it has to hold in all three outputs.

    The queue, the sky map and the plan file are rendered by different code
    from the same rows. "Rejected, not merely flagged" is only true if it is
    true in all three -- a target dropped from the queue but still drawn on
    the map, or still carrying a pointing line, is one an observer can slew
    at anyway, which is the whole thing the wedge exists to prevent.
    """
    import output

    site = config.SITE
    if not site.keepout_wedges:
        check("this site declares a keep-out wedge to test", True,
              "no wedge configured; nothing to assert")
        return

    start, end, min_alt, _reason = site.keepout_wedges[0]
    inside_az = (start + (((end - start) % 360.0) / 2.0)) % 360.0
    low = min_alt - 5.0
    now = 1_760_000_000.0

    r = ephemeris.Row(SAMPLE_EPH)
    r.ts, r.az, r.alt = now, inside_az, low

    # 1. The queue.
    reasons = pipeline.row_rejections(r, now + 86400)
    check("a target in the wedge is rejected by the pipeline",
          "keepOut" in reasons, reasons)

    # 2. The map. A rejected row must not be drawn where it is.
    rows = [{"desig": "WEDGED", "mask_flags": [],
             "vmag": 19.0, "score": 80}]
    track = [(now - 1800, inside_az, low), (now, inside_az, low),
             (now + 1800, inside_az, low)]
    marks = skymap.target_marks(rows, {"WEDGED": track}, now)
    drawn = [m for m in marks if m.get("up")]
    check("and it is not drawn as a dot on the sky map", not drawn, marks)

    # Discriminating, not vacuous: the identical track lifted above the
    # wedge's height limit IS drawn, so the absence above is the wedge acting
    # and not some unrelated reason to withhold a marker.
    clear = [(ts, az, min_alt + 5.0) for ts, az, _ in track]
    lifted = [m for m in skymap.target_marks(rows, {"WEDGED": clear}, now)
              if m.get("up")]
    check("the same track above the limit is drawn",
          len(lifted) == 1, lifted)

    # 3. The plan file. render_plan only emits observable targets, and the
    #    rejection is what makes it unobservable.
    target = {"desig": "WEDGED", "score": 100, "nobs": 6, "arc_days": 0.9,
              "not_seen_days": 1.0, "observable": not reasons,
              "discard_reasons": reasons, "nearest_row": r,
              "interp_row": r, "live_row_is_now": True}
    check("and it is not observable, so the plan file omits it",
          target["observable"] is False)
    check("the plan file really does drop it",
          "WEDGED" not in output.render_plan([target]),
          output.render_plan([target])[:200])

    # The same position above the height limit is usable in all three.
    r.alt = min_alt + 5.0
    check("the same azimuth above the limit is not rejected",
          pipeline.row_rejections(r, now + 86400) == [],
          pipeline.row_rejections(r, now + 86400))


def test_an_mpc_row_survives_the_round_trip():
    """Read MPC's convention, store ours, write MPC's back out unchanged.

    MPC measures azimuth from south; the board stores compass bearings. Two
    conversions in opposite directions, and an error in either is invisible
    on its own -- the number still looks like an azimuth. Going round the
    loop is what catches it.
    """
    import output

    r = ephemeris.Row(SAMPLE_EPH)
    check("MPC's own azimuth is kept alongside ours",
          r.az_mpc == 240.0 and r.az == 60.0, (r.az_mpc, r.az))

    back = ephemeris.Row(output.ephemeris_line(r))
    check("the written line parses again", back is not None)
    check("azimuth survives the round trip",
          back.az_mpc == r.az_mpc and back.az == r.az,
          (back.az_mpc, back.az))
    check("altitude survives it", back.alt == r.alt, (back.alt, r.alt))
    check("so do the coordinates",
          abs(back.ra_deg - r.ra_deg) < 1e-6
          and abs(back.dec_deg - r.dec_deg) < 1e-6,
          (back.ra_deg, r.ra_deg, back.dec_deg, r.dec_deg))
    check("and the instant it refers to", back.ts == r.ts, (back.ts, r.ts))

    # The conversion is a half turn, so applying it twice is the identity --
    # which is what makes an off-by-180 error impossible to hide.
    check("the two conventions are exactly half a turn apart",
          (r.az - r.az_mpc) % 360.0 == 180.0, (r.az, r.az_mpc))


def test_derived_distance_agrees_with_jpl():
    """The distance behind the map's colours, checked against JPL Horizons.

    MPC colours its uncertainty maps by how far an object is from Earth and
    does not publish the number -- not in the ephemeris, not on the offsets
    page, not per variant orbit. So it is derived from H, V and solar
    elongation, and something has to establish that the arithmetic is right
    rather than merely plausible.

    Each case below is a real Horizons observation from L01: its absolute
    magnitude, the apparent magnitude and elongation it published, and the
    geocentric distance it computed from a well-determined orbit. Pinned as
    numbers rather than fetched, so the check is deterministic and needs no
    network -- Horizons is the reference, not a runtime dependency.

    Measured over 50 epochs when this was built: buckets agreed 50/50 using
    each object's true G, and 49/50 assuming 0.15 as production must.
    """
    # (name, H, V, elongation, true delta AU, true G)
    cases = [
        ("Ceres", 3.34, 8.893, 86.543, 2.77441914, 0.12),
        ("Eros", 10.4, 10.251, 109.2696, 0.41586274, 0.46),
        ("Apophis", 19.09, 10.816, 153.8702, 0.01345935, 0.24),
        ("2024 YR4", 23.93, 13.553, 95.8751, 0.00220468, 0.15),
    ]
    for name, h, v, elong, truth, g in cases:
        got = neodistance.solve(v, h, elong, g)
        check(f"{name}: a distance comes back", got is not None)
        if got is None:
            continue
        rel = abs(got - truth) / truth
        check(f"{name}: within 5% of Horizons ({truth:.5f} AU)",
              rel < 0.05, f"got {got:.5f}, off by {rel * 100:.2f}%")
        check(f"{name}: lands in the same colour as the true distance",
              neodistance.colour(got) == neodistance.colour(truth),
              (neodistance.colour(got), neodistance.colour(truth)))

    # 2024 YR4 at 0.0022 AU is the case the red bucket exists for, so it is
    # asserted by name rather than left to the loop above.
    close = neodistance.solve(13.553, 23.93, 95.8751, 0.15)
    check("a genuine close approach reads as within 0.01 AU",
          neodistance.colour(close) == neodistance.NEAR, close)

    # Production has no measured slope parameter and must assume one. That
    # costs accuracy, and the cost is stated rather than hidden: Eros, whose
    # real G is 0.46, reads about a fifth nearer than it is.
    assumed = neodistance.solve(10.251, 10.4, 109.2696)
    check("assuming G=0.15 still puts Eros in the right colour",
          neodistance.colour(assumed) == neodistance.FAR, assumed)
    check("though it is measurably off, which is why G is documented",
          abs(assumed - 0.41586274) / 0.41586274 > 0.1, assumed)


def test_a_distance_is_refused_rather_than_guessed():
    """Where the model does not apply, no colour is better than a wrong one.

    Both guards exist because the HG phase relation is fitted to roughly
    0-120 degrees of phase and is extrapolation beyond that. Extrapolating
    under-counts the dimming, so the solver compensates by pushing the
    distance outwards -- it would report a red object as orange, which is
    precisely the error this feature exists to prevent.
    """
    check("no apparent magnitude, no distance",
          neodistance.solve(None, 20.0, 90.0) is None)
    check("no absolute magnitude, no distance",
          neodistance.solve(20.0, None, 90.0) is None)
    check("no elongation, no distance",
          neodistance.solve(20.0, 20.0, None) is None)

    check("a target near the Sun is refused",
          neodistance.solve(20.0, 20.0, 5.0) is None)
    check("and the threshold is well below anything observable",
          neodistance.MIN_ELONG_DEG < 40.0, neodistance.MIN_ELONG_DEG)

    # The real case. C46K391 on the live board: H 31, V 21.5 at 57 degrees
    # elongation. Solved naively that is 0.0014 AU -- inside half the Moon's
    # distance -- but at that distance the phase angle is about 122 degrees,
    # past where the relation was ever fitted. The honest answer is that we
    # cannot say.
    check("a close object at high phase angle is refused, not coloured",
          neodistance.solve(21.5, 31.0, 57.5) is None)
    check("and the marker reads unknown rather than green",
          neodistance.colour(neodistance.solve(21.5, 31.0, 57.5))
          == neodistance.UNKNOWN)

    # Same object, same H, at a geometry the relation does cover.
    ok = neodistance.solve(10.816, 19.09, 153.8702)
    check("a low phase angle is answered normally", ok is not None)


def test_the_map_uses_mpc_s_own_colours():
    """Marker colour is MPC's uncertainty-map palette, and only that.

    MPC's own text: green beyond 0.05 AU, dark blue for a main-belt orbit,
    magenta for Jupiter Trojans (unimplemented, so reserved), orange between
    0.05 and 0.01, red within 0.01.
    """
    check("within 0.01 AU is the near colour",
          neodistance.colour(0.0099) == neodistance.NEAR)
    check("0.01 exactly is no longer near",
          neodistance.colour(0.0100) == neodistance.CLOSE)
    check("just under 0.05 is still close",
          neodistance.colour(0.0499) == neodistance.CLOSE)
    check("0.05 exactly is far",
          neodistance.colour(0.0500) == neodistance.FAR)
    check("no distance at all is unknown, not far",
          neodistance.colour(None) == neodistance.UNKNOWN)

    # The main-belt call is MPC's, from the variant-orbit table, because its
    # uncertainty-map text says "main-belt" without ever defining it.
    check("a far object MPC scores as main-belt is dark blue",
          neodistance.colour(1.5, 90) == neodistance.MAIN_BELT)
    check("a far object it does not is green",
          neodistance.colour(1.5, 0) == neodistance.FAR)
    check("the main-belt score never overrides a close distance",
          neodistance.colour(0.004, 100) == neodistance.NEAR)
    check("a missing score is not the same fact as a score of zero",
          not neodistance.is_main_belt(None))

    # Every colour distinct, or two meanings share a swatch.
    shades = list(skymap.DISTANCE_COLOURS.values())
    check("every colour on the map is distinct",
          len(set(shades)) == len(shades), shades)

    now = 1_760_000_000.0
    base = dict(desig="T1", vmag=19.0, score=80, mask_flags=[])

    def colour_of(delta, **extra):
        track = [(now - 1800, 100.0, 30.0, delta), (now, 110.0, 40.0, delta),
                 (now + 1800, 120.0, 50.0, delta)]
        marks = skymap.target_marks([dict(base, **extra)], {"T1": track}, now)
        return marks[0]["distance"] if marks else None

    check("a marker inside 0.01 AU carries the near colour",
          colour_of(0.005) == neodistance.NEAR)
    check("one between the thresholds carries close",
          colour_of(0.02) == neodistance.CLOSE)
    check("a distant one carries far", colour_of(2.0) == neodistance.FAR)
    check("a distant one MPC calls main-belt carries dark blue",
          colour_of(2.0, mb_score=80) == neodistance.MAIN_BELT)
    check("a sample with no distance carries unknown",
          colour_of(None) == neodistance.UNKNOWN)

    # Distance is interpolated at the instant being drawn, because a
    # candidate closing on Earth changes distance measurably across a night
    # and those are the objects whose colour matters most.
    moving = [(now - 3600, 100.0, 30.0, 0.08), (now + 3600, 120.0, 50.0, 0.02)]
    check("halfway along, the distance is halfway between",
          abs(skymap._distance_at(moving, now) - 0.05) < 1e-9,
          skymap._distance_at(moving, now))
    holed = [(now - 3600, 100.0, 30.0, 0.08), (now + 3600, 120.0, 50.0, None)]
    check("a sample that refused a distance is not interpolated across",
          skymap._distance_at(holed, now) is None)


def test_mpc_class_table_is_read_by_its_own_header():
    """MPC's variant-orbit table, parsed defensively.

    It is where the main-belt classification comes from -- MPC's own call
    rather than an a/e cut invented here -- and where the better H comes
    from. MPC marks the page Beta and publishes no JSON or CSV, so this is
    scraped HTML and is read by column NAME: a column inserted upstream then
    moves nothing.
    """
    header = ("<tr><th>desig</th><th>digest2</th><th>NEO</th><th>large_e</th>"
              "<th>MC</th><th>HUN</th><th>MB</th><th>HIL</th><th>JFC</th>"
              "<th>TRO</th><th>DIST</th><th>H</th><th>arc</th><th>Nsets</th>"
              "<th>Unc</th><th>V</th><th>dq</th><th>de</th><th>di</th></tr>")
    row = ("<tr><td>P12qbq7</td><td>95</td><td>3</td><td>10</td><td>4</td>"
           "<td>0</td><td>88</td><td>0</td><td>1</td><td>0</td><td>0</td>"
           "<td>20.4</td><td>0.05</td><td>1</td><td>0.34</td><td>21.1</td>"
           "<td>0.4</td><td>0.2</td><td>3.1</td></tr>")
    got = neocp.parse_neocp_classes(f"<table>{header}{row}</table>")
    check("one row parses", list(got) == ["P12qbq7"], got)
    entry = got.get("P12qbq7", {})
    check("the median H is picked up", entry.get("mpc_h") == 20.4, entry)
    check("so is the main-belt score", entry.get("mb_score") == 88.0, entry)
    check("and the Trojan score MPC reserves magenta for",
          entry.get("tro_score") == 0.0, entry)
    check("that score makes it main-belt",
          neodistance.is_main_belt(entry.get("mb_score")))

    # Read by name: a column added upstream must not shift the others.
    shifted_header = header.replace("<th>MB</th>",
                                    "<th>NEWCOL</th><th>MB</th>")
    shifted_row = row.replace("<td>88</td>", "<td>999</td><td>88</td>")
    moved = neocp.parse_neocp_classes(
        f"<table>{shifted_header}{shifted_row}</table>")
    check("an inserted column does not shift the ones we read",
          moved.get("P12qbq7", {}).get("mb_score") == 88.0, moved)

    check("a row whose cell count disagrees with the header is skipped",
          neocp.parse_neocp_classes(
              f"<table>{header}<tr><td>X</td><td>1</td></tr></table>") == {})
    check("markup that is not this table yields nothing, not a guess",
          neocp.parse_neocp_classes("<table><tr><th>a</th></tr></table>") == {})
    check("no markup at all is survivable", neocp.parse_neocp_classes("") == {})

    # n.a. is absent, not zero. A main-belt score nobody supplied is not the
    # same fact as a score of 0, and colouring on the difference matters.
    na_row = row.replace("<td>88</td>", "<td>n.a.</td>")
    na = neocp.parse_neocp_classes(f"<table>{header}{na_row}</table>")
    check("an n.a. cell is absent rather than zero",
          "mb_score" not in na.get("P12qbq7", {}), na)
    check("and absent means not main-belt",
          not neodistance.is_main_belt(na.get("P12qbq7", {}).get("mb_score")))


def _static_fixture(d):
    """A board and a history in `d`, as the updater would leave them.

    One target is on the board and up right now -- so it has a marker on the
    sky map, frames in tonight's replay, a plan entry and a history -- and
    one has left NEOCP and lives only in the history. Points config.DB_PATH,
    the history's DB_PATH and the plan at `d`; the caller restores them.
    Returns (current, gone, plan_text).
    """
    import neocp_history as H
    import pipeline
    import update_neocp as upd

    site = config.SITE
    config.DB_PATH = os.path.join(d, "targets.db")
    H.DB_PATH = os.path.join(d, "neocp_history.db")
    cur, gone = "P12stat", "GONE001"
    now = (int(time.time()) // 60) * 60
    start, end = now - 1800, now + 1800

    conn = db.connect(config.DB_PATH)
    db.init(conn)
    conn.execute(
        "INSERT INTO targets (site_id, desig, score, vmag, hmag,"
        " nobs, arc_days, not_seen_days, observable, score_total,"
        " discard_reasons, max_alt, max_alt_az, max_alt_ts,"
        " exposure_min, frames, frame_sec, frame_motion,"
        " window_minutes, window_start_ts, window_end_ts, cur_alt,"
        " cur_az, cur_motion, cur_moon_dist, cur_vmag, cur_sun_alt,"
        " cur_ts, incl, q, e, plan_block)"
        " VALUES (?, ?, 90, 19.0, 22.0, 3, 0.5, 0.2, 1, 3.0,"
        " '[]', 45.0, 120.0, ?, 20.5, 36, 30, 1.4, 60.0, ?, ?, 45.0,"
        " 120.0, 1.4, 55.0, 19.1, -20.0, ?, 12.5, 0.9, 0.6, 'PLAN LINE')",
        (site.id, cur, now, start, end, now))
    lines = [_eph_line(start + k * 600, 120.0, 45.0) for k in range(7)]
    conn.execute(
        "INSERT INTO ephemeris_cache (site_id, desig, signature, "
        "fetched_utc, payload) VALUES (?,?,?,?,?)",
        (site.id, cur, "sig", db.utcnow(), json.dumps({"lines": lines})))
    conn.commit()
    ordered = [dict(r) for r in conn.execute(
        "SELECT * FROM targets WHERE site_id=?", (site.id,))]
    upd._build_skyframes(conn, ordered, site,
                         pipeline.night_label(time.time(), site))
    night = pipeline.night_label(time.time(), site)
    plan_path = os.path.join(d, night + ".txt")
    plan_text = "PLAN FOR %s\n" % night
    with open(plan_path, "w") as f:
        f.write(plan_text)
    db.set_meta(conn, "plan_path", plan_path, site=site)
    db.set_meta(conn, "night", night, site=site)
    db.set_meta(conn, "last_update_utc", db.utcnow(), site=site)
    db.set_meta(conn, "last_update_ok", "1", site=site)
    conn.commit()
    conn.close()

    con = H.ensure_db()
    older = "2026-01-01T00:00:00+00:00"
    newer = H._now()
    con.execute("INSERT INTO objects (desig, first_seen_ts, last_seen_ts) "
                "VALUES (?, ?, ?)", (cur, older, newer))
    con.execute("INSERT INTO objects (desig, first_seen_ts, last_seen_ts, "
                "status, resolved_at) VALUES (?, ?, ?, 'confirmed', ?)",
                (gone, older, older, older))
    for desig, ts, score in ((cur, older, 80), (cur, newer, 90),
                             (gone, older, 70),
                             (gone, "2026-01-01T01:00:00+00:00", 75)):
        con.execute("INSERT INTO snapshots (desig, snapshot_ts, score, vmag, "
                    "nobs, arc_days, hmag, not_seen_days) "
                    "VALUES (?, ?, ?, 20.1, 5, 0.03, 22.0, 0.40)",
                    (desig, ts, score))
    con.commit()
    con.close()
    return cur, gone, plan_text


def test_the_board_works_under_a_url_prefix():
    """Served under a prefix, every link and fetch target carries it.

    The board is to be reachable at <site>/NEOWHERE/ as well as at /, so no
    URL may be written into a page or its script by hand: each comes from
    url_for, which reads SCRIPT_NAME. Exercised with APPLICATION_ROOT, which
    is how Flask's test client sets SCRIPT_NAME -- the same thing waitress
    --url-prefix=/NEOWHERE does for a real request.
    """
    import importlib
    import tempfile

    import app as appmod
    import neocp_history as H

    prev = config.DB_PATH, H.DB_PATH
    try:
        cur, gone, _plan = _static_fixture(tempfile.mkdtemp())
        importlib.reload(appmod)

        # Unprefixed first: exactly the URLs the board has always used.
        c = appmod.app.test_client()
        page = c.get("/").data.decode()
        urls = json.loads(re.search(r"const URLS = (\{.*?\});", page).group(1))
        check("served at /, the script fetches the routes it always did",
              urls == {"rows": "/rows", "status": "/status",
                       "skymap": "/skymap.svg",
                       "skyframes": "/skyframes.json", "plan": "/plan",
                       "plan_download": "/plan?download=1"}, urls)
        check("and is not in static mode", "const STATIC = false" in page)

        appmod.app.config["APPLICATION_ROOT"] = "/NEOWHERE"
        c = appmod.app.test_client()
        page = c.get("/").data.decode()
        urls = json.loads(re.search(r"const URLS = (\{.*?\});", page).group(1))
        check("under /NEOWHERE every fetch target carries the prefix",
              all(u.startswith("/NEOWHERE/") for u in urls.values()), urls)
        for name, url in urls.items():
            r = c.get(url[len("/NEOWHERE"):])
            check(f"and {name} answers there", r.status_code == 200,
                  (url, r.status_code))
        for frag in ('href="/NEOWHERE/plan"', 'class="home" href="/NEOWHERE/"',
                     'href="/NEOWHERE/history"',
                     'href="/NEOWHERE/static/style.css"',
                     'href="/NEOWHERE/target/%s"' % cur):
            check(f"the page links {frag}", frag in page)
        # Root-absolute links outside the prefix: only the owner's site, if
        # HOME_URL is itself a root path (by default it is a full URL).
        escaping = [u for u in re.findall(
                        r'(?:href|src)="(/(?!NEOWHERE/)(?!/)[^"]*)"', page)
                    if not u.startswith(config.HOME_URL)]
        check("no link on the board escapes the prefix", not escaping,
              escaping)
        sky = c.get("/skymap.svg").data.decode()
        check("a sky-map marker links its target under the prefix",
              'href="/NEOWHERE/target/%s"' % cur in sky, sky[-400:])
        frames = json.loads(c.get("/skyframes.json").data)
        check("and so does every marker in tonight's replay frames",
              frames.get("available") and all(
                  'href="/NEOWHERE/target/%s"' % cur in f
                  for f in frames["frames"] if 'data-desig' in f),
              frames.get("reason"))

        hist = c.get("/history").data.decode()
        hurls = json.loads(re.search(r"const URLS = (\{.*?\});",
                                     hist).group(1))
        check("the history fetches under the prefix too",
              hurls == {"rows": "/NEOWHERE/history/rows",
                        "suggest": "/NEOWHERE/history/suggest"}, hurls)
        check("each row's charts URL comes from the app",
              'data-charts="/NEOWHERE/history/charts/%s"' % gone in hist)
        check("and answers", c.get("/history/charts/%s" % gone)
              .status_code == 200)

        # Nothing in either script builds a URL from a literal path any more.
        here = os.path.dirname(os.path.abspath(__file__))
        for name in ("index.html", "history.html"):
            src = open(os.path.join(here, "templates", name),
                       encoding="utf-8").read()
            script = src[src.rindex("<script>"):]
            check(f"{name} fetches no hand-written path",
                  not re.search(r"""fetch\(\s*['"`]/""", script)
                  and "location.origin + '/" not in script,
                  re.findall(r"""fetch\(\s*['"`]/[^)]*""", script))
    finally:
        config.DB_PATH, H.DB_PATH = prev
        importlib.reload(appmod)


def test_the_static_export_is_self_contained():
    """export_static.py writes a site GitHub Pages can serve as it stands.

    Under /NEOWHERE/, on the same origin as the owner's site: every link and
    every fetch target in it must be a file in it, nothing may leave the
    prefix except the nav bar's links back to that site, what a file host
    cannot answer must be absent rather than broken, and the app must be
    exactly as it was once the export is done.

    The published board is live only -- every run starts from an empty
    database -- so the NEOCP history is not in it at all: no page, no .csv,
    no charts, no archived target, and no link to any of them.
    """
    import importlib
    import tempfile

    import app as appmod
    import export_static as X
    import neocp_history as H

    prev = config.DB_PATH, H.DB_PATH, config.HOME_URL
    try:
        d = tempfile.mkdtemp()
        cur, gone, plan_text = _static_fixture(d)
        importlib.reload(appmod)
        out = os.path.join(d, "_site")
        r = X.export(out, base="/NEOWHERE/")

        def read(rel):
            with open(os.path.join(out, *rel.split("/")), encoding="utf-8") as f:
                return f.read()

        def exists(rel):
            return os.path.isfile(os.path.join(out, *rel.split("/")))

        expected = ["index.html", "rows.html", "status.json", "skymap.svg",
                    "skyframes.json", "plan.txt", "api/targets.json",
                    "404.html", ".nojekyll", "static/style.css",
                    "static/theme-init.js", "target/%s/index.html" % cur]
        missing = [p for p in expected if not exists(p)]
        check("the export writes every page and every file the pages need",
              not missing, missing)
        check("and counts what it wrote", r["files"] >= len(expected)
              and r["targets"] == 1, r)

        problems = X.check(out, "/NEOWHERE/")
        check("every internal link and fetch target resolves to a file",
              not problems, problems[:5])
        allowed = ({"/" + page for _l, page in appmod.SITE_NAV_PAGES}
                   | {"/assets/images/favicon.svg"})
        outside = X.outside_links(out, "/NEOWHERE/")
        check("nothing leaves /NEOWHERE/ but the nav bar back to the site",
              outside <= allowed and "/" in outside, sorted(outside))

        # No history anywhere: not as a file, not as a link, not as a section.
        written = [os.path.relpath(os.path.join(root, f), out)
                   .replace(os.sep, "/")
                   for root, _dirs, files in os.walk(out) for f in files]
        check("no history page, .csv or charts are written",
              not [p for p in written if "history" in p.lower()],
              [p for p in written if "history" in p.lower()][:5])
        check("and no archived target's page",
              not exists("target/%s/index.html" % gone))
        linking = [p for p in written if p.endswith((".html", ".json", ".svg"))
                   and re.search(r"/NEOWHERE/history|>History<|data-charts"
                                 r"|History on NEOCP", read(p))]
        check("and nothing written links to the history or shows it",
              not linking, linking[:5])
        check("a target page has no history section",
              "History on NEOCP" not in read("target/%s/index.html" % cur))
        check("and the 404 page links only the board",
              'href="/NEOWHERE/"' in read("404.html")
              and "history" not in read("404.html").lower())
        with appmod.app.test_request_context():
            appmod.app.config["STATIC_EXPORT"] = True
            try:
                refused = _raises(ValueError, appmod.link_for, "history_view")
            finally:
                appmod.app.config["STATIC_EXPORT"] = False
        check("a template that still links the history fails the export",
              refused)

        index = read("index.html")
        urls = json.loads(re.search(r"const URLS = (\{.*?\});", index).group(1))
        check("the board fetches files with extensions, under the prefix",
              all(re.fullmatch(r"/NEOWHERE/[\w./-]+\.(html|json|svg|txt)", u)
                  for u in urls.values()), urls)
        check("the dated plan copy is the download, and matches plan.txt",
              urls["plan_download"].endswith(".txt")
              and read(urls["plan_download"][len("/NEOWHERE/"):])
              == read("plan.txt") == plan_text, urls["plan_download"])
        check("the board knows it is static", "const STATIC = true" in index)
        note = re.search(r'<p class="note static-note">(.*?)</p>', index,
                         re.S)
        check("and says it is a snapshot", note is not None)
        note = re.sub(r"\s+", " ", note.group(1)) if note else ""
        check("with when it updates, from the gate's own window",
              "4&nbsp;h before nightfall" in note and "Sun 15&deg; below the horizon" in note
              and "until dawn" in note, note)
        check("and how often: every 10 minutes",
              "every 10 minutes" in note and config.UPDATE_INTERVAL_S == 600,
              note)
        check("and when the next updates start",
              re.search(r"next (updates )?start at <b>\d\d:\d\d \w+ on \d+ \w+",
                        note) is not None, note)
        check("sorting and range filters are left out, not left broken",
              'class="seg"' not in index and 'id="rangeDd"' not in index
              and "sortth" not in index.split("<script>")[0]
              and "?sort=" not in index.split("<script>")[0])
        check("so is replaying a past night", 'id="replayNight"' not in index)
        check("tonight's replay waits for its frames, hidden",
              re.search(r'id="replay"[^>]*\bhidden\b', index) is not None)
        check("an empty ds42 column is left out of the published board",
              'class="ds42"' not in read("rows.html")
              and "Probability this is an NEO, from ds42" not in index)
        frames = json.loads(read("skyframes.json"))
        check("and its frames are in the export, linking under the prefix",
              frames.get("available") and any(
                  'href="/NEOWHERE/target/%s/"' % cur in f
                  for f in frames["frames"]), frames.get("reason"))
        check("the sky map's markers link to the exported page",
              'href="/NEOWHERE/target/%s/"' % cur in read("skymap.svg"))
        check("the static board polls once a minute",
              "const POLL = %d * 1000" % config.STATIC_POLL_INTERVAL_S in index)
        check("status.json is the status", json.loads(read("status.json"))
              ["site"] == config.SITE.obscode)
        check("and does not publish where the plan file sits on disk",
              "plan_path" not in json.loads(read("status.json")))
        api = json.loads(read("api/targets.json"))["targets"]
        check("api/targets.json is the API", [t["desig"] for t in api] == [cur])
        check("without a first-seen time a fresh database cannot know",
              all("first_seen_utc" not in t for t in api))
        check("the site nav goes back to the owner's site",
              '<a href="/research.html">Research</a>' in index)

        # The app is the served app again: unprefixed, interactive, with its
        # history and with the owner's site where it was.
        c = appmod.app.test_client()
        page = c.get("/").data.decode()
        check("after an export the served board is unchanged",
              "const STATIC = false" in page and 'href="/plan"' in page
              and 'class="seg"' in page and 'href="/history"' in page
              and 'class="ds42"' in page, None)
        check("and its target pages keep their history",
              "History on NEOCP" in c.get("/target/%s" % cur).data.decode())
        check("and HOME_URL is restored", config.HOME_URL == prev[2],
              config.HOME_URL)

        # Never empties a directory it did not write.
        foreign = os.path.join(d, "foreign")
        os.makedirs(foreign)
        open(os.path.join(foreign, "keep.txt"), "w").close()
        try:
            X.export(foreign)
            refused = False
        except X.ExportError:
            refused = True
        check("an export refuses to replace a directory it did not write",
              refused and os.path.exists(os.path.join(foreign, "keep.txt")))

        # The checker itself: a dead link and an escaping one are reported.
        bad = os.path.join(d, "bad")
        os.makedirs(bad)
        with open(os.path.join(bad, "index.html"), "w") as f:
            f.write('<a href="/NEOWHERE/nowhere/">x</a> <a href="/etc/x">y</a>'
                    ' <a href="target/">z</a>')
        msgs = X.check(bad, "/NEOWHERE/", home_url="https://example.org/")
        check("the checker reports a link to a missing file",
              any("/NEOWHERE/nowhere/" in m for m in msgs), msgs)
        check("and a link that leaves the prefix",
              any("/etc/x" in m and "leaves" in m for m in msgs), msgs)
        check("and a relative link that resolves to nothing",
              any("/NEOWHERE/target/" in m for m in msgs), msgs)
        check("a Git Bash-mangled base is refused",
              _raises(X.ExportError, X.normalise_base,
                      "C:/Program Files/Git/NEOWHERE/"))
    finally:
        config.DB_PATH, H.DB_PATH, config.HOME_URL = prev
        importlib.reload(appmod)


def _raises(exc, fn, *args):
    try:
        fn(*args)
    except exc:
        return True
    return False


def _utc_ts(text):
    from datetime import datetime
    return datetime.fromisoformat(text + "+00:00").timestamp()


def test_the_update_window():
    """The published board updates from four hours before nightfall until
    dawn, and the gate that decides it agrees with the board's own night.

    nightwindow.py runs before the workflow installs anything, so it carries
    its own Sun; here it is held against astropy, which is what the board
    marks the dark sky with (observability.compute, sun_alt_max).
    """
    import subprocess
    import tempfile

    import nightwindow as N

    s = config.SITE
    check("the gate's latitude is the site's",
          abs(N.latitude_deg() - s.lat_deg) < 1e-6, (N.latitude_deg(), s.lat_deg))
    ts = np.array([_utc_ts("2026-01-01T00:00:00") + k * 6.37 * 86400 + k * 3917
                   for k in range(60)])
    t = Time(ts, format="unix")
    loc = s.earth_location
    alt = get_body("sun", t, loc).transform_to(
        AltAz(obstime=t, location=loc)).alt.deg
    ours = np.array([N.sun_altitude(x) for x in ts])
    check("its Sun is astropy's to 0.02 deg over a year",
          np.abs(alt - ours).max() < 0.02, np.abs(alt - ours).max())

    # Dusk and dawn where astropy's Sun crosses the board's threshold.
    for day in ("2026-12-21", "2027-06-21", "2027-03-27", "2026-10-25"):
        noon = _utc_ts(day + "T11:00:00")
        (dusk, dawn), = N.nights(noon, noon + 12 * 3600)
        for edge, name in ((dusk, "dusk"), (dawn, "dawn")):
            g = edge + np.arange(-120, 121, 2.0)
            tg = Time(g, format="unix")
            a = get_body("sun", tg, loc).transform_to(
                AltAz(obstime=tg, location=loc)).alt.deg - s.sun_alt_max
            k = np.where(np.sign(a[:-1]) != np.sign(a[1:]))[0]
            check(f"{day}: {name} is where astropy's Sun crosses "
                  f"{s.sun_alt_max} deg, to a minute",
                  len(k) == 1 and abs(g[k[0]] - edge) < 60,
                  (g[k[0]] - edge) if len(k) else None)

    # December: dusk (-15 deg) at about 16:51 UTC, dawn about 05:03 UTC.
    noon = _utc_ts("2026-12-08T11:00:00")                # 12:00 CET
    (dusk, dawn), = N.nights(noon, noon + 12 * 3600)
    check("12:00 local in December is outside", not N.is_open(noon))
    check("dusk - 3 h is inside", N.is_open(dusk - 3 * 3600))
    check("the window opens 4 h before dusk",
          not N.is_open(dusk - N.LEAD_S - 60) and N.is_open(dusk - N.LEAD_S + 60))
    check("the night itself is inside", N.is_open(dusk + 3600)
          and N.is_open((dusk + dawn) / 2) and N.is_open(dawn - 60))
    check("and the window closes at dawn", not N.is_open(dawn + 60))
    check("between dawn and the next window is outside",
          not N.is_open(dawn + 4 * 3600))
    sch = N.schedule(dawn + 4 * 3600)
    check("and says when the next one opens: 4 h before the next dusk",
          not sch["open"] and abs(sch["next"] - (dusk + 86400 - N.LEAD_S)) < 600,
          sch)
    sch = N.schedule(dusk)
    check("while open, it says until dawn",
          sch["open"] and sch["until"] == dawn and sch["next"] > dawn, sch)

    # Across both clock changes: cron and the gate are UTC, and so is the
    # night; only the text the board shows changes zone.
    import app as appmod
    for night_of, before, after in (("2027-03-27", "CET", "CEST"),
                                    ("2026-10-24", "CEST", "CET")):
        noon = _utc_ts(night_of + "T11:00:00")
        (dusk, dawn), = N.nights(noon, noon + 12 * 3600)
        change = _utc_ts(night_of[:8] + "%02d" % (int(night_of[8:]) + 1)
                         + "T01:00:00")
        check(f"{night_of}: the night spans the clock change",
              dusk < change < dawn, (dusk, change, dawn))
        check("and the window is open either side of it, unbroken",
              N.is_open(change - 60) and N.is_open(change + 60)
              and N.window_at(change - 60) == N.window_at(change + 60))
        sch = appmod._update_schedule(dusk - 3600)
        check("the window opens in the old zone and the note gives its dawn "
              "in the new one",
              appmod._tzabbr(dusk - N.LEAD_S) == before
              and sch["until"].split()[1] == after, sch)
        sch = appmod._update_schedule(dawn + 3600)
        check("and, after dawn, the next start in the new zone",
              sch["until"] is None and sch["next"].split()[1] == after, sch)

    # The workflow's cron line reaches every window, with margin.
    here = os.path.dirname(os.path.abspath(__file__))
    wf = open(os.path.join(here, ".github", "workflows", "publish.yml"),
              encoding="utf-8").read()
    crons = re.findall(r'^\s*- cron: "([^"]+)"', wf, re.M)
    every10 = [c for c in crons if c.startswith("3-59/10 ")]
    check("publish.yml runs every ten minutes on one cron line",
          len(every10) == 1 and not any(c.startswith("*/5 ") for c in crons),
          crons)
    check("the updater's own interval is the same ten minutes",
          config.UPDATE_INTERVAL_S == 600, config.UPDATE_INTERVAL_S)
    field = every10[0].split()[1] if every10 else ""
    check("over exactly the hours nightwindow.py derives for 2026-2035",
          field == N.cron_hours(2026, 2035), (field, N.cron_hours(2026, 2035)))
    hours = set()
    for part in field.split(","):
        a, _, b = part.partition("-")
        hours.update(range(int(a), int(b or a) + 1))
    t0, t1 = _utc_ts("2026-01-01T00:00:00"), _utc_ts("2028-01-01T00:00:00")
    uncovered = [w for w in N.windows(t0, t1)
                 if any(time.gmtime(x).tm_hour not in hours
                        for x in range(int(w[0]) - int(w[0]) % 600 + 600,
                                       int(w[1]), 600))]
    check("every ten-minute tick inside every window of two years is "
          "scheduled", not uncovered, uncovered[:2])
    check("and the daytime hours are not", not hours & set(range(7, 11)),
          sorted(hours))

    # The workflow records no history and commits nothing; the only thing it
    # carries between runs is the board's working data, in the Actions cache.
    for gone in ("state-backup", "upload-artifact", "checkpoint",
                 "HISTORY_MIN_INTERVAL", "refs/heads/state", "contents: write",
                 "neocp_history"):
        check(f"publish.yml no longer has {gone}", gone not in wf)
    check("its update cycle records no history",
          "python update_neocp.py --no-history" in wf)
    check("it restores the last run's working data before the cycle",
          wf.index("actions/cache/restore@") < wf.index("python update_neocp.py")
          < wf.index("actions/cache/save@"))
    check("and hands on only the board's database and the plans",
          all(blk.split("key:")[0].split("path: |")[1].split()
              == ["data/targets.db*", "plans"]
              for blk in wf.split("uses: actions/cache/")[1:]))
    # The exit code is the contract: 0 keeps and publishes, 75 (MPC trouble
    # or a running backoff) keeps the data -- the backoff lives in it -- but
    # publishes nothing, and anything else keeps nothing.
    check("the cycle's exit code is handed to the later steps",
          "set +e\n          python update_neocp.py --no-history\n"
          "          code=$?\n          echo \"code=$code\" >> \"$GITHUB_OUTPUT\""
          in wf)
    check("the data is kept after a clean cycle or MPC trouble, never a crash",
          "if: steps.update.outputs.code == '0' || "
          "steps.update.outputs.code == '75'\n        uses: actions/cache/save@"
          in wf and update_neocp.EXIT_OK == 0
          and update_neocp.EXIT_MPC_TROUBLE == 75)
    check("and only a clean cycle is published",
          wf.count("if: steps.update.outputs.code == '0'\n") == 4
          and "steps.update.outcome" not in wf
          and all(wf.index(x) > wf.index("id: update") for x in
                  ("python export_static.py", "actions/configure-pages@",
                   "actions/upload-pages-artifact@", "actions/deploy-pages@")))
    check("the ten-minute line's Monday-noon run still goes through the gate",
          "if: github.event.schedule != '17 12 * * 1'" in wf
          and "if: github.event.schedule == '17 12 * * 1'" in wf)
    check("its gate runs before anything is installed",
          wf.index("python3 nightwindow.py") < wf.index("pip install -r"))
    check("a push and a forced manual run bypass it",
          "github.event_name == 'push'" in wf and "inputs.force" in wf)
    check("the weekly keep-alive re-enables the workflow, on its own cron",
          "17 12 * * 1" in crons and "actions/workflows/publish.yml/enable" in wf
          and "actions: write" in wf)

    # The chain: each run starts the next at the next slot in the window.
    nx = (wf.split("\n  next:\n")[1].split("\n  keepalive:")[0]
          if "\n  next:\n" in wf else "")
    check("a `next` job starts the following run itself",
          "gh workflow run publish.yml" in nx and "actions: write" in nx
          and "python3 nightwindow.py --next-run" in nx)
    check("it runs after the gate whatever the publish job did, unless the "
          "gate found the chain already alive",
          "needs: [gate, publish]" in nx and "!cancelled()" in nx
          and "needs.gate.outputs.dup != 'true'" in nx
          and "dup=true" in wf)
    check("it sleeps no longer than a job may live",
          "cap=20400" in nx and int(re.search(r"timeout-minutes: (\d+)", nx)
                                    .group(1)) * 60 > 20400 + 300)
    check("and the older of two chains steps aside for the newer",
          '.createdAt > \\"$mine\\"' in nx)
    bad = []
    for t in range(int(_utc_ts("2026-12-01T00:00:00")),
                   int(_utc_ts("2026-12-03T00:00:00")), 437):
        r = N.next_run(t)
        if not (r >= t + 60 and r % 600 == 180 and N.is_open(r)):
            bad.append((t, r))
        elif N.is_open(t + 60) and r - t > 660 and N.is_open(r - 600):
            bad.append((t, r))       # skipped an open slot
    check("next_run gives the first :03/:13/... slot a minute ahead that is "
          "inside a window", not bad, bad[:3])

    # Cheap: the standard library only, so it can run before pip install.
    probe = ("import sys; import nightwindow; "
             "bad = [m for m in ('numpy', 'astropy', 'flask', 'requests') "
             "if m in sys.modules]; print(bad)")
    out = subprocess.run([sys.executable, "-c", probe], cwd=here,
                         capture_output=True, text=True)
    check("the gate imports nothing outside the standard library",
          out.returncode == 0 and out.stdout.strip() == "[]",
          out.stdout + out.stderr)

    # The workflow reads its answer from $GITHUB_OUTPUT.
    gh_out = os.path.join(tempfile.mkdtemp(), "out")
    saved = os.environ.get("GITHUB_OUTPUT")
    os.environ["GITHUB_OUTPUT"] = gh_out
    try:
        N.main(["--at", "2026-12-08T12:00:00Z"])
        N.main(["--at", "2026-12-08T20:00:00Z"])
    finally:
        if saved is None:
            del os.environ["GITHUB_OUTPUT"]
        else:
            os.environ["GITHUB_OUTPUT"] = saved
    check("and says open=false by day, open=true at night",
          open(gh_out).read() == "open=false\nopen=true\n",
          open(gh_out).read())


class _Answer:
    """Just enough of a requests.Response for the updater's parsers."""

    def __init__(self, status=200, text="", headers=None):
        self.status_code = status
        self.text = text
        self.headers = headers or {}

    def raise_for_status(self):
        if self.status_code >= 400:
            import requests
            raise requests.HTTPError(f"HTTP {self.status_code}")


def _neocp_line(desig, nobs, arc, note, score=99, vmag=19.0, ra="03.5000",
                dec="+20.0000", unseen=0.050):
    return (f"{desig:<7} {score:3d} 2026 12 08.1  {ra} {dec} {vmag:.1f} "
            f"{note}  {nobs:3d} {arc:6.2f} 21.5 {unseen:6.3f}\n")


class _FakeMPC:
    """MPC at the HTTP level, behind mpchttp._send, on a mock clock.

    Answers everything the updater asks for -- the list, both tables, the
    per-object ephemeris, gap-fill, offsets and astrometry -- logs every
    request, and can be told to misbehave. Each request "takes" 0.3 s of
    the mock clock; mpchttp's pauses advance it too, and are logged.
    """

    def __init__(self, listing):
        self.listing = listing
        self.codes = {}          # desig -> observatory codes in its astrometry
        self.log = []            # (kind, desig, start, end, thread)
        self.sleeps = []
        self.fail = None         # (kind, desig, status|exception, headers)
        self.t = 5000.0
        self.inflight = self.peak = 0
        self.now = time.time()

    def clock(self):
        return self.t

    def sleep(self, s):
        self.sleeps.append(s)
        self.t += s

    def install(self):
        import mpchttp
        self.saved = (mpchttp._send, mpchttp.clock, mpchttp.sleep,
                      mpchttp._last_end)
        mpchttp._send, mpchttp.clock, mpchttp.sleep = (self, self.clock,
                                                       self.sleep)
        mpchttp._last_end = None
        return self

    def uninstall(self):
        import mpchttp
        (mpchttp._send, mpchttp.clock, mpchttp.sleep,
         mpchttp._last_end) = self.saved
        mpchttp.reset()

    def kinds(self, since=0):
        return [(k, d) for k, d, *_ in self.log[since:]]

    def _route(self, method, url, data):
        if url == config.NEOCP_URL:
            return "list", None
        if url == config.NEOCP_INFO_URL:
            return "info", None
        if url == config.NEOCP_CLASSES_URL:
            return "classes", None
        if url == config.EPHEMERIS_URL:
            return ("gapfill" if int(data["oalt"]) < 0 else "eph"), data["obj"]
        kind, _, desig = url.rpartition("/")[2].partition("=")
        return kind, desig

    def _page(self, kind, desig):
        host = "https://cgi.minorplanetcenter.net/fake/"
        if kind == "list":
            return self.listing
        if kind in ("info", "classes"):
            return ""
        if kind in ("eph", "gapfill"):
            start = (int(self.now) // 600) * 600 - 1800
            rows = "\n".join(_eph_line(start + k * 600, 120.0, 45.0)
                             for k in range(30))
            return (f"<html><body><pre>{rows}\n"
                    f'<a href="{host}map={desig}">Map</a> '
                    f'<a href="{host}offsets={desig}">Offsets</a>\n</pre>'
                    f'<a href="{host}obs={desig}">observations</a>'
                    "</body></html>")
        if kind == "offsets":
            return "<pre>" + "\n".join(
                f"{a:+d}   {b:+d}   Ephemeris # {k}"
                for k, (a, b) in enumerate([(5, 3), (-4, -2), (2, 6)])) \
                + "</pre>"
        if kind == "obs":
            return "<pre>" + "\n".join(
                (desig.rjust(12) + ("*" if k == 0 else " ")).ljust(77) + code
                for k, code in enumerate(self.codes.get(desig, ["F51"]))) \
                + "</pre>"
        return ""

    def __call__(self, method, url, headers=None, timeout=None, data=None,
                 **kw):
        import threading
        kind, desig = self._route(method, url, data)
        self.inflight += 1
        self.peak = max(self.peak, self.inflight)
        start = self.t
        self.t += 0.3
        self.inflight -= 1
        self.log.append((kind, desig, start, self.t, threading.get_ident()))
        assert headers["User-Agent"] == config.USER_AGENT
        if self.fail and self.fail[0] == kind \
                and self.fail[1] in (None, desig):
            what, hdrs = self.fail[2], self.fail[3]
            if isinstance(what, Exception):
                raise what
            return _Answer(what, "", hdrs)
        return _Answer(200, self._page(kind, desig))


def _cycle_fixture(listing):
    """A temporary database and a fake MPC; returns (conn, mpc, restore)."""
    import tempfile
    prev = (config.DB_PATH, config.WRITE_NIGHTLY_PLAN,
            update_neocp._score_new_objects)
    d = tempfile.mkdtemp()
    config.DB_PATH = os.path.join(d, "targets.db")
    config.WRITE_NIGHTLY_PLAN = False
    update_neocp._score_new_objects = lambda conn, cache: None
    conn = db.connect(config.DB_PATH)
    db.init(conn)
    mpc = _FakeMPC(listing).install()

    def restore():
        mpc.uninstall()
        conn.close()
        (config.DB_PATH, config.WRITE_NIGHTLY_PLAN,
         update_neocp._score_new_objects) = prev
    return conn, mpc, restore


THREE_OBJECTS = (_neocp_line("Q1quiet", 5, 0.08, "Added Dec. 8.05 UT")
                 + _neocp_line("Q2quiet", 4, 0.05, "Added Dec. 8.07 UT")
                 + _neocp_line("Q3quiet", 6, 0.10, "Added Dec. 8.02 UT"))


def test_mpc_is_asked_one_thing_at_a_time_with_a_pause():
    """Every request to MPC goes through mpchttp: one at a time, at least
    config.MPC_MIN_GAP_S from the end of one to the start of the next on
    any of MPC's hosts, only to ALLOWED_HOSTS, always with the User-Agent.
    """
    import ast
    import threading
    import mpchttp

    check("the pause is 1 s unless configured otherwise",
          config.MPC_MIN_GAP_S == 1.0, config.MPC_MIN_GAP_S)
    mpc = _FakeMPC("").install()
    try:
        mpchttp.reset()
        for url in (config.NEOCP_URL, config.NEOCP_INFO_URL,
                    config.NEOCP_CLASSES_URL, config.NEOCP_URL):
            mpchttp.get(url)
        gaps = [b[2] - a[3] for a, b in zip(mpc.log, mpc.log[1:])]
        check("the gap between requests is never below the minimum, on a "
              "mock clock", len(gaps) == 3
              and all(g >= config.MPC_MIN_GAP_S - 1e-9 for g in gaps), gaps)
        check("and is waited out, not skipped: 1 s less the 0 s since the last",
              mpc.sleeps and all(abs(x - 1.0) < 1e-9 for x in mpc.sleeps),
              mpc.sleeps)
        mpc.t += 5.0
        n = len(mpc.sleeps)
        mpchttp.get(config.NEOCP_URL)
        check("a request after a longer idle does not wait again",
              len(mpc.sleeps) == n, mpc.sleeps[n:])
        check("the count is kept", mpchttp.requests_made == 5,
              mpchttp.requests_made)
        check("a URL outside ALLOWED_HOSTS is refused before any request",
              _raises(ValueError, mpchttp.get, "https://example.org/x")
              and len(mpc.log) == 5)

        # Many threads at once are still served one at a time.
        mpc.log.clear()
        real_call = _FakeMPC.__call__
        live = [0, 0]

        def slow(self, *a, **k):
            live[0] += 1
            live[1] = max(live[1], live[0])
            time.sleep(0.01)
            live[0] -= 1
            return real_call(self, *a, **k)

        _FakeMPC.__call__ = slow
        try:
            ts = [threading.Thread(target=mpchttp.get,
                                   args=(config.NEOCP_URL,))
                  for _ in range(6)]
            for t in ts:
                t.start()
            for t in ts:
                t.join()
        finally:
            _FakeMPC.__call__ = real_call
        check("six threads asking at once are sent one at a time",
              live[1] == 1 and len(mpc.log) == 6, live)
        gaps = [b[2] - a[3] for a, b in zip(mpc.log, mpc.log[1:])]
        check("each after the pause", all(
            g >= config.MPC_MIN_GAP_S - 1e-9 for g in gaps), gaps)
    finally:
        mpc.uninstall()

    # Nothing else talks to MPC, and nothing runs requests in parallel.
    here = os.path.dirname(os.path.abspath(__file__))
    for name in ("neocp.py", "ephemeris.py", "neocp_history.py",
                 "update_neocp.py", "app.py"):
        tree = ast.parse(open(os.path.join(here, name), encoding="utf-8").read())
        mods = {a.name.split(".")[0] for n in ast.walk(tree)
                if isinstance(n, ast.Import) for a in n.names}
        mods |= {(n.module or "").split(".")[0] for n in ast.walk(tree)
                 if isinstance(n, ast.ImportFrom)}
        check(f"{name} neither imports requests nor runs threads",
              not mods & {"requests", "concurrent", "threading",
                          "multiprocessing", "urllib3", "httpx"},
              sorted(mods))


def test_a_quiet_cycle_asks_mpc_for_the_list_alone():
    """Ten-minute cycles cost MPC one request while nothing has changed.

    Cold (empty database, as after a cache miss): the list, both tables
    and three requests per candidate, one at a time, and no gap-fill
    ephemerides at all. Then, with nothing new in the list: the list and
    nothing else -- plus the variant-orbit table once it is an hour old --
    while everything local is still recomputed and written.
    """
    conn, mpc, restore = _cycle_fixture(THREE_OBJECTS)
    try:
        t0 = time.time()
        code = update_neocp.run_cycle(conn, now=t0)
        kinds = mpc.kinds()
        cand = ["Q1quiet", "Q2quiet", "Q3quiet"]
        check("a cold cycle succeeds", code == update_neocp.EXIT_OK, code)
        check("cold: the list, both tables, then ephemeris, offsets and "
              "astrometry per candidate, in that order, one object at a time",
              kinds == [("list", None), ("info", None), ("classes", None)]
              + [(k, d) for d in cand for k in ("eph", "offsets", "obs")],
              kinds)
        check("cold: no gap-fill is asked for, and every one is marked due",
              all(p.get("gap_fill_due") for _s, p in
                  db.load_cache(conn, config.SITE).values()))
        check("cold: every request came from one thread, with nothing in "
              "flight alongside it",
              mpc.peak == 1 and len({e[4] for e in mpc.log}) == 1)
        gaps = [b[2] - a[3] for a, b in zip(mpc.log, mpc.log[1:])]
        check("cold: never less than the pause between two requests",
              min(gaps) >= config.MPC_MIN_GAP_S - 1e-9, min(gaps))
        board = [(r["desig"], r["observable"]) for r in db.load_targets(conn)]
        check("and the board is built", len(board) == 3, board)

        # Quiet: the same bytes again.
        n = len(mpc.log)
        db.set_meta(conn, "last_update_utc", "before", site=config.SITE)
        code = update_neocp.run_cycle(conn, now=t0 + 600)
        check("an unchanged list is exactly one request",
              code == 0 and mpc.kinds(n) == [("list", None)], mpc.kinds(n))
        check("and everything local is still recomputed and written",
              db.get_meta(conn, "last_update_utc", site=config.SITE)
              != "before"
              and [(r["desig"], r["observable"])
                   for r in db.load_targets(conn)] == board)
        check("a quiet cycle catches up no gap-fills",
              all(p.get("gap_fill_due") for _s, p in
                  db.load_cache(conn, config.SITE).values()))

        # MPC rewrites the file every few minutes with every object's
        # position, magnitude and days-unseen moved on, and in another order:
        # still nothing new about any object, so still one request.
        n = len(mpc.log)
        mpc.listing = (
            _neocp_line("Q3quiet", 6, 0.10, "Added Dec. 8.02 UT",
                        ra="03.5123", dec="+20.0456", vmag=19.1, unseen=0.057)
            + _neocp_line("Q1quiet", 5, 0.08, "Added Dec. 8.05 UT",
                          ra="03.4990", dec="+19.9870", unseen=0.057)
            + _neocp_line("Q2quiet", 4, 0.05, "Added Dec. 8.07 UT",
                          ra="03.5007", dec="+20.0011", unseen=0.057))
        check("the file regenerated, same objects, same astrometry: one "
              "request", update_neocp.run_cycle(conn, now=t0 + 900) == 0
              and mpc.kinds(n) == [("list", None)], mpc.kinds(n))
        mpc.listing = THREE_OBJECTS

        # The variant-orbit table, on its own hourly clock.
        n = len(mpc.log)
        db.set_meta(conn, "neocp_classes_ts",
                    time.time() - config.NEOCP_CLASSES_MAX_AGE_S - 1)
        update_neocp.run_cycle(conn, now=t0 + 1200)
        check("once the class table is an hour old, a quiet cycle asks for "
              "it too: two requests", mpc.kinds(n)
              == [("list", None), ("classes", None)], mpc.kinds(n))
        n = len(mpc.log)
        update_neocp.run_cycle(conn, now=t0 + 1800)
        check("and then not again for the hour",
              mpc.kinds(n) == [("list", None)], mpc.kinds(n))

        # A changed list: the list, both tables, the changed object in full,
        # and the gap-fill backlog a few at a time.
        n = len(mpc.log)
        mpc.listing = THREE_OBJECTS.replace(
            _neocp_line("Q2quiet", 4, 0.05, "Added Dec. 8.07 UT"),
            _neocp_line("Q2quiet", 6, 0.09, "Updated Dec. 8.40 UT"))
        update_neocp.run_cycle(conn, now=t0 + 2400)
        k = mpc.kinds(n)
        check("a changed list refetches the changed object in full, with its "
              "gap-fill", k[:7] == [("list", None), ("info", None),
                                     ("classes", None), ("eph", "Q2quiet"),
                                     ("offsets", "Q2quiet"),
                                     ("obs", "Q2quiet"),
                                     ("gapfill", "Q2quiet")], k)
        check("and catches up the others' gap-fills, nothing more",
              sorted(k[7:]) == [("gapfill", "Q1quiet"), ("gapfill", "Q3quiet")],
              k[7:])
        check("after which none is due",
              not any(p.get("gap_fill_due") for _s, p in
                      db.load_cache(conn, config.SITE).values()))
        n = len(mpc.log)
        update_neocp.run_cycle(conn, now=t0 + 3000)
        check("and the next unchanged list is one request again",
              mpc.kinds(n) == [("list", None)], mpc.kinds(n))
    finally:
        restore()


def test_a_long_cycle_leaves_the_rest_for_the_next():
    """One request at a time makes a cold start slow, so a cycle stops
    starting new objects once config.MPC_FETCH_BUDGET_S is spent and ends
    cleanly -- its data kept -- rather than being killed by a timeout and
    starting cold again. The objects left over are fetched by the next
    cycle, even if the list has not changed.
    """
    conn, mpc, restore = _cycle_fixture(THREE_OBJECTS)
    prev = config.MPC_FETCH_BUDGET_S
    try:
        check("the budget leaves a cycle well inside systemd's 540 s",
              prev <= 300, prev)
        config.MPC_FETCH_BUDGET_S = 5          # mock seconds: about an object
        code = update_neocp.run_cycle(conn)
        first = [d for kind, d in mpc.kinds() if kind == "eph"]
        check("a cycle whose budget runs out ends cleanly, exit 0",
              code == 0 and 0 < len(first) < 3, (code, first))
        n = len(mpc.log)
        config.MPC_FETCH_BUDGET_S = prev
        code = update_neocp.run_cycle(conn)
        k = mpc.kinds(n)
        rest = [d for kind, d in k if kind == "eph"]
        check("the next cycle fetches the rest, though the list is unchanged",
              code == 0 and k[0] == ("list", None)
              and sorted(first + rest) == ["Q1quiet", "Q2quiet", "Q3quiet"]
              and not {"info", "classes"} & {kind for kind, _d in k}, k)
    finally:
        config.MPC_FETCH_BUDGET_S = prev
        restore()


def test_l01_s_own_astrometry_takes_an_object_off_the_map_next_cycle():
    """The board drops an object once L01 has observed it, and must do so on
    the first cycle after MPC posts L01's astrometry -- never later.

    New astrometry changes the object's NEOCP row (its count, arc or
    "Updated" note), the row is the cache signature, and a changed signature
    refetches everything about the object, its astrometry included; L01's
    code in it discards the object ALREADY_OBSERVED, and sky_rows() -- what
    the map draws -- no longer has it. Quiet cycles never stand in the way.
    """
    import app as appmod

    conn, mpc, restore = _cycle_fixture(THREE_OBJECTS)
    try:
        t0 = time.time()
        update_neocp.run_cycle(conn, now=t0)
        update_neocp.run_cycle(conn, now=t0 + 600)       # quiet
        rows = {r["desig"]: r for r in db.load_targets(conn)}
        on_map = [r["desig"] for r in appmod.sky_rows(db.load_targets(conn))]
        check("before: the object is observable and on the map",
              rows["Q1quiet"]["observable"] and "Q1quiet" in on_map,
              (rows["Q1quiet"]["discard_reasons"], on_map))

        # L01 observes it; MPC posts the astrometry and updates the row.
        mpc.codes["Q1quiet"] = ["F51", "F51", "L01", "L01"]
        mpc.listing = THREE_OBJECTS.replace(
            _neocp_line("Q1quiet", 5, 0.08, "Added Dec. 8.05 UT"),
            _neocp_line("Q1quiet", 7, 0.12, "Updated Dec. 8.42 UT"))
        n = len(mpc.log)
        code = update_neocp.run_cycle(conn, now=t0 + 1200)
        k = mpc.kinds(n)
        check("the cycle that sees the changed row refetches its astrometry",
              code == 0 and ("obs", "Q1quiet") in k, k)
        check("and only that object's",
              [x for x in k if x[0] == "obs"] == [("obs", "Q1quiet")], k)
        rows = {r["desig"]: r for r in db.load_targets(conn)}
        on_map = [r["desig"] for r in appmod.sky_rows(db.load_targets(conn))]
        check("it is discarded ALREADY_OBSERVED in that same cycle",
              "ALREADY_OBSERVED" in (rows["Q1quiet"]["discard_reasons"] or "")
              and not rows["Q1quiet"]["observable"],
              rows["Q1quiet"]["discard_reasons"])
        check("and is off the map, while the others stay on it",
              "Q1quiet" not in on_map
              and {"Q2quiet", "Q3quiet"} <= set(on_map), on_map)

        # A re-posting that changes neither the count nor the arc -- only
        # the note -- is caught as well.
        mpc.codes["Q2quiet"] = ["F51", "L01"]
        mpc.listing = mpc.listing.replace(
            _neocp_line("Q2quiet", 4, 0.05, "Added Dec. 8.07 UT"),
            _neocp_line("Q2quiet", 4, 0.05, "Updated Dec. 8.43 UT"))
        n = len(mpc.log)
        update_neocp.run_cycle(conn, now=t0 + 1800)
        on_map = [r["desig"] for r in appmod.sky_rows(db.load_targets(conn))]
        check("a row whose only change is its Updated note is refetched too",
              ("obs", "Q2quiet") in mpc.kinds(n) and "Q2quiet" not in on_map,
              (mpc.kinds(n), on_map))
        check("the signature carries the note",
              ephemeris.signature({"nobs": 4, "arc_days": 0.05,
                                   "update_note": "Added Dec. 8.07 UT"})
              != ephemeris.signature({"nobs": 4, "arc_days": 0.05,
                                      "update_note": "Updated Dec. 8.43 UT"}))
    finally:
        restore()


def test_mpc_trouble_stops_the_cycle_and_backs_off():
    """A 429, any 5xx, a timeout or a refused connection ends the cycle on
    the spot, with no retry, and nothing more is asked of MPC for 30
    minutes, doubling while it repeats up to 4 hours (longer if MPC's
    Retry-After says so); a clean cycle resets it. Exit code 75 throughout,
    so the workflow keeps the data -- and the backoff in it -- but publishes
    nothing.
    """
    import requests

    conn, mpc, restore = _cycle_fixture(THREE_OBJECTS)
    try:
        t = time.time()
        check("a warm start", update_neocp.run_cycle(conn, now=t) == 0)
        TROUBLE = update_neocp.EXIT_MPC_TROUBLE

        def cycle(at, fail=None):
            mpc.fail = fail
            n = len(mpc.log)
            code = update_neocp.run_cycle(conn, now=at)
            mpc.fail = None
            return code, mpc.kinds(n)

        def state():
            return (float(db.get_meta(conn, "mpc_backoff_s", 0)),
                    float(db.get_meta(conn, "mpc_backoff_until", 0)))

        t += 600
        code, k = cycle(t, ("list", None, 429, {"Retry-After": "7200"}))
        check("a 429 is exit 75 after that one request",
              code == TROUBLE and k == [("list", None)], (code, k))
        check("and MPC's longer Retry-After is honoured over the 30 minutes",
              state() == (1800, t + 7200), state())
        check("the board says why",
              "429" in (db.get_meta(conn, "last_error", site=config.SITE) or "")
              and db.get_meta(conn, "last_update_ok", site=config.SITE) == "0")
        code, k = cycle(t + 600)
        check("a cycle inside the backoff makes no request at all, exit 75",
              code == TROUBLE and k == [], (code, k))
        code, k = cycle(t + 7199)
        check("not even a second before it ends", code == TROUBLE and k == [])

        t += 7200
        code, k = cycle(t, ("list", None, 503, {}))
        check("a 503 after it: exit 75, and the backoff doubles to an hour",
              code == TROUBLE and k == [("list", None)]
              and state() == (3600, t + 3600), (code, k, state()))
        t += 3600
        code, k = cycle(t, ("list", None,
                            requests.exceptions.ReadTimeout("slow"), None))
        check("a timeout: exit 75, two hours",
              code == TROUBLE and state() == (7200, t + 7200), state())
        t += 7200
        cycle(t, ("list", None, requests.exceptions.ConnectionError("x"), None))
        check("a refused connection: four hours", state() == (14400, t + 14400),
              state())
        t += 14400
        cycle(t, ("list", None, 502, {}))
        check("and never more than four", state() == (14400, t + 14400),
              state())

        t += 14400
        code, k = cycle(t)
        check("a clean cycle after it is exit 0 and resets the backoff",
              code == 0 and state()[0] == 0, (code, state()))
        t += 600
        cycle(t, ("list", None, 500, {}))
        check("so the next trouble starts again from 30 minutes",
              state() == (1800, t + 1800), state())

        # Trouble in the middle of a cycle: nothing after it, no retry, and
        # what was complete before it is kept.
        t += 1800
        mpc.listing = (_neocp_line("Q1quiet", 9, 0.30, "Updated Dec. 8.50 UT")
                       + _neocp_line("Q2quiet", 9, 0.30, "Updated Dec. 8.50 UT")
                       + _neocp_line("Q3quiet", 9, 0.30, "Updated Dec. 8.50 UT"))
        before = db.get_meta(conn, "neocp_list_fingerprint")
        code, k = cycle(t, ("offsets", "Q2quiet", 503, {}))
        check("trouble mid-cycle stops it at that very request",
              code == TROUBLE and k[-1] == ("offsets", "Q2quiet")
              and k.count(("offsets", "Q2quiet")) == 1, k)
        sig1 = db.load_cache(conn, config.SITE)["Q1quiet"][0]
        check("an object completed before the trouble is kept",
              sig1 == "9|0.3|Updated Dec. 8.50 UT", sig1)
        check("but the list is not recorded as seen, so the next cycle is "
              "not taken for a quiet one",
              db.get_meta(conn, "neocp_list_fingerprint") == before)
        check("and the backoff doubles from the 30 minutes before it "
              "to an hour", state() == (3600, t + 3600),
              state())
        code, k = cycle(t + 3600)
        check("after the backoff the cycle resumes where it stopped",
              code == 0 and ("eph", "Q1quiet") not in k
              and ("eph", "Q2quiet") in k and ("eph", "Q3quiet") in k, k)

        # A 404 for one object is that object's problem, not trouble.
        mpc.listing = mpc.listing.replace("9   0.30", "10   0.31", 1)
        code, k = cycle(t + 4200, ("obs", "Q1quiet", 404, {}))
        check("an ordinary 4xx is not trouble: the cycle goes on, exit 0",
              code == 0 and state()[0] == 0, (code, k))
    finally:
        restore()


def test_the_exit_code_reaches_the_workflow():
    """main() returns run_cycle()'s code: 0 clean, 75 MPC trouble or a
    running backoff, 1 for anything else."""
    prev_argv, prev_log = sys.argv, update_neocp.setup_logging
    conn, mpc, restore = _cycle_fixture(THREE_OBJECTS)
    real_update = update_neocp.run_update
    try:
        conn.close()
        sys.argv = ["update_neocp.py", "--no-history"]
        update_neocp.setup_logging = lambda verbose=False: None
        check("a clean cycle exits 0", update_neocp.main() == 0)
        mpc.fail = ("list", None, 503, {})
        check("MPC trouble exits 75", update_neocp.main() == 75)
        mpc.fail = None
        n = len(mpc.log)
        check("so does a cycle inside the backoff, with no request",
              update_neocp.main() == 75 and len(mpc.log) == n)
        c = db.connect(config.DB_PATH)
        db.set_meta(c, "mpc_backoff_until", 0)
        c.close()

        def boom(*a, **k):
            raise RuntimeError("a bug")
        update_neocp.run_update = boom
        check("a crash exits 1", update_neocp.main() == 1)
    finally:
        update_neocp.run_update = real_update
        sys.argv, update_neocp.setup_logging = prev_argv, prev_log
        restore()


def main():
    # The suite runs on epyc, where config.DB_PATH is the observatory's live
    # database. For years one test wrote straight into it, and nothing caught
    # that, because a stray row in a table the board joins from `targets`
    # never renders. This is what catches it.
    live_before = _live_db_fingerprint()

    for fn in (test_the_plan_can_be_saved_from_any_browser,
               test_site, test_horizon_mask, test_analytic_matches_astropy,
               test_neocp_list_parse, test_neocp_info_column_collision,
               test_hostile_mpc_data_cannot_reach_the_page,
               test_ten_minute_ephemerides_and_their_top_ups,
               test_altaz_of_the_filled_in_rows_matches_astropy,
               test_ephemeris_row, test_ephemeris_azimuth_convention,
               test_exposure_rule, test_night_bounds, test_chronological_sort,
               test_upcoming_cards_look_forward, test_cache_signature_ignores_the_clock,
               test_plan_file_survives_dawn, test_mpc_markers,
               test_observatory_identification, test_uncertainty_plot,
               test_env_prefix_fallback,
               test_schema_migration_from_older_db,
               test_site_id_migration_keeps_every_row,
               test_l01_in_config_is_the_l01_we_had,
               test_one_cycle_builds_l01_s_board,
               test_every_page_carries_the_same_navigation,
               test_ranking_bounds, test_row_rejection_reasons,
               test_replay_ts_never_takes_the_map_down,
               test_night_archive_holds_one_row_per_target,
               test_archived_replay_endpoint,
               test_precomputed_frames_match_the_live_route,
               test_the_replay_falls_back_when_nothing_is_precomputed,
               test_the_browser_is_never_given_geometry_to_judge,
               test_the_replay_handle_never_opens_in_the_future,
               test_a_bad_replay_url_cannot_replace_the_map_with_prose,
               test_marks_never_cross_a_hole_in_the_ephemeris,
               test_marks_are_filtered_by_the_site_they_are_given,
               test_skymap_orientation, test_skymap_mask_wedges,
               test_moon_exclusion_locus, test_skymap_marks,
               test_priority_bump_is_fully_gone,
               test_offsets_parse_with_the_fast_motion_flag,
               test_cache_schema_forces_one_refetch,
               test_prevdes_parsing_keeps_what_ground_truth_needs,
               test_archived_run_import,
               test_history_page_survives_missing_columns,
               test_target_history_section_survives_missing_columns,
               test_history_backfill_and_resolution,
               test_nothing_served_reaches_the_retired_tables,
               test_ds42_column,
               test_ds42_score_parsing,
               test_ds42_never_breaks_an_update_cycle,
               test_ds42_scores_are_stored_once_and_survive_pruning,
               test_frame_speed_table,
               test_plan_line_carries_the_frame_instruction,
               test_keepout_wedge,
               test_plan_file_never_publishes_a_stale_pointing_line,
               test_altitude_plot,
               test_moon_phase_geometry, test_ephemeris_track_matches_row,
               test_plan_sync_button_and_the_toolbar_it_merged_past,
               test_interpolate_clamps_to_the_right_end,
               test_ephemeris_refetched_when_its_window_runs_out,
               test_a_poll_patches_the_table_instead_of_rebuilding_it,
               test_every_page_carries_the_origin_notice,
               test_no_pointing_line_is_invented_across_a_gap,
               test_a_refused_target_is_refused_everywhere,
               test_an_mpc_row_survives_the_round_trip,
               test_derived_distance_agrees_with_jpl,
               test_a_distance_is_refused_rather_than_guessed,
               test_the_map_uses_mpc_s_own_colours,
               test_mpc_class_table_is_read_by_its_own_header,
               test_the_board_works_under_a_url_prefix,
               test_the_static_export_is_self_contained,
               test_the_update_window,
               test_mpc_is_asked_one_thing_at_a_time_with_a_pause,
               test_a_quiet_cycle_asks_mpc_for_the_list_alone,
               test_a_long_cycle_leaves_the_rest_for_the_next,
               test_l01_s_own_astrometry_takes_an_object_off_the_map_next_cycle,
               test_mpc_trouble_stops_the_cycle_and_backs_off,
               test_the_exit_code_reaches_the_workflow):
        print(f"\n{fn.__name__}:")
        fn()

    print("\nno_test_touched_the_live_database:")
    if live_before is None:
        check("no deployment database here to protect", True,
              "config.DB_PATH does not exist")
    else:
        after = _live_db_fingerprint()
        check("the deployment's tables are unchanged",
              after is not None and after[0] == live_before[0],
              f"{live_before[0]} -> {after[0] if after else None}")
        check("no archived night or retired table was changed",
              after is not None and after[1] == live_before[1])

    print()
    if FAILURES:
        print(f"{len(FAILURES)} FAILED: {', '.join(FAILURES)}")
        return 1
    print("all checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
