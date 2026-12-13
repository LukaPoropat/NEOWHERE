"""Combine the three MPC sources into analysed, filtered targets.

Sources per object:
  * neocp.txt      -- designation, digest2 score, arc, not-seen, nobs
  * neocp_info     -- q, e, a, inclination
  * confirmeph2    -- the night's ephemeris rows, computed by MPC for the site

Ordering matters: ephemeris rows are screened for observability first, and the
maximum-altitude row is then the best *observable* moment, not the object's
astronomical peak (which is often in daylight). The legacy planner does the
same thing; getting it backwards would schedule targets for noon.

Everything here is relative to the observatory, so every entry point takes a
`site`; passing none means config.SITE, L01.
"""

import time

import config
import ephemeris
import observability


def _site(site):
    """The site to work on. None means config.SITE, L01."""
    return config.SITE if site is None else site


def night_bounds(now=None, site=None):
    """The observing night containing `now`, as (start_ts, end_ts) UTC.

    A night runs from the site's rollover hour to the same hour the next day,
    so a session spanning midnight stays a single unit.
    """
    now = now if now is not None else time.time()
    t = time.gmtime(now)
    day_start = now - (t.tm_hour * 3600 + t.tm_min * 60 + t.tm_sec)
    start = day_start + _site(site).night_rollover_hour_ut * 3600
    if now < start:
        start -= 86400
    return start, start + 86400


def night_label(now=None, site=None):
    start, _ = night_bounds(now, site)
    return time.strftime("%Y-%m-%d", time.gmtime(start))


def row_rejections(row, night_end_ts, site=None):
    """Why this ephemeris row cannot be observed. Empty means it can.

    These are hard limits only -- physics and the clock. The horizon mask is
    deliberately NOT here: see row_mask_flags below and the HARDNESS note on
    the site's horizon mask. A sector that is merely light-polluted must never
    delete a target, because an object discovered there would then never
    appear on the board at all.
    """
    s = _site(site)
    out = []
    if row.sun_alt > s.sun_alt_max:
        out.append("nearSun")
    if row.alt < s.min_alt:
        out.append("altLow")
    if row.moon_dist < s.moon_sep_min:
        out.append("nearMoon")
    if row.ts > night_end_ts:
        out.append("tooLate")
    if row.motion < s.min_motion:
        out.append("tooSlow")

    # Equipment safety first, and unconditionally: a row inside a keep-out
    # wedge can never become usable, so it can never be the peak, the pointing
    # row, or a line in the plan file. Nothing downstream has to remember to
    # re-check it.
    if observability.keepout_violation(row.az, row.alt, s):
        out.append("keepOut")

    reason, hard = observability.mask_violation(row.az, row.alt, s)
    if reason and hard:
        out.append(reason)
    if s.max_altitude is not None and row.alt > s.max_altitude:
        out.append("tooHigh")
    return out


def row_mask_flags(row, site=None):
    """Soft horizon-mask warnings for one row. Empty means clear sky.

    A flagged row stays perfectly usable. The flag exists so the board can
    say 'this one is down the light dome' rather than quietly losing it.
    """
    s = _site(site)
    reason, hard = observability.mask_violation(row.az, row.alt, s)
    if reason and not hard:
        idx = int(observability.sector_index(row.az))
        return [f"{reason}:{s.sector_names[idx]}"]
    return []


def usable_rows(eph, night_end_ts, site=None):
    """Rows we can actually observe, plus a count of why the rest were cut.

    Soft mask warnings are counted in the same report under a `soft:` prefix,
    so the detail page can show how much of a night sits in poor sky without
    those rows having been removed.
    """
    s = _site(site)
    keep, report = [], {}
    for r in eph.rows:
        reasons = row_rejections(r, night_end_ts, s)
        if reasons:
            report[reasons[0]] = report.get(reasons[0], 0) + 1
            continue
        keep.append(r)
        for f in row_mask_flags(r, s):
            key = "soft:" + f
            report[key] = report.get(key, 0) + 1
    return keep, report


def _best_row(rows, site=None):
    """Highest row, preferring sky that carries no soft warning.

    Without the preference an object could advertise a fine 60-degree peak
    that happens to sit straight down the light dome, while a slightly lower
    but clean moment went unmentioned. Only if every row is flagged does the
    peak come from a flagged one -- and then the target is badged.
    """
    s = _site(site)
    clean = [r for r in rows if not row_mask_flags(r, s)]
    pool = clean or rows
    return max(pool, key=lambda r: r.alt), not clean


def analyze(target, eph, orbit, now=None, site=None):
    """Annotate one target in place with ephemeris-derived fields and the
    reasons, if any, that it should not be observed from this site tonight."""
    s = _site(site)
    now = now if now is not None else time.time()
    _, night_end = night_bounds(now, s)
    discard = []

    target["q"] = orbit.get("q") if orbit else None
    target["e"] = orbit.get("e") if orbit else None
    target["incl"] = orbit.get("incl") if orbit else None

    target["eph_error"] = eph.error if eph else "not fetched"
    target["map_url"] = eph.map_url if eph else None
    target["offsets_url"] = eph.offsets_url if eph else None

    rows, report = usable_rows(eph, night_end, s) if eph else ([], {})
    # MPC's own row nearest the pointing time, for crosscheck_all: the rows
    # between MPC's are computed here, so checking one of them would only
    # check this code against itself.
    mpc_rows = [r for r in (eph.rows if eph else []) if not r.derived]
    at_check = now + s.interpolate_ahead_s
    target["mpc_row"] = (min(mpc_rows, key=lambda r: abs(r.ts - at_check))
                         if mpc_rows else None)
    target["eph_rows_total"] = len(eph.rows) if eph else 0
    target["eph_rows_usable"] = len(rows)
    target["eph_report"] = report

    # --- object-level filters, cheapest first ---
    if target["score"] < s.min_score:
        discard.append("LOW_SCORE")
    if target["arc_days"] < s.min_arc_days:
        discard.append("SHORT_ARC")
    if target["not_seen_days"] > s.max_not_seen_days:
        discard.append("NOT_SEEN")
    if target["desig"] in s.blacklist:
        discard.append("BLACKLISTED")

    if s.neo_only and target["q"] is not None and target["e"] is not None:
        if not (target["q"] < s.neo_q_max or target["e"] > s.neo_e_min):
            discard.append("NOT_NEO")

    sc = target.get("scatteredness")
    if sc:
        target["scattered_warn"] = (sc[0] > s.scatteredness_warn[0]
                                    or sc[1] > s.scatteredness_warn[1])
        if (sc[0] > s.max_scatteredness[0]
                or sc[1] > s.max_scatteredness[1]):
            discard.append("TOO_SCATTERED")

    if s.skip_already_observed and target.get("observed_from_site"):
        discard.append("ALREADY_OBSERVED")

    # --- ephemeris-level ---
    if not rows:
        discard.append("NO_WINDOW")
        target.update(max_alt_row=None, nearest_row=None, interp_row=None,
                      live_row_is_now=False, frames=None, frame_sec=None,
                      frame_motion=None,
                      max_alt_ts=None, max_alt=None, max_alt_az=None,
                      exposure_min=None, window_minutes=0.0,
                      window_start_ts=None, window_end_ts=None, mpc_flag=None,
                      mask_flags=[])
    else:
        # MPC marks fast-moving ephemeris rows with ! or !!. It is a per-row
        # property that can change through a night, so the object-level badge
        # is the strongest marker over the rows we could actually observe.
        target["mpc_flag"] = ("!!" if any(r.flag == "!!" for r in rows)
                              else "!" if any(r.flag == "!" for r in rows)
                              else None)

        best, all_flagged = _best_row(rows, s)
        target["max_alt_row"] = best
        target["max_alt_ts"] = best.ts
        target["max_alt"] = best.alt
        # Azimuth at the peak, so the board can say which way to point and the
        # mask badge can name the sector the best moment actually falls in.
        target["max_alt_az"] = best.az
        target["exposure_min"] = best.exposure_minutes(s)
        # Frames are set by the speed at the SAME row obsExposure uses -- the
        # best-altitude moment -- so both figures on a plan line refer to one
        # instant, and neither changes under the observer as the night runs.
        target["frames"], target["frame_sec"] = best.frame_plan(s)
        target["frame_motion"] = best.motion

        # Soft mask state for the object as a whole: what the peak moment sits
        # in, and whether every usable moment tonight is compromised.
        flags = list(row_mask_flags(best, s))
        if all_flagged and flags:
            flags.append("allNight")
        target["mask_flags"] = flags
        target["window_minutes"] = _contiguous_window(rows, now)
        # Span of the observable rows, for the night timeline.
        target["window_start_ts"] = min(r.ts for r in rows)
        target["window_end_ts"] = max(r.ts for r in rows)

        if best.vmag > s.max_mag:
            discard.append("TOO_FAINT")

        at = now + s.interpolate_ahead_s
        target["nearest_row"] = min(rows, key=lambda r: abs(r.ts - at))
        # Interpolate within the observable rows only. Interpolating over the
        # raw set clamps to the first row of the ephemeris, which is often in
        # daylight, and emits a live pointing line with the sun up.
        target["interp_row"] = ephemeris.ObjectEphemeris(
            target["desig"], rows).interpolate_at(at)
        # Whether that row genuinely refers to `at`, or was clamped to the end
        # of the usable span because the target has not risen yet or its window
        # has already closed. Only a genuine one may be published as a
        # pointable line -- see output.plan_entry.
        target["live_row_is_now"] = (
            target["interp_row"] is not None
            and abs(target["interp_row"].ts - at) < 60.0)

    target["discard_reasons"] = discard
    target["observable"] = not discard
    return target


def _contiguous_window(rows, now):
    """Minutes of usable time remaining, from the ephemeris row spacing."""
    if not rows:
        return 0.0
    future = [r for r in rows if r.ts >= now]
    if not future:
        return 0.0
    ordered = sorted(future, key=lambda r: r.ts)
    step = 3600.0
    if len(ordered) > 1:
        step = min(b.ts - a.ts for a, b in zip(ordered, ordered[1:])) or 3600.0
    return round(len(ordered) * step / 60.0, 1)


def crosscheck_all(targets, at_ts, site=None):
    """Recompute MPC's alt/az/moon with astropy and flag disagreements.

    MPC stays the source of truth; this exists so a silent change in their
    page format surfaces as a flagged mismatch instead of quietly wrong sky
    positions. So it checks MPC's own row nearest `at_ts` (pipeline stores it
    as mpc_row), at that row's own time -- never one of the rows the board
    fills in between MPC's, which are computed from the same parsed numbers
    and would always agree. Position is judged as one angle on the sky, so a
    target near the zenith, where MPC's whole-degree azimuth swings, is not
    flagged for an azimuth that means nothing there.
    """
    for t in targets:
        t.setdefault("crosscheck", None)
    if not config.CROSSCHECK:
        return targets

    todo = [t for t in targets
            if t.get("mpc_row") is not None
            and abs(t["mpc_row"].ts - at_ts) <= config.MPC_STEP_S]
    by_ts = {}
    for t in todo:
        by_ts.setdefault(t["mpc_row"].ts, []).append(t)

    for ts, group in by_ts.items():
        try:
            ours = observability.altaz_batch(
                [t["mpc_row"].ra_deg for t in group],
                [t["mpc_row"].dec_deg for t in group], ts, _site(site))
        except Exception as e:
            for t in group:
                t["crosscheck"] = {"error": f"{type(e).__name__}: {e}"}
            continue
        for t, o in zip(group, ours):
            row = t["mpc_row"]
            d_alt = abs(o["alt"] - row.alt)
            d_az = abs(((o["az"] - row.az + 180) % 360) - 180)
            d_moon = abs(o["moon_sep"] - row.moon_dist)
            sep = float(observability.angular_separation(
                o["alt"], o["az"], row.alt, row.az))
            t["crosscheck"] = {
                "d_alt": round(d_alt, 2), "d_az": round(d_az, 2),
                "d_sky": round(sep, 2), "d_moon": round(d_moon, 2),
                "alt_ours": round(o["alt"], 2), "az_ours": round(o["az"], 2),
                "ok": (d_alt <= config.CROSSCHECK_ALT_TOL_DEG
                       and sep <= config.CROSSCHECK_AZ_TOL_DEG
                       and d_moon <= config.CROSSCHECK_MOON_TOL_DEG),
            }
    return targets
