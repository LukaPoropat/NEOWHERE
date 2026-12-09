"""When the published board updates: from four hours before nightfall at L01
until dawn.

"Night" is the board's own: the Sun below the site's sun_alt_max (-15 deg at
L01), the threshold observability.compute() marks the sky dark against and
the target page's altitude plot draws dusk and dawn at. The window opens
LEAD_S before the Sun goes below it, so the board is current while the
night is being planned, and closes when the Sun comes back above it.

Pure standard library -- config.py imports nothing else at the top -- so the
workflow can ask before it has installed anything:

    python nightwindow.py                 open or closed now; with
                                          $GITHUB_OUTPUT set, writes open=...
    python nightwindow.py --at 2026-12-08T12:00:00Z
    python nightwindow.py --cron-hours    the UTC hours any window reaches,
                                          for the workflow's cron line

The Sun comes from the Astronomical Almanac's low-precision formulae (good to
0.01 deg, which at -15 deg is seconds of time); the test suite holds it
against the astropy position the board itself uses.
"""

import argparse
import math
import os
import sys
import time
from datetime import datetime, timezone

import config

LEAD_S = 4 * 3600

# Coarse enough to be cheap, fine enough that the Sun cannot cross -15 deg
# twice between samples: at L01 it never culminates below -21 deg, so near
# the threshold it is always moving at several degrees an hour.
_STEP_S = 600

# WGS84, the ellipsoid astropy's EarthLocation reads the parallax constants
# against -- so the latitude here is config.SITE.lat_deg without astropy.
_WGS84_A = 6378137.0
_WGS84_F = 1 / 298.257223563


def _site(site):
    return config.SITE if site is None else site


def latitude_deg(site=None):
    """Geodetic latitude from the site's MPC parallax constants."""
    s = _site(site)
    e2 = _WGS84_F * (2 - _WGS84_F)
    p = s.rho_cos_phi * config.A_EARTH_M
    z = s.rho_sin_phi * config.A_EARTH_M
    lat = math.atan2(z, p * (1 - e2))
    for _ in range(6):
        n = _WGS84_A / math.sqrt(1 - e2 * math.sin(lat) ** 2)
        h = p / math.cos(lat) - n
        lat = math.atan2(z, p * (1 - e2 * n / (n + h)))
    return math.degrees(lat)


def sun_altitude(ts, site=None, lat_deg=None):
    """The Sun's altitude in degrees at unix time `ts`, without refraction --
    as astropy's AltAz frame gives it with no pressure set."""
    s = _site(site)
    lat = math.radians(latitude_deg(s) if lat_deg is None else lat_deg)
    n = ts / 86400.0 + 2440587.5 - 2451545.0          # days from J2000.0
    g = math.radians((357.528 + 0.9856003 * n) % 360)
    lam = math.radians((280.460 + 0.9856474 * n) % 360
                       + 1.915 * math.sin(g) + 0.020 * math.sin(2 * g))
    eps = math.radians(23.439 - 0.0000004 * n)
    ra = math.atan2(math.cos(eps) * math.sin(lam), math.cos(lam))
    dec = math.asin(math.sin(eps) * math.sin(lam))
    gmst = (18.697374558 + 24.06570982441908 * n) % 24 * 15
    ha = math.radians(gmst + s.lon_deg) - ra
    return math.degrees(math.asin(
        math.sin(lat) * math.sin(dec)
        + math.cos(lat) * math.cos(dec) * math.cos(ha)))


def nights(t0, t1, site=None):
    """Every night that overlaps [t0, t1], as (dusk, dawn) unix times: where
    the Sun goes below the site's sun_alt_max and where it comes back."""
    s = _site(site)
    lat = latitude_deg(s)

    def f(t):
        return sun_altitude(t, s, lat) - s.sun_alt_max

    def crossing(a, b, fa):
        for _ in range(12):                      # 600 s / 2**12: well under 1 s
            m = (a + b) / 2
            if (f(m) < 0) == (fa < 0):
                a = m
            else:
                b = m
        return (a + b) / 2

    # A day either side, so a night cut by the span is still found whole; on
    # a fixed grid, so a crossing comes out the same whatever span found it.
    t = (t0 - 86400) // _STEP_S * _STEP_S
    ft = f(t)
    out, dusk = [], None
    while t < t1 + 86400:
        u = t + _STEP_S
        fu = f(u)
        if ft >= 0 > fu:
            dusk = crossing(t, u, ft)
        elif ft < 0 <= fu and dusk is not None:
            dawn = crossing(t, u, ft)
            if dawn >= t0 and dusk <= t1:
                out.append((dusk, dawn))
            dusk = None
        t, ft = u, fu
    return out


def windows(t0, t1, site=None):
    """The update windows overlapping [t0, t1], as (start, end)."""
    # A window reaches LEAD_S further back than its night does.
    return [(dusk - LEAD_S, dawn)
            for dusk, dawn in nights(t0, t1 + LEAD_S, site)]


def window_at(now=None, site=None):
    """The window `now` is in, as (start, end), or None."""
    now = time.time() if now is None else now
    for w in windows(now, now, site):
        if w[0] <= now <= w[1]:
            return w
    return None


def next_start(now=None, site=None):
    """When the first window that has not yet begun opens."""
    now = time.time() if now is None else now
    for start, _end in windows(now, now + 2 * 86400, site):
        if start > now:
            return start
    raise RuntimeError("no night within two days")    # not at L01's latitude


def is_open(now=None, site=None):
    return window_at(now, site) is not None


def schedule(now=None, site=None):
    """What the published board tells its readers: whether it is updating,
    until when, and when it next starts."""
    now = time.time() if now is None else now
    w = window_at(now, site)
    return {"open": w is not None, "until": w[1] if w else None,
            "next": next_start(now, site)}


SLOT_S, SLOT_OFFSET_S = 600, 180     # runs start at :03, :13, ... UTC


def _slot_at_or_after(t):
    k = -(-(t - SLOT_OFFSET_S) // SLOT_S)          # ceiling division
    return int(k * SLOT_S + SLOT_OFFSET_S)


def next_run(now=None, site=None, lead_s=60):
    """When the next update should start: the first :03/:13/... slot at
    least `lead_s` ahead that lies in an update window."""
    now = time.time() if now is None else now
    slot = _slot_at_or_after(now + lead_s)
    if is_open(slot, site):
        return slot
    return _slot_at_or_after(next_start(slot, site))


def cron_hours(year_from, year_to, margin_s=900, site=None):
    """The UTC hours any window between the two years (inclusive) reaches,
    with `margin_s` either side, as a cron hour field such as "0-5,12-23"."""
    t0 = datetime(year_from, 1, 1, tzinfo=timezone.utc).timestamp()
    t1 = datetime(year_to + 1, 1, 1, tzinfo=timezone.utc).timestamp()
    hours = set()
    for start, end in windows(t0, t1, site):
        t = start - margin_s
        t -= t % 3600
        while t <= end + margin_s:
            hours.add(time.gmtime(t).tm_hour)
            t += 3600
    return _cron_field(sorted(hours))


def _cron_field(hours):
    runs, run = [], []
    for h in hours:
        if run and h == run[-1] + 1:
            run.append(h)
        else:
            if run:
                runs.append(run)
            run = [h]
    if run:
        runs.append(run)
    return ",".join(str(r[0]) if len(r) == 1 else "%d-%d" % (r[0], r[-1])
                    for r in runs)


def _parse_at(text):
    d = datetime.fromisoformat(text.replace("Z", "+00:00"))
    if d.tzinfo is None:
        d = d.replace(tzinfo=timezone.utc)
    return d.timestamp()


def _utc(ts):
    return time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime(ts))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--at", help="an ISO time to ask about instead of now")
    ap.add_argument("--cron-hours", nargs="?", const="2026-2035",
                    metavar="YEARS",
                    help="print the UTC hours any window reaches over "
                         "YEARS (default %(const)s), for the cron line")
    ap.add_argument("--next-run", action="store_true",
                    help="print when the next update should start, in Unix "
                         "seconds (with --at, counted from that time)")
    args = ap.parse_args(argv)

    if args.cron_hours:
        a, _, b = args.cron_hours.partition("-")
        print(cron_hours(int(a), int(b or a)))
        return 0

    now = _parse_at(args.at) if args.at else time.time()
    if args.next_run:
        print(next_run(now))
        return 0
    s = schedule(now)
    if s["open"]:
        print(f"open: {_utc(now)} is in the update window, which closes at "
              f"dawn, {_utc(s['until'])}")
    else:
        print(f"closed: {_utc(now)} is outside the update window; the next "
              f"opens at {_utc(s['next'])}")
    out = os.environ.get("GITHUB_OUTPUT")
    if out:
        with open(out, "a") as f:
            f.write("open=%s\n" % ("true" if s["open"] else "false"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
