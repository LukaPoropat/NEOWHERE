"""Per-object ephemerides from the MPC confirmation-page CGI.

MPC generates these for our site directly (obscode=L01), which is where sky
motion, moon distance and solar altitude come from -- none of which appear in
the NEOCP list feed. One request returns a whole night for one object.

The legacy planner fetches an object's ephemeris once, the first time it is
seen, and never again. That is why a target rejected early in the evening for
being too low stays rejected after it has risen. Here the fetch is cached
against a signature of the object's NEOCP row, so it repeats only when new
observations actually change the solution.
"""

import calendar
import math
import datetime as dt
import re

from bs4 import BeautifulSoup

import config
import mpchttp
import neodistance


def _site(site):
    """The site to work on. None means config.SITE, L01.

    MPC computes an ephemeris for one observatory code, so every fetch here
    is for L01's code -- the only per-object request the update cycle makes.
    """
    return config.SITE if site is None else site

# Version of the cached payload's CONTENT, not its shape. Bump it whenever a
# parser changes what we would extract from the same page, so every cached
# entry is refetched once.
#
# Without this a parser fix never reaches objects already cached: an entry is
# only refreshed when its signature changes, and the signature tracks new
# astrometry, not our own bugs. Entries would keep serving the wrong result
# until the object happened to be observed again.
#
#   2 -- offsets regex now tolerates MPC's trailing ! / !! motion flag, which
#        had been silently discarding the uncertainty cloud of every fast
#        mover.
#   3 -- payloads now carry gap_fill_lines, the floor-free ephemeris the
#        altitude plot uses to fill holes where MPC withheld rows. Without a
#        bump an entry cached at 2 is still perfectly valid by every other
#        test, so it is never refetched and simply has no gap-fill data --
#        measured as 106 of 114 objects silently keeping a gapped plot.
#   4 -- payloads now carry obs_records, the raw 80-column astrometry the
#        fetch was already downloading and discarding. Same failure mode as 3
#        if not bumped, and worse here: the records cannot be fetched back
#        later, because MPC stops serving an object's astrometry once it
#        leaves NEOCP. Measured attrition is 17 of 77 objects overnight.
CACHE_SCHEMA = 4

# Row layout, whitespace separated:
#   0    1  2   3      4  5   6    7   8  9   10     11     12     13    14   15   16    17    18   19
#   2026 09 10 2000   02 30 34.7 +36 47 19  118.3   16.4  391.9  047.2  240  +23  -26  0.00   115  -28
#   <-----date----->  <--R.A.--> <-Decl.->  Elong.     V  "/min   P.A.  Azi  Alt  Sun Phase  Dist  Alt
_I_ELONG, _I_V, _I_MOTION, _I_PA = 10, 11, 12, 13
_I_AZ, _I_ALT, _I_SUNALT, _I_PHASE, _I_MOONDIST, _I_MOONALT = 14, 15, 16, 17, 18, 19
_MIN_FIELDS = 20


def _to_unix_utc(y, mo, d, hhmm):
    """Ephemeris timestamps are UTC. The legacy code pushes them through
    time.mktime(), which reinterprets them as local time; the error largely
    cancels because it does the same to 'now', but it is wrong on its face."""
    return calendar.timegm(
        dt.datetime(int(y), int(mo), int(d), int(hhmm[:2]), int(hhmm[2:])).timetuple())


class Row:
    """One ephemeris line."""

    __slots__ = ("line", "ts", "ra_deg", "dec_deg", "elong", "vmag", "motion",
                 "pa", "az", "az_mpc", "alt", "sun_alt", "moon_phase",
                 "moon_dist", "moon_alt", "flag", "derived")

    def __init__(self, line):
        p = line.split()
        if len(p) < _MIN_FIELDS:
            raise ValueError("short ephemeris row")
        self.line = line.rstrip()
        self.derived = False   # True for the board's rows between MPC's
        self.ts = _to_unix_utc(p[0], p[1], p[2], p[3])

        self.ra_deg = (float(p[4]) + float(p[5]) / 60 + float(p[6]) / 3600) * 15.0
        sign = -1.0 if p[7].startswith("-") else 1.0
        self.dec_deg = sign * (abs(float(p[7])) + float(p[8]) / 60 + float(p[9]) / 3600)

        self.elong = float(p[_I_ELONG])
        self.vmag = float(p[_I_V])
        self.motion = float(p[_I_MOTION])
        self.pa = float(p[_I_PA])
        # MPC reports azimuth measured from SOUTH; everything else here (the
        # dome mask, the sky map, astropy) uses the compass convention from
        # north. Verified against astropy: MPC 228.0 vs ours 48.2, MPC 244.5
        # vs ours 64.6, with altitudes agreeing to better than half a degree.
        # The legacy planner carries the same +180 in its sky-map code.
        self.az_mpc = float(p[_I_AZ])
        self.az = (self.az_mpc + 180.0) % 360.0
        self.alt = float(p[_I_ALT])
        self.sun_alt = float(p[_I_SUNALT])
        self.moon_phase = float(p[_I_PHASE])
        self.moon_dist = float(p[_I_MOONDIST])
        self.moon_alt = float(p[_I_MOONALT])
        stripped = self.line.rstrip()
        self.flag = "!!" if stripped.endswith("!!") else (
            "!" if stripped.endswith("!") else "")

    @property
    def utc(self):
        return dt.datetime.fromtimestamp(self.ts, dt.timezone.utc)

    def exposure_minutes(self, site=None):
        """The observatory's own rule, recovered from the legacy planner.

        Clamped at the floor: the formula is unbounded below and returns
        negative minutes for anything brighter than about V=16.
        """
        s = _site(site)
        mins = (s.exposure_base_min
                + (self.vmag - s.exposure_ref_mag)
                * s.exposure_min_per_mag)
        return round(max(mins, s.exposure_floor_min), 2)

    def frame_seconds(self, site=None):
        """Seconds per frame for this row's sky motion, from the
        observatory's own speed table.

        The faster an object moves, the shorter each frame must be to keep it
        from trailing across the detector. Bounds are upper-inclusive.
        """
        s = _site(site)
        for limit, seconds in s.exposure_speed_bands:
            if self.motion <= limit:
                return seconds
        return s.exposure_fastest_sec

    def frame_plan(self, site=None):
        """(frames, seconds) -- the instruction for this row."""
        s = _site(site)
        return s.exposure_frames, self.frame_seconds(s)

    def as_dict(self):
        return {k: getattr(self, k) for k in self.__slots__}


def track(lines, h=None):
    """(ts, compass azimuth, altitude, geocentric distance) per parseable line.

    The distance is derived, not MPC's -- see neodistance -- and is None
    unless an absolute magnitude is supplied, and None again for any sample
    whose geometry the derivation refuses. It rides along here rather than
    being computed once per object because it MOVES: a candidate closing on
    Earth changes distance measurably across one night, and those are exactly
    the objects whose colour matters.

    The sky map redraws on every page load so its positions are current
    rather than up to ten minutes stale, which means re-reading the cached
    ephemeris of every observable target on each request. Building full Row
    objects for that is wasted work -- the map needs three numbers per line.

    It deliberately reuses the same field indices and the same +180 azimuth
    conversion as Row rather than repeating them: a second, drifting copy of
    the south-versus-north convention is exactly the bug that would rotate
    the whole map through half a turn without anything failing.
    """
    out = []
    for line in lines:
        p = line.split()
        if len(p) < _MIN_FIELDS:
            continue
        try:
            delta = None
            if h is not None:
                delta = neodistance.solve(float(p[_I_V]), h,
                                          float(p[_I_ELONG]))
            out.append((_to_unix_utc(p[0], p[1], p[2], p[3]),
                        (float(p[_I_AZ]) + 180.0) % 360.0,
                        float(p[_I_ALT]),
                        delta))
        except (ValueError, IndexError):
            continue
    out.sort()
    return out


class ObjectEphemeris:
    def __init__(self, desig, rows, offsets_url=None, map_url=None,
                 observations_url=None, error=None):
        self.desig = desig
        self.rows = rows
        self.offsets_url = offsets_url
        self.map_url = map_url
        self.observations_url = observations_url
        self.error = error

    def __bool__(self):
        return bool(self.rows)

    def max_altitude_row(self):
        return max(self.rows, key=lambda r: r.alt) if self.rows else None

    def nearest_to(self, ts):
        return min(self.rows, key=lambda r: abs(r.ts - ts)) if self.rows else None

    def _typical_step(self, rows):
        """Median spacing between samples, in seconds.

        The same quantity skymap._spacing() computes for a plotted track, and
        for the same purpose: it is what tells a gap between two consecutive
        samples apart from the ordinary interval between them.
        """
        if len(rows) < 2:
            return 3600.0
        gaps = sorted(b.ts - a.ts for a, b in zip(rows, rows[1:]))
        return gaps[len(gaps) // 2] or 3600.0

    def interpolate_at(self, ts):
        """Linear alt/az interpolation between the bracketing rows.

        The legacy planner evaluates at now + 600 s so the coordinates account
        for slew time; we keep that, but rebuild the output line from the data
        instead of splicing the original string, which corrupts it.

        Returns None when `ts` falls in a hole. An ephemeris is not one
        continuous run: MPC suppresses every row below the server floor, so a
        target that sets and rises again leaves hours of nothing in the middle
        while the samples either side stay CONSECUTIVE in the list. Blending
        across that produces a smooth, plausible and entirely invented
        position -- and because the blended row is stamped with the requested
        `ts`, live_row_is_now() then reads it as current and the plan file
        publishes it as the one line you are meant to slew to.

        Measured on the live board at 15:05 UT: or09023 published a pointing
        line at altitude +35 with the sun at -33, interpolated across the
        daylight hole between 02:30 and 22:00. The MPC's own row for that
        instant says -31, and astropy agrees to half a degree. It was 17:00
        in the afternoon.

        skymap._covers() already refuses this for markers, which is why the
        map went dark for those targets while the plan file did not. This is
        the same rule for the line the telescope is actually driven from.
        """
        if not self.rows:
            return None
        rows = sorted(self.rows, key=lambda r: r.ts)
        if ts <= rows[0].ts:
            return rows[0]
        if ts >= rows[-1].ts:
            return rows[-1]
        step = self._typical_step(rows)
        for a, b in zip(rows, rows[1:]):
            if a.ts <= ts <= b.ts:
                # Landing on a sample is that sample, however wide the hole
                # beyond it -- nothing is blended in.
                if ts == a.ts:
                    return a
                if ts == b.ts:
                    return b
                if b.ts - a.ts > step:
                    return None
                out = between(a, b, ts)
                return out
        return rows[-1]


def _rates(r):
    """MPC's sky motion of a row as (d RA, d Dec) in degrees per second."""
    m = r.motion / 3600.0 / 60.0               # "/min -> deg/s
    pa = math.radians(r.pa)
    cosd = math.cos(math.radians(r.dec_deg)) or 1e-9
    return m * math.sin(pa) / cosd, m * math.cos(pa)


def _hermite(p0, p1, v0, v1, h, f):
    """Cubic Hermite between two samples h seconds apart, at fraction f."""
    f2, f3 = f * f, f * f * f
    return ((2 * f3 - 3 * f2 + 1) * p0 + (f3 - 2 * f2 + f) * h * v0
            + (-2 * f3 + 3 * f2) * p1 + (f3 - f2) * h * v1)


def altaz(ra_deg, dec_deg, ts, site=None):
    """Compass alt/az of a topocentric J2000 position (MPC's, asked with
    Parallax=1) at a Unix time: IAU 1976 precession to the date, then the
    hour angle from mean sidereal time. Nutation, aberration and refraction
    are left out -- together well under a tenth of a degree above the
    board's altitude floor. Pure math, cheap enough for every row; the
    selftest holds it to astropy.
    """
    s = _site(site)
    jd = ts / 86400.0 + 2440587.5
    t = (jd - 2451545.0) / 36525.0
    zeta = math.radians((2306.2181 * t + 0.30188 * t * t) / 3600.0)
    z = math.radians((2306.2181 * t + 1.09468 * t * t) / 3600.0)
    theta = math.radians((2004.3109 * t - 0.42665 * t * t) / 3600.0)
    ra0, de0 = math.radians(ra_deg), math.radians(dec_deg)
    a = math.cos(de0) * math.sin(ra0 + zeta)
    b = (math.cos(theta) * math.cos(de0) * math.cos(ra0 + zeta)
         - math.sin(theta) * math.sin(de0))
    c = (math.sin(theta) * math.cos(de0) * math.cos(ra0 + zeta)
         + math.cos(theta) * math.sin(de0))
    ra = math.atan2(a, b) + z
    dec = math.asin(max(-1.0, min(1.0, c)))
    gmst = (280.46061837 + 360.98564736629 * (jd - 2451545.0)
            + 0.000387933 * t * t) % 360.0
    ha = math.radians(gmst + s.lon_deg) - ra
    lat = math.radians(s.lat_deg)
    sin_alt = (math.sin(dec) * math.sin(lat)
               + math.cos(dec) * math.cos(lat) * math.cos(ha))
    alt = math.asin(max(-1.0, min(1.0, sin_alt)))
    az = math.atan2(-math.cos(dec) * math.sin(ha),
                    math.sin(dec) * math.cos(lat)
                    - math.cos(dec) * math.sin(lat) * math.cos(ha))
    return math.degrees(alt), math.degrees(az) % 360.0


def between(a, b, ts):
    """A row at `ts` between two consecutive MPC rows.

    The position follows a cubic through both rows using MPC's own sky
    motion at each end (rate and position angle), so it bends with the
    object's path rather than cutting the chord: for a target moving 4' a
    minute that is the difference between ~45" and a few arcseconds off
    MPC's own 10-minute rows. Altitude and azimuth are computed from that
    position (altaz); the Sun, the Moon, brightness and rate change slowly
    enough to blend linearly.
    """
    span = b.ts - a.ts
    f = 0.0 if span == 0 else (ts - a.ts) / span
    out = Row(a.line)
    out.derived = True
    out.ts = ts
    (ra0, de0), (ra1, de1) = _rates(a), _rates(b)
    b_ra = a.ra_deg + (((b.ra_deg - a.ra_deg + 180) % 360) - 180)
    out.ra_deg = _hermite(a.ra_deg, b_ra, ra0, ra1, span, f) % 360.0
    out.dec_deg = _hermite(a.dec_deg, b.dec_deg, de0, de1, span, f)
    # Altitude and azimuth from that position, not blended: a straight line
    # between two rows cuts the corner of a pass near the zenith, where the
    # azimuth swings through tens of degrees between rows.
    out.alt, out.az = altaz(out.ra_deg, out.dec_deg, ts)
    out.az_mpc = (out.az - 180.0) % 360.0
    out.vmag = a.vmag + (b.vmag - a.vmag) * f
    out.motion = a.motion + (b.motion - a.motion) * f
    out.pa = (a.pa + ((((b.pa - a.pa) + 180) % 360) - 180) * f) % 360.0
    out.elong = a.elong + (b.elong - a.elong) * f
    out.sun_alt = a.sun_alt + (b.sun_alt - a.sun_alt) * f
    out.moon_dist = a.moon_dist + (b.moon_dist - a.moon_dist) * f
    out.moon_alt = a.moon_alt + (b.moon_alt - a.moon_alt) * f
    return out


def densify(rows, step_s=None):
    """MPC's rows with the rows between them filled in every `step_s`.

    Only between consecutive rows one MPC step apart: a longer gap is a
    hole (the object below the altitude floor) and is left a hole.
    """
    step_s = step_s or config.EPHEMERIS_STEP_S
    rows = sorted(rows, key=lambda r: r.ts)
    if len(rows) < 2:
        return rows
    usual = config.MPC_STEP_S
    out = []
    for a, b in zip(rows, rows[1:]):
        out.append(a)
        if b.ts - a.ts <= usual:
            t = a.ts + step_s
            while t < b.ts:
                out.append(between(a, b, t))
                t += step_s
    out.append(rows[-1])
    return out


def mpc_link(href):
    """A link scraped from an MPC page, upgraded to https, or None unless it
    points at MPC. It is both fetched and published on the board, so a
    tampered page must not turn it into a javascript: URL or another host."""
    if not href:
        return None
    href = href.strip()
    if href.startswith("http://"):
        href = "https://" + href[len("http://"):]
    return href if href.startswith(config.ALLOWED_HOSTS) else None


def from_lines(desig, lines, offsets_url=None, map_url=None,
               observations_url=None):
    """Rebuild from cached raw lines. Re-parsing is cheaper and far less
    fragile than serialising the parsed objects."""
    rows = []
    for line in lines:
        try:
            rows.append(Row(line))
        except (ValueError, IndexError):
            continue
    # MPC's 30-minute rows, with the board's 10-minute rows between them
    # (see config.EPHEMERIS_INT).
    rows = densify(rows)
    # A cache written before mpc_link existed may still hold http:// or
    # worse; every link goes through the same check on the way back in.
    return ObjectEphemeris(desig, rows, mpc_link(offsets_url),
                           mpc_link(map_url), mpc_link(observations_url))


def signature(target):
    """Changes whenever MPC posts new astrometry for the object, which is
    the reason to re-request its ephemeris -- and its observations, which is
    how L01's own measurements are noticed and the object leaves the board
    (ALREADY_OBSERVED) on the first cycle after MPC posts them.

    The observation count and the arc, and the line's "Added/Updated <date>"
    note, which MPC rewrites on every re-posting -- so even astrometry that
    replaced other measurements without changing the count or the arc is
    caught.

    Deliberately excludes not_seen_days. That field is the age of the last
    observation, so it advances with the wall clock even when nothing about
    the object has changed -- including it invalidated every cached
    ephemeris on every cycle, which silently disabled the cache entirely and
    turned a two-second update into eighty.
    """
    return (f"{target['nobs']}|{target['arc_days']}|"
            f"{(target.get('update_note') or '').strip()}")


def _post(desig, timeout=None, site=None):
    s = _site(site)
    return mpchttp.post(
        config.EPHEMERIS_URL,
        data={"mb": -30, "mf": 30, "dl": -90, "du": 90, "nl": 0, "nu": 100,
              "sort": "d", "W": "j", "obj": desig, "Parallax": 1,
              "obscode": s.obscode, "int": config.EPHEMERIS_INT, "start": 0,
              "raty": "a",
              "mot": "m", "dmot": "p", "out": "f", "sun": "x",
              "oalt": int(s.mpc_server_min_alt)},
        timeout=timeout or config.EPHEMERIS_TIMEOUT_S)


def parse(desig, html_text):
    """Extract ephemeris rows and the auxiliary links from one CGI response."""
    soup = BeautifulSoup(html_text, "lxml")
    pre = soup.find("pre")
    if pre is None:
        return ObjectEphemeris(desig, [], error="no <pre> in response")

    rows = []
    for line in pre.get_text().split("\n"):
        if "<suppressed>" in line:
            continue
        try:
            rows.append(Row(line))
        except (ValueError, IndexError):
            continue  # header and decoration lines

    offsets_url = map_url = None
    for a in pre.find_all("a"):
        label = a.get_text(strip=True)
        if label == "Offsets" and offsets_url is None:
            offsets_url = mpc_link(a.get("href"))
        elif label == "Map" and map_url is None:
            map_url = mpc_link(a.get("href"))
        if offsets_url and map_url:
            break

    obs_url = None
    for a in soup.find_all("a"):
        if a.get_text(strip=True) == "observations":
            obs_url = mpc_link(a.get("href"))
            break

    return ObjectEphemeris(desig, rows, offsets_url, map_url, obs_url)


def fetch(desig, site=None):
    """Fetch and parse one object's ephemeris. Raises only MPCTrouble,
    which must end the cycle; any other failure is the object's own."""
    try:
        r = _post(desig, site=site)
        r.raise_for_status()
        return parse(desig, r.text)
    except mpchttp.MPCTrouble:
        raise
    except Exception as e:
        return ObjectEphemeris(desig, [], error=f"{type(e).__name__}: {e}")


def _post_gap_fill(desig, timeout=None, site=None):
    """Same request as _post(), but with no altitude floor at all.

    Scoped deliberately: this exists only to fill holes in moonplot.py's
    chart when the object dips under the site's mpc_server_min_alt for part
    of the night (see update_neocp.py, whose _fetch_object and _run_site are
    the only callers of fetch_gap_fill below). The filter cascade,
    the sky map, and the uncertainty plot all keep reading the normal oalt=20
    fetch untouched, so loosening the floor here changes nothing about what
    gets filtered, ranked, or drawn anywhere else.
    """
    return mpchttp.post(
        config.EPHEMERIS_URL,
        data={"mb": -30, "mf": 30, "dl": -90, "du": 90, "nl": 0, "nu": 100,
              "sort": "d", "W": "j", "obj": desig, "Parallax": 1,
              "obscode": _site(site).obscode, "int": 1, "start": 0,
              "raty": "a",
              "mot": "m", "dmot": "p", "out": "f", "sun": "x", "oalt": -90},
        timeout=timeout or config.EPHEMERIS_TIMEOUT_S)


def fetch_gap_fill(desig, site=None):
    """The same object's ephemeris with no altitude floor. Raises only
    MPCTrouble; an empty ObjectEphemeris on any other failure, exactly like
    fetch()."""
    try:
        r = _post_gap_fill(desig, site=site)
        r.raise_for_status()
        return parse(desig, r.text)
    except mpchttp.MPCTrouble:
        raise
    except Exception as e:
        return ObjectEphemeris(desig, [], error=f"{type(e).__name__}: {e}")


def fetch_many(desigs, site=None):
    """Fetch several objects, one after another -- never in parallel; the
    pause between requests is mpchttp's."""
    s = _site(site)
    out = {}
    for d in desigs:
        e = fetch(d, site=s)
        out[e.desig] = e
    return out


# --- auxiliary pages -------------------------------------------------------

# The trailing `\s*[!]*\s*$` is the whole point. MPC appends its fast-motion
# flag AFTER the ephemeris number:
#
#     +6581   +4822      Ephemeris #    2 !!
#
# and the previous pattern anchored `$` immediately after the digits, so every
# line of a fast mover's page failed to match and the object was recorded as
# having no uncertainty data at all. Measured on a live board that was 40 of
# 103 objects, with a median motion of 17.6 "/min against 2.4 for those that
# parsed -- so it stripped the uncertainty from precisely the objects whose
# uncertainty matters most. ZTF10G9's page held 2000 real variants reaching
# 11175 arcsec from the nominal position; we read none of them.
#
# Same failure as the ObsCodes parser: a regex anchored to end-of-line, broken
# by an optional trailing token, failing silently rather than raising.
_OFFSET_RE = re.compile(
    r"([+-][0-9]+)\s+([+-][0-9]+).*?Ephemeris #\s*[0-9]+\s*!*\s*$", re.M)


def offsets(offsets_url):
    """The variant-orbit offsets behind MPC's uncertainty map.

    Roughly 2000 (dRA, dDec) pairs in arcseconds from the nominal solution --
    the points MPC plots. We already pay for this page to compute
    scatteredness, so keeping the points costs no extra request and lets the
    board draw the map itself.
    """
    if not offsets_url:
        return None
    try:
        r = mpchttp.get(offsets_url, timeout=config.NEOCP_TIMEOUT_S)
        r.raise_for_status()
        pre = BeautifulSoup(r.text, "lxml").find("pre")
        if pre is None:
            return None
        pts = [(int(a), int(b)) for a, b in _OFFSET_RE.findall(pre.get_text())]
        return pts or None
    except mpchttp.MPCTrouble:
        raise
    except Exception:
        return None


def spread(points):
    """Extent of the uncertainty cloud in arcseconds, as (dRA, dDec).

    Large values mean the predicted position is smeared over more sky than a
    single pointing can cover.
    """
    if not points:
        return None
    ras = [a for a, _ in points]
    decs = [b for _, b in points]
    return (max(ras) - min(ras), max(decs) - min(decs))


def scatteredness(offsets_url):
    """Backwards-compatible helper: fetch and reduce in one step."""
    return spread(offsets(offsets_url))


def observations(observations_url, mpc_code=None, site=None):
    """Who has observed this object, from its 80-column astrometry.

    One fetch answers two questions: whether our own site is already among
    the observers, and which observatory discovered it. Column 13 carries an
    asterisk on the discovery record; columns 78-80 are the observatory code.
    The format records no individual observer, only the site.
    """
    if not observations_url:
        return None
    code = mpc_code or _site(site).obscode
    try:
        r = mpchttp.get(observations_url, timeout=config.NEOCP_TIMEOUT_S)
        r.raise_for_status()
        pre = BeautifulSoup(r.text, "lxml").find("pre")
        text = pre.get_text() if pre else r.text
    except mpchttp.MPCTrouble:
        raise
    except Exception:
        return None

    return parse_observations(text, code)


def parse_observations(text, mpc_code=None, site=None):
    """Split out from the fetch so it can be tested without the network.

    Returns the records themselves alongside the summary. They cost nothing
    to keep -- this function is already walking every line to count observer
    codes -- and they are the only copy we will ever have: MPC drops an
    object from NEOCP once it is designated or rejected, and stops serving
    its astrometry. Measured over two nights, 17 of 77 objects vanished
    overnight. A night not kept cannot be fetched back.

    They are also exactly what ds42 needs as input. See ds42.md.
    """
    code = mpc_code or _site(site).obscode
    counts, discovery, first = {}, None, None
    records = []
    for line in text.splitlines():
        if len(line) < 80:
            continue
        obscode = line[77:80].strip()
        if not obscode:
            continue
        counts[obscode] = counts.get(obscode, 0) + 1
        # rstrip only: the 80-column format is fixed-width and every column
        # before the observatory code carries meaning by position, so a
        # leading strip would shift the whole record.
        records.append(line.rstrip())
        if first is None:
            first = obscode
        if discovery is None and line[12] == "*":
            discovery = obscode

    if not counts:
        return None
    return {"codes": counts,
            # Records are in time order, so the earliest stands in when no
            # discovery asterisk is present.
            "discovery_code": discovery or first,
            "observed_from_site": code in counts,
            "records": records}


def observed_from_site(observations_url, mpc_code=None, site=None):
    """Backwards-compatible helper."""
    summary = observations(observations_url, mpc_code, site)
    return summary["observed_from_site"] if summary else None
