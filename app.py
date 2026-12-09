"""Observer-facing website for L01's NEOCP follow-up board.

Reads only from SQLite -- no astronomy and no network on page load, so
rendering stays fast. The updater has already done all the work.

Every route only reads. There are no accounts, no sessions and no forms that
change anything: every visitor sees the same board for the same observatory,
L01, which is also what lets it be published as static pages -- see
export_static.py, and link_for() below.
"""

import csv
import gzip
import hashlib
import io
import json
import math
import os
import time
from datetime import datetime, timezone
from urllib.parse import quote

from flask import Flask, Response, jsonify, render_template, request, url_for

import config
import db
import ephemeris
import history
import history_plot
import moonplot
import neodistance
import nightwindow
import observability
import observatories
import pipeline
import ranking
import skyframes
import skymap
import uncertainty

app = Flask(__name__)

# The one observatory this board is for -- its position, telescope, mask and
# limits are all config.SITE. Every page, map and number here is about it.
SITE = config.SITE

# The board shows times as the people standing in the dome read them.
_TZ = None


def _tz():
    global _TZ
    if _TZ is None:
        try:
            from zoneinfo import ZoneInfo
            _TZ = ZoneInfo(SITE.display_tz)
        except Exception:                            # no tzdata on the host
            _TZ = timezone.utc
    return _TZ


# The personal site's own pages, in its nav order, as paths under
# config.HOME_URL. NEOWHERE is the last tab of that nav and is added by
# _site_header.html itself, pointing at this board rather than at the site.
SITE_NAV_PAGES = (
    ("Home", ""),
    ("Research", "research.html"),
    ("Observations", "observations.html"),
    ("Publications", "publications.html"),
    ("Gallery", "gallery.html"),
)


# --- Served, or published as files ------------------------------------------
#
# The same app renders two ways.
#
# Served (app.py, waitress), every URL a page links to or fetches comes from
# url_for(), which honours SCRIPT_NAME: the board works at / and equally
# under a prefix (`waitress --url-prefix=/NEOWHERE`), and no path is written
# into a template or a script by hand.
#
# Published (export_static.py), every page is rendered through the test
# client with app.config["STATIC_EXPORT"] set and written out as a file for
# GitHub Pages. A file host has no routes and reads no query string: a path
# needs an extension to be sent with the right Content-Type, and
# /rows?sort=score is the same file as /rows. So in that mode each link and
# each fetch target is the file the exporter writes for the route, and what
# needs a server to answer a question -- sorting, range filters, replaying
# a past night -- is left off the page, not left on it broken.
#
# The published board is also live only. Each run starts from an empty
# database, so there is no NEOCP history to show: the History page, its
# charts and .csv, the archived-target pages and every link to them are left
# out of the export, and a page that tries to link one fails it (link_for).

def static_export():
    return bool(app.config.get("STATIC_EXPORT"))


# The file that stands in for each route in a static export, relative to the
# export's root. A trailing slash is a directory's index.html.
STATIC_FILES = {
    "index": "",
    "rows_partial": "rows.html",
    "status_json": "status.json",
    "skymap_svg": "skymap.svg",
    "skyframes_json": "skyframes.json",
    "plan_text": "plan.txt",
    "api_targets": "api/targets.json",
}


def link_for(endpoint, **values):
    """url_for(), or in a static export the file that stands in for the route.

    Templates call this under the name url_for, so a served page is
    unchanged by it. In an export a link that would need a query string to
    mean what it says raises rather than quietly dropping the query: a file
    cannot answer `?sort=score`, and the page must not offer a link that
    pretends it can.
    """
    if not static_export():
        return url_for(endpoint, **values)
    if endpoint == "static":
        # Versioned by content, as the owner's site versions its own CSS and
        # JS: GitHub Pages lets a browser keep a file for ten minutes, and a
        # restyle should not wait that out.
        return (url_for(endpoint, **values) + "?v="
                + _static_version(values["filename"]))
    if endpoint == "target_detail":
        path = "target/%s/" % quote(values.pop("desig"), safe="")
    elif endpoint in STATIC_FILES:
        path = STATIC_FILES[endpoint]
    else:
        raise ValueError("a static export has no %s" % endpoint)
    if values:
        raise ValueError("a static export cannot link to %s with %s"
                         % (endpoint, sorted(values)))
    return request.script_root + "/" + path


def _update_schedule(now=None):
    """When the published board updates, for the note at its top: whether
    it is updating now and until when, and when it next starts -- each as
    local time with its date, since the page stays up all day after the
    night's last update."""
    s = nightwindow.schedule(now)

    def when(ts):
        d = datetime.fromtimestamp(ts, _tz())
        return "%s %s on %d %s" % (d.strftime("%H:%M"), _tzabbr(ts), d.day,
                                   d.strftime("%b"))

    return {"until": when(s["until"]) if s["open"] else None,
            "next": when(s["next"]),
            "sun_alt": SITE.sun_alt_max,
            "lead_h": nightwindow.LEAD_S // 3600,
            "every_min": config.UPDATE_INTERVAL_S // 60}


def _static_version(filename):
    with open(os.path.join(app.static_folder, filename), "rb") as f:
        return hashlib.sha1(f.read()).hexdigest()[:10]


app.jinja_env.globals["url_for"] = link_for


def target_href(desig):
    """Where a sky-map marker links: the target's page, prefix and all."""
    return link_for("target_detail", desig=desig)


@app.context_processor
def inject_config():
    """Templates read limits and the horizon mask straight from config, and
    the sortable-column registry straight from ranking so the sort bar and
    the sort logic never drift apart."""
    return {"config": config, "site": SITE,
            "home_url": config.HOME_URL,
            "site_nav": [(label, config.HOME_URL + page)
                         for label, page in SITE_NAV_PAGES],
            "tzname": _tzabbr(), "ranking": ranking,
            "static_export": static_export()}


def _tzabbr(ts=None):
    d = datetime.fromtimestamp(ts if ts is not None else time.time(), _tz())
    return d.strftime("%Z") or SITE.display_tz


@app.template_filter("localt")
def localt(ts):
    """Unix timestamp -> local clock time at the observatory."""
    if ts is None:
        return "—"
    return datetime.fromtimestamp(float(ts), _tz()).strftime("%H:%M")


@app.template_filter("localdt")
def localdt(ts):
    if ts is None:
        return "—"
    return datetime.fromtimestamp(float(ts), _tz()).strftime("%Y-%m-%d %H:%M")


@app.template_filter("sitename")
def sitename(code):
    """Observatory name for a code, for tooltips in the queue."""
    return observatories.site_name(code) or ""


@app.template_filter("utct")
def utct(ts):
    if ts is None:
        return "—"
    return datetime.fromtimestamp(float(ts), timezone.utc).strftime("%H:%M")


def get_conn():
    conn = db.connect()
    db.init(conn)
    return conn


def load_sorted(conn, mode=None, range_filters=None):
    # Filter before sorting -- sorting a set you are about to discard most of
    # is wasted work, and the compound sort is the expensive half.
    rows = db.load_targets(conn, site=SITE)
    rows = ranking.apply_range_filters(rows, range_filters)
    return ranking.sort_targets(rows, mode, site=SITE)


def status(conn):
    """How L01's last update cycle went."""
    timings = db.get_meta(conn, "last_update_timings", site=SITE)
    stamp = db.get_meta(conn, "last_update_utc", "never", site=SITE)
    try:
        ts = datetime.strptime(stamp, "%Y-%m-%d %H:%M:%S").replace(
            tzinfo=timezone.utc).timestamp()
    except ValueError:
        ts = None
    return {
        "site": SITE.obscode,
        "site_name": SITE.name,
        "last_update_utc": stamp,
        "last_update_ts": ts,
        "last_update_local": localt(ts) if ts else "never",
        "count": db.get_meta(conn, "last_update_count", "0", site=SITE),
        "observable": db.get_meta(conn, "last_update_observable", "0",
                                  site=SITE),
        "night": db.get_meta(conn, "night", "-", site=SITE),
        "mismatches": db.get_meta(conn, "crosscheck_mismatches", "0",
                                  site=SITE),
        "plan_path": db.get_meta(conn, "plan_path", site=SITE),
        "ok": db.get_meta(conn, "last_update_ok", "0", site=SITE) == "1",
        "error": db.get_meta(conn, "last_error", site=SITE),
        "timings": json.loads(timings) if timings else {},
    }


def show_ds42(rows):
    """Whether the queue has a ds42 column. Always when served; in a
    static export only if something was scored -- ds42 lives outside this
    repository, so the GitHub Actions runner that builds the published copy
    has no ds42, and a column that is a dot on every row reads as broken."""
    return not static_export() or any(
        r.get("p_neo") is not None or r.get("ds42_status") for r in rows)


def pick_upcoming(rows, n=3):
    """The cards answer 'what do I point at next', so they must look forward.

    Sorting by peak time alone is right for the night's plan but wrong here:
    midway through the night the earliest-peaking targets have already
    peaked, and a card would advertise a best moment hours in the past.
    Targets still to peak come first; if the night is nearly over, still-
    observable ones that have passed their best top the list up, flagged so
    the card can say so.
    """
    now = time.time()
    observable = [r for r in rows if r["observable"]]
    ahead, behind = [], []
    for r in observable:
        ts = r.get("max_alt_ts")
        (ahead if ts and ts >= now else behind).append(r)
    for r in behind:
        r["past_peak"] = True
    return (ahead + behind)[:n]


def night_strip(rows, max_lanes=16):
    """Geometry for the night timeline: one lane per observable target,
    positioned as a percentage of the observable span.

    Percentages are computed here rather than in the template so the markup
    stays declarative and the page does no arithmetic on render.
    """
    obs = [r for r in rows
           if r["observable"] and r.get("window_start_ts") and r.get("window_end_ts")]
    if not obs:
        return None

    start = min(r["window_start_ts"] for r in obs)
    end = max(r["window_end_ts"] for r in obs)
    span = end - start
    if span <= 0:
        return None

    def pct(ts):
        return max(0.0, min(100.0, (ts - start) / span * 100.0))

    # Hour ticks across the span, labelled in observatory local time.
    ticks = []
    t = start - (start % 3600) + 3600
    while t < end:
        ticks.append({"label": localt(t), "pct": pct(t)})
        t += 3600

    lanes = []
    for i, r in enumerate(obs):
        left = pct(r["window_start_ts"])
        right = pct(r["window_end_ts"])
        lanes.append({
            "desig": r["desig"],
            "left": round(left, 2),
            "width": round(max(right - left, 0.6), 2),
            "peak": round(pct(r["max_alt_ts"]), 2) if r.get("max_alt_ts") else None,
            "alt": r.get("max_alt"),
            # Rendered but collapsed past max_lanes, rather than left out
            # entirely -- so "show all" is a client-side unhide, no reload.
            "extra": i >= max_lanes,
        })

    now = time.time()
    return {
        "start": localt(start), "end": localt(end),
        "start_ut": utct(start), "end_ut": utct(end),
        "start_ts": start, "end_ts": end,
        "hours": ticks,
        "lanes": lanes,
        "now_pct": round(pct(now), 2) if start <= now <= end else None,
        "hidden": max(0, len(obs) - max_lanes),
    }


def sky_rows(rows):
    """The queue rows the sky map draws, in the order it draws them.

    One expression, shared, because a marker's number is its position in this
    list and the precomputed replay has to number them the same way the live
    map does. Two copies of `if r["observable"]` would be two chances to
    drift.
    """
    return [r for r in rows if r["observable"]]


def sky_view(conn, rows, now=None):
    """The all-sky map, drawn fresh for this instant.

    Deliberately computed per request rather than stored by the updater: a
    fast mover crosses several degrees in the ten minutes between cycles, so
    a cached picture would be visibly behind the sky it claims to show.

    The moon is pure astronomy from site and time. Target positions come from
    ephemeris lines already cached, so this makes no network call.
    """
    now = now if now is not None else time.time()
    site = SITE
    shown = sky_rows(rows)
    # MPC's variant-orbit median H where there is one, the list's H otherwise.
    # The median is the better estimate -- the two disagree by about half a
    # magnitude, which is a quarter of the derived distance -- but a board
    # that has not yet seen the class table still colours its markers.
    absolute_mag = {r["desig"]: (r.get("mpc_h") if r.get("mpc_h") is not None
                                 else r.get("hmag"))
                    for r in shown}
    tracks = {d: ephemeris.track(lines, absolute_mag.get(d))
              for d, lines in db.load_tracks(
                  conn, [r["desig"] for r in shown], site).items()}
    marks = skymap.target_marks(shown, tracks, now, site)
    try:
        moon = observability.moon_state(now, site)
    except Exception:
        moon = None                       # never take the board down for this
    return {
        "svg": skymap.render_svg(marks, moon, localt=localt, site=site,
                                 localdt=localdt, target_href=target_href),
        "moon": moon,
        "up": sum(1 for m in marks if m["up"]),
        "pending": sum(1 for m in marks if not m["up"]),
        "flagged": sum(1 for m in marks if m["up"] and m["mask"]),
        "total": len(shown),
        # Counted over every marker, drawn or on the rim, because the
        # question the legend answers is "how many of tonight's candidates
        # are close", not "how many are above the horizon this second".
        **{name: sum(1 for m in marks if m.get("distance") == value)
           for name, value in (("near", neodistance.NEAR),
                               ("close", neodistance.CLOSE),
                               ("far", neodistance.FAR),
                               ("mainbelt", neodistance.MAIN_BELT),
                               ("unknown", neodistance.UNKNOWN))},
    }


def archived_sky_view(conn, archived, now=None):
    """The all-sky map for a night that has already ended.

    Same rendering pipeline as sky_view(), sourced from night_archive
    instead of the live tables -- those get rewritten every cycle and
    pruned as objects roll off NEOCP, so nothing about a past night
    survives there once the next one starts.

    Takes an already-loaded archive rather than a night label, because the
    caller has to load it anyway to know the night's bounds, and the payload
    is a JSON blob worth parsing once per request rather than twice.

    Nights archived while the board still had accounts also carry who marked
    each target observed. That is ignored: the map shows where things were,
    not who shot them.
    """
    if archived is None:
        return None
    now = now if now is not None else archived["end_ts"]
    rows = [{"desig": t["desig"], "vmag": t["vmag"], "score": t["score"]}
            for t in archived["targets"]]
    # A night archived before this existed carries no absolute magnitude, so
    # its markers read "distance not derivable" rather than inventing one.
    tracks = {t["desig"]: ephemeris.track(
        t["lines"], t.get("mpc_h") if t.get("mpc_h") is not None
        else t.get("hmag"))
        for t in archived["targets"]}
    site = SITE
    marks = skymap.target_marks(rows, tracks, now, site)
    try:
        moon = observability.moon_state(now, site)
    except Exception:
        moon = None                       # never take the board down for this
    return {"svg": skymap.render_svg(marks, moon, localt=localt, site=site,
                                     localdt=localdt, target_href=target_href),
            "used": now}


# Every metric a viewer can choose to plot for an object's polled history,
# in the order their checkboxes appear. "default" picks what's plotted
# before anyone touches a checkbox -- score and V mag, the two people ask
# about most; the rest are opt-in so the page doesn't open cluttered.
HISTORY_METRICS = [
    # key, label, color, fmt, default_on, y_max. `color` is the dark-theme
    # fallback written into the SVG; on the page the line takes --hp-<key>
    # from style.css, which has a darker step of each for the light themes.
    ("score", "digest2 score", "#f0a63c", "{:.0f}", True, 100),
    ("vmag", "V magnitude", "#5fc9d4", "{:.1f}", True, None),
    ("hmag", "H magnitude", "#f472b6", "{:.1f}", False, None),
    ("nobs", "observations", "#a78bfa", "{:.0f}", False, None),
    ("arc_days", "arc (days)", "#4ade80", "{:.3f}", False, None),
]


def history_charts(hist_rows, keys=None):
    """One trend chart per HISTORY_METRICS entry that actually has enough
    points to plot, for one object's polled history. Shared by the live
    target page, the archived target page, and the history dashboard's
    per-row preview -- an object's history looks the same everywhere, only
    what else surrounds it (and, via `keys`, how much of it) differs. Which
    ones start visible is a front-end (checkbox) concern on the pages that
    offer all of them -- every requested chart is rendered here regardless,
    since drawing an SVG server-side is cheap and toggling is instant only
    if the markup is already on the page.

    keys=None renders every metric; otherwise only HISTORY_METRICS entries
    whose key is in it (order still follows HISTORY_METRICS, not keys)."""
    if len(hist_rows) < 2:
        return []
    charts = []
    for key, label, color, fmt, default_on, y_max in HISTORY_METRICS:
        if keys is not None and key not in keys:
            continue
        pts = [(history.to_unix(r["snapshot_ts"]), r[key]) for r in hist_rows]
        svg = history_plot.line_svg(pts, label, color=color, fmt=fmt,
                                    y_max=y_max, series=key)
        if svg:
            charts.append({"key": key, "label": label, "svg": svg,
                           "default": default_on})
    return charts


def true_now(conn, desig, now=None):
    """Where the object genuinely is at this instant, or why it is not shown.

    The stored cur_alt/cur_az are taken from the nearest *usable* ephemeris
    row, which during daylight can be hours away -- fine for "where do I point
    next", wrong for "where is it now". This reads the cached ephemeris
    directly so the two questions get two answers.
    """
    now = now if now is not None else time.time()
    lines = db.load_tracks(conn, [desig], SITE).get(desig)
    track = ephemeris.track(lines) if lines else None
    if not track:
        return None
    nearest = min(track, key=lambda p: abs(p[0] - now))
    if abs(nearest[0] - now) <= skymap._spacing(track):
        az, alt = skymap._interpolate(track, now)
        return {"up": True, "alt": alt, "az": az}
    ahead = [p for p in track if p[0] > now]
    return {"up": False,
            "next_ts": ahead[0][0] if ahead else None,
            "next_alt": ahead[0][2] if ahead else None,
            "next_az": ahead[0][1] if ahead else None}


def _view_args():
    """The view a request asks for: the sort and the range filters, both in
    the query string, so a view is a URL that can be shared or bookmarked."""
    return dict(mode=request.args.get("sort") or SITE.default_sort,
                range_filters=ranking.parse_range_filters(request.args.get("range")))


# What the board's script fetches, by the name it uses for each.
_BOARD_FETCHES = (("rows", "rows_partial"), ("status", "status_json"),
                  ("skymap", "skymap_svg"), ("skyframes", "skyframes_json"),
                  ("plan", "plan_text"))


def board_urls(plan_path):
    """Every URL the board's script fetches, for the page to hand it.

    Served, these are the routes, wherever the app is mounted. In a static
    export they are the files the exporter writes, and the plan's download
    form is the dated copy written beside plan.txt under the name the route's
    Content-Disposition would have given it -- or None when there is no plan
    to publish, which hides the plan controls rather than linking nowhere.
    """
    urls = {name: link_for(ep) for name, ep in _BOARD_FETCHES}
    if not static_export():
        urls["plan_download"] = url_for("plan_text", download=1)
    elif plan_path and os.path.isfile(plan_path):
        urls["plan_download"] = (request.script_root + "/"
                                 + _plan_download_name(plan_path))
    else:
        urls["plan_download"] = None
    return urls


@app.route("/")
def index():
    v = _view_args()
    conn = get_conn()
    try:
        rows = load_sorted(conn, v["mode"], v["range_filters"])
        upcoming = pick_upcoming(rows)
        strip = night_strip(rows)
        # A past night is replayed one server-rendered frame per request,
        # which a static export cannot answer, so it offers tonight only.
        archived_nights = ([] if static_export()
                           else db.list_archived_nights(conn, SITE))
        for n in archived_nights:
            n["start_label"] = localt(n["start_ts"])
            n["end_label"] = localt(n["end_ts"])

        # Bounds the replay slider opens with. Tonight's own window when
        # there is one; otherwise the most recently archived night, so the
        # slider is still useful before tonight's targets are up, or before
        # the first update cycle of a fresh night has run at all.
        #
        # `now_ts` is where the handle belongs and how far right it may go.
        # The span is the whole observable night, which for an evening demo
        # is almost entirely still ahead: opening at end_ts put the handle at
        # 05:00 with 97 percent of the track in the future, and scrubbing
        # "back" from there drew hours of empty daylight sky before reaching
        # anything. Clamped into the span because the night's window can
        # close before someone reloads the page, and because a night whose
        # first target is not up yet starts in the future.
        if strip:
            now_ts = min(max(time.time(), strip["start_ts"]), strip["end_ts"])
            replay_default = {"night": "", "start_ts": strip["start_ts"],
                              "end_ts": strip["end_ts"], "now_ts": now_ts,
                              "now_label": localt(now_ts),
                              "start_label": strip["start"], "end_label": strip["end"]}
        elif archived_nights:
            # A finished night is replayable to its last recorded instant --
            # all of it is the past, so there is no future stop to clamp to.
            latest = archived_nights[0]
            replay_default = dict(latest, now_ts=latest["end_ts"],
                                  now_label=latest["end_label"])
        else:
            replay_default = None

        st = status(conn)
        urls = board_urls(st["plan_path"])
        return render_template(
            "index.html", rows=rows, strip=strip, show_ds42=show_ds42(rows),
            updates=(_update_schedule() if static_export() else None),
            upcoming=upcoming, status=st, sky=sky_view(conn, rows),
            archived_nights=archived_nights, replay_default=replay_default,
            max_score=ranking.max_possible_score(SITE),
            urls=urls, show_plan=bool(urls["plan_download"]),
            poll_interval=(config.STATIC_POLL_INTERVAL_S if static_export()
                           else config.WEB_POLL_INTERVAL_S), **v)
    finally:
        conn.close()


# How far either side of now the replay slider will honour a timestamp. A
# night is hours; a year of slack is generous for anything anyone would want
# to replay, and stays far inside what a clock can represent on any platform.
_REPLAY_WINDOW_S = 366 * 24 * 3600


def _replay_ts(raw, window=None):
    """?ts= as a timestamp we can actually render, or None meaning live.

    `window` is (start_ts, end_ts) for an archived night, which knows exactly
    which instants it can draw. Without it the check is "within a year of
    now", which is right for tonight and wrong for an archive: a night older
    than that would have every ?ts= rejected and the slider would silently
    snap to the end with nothing to explain why.

    A value float() accepts is not necessarily one datetime can represent.
    `?ts=99999999999999` parses fine and then raises out of localt() when the
    response header is built -- ValueError: year 3170843 is out of range --
    turning a public, unauthenticated, frequently polled endpoint into a 500.
    `nan` and `inf` slip through float() the same way.

    The slider only ever sends instants inside the night it is showing, so
    anything outside a sane window is a typo or a probe. Fall back to live,
    exactly as a malformed float already did, rather than failing: a wrong
    query string should not be able to take the map down.
    """
    if not raw:
        return None
    try:
        ts = float(raw)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(ts):
        return None
    if window is not None:
        # An hour of slack each side: the slider's own end stops are the
        # night's bounds, and rounding a step to the minute can land a
        # fraction outside them.
        lo, hi = window[0] - 3600, window[1] + 3600
        if not (lo <= ts <= hi):
            return None
    elif abs(ts - time.time()) > _REPLAY_WINDOW_S:
        return None
    try:                       # the clock itself must accept it
        datetime.fromtimestamp(ts, _tz())
    except (OverflowError, OSError, ValueError):
        return None
    return ts


@app.route("/skymap.svg")
def skymap_svg():
    """Just the map, so the page can refresh it without a full reload.

    An optional ?ts=<unix time> draws the map as it stood at that instant
    instead of live -- the replay slider under "Sky now" uses this to step
    back through a night, reading the same cached ephemeris tracks the live
    map already does. No new data collection required: those tracks already
    span the whole night, not just the instant being shown.

    An optional ?night=<label> instead draws a night that has already ended,
    from night_archive rather than the live tables -- see archive_night() in
    db.py for why that archive exists at all: without it, a past night's
    tracks are gone by the time anyone wants to look back at them.
    """
    v = _view_args()
    night = request.args.get("night") or None
    conn = get_conn()
    try:
        if night:
            archived = db.load_archived_night(conn, night, SITE)
            if archived is None:
                return _plain(f"No archive for night {night}", 404)
            # An archived night knows its own bounds, so scrub against those
            # rather than against "near enough to now" -- tighter for a recent
            # night, and the only thing that keeps a year-old one scrubbable
            # at all once it falls outside _REPLAY_WINDOW_S.
            ts = _replay_ts(request.args.get("ts"),
                            window=(archived["start_ts"], archived["end_ts"]))
            # Range filters deliberately do not apply here, and cannot. The
            # archive keeps a target's designation, score, magnitude and
            # track -- not the altitude, motion or moon distance most of the
            # filters range over, and those were true at a moment that has
            # passed. Narrowing a past night by tonight's numbers would be a
            # fiction. The visible consequence is that with a past night
            # selected the table narrows and the map does not; worth closing
            # later by hiding the control for a past night, not by inventing
            # values the archive never held.
            view = archived_sky_view(conn, archived, now=ts)
            used = view["used"]
            svg = view["svg"]
        else:
            ts = _replay_ts(request.args.get("ts"))
            rows = load_sorted(conn, v["mode"], v["range_filters"])
            used = ts if ts is not None else time.time()
            svg = sky_view(conn, rows, now=ts)["svg"]
        return (svg, 200,
                {"Content-Type": "image/svg+xml; charset=utf-8",
                 "Cache-Control": "no-store",
                 "X-Sky-Time": f"{localt(used)} {_tzabbr(used)}"})
    finally:
        conn.close()


@app.route("/skyframes.json")
def skyframes_json():
    """The whole night's map in one payload, so the replay never asks again.

    Each entry is the finished SVG of the map's moving layer for one instant
    -- the same bytes /skymap.svg would put inside its dynamic group -- so
    scrubbing and playback are an assignment to one element rather than a
    round trip. See skyframes.py for why the browser is given finished
    drawing rather than positions to interpret.

    Answers 200 with {"available": false} rather than an error whenever it
    cannot serve a night it is sure about. Those are ordinary states, not
    faults: a fresh database, an afternoon with nothing observable yet, a
    night the updater has not reached, a target that joined the queue after
    the last cycle. The page treats any of them as "keep doing what you did
    before" and goes on rendering frames on demand, which is the behaviour
    this route is an optimisation of rather than a replacement for.

    Deliberately tonight only. An archived night comes out of night_archive,
    whose payload the updater never revisits, so there is nothing precomputed
    to serve and ?night= stays on the server-rendered path.
    """
    v = _view_args()
    site = SITE
    conn = get_conn()
    try:
        blob = db.load_skyframes(conn, site)
        if blob is None:
            return _no_skyframes("no precomputed night yet")
        if blob.get("night") != pipeline.night_label(time.time(), site):
            # Built for a night that has rolled over. The frames are still
            # internally consistent, they are simply not tonight's, and the
            # slider's stops are.
            return _no_skyframes("precomputed night is not tonight")
        shown = sky_rows(load_sorted(conn, v["mode"], v["range_filters"]))
        if not skyframes.covers(blob, [r["desig"] for r in shown]):
            return _no_skyframes("a visible target is not in the payload")
        body = json.dumps({
            "available": True,
            "step": blob["step"],
            "grid": blob["grid"],
            "frames": skyframes.frames(blob, shown, site, localt=localt,
                                       localdt=localdt,
                                       target_href=target_href),
            "built_utc": blob["built_utc"],
            "night": blob["night"],
        }, separators=(",", ":"))
    finally:
        conn.close()
    return _json_maybe_gzipped(body)


def _no_skyframes(reason):
    """Why the fast path is off, as data rather than as an error.

    The reason is for whoever is looking at why a demo is not smooth; the
    page only reads `available`.
    """
    return _json_maybe_gzipped(
        json.dumps({"available": False, "reason": reason}))


def _json_maybe_gzipped(body):
    """JSON, compressed when the client said it could take it.

    A night of frames is a few hundred kilobytes of extremely repetitive
    markup -- measured 544 KB down to 30 KB for the live board's night --
    and waitress does not compress for us. Sent once per page load, so the
    difference is the whole cost of the feature over the wire.
    """
    raw = body.encode()
    headers = {"Content-Type": "application/json; charset=utf-8",
               "Cache-Control": "no-store"}
    if "gzip" in request.headers.get("Accept-Encoding", ""):
        raw = gzip.compress(raw, 6)
        headers["Content-Encoding"] = "gzip"
    headers["Content-Length"] = str(len(raw))
    return raw, 200, headers


@app.route("/rows")
def rows_partial():
    """Server-rendered tbody, polled by the page so refreshes stay cheap."""
    v = _view_args()
    conn = get_conn()
    try:
        rows = load_sorted(conn, v["mode"], v["range_filters"])
        return render_template(
            "_rows.html", rows=rows, show_ds42=show_ds42(rows),
            max_score=ranking.max_possible_score(SITE), **v)
    finally:
        conn.close()


@app.route("/status")
def status_json():
    conn = get_conn()
    try:
        # plan_path is the plan file's location on this machine's disk: the
        # server needs it (board_urls), a visitor does not, and on the
        # published copy it would only advertise the runner's directory.
        st = status(conn)
        st.pop("plan_path", None)
        return jsonify(st)
    finally:
        conn.close()


def _plain(text, code):
    """An error message that echoes the request, as text, never as HTML."""
    return Response(text, status=code, mimetype="text/plain")


@app.route("/api/targets")
def api_targets():
    conn = get_conn()
    try:
        rows = load_sorted(conn)
        for r in rows:
            r.pop("plan_block", None)
            if static_export():
                # The published board starts every run from an empty
                # database, so this would be the run's own time, not when
                # the object was first seen.
                r.pop("first_seen_utc", None)
        st = status(conn)
        st.pop("plan_path", None)  # a local disk path; see /status
        return jsonify({"status": st, "targets": rows})
    finally:
        conn.close()


_PLAN_NAME_OK = frozenset(
    "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789._-")


def _plan_download_name(path):
    """A filename for a saved copy of `path`, safe to put in a header.

    The basename is already the useful half of the name -- it is the night,
    `2026-09-19.txt` -- and the prefix keeps a Downloads folder legible when
    the observer has files from elsewhere in it.

    Characters outside the allowlist are dropped rather than escaped. This
    string goes into a response header, and the path it comes from is a
    database value, not a constant: one containing a quote or a newline
    would otherwise end the header and start whatever came after it. The
    backslash split is not decoration either -- at Ticvan the board runs on
    Windows, so `plan_path` is a backslash path and splitting on "/" alone
    would hand the whole of `C:\\NEOWHERE\\plans\\2026-09-19.txt` to the header.
    """
    base = (path or "").replace("\\", "/").rsplit("/", 1)[-1]
    safe = "".join(c for c in base if c in _PLAN_NAME_OK)
    stem, dot, ext = safe.rpartition(".")
    if not dot:
        stem, ext = safe, "txt"
    # The stem has to survive as something, or the name is not a name. A
    # plan written under a non-Latin locale can sanitise down to a bare
    # `.txt`, which is a hidden file rather than tonight's plan.
    if not stem:
        stem = "plan"
    return "neowhere-%s.%s" % (stem, ext or "txt")


@app.route("/plan")
def plan_text():
    """The nightly plan file, exactly as written to disk.

    `?download=1` changes nothing about the body -- only whether the browser
    offers to save it instead of displaying it. The bare URL stays byte-exact
    and header-stable because it is what a control room's `curl`/`wget` loop
    is pointed at; see README, "Keeping a copy of the plan on disk".
    """
    conn = get_conn()
    try:
        path = db.get_meta(conn, "plan_path", site=SITE)
    finally:
        conn.close()
    if not path:
        return "No plan written yet.", 404
    try:
        with open(path) as f:
            body = f.read()
    except OSError as e:
        return f"Could not read {path}: {e}", 500
    headers = {"Content-Type": "text/plain; charset=utf-8"}
    if request.args.get("download"):
        headers["Content-Disposition"] = (
            'attachment; filename="%s"' % _plan_download_name(path))
    return body, 200, headers


@app.route("/target/<desig>")
def target_detail(desig):
    conn = get_conn()
    try:
        rows = [r for r in db.load_targets(conn, site=SITE)
                if r["desig"] == desig]
        if not rows and static_export():
            # The published board has no history, so nothing to fall back on.
            return _plain(f"Unknown target {desig}", 404)
        if not rows:
            # Gone from the live board -- update_neocp.py rewrites `targets`
            # to just the current NEOCP list every cycle, so a resolved
            # object simply isn't there any more. Its polled history is a
            # separate, append-only database and never loses it -- show
            # what that still has rather than a bare 404, which is exactly
            # the data loss this exists to avoid.
            hconn = history.connect()
            try:
                obj = history.get_object(hconn, desig)
                hist_rows = history.object_history(hconn, desig) if obj else []
            finally:
                hconn.close()
            if not obj:
                return _plain(f"Unknown target {desig}", 404)
            hist_charts = history_charts(hist_rows)
            return render_template(
                "target_archived.html", obj=obj,
                hist_rows=hist_rows, hist_charts=hist_charts)
        # Drawn from points/rows already cached, so the page makes no network call.
        pts = db.load_offsets(conn, desig, SITE)
        cov = uncertainty.coverage(pts, site=SITE) if pts else None

        # Same cached lines the sky map reads; full Row objects this time,
        # because the altitude plot needs moon_alt and sun_alt per row, not
        # just the position triple track() returns. Merged with the wider
        # (no altitude floor) fetch scoped only to this plot -- see
        # ephemeris.fetch_gap_fill -- by timestamp, so a hole in the normal
        # feed is patched wherever the wider one actually covers it.
        eph_lines = db.load_tracks(conn, [desig], SITE).get(desig)
        gap_fill_lines = db.load_gap_fill_lines(conn, desig, SITE)
        primary_rows = ephemeris.from_lines(desig, eph_lines or []).rows
        filler_rows = ephemeris.from_lines(desig, gap_fill_lines or []).rows
        seen_ts = {r.ts for r in primary_rows}
        combined_rows = sorted(
            primary_rows + [r for r in filler_rows if r.ts not in seen_ts],
            key=lambda r: r.ts)

        # The Moon needs no orbit fit -- its position is exactly knowable for
        # any instant -- so its curve is computed independently across the
        # whole span rather than only wherever the object has a row, and
        # stays gap-free even when combined_rows above still has a real hole.
        moon_track = None
        if len(combined_rows) >= 2:
            t0, t1 = combined_rows[0].ts, combined_rows[-1].ts
            step_s = 900.0   # 15 min, matching MPC's usual cadence
            n = max(2, int((t1 - t0) / step_s) + 1)
            sample_ts = [t0 + (t1 - t0) * i / (n - 1) for i in range(n)]
            try:
                moon_track = observability.moon_altitudes(sample_ts, SITE)
            except Exception:
                moon_track = None   # never take the page down for this

        moon_svg = moonplot.render_svg(
            combined_rows, rows[0]["window_start_ts"], rows[0]["window_end_ts"],
            localt=localt, tzlabel=_tzabbr(), moon_track=moon_track,
            site=SITE
        ) if len(combined_rows) >= 2 else None

        hist_rows = []
        if not static_export():
            hconn = history.connect()
            try:
                hist_rows = history.object_history(hconn, desig)
            finally:
                hconn.close()
        hist_charts = history_charts(hist_rows)

        return render_template(
            "target.html", row=rows[0],
            unc_svg=(uncertainty.render_svg(pts, site=SITE)
                     if pts else None),
            unc_points=len(pts) if pts else 0,
            unc_distinct=uncertainty.distinct(pts) if pts else 0,
            unc_coverage=cov,
            unc_extent=uncertainty.extent(pts) if pts else None,
            moon_svg=moon_svg,
            fov=SITE.fov_arcsec,
            now_pos=true_now(conn, desig),
            hist_rows=hist_rows, hist_charts=hist_charts,
            discovery_site=observatories.lookup(rows[0].get("discovery_code")),
            other_sites=[observatories.lookup(c)
                         for c in sorted((rows[0].get("obs_codes") or {}),
                                         key=lambda c: -rows[0]["obs_codes"][c])
                         if c != rows[0].get("discovery_code")])
    finally:
        conn.close()


def _history_query(conn, sort, asc, q):
    """Shared by history_view (first paint) and history_rows_partial (every
    later filter/sort change): apply q's filters, falling back to the
    unfiltered list rather than an empty page if it doesn't parse -- a typo
    in a bookmarked/hand-edited URL shouldn't make it look like there's no
    data at all."""
    try:
        where_sql, params = history.parse_filters(q)
        filter_error = None
    except ValueError as e:
        where_sql, params, filter_error = "", [], str(e)
    objects = history.list_objects(conn, sort, asc, where_sql, params)
    return objects, filter_error


@app.route("/history")
def history_view():
    """Read-only dashboard over neocp_history.py's database. That script
    owns writing to it (a separate background loop -- see its own
    docstring); this route only reads."""
    sort = request.args.get("sort")
    asc = request.args.get("dir") != "desc"
    q = request.args.get("q", "")
    conn = history.connect()
    try:
        objects, filter_error = _history_query(conn, sort, asc, q)
        try:
            initial_filters = [{"field": f, "op": o, "value": v}
                               for f, o, v in history.split_filter_tokens(q)]
        except ValueError:
            initial_filters = []
        # From url_for, so the page's script fetches under any URL prefix.
        urls = {"rows": url_for("history_rows_partial"),
                "suggest": url_for("history_suggest")}
        return render_template(
            "history.html",
            summary=history.summary(conn),
            objects=objects, urls=urls,
            mode=sort, asc=asc, q=q, filter_error=filter_error,
            filter_fields=history.FILTER_FIELDS,
            initial_filters=initial_filters)
    finally:
        conn.close()


@app.route("/history/rows")
def history_rows_partial():
    """Server-rendered history table body, fetched by the dashboard's
    filter-builder and sortable headers so changing either updates the
    table instantly with no page reload."""
    sort = request.args.get("sort")
    asc = request.args.get("dir") != "desc"
    q = request.args.get("q", "")
    conn = history.connect()
    try:
        objects, _ = _history_query(conn, sort, asc, q)
        return render_template("_history_rows.html", objects=objects, q=q)
    finally:
        conn.close()


@app.route("/history/suggest")
def history_suggest():
    """Autocomplete for the filter bar's value field -- currently just
    designations, the one free-text field where suggesting real values
    (rather than making someone recall an exact desig) actually helps.
    Everything else the filter bar can suggest (field names, operators,
    status values) comes from FILTER_FIELDS client-side with no request."""
    field = request.args.get("field", "")
    prefix = request.args.get("q", "").strip()
    if field != "desig" or not prefix:
        return jsonify([])
    conn = history.connect()
    try:
        rows = conn.execute(
            "SELECT desig FROM objects WHERE desig LIKE ? ORDER BY desig LIMIT 8",
            (f"{prefix}%",)).fetchall()
    finally:
        conn.close()
    return jsonify([r["desig"] for r in rows])


@app.route("/history/charts/<desig>")
def history_charts_fragment(desig):
    """digest2/V-mag charts for one object's row on the history dashboard,
    rendered only when that row's dropdown is actually opened -- rendering
    every row's charts up front (as this used to do) made /history slow to
    load with dozens of objects on it for charts most visits never open."""
    conn = history.connect()
    try:
        hist_rows = history.object_history(conn, desig)
    finally:
        conn.close()
    charts = history_charts(hist_rows, keys=("score", "vmag"))
    return render_template("_history_mini_charts.html", charts=charts)


@app.route("/history/download.csv")
def history_download_csv():
    """The whole NEOCP history (neocp_history.py's database: public MPC
    data, no visitor data), flattened to one row per snapshot so it opens in
    a spreadsheet -- each object's eventual outcome is repeated on every one
    of its snapshot rows rather than kept in a second file, so nothing needs
    joining back together by hand.

    The raw .db file is not served. It used to be, behind a sign-in, because
    it grows to gigabytes and an anonymous endpoint handing it out on demand
    is a bandwidth commitment; with accounts gone it is simply not offered."""
    conn = history.connect()
    try:
        rows = conn.execute("""
            SELECT s.desig, s.snapshot_ts, s.score, s.ra_deg, s.dec_deg,
                   s.vmag, s.nobs, s.arc_days, s.hmag, s.not_seen_days,
                   s.update_note, s.note_flag, s.is_new,
                   o.first_seen_ts, o.last_seen_ts, o.status, o.resolved_at
            FROM snapshots s JOIN objects o ON o.desig = s.desig
            ORDER BY s.desig, s.snapshot_ts
        """).fetchall()
    finally:
        conn.close()

    buf = io.StringIO()
    w = csv.writer(buf)
    w.writerow(["desig", "snapshot_ts", "score", "ra_deg", "dec_deg", "vmag",
                "nobs", "arc_days", "hmag", "not_seen_days", "update_note",
                "note_flag", "is_new", "first_seen_ts", "last_seen_ts",
                "status", "resolved_at"])
    w.writerows(rows)
    return Response(buf.getvalue(), mimetype="text/csv", headers={
        "Content-Disposition": "attachment; filename=neocp_history.csv"})


if __name__ == "__main__":
    # Default 8080, not 5000: on macOS port 5000 is held by AirPlay Receiver,
    # which answers with a confusing 403 instead of refusing the connection.
    app.run(host=config.env("HOST", "127.0.0.1"),
            port=int(config.env("PORT", "8080")), debug=False)
