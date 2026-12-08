"""Publish the board as a static site, for GitHub Pages.

    python export_static.py --out _site --base /NEOWHERE/

Renders every public page through the app itself -- Flask's test client, with
app.config["STATIC_EXPORT"] set and APPLICATION_ROOT at the base, so url_for
yields /NEOWHERE/... -- and writes a directory a file host can serve as it
stands. Nothing is drawn twice: a published page is the bytes the served
board would send, with its links and fetch targets pointed at files (see
link_for() and board_urls() in app.py).

    index.html                  the board
    rows.html status.json       what the board polls, and the live sky map,
    skymap.svg skyframes.json   and tonight's precomputed replay frames
    plan.txt                    the plan, and a copy under the name the
    neowhere-<night>.txt          download button saves it as
    api/targets.json
    target/<desig>/index.html   every target the board links to
    static/  404.html  .nojekyll

The published board is live only: the workflow runs each export straight
after one update cycle on an empty database, so there is no NEOCP history to
publish. The History page, its charts and .csv and the archived-target pages
are not written, and nothing written links to them -- link_for() refuses to.

What a file host cannot answer, and what the copy does instead:

  * Query strings. /rows?sort=score is the same file as /rows, so sorting
    and range filters are left off the board: it shows its default view.
  * The replay. Tonight's precomputed frames are a file and play as they do
    served; a past night, or an instant without a frame, would need the
    server to draw it, so the archived-night selector is left out and the
    replay is shown only while tonight's frames are there.

The pages poll the same files with ?t=<now>, so a board left open picks up
each deploy by itself. Every internal link and fetch target is checked
against the files written before anything replaces the previous export; a
dead link fails the export rather than being published.
"""

import argparse
import html
import os
import re
import shutil
import sys
from urllib.parse import quote, unquote, urljoin, urlsplit

import config

DEFAULT_BASE = "/NEOWHERE/"
# The owner's site, on the same origin as the copy at <site>/NEOWHERE/.
# Root-absolute rather than "../", which would only be right one level down.
DEFAULT_HOME_URL = "/"

# Left in every export, and required before an existing directory is
# replaced -- so a mistyped --out can never empty a directory of something
# else.
MARKER = ".neowhere-export"

# The routes that are always written, and the file each becomes. Target
# pages are found by following links instead.
FIXED = (
    ("/", "index.html"),
    ("/rows", "rows.html"),
    ("/status", "status.json"),
    ("/skymap.svg", "skymap.svg"),
    ("/skyframes.json", "skyframes.json"),
    ("/api/targets", "api/targets.json"),
)

# A target's page, one per object on the board. Links to them are what the
# export follows.
_TARGET = re.compile(r"target/([^/]+)/(?:index\.html)?")

_TEXT = (".html", ".svg", ".json", ".css", ".js")


class ExportError(Exception):
    pass


def normalise_base(base):
    # Git Bash rewrites a lone /NEOWHERE/ argument into C:/Program Files/Git/
    # NEOWHERE/ before Python sees it. A URL path never has a drive in it.
    if ":" in (base or "") or "\\" in (base or ""):
        raise ExportError(f"--base {base!r} is a filesystem path, not a URL "
                          "path. Under Git Bash, run with MSYS_NO_PATHCONV=1.")
    base = "/" + (base or "").strip("/")
    return base if base == "/" else base + "/"


def internal_urls(text, base):
    """Every quoted string in `text` that is a URL under `base`.

    Quoted strings rather than attributes, so the same scan finds a link in
    markup, a URL in the board's URLS object and a marker's href inside a
    replay frame stored in JSON (where its quotes are escaped).
    """
    return re.findall(r"""(?<=["'])%s[^"'\s<>\\]*""" % re.escape(base), text)


def attr_urls(text):
    return [html.unescape(u) for u in
            re.findall(r"""\b(?:href|src)\s*=\s*"([^"]*)\"""", text)]


def file_for(out, base, url):
    """The file GitHub Pages would answer `url` with, or None.

    Query and fragment are ignored, as a file host ignores them; a path
    ending in "/" is its directory's index.html, and one naming a directory
    without the slash is redirected there.
    """
    path = unquote(urlsplit(url).path)
    if not path.startswith(base):
        return None
    rel = path[len(base):]
    if rel == "" or rel.endswith("/"):
        rel += "index.html"
    full = os.path.join(out, *rel.split("/"))
    if os.path.isdir(full):
        full = os.path.join(full, "index.html")
    return full if os.path.isfile(full) else None


def _text_files(out):
    for root, _dirs, files in os.walk(out):
        for name in files:
            if name.endswith(_TEXT):
                path = os.path.join(root, name)
                with open(path, encoding="utf-8") as f:
                    yield path, f.read()


def _page_url(out, base, path):
    rel = os.path.relpath(path, out).replace(os.sep, "/")
    if rel.endswith("index.html"):
        rel = rel[:-len("index.html")]
    return base + rel


def outside_links(out, base):
    """Every root-absolute href/src in the export that leaves `base`."""
    found = set()
    for _path, text in _text_files(out):
        for url in attr_urls(text):
            if url.startswith("/") and not url.startswith("//") \
                    and not url.startswith(base):
                found.add(url)
    return found


def check(out, base=DEFAULT_BASE, home_url=DEFAULT_HOME_URL):
    """What in the export would not resolve on GitHub Pages, as messages.

    Every URL under `base` -- in an attribute, in a script, in a frame --
    must be a file in the export, and every relative link must resolve to
    one. A root-absolute link outside `base` is allowed only into the
    owner's site (`home_url`); anything with a scheme is external.
    """
    base = normalise_base(base)
    problems = []
    for path, text in _text_files(out):
        where = os.path.relpath(path, out)
        page = _page_url(out, base, path)
        urls = set(internal_urls(text, base))
        for url in attr_urls(text):
            if not url or url.startswith(("#", "mailto:", "data:",
                                          "javascript:")):
                continue
            if urlsplit(url).scheme or url.startswith("//"):
                continue                                  # external
            if url.startswith("/"):
                if not url.startswith(base):
                    if not (home_url.startswith("/")
                            and url.startswith(home_url)):
                        problems.append(f"{where}: {url} leaves {base}")
                    continue
                urls.add(url)
            else:
                urls.add(urljoin(page, url))
        for url in sorted(urls):
            if not urlsplit(url).path.startswith(base):
                problems.append(f"{where}: {url} leaves {base}")
            elif file_for(out, base, url) is None:
                problems.append(f"{where}: {url} is not in the export")
    return problems


class _Writer:
    def __init__(self, root):
        self.root = root
        self.files = 0
        self.bytes = 0
        self._seen = {}

    def write(self, rel, data):
        parts = rel.split("/")
        if any(p in ("", ".", "..") or "\\" in p for p in parts):
            raise ExportError(f"refusing to write {rel!r}")
        path = os.path.join(self.root, *parts)
        # Designations differ only by case often enough to matter (P22sUOQ,
        # P22suoq), and Windows and macOS would quietly write one over the
        # other. GitHub's runner and Pages are case-sensitive; say so here.
        key = os.path.normcase(path)
        if self._seen.setdefault(key, path) != path:
            print(f"warning: {rel} and {self._seen[key]} are the same file "
                  "on this filesystem; publish from a case-sensitive one",
                  file=sys.stderr)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        if isinstance(data, str):
            data = data.encode("utf-8")
        with open(path, "wb") as f:
            f.write(data)
        self.files += 1
        self.bytes += len(data)
        return path


def _get(client, route):
    r = client.get(route)
    if r.status_code != 200:
        raise ExportError(f"{route} answered {r.status_code}: "
                          f"{r.get_data(as_text=True)[:200]}")
    return r


def _refuse_foreign(out):
    if os.path.isdir(out) and os.listdir(out) \
            and not os.path.exists(os.path.join(out, MARKER)):
        raise ExportError(f"{out} is not empty and is not an earlier export; "
                          "refusing to replace it")


def export(out, base=DEFAULT_BASE, home_url=DEFAULT_HOME_URL):
    """Write the static site to `out`, replacing an earlier export there.

    Built beside it in <out>.partial and swapped in only once complete and
    checked, so a failed export leaves the previous one untouched. Returns
    {"files", "bytes", "targets"}.
    """
    import app as appmod
    from flask import render_template

    base = normalise_base(base)
    out = os.path.abspath(out)
    _refuse_foreign(out)
    work = out + ".partial"
    if os.path.exists(work):
        shutil.rmtree(work)
    os.makedirs(work)

    flask_app = appmod.app
    keys = ("STATIC_EXPORT", "APPLICATION_ROOT")
    saved = {k: flask_app.config.get(k) for k in keys}
    saved_home = config.HOME_URL
    w = _Writer(work)
    try:
        config.HOME_URL = home_url
        flask_app.config.update(STATIC_EXPORT=True,
                                APPLICATION_ROOT=base.rstrip("/") or "/")
        client = flask_app.test_client()

        pending = []
        for route, rel in FIXED:
            w.write(rel, _get(client, route).data)
            pending.append(rel)

        # The plan, if one has been written: as itself, and under the name
        # the route's download form gives it, which is what the board's
        # download button links in a static export.
        plan = client.get("/plan")
        if plan.status_code == 200:
            w.write("plan.txt", plan.data)
            dl = client.get("/plan?download=1")
            name = re.search(r'filename="([^"]+)"',
                             dl.headers.get("Content-Disposition", ""))
            if name:
                w.write(name.group(1), dl.data)

        # Follow links: every target page a written page points at, and
        # whatever those point at in turn.
        done = set()
        while pending:
            rel = pending.pop()
            with open(os.path.join(work, *rel.split("/")),
                      encoding="utf-8") as f:
                text = f.read()
            for url in internal_urls(text, base):
                m = _TARGET.fullmatch(unquote(urlsplit(url).path)[len(base):])
                if not m or m.group(1) in done:
                    continue
                desig = m.group(1)
                done.add(desig)
                rel_out = f"target/{desig}/index.html"
                w.write(rel_out, _get(client, "/target/%s"
                                      % quote(desig, safe="")).data)
                pending.append(rel_out)

        with flask_app.test_request_context("/404.html"):
            w.write("404.html", render_template("404.html"))
    finally:
        flask_app.config.update(saved)
        config.HOME_URL = saved_home

    static_out = os.path.join(work, "static")
    shutil.copytree(flask_app.static_folder, static_out)
    for root, _dirs, files in os.walk(static_out):
        for name in files:
            w.files += 1
            w.bytes += os.path.getsize(os.path.join(root, name))
    w.write(".nojekyll", "")
    w.write(MARKER, "Written by export_static.py. The whole directory is "
                    "replaced on every export.\n")

    problems = check(work, base, home_url)
    if problems:
        raise ExportError("the export has links that would not resolve:\n  "
                          + "\n  ".join(problems[:40]))

    if os.path.exists(out):
        shutil.rmtree(out)
    os.replace(work, out)
    return {"files": w.files, "bytes": w.bytes, "targets": len(done)}


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Write NEOWHERE as a static site for GitHub Pages.")
    ap.add_argument("--out", default="_site",
                    help="directory to write (default: %(default)s); an "
                         "earlier export there is replaced")
    ap.add_argument("--base", default=DEFAULT_BASE,
                    help="URL path the site is served under "
                         "(default: %(default)s)")
    ap.add_argument("--home-url", default=DEFAULT_HOME_URL,
                    help="the owner's site, for the nav bar "
                         "(default: %(default)s)")
    args = ap.parse_args(argv)
    home = args.home_url if args.home_url.endswith("/") else args.home_url + "/"
    try:
        r = export(args.out, args.base, home)
    except ExportError as e:
        print(f"export failed: {e}", file=sys.stderr)
        return 1
    print(f"wrote {r['files']} files, {r['bytes'] / 1e6:.1f} MB, to "
          f"{os.path.abspath(args.out)}: {r['targets']} target pages, "
          f"under {normalise_base(args.base)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
