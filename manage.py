"""Maintenance commands for the data the board reads.

The first two import the banked ds42 run archive, which is the only record
of nights before the updater scored objects and the history poller ran:

    python3 manage.py histimport [--runs DIR]   past NEOCP polls -> history
    python3 manage.py ds42import [--runs DIR]   hand-run ds42 scores -> board DB
"""

import argparse
import os
import sys

import config
import db


def cmd_ds42import(conn, args):
    """Import ds42 scores from the banked run archive into ds42_scores.

    Nights were scored by hand before the updater did it itself, and those
    objects have since left NEOCP -- so their scores exist only as TSV on
    disk while their outcomes are still listed in MPC's archive. Importing
    them turns a pile of files into the labelled set the research note needs,
    and it is the one direction the data cannot be recovered from: the
    astrometry behind those scores is already unfetchable.

    INSERT OR IGNORE, so a score the updater has since produced itself always
    wins over a hand-run one.
    """
    import csv
    import glob
    import json

    runs = sorted(glob.glob(os.path.join(args.runs, "*", "scores.tsv")))
    if not runs:
        print(f"no scores.tsv under {args.runs}", file=sys.stderr)
        return 1
    total = 0
    for path in runs:
        night = os.path.basename(os.path.dirname(path))
        prov_path = os.path.join(os.path.dirname(path), "provenance.json")
        try:
            with open(prov_path) as f:
                p = json.load(f)
        except OSError:
            print(f"  {night}: no provenance.json, skipped", file=sys.stderr)
            continue
        prov = {"ds42_rev": p.get("ds42_git_head"),
                "ds42_dirty": p.get("ds42_dirty"),
                "model_sha256": p.get("model_sha256"),
                "config": p.get("config") or {}}
        scores = {}
        with open(path) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                scores[r["object_id"]] = {
                    "p_neo": _num(r.get("p_neo")),
                    "log_lr": _num(r.get("log_lr")),
                    "status": r.get("status") or "",
                    "n_obs": int(_num(r.get("n_obs")) or 0),
                    "arc_h": _num(r.get("arc_h")),
                    "obscode": r.get("obscode") or "",
                    "vmag": _num(r.get("V")),
                }
        n = db.save_ds42_scores(conn, scores, prov)
        total += n
        print(f"  {night}: {len(scores)} in file, {n} new")
    print(f"imported {total} score(s); ds42_scores now holds "
          f"{db.count_ds42_scores(conn)}")
    return 0


def _num(s):
    """Same nan-to-None conversion ds42score uses at its parse boundary: a
    stored nan compares false against itself and can never be matched again."""
    if s in (None, ""):
        return None
    try:
        v = float(s)
    except ValueError:
        return None
    return None if v != v else v


def cmd_histimport(conn, args):
    """Import the banked ds42 runs into the NEOCP history as past polls.

    The history poller only started when it was deployed, and MPC keeps no
    archive of past NEOCP listings -- so the nights before that are gone
    except where something else happened to record them. The ds42 run archive
    did: each run's meta.json holds the board's score, V, nobs and arc for
    every object it considered.

    Two daily samples are not five-minute polling, so every row is flagged
    retrospective. Re-running is safe; a night already imported is skipped.
    """
    import glob
    import json

    import neocp_history as H

    runs = sorted(glob.glob(os.path.join(args.runs, "*", "meta.json")))
    if not runs:
        print(f"no meta.json under {args.runs}", file=sys.stderr)
        return 1

    hist = H.ensure_db()
    try:
        total_rows = total_new = 0
        for path in runs:
            night = os.path.basename(os.path.dirname(path))
            prov_path = os.path.join(os.path.dirname(path), "provenance.json")
            try:
                with open(path) as f:
                    meta = json.load(f)
                with open(prov_path) as f:
                    ts = json.load(f)["run_utc"]
            except (OSError, KeyError, ValueError) as e:
                print(f"  {night}: unreadable ({e}), skipped", file=sys.stderr)
                continue
            rows, new = H.import_archived_run(hist, night, meta, ts)
            total_rows += rows
            total_new += new
            print(f"  {night}: {len(meta)} in file, {rows} snapshot(s) "
                  f"written at {ts}" + ("" if rows else "  [already imported]"))
        # "touched", not "new": SQLite's UPSERT reports rowcount 1 whether
        # it inserted or updated, so this counts objects whose first/last
        # seen were adjusted as well as ones created.
        print(f"{total_rows} retrospective snapshot(s), "
              f"{total_new} object row(s) touched")
        polls = hist.execute(
            "SELECT count(DISTINCT snapshot_ts) FROM snapshots").fetchone()[0]
        print(f"history now spans {polls} poll(s)")
    finally:
        hist.close()
    return 0


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="cmd", required=True)

    a = sub.add_parser("histimport")
    a.add_argument("--runs", default=os.path.join(config.DS42_ROOT, "runs"),
                   help="the ds42 run archive (default: %(default)s)")

    a = sub.add_parser("ds42import")
    a.add_argument("--runs", default=os.path.join(config.DS42_ROOT, "runs"),
                   help="the ds42 run archive (default: %(default)s)")

    args = p.parse_args(argv)
    conn = db.connect()
    db.init(conn)
    try:
        return globals()["cmd_" + args.cmd](conn, args)
    finally:
        conn.close()


if __name__ == "__main__":
    sys.exit(main())
