# NEOWHERE

NEOCP follow-up planner for **L01 — Tičan Station, Višnjan Observatory**.

Pulls the MPC NEO Confirmation Page every 10 minutes, applies the observatory's
filter cascade, and produces a **time-ordered observing sequence** for the
night — served as a web page and written as a plain-text plan file.

Conceptually modelled on the observatory's own planner (`planets-new.py`), with
its rules and output format reproduced, its bugs fixed, and its numbers
independently verified. See **[TBD.md](TBD.md)** for what still needs Luka's
confirmation.

## Quick start

```bash
pip install -r requirements.txt

python3 update_neocp.py     # one update cycle
python3 app.py              # http://localhost:8080
python3 selftest.py         # the verification suite
```

Port 8080, not 5000 — macOS runs AirPlay Receiver on 5000 and it answers with
a confusing `403` instead of refusing the connection.

## How it works

```
neocp.txt ────────┐
neocp_info (q,e) ─┼──▶ update_neocp.py ──▶ SQLite ──▶ app.py ──▶ browser
confirmeph2 (per ─┘      (every 5 min)         └──▶ plans/YYYY-MM-DD.txt
  object, for L01)
```

**Three MPC sources.** The list feed gives designation, digest2 score, arc and
not-seen. `neocp_info` gives `e` and `a`, from which `q = a(1−e)`. The
confirmation-page CGI generates a full-night ephemeris *for L01*, which is the
only source of sky motion, moon distance and solar altitude.

**Ordering is chronological**, by the time each target reaches its best
*observable* altitude. Work down the list and each target is near its peak when
you reach it. This matches the legacy planner and is a scheduling order, not a
league table. The intrinsic score (digest2, arc, magnitude) is kept as a
separate sortable column — it answers "what is most worth having at all" and
deliberately excludes altitude so it stays meaningful during the day.

**The observing night runs 11:00 → 11:00 UT**, so evening and the small hours
belong to one night and one plan file.

## Filter cascade

| Filter | Default | Source |
|---|---|---|
| digest2 score | ≥ 25 | legacy |
| Arc | ≥ 0.01 d | legacy |
| Not seen | ≤ 4 d | legacy |
| Magnitude | ≤ 21.6 | legacy |
| NEO-like | `q < 1.3` or `e > 0.5` | legacy |
| Scatteredness | ≤ (2000, 2000)″ | legacy |
| Already observed from L01 | discard | legacy |
| Sun altitude | < −15° | legacy |
| Sky motion | ≥ 0.7 ″/min | legacy |
| Moon distance | ≥ 20° | legacy |
| Altitude | ≥ 15°, and MPC's own `oalt=20` | legacy |
| **Azimuth dome mask** | **per sector, N blocked** | **ours** |

The dome mask is the one rule the legacy planner does not have — its code
carries only a flat altitude floor. Everything else is reproduced so the two
systems can be compared directly.

Exposure time uses the observatory's own rule, recovered from the legacy code:
`minutes = 10 + (V − 18) × 5`.

## Things the legacy planner gets wrong, fixed here

- **Azimuth convention.** MPC reports azimuth measured from *south*. Applying a
  compass-bearing dome mask to those values rotates every target by 180° —
  blocked northern sky reads as open southern sky. Caught by the cross-check
  and now converted on parse; `selftest.py` locks it down.
- **Column collision in `neocp_info`.** `e` and `a` run together when `a` is
  large (`0.9982411.744`). The legacy parser requires exactly 13 whitespace
  fields and silently drops those rows — precisely the most extreme orbits.
  Parsed here by three-decimal structure instead.
- **Filters evaluated once, ever.** The legacy planner analyses an object the
  first time it appears and never re-checks it, so a target rejected at 19:00
  for being low stays rejected after it rises. Re-evaluated every cycle here.
- **Corrupted interpolated line.** `updateLineFromData()` splices fixed indices
  into a whitespace-split line; its own output contains `128 128 +45 +45`.
  Lines are formatted from parsed values here.
- **Use-after-delete.** The legacy removal path deletes a list element then
  reads it, misreporting which object vanished.
- **Negative exposures.** The formula is unbounded below and yields −17.5
  minutes at V=12.5. Clamped, with the floor flagged as TBD.
- **Timezone-dependent timestamps.** The legacy code runs UTC ephemeris times
  through `time.mktime()`, which reinterprets them as local. The error mostly
  cancels; here everything is UTC throughout.

## Verification

`selftest.py` runs over seven hundred checks. Three matter most:

- **Analytic vs astropy** — the fast path used for observing windows is
  cross-validated against astropy's full transform, and agrees to under an
  arcsecond. Omitting the precession step would introduce up to 0.67° in
  azimuth, which is enough to move a target across the dome keep-out
  boundary; that is why the fast path precesses to epoch of date.
- **Azimuth convention** — pins MPC-south to compass-north conversion, the
  error with the largest silent blast radius, by writing the line back out
  in MPC's own convention and re-reading it.
- **Derived distance vs JPL Horizons** — see below.

At runtime, every cycle recomputes MPC's alt/az and lunar separation with
astropy and flags disagreements beyond tolerance, so a change to MPC's page
format surfaces as a visible mismatch rather than quietly wrong pointing.

### Distance from Earth, and how far to trust it

Sky-map markers use MPC's uncertainty-map palette — red within 0.01 AU,
orange to 0.05, green beyond, dark blue for a main-belt orbit — so a dot here
means what the same colour means on MPC's map.

**The main-belt call is MPC's**, read from the variant-orbit table at
`minorplanetcenter.net/mpcops/neocp/neocp_plots/info/`. Their uncertainty-map
text says "main-belt" without defining it numerically, so using their score
beats inventing an a/e cut and presenting it as theirs. The same table
supplies a median H better than `neocp.txt`'s — the two disagree by about
half a magnitude, which is a quarter of the distance.

**The distance is ours.** MPC publishes the colours and not the number: it is
absent from the confirmation ephemeris (we already request "Full output" and
there is no such column, nor an option for one), from the offsets page, and
from the per-variant data. So `neodistance.py` derives it from H, V and solar
elongation.

Validated against JPL Horizons for Ceres, Eros, Apophis and 2024 YR4 over 50
epochs from L01, spanning 0.002 to 3.5 AU:

| | |
|---|---|
| buckets agreeing, each object's true G | 50/50 |
| buckets agreeing, G assumed to be 0.15 | 49/50 |
| median error | under 0.25% |
| 2024 YR4 at a true 0.0022 AU | recovered to 1.6% |

Four of those cases are pinned as offline fixtures in `selftest.py`, so the
check is deterministic and Horizons is a reference rather than a dependency.

Three limits, stated because a colour implies a confidence this number does
not have:

- **H dominates the error.** It is an estimate for an object discovered
  yesterday. Half a magnitude is ±24% in distance; measured against one
  night's board, 6 of 110 objects would change colour if H were wrong by
  that much — all straddling 0.05 AU, none near 0.01.
- **G is assumed.** NEOCP objects have no measured slope parameter. Eros,
  whose real G is 0.46, reads about a fifth nearer than it is.
- **Some geometry is refused rather than guessed.** The HG relation is fitted
  to roughly 0–120° of phase. Past that, extrapolating under-counts the
  dimming and pushes the answer outwards — it would report a red object as
  orange. Those markers read "distance not derivable" instead. The tooltip
  gives the number alongside the colour for the same reason.

## Performance

| | Cold cache | Typical | Warm |
|---|---|---|---|
| Full cycle | ~38 s | ~33 s | **~2 s** |

Page render is ~140 ms; the polled row partial ~38 ms. Twelve concurrent
requests are all served in under 1.8 s.

Ephemerides are cached against a signature of the object's NEOCP row, so they
are re-requested only when new observations change the solution. Objects
rejected by the cheap list-level filters never trigger a per-object request at
all.

The cold and typical figures above, and the comparison below, were measured
with four concurrent workers. Since December 2026 every request to MPC goes
one at a time with a pause between them (`mpchttp.py`), so a cold cycle is
slower on purpose; see "Load on MPC" under Publishing.

### Against the legacy planner

Benchmarked as request patterns on identical client code — `planets-new.py`
cannot be run here (it needs `requests_cache` and `playsound`, and prompts
interactively), so this measures the architecture rather than the binary.

| | Legacy | Here |
|---|---|---|
| Per object | 2.65 s sequential | 0.95 s, 4 workers |
| Objects fetched | all 82 | 40 |
| Cold start | 218 s | 38 s |
| | | **5.7× faster** |

Roughly 2.8× of that comes from concurrency and 2× from pre-filtering: half
the NEOCP list fails a score, arc, not-seen or NEO check that costs nothing,
and those objects never generate a request. The legacy planner calls
`getEphemerides()` as the first line of `analyzePlanet`, before any filter, so
every object costs three sequential requests regardless.

The consequence matters more than the ratio. A legacy cold start uses 73% of
its own 300 s budget, which is why it can only analyse each object once ever —
and that is exactly the staleness bug. Re-evaluating everything every cycle,
which is what correctness requires, costs it 218 s and costs us about 2.

## Files

| File | Role |
|---|---|
| `config.py` | The deployment (MPC endpoints, storage, ds42) and the observatory: `config.SITE` holds L01's name, position, telescope, dome mask, keep-out wedge, filters and exposure table, with their TBDs. |
| `neocp.py` | NEOCP list + `neocp_info` orbital parameters. |
| `ephemeris.py` | Per-object MPC ephemeris, scatteredness, observation history. |
| `pipeline.py` | Night model, filter cascade, row selection, cross-check. |
| `ranking.py` | Chronological ordering; intrinsic score. |
| `output.py` | Nightly plan file in the legacy format. |
| `observability.py` | Independent astropy calculations. |
| `db.py` | SQLite: targets, ephemeris cache, night archive, ds42 scores. |
| `update_neocp.py` | The 10-minute cycle, with per-stage timing. |
| `mpchttp.py` | Every request to MPC: one at a time, a pause between, a backoff on trouble. |
| `app.py` | Flask website. Read-only. |
| `export_static.py` | Writes the website as static files for GitHub Pages. |
| `nightwindow.py` | When the published board updates: from 4 h before nightfall until dawn. Standard library only. |
| `manage.py` | Imports the banked ds42 run archive (`histimport`, `ds42import`). |

## One observatory, read-only

The board is L01's and nobody else's. Its name, position, telescope and every
limit live in one place, `config.SITE` in `config.py`; changing a limit means
editing that file and restarting, which is deliberate for a setting that
decides where a telescope points.

There are no accounts, no sign-in and no per-visitor state. Every page only
reads, nothing a visitor does is stored, and the board sets no cookies. The
plan file is built from `targets` alone.

Earlier versions had accounts (per-observer done/hide marks, password resets
by email) and an observatory switcher. Both are gone. A database created
before then still holds their tables — `users`, `observer_state`, `sites`,
`site_members`, `site_settings` — and they are left exactly as they were:
nothing creates, reads, migrates or drops them, and no route can reach them.

## Keeping a copy of the plan on disk

The board writes `plans/<night>.txt` on the machine it runs on. When the
control room is a *different* machine, something has to copy it there, and the
most robust something is not a browser.

**The recommended way — one scheduled line, no browser involved.** `/plan`
serves the current plan as `text/plain` to anyone who can reach the board, so:

```bash
# Linux / macOS, crontab -e
* * * * * curl -fsS http://<board>:8080/plan -o ~/plan.tmp && mv ~/plan.tmp ~/plan.txt
```

```powershell
# Windows, PowerShell, left running
while ($true) { curl.exe -fsS http://<board>:8080/plan -o plan.tmp; Move-Item -Force plan.tmp plan.txt; Start-Sleep 60 }
```

Both write a temporary name and move it into place, so the control room never
reads a half-written plan. This keeps working when the browser is closed, the
screen is locked, or the observer's laptop has gone to sleep — which is most of
the night. **Prefer this to anything below.**

The bare `/plan` URL is deliberately header-stable: no `Content-Disposition`,
so `curl -O` and `wget` keep writing the name you told them to.
`/plan?download=1` returns the identical body with an attachment header, for
the browser button only.

### The button on the page

The header's **sync to file** button is a convenience on top of that, and what
it can manage depends on where the page was opened from:

| Where the board was opened | What the button does |
|---|---|
| `https://…`, or `http://localhost`, in Chrome/Edge | Picks one file, then rewrites **that same file** every refresh. |
| `https://…` in Firefox or Safari | Downloads the plan, one file per click. |
| `http://<host>:8080` — any browser, Chrome included | Downloads the plan, one file per click. |

In-place writing uses the File System Access API, which the spec declares
`[SecureContext]`. That has a consequence worth stating plainly, because it
cost a week of looking in the wrong place:

> **On a plain-`http` LAN origin the API is absent in Chrome too.** Not
> failing — absent. `window.showSaveFilePicker` is simply not defined, exactly
> as in Firefox. An observer on `http://epyc:12600` in Chrome gets the
> download fallback, and the button says so.

Since `deploy/VISNJAN.md` tells observers to open `http://<machine>:8080` over
the observatory LAN, the plain-http case is the *normal* one at the telescope,
not an edge case. The button never disables itself and never names a browser:
it says whether the limit is the origin or the browser, and its `?` shows the
`curl` line above, pre-filled with the origin you actually used.

A download is a floor, not a sync — it lands in Downloads rather than the path
the dome reads, each click makes a new numbered file, and browsers block
repeated unattended downloads. That is why downloads happen on a click and
never on a timer, and why the table above is not the recommended answer.

## Publishing on GitHub Pages

The board is also published as a static site at
**https://lukaporopat.github.io/NEOWHERE/**, a project site on the same origin
as the owner's site, whose nav links to it.

**Live only.** Each run of `.github/workflows/publish.yml` picks up the
previous run's working data, runs `update_neocp.py --no-history` once, writes
the site with `export_static.py`, and deploys it. It records no NEOCP history
and publishes none, commits nothing, and needs no secrets.

The working data is only the board's own database (`data/targets.db`) and
tonight's plan, carried in the Actions cache under a new key each run. Its
purpose is to keep the load on MPC low (below), and it also carries the MPC
backoff from one run to the next. GitHub evicts cache entries unused for 7
days; after a miss, one cycle starts from empty.

The cycle's exit code decides what happens next:

| Exit | Meaning | Data kept | Published |
|---|---|---|---|
| 0 | a clean cycle | yes | yes |
| 75 | MPC answered 429 or 5xx, or did not answer, and the cycle stopped; or an earlier backoff is still running and nothing was asked | yes, because it holds the backoff | no |
| anything else, or killed | a crash | no | no |

When nothing is published the last deploy stays up, and the run ends green
with an annotation rather than a failure e-mail every ten minutes.

**Only around the night.** Updates run from 4 h before nightfall until dawn
at L01. "Night" is the board's own definition: the Sun below `sun_alt_max`
(−15°). In December that is about 12:50 to 05:05 UTC, and in June about 16:55
to 01:20 UTC.

- **Each run starts the next.** GitHub's schedule is best effort and, for
  this repository, fired one run in its first nine hours. So the last job,
  `next`, waits for the next :03/:13/... slot inside the window
  (`python nightwindow.py --next-run`) and then starts the workflow again
  with `workflow_dispatch`. After dawn it sleeps in steps of at most 5 h 40
  min (a job may live six hours); a run that wakes in daylight stops at the
  gate, sends nothing to MPC and sleeps on. If two chains meet (a push during
  the night), the older steps aside at the next slot. A scheduled tick that
  finds the chain running stops at the gate, so MPC still sees at most one
  cycle per ten minutes. Runners spend most of their time asleep; that is
  free for a public repository.
- The schedule stays as the safety net that restarts a broken chain. It runs
  every ten minutes, at :03, :13 and so on (`3-59/10`),
  away from the top of the hour, when GitHub delays and drops scheduled
  runs most. It covers the UTC hours a window can ever reach, `0-5,12-23`. Run `python nightwindow.py --cron-hours` to derive
  them, and the selftest checks that the cron line still covers every
  window.
- A first job, `gate`, runs `nightwindow.py` on the runner's own Python
  before anything is installed. Outside the window, the run ends there,
  successfully: no request goes to MPC and nothing is deployed. The night's
  last snapshot stays up all day.
- A push to `main` and a manual run with **force** ticked skip the gate.
- The published board's note says when updates stop and when they start
  again, in local time.

**Keeping the schedule alive.** GitHub disables a scheduled workflow after 60
days without repository activity, and this one commits nothing. So a separate
weekly cron entry (`17 12 * * 1`) runs only the `keepalive` job; the
ten-minute line also fires at 12:00 on Mondays, as a separate run that goes
through the gate as usual. The keep-alive calls the REST endpoint that
enables `publish.yml`, with `actions: write` on that job alone. If the workflow is disabled anyway, a push or **Enable workflow** on the
Actions tab starts it again.

**Load on MPC.** NEOWHERE must never be a client MPC has to throttle or
block, so:

- Every request goes through `mpchttp.py`. Requests go one at a time, with at
  least `MPC_MIN_GAP_S` (1 s) from the end of one to the start of the next,
  across all of MPC's hosts. Only `ALLOWED_HOSTS` can be reached, and the
  User-Agent names NEOWHERE and L01.
- **Quiet cycles.** A cycle first fetches the NEOCP list alone. If no object
  has new astrometry, and none has arrived or left, it asks MPC for nothing
  else. It still recomputes and writes everything local. Two things run on
  their own clocks regardless: the variant-orbit table at most hourly, and an
  ephemeris that no longer covers tonight.
  - "No change" is judged by each object's designation, score, discovery
    date, note, count, arc and H (`neocp.list_fingerprint`), not by the
    file's bytes.
  - MPC rewrites every line's position, magnitude and days-unseen whenever
    it regenerates the file. On 8 December 2026 no line of 69 was
    byte-identical ten minutes later.
- **Changed cycles.** Any change brings `neocp_info` and the class table. A
  changed object gets its ephemeris, offsets, astrometry and gap-fill. The
  astrometry is how L01's own observations are noticed: the object is
  dropped as ALREADY_OBSERVED on the first cycle after MPC posts them.
- **Ten-minute rows.** MPC is asked for 30-minute rows (`EPHEMERIS_INT = 1`),
  because a reply always holds 60 steps: 30 hours at that step, only 10 at a
  10-minute one, which in the afternoon ends before the night. The board
  fills in the 10-minute rows between MPC's own (`ephemeris.densify`), along
  a cubic through MPC's positions and sky motion. Against MPC's own 10-minute
  rows for the night's fastest target that is within 1.1".
- **Gap-fills.** These ephemerides only patch the altitude plot, so a cycle
  asks for at most 5. A cold start asks for none, and the rest are caught up
  in later changed cycles.
- **Fetch budget.** A cycle stops starting new objects after
  `MPC_FETCH_BUDGET_S` (300 s) and leaves the rest to the next one. Without
  it, a timeout could kill a long cold cycle before its data is kept, and
  every later cycle would start cold again.
- **Trouble.** A 429, any 5xx, a timeout or a connection error stops the
  cycle at that request, with no retry, and the run exits 75. Nothing is
  asked of MPC for 30 minutes, doubling while the trouble repeats, up to 4
  hours. A longer `Retry-After` from MPC wins. A clean cycle resets it.

Measured on 8 December 2026, with 69 objects on NEOCP and 44 past the cheap
filters:

| Cycle | Requests | Time |
|---|---|---|
| Cold (empty data) | 128: list, 2 tables, 44 ephemerides, 44 astrometry, 37 offsets | 294 s |
| List changed, no object changed | 3, plus 5 gap-fills caught up after the cold start | 21–25 s |
| Each object with new astrometry | +4 | about 7 s |
| Nothing new (replayed with the real lists) | 1, plus the class table once an hour | about 2 s |
| Inside a backoff | 0 | — |

At ten-minute runs that is 7 requests an hour while nothing changes. A
December window (about 12:50–05:05 UTC) has about 97 runs, which makes about
110 requests a night with nothing new and about 700 if every run had one
changed object. A cold start costs about 130 requests once.

**One-time setup.** In the repository's Settings → Pages → Build and
deployment, set **Source** to **GitHub Actions**. The selftest runs
separately, in `.github/workflows/selftest.yml`, on pushes and pull requests.

**What the static copy leaves out.** A file host has no routes and ignores
query strings, and every run starts with no history. So the published board
leaves out:

- sorting and range filters;
- replay of past nights (tonight's precomputed replay still plays);
- the History page, its `.csv` and charts, and archived-target pages, along
  with every link to them;
- the ds42 column, while nothing is scored (the runner has no ds42);
- the first-seen time in `api/targets.json`.

Everything else works as it does when served, and the pages fetch the newest
files once a minute.

**Running the export locally.** To see what the workflow will publish, run it
in a copy whose `data/` and `plans/` are empty:

```bash
python update_neocp.py --no-history
python export_static.py --out _site --base /NEOWHERE/
```

- Under Git Bash, prefix the export with `MSYS_NO_PATHCONV=1`. Otherwise Git
  Bash turns `/NEOWHERE/` into a Windows path, and the exporter refuses it.
- The export checks every internal link and fetch target against the files
  it wrote. It fails rather than publishing a dead link.
- `_site*` is gitignored.
- To try it as Pages will serve it, serve a directory whose `NEOWHERE/` is
  the export.

The served board works under a prefix too, for example
`waitress-serve --url-prefix=/NEOWHERE app:app`. Every URL in its pages and
scripts comes from `url_for`, and it keeps its history.

## Known formatting difference

Our plan file omits the trailing `Map/Offsets` text that appears on the legacy
planner's ephemeris lines. That string is HTML link text scraped along with the
row, not data. Everything else lines up column-for-column.

## Origins and credits

NEOWHERE continues [whichNEO](https://github.com/devanshi-s04/whichNEO), which
was written by Devanshi Singh with vpashan, aricall and lemonsneeze
(University of Washington), and mentored and co-authored by Luka Poropat
(Višnjan Observatory). Luka Poropat maintains NEOWHERE from December 2026.

Settings read from the environment are now named `NEOWHERE_*`. The old
`WHICHNEO_*` names still work as a fallback, so an existing deployment keeps
running; when both are set, `NEOWHERE_*` wins.
