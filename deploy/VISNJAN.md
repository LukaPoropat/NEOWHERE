# Running NEOWHERE at Tičan — for Luka

This is the recommended home: the observers are there, so the board is reached
over the observatory LAN with no firewall, no VPN and no dependency on
university infrastructure. It runs alongside the existing planner rather than
replacing it.

## What it needs

- A machine that stays on through the night — the one that already runs
  `START.bat` is ideal.
- Python 3.9 or newer.
- Outbound HTTPS to `minorplanetcenter.net` (the same access the current
  planner already uses).
- About 200 MB of disk. No GPU, no database server, nothing else.

It does **not** need an inbound port from the internet. Observers open it on
the local network.

## Install (Windows)

```bat
git clone https://github.com/LukaPoropat/NEOWHERE.git
cd NEOWHERE
pip install -r requirements.txt
python selftest.py
```

`selftest.py` should print `all checks passed`. If it does, the astronomy and
all the parsers are working on that machine.

## Run

Two processes. Easiest is two shortcuts, or one `.bat`:

```bat
start "neowhere-updater" python update_neocp.py --loop
python -m waitress --host=0.0.0.0 --port=8080 app:app
```

Then from any machine on the observatory network:

```
http://<the machine's LAN address>:8080
```

## Keep it running unattended

Windows Task Scheduler, "At startup", two tasks:

| Task | Program | Arguments |
|---|---|---|
| neowhere-update | `python` | `update_neocp.py --loop` |
| neowhere-web | `python` | `-m waitress --host=0.0.0.0 --port=8080 app:app` |

Set both to "Run whether user is logged on or not" and "Restart if the task
fails". `nssm` is a tidier alternative if it is already used there.

## Getting the plan onto the control-room machine

`plans/<night>.txt` is written on the machine running the board. If the
control room is that same machine, it is already where you want it and there
is nothing to do.

If it is a different machine, put one line in Task Scheduler rather than
relying on anyone's browser:

```powershell
while ($true) { curl.exe -fsS http://<board>:8080/plan -o plan.tmp; Move-Item -Force plan.tmp plan.txt; Start-Sleep 60 }
```

It writes `plan.tmp` and moves it, so nothing ever reads a half-written file,
and it keeps running with no browser open.

The board's **sync to file** button does the same job, but only from a
Chromium browser **and** only on a secure origin. Opened the way this page
recommends — `http://<machine>:8080` on the LAN — that origin is not secure,
so *every* browser, Chrome included, falls back to a plain download. That is
expected, the button says so, and the line above is the better answer anyway.

## Checking it is alive

```
http://<machine>:8080/status
```

Returns the last update time, per-stage timings and the cross-check mismatch
count. The thing to watch is `last_update_utc` going stale — the web server can
be perfectly healthy while the updater is wedged.

Logs are in `data/update.log`. Nightly plan files are written to `plans/` in
the same format the current planner uses, so they can be compared directly.

## What it does to the machine

- One HTTP request to MPC every 10 minutes for the object list, plus a few
  per-object requests only when new observations change an orbit. Requests
  go one at a time, at least a second apart, and any sign of trouble at MPC
  stops them for half an hour or more.
- A warm update cycle takes about 2 seconds; a cold start about 110.
- Nothing is written outside the `NEOWHERE` folder.
- It never submits anything to MPC and never controls the telescope.

## Firewall

If Windows Firewall prompts on first run, allow Python on **private
networks only**. There is no reason to expose port 8080 to the internet.
