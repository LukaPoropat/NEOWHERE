# Running NEOWHERE on epyc (UW Astronomy)

Good for development and for showing the board to people at UW. Whether
observers in Croatia can reach it depends on a firewall rule that has to be
requested — see the bottom of this file.

## 1. Preflight — check the host can do this at all

```bash
git clone https://github.com/LukaPoropat/NEOWHERE.git ~/NEOWHERE
cd ~/NEOWHERE
bash deploy/preflight.sh
```

Read-only; changes nothing. It verifies Python 3.9+, `venv`, that
`Europe/Zagreb` resolves (without tzdata the board silently falls back to
UTC), that MPC is reachable and not proxied, whether `systemd --user` and
lingering are available, free space, and that the port is free.

If it fails, stop there — the failure tells you what to fix or whether epyc is
the wrong host.

## 2. Install and start

```bash
./deploy/epyc_setup.sh
```

Creates a virtualenv (not the shared conda stack — no reason to push
`waitress`, `beautifulsoup4` and `lxml` into an environment other people use),
installs dependencies, runs the selftest, primes the database with one cycle,
then writes and enables `systemd --user` units with the correct absolute
paths. No root at any point.

It also enables lingering, which matters: without it every service stops the
moment you log out.

Use a different port with `NEOWHERE_PORT=9000 ./deploy/epyc_setup.sh`.

## 2b. If there is no systemd — keep it alive with cron

```bash
./deploy/install_keepalive.sh
```

Adds a `@reboot` entry and a check every 3 minutes. It only acts when
`/status` stops answering, so a healthy board is never touched. `run.sh`
supervises its own two children, but nothing supervises `run.sh` — without
this, a hard crash or a container restart leaves the board down until a human
notices. Log: `data/keepalive.log`.

## 2c. Nothing to sign in to

The board is read-only. Every page only reads; no route accepts a write, no
visitor state is stored and no cookie is set, so there is no signing key to
generate or back up and no mail relay to configure. L01's limits live in
`config.SITE` in `config.py`: change them there and restart.

A database created while the board still had accounts and an observatory
switcher keeps their tables (`users`, `observer_state`, `sites`,
`site_members`, `site_settings`). Nothing creates, reads, migrates or drops
them, and no route serves them. `data/secret_key`, `data/smtp_password` and
`data/auth`, if present, are no longer read.

### Copying the database: do not use `cp`

`data/targets.db` runs in WAL mode, so recent commits live in
`data/targets.db-wal` until SQLite checkpoints them. **`cp data/targets.db
somewhere` silently gives you a stale copy** — no error, just missing the most
recent writes. It cost me a confusing half hour: a copy taken minutes after 73
ds42 scores were written contained none of them.

Use SQLite's own backup, which reads through the WAL and is safe while the
board is running:

```bash
python3 -c "
import sqlite3
src = sqlite3.connect('file:data/targets.db?mode=ro', uri=True)
dst = sqlite3.connect('/path/to/copy.db')
src.backup(dst); dst.close(); src.close()"
```

(Or `cp` all three of `targets.db`, `-wal` and `-shm` together, but the
backup API is the one that cannot be got subtly wrong.)

Maintenance, both one-off imports of the banked ds42 run archive:

```bash
python3 manage.py histimport     # past NEOCP polls into the history
python3 manage.py ds42import     # hand-run ds42 scores into the board
```

## 3. Check it

```bash
systemctl --user status neowhere-web.service
systemctl --user list-timers neowhere-update.timer
journalctl --user -u neowhere-update.service -f
curl -s localhost:8080/status | python3 -m json.tool
```

If long-running user processes get reaped on that host, this will not survive
and the answer is Docker on something persistent, or the observatory machine.

## Reaching it

**From UW, over SSH — works today, no permission needed:**

```bash
ssh -N -L 8080:localhost:8080 <you>@epyc.astro.washington.edu
```

then open `http://localhost:8080` on your laptop.

**From Croatia — needs a firewall rule.** Observers will not have UW VPN, so
either a port must be opened or this is not the right host for them.

## Draft request to the sysadmins

> I'm running a small internal web service on epyc for a collaboration with
> Višnjan Observatory in Croatia. It's a Python/Flask app on port 8080 serving
> a read-only observing-target board, run under my user account via
> `systemd --user`. Collaborators in Croatia need to reach it during their
> observing nights, so they can't use UW VPN.
>
> Is there a supported way to expose a single port publicly — a reverse proxy
> entry, or a hostname on the department's web server? Happy to put it behind
> HTTP basic auth or an IP allowlist for the observatory. Outbound access is
> only to minorplanetcenter.net; nothing is accepted from the public other
> than page views.

Worth saying in the request that the load is trivial: one HTTP request to MPC
every ten minutes and a handful of page views a night.

## Honest recommendation

If the users are the observers at Višnjan, running it **at the observatory**
(see `VISNJAN.md`) avoids this conversation entirely and removes a
transatlantic dependency from their night. Use epyc to develop and to show
people; move it to Tičan, or to a small VPS, once Luka has seen it.
