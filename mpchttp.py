"""Every request NEOWHERE makes to the Minor Planet Center goes through here.

MPC is a shared public service run for the whole community, and NEOWHERE must
never be the client it has to block. So, in one place:

  * one request at a time -- a lock held across each request, so even a
    caller that tried to run several at once would be serialised;
  * a pause of at least config.MPC_MIN_GAP_S between the end of one request
    and the start of the next, across all of MPC's hosts;
  * only URLs under config.ALLOWED_HOSTS, always with config.USER_AGENT,
    which names NEOWHERE, its repository and L01;
  * trouble stops everything. A 429, any 5xx, a timeout or a connection
    error raises MPCTrouble, and from then on every request in this process
    raises it again without touching the network, until reset() -- so no
    caller can retry within a cycle, even by accident. update_neocp.py turns
    MPCTrouble into a backoff that lasts across cycles.

Other 4xx answers (a 404 for an object that has just left NEOCP, say) are
ordinary per-object failures, not trouble, and come back to the caller as
before.
"""

import threading
import time
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime

import requests

import config

# Seams for the tests: the clock, the pause, and the actual send.
clock = time.monotonic
sleep = time.sleep


def _send(method, url, **kw):
    return requests.request(method, url, **kw)


class MPCTrouble(Exception):
    """MPC is struggling or refusing us. Stop asking."""

    def __init__(self, reason, retry_after_s=None):
        super().__init__(reason)
        self.reason = reason
        self.retry_after_s = retry_after_s


# No MPC page we read comes near this; anything bigger is not what we asked for.
MAX_RESPONSE_BYTES = 20 * 1024 * 1024

_lock = threading.Lock()
_last_end = None
_tripped = None
requests_made = 0


def reset():
    """Start a new cycle: forget earlier trouble (the backoff in the
    database now carries it) and zero the request count. The pause still
    applies across the boundary."""
    global _tripped, requests_made
    with _lock:
        _tripped = None
        requests_made = 0


def trouble():
    """Why requests are refused for the rest of this cycle, or None."""
    return _tripped


def retry_after_s(value, now=None):
    """A Retry-After header -- seconds, or an HTTP date -- as seconds from
    now, or None."""
    if not value:
        return None
    value = value.strip()
    if value.isdigit():
        return int(value)
    try:
        when = parsedate_to_datetime(value)
    except (TypeError, ValueError):
        return None
    if when.tzinfo is None:
        when = when.replace(tzinfo=timezone.utc)
    now = datetime.now(timezone.utc).timestamp() if now is None else now
    return max(0, int(when.timestamp() - now))


def get(url, **kw):
    return request("GET", url, **kw)


def post(url, **kw):
    return request("POST", url, **kw)


def request(method, url, timeout=None, **kw):
    """One request to MPC, politely. Returns the response for anything but
    trouble; the caller still checks raise_for_status() for other 4xx."""
    global _last_end, _tripped, requests_made
    if not url or not url.startswith(config.ALLOWED_HOSTS):
        raise ValueError(f"refusing to fetch disallowed URL: {url}")
    headers = dict(kw.pop("headers", None) or {})
    headers["User-Agent"] = config.USER_AGENT
    with _lock:
        if _tripped is not None:
            raise MPCTrouble(f"not asking again this cycle: {_tripped}")
        if _last_end is not None:
            wait = _last_end + config.MPC_MIN_GAP_S - clock()
            if wait > 0:
                sleep(wait)
        requests_made += 1
        try:
            r = _send(method, url, headers=headers,
                      timeout=timeout or config.NEOCP_TIMEOUT_S, **kw)
        except requests.RequestException as e:
            _tripped = f"{type(e).__name__} from {url}"
            raise MPCTrouble(_tripped) from e
        finally:
            _last_end = clock()
        final = getattr(r, "url", url) or url
        if not str(final).startswith(config.ALLOWED_HOSTS):
            _tripped = f"redirected off MPC to {final}"
            raise MPCTrouble(_tripped)
        if len(getattr(r, "content", b"") or b"") > MAX_RESPONSE_BYTES:
            _tripped = f"oversized response from {url}"
            raise MPCTrouble(_tripped)
        if r.status_code == 429 or r.status_code >= 500:
            _tripped = f"HTTP {r.status_code} from {url}"
            raise MPCTrouble(_tripped,
                             retry_after_s(r.headers.get("Retry-After")))
        return r
