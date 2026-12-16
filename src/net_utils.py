from __future__ import annotations

import socket
import time
import urllib.error
import urllib.request

_IPV4_PATCHED = False
_ORIG_GETADDRINFO = socket.getaddrinfo


def force_ipv4() -> None:
    """Idempotently restrict Python socket resolution to AF_INET (IPv4)."""
    global _IPV4_PATCHED
    if _IPV4_PATCHED:
        return

    def _ipv4_getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
        res = _ORIG_GETADDRINFO(host, port, socket.AF_INET, type, proto, flags)
        if res:
            return res
        return _ORIG_GETADDRINFO(host, port, family, type, proto, flags)

    socket.getaddrinfo = _ipv4_getaddrinfo
    _IPV4_PATCHED = True


def urlopen_ipv4(
    req: str | urllib.request.Request,
    timeout: int = 30,
    max_attempts: int = 5,
) -> bytes:
    """Open URL over IPv4 with retry and exponential backoff on transient failures."""
    force_ipv4()
    if isinstance(req, str):
        req = urllib.request.Request(req, headers={"User-Agent": "SERBP1-BlastPipeline/1.0"})
    elif "User-Agent" not in req.headers:
        req.add_header("User-Agent", "SERBP1-BlastPipeline/1.0")

    last_exc: Exception | None = None
    for attempt in range(max_attempts):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except urllib.error.HTTPError as exc:
            last_exc = exc
            if exc.code not in (429, 500, 502, 503, 504):
                raise
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last_exc = exc
        time.sleep(1.5 * (2**attempt))

    raise RuntimeError(f"urlopen_ipv4 failed after {max_attempts} attempts: {last_exc}")
