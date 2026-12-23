"""Proof-of-work handling for download-host WAF interstitials.

VFDB (mgc.ac.cn) fronts its download files with a ``WAF安全助手`` HTML page
(HTTP 200, ``text/html``): the script asks the browser to find a nonce such
that ``MD5("<vid>_<nonce>")`` starts with four zero hex digits, POST that
nonce to a per-challenge endpoint, and reload with the returned session
cookie. A plain HTTP client sees HTML where a ``.fas.gz`` was expected and
fails later in gzip/FASTA parsing.

This module performs the same proof of work with the standard library. A
body that is not this challenge returns ``None`` so the caller streams the
original bytes unchanged. The challenge can also reject by IP; then the
typed ``DOWNLOAD_FAILED`` names the block instead of surfacing a downstream
``BadGzipFile``.
"""

from __future__ import annotations

import hashlib
import html
import json
import re
import time
import urllib.parse
import urllib.request
from http.client import HTTPMessage

from pydantic import TypeAdapter, ValidationError

from gspec.errors import DatabaseError

CHALLENGE_MARKER = "WAF安全助手"
_CHALLENGE_HINT = "submit_challenge"
_HIDDEN_TOKEN = re.compile(r'<input[^>]*\bid=["\']t["\'][^>]*>', re.IGNORECASE)
_TOKEN_VALUE = re.compile(r'\bvalue=["\']([^"\']*)["\']', re.IGNORECASE)
_POW_PREFIX = "0000"
# The page searches 65535 * 4 nonces; four leading zero hex digits average
# 65536 attempts and are found well inside that budget.
_MAX_NONCE = 65535 * 4
_RESULT_ADAPTER = TypeAdapter(dict[str, object])


def _failure(url: str, detail: str) -> DatabaseError:
    return DatabaseError(
        f"download blocked by the {CHALLENGE_MARKER} anti-bot challenge at {url}: {detail}",
        code="DOWNLOAD_FAILED",
        context={"url": url, "challenge": "waf"},
    )


def _session_cookies(headers: object) -> list[str]:
    """``name=value`` pairs from Set-Cookie header(s); [] when none."""
    if not isinstance(headers, HTTPMessage):
        return []
    raw = headers.get_all("Set-Cookie") or []
    cookies: list[str] = []
    for header in raw:
        pair = header.split(";", 1)[0].strip()
        if "=" in pair:
            cookies.append(pair)
    return cookies


def solve_challenge(
    url: str,
    body: bytes,
    *,
    user_agent: str,
    timeout: float,
) -> dict[str, str] | None:
    """Answer a ``WAF安全助手`` proof-of-work page; return retry headers.

    Returns ``None`` when ``body`` is not that challenge page. Raises
    ``DatabaseError`` (``DOWNLOAD_FAILED``) when the page is recognised but
    malformed, the POST is rejected, or the proof-of-work budget is spent.
    The returned mapping carries the session ``Cookie`` header for the
    retried download (empty when the server tracks the client by address).
    """
    text = body.decode("utf-8", "replace")
    if CHALLENGE_MARKER not in text and _CHALLENGE_HINT not in text:
        return None
    tag = _HIDDEN_TOKEN.search(text)
    value_match = _TOKEN_VALUE.search(tag.group(0)) if tag is not None else None
    if tag is None or value_match is None:
        raise _failure(url, "challenge page carries no hidden token")
    token = html.unescape(value_match.group(1))
    vid, sep, endpoint = token.partition(",")
    if not sep or not vid or not endpoint:
        raise _failure(url, "challenge token is malformed")

    nonce: int | None = None
    for candidate in range(_MAX_NONCE):
        digest = hashlib.md5(
            f"{vid}_{candidate}".encode("ascii"), usedforsecurity=False
        ).hexdigest()
        if digest.startswith(_POW_PREFIX):
            nonce = candidate
            break
    if nonce is None:
        raise _failure(url, "no proof-of-work nonce found")

    target = urllib.parse.urljoin(url, endpoint)
    separator = "&" if "?" in target else "?"
    target = f"{target}{separator}ts={int(time.time() * 1000)}"
    parsed = urllib.parse.urlparse(url)
    request = urllib.request.Request(
        target,
        data=json.dumps([vid, nonce, []]).encode("utf-8"),
        headers={
            "User-Agent": user_agent,
            "Content-Type": "text/plain;charset=UTF-8",
            "Referer": url,
            "Origin": f"{parsed.scheme}://{parsed.netloc}",
        },
        method="POST",
    )
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            headers = getattr(response, "headers", None)
            set_cookies = _session_cookies(headers)
            response_text = response.read().decode("utf-8", "replace")
    except (OSError, ValueError) as exc:
        raise _failure(url, f"challenge POST failed: {exc}") from exc
    try:
        result = _RESULT_ADAPTER.validate_json(response_text)
    except ValidationError as exc:
        raise _failure(url, f"challenge response was not a JSON object: {exc}") from exc
    if result.get("code") != 0:
        raise _failure(url, "challenge was rejected")
    cookie_header = "; ".join(set_cookies)
    return {"Cookie": cookie_header} if cookie_header else {}
