#!/usr/bin/env python3
"""Run the installed qz CLI with direct, certificate-verified transports.

The qz-runner skill's shared helper predates the private ``:8443`` gateway and
creates requests sessions and KernelBridge websockets with proxy discovery and
certificate checks disabled.  This project-owned entrypoint keeps the normal
CLI surface while hardening both transports before qz imports or logs in.

It does not read, select, or forward challenge credentials; qz continues to
load them through its own existing credential helper.  It is deliberately a
thin launcher so approval, worker ownership, queue rotation, and all command
semantics remain in the existing CLI/workbench paths.
"""

from __future__ import annotations

import runpy
import ssl
import sys
from pathlib import Path
from urllib.parse import urlsplit

import requests
import websocket


QZ_CLI = Path.home() / ".codex/skills/qz-runner/scripts/qz"
_REQUEST = requests.Session.request
_CREATE_CONNECTION = websocket.create_connection


def _verified_request(
    session: requests.Session,
    method: str,
    url: str,
    *args: object,
    **kwargs: object,
) -> requests.Response:
    """Force one qz REST request onto direct HTTPS with CA verification."""

    session.trust_env = False
    session.verify = True
    kwargs["verify"] = True
    return _REQUEST(session, method, url, *args, **kwargs)


def _verified_connection(url: object, *args: object, **kwargs: object) -> object:
    """Force qz KernelBridge onto direct WSS with hostname verification."""

    if not isinstance(url, str):
        raise RuntimeError("qz websocket URL must use wss")
    try:
        parsed = urlsplit(url)
    except ValueError:
        raise RuntimeError("qz websocket URL must use wss") from None
    if parsed.scheme != "wss" or not parsed.netloc:
        raise RuntimeError("qz websocket URL must use wss")
    supplied = kwargs.get("sslopt")
    ssl_options = dict(supplied) if isinstance(supplied, dict) else {}
    ssl_options["cert_reqs"] = ssl.CERT_REQUIRED
    ssl_options["check_hostname"] = True
    kwargs["sslopt"] = ssl_options
    kwargs["http_no_proxy"] = ["*"]
    return _CREATE_CONNECTION(url, *args, **kwargs)


def main() -> None:
    if not QZ_CLI.is_file() or QZ_CLI.is_symlink():
        raise SystemExit(f"qz CLI is unavailable: {QZ_CLI}")
    requests.Session.request = _verified_request  # type: ignore[method-assign]
    websocket.create_connection = _verified_connection  # type: ignore[assignment]
    sys.argv[0] = str(QZ_CLI)
    runpy.run_path(str(QZ_CLI), run_name="__main__")


if __name__ == "__main__":  # pragma: no cover - exercised by the qz CLI
    main()
