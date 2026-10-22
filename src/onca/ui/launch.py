"""Start the local server: pick a port, make a session token, print the start link."""

from __future__ import annotations

import secrets
import socket

import typer
import uvicorn

from onca.browser import open_url
from onca.config import data_dir
from onca.ui.app import UiSettings, create_app

HOST = "127.0.0.1"
DEFAULT_PORT = 8765
_PORT_TRIES = 100


def _is_free(port: int) -> bool:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        try:
            s.bind((HOST, port))
        except OSError:
            return False
    return True


def pick_port(preferred: int | None) -> int:
    """The requested port as given (a taken one then errors); else 8765 or the next free one."""
    if preferred is not None:
        return preferred
    for port in range(DEFAULT_PORT, DEFAULT_PORT + _PORT_TRIES):
        if _is_free(port):
            return port
    raise OSError("no free port found near 8765")


def serve(port: int | None, open_browser: bool) -> None:
    chosen = pick_port(port)
    token = secrets.token_urlsafe(32)
    url = f"http://{HOST}:{chosen}/?token={token}"
    app = create_app(UiSettings(data_dir=data_dir(), token=token, port=chosen))
    typer.echo(f"Onca is running at {url}")
    typer.echo("Press Ctrl+C to stop.")
    if open_browser:
        open_url(url)
    # The access log would print the start link (and so the token), so it is off.
    uvicorn.run(app, host=HOST, port=chosen, access_log=False, log_level="warning")
