"""Start the local server: pick a port, make a session token, print the start link."""

from __future__ import annotations

import contextlib
import secrets
import socket
import sys
import threading
from collections.abc import Callable

import typer
import uvicorn

from onca.browser import open_url
from onca.config import data_dir
from onca.ui.app import UiSettings, create_app
from onca.ui.uploads import clear_abandoned_uploads, hold_uploads

HOST = "127.0.0.1"
DEFAULT_PORT = 8765
STARTUP_FAILURE = 3  # the exit code uvicorn.run uses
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


class Server(uvicorn.Server):
    """Calls ``ready`` in its own thread once the server is listening, so the browser never asks
    too early and a slow browser command never holds the server up."""

    def __init__(self, config: uvicorn.Config, ready: Callable[[], object]) -> None:
        super().__init__(config)
        self._ready = ready

    async def startup(self, sockets: list[socket.socket] | None = None) -> None:
        await super().startup(sockets)
        if self.started:
            threading.Thread(target=self._ready, name="onca-browser", daemon=True).start()


def serve(port: int | None, open_browser: bool) -> None:
    chosen = pick_port(port)
    token = secrets.token_urlsafe(32)
    url = f"http://{HOST}:{chosen}/?token={token}"
    settings = UiSettings(data_dir=data_dir(), token=token, port=chosen)
    app = create_app(settings)
    if removed := clear_abandoned_uploads(settings):
        noun = "upload" if removed == 1 else "uploads"
        typer.echo(f"Removed {removed} {noun} left by an earlier run.")
    typer.echo(f"Onca is running at {url}")
    typer.echo("Press Ctrl+C to stop.")
    # The access log would print the start link (and so the token), so it is off.
    config = uvicorn.Config(app, host=HOST, port=chosen, access_log=False, log_level="warning")
    server = Server(config, lambda: open_url(url) if open_browser else None)
    with hold_uploads(settings), contextlib.suppress(KeyboardInterrupt):
        server.run()
    if not server.started:  # as uvicorn.run does, e.g. when the port is taken
        sys.exit(STARTUP_FAILURE)
