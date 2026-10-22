"""Where a chat session writes the files it makes (re-run folders, figures).

Nothing is created until something is written: paths are computed lazily, and saved results
are never touched. Everything lives under ``ONCA_DATA_DIR/chat/<session>/``.
"""

from __future__ import annotations

import uuid
from pathlib import Path

from onca.browser import open_url
from onca.config import data_dir


class ChatWorkspace:
    def __init__(self, base: Path | None = None, session_id: str | None = None) -> None:
        self.session_id: str = session_id or uuid.uuid4().hex[:12]
        self.root: Path = (base if base is not None else data_dir()) / "chat" / self.session_id

    def run_dir(self, name: str) -> Path:
        return self.root / "runs" / name

    def next_figure_dir(self) -> Path:
        # Only a name: the folder is made when the figures are written, so a refused draw
        # leaves nothing behind.
        figures = self.root / "figures"
        k = 1
        while (figures / str(k)).exists():
            k += 1
        return figures / str(k)


def open_in_browser(path: Path) -> bool:
    try:
        return open_url(path.resolve().as_uri())
    except Exception:
        return False
