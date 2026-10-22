"""The home page: the library of saved analyses and comparisons."""

from __future__ import annotations

from fastapi import APIRouter, Request
from fastapi.responses import HTMLResponse

from onca.ui.app import render
from onca.ui.library import load_library

router = APIRouter()

HELP_LINE = (
    "Analyses made with `onca analyse --out` appear here when their folder is inside "
    "ONCA_DATA_DIR/analyses."
)


@router.get("/", response_class=HTMLResponse)
def home(request: Request) -> HTMLResponse:
    library = load_library(request.app.state.settings)
    return render(request, "home.html", library=library, help_line=HELP_LINE)
