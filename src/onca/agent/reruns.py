"""Chat re-runs: analysis settings from the model, validated locally, and the run folder they
are saved to. Nothing here is sent to the model; the typed notes built in chat.py are."""

from __future__ import annotations

import difflib
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

from pydantic import BaseModel, ConfigDict

from onca.agent.lookups import ToolInputError
from onca.atomic import write_directory
from onca.evidence.bundle import write_bundle
from onca.evidence.model import EvidenceBundle
from onca.params import PARAMS, ParamError, resolve_user_params
from onca.results import AnalysisResults, write_results
from onca.tools.base import Param


class SettingItem(BaseModel):
    model_config = ConfigDict(extra="forbid")

    parameter: str
    value: float


@dataclass(frozen=True)
class RunRecord:
    name: str  # "x1"
    folder: Path
    tumours: dict[str | None, Path]  # tumour key (None for one tumour) -> that run's results.json
    comparison: Path | None = None


def settings_params(
    items: list[SettingItem], base: Mapping[str, Mapping[str, Param]]
) -> dict[str, dict[str, Param]]:
    """`base` (the original's parameters) overlaid with `items`, validated together so the
    ordering rule sees both. Every problem is listed; nothing runs on a problem."""
    problems: list[str] = []
    merged: dict[str, object] = {k: v for tool in base.values() for k, v in tool.items()}
    seen: set[str] = set()
    for item in items:
        name = item.parameter
        if name not in PARAMS:
            near = difflib.get_close_matches(name, list(PARAMS), n=3, cutoff=0.4)
            hint = f" Nearest: {', '.join(near)}." if near else " See `onca params show`."
            problems.append(f"{name} is not an analysis parameter.{hint}")
        elif name in seen:
            problems.append(f"{name} is given more than once.")
        else:
            seen.add(name)
            merged[name] = item.value
    try:
        resolved = resolve_user_params(merged)
    except ParamError as exc:
        problems.extend(exc.problems)
    if problems:
        raise ToolInputError("; ".join(problems) + ".")
    return resolved


def save_run(folder: Path, results: AnalysisResults, bundle: EvidenceBundle) -> Path:
    """Write a re-run's results.json and evidence/ into `folder` atomically."""

    def fill(tmp: Path) -> None:
        write_results(results, tmp / "results.json")
        write_bundle(bundle, tmp, tmp / "results.json")

    write_directory(folder, fill)
    return folder / "results.json"
