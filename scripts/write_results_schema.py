"""Regenerate docs/contracts/results.schema.json from the AnalysisResults model."""

from __future__ import annotations

from pathlib import Path

from onca.results import results_json_schema

SCHEMA_PATH = Path(__file__).parents[1] / "docs" / "contracts" / "results.schema.json"


def main() -> int:
    SCHEMA_PATH.parent.mkdir(parents=True, exist_ok=True)
    with SCHEMA_PATH.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(results_json_schema())
    print(f"Wrote {SCHEMA_PATH}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
