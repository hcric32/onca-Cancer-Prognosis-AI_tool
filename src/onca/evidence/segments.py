"""The segments table: every input segment at full precision, with its state (spec §3)."""

from __future__ import annotations

from typing import Any

from onca.models import TumourProfile


def segment_id(i: int) -> str:
    """Stable identifier of the i-th input segment (input order)."""
    return f"seg{i:05d}"


def segments_table(profile: TumourProfile, baseline: int, ploidy: float) -> list[dict[str, Any]]:
    """One row per input segment; `state` compares the rounded copy number with `baseline`,
    as fraction genome altered does; `above_ploidy` is total copy number minus `ploidy`."""
    # Imported here: onca.tools.genome_state imports segment_id from this module.
    from onca.tools.loh import ZERO_CN

    rows: list[dict[str, Any]] = []
    for i, s in enumerate(profile.segments):
        r = round(s.total_cn)
        state = "gain" if r > baseline else "loss" if r < baseline else "neutral"
        loh = None if s.minor_cn is None else (s.minor_cn < ZERO_CN and s.total_cn >= ZERO_CN)
        rows.append(
            {
                "segment_id": segment_id(i),
                "chromosome": s.chromosome,
                "start": s.start,
                "end": s.end,
                "length_bp": s.length,
                "total_cn": s.total_cn,
                "major_cn": s.major_cn,
                "minor_cn": s.minor_cn,
                "baseline": baseline,
                "state": state,
                "loh": loh,
                "above_ploidy": f"{s.total_cn - ploidy:.2f}",
            }
        )
    return rows
