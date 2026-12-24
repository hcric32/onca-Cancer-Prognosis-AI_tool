"""The pass rule of scripts/validation/cin_stability.py (no R package needed)."""

import numpy as np
import pandas as pd

from scripts.validation import cin_stability as cs


def _copies(sample: str, noise: float, kept: int) -> pd.DataFrame:
    rows = [
        {"kind": kind, "cosine": noise if kind == "noise" else 1.0}
        for kind, count in cs.KINDS.items()
        for _ in range(count)
    ]
    out = pd.DataFrame(rows).assign(sample=sample, group="refused", events=5)
    return out.assign(same_top=[i < kept for i in range(len(out))])


def test_stable_needs_every_kind_similar_and_the_top_signature_kept() -> None:
    copies = pd.concat([_copies("a", 0.90, 7), _copies("b", 0.89, 10), _copies("c", 1.0, 6)])
    got = cs.verdicts(copies).set_index("sample").stable
    assert got.to_dict() == {"a": True, "b": False, "c": False}


def test_disturbed_copies_change_only_what_they_say() -> None:
    g = pd.DataFrame(
        {
            "chromosome": [str(c) for c in range(1, 23)],
            "start": 1,
            "end": 1_000_000,
            "segVal": [2.0, 3.0] * 11,
        }
    )
    got = cs.disturbed(g, np.random.default_rng(1))
    assert len(got) == sum(cs.KINDS.values()) == 10
    assert all(len(d) == (20 if k.startswith("left_out") else 22) for k, d in got.items())
    assert sorted(set(got["scaled:0"].segVal)) == [2.0, 2.9]
    assert got["noise:0"].segVal.sub(g.segVal).abs().max() < 0.3
