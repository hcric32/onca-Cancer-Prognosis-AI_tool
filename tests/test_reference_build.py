from collections.abc import Sequence
from pathlib import Path

import pandas as pd

from onca.models import TumourProfile
from onca.reference.build import build_reference
from onca.reference.store import ReferenceStore
from onca.tools.cin_signatures import BatchResult


class FakeBackend:
    name = "fake"
    citation = "-"
    licence_notice = "-"

    def quantify_many(self, profiles: Sequence[TumourProfile]) -> BatchResult:
        return BatchResult(
            package_version="0",
            activities={p.sample_label: {"CX1": 0.7, "CX2": 0.3} for p in profiles},
            excluded=[],
        )


def write_raw(root: Path) -> None:
    (root / "segments").mkdir(parents=True)
    pd.DataFrame(
        {
            "name": ["TCGA-A", "TCGA-B"],
            "cancer_type": ["BRCA", "OV"],
            "purity": [0.5, 0.7],
            "ploidy": [2.0, 4.0],
            "WGD": [0, 1],
        }
    ).to_csv(root / "summary.tsv", sep="\t", index=False)
    for name, (ma, mi) in {"TCGA-A": (1, 1), "TCGA-B": (2, 2)}.items():
        lines = ["sample\tchr\tstartpos\tendpos\tnMajor\tnMinor"]
        lines += [f"{name}\t{c}\t1\t40000000\t{ma}\t{mi}" for c in range(1, 23)]
        (root / "segments" / f"{name}.segments.txt").write_text("\n".join(lines) + "\n")


def test_build_writes_values_and_manifest(tmp_path: Path) -> None:
    raw, out = tmp_path / "raw", tmp_path / "ref"
    write_raw(raw)
    manifest = build_reference(raw, out, FakeBackend())
    assert manifest.n_cases == 2
    store = ReferenceStore.load(out)
    features = set(store.values["feature"])
    expected = {"ploidy.ploidy", "wgd.fraction_major_cn_ge_2", "ascat.wgd", "cin_signatures.CX1"}
    assert expected <= features
    is_b = store.values.case == "TCGA-B"
    is_wgd_frac = store.values.feature == "wgd.fraction_major_cn_ge_2"
    b = store.values[is_b & is_wgd_frac]
    assert float(b.value.iloc[0]) == 1.0
