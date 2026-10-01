"""Genome annotation: chromosome arms and the copy-number gene panel (M1a+ spec §3)."""

from __future__ import annotations

import json
from dataclasses import dataclass
from functools import cache
from importlib.resources import files

from onca.genome import CHROMOSOMES, GenomeBuild

TAYLOR_ARMS: tuple[str, ...] = (
    *(f"{c}{a}" for c in range(1, 13) for a in "pq"),
    "13q",
    "14q",
    "15q",
    *(f"{c}{a}" for c in range(16, 21) for a in "pq"),
    "21q",
    "22q",
)


@dataclass(frozen=True)
class Arm:
    chromosome: str
    arm: str
    start: int
    end: int

    @property
    def name(self) -> str:
        return f"{self.chromosome}{self.arm}"

    @property
    def length(self) -> int:
        return self.end - self.start + 1


def _data_text(name: str) -> str:
    return files("onca").joinpath("data", name).read_text()


@cache
def arms(build: GenomeBuild) -> tuple[Arm, ...]:
    rows = [
        line.split("\t")
        for line in _data_text(f"arms_{build.value}.tsv").splitlines()
        if line and not line.startswith("#") and not line.startswith("chromosome")
    ]
    by_name = {f"{c}{a}": Arm(c, a, int(s), int(e)) for c, a, s, e in rows}
    return tuple(by_name[n] for n in TAYLOR_ARMS)


PANEL_VERSION_FILE = "gene_panel_v1.1"


@dataclass(frozen=True)
class PanelGene:
    gene: str
    role: str
    chromosome: str
    start: int
    end: int
    inclusion: str


@cache
def gene_panel(build: GenomeBuild) -> tuple[PanelGene, ...]:
    """Panel genes with `build` coordinates, sorted by chromosome order then start."""
    lines = [ln for ln in _data_text(f"{PANEL_VERSION_FILE}.tsv").splitlines() if ln]
    header = lines[0].split("\t")
    col = {name: header.index(name) for name in header}
    start_col, end_col = col[f"start_{build.value}"], col[f"end_{build.value}"]
    genes = []
    for line in lines[1:]:
        f = line.split("\t")
        genes.append(
            PanelGene(
                gene=f[col["gene"]],
                role=f[col["role"]],
                chromosome=f[col["chromosome"]],
                start=int(f[start_col]),
                end=int(f[end_col]),
                inclusion=f[col["inclusion"]],
            )
        )
    order = {c: i for i, c in enumerate(CHROMOSOMES)}
    return tuple(sorted(genes, key=lambda g: (order[g.chromosome], g.start, g.gene)))


@cache
def panel_version() -> str:
    meta = json.loads(_data_text(f"{PANEL_VERSION_FILE}.meta.json"))
    return str(meta["version"])


@cache
def gistic_symbol_matches() -> dict[str, str]:
    """Panel gene symbol -> TCGA GISTIC2 row symbol, for genes whose GISTIC (2015-era) symbol
    differs (e.g. NSD2 -> WHSC1), matched by Entrez ID when the panel was generated."""
    meta = json.loads(_data_text(f"{PANEL_VERSION_FILE}.meta.json"))
    return {str(k): str(v) for k, v in meta["inputs"]["gistic_symbol_matches"].items()}
