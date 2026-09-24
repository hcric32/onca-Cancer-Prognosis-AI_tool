"""Genome annotation: chromosome arms and the copy-number gene panel (M1a+ spec §3)."""

from __future__ import annotations

from dataclasses import dataclass
from functools import cache
from importlib.resources import files

from onca.genome import GenomeBuild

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
