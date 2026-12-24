"""Are CIN signatures stable for tumours that Onca's 20-event minimum refuses?

When this was run, Onca counted a segment as an event when its copy number differed from 2 by at
least 0.5, and needed 20. It now counts as the package does, because of this test.
The Drews package snaps 1.9-2.1 to 2, merges equal neighbours and counts every other segment. On the
authors' 6,335 unrounded TCGA segment sets, Onca refused 604 tumours that the package accepts.

Rule, fixed before any result was seen (2026-12-24):

- Groups: every refused tumour (Onca events under 20); all or 300 random tumours with 20-39 events
  (the comparison group, the closest that Onca accepts); 300 random tumours with 40 or more.
- Ten disturbed copies of each tumour: 4 with normal noise (sd 0.05 copies) on every segment, 4 with
  two random autosomes left out, 2 with every difference from 2 scaled by 0.9 and by 1.1.
- Each copy is compared with the undisturbed tumour: cosine similarity of the 17 activities, and
  whether the strongest signature is the same. A copy the package excludes counts as similarity 0.
- A tumour is stable when its median similarity is at least 0.90 within each of the three kinds and
  its strongest signature is kept in at least 7 of 10 copies.
- The minimum is stricter than it needs to be if the refused group's stable share is no more than 5
  percentage points below the comparison group's. Bands of refused tumours (0-4, 5-9, 10-14, 15-19
  events) are reported too. It says nothing about whether a signature is biologically right.

    python scripts/validation/cin_stability.py OUT_DIR [--limit N] [--workers W]
"""

from __future__ import annotations

import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from onca.config import data_dir
from onca.genome import AUTOSOMES, GenomeBuild
from onca.models import CopyNumberSegment, TumourProfile
from onca.tools.cin_signatures import EVENT_CHROMOSOMES, DrewsBackend

SEED = 20261224
NOISE_SD = 0.05
KINDS = {"noise": 4, "left_out": 4, "scaled": 2}
SIGNATURES = [f"CX{i}" for i in range(1, 18)]


def onca_events(g: pd.DataFrame) -> int:
    """Onca's own count when this test was run; Onca has counted as the package does since."""
    return int((g.chromosome.isin(EVENT_CHROMOSOMES) & ((g.segVal - 2).abs() >= 0.5)).sum())


def profile(label: str, g: pd.DataFrame) -> TumourProfile:
    return TumourProfile(
        sample_label=label,
        build=GenomeBuild.GRCH37,
        source_format="drews2022_segments",
        segments=tuple(
            CopyNumberSegment(chromosome=str(c), start=int(s), end=int(e), total_cn=float(v))
            for c, s, e, v in zip(g.chromosome, g.start, g.end, g.segVal, strict=True)
        ),
        input_sha256="drews2022_tcga_segments",
    )


def disturbed(g: pd.DataFrame, rng: np.random.Generator) -> dict[str, pd.DataFrame]:
    out: dict[str, pd.DataFrame] = {}
    for i in range(KINDS["noise"]):
        noisy = (g.segVal + rng.normal(0, NOISE_SD, len(g))).clip(lower=0)
        out[f"noise:{i}"] = g.assign(segVal=noisy)
    for i in range(KINDS["left_out"]):
        dropped = rng.choice(sorted(AUTOSOMES), 2, replace=False)
        out[f"left_out:{i}"] = g[~g.chromosome.isin(dropped)]
    for i, f in enumerate((0.9, 1.1)):
        out[f"scaled:{i}"] = g.assign(segVal=(2 + (g.segVal - 2) * f).clip(lower=0))
    return out


def cosine(a: np.ndarray, b: np.ndarray) -> float:
    size = float(np.linalg.norm(a) * np.linalg.norm(b))
    return float(a @ b) / size if size else 0.0


def verdicts(copies: pd.DataFrame) -> pd.DataFrame:
    """One row per tumour from one row per copy (sample, group, events, kind, cosine, same_top)."""
    keys = ["sample", "group", "events"]
    med = copies.groupby([*keys, "kind"]).cosine.median().unstack("kind")
    top = copies.groupby(keys).same_top.sum()
    out = med.assign(same_top=top)
    out["stable"] = (med >= 0.90).all(axis=1) & (top >= 7)
    return out.reset_index()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("out", type=Path)
    ap.add_argument("--limit", type=int, help="tumours per group (a timing trial)")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--batch", type=int, default=100)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    segs = pd.read_csv(
        data_dir() / "validation" / "drews2022_tcga_segments.tsv",
        sep="\t",
        dtype={"chromosome": str, "sample": str},
    )
    by_sample = {str(s): g for s, g in segs.groupby("sample", sort=True)}
    events = {s: onca_events(g) for s, g in by_sample.items()}
    groups = {
        "refused": [s for s, n in events.items() if n < 20],
        "20-39": [s for s, n in events.items() if 20 <= n < 40],
        "40+": [s for s, n in events.items() if n >= 40],
    }
    print({k: len(v) for k, v in groups.items()}, flush=True)
    chosen: dict[str, str] = {}
    for name, members in groups.items():
        size = len(members) if name == "refused" else min(300, len(members))
        size = min(size, args.limit or size)
        chosen |= {str(s): name for s in sorted(rng.choice(members, size, replace=False))}
    jobs: list[TumourProfile] = []
    for s in chosen:
        jobs.append(profile(f"{s}|base:0", by_sample[s]))
        jobs += [profile(f"{s}|{k}", g) for k, g in disturbed(by_sample[s], rng).items()]
    backend = DrewsBackend(timeout_s=7200)
    batches = [jobs[i : i + args.batch] for i in range(0, len(jobs), args.batch)]
    acts: dict[str, np.ndarray] = {}
    with ThreadPoolExecutor(args.workers) as pool:
        for n, r in enumerate(pool.map(backend.quantify_many, batches), 1):
            for label, a in r.activities.items():
                acts[label] = np.array([a[x] for x in SIGNATURES])
            print(f"{n}/{len(batches)} batches", flush=True)
    rows, no_base = [], []
    for s, name in chosen.items():
        base = acts.get(f"{s}|base:0")
        if base is None:
            no_base.append(s)
            continue
        for kind, count in KINDS.items():
            for i in range(count):
                a = acts.get(f"{s}|{kind}:{i}")
                rows.append(
                    {
                        "sample": s,
                        "group": name,
                        "events": events[s],
                        "kind": kind,
                        "cosine": 0.0 if a is None else cosine(base, a),
                        "same_top": a is not None and int(a.argmax()) == int(base.argmax()),
                        "excluded": a is None,
                    }
                )
    copies = pd.DataFrame(rows)
    copies.to_csv(args.out / "copies.tsv", sep="\t", index=False)
    v = verdicts(copies)
    v.to_csv(args.out / "tumours.tsv", sep="\t", index=False)
    v["band"] = v.group
    for lo in (0, 5, 10, 15):
        v.loc[v.events.between(lo, lo + 4), "band"] = f"refused {lo}-{lo + 4}"
    summary = {
        "seed": SEED,
        "no_baseline": len(no_base),
        "excluded_copies": copies.groupby("group").excluded.mean().to_dict(),
        **{
            col: {
                str(k): {
                    "n": len(g),
                    "stable": round(float(g.stable.mean()), 4),
                    **{f"median_{x}": round(float(g[x].median()), 4) for x in KINDS},
                    "top_kept": round(float(g.same_top.mean() / 10), 4),
                }
                for k, g in v.groupby(col)
            }
            for col in ("group", "band")
        },
    }
    text = json.dumps(summary, indent=2)
    (args.out / "summary.json").write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
