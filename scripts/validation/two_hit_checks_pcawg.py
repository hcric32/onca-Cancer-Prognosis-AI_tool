"""Run the registered two-hit checks V1-V4 (docs/validation/two-hit-checks-pcawg.md) on PCAWG.

Like two_hit_checks.py, whose readers and statistics it uses, it refuses to run without the commit
of definitions that Harry approved, or with uncommitted code. It never overwrites a result.

    python -m scripts.validation.two_hit_checks_pcawg --approved-definitions <git commit>

With `--count-refusals` it only reads the inputs, prints how many tumours are left out, and writes
nothing. Results go to ONCA_DATA_DIR/validation/two_hit_pcawg, without tumour names except in
v1_differences.tsv.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import math
import subprocess
from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path
from typing import Any, NamedTuple

import numpy as np
import pandas as pd

from onca.annotation import gene_panel
from onca.config import data_dir
from onca.ingest import annotated as reader
from onca.ingest.mutations import _strip_chr
from onca.models import TumourProfile
from onca.qc import assess_quality
from onca.two_hit import rules
from scripts.validation import two_hit_checks as tcga
from scripts.validation import two_hit_recount

DEFINITIONS = "docs/validation/two-hit-checks-pcawg.md"
SEED = 20261227
ASSAY = "wgs"
MAX_MUTATIONS = 75_000
MAX_REFUSED = 0.01
V1_MIN_EQUAL = 0.999
V2_MIN_SHARE, V2_MIN_LOW, V2_MIN_TUMOURS = 0.80, 0.70, 60
V3_MAX_P, V3_MIN_MUTATED = 0.001, 100
V4_MIN_TUMOURS = 40
ONE_COPY = 1.5  # total copy number below this: one copy left
CUT = rules.MIN_SHARE_HIGH
GENE = "TP53"
OTHER_GENES = ("RB1", "PTEN", "APC", "VHL", "NF1", "SMAD4", "BAP1")
# The file's spelling -> the usual MAF spelling.
RENAMED = {"Start_position": "Start_Position", "End_position": "End_Position"}
ALL_PANEL = gene_panel(tcga.BUILD)


class Snv(NamedTuple):
    position: int
    alt: int
    ref: int


class Case(NamedTuple):
    job: tcga.Job
    snvs: list[Snv]  # every SNV on TP53's chromosome


def read_maf(
    lines: Iterable[str], wanted: set[str]
) -> tuple[list[str], dict[str, list[list[str]]], dict[str, list[Snv]], Counter[str]]:
    """(columns, rows that could matter to a panel gene, SNVs on TP53's chromosome, rows per
    tumour). The first row with a gene and an effect Onca knows is kept too, as in the TCGA
    script. A row without a gene name matters only inside a panel suppressor."""
    text = iter(lines)
    names = [RENAMED.get(n, n) for n in next(text).rstrip("\r\n").split("\t")]
    columns = [c for c in tcga.MAF_COLUMNS if c in names]
    at = [names.index(c) for c in columns]
    i_name, i_chrom, i_start, i_effect, i_kind, i_sample, i_alt, i_ref, i_ref_base = (
        names.index(c)
        for c in (
            *("Hugo_Symbol", "Chromosome", "Start_Position", "Variant_Classification"),
            *("Variant_Type", "Tumor_Sample_Barcode", "t_alt_count", "t_ref_count"),
            "Reference_Allele",
        )
    )
    chromosome = next(g.chromosome for g in ALL_PANEL if g.gene == GENE)
    rows: dict[str, list[list[str]]] = defaultdict(list)
    snvs: dict[str, list[Snv]] = defaultdict(list)
    count: Counter[str] = Counter()
    places: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for g in tcga.PANEL:
        places[g.chromosome].append((g.start - reader.FLANK, g.end + reader.FLANK))

    def inside(f: Sequence[str]) -> bool:
        start = reader._whole_number(f[i_start])
        if start is None:
            return True  # Onca's reader decides
        end = start + len(f[i_ref_base])
        return any(a <= end and start <= b for a, b in places.get(_strip_chr(f[i_chrom]), ()))

    seen: dict[str, bool] = {}
    judged: set[str] = set()
    for line in text:
        f = line.rstrip("\r\n").split("\t")
        sample = f[i_sample]
        if sample not in wanted:
            continue
        count[sample] += 1
        symbol = f[i_name].strip()
        if (matters := seen.get(symbol)) is None:
            matters = seen[symbol] = tcga._could_matter(symbol)
        nameless = symbol.lower() in reader._NO_SYMBOL
        witness = (
            sample not in judged and not nameless and f[i_effect].strip() in reader._RECOGNISED
        )
        if witness:
            judged.add(sample)
        if witness or (matters and (not nameless or inside(f))):
            rows[sample].append([f[i] for i in at])
        if f[i_kind] == "SNP" and _strip_chr(f[i_chrom]) == chromosome:
            alt, ref = reader._whole_number(f[i_alt]), reader._whole_number(f[i_ref])
            if alt is not None and ref is not None and alt + ref > 0:
                snvs[sample].append(Snv(int(f[i_start]), alt, ref))
    return columns, dict(rows), dict(snvs), count


def segments_of(path: Path) -> pd.DataFrame:
    s = pd.read_csv(path, sep="\t", dtype={"chr": str})
    major, minor = s["nMajor"].astype(float), s["nMinor"].astype(float)
    return pd.DataFrame(
        {
            "chromosome": s["chr"],
            "start": s["startpos"].astype("int64"),
            "end": s["endpos"].astype("int64"),
            "total": major + minor,
            "hscn1": major,
            "hscn2": minor,
        }
    )


def passes(alt: int, ref: int, purity: float, total: float) -> bool:
    return rules.mutated_copy_share(alt, ref, purity, total)[1] >= CUT


def chance_one_copy_passes(depth: int, purity: float, total: float) -> float:
    """The chance that a mutation on exactly one copy, in every cell, passes the test."""
    vaf = purity / (purity * total + 2 * (1 - purity))
    chance = 0.0
    for alt in range(depth + 1):
        if passes(alt, depth - alt, purity, total):
            chance += math.comb(depth, alt) * vaf**alt * (1 - vaf) ** (depth - alt)
    return chance


def _gene_view(profile: TumourProfile, gene: Any, panel_gene: Any) -> dict[str, Any]:
    """What V2-V4 need to know about one gene of one tumour."""
    rows = [r for e in gene.events for r in e.rows if r.label == "breaking"]
    out: dict[str, Any] = {
        "breaking": bool(rows),
        "state": gene.copy_state,
        "answer": gene.answer,
        "counted": sum(e.counted for e in gene.events),
        "highs": [
            e.mutated_share_high
            for e in gene.events
            if e.counted and e.in_loh and e.mutated_share_high is not None
        ],
        "total": math.nan,
        "in_loh": False,
        "alt": 0,
        "ref": 0,
        "segment": None,
    }
    if rows:
        best = max(rows, key=rules._reads)
        segment = rules._segment_at(profile, panel_gene, best)
        out |= {"alt": best.alt_count or 0, "ref": best.ref_count or 0}
        if segment is not None:
            out |= {
                "total": segment.total_cn,
                "in_loh": rules._is_loh(segment),
                "segment": (segment.start, segment.end),
            }
    return out


def judge(case: Case) -> dict[str, Any] | str:
    """Both programs' answers for one tumour, or why Onca's readers refuse it."""
    read = tcga.read_tumour(case.job)
    if isinstance(read, str):
        return read
    profile, found, generic = read
    qc = assess_quality(profile, None)
    block = rules.compute_two_hit(profile, found, ASSAY, qc)
    again = two_hit_recount.recount(
        case.job.maf,
        generic.rename(columns={"total_cn": "total", "minor_cn": "minor"}),
        case.job.purity,
        tcga.recount_genes(),
        input_fails=qc.verdict == "fails",
    )
    genes = {g.gene: g for g in block.genes}
    if tuple(again["gene"]) != tcga.GENES or tuple(genes) != tcga.GENES:
        raise RuntimeError("the two programs do not list the same genes")
    panel = {g.gene: g for g in tcga.PANEL}
    views = {n: _gene_view(profile, genes[n], panel[n]) for n in (GENE, *OTHER_GENES)}
    tp53 = views[GENE]
    others: list[bool] = []
    if tp53["segment"] is not None and tp53["in_loh"]:
        low, high = tp53["segment"]
        near = [g for g in ALL_PANEL if g.chromosome == panel[GENE].chromosome]
        others = [
            passes(s.alt, s.ref, case.job.purity, tp53["total"])
            for s in case.snvs
            if low <= s.position <= high and not any(g.start <= s.position <= g.end for g in near)
        ]
    loh, known = tcga._loh_lengths(profile)
    away = np.array([c != panel[GENE].chromosome for c in tcga.AUTOSOMES])
    onca = [g.answer for g in block.genes]
    recount = list(again["answer"])
    return {
        "purity": case.job.purity,
        "qc_fails": qc.verdict == "fails",
        "views": views,
        "others": others,
        "tp53_other": tcga.silent_and_tp53(case.job.maf)[1]
        or genes[GENE].unreadable_mutation
        or genes[GENE].filtered_hit,
        "loh_elsewhere": loh[away].sum() / known[away].sum() if known[away].sum() else math.nan,
        "pairs": len(onca),
        "different": [(n, a, b) for n, a, b in zip(genes, onca, recount, strict=True) if a != b],
        "with_mutation": sum(bool(g.events) for g in block.genes),
        "with_mutation_different": sum(
            a != b and bool(g.events) for g, a, b in zip(block.genes, onca, recount, strict=True)
        ),
    }


# --- the checks -----------------------------------------------------------------------------


def one_copy_group(
    cases: Sequence[Mapping[str, Any]], gene: str = GENE
) -> tuple[list[Mapping[str, Any]], dict[str, int]]:
    """V2's tumours, and how many with a breaking mutation each reason left out."""
    kept, out = [], Counter[str]()
    for c in cases:
        v = c["views"][gene]
        if not v["breaking"]:
            continue
        if v["state"] != "copy_lost":
            out[v["state"]] += 1
        elif not v["in_loh"]:
            out["mutation outside the LOH"] += 1
        elif v["total"] >= ONE_COPY:
            out["two or more copies left"] += 1
        elif c["qc_fails"]:
            out["input-quality check fails"] += 1
        elif not v["highs"]:
            out["mutated-copy test could not run"] += 1
        else:
            kept.append(c)
    return kept, dict(out)


def _share(cases: Sequence[Mapping[str, Any]], gene: str = GENE) -> dict[str, Any]:
    n = len(cases)
    k = sum(c["views"][gene]["answer"] == "likely" for c in cases)
    low, high = rules.wilson(k, n) if n else (math.nan, math.nan)
    return {"tumours": n, "likely": k, "share": k / n if n else math.nan, "low": low, "high": high}


def check_v1(cases: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    pairs = sum(c["pairs"] for c in cases)
    different = sum(len(c["different"]) for c in cases)
    mutated = sum(c["with_mutation"] for c in cases)
    equal = 1 - different / pairs if pairs else math.nan
    status = tcga.PASS if not different else tcga.TO_EXPLAIN
    if not pairs:
        status = tcga.NO_DATA
    elif equal < V1_MIN_EQUAL:
        status = tcga.FAIL
    return {
        "status": status,
        "pairs": pairs,
        "different": different,
        "equal": equal,
        "pairs_with_a_mutation": mutated,
        "different_with_a_mutation": sum(c["with_mutation_different"] for c in cases),
    }


def check_v2(cases: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    group, out = one_copy_group(cases)
    r = _share(group)
    if r["tumours"] < V2_MIN_TUMOURS:
        status = tcga.NO_DATA
    else:
        met = tcga._at_least(r["share"], V2_MIN_SHARE) and tcga._at_least(r["low"], V2_MIN_LOW)
        status = tcga.PASS if met else tcga.FAIL
    return {"status": status, **r, "left_out": out}


def check_v3(cases: Sequence[Mapping[str, Any]], *, by_purity: bool = False) -> dict[str, Any]:
    usable = [c for c in cases if not math.isnan(c["loh_elsewhere"])]
    names = [c["name"] for c in usable]
    kind = np.array([c["type"] for c in usable], dtype=str)
    parts = [np.unique(kind, return_inverse=True)[1]] if usable else [np.zeros(0, dtype=int)]
    for key in ("loh_elsewhere", *(["purity"] if by_purity else [])):
        parts.append(tcga.thirds(kind, np.array([c[key] for c in usable], dtype=float), names))
    stratum = parts[0]
    for part in parts[1:]:
        stratum = 3 * stratum + part
    breaking = np.array([c["views"][GENE]["breaking"] for c in usable], dtype=bool)
    clean = np.array([not c["tp53_other"] for c in usable], dtype=bool)
    state = np.array([c["views"][GENE]["state"] for c in usable], dtype=str)
    kept = (breaking | clean) & np.isin(state, ["copy_lost", "no_copy_lost"])
    tables = tcga.stratified(stratum[kept], breaking[kept], state[kept] == "copy_lost")
    odds, low, high, p = tcga.mantel_haenszel(tables)
    used = int(tables[tcga.informative(tables)][:, :2].sum()) if len(tables) else 0
    if used < V3_MIN_MUTATED:
        status = tcga.NO_DATA
    else:
        status = tcga.PASS if odds > 1 and p < V3_MAX_P else tcga.FAIL
    a, b, c_, d = (int(x) for x in tables.sum(axis=0)) if len(tables) else (0, 0, 0, 0)
    return {
        "status": status,
        "odds_ratio": odds,
        "low": low,
        "high": high,
        "p_one_sided": p,
        "mutated_loh": a,
        "mutated_no_loh": b,
        "comparison_loh": c_,
        "comparison_no_loh": d,
        "mutated_in_informative_strata": used,
    }


def _gap(group: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    group = [c for c in group if c["others"]]
    own = np.array(
        [
            passes(v["alt"], v["ref"], c["purity"], v["total"])
            for c in group
            for v in (c["views"][GENE],)
        ],
        dtype=float,
    )
    other = np.array([np.mean(c["others"]) for c in group], dtype=float)
    gap = own - other

    def mean(drawn: np.ndarray) -> float:
        return float((gap * drawn).sum() / drawn.sum())

    low, high, _ = tcga.resampled_limits(len(gap), mean, seed=SEED)
    return {
        "tumours": len(group),
        "other_snvs": sum(len(c["others"]) for c in group),
        "tp53_passing": float(own.mean()) if len(group) else math.nan,
        "others_passing": float(other.mean()) if len(group) else math.nan,
        "difference": float(gap.mean()) if len(group) else math.nan,
        "low": low,
        "high": high,
    }


def check_v4(cases: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    r = _gap(one_copy_group(cases)[0])
    if r["tumours"] < V4_MIN_TUMOURS:
        status = tcga.NO_DATA
    else:
        status = tcga.PASS if r["difference"] > 0 and r["low"] > 0 else tcga.FAIL
    return {"status": status, **r}


def h2_figure(cases: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    """H2's own share, where a partly deleted gene is not "likely", and its ceiling."""
    views = [c["views"][GENE] for c in cases]
    known = [v for v in views if v["breaking"] and v["state"] != "unknown"]
    lost = [v for v in known if v["state"] == "copy_lost"]
    likely = sum(v["answer"] == "likely" for v in lost)
    n = len(known)
    return {
        "tumours": n,
        "likely": likely,
        "share": likely / n if n else math.nan,
        "ceiling_with_loh": len(lost) / n if n else math.nan,
    }


def without_a_mark(cases: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    group, _ = one_copy_group(cases)
    mutated = [c for c in cases if c["views"][GENE]["breaking"]]
    known = [c for c in mutated if c["views"][GENE]["state"] != "unknown"]
    lost = [c for c in known if c["views"][GENE]["state"] == "copy_lost"]
    none = [c for c in known if c["views"][GENE]["state"] == "no_copy_lost"]
    more = [
        c
        for c in lost
        if c["views"][GENE]["in_loh"]
        and c["views"][GENE]["total"] >= ONE_COPY
        and c["views"][GENE]["highs"]
        and not c["qc_fails"]
    ]

    def copies(two: bool) -> dict[str, Any]:
        some = [c for c in more if (c["views"][GENE]["total"] < 2.5) == two]
        chance = [
            chance_one_copy_passes(v["alt"] + v["ref"], c["purity"], v["total"])
            for c in some
            for v in (c["views"][GENE],)
        ]
        return {
            **_share(some),
            "v4": _gap(some),
            "chance_a_one_copy_mutation_passes_median": float(np.median(chance))
            if chance
            else math.nan,
            "tumours_where_that_is_at_most_0.2": sum(x <= 0.2 for x in chance),
        }

    def cut(at: float) -> float:
        hit = [max(c["views"][GENE]["highs"]) >= at for c in group]
        return float(np.mean(hit)) if hit else math.nan

    def reads(c: Mapping[str, Any]) -> int:
        return int(c["views"][GENE]["alt"] + c["views"][GENE]["ref"])

    def many_mutated(c: Mapping[str, Any]) -> bool:
        v = c["views"][GENE]
        if not reads(c) or not v["total"] >= 0.5:
            return False
        return rules.mutated_copy_share(v["alt"], v["ref"], c["purity"], v["total"])[0] >= CUT

    no_pancreas = [c for c in cases if c["type"] != "Panc-AdenoCa"]
    return {
        "h2_figure": h2_figure(cases),
        "v3_mutated_left_out": dict(
            Counter(
                "no known alleles elsewhere"
                if math.isnan(c["loh_elsewhere"])
                else c["views"][GENE]["state"]
                for c in mutated
                if math.isnan(c["loh_elsewhere"])
                or c["views"][GENE]["state"] not in ("copy_lost", "no_copy_lost")
            )
        ),
        "two_copies_left": copies(True),
        "three_or_more_copies_left": copies(False),
        "other_genes": {
            g: {**_share(found, g), "left_out": out}
            for g in OTHER_GENES
            for found, out in (one_copy_group(cases, g),)
        },
        "v2_by_type": {
            t: _share([c for c in group if c["type"] == t])
            for t in sorted({c["type"] for c in group})
        },
        "v2_under_30_reads": _share([c for c in group if reads(c) < 30]),
        "v2_30_reads_or_more": _share([c for c in group if reads(c) >= 30]),
        "v2_share_at_cut": {str(x): cut(x) for x in tcga.OTHER_CUTS},
        "v2_without_pancreas": _share(one_copy_group(no_pancreas)[0]),
        "v3_without_pancreas": check_v3(no_pancreas),
        "v3_matched_on_purity_too": check_v3(cases, by_purity=True),
        "breaking_without_loh": {
            "tumours": len(none),
            "second_counted_mutation": sum(c["views"][GENE]["counted"] > 1 for c in none),
            "most_copies_mutated": sum(map(many_mutated, none)),
        },
    }


# --- reading and output ---------------------------------------------------------------------


def prepare(folder: Path) -> tuple[pd.DataFrame, list[Case], dict[str, int]]:
    """(the tumours used, their cases, how many each reason left out)."""
    cohort = pd.read_csv(folder / "cohort" / "cohort.tsv", sep="\t")
    out = {"grey-listed": int(cohort["grey_listed"].sum())}
    cohort = cohort[~cohort["grey_listed"]].sort_values("name")
    maf = folder / "consensus_snv_indel/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
    # gzip in its own process: reading and unpacking then run side by side.
    with subprocess.Popen(
        ["gzip", "-dc", str(maf)], stdout=subprocess.PIPE, text=True, errors="replace"
    ) as unpack:
        assert unpack.stdout is not None
        columns, rows, snvs, count = read_maf(unpack.stdout, set(cohort["name"]))
    if unpack.returncode:
        raise SystemExit("Refused: the mutation file could not be unpacked.")
    absent = ~cohort["name"].isin(list(rows))
    many = cohort["name"].map(count).fillna(0) > MAX_MUTATIONS
    out["no usable mutation"] = int(absent.sum())
    out[f"over {MAX_MUTATIONS} PASS mutations"] = int((many & ~absent).sum())
    cohort = cohort[~absent & ~many].reset_index(drop=True)
    cases = [
        Case(
            tcga.Job(
                pd.DataFrame(rows[name], columns=columns, dtype=object),
                segments_of(folder / "cohort" / "segments" / f"{name}.segments.txt"),
                float(purity),
            ),
            snvs.get(name, []),
        )
        for name, purity in zip(cohort["name"], cohort["purity"], strict=True)
    ]
    return cohort, cases, out


def markdown(s: Mapping[str, Any]) -> str:
    c, pct, num = s["checks"], tcga._pct, tcga._num
    v1, v2, v3, v4 = (c[k] for k in ("V1", "V2", "V3", "V4"))
    rows = [
        (
            "V1 recount",
            f"{v1['different']} of {v1['pairs']} pairs differ "
            f"({v1['different_with_a_mutation']} of {v1['pairs_with_a_mutation']} with a mutation)",
            v1["status"],
        ),
        (
            "V2 TP53, one copy left",
            f"{pct(v2['share'])} likely ({v2['likely']} of {v2['tumours']}), "
            f"95% limits {pct(v2['low'])} to {pct(v2['high'])}",
            v2["status"],
        ),
        (
            "V3 link with LOH",
            f"odds ratio {num(v3['odds_ratio'])} ({num(v3['low'])} to {num(v3['high'])}), "
            f"p {tcga._p(v3['p_one_sided'])}; {v3['mutated_in_informative_strata']} mutated "
            "tumours in informative strata",
            v3["status"],
        ),
        (
            "V4 against other SNVs",
            f"TP53 {pct(v4['tp53_passing'])}, others {pct(v4['others_passing'])}, difference "
            f"{num(100 * v4['difference'], 1)} points ({num(100 * v4['low'], 1)} to "
            f"{num(100 * v4['high'], 1)}), {v4['tumours']} tumours",
            v4["status"],
        ),
    ]
    h2 = s["without_a_mark"]["h2_figure"]
    left = "; ".join(f"{k}: {v}" for k, v in (s["left_out"] | s["refused"]).items())
    return "\n".join(
        [
            f"Run {s['date']}, definitions approved in {s['approved_definitions'][:7]}, code "
            f"{s['head'][:7]}. {s['tumours']} tumours. Left out: {left}.",
            "",
            *tcga._rows(("Check", "Result", "Status"), rows),
            f"Beside V2, H2's own figure here: {pct(h2['share'])} of all "
            f"{h2['tumours']} tumours with a "
            f"breaking TP53 mutation were answered likely; {pct(h2['ceiling_with_loh'])} had LOH.",
            "",
            f"V2 left out: {'; '.join(f'{k}: {v}' for k, v in v2['left_out'].items())}.",
            "",
            f"All four pass: {'yes' if s['all_pass'] else 'no'}.",
            "",
        ]
    )


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--approved-definitions", required=True, metavar="COMMIT")
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--count-refusals", action="store_true")
    args = ap.parse_args(argv)
    commit = tcga.approved_commit(args.approved_definitions, tcga.ROOT, DEFINITIONS)
    tcga.require_clean(tcga.ROOT)
    out = data_dir() / "validation" / "two_hit_pcawg"
    if not args.count_refusals and (out / "summary.json").exists():
        raise SystemExit("Refused: an earlier result exists.")
    cohort, cases, left_out = prepare(data_dir() / "validation" / "pcawg")
    workers = tcga.worker_count(args.workers)
    if args.count_refusals:
        found = tcga.run_all(tcga.refusal, [c.job for c in cases], workers)
        refused = Counter(r for r in found if r is not None)
        print(f"tumours read: {len(cases)}\nleft out: {left_out}\nrefused: {sum(refused.values())}")
        print("\n".join(f"  {why}: {n}" for why, n in refused.items()))
        return 0
    judged = tcga.run_all(judge, cases, workers)
    refused = Counter(j for j in judged if isinstance(j, str))
    used = [
        j | {"name": name, "type": kind}
        for j, name, kind in zip(judged, cohort["name"], cohort["cancer_type"], strict=True)
        if not isinstance(j, str)
    ]
    checks = {
        "V1": check_v1(used),
        "V2": check_v2(used),
        "V3": check_v3(used),
        "V4": check_v4(used),
    }
    if sum(refused.values()) > MAX_REFUSED * len(judged):
        for r in checks.values():
            r["status"] = tcga.NO_DATA
    summary = {
        "date": dt.date.today().isoformat(),
        "approved_definitions": commit,
        "head": tcga._git(tcga.ROOT, "rev-parse", "HEAD").stdout.decode().strip(),
        "tumours": len(used),
        "left_out": left_out,
        "refused": dict(refused),
        "checks": checks,
        "all_pass": all(r["status"] == tcga.PASS for r in checks.values()),
        "without_a_mark": without_a_mark(used),
    }
    out.mkdir(parents=True, exist_ok=True)
    text = markdown(summary)
    differences = [(c["name"], *d) for c in used for d in c["different"]]
    pd.DataFrame(differences, columns=["tumour", "gene", "onca", "recount"]).to_csv(
        out / "v1_differences.tsv", sep="\t", index=False
    )
    (out / "results.md").write_text(text, encoding="utf-8")
    (out / "summary.json").write_text(json.dumps(tcga._plain(summary), indent=1), encoding="utf-8")
    print(text)
    print(json.dumps(tcga._plain(summary["without_a_mark"]), indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
