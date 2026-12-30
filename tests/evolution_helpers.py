"""Synthetic readings, evolution paths, GDC listing hits and segment files shared by the
validation-script tests (no real data)."""

from __future__ import annotations

from onca.annotation import arms
from onca.evolution.model import PathEvent
from onca.evolution.paths import CancerTypePath, EvolutionPaths, TierEvent
from onca.evolution.reading import TIMING_KEYS, EvolutionReading
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.validation_wording import label_words

AFTER = ["1q_gain", "8q_gain", "5p_gain", "7p_gain", "9q_loh", "20q_gain"]  # prevalence order
TOP5 = AFTER[:5]


def tier(event_id: str, kind: str, which: str, prevalence: float) -> TierEvent:
    return TierEvent.model_validate(
        {
            "event_id": event_id,
            "kind": kind,
            "tier": which,
            "fraction_in_tier": 0.5,
            "ci_low": 0.51,
            "ci_high": 0.7,
            "prevalence": prevalence,
            "n_with_event": 20,
        }
    )


def paths() -> EvolutionPaths:
    events = [
        tier(e, "loh" if "loh" in e else "gain", "after", 0.9 - i / 10) for i, e in enumerate(AFTER)
    ]
    events.append(tier("17p_loss", "loss", "before", 0.8))
    events.append(tier("3p_loss", "loss", "after", 0.99))  # a loss is never a "next" event
    ctype = CancerTypePath(cancer_type="AAA", n_doubled=50, n_total=60, events=events)
    return EvolutionPaths(
        version="t", approval_commit=None, built_from="t", onca_version="t", paths={"AAA": ctype}
    )


def ev(event_id: str, label: str = "after", counts: bool = True) -> PathEvent:
    kind = "loh" if event_id.endswith("loh") else "loss" if event_id.endswith("loss") else "gain"
    return PathEvent.model_validate(
        {
            "event_id": event_id,
            "kind": kind,
            "label": label,
            "reason": None,
            "validated": counts,
            "counts": counts,
        }
    )


def labelled(e: PathEvent) -> PathEvent:
    """The event as an analysis with the two labels saves it (an amplification has no timing)."""
    if e.kind == "amplification":
        return e
    return e.model_copy(update={"labels": label_words(TIMING_KEYS[e.kind])})


def reading(
    status: str = "placed",
    have: list[PathEvent] | None = None,
    next_ids: list[str] | None = None,
    qc_unreliable: bool = False,
) -> EvolutionReading:
    return EvolutionReading.model_validate(
        {
            "status": status,
            "message": "",
            "cancer_type": "AAA",
            "events": [e.model_dump() for e in have or []],
            "before_tier": [],
            "after_tier": [],
            "next_events": [{"event_id": i, "fraction": 0.5, "n": 50} for i in next_ids or []],
            "next_events_exploratory": True,
            "context": [],
            "qc_unreliable": qc_unreliable,
            "draft": True,
            "paths_version": "t",
            "registry_version": "t",
        }
    )


def gdc_segments(name: str, doubled: bool) -> str:
    p17 = next(a for a in arms(GenomeBuild.GRCH38) if a.name == "17p")
    cn = 2 if doubled else 1
    rows = []
    for c in AUTOSOMES:
        end = chromosome_length(GenomeBuild.GRCH38, c)
        if c == "17":
            rows.append(f"{name}\tchr17\t1\t{p17.end}\t{cn}\t{cn}\t0")
            rows.append(f"{name}\tchr17\t{p17.end + 1}\t{end}\t{2 * cn}\t{cn}\t{cn}")
        else:
            rows.append(f"{name}\tchr{c}\t1\t{end}\t{2 * cn}\t{cn}\t{cn}")
    head = "GDC_Aliquot\tChromosome\tStart\tEnd\tCopy_Number\tMajor_Copy_Number\tMinor_Copy_Number"
    return head + "\n" + "\n".join(rows) + "\n"


def hit(case: str, project: str, sample: str, kind: str, file_id: str) -> dict[str, object]:
    return {
        "file_id": file_id,
        "md5sum": "0" * 32,
        "cases": [
            {
                "submitter_id": case,
                "project": {"project_id": project},
                "samples": [
                    {
                        "submitter_id": f"{case}-10A",
                        "sample_type": "Blood Derived Normal",
                        "tissue_type": "Normal",
                    },
                    {"submitter_id": sample, "sample_type": kind, "tissue_type": "Tumor"},
                ],
            }
        ],
    }
