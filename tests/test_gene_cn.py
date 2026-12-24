from onca.annotation import gene_panel
from onca.genome import AUTOSOMES, GenomeBuild, chromosome_length
from onca.tools.base import execute_tool
from onca.tools.gene_cn import GeneCnTool
from tests.helpers import SegmentSpec, make_profile

B = GenomeBuild.GRCH38
PANEL = {g.gene: g for g in gene_panel(B)}


def genome_with(chrom: str, start: int, end: int, cn: float, base: float = 2.0):
    specs: list[SegmentSpec] = []
    for c in AUTOSOMES:
        length = chromosome_length(B, c)
        if c != chrom:
            specs.append((c, 1, length, base, None, None))
            continue
        if start > 1:
            specs.append((c, 1, start - 1, base, None, None))
        specs.append((c, start, end, cn, None, None))
        if end < length:
            specs.append((c, end + 1, length, base, None, None))
    return make_profile(specs)


def test_focal_amplification() -> None:
    myc = PANEL["MYC"]
    prof = genome_with(myc.chromosome, myc.start - 1000, myc.end + 1000, 9.0)
    r = execute_tool(GeneCnTool(), prof)
    assert r.data["genes"]["MYC"]["state"] == "amplification"
    assert "MYC" in r.data["amplified"] and "MYC is amplified" in r.summary


# Review Focus 3: deep deletion within a gained region
def test_partial_deep_deletion_wins() -> None:
    g = PANEL["CDKN2A"]
    mid = (g.start + g.end) // 2
    specs = genome_with(g.chromosome, g.start - 5_000_000, g.end + 5_000_000, 3.0).segments
    seg = next(s for s in specs if s.chromosome == g.chromosome and s.total_cn == 3.0)
    others = [s for s in specs if s is not seg]
    new = [
        (seg.chromosome, seg.start, mid, 3.0, None, None),
        (seg.chromosome, mid + 1, g.end, 0.0, None, None),
        (seg.chromosome, g.end + 1, seg.end, 3.0, None, None),
    ]
    other_specs = [(s.chromosome, s.start, s.end, s.total_cn, None, None) for s in others]
    prof = make_profile(other_specs + new)
    d = execute_tool(GeneCnTool(), prof).data["genes"]["CDKN2A"]
    assert d["state"] == "deep_deletion" and d["partial"] is True


# Review Focus 1: amplification relative to WGD ploidy
def test_amplification_threshold_scales_with_ploidy() -> None:
    erbb2 = PANEL["ERBB2"]
    wgd = genome_with(erbb2.chromosome, erbb2.start - 1000, erbb2.end + 1000, 6.0, base=4.0)
    d = execute_tool(GeneCnTool(), wgd).data["genes"]["ERBB2"]
    assert d["state"] == "gain"  # 6 < 2 x ploidy(~4)


# Review Focus 2/4: not covered
def test_uncovered_gene_is_not_covered() -> None:
    prof = make_profile([("1", 1, 1_000_000, 2.0, None, None)])
    r = execute_tool(GeneCnTool(), prof)
    assert r.data["genes"]["MYC"]["state"] == "not_covered"
    assert "MYC" in r.data["not_covered"]


def test_quiet_genome_summary() -> None:
    prof = make_profile([(c, 1, chromosome_length(B, c), 2.0, None, None) for c in AUTOSOMES])
    r = execute_tool(GeneCnTool(), prof)
    assert r.data["amplified"] == [] and r.data["deep_deleted"] == []
    assert r.summary.startswith("No amplifications or deep deletions")


# Review fix round 1, Important finding: amplification must come from the gene's MINIMUM
# copy number across overlapping segments, never from the weighted average. Half the gene
# at CN 6 and half at CN 3 (ploidy 2): the min (3) fails the amplification gate (needs >=4),
# but the weighted average (~4.5) would wrongly pass it under the old (buggy) logic.
def test_heterogeneous_gene_below_min_amplification_gate_is_gain() -> None:
    g = PANEL["MYC"]
    mid = (g.start + g.end) // 2
    length = chromosome_length(B, g.chromosome)
    specs: list[SegmentSpec] = [
        (c, 1, chromosome_length(B, c), 2.0, None, None) for c in AUTOSOMES if c != g.chromosome
    ]
    if g.start > 1:
        specs.append((g.chromosome, 1, g.start - 1, 2.0, None, None))
    specs.append((g.chromosome, g.start, mid, 6.0, None, None))
    specs.append((g.chromosome, mid + 1, g.end, 3.0, None, None))
    if g.end < length:
        specs.append((g.chromosome, g.end + 1, length, 2.0, None, None))
    prof = make_profile(specs)
    r = execute_tool(GeneCnTool(), prof)
    d = r.data["genes"][g.gene]
    assert d["state"] == "gain"
    assert d["partial"] is True
    assert g.gene not in r.data["amplified"]


# Controller ruling: chrX/chrY panel genes get amplification/deep_deletion when the same
# thresholds are met, otherwise "not_assessed" -- never an autosomal-baseline "loss" call,
# since Onca does not know the patient's sex and a normal hemizygous male X would otherwise
# be miscalled as a loss.
def _an_x_gene():
    return next(g for g in gene_panel(B) if g.chromosome == "X")


def test_male_like_x_gene_is_not_assessed() -> None:
    x_gene = _an_x_gene()
    length = chromosome_length(B, "X")
    specs: list[SegmentSpec] = [(c, 1, chromosome_length(B, c), 2.0, None, None) for c in AUTOSOMES]
    specs.append(("X", 1, length, 1.0, None, None))
    prof = make_profile(specs)
    d = execute_tool(GeneCnTool(), prof).data["genes"][x_gene.gene]
    assert d["state"] == "not_assessed"
    assert d["copy_number"] == 1.0
    assert d["partial"] is False
    assert x_gene.gene not in execute_tool(GeneCnTool(), prof).data["not_covered"]


def test_male_like_x_gene_deep_deletion_still_called() -> None:
    x_gene = _an_x_gene()
    length = chromosome_length(B, "X")
    specs: list[SegmentSpec] = [(c, 1, chromosome_length(B, c), 2.0, None, None) for c in AUTOSOMES]
    if x_gene.start > 1:
        specs.append(("X", 1, x_gene.start - 1, 1.0, None, None))
    specs.append(("X", x_gene.start, x_gene.end, 0.0, None, None))
    if x_gene.end < length:
        specs.append(("X", x_gene.end + 1, length, 1.0, None, None))
    prof = make_profile(specs)
    r = execute_tool(GeneCnTool(), prof)
    d = r.data["genes"][x_gene.gene]
    assert d["state"] == "deep_deletion"
    assert x_gene.gene in r.data["deep_deleted"]


def test_summary_lists_at_most_eight_genes_then_points_to_data() -> None:
    # Whole chr8 and chr17 at 12 copies (ploidy given as 2): many amplified panel genes.
    specs: list[SegmentSpec] = [
        (c, 1, chromosome_length(B, c), 12.0 if c in ("8", "17") else 2.0, None, None)
        for c in AUTOSOMES
    ]
    cdkn2a = PANEL["CDKN2A"]
    specs = [s for s in specs if s[0] != "9"] + [
        ("9", 1, cdkn2a.start - 1, 2.0, None, None),
        ("9", cdkn2a.start, cdkn2a.end, 0.0, None, None),
        ("9", cdkn2a.end + 1, chromosome_length(B, "9"), 2.0, None, None),
    ]
    r = execute_tool(GeneCnTool(), make_profile(specs, ploidy=2.0))
    n = len(r.data["amplified"]) + len(r.data["deep_deleted"])
    assert n > 8
    assert r.summary.count(" is amplified") + r.summary.count(" is deeply deleted") == 8
    covered = 620 - len(r.data["not_covered"])
    assert r.summary.endswith(
        f"and {n - 8} more (see data.amplified / data.deep_deleted). "
        f"The segments cover {covered} of 620 panel genes."
    )
    assert "CDKN2A is deeply deleted" in r.summary  # TSG deletions are shown first
    shown_amp = [g for g in r.data["amplified"] if f"{g} is amplified" in r.summary]
    assert len(shown_amp) == 7 and all(PANEL[g].role == "oncogene" for g in shown_amp)


def test_short_summary_is_not_truncated() -> None:
    myc = PANEL["MYC"]
    r = execute_tool(GeneCnTool(), genome_with(myc.chromosome, myc.start, myc.end, 9.0))
    assert "more (see data" not in r.summary


def test_citation_states_panel_version_and_segmentation_caveat() -> None:
    citation = GeneCnTool.citation
    assert "panel v1.1" in citation and "GENCODE release 46" in citation
    assert "can miss small focal homozygous deletions" in citation


# TOOL-3: "none found" must say how many genes were looked at
def test_summary_counts_only_the_covered_genes() -> None:
    myc = next(g for g in gene_panel(GenomeBuild.GRCH38) if g.gene == "MYC")
    one = make_profile([(myc.chromosome, myc.start, myc.end, 2.0, 1.0, 1.0)])
    r = execute_tool(GeneCnTool(), one)
    covered = [g for g, d in r.data["genes"].items() if d["state"] != "not_covered"]
    assert covered == ["MYC"]
    assert r.summary == (
        "No amplifications or deep deletions were found in the 1 of 620 panel genes that the "
        "segments cover."
    )
    nothing = execute_tool(GeneCnTool(), make_profile([("1", 1, 1000, 2.0, 1.0, 1.0)]))
    assert nothing.summary == (
        "None of the 620 panel genes is covered by a segment, so no gene was assessed."
    )


def test_summary_with_a_call_still_says_how_many_genes_are_covered() -> None:
    myc = next(g for g in gene_panel(GenomeBuild.GRCH38) if g.gene == "MYC")
    one = make_profile([(myc.chromosome, myc.start, myc.end, 30.0, 29.0, 1.0)], ploidy=2.0)
    r = execute_tool(GeneCnTool(), one)
    assert r.summary == ("MYC is amplified (30.0 copies). The segments cover 1 of 620 panel genes.")


def test_exactly_half_a_copy_is_a_loss_not_a_deep_deletion() -> None:
    myc = PANEL["MYC"]

    def state(cn: float) -> object:
        specs: list[SegmentSpec] = [(myc.chromosome, myc.start, myc.end, cn, None, None)]
        return execute_tool(GeneCnTool(), make_profile(specs, ploidy=2.0)).data["genes"]["MYC"][
            "state"
        ]

    assert state(0.5) == "loss" and state(0.49) == "deep_deletion"
