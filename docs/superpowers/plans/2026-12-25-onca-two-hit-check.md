# Onca Two-Hit Check Implementation Plan

> **Approved by Harry on 2026-12-25** ("all your picks, start building"), with the recommended answer
> to every decision in §12 of the spec. "If Harry decides otherwise" below is kept as a record.

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development, with
> Onca's own agents (`docs/how-the-agents-work.md`): `onca-fixer` builds a task, `onca-tester`
> checks it, `onca-code-reviewer` and `onca-science-adviser` review finished changes. One task at a
> time. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** For each panel tumour suppressor, say whether both copies appear to be hit, from the user's copy-number segments and annotated MAF.

**Architecture:** A second reader takes gene, effect and label columns from the MAF already given for subclonal evidence. A pure rules module gives one answer per gene. The result is an optional `two_hit` block in `results.json`, worded in one module and shown on each surface.

**Tech Stack:** Python 3.12, pydantic, typer, pandas (validation scripts only), pytest, ruff, mypy; bash and pixi in WSL2.

**Spec:** `docs/superpowers/specs/2026-12-25-onca-two-hit-check-design.md`

## Global Constraints

- `read_mutations` and everything it returns stay unchanged; subclonal results for the same file are identical.
- Fixed values: copy-number cut 0.5; gene flank 5,000 bases; one event = rows within 10 bases; mutated-copy cut 0.75; known-allele minimum 0.80 (`ALLELE_SPECIFIC_MIN_FRACTION`).
- "No hit found" never appears where a hit could not have been seen.
- No prognosis, diagnosis or treatment wording. The `POLICY` and number-word filters are not loosened.
- Never sent to the AI model: genomic positions, bases, protein change, read counts, file names.
- Status starts "not validated". "Two hits" stays so, because `gene_cn.deep_deletion` failed its check.
- **Never join MC3 mutations with copy number before Task 8,** and not until Harry approves the marks.
- No paid model calls. Run checks only with `bash scripts/agent_check.sh` inside WSL2. Never run `pixi run ruff format`.
- Test MAFs are synthetic, written to `tmp_path`; no genomic file is tracked.
- Branch `two-hit-check`; no merge or push without Harry. Commits end `Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>`.

## If Harry decides otherwise

| Decision (§12) | What changes |
|---|---|
| 1 approach | the whole plan |
| 2 reads only | Task 2: drop `mutated_copy_share` from the rules; reads are still shown |
| 3 or 4 ClinVar | Task 1: `label_of` and its test table only |
| 5 partly deleted | Task 2: one row of the rules and its test |
| 6 marks | Task 7 only |

## Review Focus

1. A MAF with only `Start_Position`-style core columns and no gene or effect column: subclonal evidence works, and genes say "can't tell", not "no hit found". (Task 1, Task 3)
2. A tumour with thousands of mutations: the block stays readable and the page loads. Lists over 25 genes fold. (Task 4)
3. Mutations and segments from different tumours: the existing low-overlap caution also shows here. (Task 4)
4. The same analysis reopened from an older `results.json`, or re-run in chat: never "no hit found". (Task 3, Task 6)
5. Purity missing, zero reads at a site, or a mutated-copy estimate above the total: no crash, and the line says it was not tested. (Task 2)

## File Structure

| File | Responsibility |
|---|---|
| `src/onca/ingest/annotated.py` (new) | read annotated MAF rows for panel suppressors; decide each row's label |
| `src/onca/data/gene_aliases_v1.tsv` (new) | previous symbol, panel symbol; made by `scripts/build_gene_aliases.py` |
| `src/onca/two_hit/model.py`, `rules.py` (new) | saved shapes; copy state, mutation events and answers |
| `src/onca/two_hit_display.py` (new) | all wording, for every surface |
| `docs/validation/two-hit-checks.md` (new) | registered checks H1-H5 |
| `scripts/validation/two_hit_recount.py`, `two_hit_checks.py` (new) | independent recount; the checks |

---

### Task 1: Read annotated mutations

**Files:**
- Create: `src/onca/ingest/annotated.py`, `scripts/build_gene_aliases.py`, `src/onca/data/gene_aliases_v1.tsv`
- Test: `tests/test_annotated_mutations.py`

**Interfaces:**
- Consumes: from `onca.ingest.mutations`, the private helpers `_open_text`, `_to_maf_header`, `_maf_rows`, `_strip_chr`, `_count`, `_MAF_FILTER_KEPT` (import; do not move or edit them); `gene_panel(build)`.
- Produces:

```python
Label = Literal["breaking", "clinvar", "hotspot", "clinvar_and_hotspot", "uncertain"]

class AnnotatedMutation(BaseModel):  # frozen
    gene: str            # panel symbol
    file_symbol: str     # as written in the file
    chromosome: str
    position: int
    end: int
    classification: str
    protein_change: str | None
    label: Label
    clinvar: str | None  # the file's text
    sift: str | None
    polyphen: str | None
    ref_count: int | None
    alt_count: int | None

class AnnotatedSet(BaseModel):  # frozen
    usable: bool                       # False: VCF, or no gene/effect columns
    reason: Literal["vcf", "no_annotation"] | None
    mutations: tuple[AnnotatedMutation, ...]
    genes_seen: frozenset[str]         # any PASS row for the gene, silent included
    filtered_hits: frozenset[str]      # genes whose non-PASS row would have counted
    notes: tuple[str, ...]

def label_of(classification: str, clin_sig: str, hotspot: str) -> Label | None  # None: ignored
def read_annotated(path: Path, sample: str | None, *, build: GenomeBuild) -> AnnotatedSet
```

- [ ] **Step 1: Write the failing label test**

```python
@pytest.mark.parametrize(("cls", "clinvar", "hotspot", "want"), [
    ("Nonsense_Mutation", "", "", "breaking"),
    ("Frame_Shift_Del", "conflicting_interpretations_of_pathogenicity", "", "breaking"),
    ("Splice_Site", "benign", "", "uncertain"),
    ("Nonsense_Mutation", "likely_benign;benign", "", "uncertain"),
    ("Missense_Mutation", "", "", "uncertain"),
    ("Missense_Mutation", "pathogenic/likely_pathogenic", "", "clinvar"),
    ("Missense_Mutation", "not_provided;pathogenic", "Y", "clinvar_and_hotspot"),
    ("Missense_Mutation", "", "Y", "hotspot"),
    ("Missense_Mutation", "conflicting_interpretations_of_pathogenicity", "Y", "uncertain"),
    ("Missense_Mutation", "pathogenic,benign", "Y", "uncertain"),
    ("Missense_Mutation", "pathogenic;uncertain_significance", "", "uncertain"),
    ("Missense_Mutation", "pathogenic;uncertain_significance", "Y", "hotspot"),
    ("In_Frame_Del", "", "Y", "hotspot"),
    ("Nonstop_Mutation", "", "N", "uncertain"),
    ("Silent", "pathogenic", "Y", None),
    ("Intron", "", "", None),
])
def test_label_of(cls, clinvar, hotspot, want): assert label_of(cls, clinvar, hotspot) == want
```

- [ ] **Step 2: Run it.** `bash scripts/agent_check.sh tests tests/test_annotated_mutations.py`. Expected: import error.
- [ ] **Step 3: Implement `label_of`.** Split `CLIN_SIG` on `[;,/&]`, strip, lower-case, compare whole terms (`pathogenic`, `likely_pathogenic`). Expected: the table passes.
- [ ] **Step 4: Build the alias table.** `build_gene_aliases.py` downloads HGNC's complete set and writes `previous_symbol<TAB>panel_symbol` for the 196 suppressors, from previous and alias symbols, with the source URL, date and sha256 in `#` comment lines. It drops any old name that is itself a current HGNC symbol or points to two genes. Test that `PARK2→PRKN`, `MLLT4→AFDN`, `MRE11A→MRE11`, `FAM46C→TENT5C` and `WISP3→CCN6` are present.
- [ ] **Step 5: Write failing reader tests.** Each builds a small MAF in `tmp_path`:
  - `test_indels_x_and_rows_without_counts_are_kept`: a frameshift, a KDM6A row and a row with empty counts all appear; counts are `None` where empty.
  - `test_old_symbol_needs_the_position_too`: `PARK2` inside PRKN's span maps to `PRKN`; `PARK2` on chromosome 1 is not used and a note counts it.
  - `test_panel_gene_outside_its_span_is_noted`: a `TP53` row 5,001 bases beyond the span is not used; at 5,000 bases it is.
  - `test_filtered_breaking_row`: `FILTER=wga` puts the gene in `filtered_hits`, not in `mutations` or `genes_seen`.
  - `test_silent_row_marks_gene_seen`.
  - `test_no_gene_or_effect_columns`: `usable is False`, `reason == "no_annotation"`.
  - `test_vcf`: `usable is False`, `reason == "vcf"`.
  - `test_other_samples_ignored`: with two samples, only the chosen one's rows are read.
  - `test_read_mutations_unchanged`: `read_mutations` on the same MAF gives the same `MutationSet` before and after `read_annotated`.
- [ ] **Step 6: Implement `read_annotated`,** then run Step 2's command. Expected: PASS.
- [ ] **Step 7: Commit** `feat(two-hit): read gene, effect and label columns from a MAF`.

### Task 2: The rules

**Files:**
- Create: `src/onca/two_hit/__init__.py`, `model.py`, `rules.py`
- Test: `tests/two_hit/test_rules.py`

**Interfaces:**
- Consumes: Task 1's `AnnotatedMutation`, `AnnotatedSet`; `TumourProfile`; `gene_panel`; `segment_id(i)`; `QCVerdict.verdict == "fails"`.
- Produces:

```python
Answer = Literal["two_hits", "likely", "possible", "uncertain", "cant_tell", "one_hit", "no_hit"]
CopyState = Literal["deleted", "partly_deleted", "copy_lost", "no_copy_lost", "unknown"]
CantTell = Literal["chromosome_x", "copy_number_unknown", "no_mutation_file", "vcf",
                   "no_annotation", "panel_may_not_cover", "input_quality"]

class MutationEvent(BaseModel):      # one or more rows within 10 bases
    rows: list[AnnotatedMutation]
    counted: bool
    in_loh: bool
    mutated_share: float | None      # m / T
    mutated_share_high: float | None # upper 95% Wilson limit, same scale

class GeneTwoHit(BaseModel):
    gene: str
    answer: Answer
    reason: CantTell | None
    copy_state: CopyState
    copies_left: float | None        # lowest total copy number over the gene
    segment_ids: list[str]
    events: list[MutationEvent]
    filtered_hit: bool

class TwoHitBlock(BaseModel):
    state: Literal["with_mutations", "without_mutations", "not_recomputed"]
    assay: Literal["wgs", "exome", "panel", "not_stated"]
    genes: list[GeneTwoHit]          # all 196, panel order; [] when not recomputed

def copy_state(profile: TumourProfile, gene: PanelGene) -> CopyState
def mutated_copy_share(alt: int, ref: int, purity: float, total_cn: float) -> tuple[float, float]
def compute_two_hit(profile: TumourProfile, annotated: AnnotatedSet | None, assay: str,
                    qc: QCVerdict | None) -> TwoHitBlock
```

- [ ] **Step 1: Write failing tests for the mutated-copy estimate.** `f = alt / (alt + ref)`; share = `f × (p × T + 2(1 - p)) / (p × T)`; the high value uses the upper Wilson limit (z = 1.96) of `f`.

```python
def test_share_when_both_copies_mutated(): assert mutated_copy_share(80, 20, 0.8, 2)[0] == pytest.approx(1.0)
def test_share_when_one_of_two_mutated():
    share, high = mutated_copy_share(40, 60, 0.8, 2)
    assert share == pytest.approx(0.5) and high < 0.75
def test_few_reads_stay_undecided(): assert mutated_copy_share(2, 3, 0.8, 2)[1] >= 0.75
def test_single_copy_left_small_subclone(): assert mutated_copy_share(5, 95, 0.8, 1)[1] < 0.75
```

- [ ] **Step 2: Write failing answer tests,** one per line, using `make_profile` and hand-made `AnnotatedSet`s on TP53 unless stated. "LOH 2:0" means major 2, minor 0.

| Test | Input | Answer |
|---|---|---|
| deleted | total 0 over the gene, no file | `two_hits` |
| partly deleted | total 0 over half the gene | `likely` |
| loh + nonsense, 80/20 reads, purity 0.8, 2:0 | | `likely` |
| loh + nonsense, 40/60 reads, purity 0.8, 2:0 | | `possible` |
| loh + nonsense, no purity | | `likely`, share `None` |
| loh + nonsense, 0 alt and 0 ref reads | | `likely`, share `None` |
| loh over half, nonsense in the other half | | `possible` |
| loh, nonsense in the 5 kb flank | | `likely` |
| two nonsense 500 bases apart, 1:1 | | `possible` |
| two nonsense 10 bases apart, 1:1 | | `one_hit` |
| nonsense and uncertain missense 10 bases apart, 1:1 | | `one_hit` |
| loh + uncertain missense | | `uncertain` |
| two uncertain missense 500 bases apart, 1:1 | | `uncertain` |
| one uncertain missense, 1:1 | | `no_hit`, event kept |
| loh, no mutation, gene seen | | `one_hit` |
| 4 copies to 3 with alleles 2:1 | | `no_hit` (not a copy lost) |
| two nonsense 500 bases apart, no alleles | | `possible` |
| one nonsense, no alleles | | `cant_tell`, `copy_number_unknown` |
| total 1, no alleles, no mutation | | `cant_tell`, `copy_number_unknown` |
| gap inside the gene, 1:1 either side | | `cant_tell`, `copy_number_unknown` |
| alleles known for 70% of the genome, LOH at TP53 | | `cant_tell`, `copy_number_unknown` |
| loh, no file / VCF / no annotation | | `cant_tell`, matching reason |
| panel assay, no row for the gene, 1:1 | | `cant_tell`, `panel_may_not_cover` |
| exome assay, no row for the gene, 1:1 | | `no_hit` |
| failed QC, otherwise no hit | | `cant_tell`, `input_quality` |
| failed QC, loh + nonsense | | `likely` |
| KDM6A deleted; KDM6A LOH + nonsense | | `cant_tell`, `chromosome_x`; state and event kept |

- [ ] **Step 3: Run** `bash scripts/agent_check.sh tests tests/two_hit`. Expected: FAIL on import.
- [ ] **Step 4: Implement `rules.py`** in the order of spec §6-7. "Uncertain" re-runs the answer with every event counted, and applies when that gives `likely` or `possible`. A flank position takes the state of the nearest gene end.
- [ ] **Step 5: Run Step 3 again.** Expected: PASS.
- [ ] **Step 6: Commit** `feat(two-hit): one answer per tumour suppressor`.

### Task 3: Save the block, and the command line

**Files:**
- Modify: `src/onca/results.py`, `src/onca/evidence/build.py` (`run_analysis_with_evidence`), `src/onca/cli.py` (`analyse`), `src/onca/ui/routes_analyse.py` (near line 305), `docs/contracts/results.schema.json` (with `scripts/write_results_schema.py`)
- Test: `tests/test_analysis_two_hit.py`; extend `tests/ui/test_upload_mutations.py`, `tests/test_cli.py`

**Interfaces:**
- Consumes: `read_annotated`, `compute_two_hit`.
- Produces: `AnalysisResults.two_hit: TwoHitBlock | None = None`; `run_analysis_with_evidence(..., annotated: AnnotatedSet | None = None)`.

- [ ] **Step 1: Write failing tests:**
  - `test_block_saved_and_reloaded`: `read_results(write_results(...))` keeps an equal block.
  - `test_old_results_load`: a saved file without the key loads with `two_hit is None`.
  - `test_without_file_deleted_gene_still_answered`: state `without_mutations`, CDKN2A `two_hits`.
  - `test_subclonal_identical`: `results.subclonal` is equal with and without `annotated`.
  - `test_cli_and_upload_give_the_same_block` for the same MAF.
  - `test_reader_notes_are_kept` in `ingest_notes`.
- [ ] **Step 2: Implement.** Call `compute_two_hit` for every analysis, using the original profile. Both callers read the file with `read_annotated` right after `read_mutations`. Regenerate the schema.
- [ ] **Step 3: Run** `bash scripts/agent_check.sh tests tests/test_analysis_two_hit.py tests/test_cli.py tests/ui/test_upload_mutations.py tests/test_results_contract.py tests/test_analysis_subclonal.py`. Expected: PASS.
- [ ] **Step 4: Commit** `feat(two-hit): save the check with each analysis`.

### Task 4: Wording, status and report

**Files:**
- Create: `src/onca/two_hit_display.py`
- Modify: `src/onca/data/validation_status.json` (add `two_hit.likely`, `validated: false`, evidence "checks H1-H5 not run"); the module that places `subclonal_markdown` in the report; `src/onca/cli.py` (`_report`: one summary line)
- Test: `tests/test_two_hit_display.py`

**Interfaces:**
- Consumes: `AnalysisResults.two_hit`, `feature_validated`, `subclonal_display.LOW_OVERLAP`.
- Produces: `block_view(results) -> dict[str, object]`, `two_hit_markdown(results) -> str`, `cli_line(results) -> str`, `answer_status(gene, assay) -> str`, `ANSWER_WORDS: dict[Answer, str]`.

- [ ] **Step 1: Write failing tests:**
  - every fixed sentence of spec §8 appears word for word; the ClinVar one only when a ClinVar label decided an answer;
  - `test_two_hits_is_never_validated`, even when `two_hit.likely` is patched to validated;
  - `test_likely_validated_only_for_exome`, and not for a hotspot-only or partly deleted gene;
  - `test_loh_line_gives_copies_left`: "One parental copy lost; 2 copies of the other remain; no counted mutation found.";
  - `test_untested_share_is_said` when purity or reads are missing;
  - `test_filtered_hit_is_said`;
  - `test_not_stated_assay_caution`;
  - `test_low_overlap_caution_shown`;
  - `test_long_list_folds`: 26 "possible" genes fold, 25 do not;
  - `test_old_and_not_recomputed_never_say_no_hit`;
  - `test_no_policy_words`: `POLICY` finds nothing in any line except the fixed scope sentence and quoted ClinVar text.
- [ ] **Step 2: Implement, run the file, then commit** `feat(two-hit): wording, status and report section`.

### Task 5: Analysis page and key findings

**Files:**
- Modify: `src/onca/ui/views.py`, `src/onca/ui/templates/analysis.html` (after `#subclonal`), `src/onca/findings_display.py`, `src/onca/ui/templates/analyse.html` (label: "MAF or VCF with read depths; an annotated MAF also checks tumour suppressors")
- Test: `tests/ui/test_two_hit_block.py`; extend `tests/test_findings_display.py`

**Interfaces:** Consumes `block_view`. Produces finding ids `twohit_two_hits` and `twohit_likely`, and page section id `twohit`.

- [ ] **Step 1: Write failing tests:** the section shows all answer groups; the one-hit, no-hit and can't-tell groups are `<details>`; positions appear only inside a gene's `<details>`; a gene name from the file is HTML-escaped; the two key findings are separate, and absent when empty; an old analysis shows a "not available" line.
- [ ] **Step 2: Implement, run both files, then check the page in the browser** with a synthetic analysis, a dummy API key and a dead API address.
- [ ] **Step 3: Commit** `feat(two-hit): analysis page and key findings`.

### Task 6: Chat and report writer

**Files:**
- Modify: `src/onca/agent/summaries.py` (`AnalysisSummary.two_hit: list[str]`, `_two_hit_values`), `src/onca/agent/grounding.py` (`LINK_VALUE_PREFIXES` only), `src/onca/agent/report.py` (`VALUE_LINKS`, prompt), `src/onca/agent/chat.py` (prompt; `_rerun`)
- Test: `tests/agent/test_two_hit_chat.py`

**Interfaces:** Produces value ids `twohit:<GENE>` whose display is `ANSWER_WORDS[answer]`, for answers 1-4 and one-hit genes, and `twohit:count:<answer>`.

- [ ] **Step 1: Write failing tests** with the fake model:
  - `test_request_has_no_mutation_details`: the full outgoing request contains none of the position, bases, protein change, read counts or file name used in the fixture;
  - `test_claim_with_value_is_kept`: "TP53 is called {twohit:TP53}." survives and shows "two hits, likely";
  - `test_typed_answer_still_removed`: "TP53 has two hits." is removed as a number word;
  - `test_pathogenic_still_blocked`, and "labelled as damaging by ClinVar" kept;
  - `test_rerun_says_not_recomputed`: a re-run has state `not_recomputed` and no genes, including when a deletion cutoff is changed;
  - `test_prognosis_question_still_refused`.
- [ ] **Step 2: Implement.** Do not edit `POLICY` or `_NUMBER_WORDS`. In the comparison chat, leave the block out, as with `subclonal=False`.
- [ ] **Step 3: Run** `bash scripts/agent_check.sh tests tests/agent tests/ui/test_chat.py`, then commit `feat(two-hit): chat can answer from the check`.

### Task 7: Register the checks

**Files:** Create `docs/validation/two-hit-checks.md`.

- [ ] **Step 1: Write H1-H5** from spec §10 with exact definitions: sample choice (`independent_recount.choose_samples`, primary tumour, first 15 barcode characters); exclusions; strata (cancer type; purity thirds and mutation-count thirds, both within type); the TP53 comparison group; the H5 pair count; and what each result does to `two_hit.likely`.
- [ ] **Step 2: Stop for Harry's approval.** Record the approval and its commit in the file. Nothing in Task 8 runs before this.

### Task 8: Run the checks

**Files:**
- Create: `scripts/validation/two_hit_recount.py` (imports nothing from `onca.two_hit` or `onca.ingest.annotated`), `scripts/validation/two_hit_checks.py`
- Test: `tests/test_two_hit_checks_script.py`

**Interfaces:** `recount(maf_rows: pd.DataFrame, segments: pd.DataFrame, purity: float | None, genes: pd.DataFrame) -> pd.DataFrame` with columns `gene, answer`; `mantel_haenszel(tables: Sequence[tuple[int, int, int, int]]) -> tuple[float, float, float, float]` (odds ratio, low, high, one-sided p); `main(argv) -> int` writing `ONCA_DATA_DIR/validation/two_hit/summary.json`.

- [ ] **Step 1: Test on synthetic cohorts:** Mantel-Haenszel against a worked example; strata with an empty row are skipped; a planted disagreement is found by H1; a cohort where LOH is called everywhere **fails** H2's comparison; too few pairs gives "not enough data", not a pass.
- [ ] **Step 2: Have a different agent write the recount** from spec §5-7 only, without reading `src/onca/two_hit`.
- [ ] **Step 3: Run once,** filtering MC3 to panel genes in one streaming pass (about 20 seconds when tried) and splitting tumours over processes. Report every result, passed or failed. No mark changes.
- [ ] **Step 4: Update `validation_status.json`** only as Task 7's file says. Harry confirms any "validated" label.
- [ ] **Step 5: Commit** `test(two-hit): registered checks and their results`.

### Task 9: Finish

- [ ] **Step 1:** Update `README.md`, `docs/methods-and-changes-log.md` and `docs/agent-notes.md`; include the note that deep-deletion calls are not validated.
- [ ] **Step 2:** `bash scripts/agent_check.sh full`. Expected: all pass, lint clean.
- [ ] **Step 3:** Code reviewer and science adviser on the whole branch; at most two rounds of fixes.
- [ ] **Step 4:** Ask Harry about merging and pushing.
