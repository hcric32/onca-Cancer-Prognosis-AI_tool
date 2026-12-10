# Onca Traceable Report Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Rebuild the report so that every finding shows its genome location, figure and evidence. Fragile calls go up front, and the model writes only a short Summary and a Bottom line, each linked to findings.

**Architecture:** A new deterministic module (`src/onca/findings_display.py`) turns the evidence bundle into grouped finding entries and an "assumptions" block. `report.py` drops the model's genome-state, comparison and caveats sections, asks for `summary | direction` claims that must link to a finding, and renders `report.md` and a new `report.html` (via Jinja) from one ordered structure. The bundle becomes required: it is rebuilt from the stored input when missing or stale.

**Tech Stack:** Python 3.12, pydantic, Jinja2 (already a dependency), FastAPI (browser), pytest. The environment is pixi inside WSL (`/mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca`, pixi at `~/.pixi/bin/pixi`).

**Spec:** `docs/superpowers/specs/2026-12-10-onca-traceable-report-design.md`. Read it before starting any task.

## Global Constraints

- **No method or number changes.** Only display, report structure and the report's model contract change.
- **Grounding.** Slots, the no-digits rule, the policy filter (`POLICY` in `grounding.py`), pseudonymisation and the egress audit are unchanged. Never weaken `POLICY`.
- **What the model receives.** The model gets the finding list through the existing `OutboundPayload.index` (`build_index(bundle)`, as the chat does). No new egress fields.
- **Fixed closing line of the direction section**, verbatim: `This is evidence from one sample, not a forecast. Research use only.`
- **Section titles**, verbatim:
  - `Summary`
  - `Bottom line: what the evidence suggests about direction`
  - `Calls that depend on assumptions`
  - `Findings by genome location`
  - `Evolution path`
  - `Input quality`
  - `Limits of this analysis`
  - `Validation checks`
  - `Methods`
- **Empty assumptions block**, verbatim: `No call changed under the sensitivity checks.`
- **Figure names** (number → name):
  - 1 `genome-wide copy number`
  - 2 `arm map`
  - 3 `regions`
  - 5 `evolution path`
  - 6 `evolution map`
  - 7 `arm bars`
  - 8 `type panel`
  - 9 `SNV clonality`
- **Figure references** are text only, e.g. `Figure 3 (regions)`. The browser turns them into links to `/analysis/{name}/charts`. The markdown has no file links. The report never checks whether figure files exist.
- **Determinism.** Everything except the model's two sections is identical across runs on the same `results.json` and bundle.
- **Formatting.** Never run `pixi run ruff format`. Use `.pixi/envs/default/bin/ruff format <files>` or `pixi run lint` (check only). After each task, run `git status` and `git checkout -- docs/superpowers/plans` if plan docs were reformatted.
- **Test commands** run inside WSL: `wsl bash -lc 'export PATH=$HOME/.pixi/bin:$PATH; cd /mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca && pixi run pytest <args>'`. When calling from Git Bash, put this in a script file, because Git Bash expands `$PATH` too early.
- **No paid model calls** without Harry's go-ahead. Task 8's report eval is the only one.

## Logged for later (from Claude Science's review, 2026-12-10; not in this plan)

- **Borderline for ploidy-scaled cutoffs** is measured in copies (+0.20), not ploidy units (0.10), so these genes are not flagged borderline. This is a method change and needs its own decision.
- **The region count** ("5 amplification regions" and its percentile) counts an arm-level gain as an amplification region. Separating broad from focal is a method change.
- **`fig3.png`:** chr6 gene labels overlap.
- **Per-region zoom figure** with panels: copy number with cutoff and genes; allele state; the effect of ploidy.

## Review Focus

1. **A tumour with no arm or region calls** (flat profile): Findings show only the Genome-wide group plus the "No arm, region or named gene called on: …" line, and the assumptions block shows the empty sentence. Pinned in Task 1 and Task 2.
2. **A finding with `status != "ok"`** (skipped, failed or withheld tool, e.g. LOH without allele data): its entry shows the refusal reason, no figure and no ⚠, and never crashes on missing margin or threshold. Pinned in Task 1.
3. **A model claim that cites only glossary or `r` references and no linkable item**: it is removed with reason `no link to a finding` and listed in the removed count. It is never silently dropped. Pinned in Task 3.
4. **Model text with `<`, `&` or `"` reaching the HTML**: it is escaped (Jinja autoescape on), and no raw HTML from the model is rendered. Pinned in Task 6.
5. **`onca report` on an analysis with a stale bundle and no `--input`**: it exits 1 with a message naming `--input`, writes no files and makes no model call. Pinned in Task 7.

---

### Task 1: Finding entries, grouped by genome location

**Files:**
- Create: `src/onca/findings_display.py`
- Modify: `src/onca/evidence/explain.py` (make the helpers the entries reuse public; keep `format_compact` output unchanged)
- Test: `tests/test_findings_display.py`

**Interfaces:**
- Consumes: `EvidenceBundle`, `Finding` (`onca.evidence.model`); `validation_word`, `format_compact` internals (`onca.evidence.explain`); `AnalysisResults.subclonal` and `subclonal_markdown` data (`onca.subclonal_display`).
- Produces:

```python
FIGURE_NAMES: dict[int, str]                     # the Global Constraints table
ARM_SCALE_SHARE: float = 0.9                     # region covering >= 90% of one arm is flagged

def figure_text(n: int) -> str                   # "Figure 3 (regions)"
def figures_for(finding_id: str) -> list[int]    # spec 5.2 table; [] for unknown kinds

class GeneTrace(BaseModel):
    symbol: str; chromosome: str; start: int; end: int
    copy_number: float; state: str; segment_ids: list[str]

class FindingEntry(BaseModel):
    finding_id: str          # bundle id, or "subclonal"
    title: str               # bold title, e.g. "6p gain", "Amplified region"
    location: str            # "chr6:39,681-57,330,015", "6p (arm)" or "genome-wide"
    figures: list[int]
    evidence: str            # key evidence: measured value, cutoff, margin, borderline
    status: str              # "validated" | "not validated" | "not validated: <reason>"
    fragile: str | None      # "depends on assumptions: changes at ploidy 2.00, ploidy 2.10"
    arm_scale: str | None    # "spans 97% of 6p: an arm-level gain at this ploidy, not a focal amplification"
    detail: list[str]        # rule text, segment ids + evidence file, sensitivity tested, finding id
    genes: list[GeneTrace]   # named genes (regions only)

class FindingGroup(BaseModel):
    key: str                 # "genome" or a chromosome name ("6", "X")
    title: str               # "Genome-wide" or "Chromosome 6"
    entries: list[FindingEntry]

class FindingsView(BaseModel):
    groups: list[FindingGroup]
    quiet_chromosomes: list[str]      # chromosomes with no arm, region or named gene called

def build_findings(bundle: EvidenceBundle, results: AnalysisResults) -> FindingsView
def top_cin(findings: Sequence[Finding]) -> list[Finding]   # moved from report.py (_top_cin), same behaviour
```

**Rules:**
- **Genome-wide group, in this order:** ploidy, purity, wgd, fga, wgii, loh_fraction, homdel_fraction, aneuploidy_score, `top_cin`, then subclonal (from `results.subclonal`; omitted when no mutation file was given).
- **Chromosome groups:** natural order. Each holds gained or lost arm findings, then region findings.
- **Genes:** amplified or deep-deleted panel genes are named only through their region's `genes` list. A gained or lost arm's evidence ends `; N panel genes at <state>`, and its `detail` lists those genes. A gene belongs to the arm whose span (from `bundle.tables["arms"]`) contains its midpoint.
- **Arm-scale flag:** set only for amplification regions with overlap ÷ arm length ≥ `ARM_SCALE_SHARE`. The percentage is shown rounded to a whole number.
- **Region entries show the named genes' copy number next to the peak,** so a peak from a gene-free segment is not read as the genes' level: `peak copy number 6.00; named genes at 4.00 (cutoff 3.80, margin +0.20)`. (Claude Science review: the 6.0 peak sat next to genes at 4.0.)
- **The arm-scale text carries the genes' level and cutoff:** `spans 98% of 6p: an arm-level gain to 4.00 copies at this ploidy (cutoff 3.80), not a focal amplification`.
- **`status != "ok"`:** the entry's evidence is the refusal (`"<status> — <reason>"`), with `figures=[]`, `fragile=None` and `detail=[]`.

- [ ] **Step 1: Write the failing tests** in `tests/test_findings_display.py`. Bundles come from `run_analysis_with_evidence(busy_profile(), default_tools(FakeBackend()))` (see `tests/agent/test_report.py:336`). Edit findings with `model_copy` to force cases.

```python
def test_genome_wide_group_comes_first_in_fixed_order(): ...
    # view.groups[0].key == "genome"; ids start ["ploidy", "purity", "wgd", ...]
def test_chromosome_groups_hold_arm_then_region_entries(): ...
def test_quiet_chromosomes_listed_and_not_grouped(): ...
def test_region_entry_names_genes_with_trace_rows(): ...
    # entry.genes[i].segment_ids == region's segment_ids; GeneTrace fields from genes table
def test_arm_entry_counts_gained_or_lost_genes(): ...   # evidence endswith "panel genes at loss"
def test_figures_and_figure_text():
    assert figure_text(3) == "Figure 3 (regions)"
    assert figures_for("arm:6p") == [2, 7] and figures_for("region:amplification-6-1") == [3]
    assert figures_for("wgd") == [1] and figures_for("cin:CX1") == [8]
def test_fragile_entry_names_changed_at(): ...          # force changed_at=["ploidy 2.00"]
def test_arm_scale_flag_on_amplification_covering_arm(): ...  # region spanning >= 90% of an arm
def test_no_arm_scale_flag_on_focal_region(): ...
def test_refused_finding_entry_has_reason_no_figure(): ...    # status="skipped"
def test_flat_profile_has_only_genome_group(): ...      # Review Focus 1
def test_status_word_replaces_inline_tags(): ...        # no "(not validated)" in evidence text
def test_build_findings_is_deterministic(): ...         # two calls -> equal model_dump_json()
```

- [ ] **Step 2: Run the tests and check they fail.** Run `pixi run pytest tests/test_findings_display.py -q`. Expected: ImportError for `onca.findings_display`.
- [ ] **Step 3: Implement `findings_display.py`** to the interfaces above. Reuse `explain.py` for the measured text, margin text and sensitivity text: promote `_compact_measured`, `_margin_text` and `_compact_sensitivity` to public names, keeping thin private aliases if other callers use them, so `format_compact` output is byte-identical.
- [ ] **Step 4: Run this test file, plus `tests/evidence/test_explain.py`.** Expected: all pass.
- [ ] **Step 5: Commit** with message `feat(report): finding entries grouped by genome location`.

### Task 2: Calls that depend on assumptions

**Files:**
- Modify: `src/onca/findings_display.py`, `src/onca/evidence/sensitivity.py` (label only)
- Test: `tests/test_findings_display.py`, `tests/evidence/test_sensitivity.py`

**Interfaces:**
- Consumes: `FindingsView` and `build_findings` from Task 1.
- Produces:

```python
NO_ASSUMPTIONS = "No call changed under the sensitivity checks."
class AssumptionLine(BaseModel):
    text: str
    finding_ids: list[str]
def assumption_lines(bundle: EvidenceBundle, results: AnalysisResults) -> list[AssumptionLine]
```

**Rules:**
- **Which findings:** those with `status == "ok"` and either a non-empty `sensitivity.changed_at` or `borderline is True`.
- **Gene findings inside a listed region are folded into that region's line.** They are named as "including the N amplified genes on <arm>". They never get their own line.
- **Regions with an identical `changed_at` tuple merge into one line.** Template: `"{n} amplification regions ({chr4, chr6 ×2, …}), including …, are no longer called at {ploidy 2.00 or 2.10} (Onca's estimate: {ploidy display})"`. The "Onca's estimate" clause is added only when a condition starts with `ploidy`.
- **Any other changed finding:** `"{title}: changes at {conditions}"`.
- **Borderline without change:** `"Borderline: {title} (margin {margin text})"`.
- **Order:** region lines, then other changes, then borderline. Within each, keep the bundle's order.
- **Ploidy labels must not round a tested value onto a cutoff.** Change the label made in `src/onca/evidence/sensitivity.py::_grid` from `f"ploidy {display('ploidy', ploidy)}"` to `f"ploidy {d:+.2f} ({ploidy:.4f})"`, e.g. `ploidy +0.10 (2.0001)`. (Claude Science review: "ploidy 2.00" was tested at 2.00007, and at exactly 2.00 the call holds.) The assumption line then reads `… are no longer called if ploidy is raised by 0.10 or 0.20 (tested at 2.0001 and 2.1001; Onca's estimate 1.9001)`. Update tests in `tests/evidence/test_sensitivity.py` that pin the old label. Only the label string changes, in newly built bundles; no method or call changes.

- [ ] **Step 1: Write the failing tests.**

```python
def test_regions_with_same_change_merge_into_one_line(): ...
    # text contains "2 amplification regions", "no longer called at ploidy 2.00", "Onca's estimate"
def test_genes_in_listed_region_are_folded_not_listed(): ...
    # no line's finding_ids is only a gene id; region line's finding_ids include the gene ids
def test_other_finding_change_line(): ...      # "Aneuploidy score: changes at arm.altered_fraction 75%"
def test_borderline_line(): ...
def test_ploidy_label_shows_shift_and_four_decimals(): ...  # "ploidy +0.10 (" in tested labels
def test_no_changes_gives_empty_list(): ...    # renderer shows NO_ASSUMPTIONS (Task 4)
```

- [ ] **Step 2: Run the tests and check they fail** (NameError).
- [ ] **Step 3: Implement `assumption_lines`.**
- [ ] **Step 4: Run the tests and check they pass.**
- [ ] **Step 5: Commit** with message `feat(report): calls that depend on assumptions`.

### Task 3: Grounding — a report claim must link to a finding

**Files:**
- Modify: `src/onca/agent/grounding.py`
- Test: `tests/agent/test_grounding.py`

**Interfaces:**
- Produces:

```python
RULESET_VERSION = "6"
NO_LINK = "no link to a finding"            # added to REMOVAL_REASONS
LINK_VALUE_PREFIXES = ("typepanel:", "subclonal:", "evolution.")

@dataclass(frozen=True)
class GroundingContext:
    ...existing fields...
    finding_ids: frozenset[str] = frozenset()
    require_link: bool = False
    # citable now also includes finding_ids

def linkable(citation: str, ctx: GroundingContext) -> bool
    # citation in ctx.finding_ids, or a value id in ctx.values starting with LINK_VALUE_PREFIXES
```

**Rule:** in `_check`, after the existing citation checks, when `ctx.require_link` is set and no citation is `linkable`, return `(NO_LINK, None)`. Finding IDs are citations only. They are never slots and never carry a validation status in `render_claim`; the cited finding's validation reaches the line through Task 4's closing label. Chat contexts keep `require_link=False`, so their behaviour is unchanged.

- [ ] **Step 1: Write the failing tests.**

```python
def test_finding_id_is_citable_when_given(): ...
def test_claim_without_link_removed_when_required():
    ctx = _ctx({"a": ("1.0", True, False)}, finding_ids=frozenset({"arm:6p"}), require_link=True)
    assert check_claim(c("A is {a}.", ["a"]), ctx) == NO_LINK
def test_typepanel_subclonal_evolution_values_count_as_links(): ...
def test_glossary_only_citation_is_not_a_link(): ...           # Review Focus 3
def test_chat_context_unchanged_without_require_link(): ...
```

(Extend the test file's `_ctx` helper with keyword passthrough if needed.)

- [ ] **Step 2: Run the tests and check they fail.**
- [ ] **Step 3: Implement.** Bump `RULESET_VERSION` to `"6"`. Update any test pinning `"5"`.
- [ ] **Step 4: Run `tests/agent/test_grounding.py` and `tests/agent/test_grounding_closing.py`.** Expected: all pass.
- [ ] **Step 5: Commit** with message `feat(grounding): report claims must link to a finding (ruleset 6)`.

### Task 4: The report — new contract, order and limits

**Files:**
- Modify: `src/onca/agent/report.py`
- Modify: `src/onca/evolution/display.py`, `src/onca/type_panel_display.py` (the spec 5.6 clean-ups only)
- Test: `tests/agent/test_report.py`, `tests/evolution/test_display.py`, `tests/test_qc_display.py`, `tests/test_type_panel_display.py`

**Interfaces:**
- Consumes: `build_findings`, `assumption_lines`, `figure_text`, `top_cin`, `NO_ASSUMPTIONS` (Tasks 1-2); `NO_LINK` and `GroundingContext(finding_ids=..., require_link=True)` (Task 3); `build_index` (`onca.agent.index`).
- Produces:

```python
ReportSection = Literal["summary", "direction"]
SECTION_TITLES = {"summary": "Summary",
                  "direction": "Bottom line: what the evidence suggests about direction"}
DIRECTION_CLOSING = "This is evidence from one sample, not a forecast. Research use only."
class RenderedLink(BaseModel): finding_id: str; label: str      # label e.g. "6p region, Fig 3"
class Report(BaseModel): ...existing fields... evidence_sha256: str  # sha256 of bundle.model_dump_json(), hex
    # claims keep RenderedClaim; links are derived at render time from citations
def report_context(results, bundle: EvidenceBundle) -> tuple[AnalysisSummary, list[GlossaryEntry], GroundingContext]
    # ctx.labels="closing_line", finding_ids from bundle, require_link=True
class ReportAgent:
    def generate(self, results: AnalysisResults, bundle: EvidenceBundle) -> Report
        # payload = OutboundPayload(analysis=summary, glossary=glossary, index=[build_index(bundle)])
def claim_links(claim: RenderedClaim, view: FindingsView, results: AnalysisResults) -> list[RenderedLink]
def report_limits(results: AnalysisResults) -> list[str]
def report_document(report: Report, results: AnalysisResults, bundle: EvidenceBundle) -> ReportDocument
def render_markdown(report: Report, results: AnalysisResults, bundle: EvidenceBundle) -> str
```

**`ReportDocument`** is a pydantic model holding the ordered, fully rendered pieces, so that Task 6's HTML reads the same thing the markdown does:
- header lines;
- summary items and direction items, each with text, links, and a closing unvalidated label;
- `assumptions: list[AssumptionLine]`;
- `findings: FindingsView`;
- evolution lines, panel lines, input-quality lines, limits, validation checks, methods, footer.

**Rules:**
- **Order** exactly as spec 5.1.
- **Header** includes `verdict_line(results.qc)` followed by ` (table under Input quality)`.
- **Model lines.** Each line is rendered as `text` + ` [link labels joined by "; "]`. With `closing_line` labels, a line whose `unvalidated` is non-empty ends `(rests on unvalidated calls: <names>)`. There is at most one label per line.
- **Direction section** always ends with `DIRECTION_CLOSING`, even when empty, after `EMPTY_SECTION`.
- **`REPORT_SYSTEM` is rewritten:**
  - The two sections only.
  - Every claim cites at least one finding ID from `index` (or a `typepanel:`, `subclonal:` or `evolution.` value).
  - The reader is "a scientist checking their own data", replacing "wet-lab cancer biologist who is not a bioinformatician".
  - The direction brief lists the four strands of spec 5.4, with "evidence of" / "consistent with" wording, at most 4 lines, and the summary at most 5 lines.
  - All existing bans and formatting rules stay word for word.
- **`report_limits`** replaces `_split_caveats`. Start from `deterministic_caveats(results)`, then:
  - drop known-biology lines (they go to Validation checks, as now);
  - drop quality and evolution lines, as `_split_caveats` does now;
  - collapse every per-tool validation line (those built from `NOT_VALIDATED_NOTE`, `OUTSIDE_VALIDATED_INPUT_NOTE` and `gene_cn_call_note()`) into one line: `Not validated: <tool titles joined by ", ">; details under Methods and in results.json.`;
  - key deduplication on (tool, caveat source), not on string similarity.

  The model writes no caveats.
- **Old Evidence section** (`_evidence_lines`, `EVIDENCE_*`) is removed: the findings replace it.
- **Clean-ups (spec 5.6):**
  - `evolution_markdown`: when `r.message` already starts with `Evolution path`, don't prefix it again.
  - `evolution_line` for a placed reading: `({n} validated events counted; {m} timed events shown below)`.
  - `differs_summary`: when it reports validated-only counts and `departure_rows(r)` is non-empty, the list heading becomes `Timing unlike its type (including events not yet validated):`.

- [ ] **Step 1: Write the failing tests** in `tests/agent/test_report.py`. Use a bundle from `run_analysis_with_evidence`. Replace the tests that pin the old sections, order, `EVIDENCE_TITLE` and `_split_caveats`.

```python
def test_report_order_matches_spec(): ...
    # "## " headings in this order: Summary, Bottom line..., Calls that depend on assumptions,
    # Findings by genome location, Evolution path, Comparison with TCGA ..., Input quality,
    # Limits of this analysis, Validation checks, Methods
def test_direction_section_ends_with_closing_line_even_when_empty(): ...
def test_model_line_carries_finding_links_and_one_label(): ...
    # rendered line contains "[" + figure-bearing label + "]" and at most one "(rests on unvalidated"
def test_schema_offers_only_summary_and_direction(): ...
def test_payload_carries_index_not_new_fields(): ...   # fake model sees "index" in request JSON
def test_validation_notes_collapse_to_one_limits_line(): ...
def test_no_assumptions_sentence_when_none_change(): ...
def test_report_document_deterministic_except_model_text(): ...
```

  Add to `tests/evolution/test_display.py`:
  - `test_unavailable_message_not_prefixed_twice`
  - `test_placed_line_names_count_basis`
  - `test_departure_list_heading_when_counts_validated_only`

- [ ] **Step 2: Run the tests and check they fail.**
- [ ] **Step 3: Implement.** Update `commands.py` and `routes_report.py` call sites to pass the bundle. Task 7 makes the bundle guaranteed; until then a missing bundle raises `ReportError("No evidence bundle for this analysis.")`.
- [ ] **Step 4: Run the full suite** with `pixi run test -q`. Expected: all pass, after updating tests that pinned the old structure (list each updated test in the commit body).
- [ ] **Step 5: Run `pixi run lint`.** Expected: clean.
- [ ] **Step 6: Commit** with message `feat(report): summary and bottom line linked to findings; new order and limits`.

### Task 5: Check on the two real examples (no model call)

**Files:**
- Create: `scripts/render_report_offline.py` (renders `report.md` and `report.html` from an existing `report.json`, `results.json` and bundle, with no model call; it is kept as a dev tool)

**Interfaces:**
- Consumes: `report_document`, `render_markdown` (Task 4); `render_html` once Task 6 exists (the script renders markdown only until then).

The existing `report.json` files hold old-section claims (`genome_state` and so on). The script keeps only `summary` claims, re-grounds them against the Task 4 context and drops the rest. This is a structural check, not a model test.

- [ ] **Step 1: Write the script**: `python scripts/render_report_offline.py <analysis_dir> <out_dir>`.
- [ ] **Step 2: Run it** on `~/onca-data/analyses/PCAWG-liver-eb1792ee-subclonal` and `~/onca-data/analyses/TCGA-3C-AAAU-demo`, with output to `~/onca-data/scratch/report-check/<name>/`. Expected:
  - Liver: the assumptions block has one line naming 5 amplification regions and the 21 amplified genes on 6p, at ploidy 2.00 / 2.10. The chr6 amplified-region entry carries the arm-scale flag on 6p. The flat-coverage line names the quiet chromosomes.
  - Demo: the Evolution path section shows the count basis. The chr12 and chr11 regions name MDM2/FRS2/HMGA2 and CCND1/FGF19/FGF3/FGF4/PAK1. No line has more than one validation label.
- [ ] **Step 3: Paste both outputs' Findings and assumptions sections into the task report for Harry.** Fix anything wrong in Tasks 1, 2 or 4 before moving on.
- [ ] **Step 4: Commit** the script with message `chore: offline report render for structural checks`.

### Task 6: HTML report and browser page

**Files:**
- Create: `src/onca/agent/report_template.html` (Jinja, autoescape on)
- Modify: `src/onca/agent/report.py` (`render_html`, `write_report`)
- Modify: `src/onca/ui/routes_report.py`, `src/onca/ui/templates/report.html`
- Modify: `pyproject.toml` (only if needed so the template ships as package data)
- Test: `tests/agent/test_report.py`, `tests/ui/test_report_routes.py` (or the existing browser report test file; find it with `grep -rl report_page tests/ui`)

**Interfaces:**
- Consumes: `ReportDocument` (Task 4).
- Produces:

```python
def render_html(doc: ReportDocument, figure_href: Callable[[int], str] | None = None) -> str
    # a full HTML document; with figure_href, "Figure N (name)" becomes <a href=figure_href(N)>
def write_report(report, results, out_dir, bundle) -> tuple[Path, Path, Path]   # md, json, html
```

**Rules:**
- Each finding's `detail` and `genes` (as a table: Gene, Position, Segments, Copy number, State) sit inside `<details><summary>Detail</summary>…</details>`.
- The ⚠ fragile line and the arm-scale line are visible without expanding.
- The CLI writes `report.html` with `figure_href=None`.
- The browser page reads `report.json`, `results.json` and the bundle, then renders `render_html(doc, figure_href=lambda n: f"/analysis/{name}/charts#fig{n}")` into the page. It keeps the "Download report.md" button.
- A report folder without a `report.html` (written before this change) keeps showing `report.md` in the `<pre>` box.

- [ ] **Step 1: Write the failing tests.**

```python
def test_html_folds_detail_and_shows_fragile_line(): ...
def test_html_escapes_model_text():          # Review Focus 4
    # a claim text containing "<b>&" renders as "&lt;b&gt;&amp;"
def test_html_figure_links_only_with_href(): ...
def test_write_report_writes_three_files(): ...
def test_browser_shows_rendered_report_and_old_reports_as_text(): ...
```

- [ ] **Step 2: Run the tests and check they fail.**
- [ ] **Step 3: Implement.** Use `jinja2.Environment(loader=PackageLoader("onca.agent"), autoescape=True)`. Keep the CSS small and inline in the template.
- [ ] **Step 4: Run the tests, `pixi run test -q` and `pixi run lint`.** Expected: all pass, lint clean.
- [ ] **Step 5: Re-run Task 5's script** so it also writes HTML. Open `~/onca-data/scratch/report-check/PCAWG-liver-eb1792ee-subclonal/report.html` and check that the details fold.
- [ ] **Step 6: Commit** with message `feat(report): HTML report with folded evidence; browser shows it`.

### Task 7: The bundle is required — rebuild or refuse

**Files:**
- Modify: `src/onca/agent/commands.py` (`report_command`, `_load_evidence`)
- Modify: `src/onca/ui/routes_report.py` (`_load_evidence`, `_write`)
- Test: `tests/agent/test_commands.py`, the browser report route tests

**Interfaces:**
- Consumes: `read_bundle`, `write_bundle`, `EvidenceError` (`onca.evidence.bundle`); `rebuild_evidence` (`onca.evidence.build`); `load_matching_profile` (`onca.agent.sessions`); `stored_input(settings, name)` (`onca.ui.chat`); `default_tools()`.
- Produces:

```python
def ensure_bundle(results_path: Path, results: AnalysisResults, input_file: Path | None) -> EvidenceBundle
    # in src/onca/evidence/bundle.py or a new src/onca/evidence/ensure.py
    # read_bundle; on missing/stale/damaged and input_file given: rebuild_evidence + write_bundle, return it
    # otherwise raise EvidenceError with the fixed message below
NEEDS_INPUT = ("No usable evidence for this analysis ({why}). Re-run with --input <segments file> "
               "so Onca can rebuild it.")
```

**Rules:**
- **CLI.** `onca report` gains `--input PATH`. `ensure_bundle` runs before `ReportAgent.generate`, so a failure means no model call, no audit entry and no files.
- **Browser.** It passes `stored_input(settings, entry.name)`. With no stored input, the job fails with the same message, worded for the page as `attach the segments file on the analysis page` (follow `_page_off_note` in `ui/chat.py`).
- **Comments.** Update the comments in `commands.py`, `routes_report.py` and `write_report` that say the bundle is read only after the model call.

- [ ] **Step 1: Write the failing tests.**

```python
def test_report_with_stale_bundle_and_no_input_exits_without_model_call(): ...  # Review Focus 5
    # exit code 1; "--input" in stderr; FakeModel saw 0 requests; no report.md written
def test_report_rebuilds_bundle_from_input(): ...
def test_input_that_does_not_match_is_refused(): ...
def test_browser_report_rebuilds_from_stored_input(): ...
def test_browser_report_without_stored_input_fails_with_page_message(): ...
```

- [ ] **Step 2: Run the tests and check they fail.**
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run `pixi run test -q` and `pixi run lint`.** Expected: all pass, lint clean.
- [ ] **Step 5: Commit** with message `feat(report): require the evidence bundle; rebuild from input or refuse`.

### Task 8: Eval, examples and log

**Files:**
- Modify: `tests/agent_eval/checks.py`, `tests/agent_eval/test_agent_eval.py`, `tests/agent_eval/cases.py`: the new sections, the link rule, and `reground` using `report_context(results, bundle)`
- Modify: `docs/methods-and-changes-log.md`

- [ ] **Step 1: Update the eval code.**
  - Each case builds its bundle with `run_analysis_with_evidence`.
  - Checks assert that every kept claim has at least one link.
  - Checks assert that the direction section has at most 4 lines, the summary at most 5, and that `DIRECTION_CLOSING` is present.
  - The existing policy, digit and leak checks stay.
  - Run `pixi run pytest tests/agent_eval/test_checks.py -q` (free, no model). Expected: pass.
- [ ] **Step 2: STOP and ask Harry for the go-ahead** for the paid report eval (about US$7.50; `pixi run pytest -m llm tests/agent_eval/test_agent_eval.py -v -s`). Run it only after he says yes, and report its result as-is.
- [ ] **Step 3: With Harry's go-ahead, run the real report on both examples.** Run `onca report <results.json> --input <segments>`, with the stored inputs under `~/onca-data/ui/inputs/<name>/`. Show Harry both `report.md` files.
- [ ] **Step 4: Add a methods-log entry** dated the day of the work. It covers:
  - the new structure;
  - ruleset 6 (`no link to a finding`);
  - `ARM_SCALE_SHARE = 0.9` (a display flag; no method change);
  - the closing-line wording change and its reason;
  - the rebuild-or-refuse rule;
  - the check results.
- [ ] **Step 5: Run `pixi run lint` and `pixi run check-files`, then commit** with message `test(eval): report eval for the traceable report; methods log`.
