# Onca traceable report — design

Date: 2026-12-10 · Status: for Harry's approval (builder check done) · Approach: A (chosen by Harry 2026-12-10)

## 1. Intent and why

Harry reviewed the report for the PCAWG liver example (`~/onca-data/analyses/PCAWG-liver-eb1792ee-subclonal`). Its main problem: **it says what was found, but a reader can't tell where a finding came from, either in the genome or in the data.** The evidence exists (`evidence/findings.json` holds, for each finding, its rule, cutoff, margin, sensitivity result and the segment IDs behind it), but it sits in a list at the bottom of the report, unlinked to the model's sentences, which cite internal IDs (`r4`, `gene_cn.amplified`).

The report must be rebuilt around traceability. Every finding shows:

- its **genome location** (chromosome, arm, or coordinates);
- the **figure** that shows it;
- the **evidence** behind it (segments, cutoff, margin).

Also:

- **Fragile calls up front.** In the liver example, all five amplification regions (and the 21 "amplified" genes on 6p) disappear if ploidy is set to 2.00 rather than Onca's estimate of 1.90. A reader must see that without digging.
- **A short bottom line** on what the findings suggest about the tumour's direction, framed as evidence, never as prognosis.
- **Fewer caveats and less repetition.**

**Tie to Onca's purpose** (CN events → tumour direction → aggression and resistance): the findings are the CN events, each traceable; the bottom line gathers the evidence bearing on direction (instability burden, clonal diversity, divergence from the type's path, altered genes); the fragile-calls block stops a reader building on a call that depends on an assumption.

**Reader.** The scientist who supplied the data. The report is their one place to see everything quickly and check it. It is not for patients (Harry, 2026-12-10).

## 2. Goals

1. Every finding in the report has a location, a figure and an evidence line, built by Onca from the evidence bundle (no model involved).
2. A "Calls that depend on assumptions" block near the top lists every finding whose call changes under the sensitivity checks, and what it changes at.
3. The model writes only two short sections, a Summary and a Bottom line, and every line links to the findings it rests on.
4. Each caveat appears once. Validation status is a field on each finding, not a tag repeated through sentences.
5. The browser shows a rendered report: detail folded away, figures linked. The markdown file carries the same content in plain form.
6. Same inputs → identical deterministic sections (everything except the model's two sections), for the later independent check.

## 3. Non-goals and anti-goals

**Non-goals (this stage):** new methods or numbers; driver context for genes (roadmap item 3); evolution for undoubled tumours (item 1); "associated with" literature lines (open item 5, still Harry's to decide); per-region zoom figures; changes to the chat.

**Anti-goals (a failure even if it works):**
- Any wording of prognosis, outlook, resistance, treatment, or "aggressive/dangerous". The existing policy filter stays as it is.
- The model writing a number or a finding that Onca didn't build.
- A finding with no route back to its data.
- The report getting longer overall. A scientist should be able to scan it in a few minutes.

## 4. Approaches (chosen: A)

| | How | Gains | Costs |
|---|---|---|---|
| **A (chosen)** | Onca builds every finding entry from the evidence bundle, grouped by genome location; the model writes only the Summary and Bottom line, each line linking finding IDs | traceable by construction; repetition removed; deterministic and reproducible | less prose explanation; report eval reworked |
| B | Keep the model's four sections; add a trace line under each statement | least rework | repetition and caveat sprawl stay; long trace lines for 21-gene sentences |
| C | A, plus 1-2 model sentences of interpretation per finding | more explanation | more model text to ground, more cost, repetition creeps back |

Harry chose A on 2026-12-10: the reader is a scientist who wants to check quickly, and the purpose is carried by the Bottom line, which A keeps as model-written and linked to its evidence.

## 5. The design

### 5.1 Report order

1. **Header:** sample, cancer type, build, Onca version, research use only, plus the one-line input-quality verdict ("Input quality: passes", with a pointer to the table in section 8).
2. **Summary** (model, at most 5 lines): what was found.
3. **Bottom line: what the evidence suggests about direction** (model, at most 4 lines, see 5.4), ending with a fixed line: "This is evidence from one sample, not a forecast. Research use only." (The first wording, "not a prediction of outcome", trips Onca's own policy filter, so it was changed while planning.)
4. **Calls that depend on assumptions** (Onca, see 5.3). Omitted with a one-line "No call changed under the sensitivity checks" when empty.
5. **Findings by genome location** (Onca, see 5.2).
6. **Evolution path** (Onca, the existing section, cleaned up, see 5.6).
7. **Comparison with TCGA <type>** (Onca, the existing type panel).
8. **Input quality** (Onca, the existing check table).
9. **Limits of this analysis** (Onca, deduplicated caveats, see 5.5).
10. **Validation checks**, **Methods**, footer (as now).

The model's old `genome_state`, `reference_comparison` and `caveats` sections are removed: Onca's findings, panel and limits replace them.

### 5.2 Finding entries

**Grouping.** "Genome-wide" first: ploidy, purity, doubling, fraction altered, wGII, LOH, homozygous-deletion share, aneuploidy score, top 3 CIN signatures, subclonal evidence. Then one group per chromosome in order (1, 2, … 22, X), holding that chromosome's arm calls, regions and named genes. Chromosomes with nothing called are left out. One line at the end says so: "No arm, region or named gene called on: 3, 5, 7 …".

**Which genes are named.** Genes with state amplification or deep deletion are named. For gain or loss, the entry gives the count of panel genes affected on that arm, with the list in the folded detail. Driver context (roadmap item 3) will later decide which gained or lost genes deserve naming.

**One entry** (markdown form; segment IDs, coordinates and rule text below are illustrative, the real ones come from the bundle):

```
- **6p gain** · chr6:0–58.5 Mb (arm) · Figure 2
  100% of the arm gained (cutoff 80%, margin +19.9 points) · validated
- **Amplified region** · chr6:39,681–57,330,015 · Figure 3
  Peak copy number 6.00 (ploidy 1.90); 21 panel genes: IRF4, DEK, E2F3, VEGFA, CCND3 …
  Not validated · ⚠ depends on ploidy: gone at ploidy 2.00 (see Calls that depend on assumptions)
  Detail: segments seg00041–seg00047 (evidence/segments.csv); rule: peak ≥ ploidy + 2 …; all 21 genes …
```

- **Line 1:** a bold title, the location, and the figure.
- **Line 2:** the key evidence (measured value, cutoff, margin, borderline) and the validation status as a word: `validated`, `not validated`, or `not validated: <reason>`. This replaces the "(not validated)" tags in sentences.
- **⚠ marker:** present if the call changes under sensitivity.
- **Detail:** segment IDs and evidence file, the rule text, the full gene list, the sensitivity values tested, the finding ID. In markdown this is an indented "Detail:" line. In the browser it is folded (`<details>`).

Text comes from the existing `onca.evidence.explain` helpers (`format_compact` and friends) wherever they fit, so the wording matches the current Evidence section, which this replaces.

**Figure map** (fixed, in code). Every entry type maps to the figures that show it:

| Finding | Figure |
|---|---|
| ploidy, fraction altered, wGII, LOH, homozygous-deletion share | 1 (genome-wide copy number) |
| doubling | 1 |
| arm call, aneuploidy score | 2 (arm map), 7 (arm bars) |
| region, named gene | 3 (regions) |
| CIN signatures, type panel | 8 |
| subclonal evidence | 9 |
| evolution path | 5, 6 |

**Figure references (Harry, 2026-12-10):** by number and name only, e.g. "Figure 3 (regions)". In the browser report this links to the analysis page's figure tab; the markdown carries no file link. The report does not draw figures and does not check whether any exist, so the text stays deterministic.

### 5.3 Calls that depend on assumptions

Built only from each finding's `sensitivity.changed_at` and `borderline`. Findings that change under the same condition are merged into one line, so the reader sees the pattern:

```
- 5 amplification regions (chr4, chr6 ×2, chr8, chr19), including the 21 amplified genes on 6p,
  are no longer called at ploidy 2.00 or 2.10 (Onca's estimate: 1.90).
- Aneuploidy score 9 changes if the arm cutoff is 75% instead of 80%.
- Borderline: <finding> (margin +0.4 points).
```

Each line links to the entries it names. Findings whose sensitivity was not checked are not listed here. Their entries say "sensitivity not checked: <note>", as now.

### 5.4 The model's two sections

- **The schema changes.** `ReportSection` becomes `summary | direction`. The model is still given the summary and values it gets now. In addition, it gets a list of finding IDs with titles, and **every claim must cite at least one finding ID**. A claim citing none is removed by grounding, with a recorded reason.
- **Direction section brief.** The system prompt names its four strands, one line each, only where the data support them:
  1. **Instability burden versus the type:** fraction altered, aneuploidy, LOH, wGII percentiles.
  2. **Clonal diversity:** subclonal evidence yes/no.
  3. **Path versus the type:** timing departures and uncommon events (doubled tumours only).
  4. **Altered genes:** amplified or deep-deleted panel genes.

  Wording is "evidence of …" or "consistent with …". The existing ban (no prognosis, outlook, resistance, treatment, "aggressive") and the policy filter stay unchanged. Literature "associated with" lines are not added (open item 5).
- **Links.** Onca renders each line with links to its cited findings, e.g. "… [6p region, Fig 3]".
- **Labels.** At most one validation label per line: if any cited finding is unvalidated, the line ends "(rests on unvalidated calls: …)", naming them. This removes the "loss (not validated) at 2.00 (not validated)" pattern.
- **Unchanged:** slots, the no-digits rule and the other grounding checks.

### 5.5 Limits of this analysis (caveats)

- **No model caveats.** The model no longer writes caveats. Limits come only from `deterministic_caveats`, deduplicated by meaning: one line per distinct limit.
- **Validation caveats become one line.** The per-tool validation caveats ("Gene-level copy number: Amplification calls are validated: GISTIC +2…") collapse into one line listing the unvalidated methods. The full text stays in Methods and `results.json`.
- **No repeats of what entries show.** A limit already carried on every affected finding's status is not repeated.

### 5.6 Clean-ups carried in (from the step-1 review)

- "Evolution path: Evolution path not available: …" → the heading is not repeated.
- The evolution line's "0 before-doubling, 0 after-doubling events counted" → name the count's basis ("0 validated events counted; 23 timed events shown below").
- Departures headline "0 timing departures" next to "Timing unlike its type: 17p loss" → the same treatment: say the count is validated events only, and label the list.

### 5.7 Files and rendering

- **`report.json` is the structured source.** It holds the claims (with finding links), the finding entries (grouped), the assumptions block, the limits, and the metadata as now. Onca renders both `report.md` and `report.html` from it with Jinja (already a dependency; no markdown library is added).
- **Browser.** The report page shows `report.html` (folded detail, figure links) in place of the `<pre>` text. "Download report.md" stays.
- **CLI.** `onca report` writes all three files.
- **Old reports.** Reports written before this change (md only) still open as text.

### 5.8 Decisions from the builder check (Claude's calls, for Harry to check)

- **What a model line may cite.** The rule "every claim must cite at least one finding ID" becomes "every claim must cite at least one item Onca can link to an entry". That means a finding ID, or the existing value or reference IDs for:
  - a type-panel row (TCGA percentiles, strand 1);
  - the subclonal block (strand 2);
  - an evolution event (strand 3).

  These link to the matching section or row. No new finding types are added to the bundle. The "subclonal evidence" entry in 5.2 is built from `results.subclonal`, not the bundle.
- **Missing or stale bundle.** A rebuild needs the original segments file (`results.json` stores only its hash). The browser rebuilds from the input it stored for the analysis. `onca report` rebuilds when given `--input <segments>`. Without an input, or if the rebuild fails, no report is written and the error says how to fix it. (Corrected while planning: the approved text said "rebuild automatically" without this condition.)
- **Bundle read before the model call.** Finding IDs and titles are now sent to the model, as the chat already does (`agent/index.py`). The comment in `routes_report._write` and `write_report` saying the bundle is read only after the model call is updated. Every request stays recorded in the egress audit log. **Coordinates (Harry, 2026-12-10, on Claude's recommendation):** finding IDs and titles are sent with their genomic coordinates, as the chat does. Somatic copy-number positions do not identify a person; sample and patient IDs stay pseudonymised. Revisit for both chat and report if Onca is used on real patient data.
- **report.json stays a record of the model's output and the metadata.** Finding entries are not stored in it. They are rebuilt from the bundle when `report.md` and `report.html` are written. `report.json` gains the bundle's hash, so a reader can tell which evidence the report was built on.
- **Arm-scale "amplified" regions are flagged.** This comes from Claude Science's review of the 6p claim, which asked "whether a whole-arm gain is being reported as a focal amplification". When a region covers most of an arm (share and cutoff left to the builder, recorded in the cut-offs file), its entry says: "spans 97% of 6p: an arm-level gain at this ploidy, not a focal amplification". This is computed from existing coordinates; no method changes.
- **Gene trace table in the detail.** A region's folded detail lists each named gene with its position, segment ID, copy number, the cutoff and the call, so a scientist can recheck the call one gene at a time (also from Claude Science's suggestion).

## 6. Constraints

- **Grounding, policy filter, pseudonymisation and egress audit unchanged.** The model still gets no raw data.
- **Deterministic sections are byte-identical across runs on the same inputs.** A test checks this.
- **`ruff format`:** use the env binary or `--check`, never `pixi run ruff format` on the repo (it reformats plan docs).
- **Report eval** (`pixi run eval-agent`, about US$7.50 for the report part) is updated to the new sections and run once at the end, with Harry's go-ahead.
- **Research-use-only labelling** stays on every surface.

## 7. Left to the builder

- Jinja template layout and CSS for the HTML report.
- How finding IDs are listed to the model (format, ordering, cap) within the existing summary payload.
- Exact merging rule for the assumptions block (same parameter and same tested values → one line).
- How the deduplication in 5.5 is keyed (by caveat source and validation status, not by string matching).
- Updating existing tests that assert the old section names and order.

## 8. Order of work

1. Finding entries + figure map + assumptions block, rendered to markdown (no model change): check on the liver example and the breast demo.
2. Structured `report.json` + HTML rendering + browser page.
3. Model schema → `summary | direction` with finding citations; grounding rule; label rule.
4. Limits deduplication and the 5.6 clean-ups.
5. Re-run both examples, show Harry; then the report eval (paid, with go-ahead); methods-log entry.
