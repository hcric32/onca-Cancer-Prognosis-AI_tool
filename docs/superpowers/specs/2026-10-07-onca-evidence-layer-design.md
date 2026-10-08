# Onca evidence layer — design (M1c sub-project 1)

Date: 2026-10-07. Owner: Harry. Status: draft for owner review.

## 1. Purpose and context

After the first live M1b evaluation, the owner found Onca's output safe but not useful enough: findings are stated, but they are neither explained nor graphable. Scientific output must show where each finding comes from, how it was decided, how certain it is, and at what precision.

M1c is split into sub-projects, each with its own spec, plan and build. They are built in this order:

1. **Evidence layer (this spec)**
2. Graphs
3. Multi-tumour comparison
4. Wider chat, able to explain evidence within scope
5. Browser interface and final report structure
6. Validation track (runs in parallel)

The evidence layer comes first because sub-projects 2–4 read the evidence it produces.

### Owner decisions (2026-10-07)

- **Evidence types.** Every finding carries four kinds of evidence:
  - (A) how it was worked out: inputs, rule, threshold;
  - (B) where in the genome: coordinates, genes, regions;
  - (C) how certain it is: margin to the cutoff, borderline flag, sensitivity;
  - (D) where it came from: input columns, tool and version, citation.
- **Precision.** Each value is displayed at the precision its basis supports, and the basis is stated. Full stored precision is always available in the evidence and the CSV files.
- **Certainty.** Margin to the threshold, plus a deterministic sensitivity check. Statistical confidence intervals are out of scope.
- **Storage.** A separate evidence bundle next to `results.json`. Option 1 was chosen over growing `results.json` or recomputing on demand.
- **Naming.** CIN signatures are shown as "CIN signature N (CXN)" at first mention and "CIN signature N" after that.
- **Release rule.** Before Onca is published, every feature it shows is validated; any feature that is not is removed or clearly marked experimental. This is enforced by sub-project 6, not here.
- **User parameters (owner decision 2026-10-07).** Users may set their own analysis parameters, such as arm-calling cutoffs. Onca ships standard defaults. Results from non-default parameters are clearly marked; see §5a.
- **Borderline margins (owner decision 2026-10-07).** Arms: 5 percentage points of the altered fraction. Genes: 0.1 copies. WGD keeps its existing `WGD_BORDERLINE`.
- **Display precision changes (owner decision 2026-10-07).** Moving to the precision table is approved. The plan still lists every changed display, for the record.
- **Safety rules are unchanged** (M1b spec):
  - raw data, including segments, never leaves the machine;
  - the model never types a number;
  - no clinical statements.

## 2. Scope

**In scope:**
- the evidence bundle format;
- evidence produced by every M1 tool;
- margins and borderline flags;
- amplified and deleted regions;
- sensitivity runs;
- the precision table;
- user analysis parameters with standard defaults (§5a);
- `onca evidence build`;
- `onca explain`;
- the report Evidence section;
- CIN signature naming;
- placement of the "not validated" label.

**Out of scope:**
- graphs (sub-project 2);
- comparing tumours (3);
- the chat reading evidence (4);
- the browser UI (5);
- any change to validation status (6);
- statistical confidence intervals;
- CIN sensitivity runs.

## 3. Evidence bundle

The bundle is a folder named `evidence/` next to `results.json`. Tables are UTF-8 CSV with a header row and full-precision numbers (Python `repr` of floats). Coordinates are 1-based and inclusive, matching `CopyNumberSegment`.

| File | Row | Columns |
|---|---|---|
| `segments.csv` | input segment | `segment_id, chromosome, start, end, length_bp, total_cn, major_cn, minor_cn, baseline, state, loh` |
| `arms.csv` | chromosome arm | `arm, chromosome, start, end, covered_fraction, weighted_cn, gained_fraction, lost_fraction, call, margin, borderline, called` |
| `genes.csv` | panel gene | `symbol, chromosome, start, end, role, copy_number, state, partial, margin, borderline, region_id` |
| `regions.csv` | amplified or deep-deleted region | `region_id, type, chromosome, start, end, peak_cn, segment_ids, genes` |
| `sensitivity.csv` | one nudged re-run of one finding | `finding_id, parameter, tested_value, call, holds, note` |

Notes on the columns:
- `state` in `segments.csv` is `gain`, `loss` or `neutral` relative to the baseline.
- `loh` is true, false or empty when allele data is missing.
- `call` in `arms.csv` is `gain`, `loss`, `neutral` or `not_called`.
- `margin` is the signed distance from the deciding cutoff, in that rule's units. Each row of `findings.json` states the units.
- `holds` is true, false or `not_checked`.
- List-valued cells (`segment_ids`, `genes`) are separated by `;`.

### `findings.json`

`findings.json` is a list of findings. Each finding carries:

- `id`:
  - `wgd`, `ploidy`, `purity`, `fga`, `aneuploidy_score`, `wgii`, `loh_fraction`, `homdel_fraction`;
  - `arm:<arm>`;
  - `gene:<symbol>`;
  - `region:<id>`;
  - `cin:CX<n>`.
- `tool` and `tool_version`, and `result_id`, which is local only and never sent.
- `value` (full precision), `display`, `display_precision` and `precision_basis`.
- `rule`: plain-English text, `threshold`, `margin`, `margin_units`, `borderline` and `borderline_margin`.
- `sensitivity`: a summary, for example `{"holds": true, "ploidy_range": [2.39, 2.79], "purity_range": [0.72, 0.82]}`, or `not_checked` with a reason.
- `evidence`: a list of `{table, key_column, keys}` pointers to rows.
- `source`: input columns used, tool, version and citation.
- `validation`: `validated`, `caveat` or `note`, taken from `validation_status`.
- `status`: `ok`, `skipped` or `failed`. A tool that is skipped or fails produces findings with that status and the reason, but no evidence rows.

### `manifest.json`

- `schema_version: "1"`
- `onca_version`
- `created_at`
- `results_sha256`: the SHA-256 of the exact `results.json` bytes
- `tables`: name, row count, and a column dictionary giving the meaning and units of every column
- `sensitivity_grid`: the nudges that were used

## 4. Producing the evidence

- **Same pass as the result.** Each tool returns its evidence with its result. `ToolOutput` gains an optional `evidence` field: table rows plus finding entries. Writing results never serialises this field; `analysis` collects the evidence and the bundle writer writes it. `results.json` content is unchanged, so its schema version stays "1".
- **Rules and margins.** Each one mirrors the current tool logic exactly; there are no new thresholds.
  - **WGD:** `margin = fraction_major_cn_ge_2 − 0.5`, in fraction of the autosomal genome. Borderline uses the existing `WGD_BORDERLINE`.
  - **Arm calls:** a segment counts as gained at `total_cn ≥ baseline + 0.5` and lost at `≤ baseline − 0.5`. An arm is called when its altered share is at least `ARM_ALTERED` (0.8) of its covered length, and it is called only when `covered_fraction ≥ ARM_MIN_COVERAGE` (0.5). `margin` is the deciding altered fraction minus 0.8. `weighted_cn` is reported as supporting context.
  - **Genes:** `margin` is the distance of `copy_number` from the cutoff that decided its state:
    - gain or loss: baseline ± 0.5;
    - deep deletion: the < 0.5 copies rule;
    - amplification: the amplification rule in `gene_cn`.

    Each margin uses that rule's units.
  - **Borderline margins** for arms and genes are defined once each, as constants next to the rule. The plan proposes values (default: 0.05 of the arm fraction; 0.1 copies). The owner reviews these values before they are used. They are documented in the column dictionary.
- **Regions.** Adjacent segments on the same chromosome that share an amplified (or deep-deleted) state are merged; a gap with no segment breaks a region. A region lists every panel gene that overlaps it. Region IDs are stable: `<type>-<chrom>-<start>`.
- **Sensitivity.** The tools that depend on ploidy or purity are re-run on in-memory derived profiles over a fixed grid:
  - ploidy ±0.1 and ±0.2;
  - purity ±0.05, only when purity is known and the result stays within (0, 1];
  - each threshold shifted by its borderline margin.

  For each finding the run records the call at each grid point. `holds` means the call is unchanged at every grid point. If a grid point fails, it is recorded as `not_checked` with a reason, and the other points still run. CIN signatures are not run in this version, and their findings say so.
- **Precision table.** `onca/precision.py` holds one table, keyed by value kind, giving the display decimals and the basis text. Examples:
  - ploidy: 2 decimals, "derived from segment copy numbers";
  - purity: as supplied, "caller-reported";
  - counts: integers;
  - fractions: whole percent.

  The summaries, report, explain output and future chat all use this table. Today's per-module rounding in summaries moves into it. Displayed values do not change unless the table says so, and any such change is listed in the plan.

## 5. Interfaces

- **`onca analyse`** writes `results.json` and `evidence/`. Writes go to a temporary folder that is then renamed, so a failed write never leaves a half-written bundle.
- **`onca evidence build RESULTS --input FILE`** rebuilds the bundle for an existing `results.json`. It first verifies that the input's SHA-256 equals the recorded input checksum. If it does not, it refuses with a clear message and builds nothing. It reuses the checksum check from the chat re-runs.
- **`onca explain RESULTS FINDING`** prints one finding's rule, measured value, margin, borderline status, sensitivity, evidence pointers, source, citation and validation status. The finding is given as `wgd`, `arm 17p`, `gene CCND1`, `region <id>`, or `cin 3` / `CX3`. `--list` lists every finding with its value and status. `--json` prints the finding entry as JSON.
- **Report Evidence section.** The report gains a section built entirely by Onca, with no model involvement. For each headline finding it shows the rule, margin, borderline status, sensitivity result and CSV location. Headline findings are WGD, ploidy, aneuploidy score, the top arm calls, amplified regions and the top CIN signatures.
- **CIN naming.** Onca renders the display name (first mention "CIN signature N (CXN)", then "CIN signature N") from a value or glossary slot, so the model never types the digit. The grounding allowlist is not widened.
- **Label placement.** The "(not validated)" label attaches once per finding, at the end of the clause that names the finding. It is never attached to counts, chromosome numbers or refusal sentences. This fixes the M1b label noise, for example "22 (not validated) chromosomes".

## 5a. User analysis parameters

- **Standard defaults.** Every cutoff a tool uses is a named parameter with a standard default equal to today's value:

  | Parameter | Default |
  |---|---|
  | `arm.gain_offset`, `arm.loss_offset` | 0.5 copies |
  | `arm.altered_fraction` | 0.8 |
  | `arm.min_coverage` | 0.5 |
  | gain/loss offsets in `gene_cn` | 0.5 copies |
  | deep-deletion cutoff in `gene_cn` | 0.5 copies |
  | amplification rule in `gene_cn` | today's value |
  | `wgd.fraction` | 0.5 |
  | `wgd.counted_major_cn` | 2 |
  | Borderline margins | as in §1 |

  Each parameter has a documented meaning, units, citation of the standard value, and an allowed range. Values outside the range are refused with a message stating the range. The plan proposes the ranges.
- **Setting them.**
  - `onca analyse … --params my_params.toml` takes a TOML file; only the keys being changed need to be listed.
  - `--set arm.altered_fraction=0.7` changes a single value.
  - `onca params show` lists every parameter with its default, range, units and source.
  - Validation runs through the existing `validate_params` boundary (M1b Task 1). An unknown key, a wrong type or an out-of-range value is a clean error, and nothing runs.
- **Recording.**
  - The parameters used are recorded in each tool's provenance (`Provenance.params`) in `results.json`, in the manifest of `findings.json`, and in each finding's `rule` text. Example rule text: "arm called when ≥ 70% altered (custom; standard 80%)".
  - The methods paragraph and the report name every non-default parameter.
- **Honest labelling.**
  - Validation covers the standard defaults only. A finding produced with any non-default parameter it depends on is labelled "custom parameters — outside validated settings", in the same way as other not-validated output.
  - Reference percentiles are computed from the cohort built with standard defaults. For a feature whose parameters differ, percentiles are withheld, with a note saying why. Comparing values made under different rules would mislead.
- **Sensitivity.** The sensitivity grid is centred on the parameters actually used.
- **Re-runs (M1b chat).** Re-runs keep the parameters of the original analysis. Changing parameters from chat is out of scope.

## 6. Errors

- **Wrong bundle.** The bundle's checksum does not match `results.json`. Response: "this evidence belongs to a different analysis — run `onca evidence build`". Nothing is shown.
- **Damaged bundle.** A file is missing or corrupt, or the manifest is invalid. Response: a clean error naming the file; nothing is shown from it. Report and chat still work without evidence and say that evidence is unavailable.
- **Skipped or failed tool.** Its findings carry the status and a fixed Onca reason, with no rows.
- **Unknown finding in `onca explain`.** Response: a clean message suggesting `--list`.
- No raw tracebacks on any expected failure.

## 7. Confidentiality

- The bundle contains raw segments, so it is local data. It is covered by the existing rule that raw data never leaves the machine.
- The bundle is never read by any code path that builds a model request in this sub-project.
- When sub-project 4 lets the chat use evidence, it will go through the egress gate's allowlist and pseudonymisation like every other summary.
- The bundle must not be committed: `check-files` adds `evidence/` patterns.

## 8. Testing

- **Consistency.** For each tool, the `results.json` summary equals what is recomputed from the evidence rows. Examples: gained arms equal the arms whose `call == gain`; `wgd` equals `margin > 0`; the amplified genes equal the genes whose state is amplification; the aneuploidy score equals the number of called arms.
- **Margins.** Synthetic tumours sit just above, exactly on, and just below each cutoff. Each test checks the margin sign, its value and the borderline flag.
- **Sensitivity.**
  - A tumour built to flip WGD within ploidy ±0.2 reports `holds: false`.
  - A clear-cut tumour reports `holds: true`.
  - A failing grid point is recorded as `not_checked`.
- **Regions.**
  - A synthetic 11q13 amplicon lists CCND1, FGF19, FGF3 and FGF4.
  - Gaps split regions.
  - Region IDs are stable.
- **Precision.** Every displayed value comes from the precision table. A test fails if a module rounds on its own.
- **Bundle.** The bundle is written atomically. It refuses a checksum mismatch. A corrupt or missing file gives a clean error. Each manifest column dictionary covers every column.
- **CLI.** Tests cover explain for each finding type, `--list`, `--json`, an unknown finding, and an evidence build with a matching and a mismatched input.
- **Report and labels.**
  - The Evidence section is deterministic.
  - CIN names render as specified.
  - No "(not validated)" label appears on counts or chromosome numbers, nor on the refusal lines of the Onca-built Evidence section; M1b's examples become regression tests. Refusal sentences in model-written claims are deferred to sub-project 4 (see §10.5).
- **Real-data check.** Evidence is built for the 12 eval tumours. Every finding has evidence rows or a status, and the consistency tests pass on all 12. Spelled out (2026-10-09), on every tumour:
  - gained arms equal `aneuploidy.data["gained_arms"]` and lost arms equal `aneuploidy.data["lost_arms"]`;
  - the `aneuploidy_score` finding equals `aneuploidy.data["score"]`, the number of gained plus lost arms;
  - `wgd` equals `margin > 0`;
  - amplified genes equal `gene_cn.data["amplified"]` and deep-deleted genes equal `gene_cn.data["deep_deleted"]`;
  - no two same-type regions on the same chromosome arm lie within `region.max_gap` of each other.
- **User parameters.** Defaults reproduce the current results exactly; this is a regression test on the 12 eval tumours. A custom value changes the right calls, is recorded in provenance and findings, labels the affected findings "custom parameters", and withholds percentiles for the affected features. Unknown keys, wrong types and out-of-range values are refused before anything runs. `onca params show` lists every parameter.
- **Quality gates as M1a/M1b.** TDD; strict mypy; ruff; `pixi run test`, `test-r` and `check-files`; review of every task.

## 9. Open items for the plan

- Borderline margins: **decided** (§1).
- Display-precision changes: **approved**. The plan lists each change for the record.
- The plan proposes the **allowed range** of every user parameter (§5a), with a reason for each. The owner reviews the ranges as part of the plan.

## 10. Clarifications from planning (2026-10-07)

The code is authoritative where it differs from the text above.

1. **Arm fractions are fractions of the whole arm length**, not of its covered length (`gained / arm.length`). Arm calls also have a **neutral** rule: an arm is neutral when both the gained and lost fractions are below 20%. An arm between 20% and 80% is `not_called`. The arm margin depends on the call:
   - gain: `gained_fraction - altered_fraction`
   - loss: `lost_fraction - altered_fraction`
   - neutral: `neutral_fraction - max(gained, lost)`
   - not_called (ambiguous): `max(gained, lost) - altered_fraction`, which is negative
   - not_called (low coverage): no margin
2. **The WGD "counted" major copy number is 1.5**, not 2: `major_cn >= 1.5`, which is "2 or more after rounding". The parameter default is therefore `wgd.counted_major_cn = 1.5`.
3. **No M1 call depends on purity** (purity is only echoed back). The purity nudge is recorded once as "not applicable: no M1 call depends on purity" rather than run.
4. **CIN signature evidence is derived from the stored activities.** There are no per-signature rows. The evidence pointer is the whole segment table, from which the activities are computed. Sensitivity is `not_checked`.
5. **Refusal sentences and the "(not validated)" label.** The spec says the label never attaches to refusal sentences, but grounding cannot tell a refusal apart from a finding claim without risking unlabelled findings. The label was therefore removed from counts and chromosome numbers (the `descriptive` values), one label is placed per claim, and refusal-sentence handling in chat is deferred to sub-project 4. Update 2026-10-09: Task 12 also removed the label from refusal lines in the Onca-built Evidence section.

6. **Regions bridge small unmeasured gaps (2026-10-09; controller ruling while the owner was away; owner to confirm).** §4 says "a gap with no segment breaks a region". On real ASCAT data this left every region a single segment, because neighbouring segments are separated by small probe gaps (107 of 130 segments in the demo tumour). The rule is now: two adjacent same-type segments on the same chromosome are merged across a gap that contains no segment, provided the gap is at most `region.max_gap` bp. `region.max_gap` is an Onca convention, not from the literature: default 100,000 bp, range 0 to 5,000,000 bp. A region still never crosses a chromosome, another segment, or the centromere (a gap spanning the p/q arm boundary of the arm table used by aneuploidy). A panel gene that lies only inside a bridged gap has no measurement there and is not listed in the region's genes.
7. **Sensitivity counts only points a call can depend on (2026-10-09).** A grid point counts towards a finding's verdict only when the call can change with it: WGD does not use ploidy; a deep deletion uses neither ploidy nor the gain/loss offsets; a gain or loss arm does not use the neutral fraction, and a neutral arm does not use the altered fraction. Other points are listed in the finding's `sensitivity.not_applicable`; they are not re-run, get no `sensitivity.csv` row and are not counted. A finding that no point applies to is `not_checked` with "no sensitivity point applies to this call". The grid gains `gene.deep_deletion_cn ± gene.borderline` and `arm.neutral_fraction ± arm.borderline`. `wgd.counted_major_cn` is not nudged, because it has no borderline parameter. When a ploidy point moves the rounded baseline, the row and the verdict say so ("baseline becomes 2 copies at ploidy 2.49").

**Display changes (owner-approved 2026-10-07):**

1. Gene copy number in model summaries goes from 1 decimal to 2, matching the `gene_cn` data and its own summary text.
2. Purity is shown as a percentage with as many decimals as were supplied beyond two: 0.77 is `77%` (unchanged) and 0.7712 is `77.12%` (was `77%`).
