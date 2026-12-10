# Onca report truthfulness: follow-up to the traceable report (design)

Date: 2026-12-11. Status: draft for Harry's approval (builder check done; Claude's calls in 5.7).
Follows: `2026-12-10-onca-traceable-report-design.md` (branch `traceable-report`, head c5740ad, full suite 2589 passed).

## 1. Intent and why

Claude Science read the new liver report (PCAWG eb1792ee) on 2026-12-10 and found that the report is accurate about each thing it shows but leaves things out or hides them:

- about 25 changed panel genes appear nowhere (TP53 and 8 other 17p genes, MYC on 8q, BRCA1, and others), because the report names only genes on called arms;
- the 6p region is called an arm-level gain at 4 copies, which hides segments at 6 and 5 copies inside it;
- ploidy tests on arm calls and gene gain/loss are listed as "holds", and FGA/wGII rest on the same baseline, even though they cannot fail: the baseline is round(ploidy), which stays 2 for every tested value from 1.70 to 2.10;
- one status word mixes three different things: whether the method agreed with a reference, whether the biology checks passed, and whether you supplied the value yourself (purity shows "validated" although you supplied it);
- copy levels are hidden behind "gain"/"loss", and regions are not placed on their arm (a chr6:63.9 Mb focus sits on 6q, which is called lost).

The aim is that **everything changed in the evidence is shown, each status word means one thing, and nothing implies more certainty than the test gave**. This serves Harry's purpose (CN events → tumourigenesis → resistance/aggression): a scientist can't reason about a tumour from a report that drops TP53 loss or hides a 6-copy focus.

The reader is unchanged: the scientist who supplied the data. Evidence only, never a prognosis.

## 2. Goals

1. **Nothing changed goes missing (A1).** Every panel gene whose state is gain, loss, amplification or deep deletion appears in the report. Building the evidence fails if one has nowhere to go, and rendering fails if one is missing from the output.
2. **Regions are placed (A2, A5).** Each region names every arm it touches, that arm's call, and its segments.
3. **One status word, one meaning (A3).** Status splits into three fields: method agreement with a reference, biology checks, and input supplied by you. Each can be "not applicable".
4. **Tests that can't fail say so (A4, B8).** A ploidy test that cannot change a call is shown as "not informative", with the reason. Each ploidy-dependent call shows its actual flip point (the nearest ploidy at which the call changes) in place of the grid of tested values.
5. **Copy levels are shown (B6).** Total copies, major+minor when supplied, and the level relative to ploidy.
6. **Peaks inside broad regions are visible (B7).** Higher segments inside a region are described, not merged away.
7. **Wording that can't overstate (B10, B12).** Unchanged genes say "no copy-number change detected at segment resolution", never "normal". The limits say that whole-number input cannot show subclonal changes at any scale, arms included.

## 3. Non-goals and anti-goals

- **Not in scope:** the two-hit check (next spec), the other new concepts (allele gained, per-driver clonality, purity check from VAF, focal/broad rule, HLA state; one spec each later), gain timing on undoubled tumours (roadmap item "non-doubled evolution"), any change to how gene states are called (e.g. GAB2 "gain" with a lowest segment below baseline), any change to the model's prompt or sections.
- **No new calls.** Nothing here decides anything new about the tumour. Flip points restate an existing rule. Peak descriptions restate segments that already pass the existing amplification rule. "Not informative" restates what the rounding rule already implies. That is why validation for this spec is hard tests plus a Claude Science read, not a check against known answers (Harry, 2026-12-11).
- **Anti-goals:** the report becomes unreadably long (changed genes off called arms go in one compact line per chromosome, full detail folded); "not informative" reads as "failed"; a peak description reads as a separate call; any wording suggests a gene is "normal" or that a call is certain.

## 4. Approaches (chosen: 1)

1. **Add the new facts to the evidence bundle; the report only renders them (chosen by Harry).** Flip points, peaks, arm placement, copy levels, the three status fields and each gene's place in the report are written into the evidence files. Report, browser and chat read the same facts, each traceable and testable. Old analyses get them through the existing rebuild. Cost: a bundle format change.
2. **Work everything out at render time.** Quicker, but the new facts would exist only in the report: chat couldn't see them and the evidence files wouldn't back the report's claims, which undoes the traceable report.
3. **Split: measurements in the bundle, wording in the report.** Close to 1, but the coverage check (A1) would run on the report only.

Harry chose 1 with A1 checked twice: when the evidence is built and when the report is rendered.

## 5. The design

### 5.1 Bundle changes (schema_version 1 → 2)

**`genes.csv`** gains:
- `arm`: the arm the gene's midpoint lies on (p, q, or both when the gene spans the centromere).
- `arm_call`: that arm's call (gain, loss, neutral, not_called).
- `shown_in`: the finding ID of the report entry that will show this gene (arm entry, region entry, or the chromosome's "other changed genes" entry, see 5.3). Empty only for neutral and not_assessed genes.

**`regions.csv`** gains:
- `arms`: every arm the region overlaps, e.g. `6p` or `6p;6q`.
- `arm_calls`: the matching calls, e.g. `gain` or `gain;loss`.
- `base_cn`: the region's length-weighted median total copy number.
- `peaks`: segments inside the region whose total copy number is at least 1 above `base_cn`, as `segment_id:cn` pairs, e.g. `seg00059:6.00;seg00061:5.00`. Empty when none.

**`segments.csv`** gains `above_ploidy`: total_cn − ploidy (2 decimals).

**`findings.json`**, each finding:
- `validation` becomes three fields, replacing the single `validated` flag. The old flag stays for one schema version as a derived value (true only if method agreement is "yes"), so older readers don't break.
  - `method`: `validated` (Onca's method agreed with the published reference for this call type), `not_validated`, or `not_applicable` (e.g. a value you supplied). Gene-level is per state: amplification is validated (GISTIC check), gain/loss/deep deletion are not, so IRF4's amplification and the "gene-level not validated" caveat no longer contradict each other.
  - `biology_checks`: `passed n of m`, `failed: <names>`, or `not_run`.
  - `input`: `supplied` (you gave it, e.g. purity) or `computed`.
- `sensitivity` gains:
  - `informative`: per tested parameter, true or false. A ploidy test is not informative for a call that depends only on the baseline when no tested ploidy moves round(ploidy). The reason is stored as text, e.g. "baseline stays 2 copies for any ploidy from 1.50 to 2.50".
  - `flip_point`: the nearest ploidy (above and below the estimate) at which the call changes, or null when it does not change within ploidy 1.0–8.0. Found from the rule's breakpoints, not by search: for amplification, ploidy = lowest copy number / factor (the 6p region: 4.00 / 2 = 2.00, so the call goes just above 2.00); for baseline calls, the points where round(ploidy) changes (x.5). At each candidate the tool is re-run just past the breakpoint to confirm the call actually changes; only confirmed points are stored. Segments are held fixed, as in the existing sensitivity check.
  - The existing tested-value grid stays in `sensitivity.csv` (Detail only).

**`manifest.json`** documents every new column.

**Coverage check at build (A1, first check).** After the bundle is built, every gene with state gain, loss, amplification or deep deletion must have a non-empty `shown_in` naming a finding that exists. If not, building fails with an error naming the genes. This is a bug guard: by design every changed gene has a home (5.3).

**Old bundles.** A version-1 bundle counts as stale. The existing rule applies: rebuild it from the input when the input is there, otherwise refuse with the existing message.

### 5.2 Status display (A3)

The single status word becomes up to three short parts, only the ones that say something:

```
validated method · biology checks 2 of 2 passed
not validated method (gene gain/loss) · biology checks not run
supplied by you · method not applicable
```

- The "Limits" line listing unvalidated methods is kept, built from `method`.
- Purity you supplied shows "supplied by you" and no WGD caveat.
- Shares that round to 0 but aren't 0 show "<0.01%" (today the liver's homozygous-deletion share of 0.0058% shows as "0% · validated").

### 5.3 Where genes go (A1, A2, A5, B6, B10)

Within each chromosome group:

1. **Arm entries** list the changed genes that agree with the arm (as now: named if amplified or deep-deleted; counted, with the list folded, if gain or loss).
2. **Region entries** are titled with their arms: "chr6 (6p) amplified region", "chr6 (6q) amplified region", "chr8 (8p–8q) …" for regions crossing the centromere. Line 2 adds the arm call when it differs from the region ("on 6q, which is called lost"). Copy level: "4.00 copies (2.10 above ploidy 1.90); major 3, minor 1".
3. **Peaks (B7):** when `peaks` is not empty, a line under the region: "Contains higher segments: 6.00 copies at chr6:36.79–37.43 Mb (seg00059), 5.00 at 47.04–47.72 Mb (seg00061), on a 4.00-copy base." Shown as a description of the region, with no new status or call.
4. **New: "Other changed genes on chr N"**, one entry per chromosome for changed genes not shown in 1 or 2: genes on uncalled arms (e.g. 17p, 75.7% lost, between the 20% and 80% cutoffs), genes against their arm's direction, and genes outside any region. One line, named, with state and copy level, e.g. "17p (arm not called: 75.7% lost, between cutoffs): TP53 loss 1.00, MAP2K4 loss 1.00, NCOR1 loss 1.00 …". Long lists are capped at 8 names in the line, with the full list in Detail.
5. **Partial overlap:** a gene marked `partial` says so: "IRF2 deep deletion (partial: 90% of the gene)". The share comes from the gene and segment spans.

**Genome-wide group, new entry (B10):** "Panel genes with no copy-number change detected at segment resolution: N of 620", with the list folded and the panel named (Onca gene panel v1.1). No hand-picked gene list.

**Uncalled chromosomes line:** becomes "No arm, region or changed gene on: …" and now really means it (genes count).

### 5.4 Calls that depend on assumptions (A4, B8)

- Lines use flip points: "5 regions depend on ploidy: the 6p region shrinks to 2 smaller regions just above ploidy 2.00 (Onca's estimate: 1.90); 4 regions are no longer called above 2.00 …". Lost and split stay distinct, as fixed in c5740ad.
- New line, once per report when it applies: "Ploidy tests are not informative for arm calls, the aneuploidy score and gene gain/loss here: the baseline stays 2 copies for any ploidy from 1.50 to 2.50 (FGA and wGII are measured against the same baseline). The nearest ploidy that changes these calls is …" (the smallest confirmed flip point among them, or "none between 1.0 and 8.0"). Built from `baseline_range` and `flip_point` (5.7 item 4).
- A finding whose tests were all not informative no longer shows "holds". Its entry says "ploidy test not informative (see Calls that depend on assumptions)".
- Caveat, once: "Ploidy tests move the ploidy with the segments held fixed; they do not re-fit the profile."

### 5.5 Limits (B12)

Added to deterministic caveats, once: "Copy numbers here are whole numbers per segment, so subclonal changes are not visible at any scale, including whole arms. Subclonal evidence (if shown) comes from mutations, not copy number."

### 5.6 Second coverage check at render (A1)

When `report.json` is built, every gene with a non-empty `shown_in` must appear by symbol in a rendered entry (line or Detail). If any is missing, rendering fails naming the genes. This catches render-side drops that the build check cannot see.

### 5.7 Decisions from the builder check (Claude's calls, for Harry to check)

1. **"Other changed genes on chr N" is a real finding** (ID `genes_other:<chr>`, tool `gene_cn`), so `shown_in` always names a finding that exists and chat can see it. It has no call or sensitivity of its own (`not_checked`, "a list; each gene's own entry carries its tests"). Its status is shown per gene in the line, by state (amplification validated method; gain/loss/deep deletion not), not as one word for the entry.
2. **Region flip points use today's definition of "changed"** (`_match_region`): only "no longer called" or "split into N regions" count. Boundary shifts and genes dropping out count as "holds", as now. Going down in ploidy, regions only grow or merge, so the lower flip point of an amplification is null. Wording stays "no longer called" / "splits into N regions" (as fixed in c5740ad).
3. **`method` keeps everything the old flag tracked, so the old flag means the same as before.** `method` is `validated` only when the method agreed with its reference **and** default settings were used **and** the input is inside the validated range; otherwise `not_validated: <reason>` (custom settings, input outside validation, state not validated). Failed known-biology checks go in `biology_checks`. The derived old `validated` flag = method validated and no biology check failed, which is exactly today's rule, so the Limits line, the "rests on unvalidated calls" label and the IDs given to the model do not change.
4. **FGA and wGII stay continuous; no new ploidy re-runs.** Findings that use the baseline (arm calls, aneuploidy score, gene gain/loss, FGA, wGII) get a bundle fact `baseline_range`: the ploidy interval over which round(ploidy) gives the same baseline (half-to-even, as the code does: 1.50–2.50 gives 2; 2.50 exclusive to 3.50 inclusive gives 4 at 3.50, and so on). The report line is built from that fact: re-run calls are "not informative"; FGA and wGII are "measured against baseline 2, which holds for ploidy 1.50–2.50" (no claim of a test). Breakpoint candidates use the correct side of each half-to-even boundary.
5. **"Supplied by you" = purity when you gave it, and ploidy when the caller's ploidy was used** (`ploidy_source` not "segments"). The liver's ploidy 1.90 came from the segments (`ploidy_source: segments`), so "Onca's estimate: 1.90" stays correct. When ploidy is supplied, the assumptions lines say "your ploidy" and flip points are measured from it.
6. **The no-change count covers only genes assessed as neutral.** `not_covered` and `not_assessed` (X/Y gain/loss) genes are counted separately in the same entry: "N of 620 with no copy-number change detected at segment resolution; M not assessed (X/Y genes, or no segment covers them)". **`partial` keeps its current meaning** (overlapping segments disagree in state) and is shown with the share of the gene's length in its called state and the other state(s): "IRF2 deep deletion (partial: 90% of the gene at < 0.5 copies, the rest at 1.00)".

### 5.8 Deferred minors folded in

From the traceable-report final review: two chr6 regions sharing one label (fixed by 5.3 item 2); gene names dropped from a region label when the region is cited before its gene; `test_departures_value_has_no_brackets` possibly self-skipping (make it fail when its fixture is missing); re-render the example reports from the committed tree.

## 6. Validation (Harry, 2026-12-11: validated, then confirmed through Claude Science)

1. **Hard tests, hand-computed (TDD).** Flip points (amplification breakpoint at min_cn/factor; baseline breakpoints at x.5; confirmed by re-run; none in range → null), the informative flag, arm placement for genes and regions (including centromere-spanning), peaks (base median, ≥1 above, none), copy levels, the three status fields (including supplied purity and per-state gene validation), both coverage checks failing on a planted missing gene, version-1 bundle → rebuild or refuse.
2. **Pre-written real-data expectations, liver eb1792ee.** Written into the plan before running and checked against the evidence files by the controller first, since some come from Claude Science and are not yet verified:
   - TP53, MAP2K4, NCOR1 (17p), MYC (8q) and BRCA1 appear in the report with state and copy level;
   - the 6p region shows peaks seg00059 (6.00) and seg00061 (5.00) on a 4.00 base;
   - its flip point is just above ploidy 2.00;
   - the chr6:63.9 Mb region is titled 6q and says 6q is called lost;
   - IRF2 shows as partial with its share;
   - purity shows "supplied by you";
   - the homozygous-deletion share shows "<0.01%";
   - the ploidy-not-informative line appears with the 1.50–2.50 range.
   For the demo (ploidy 2.59), the expectations are written once its bundle is rebuilt: it is near a rounding boundary, so its ploidy tests should be informative.
3. **Claude Science read** of both re-rendered reports plus their evidence files, asked one question: does anything in the evidence fail to appear in the report, or does the report claim more than the evidence supports? Its findings are verified against the files before acting, as on 2026-12-10.

Re-rendering uses the stored model text (`scripts/render_report_offline.py`); no paid model call is needed. The model's own lines are unchanged.

## 7. Constraints

- Deterministic: same input, same bundle, same report.
- Evidence only: the policy filter and the prognosis ban are unchanged.
- The report must not get much longer: new content goes in one line per chromosome or in folded Detail.
- The suite runs only through `pixi run test`; ruff via `--check` or the env binary (see the memory notes on reformatting).
- Built on top of `traceable-report`. That branch is merged to main first if Harry agrees, or this work branches from it.

## 8. Left to the builder

- Exact column formats and test layout.
- The two example analyses live in WSL (`~/onca-data/analyses/...`); re-renders run there.
- Where the breakpoint list lives in code (per tool, next to `depends_on`).
- How to compute the partial-overlap share if `partial` doesn't already carry it.

## 9. Order of work

1. Bundle schema 2: the new columns, the three status fields, the old-flag shim, the manifest, the version-1 rebuild.
2. Flip points and the informative flag.
3. Gene homes (`shown_in`), the build coverage check.
4. Report rendering: status display, region titles and placement, peaks, other changed genes, copy levels, the no-change entry, the assumptions lines, limits.
5. Render coverage check; deferred minors.
6. Re-render both examples; check the pre-written expectations; methods log.
7. Claude Science read; fix what is verified; final review.
