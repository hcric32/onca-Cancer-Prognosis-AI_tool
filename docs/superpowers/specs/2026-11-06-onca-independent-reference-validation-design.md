# Onca sub-project 6, stage 1b: independent-reference validation — design

Date: 2026-11-06. Status: draft, awaiting Harry's approval.

Thorsson Table S1 is kept locally at `papers/NIHMS958212-supplement-2.xlsx` (not tracked in
git); its SHA-256 is recorded with the registry.

## 1. Intent and why

Stage 1 (known-biology checks, merged 2026-11-05) passed all 22 checks. Four outputs still
show "not validated" because of older evidence:

| Output | Known-biology | Why still not validated |
|---|---|---|
| `gene_cn` | 8/8 passed | deep deletion vs GISTIC −2 failed (κ 0.286); amplification passed (κ 0.529, bar 0.50) |
| `wgii` | 1/1 passed | failed vs ASCAT `GI`, which is a different measure (plain fraction altered, not Burrell's weighted index) |
| `ploidy.fraction_genome_altered` (FGA) | 1/1 passed | never had a caller check |
| `wgd.fraction_major_cn_ge_2` (major-CN fraction) | 1/1 passed | never had a caller check |

Harry's aim (2026-11-06): "the best case scenario is to obviously use published papers that
have real facts". So each output gets checked against an independent published reference where
one exists. Where no published per-tumour values exist, it gets an independent recount on a
different caller's data, labelled honestly as such. His standing rulings still apply: the most
honest answer, failures shown and never hidden, and an output is validated only if every check
passes (the strict rule from stage 1).

## 2. What exists to compare against (checked 2026-11-06)

| Source | What it has | Status |
|---|---|---|
| Thorsson et al. 2018, *Immunity* 48:812, Table S1 (`NIHMS958212-supplement-2.xlsx`, sheet `PanImmune_MS`) | Per-participant `Fraction Altered` (10,713 non-missing values, median 0.33), `Number of Segments`, `Aneuploidy Score`, `Homologous Recombination Defects`; 12-character participant barcodes | Downloaded by Harry (PMC blocks scripted download). Definition of "altered" **not yet confirmed** from the methods |
| cBioPortal TCGA PanCancer Atlas studies (`*_tcga_pan_can_atlas_2018`) | Per-sample clinical attribute `FRACTION_GENOME_ALTERED` via the open REST API | Confirmed the attribute exists. Definition not yet confirmed (believed to be a log-ratio cut-off on segment means) |
| ABSOLUTE allele-specific segments, `TCGA_mastercalls.abs_segtabs.fixed.txt` (GDC `https://api.gdc.cancer.gov/data/0f4f5701-7b61-41ae-bda9-2805d1ca9781`, 253,061,161 bytes, hg19) | Per segment: `Modal_HSCN_1`, `Modal_HSCN_2`, `Modal_Total_CN`, subclonal columns, `LOH`, `Homozygous_deletion`, `solution` | Open; header confirmed. Not yet downloaded |
| ABSOLUTE purity/ploidy/genome doublings (`TCGA_mastercalls.abs_tables_JSedit.fixed.txt`) | Already in `~/onca-data/validation/pancanatlas/` | In use since M1a+ |
| Burrell et al. 2013, *Nature* 494:492 | wGII **definition**; computed on ~100 TCGA colorectal tumours | **No per-tumour values published.** Supplement checked: gene lists only, no TCGA barcodes in the 49-page PDF |
| Dewhurst et al. 2014, *Cancer Discovery* 4:175 | Uses wGII on TCGA | Publisher blocks automated access; not checked. Not needed for this design |

Kaggle-style re-hosted copies were considered and rejected: same data, no clear origin or
checksums. Only primary sources (GDC, cBioPortal, paper supplements) are used.

## 3. Goals

1. **Split gene copy-number validation by call type.**
   - Amplification calls become validated: GISTIC +2 passed and all known-biology checks on
     amplification passed.
   - Deep-deletion calls stay not validated, with the GISTIC failure shown.
   - Gain/loss/neutral gene calls were never checked against anything, so they stay not
     validated with "no pre-registered check" as the reason.
   - Status text for amplification says it passed narrowly (κ 0.529 against a bar of 0.50).
2. **FGA: published per-tumour comparison.** Thorsson `Fraction Altered` is the main check;
   cBioPortal `FRACTION_GENOME_ALTERED` is a supporting check. Both come from callers other
   than ASCAT.
   - **Both count towards status** (Harry, 2026-11-06): FGA is validated only if both pass.
     cBioPortal gets its own pass mark, set for its looser definition and approved with the
     rest of the registry.
   - If step 1 cannot confirm Thorsson's definition, or finds it is derived from ASCAT data,
     the builder stops and brings it to Harry at the approval step. No quiet swap of
     references. *(Claude's call.)*
3. **wGII: independent recount by the published definition.**
   - Recount Burrell 2013's wGII from ABSOLUTE's segments with a script written only from
     the paper's definition, then compare with Onca's wGII (ASCAT input).
   - Labelled "published method, independent caller", not "published values".
   - Judged on tumours where both callers agree on doubling, with the same coverage floor and
     per-tumour disagreement listing as the major-CN fraction (§5.4). *Claude's call, applying
     Harry's "disagreement should be tumour specific" principle:* wGII crosses callers the
     same way, and earlier data shows it splits sharply on WGD (r 0.95 non-WGD vs 0.68 WGD
     against `GI`).
   - **The old wGII-vs-ASCAT `GI` check is retired** (Harry, 2026-11-06). It is marked
     "superseded: wrong yardstick — `GI` is a different measure (found 2026-09-25)". The
     retirement is recorded with an approval commit **before** the new check runs. It stays
     visible in `concordance-thresholds.md` and the validation docs, but stops counting
     towards status.
4. **Major-CN fraction: independent recount from ABSOLUTE.**
   - Recount the Bielski 2018 measure (fraction of the autosomal genome with major copy
     number ≥ 2) from ABSOLUTE's allele-specific segments, and compare with Onca's value.
   - Pass/fail is judged on tumours where ASCAT and ABSOLUTE agree on doubling.
   - Tumours where they disagree are listed one by one in the validation report (§5.4).
5. **Register every check, with Harry's approval, before anything runs** (as stage 1):
   - pass marks drafted from the sources' own methods;
   - frozen once approved; changing one means a new check with a new id.
6. **Show everything.** Results go in a dated log, and status changes reach the reports, chat
   and browser UI through the existing validation-status machinery.

## 4. Non-goals and anti-goals

- **Not** changing any Onca calculation, threshold or default. This stage measures; it does
  not tune. If a check fails, the failure is recorded and investigated as before, and any
  method change is a separate decision.
- **Not** a focal-regions caller check. That is the next gap and is listed in §8.
- **Not** the per-output TCGA frequency display (next roadmap item).
- **Anti-goal: comparing measures with different definitions and calling a gap a failure of
  Onca.** This repeats the wGII-vs-`GI` mistake. Every check states the reference's definition
  next to Onca's, and the pass mark is chosen knowing the difference.
- **Anti-goal: a recount that shares Onca's code.** A bug shared by Onca and the checker would
  cancel out. The recount must be written independently (§5.3).
- **Anti-goal: hiding caller disagreement inside one all-tumours number.** It is reported per
  tumour.
- **Anti-goal: choosing the subset or pass mark after seeing results.**

## 5. The how — decided

### 5.1 Order of work

0. **Run the stage 1 final review first** (skipped on 2026-11-05). This stage changes the same
   validation code. Fix anything it finds before building on top. The stage 1 ledger flagged a
   minor issue for it: the comparison-chat `rN` trace.
1. Confirm definitions:
   - Thorsson `Fraction Altered` from the paper's methods (Harry can download the PDF if
     scripted access is blocked);
   - cBioPortal `FRACTION_GENOME_ALTERED` from cBioPortal documentation or source.
   Record each definition, with a quote and citation, in the check registry.
2. Download the ABSOLUTE segments. Record the URL, file name and SHA-256 in
   `src/onca/reference/sources.py` (`PANCANATLAS`), as for the existing files. Store Thorsson
   Table S1 and the cBioPortal pull under `~/onca-data/validation/` with their SHA-256 and
   download date (the cBioPortal pull also records the study list and API date).
3. Draft the check registry (§5.5) and give it to Harry for approval. **Nothing runs before
   approval** (commit hash recorded, as in stage 1).
4. Run, record and update statuses (§5.6).

### 5.2 Gene copy-number split

- New status keys, in the same `tool.feature` style as `ploidy.fraction_genome_altered`:
  `gene_cn.amplification`, `gene_cn.deep_deletion`, `gene_cn.gain_loss`. Evidence and dates
  come from the existing concordance-log entries. No new runs are needed for this part.
- Amplification goes to validated only if every check registered against it passes. That
  means GISTIC +2 and the known-biology checks whose call is amplification: EGFR in GBM,
  CCNE1 in OV, ERBB2 in BRCA, plus the matching focal-region checks.
- The CDKN2A deep-deletion checks passed but are filed under deep deletion. They do not
  overturn the GISTIC failure.
- A gene finding shows the validation state of its own call type, so an ERBB2 amplification
  reads validated and a CDKN2A deep deletion reads not validated with its reason. The
  `gene_cn` tool as a whole keeps a mixed state: its summary says which call types are
  validated.
- **Old saved analyses** have a single `gene_cn` validated flag in `results.json` and are
  never rewritten. The report, chat and browser must still read them correctly: they show
  the old flag without error and do not claim the split for a file made before it.

### 5.3 Independent recounts (wGII and major-CN fraction)

- A separate script under `scripts/validation/` reads the ABSOLUTE segments directly. It does
  **not** import any `onca` module (its unit tests check this).
- It is written from the papers' definitions only:
  - wGII: Burrell 2013. Per autosome, the share of length at a copy number different from
    the tumour's baseline ploidy, averaged with equal weight over the 22 autosomes.
  - Major-CN fraction: Bielski 2018. The share of autosomal length with major copy number
    ≥ 2, where major = max(`Modal_HSCN_1`, `Modal_HSCN_2`).
- The builder of this script must not read Onca's `tools/wgii.py` or `tools/genome_state.py`
  while writing it. In subagent-driven work that means a separate subagent given only the
  definitions above, the paper citations and the ABSOLUTE file format.
- Baseline ploidy for the wGII recount comes from ABSOLUTE's own ploidy (abs_tables), rounded
  as the definition requires. The recount documents its own rounding choice with the
  definition.
- ABSOLUTE's subclonal columns are not used; the modal (clonal) copy numbers are. This is
  stated in the registry.

### 5.4 Doubling agreement and per-tumour disagreement (major-CN fraction)

- **Agreement** means ASCAT's doubling call (Onca's WGD on ASCAT input) and ABSOLUTE's
  genome doublings ≥ 1 say the same thing.
- **Main pass/fail** is computed on agreeing tumours only. Two safeguards are registered with
  it:
  - **Coverage floor.** The agreeing set must contain at least **75%** of the matched tumours,
    or the check is reported as "not representative" (a fail under the strict rule). At M1a+
    agreement was 0.826, so this is expected to hold, but it is fixed before running.
  - **Side-by-side report.** The agreeing and disagreeing groups' statistics are shown
    together, so any flattery from the selection is visible.
- **Per-tumour listing.** Every disagreeing tumour is listed in the validation report with:
  - its case id and cancer type;
  - both callers' doubling calls and ploidies;
  - Onca's value and the recount value.
  These are labelled "caller disagreement on doubling", not Onca errors.
- **Attempted workaround, registered as its own secondary check.** For disagreeing tumours,
  rescale ABSOLUTE's allele copy numbers by (ASCAT ploidy ÷ ABSOLUTE ploidy), round, and
  recount. This tests whether the gap is just the choice of doubling solution. It is reported
  alongside the main check:
  - if it passes its own pass mark, the report says the disagreement is explained by solution
    choice;
  - if it fails, the tumours stay listed as unexplained disagreement.
  Whether this secondary check counts towards validated status is decided by Harry at the
  approval step (§9).

### 5.5 Check registry

- New file `src/onca/data/independent_reference_checks.json`, mirrored in
  `docs/validation/independent-reference-checks.md`. Same pattern as
  `known_biology_checks.json`.
- Each check records:
  - id and output key;
  - the reference (citation, file, SHA-256);
  - both definitions, quoted;
  - the matching rule (barcodes; see §7);
  - the statistic and the pass mark;
  - any stratification;
  - the approval commit.
- **Statistics and pass marks** are drafted at step 3 and approved by Harry. Defaults the
  draft starts from:
  - Same definition (recounts): Pearson r ≥ 0.90, as for the earlier caller checks, plus
    median |difference| reported.
  - Different definition (FGA vs Thorsson or cBioPortal log-ratio cut-offs): Spearman ρ, with
    the bar set from the expected definition gap. The draft proposes a number and explains it.
- **Purity stratification.**
  - Every FGA result is also reported by ABSOLUTE purity band (≤0.4, 0.4–0.6, 0.6–0.8, >0.8),
    the same bands as the deep-deletion investigation.
  - Log-ratio thresholds make low-purity tumours look less altered. The split shows whether a
    gap is a purity effect.
  - The bands are reported, not separately pass/fail, unless Harry decides otherwise at
    approval.

### 5.6 Running and recording

- Run test(s) under the `reference` pytest marker, as stage 1, writing a results JSON under
  `~/onca-data/validation/`.
- **Structured record of caller checks.** Today the status loader applies the strict rule
  only to known-biology outcomes; caller checks live as text in `evidence`.
  - This stage adds a structured record for caller and independent-reference checks.
  - Each check carries `counts_toward_status` (true by default) and an optional
    `superseded_by` with reason and approval commit.
  - Superseded checks are shown but skipped by the strict rule.
  - The existing caller checks (GISTIC ±2, ASCAT/ABSOLUTE, Taylor, Drews, `GI`) are entered
    from the concordance log with their recorded values; nothing is re-run for this.
  - The ploidy/WGD-vs-ABSOLUTE failures keep their recorded owner exception (2026-10-01).
- A recorder updates `validation_status.json`:
  - an output becomes validated only when **every** non-superseded check on it that counts
    towards status (caller, known-biology and independent-reference) passes, or carries a
    recorded owner exception;
  - a failure removes validated and is shown on the exact results, as stage 1 does.
- Dated results table in `docs/validation/independent-reference-checks.md`. Failures are
  investigated with cause and action in `concordance-thresholds.md`, as before.
- A methods-log entry for the day.

## 6. Constraints

- Tests run in WSL: `~/.pixi/bin/pixi run test` (pixi is not on Windows); reference tests with
  `-m reference`. Ruff and mypy clean.
- No model (API) calls; this work costs nothing beyond compute.
- Saved analysis and comparison folders are never rewritten.
- Data stays local under `~/onca-data`; nothing about user tumours leaves the machine.
- hg19 throughout (ABSOLUTE segments, ASCAT store and Thorsson are all PanCanAtlas hg19).

## 7. Left to the builder

- Barcode matching:
  - Thorsson uses 12-character participant barcodes, cBioPortal uses sample ids (`-01`), and
    ABSOLUTE uses `-01`-style sample ids.
  - Pick one primary tumour per participant with a documented rule, and report how many
    tumours matched at each step.
- How the per-call validation state for gene findings is stored and displayed, within the
  existing `validation_status` machinery.
- The format of the per-tumour disagreement listing (table in the markdown log, plus a TSV
  under `~/onca-data/validation/`).
- How to fetch cBioPortal (REST API, all 32 PanCanAtlas studies) and record the pull date.

## 8. Known gaps after this stage

- Focal regions have no caller check (next gap).
- CIN reference percentiles remain not validated (built from whole-number input).
- Ploidy/WGD keep the mandatory ASCAT-vs-ABSOLUTE caveat.

## 9. Decisions Harry makes at the approval step (not before)

- The exact pass marks and statistics in the drafted registry.
- Whether the rescaled-solution secondary check (§5.4) counts towards validated status, or is
  reported only.
- Whether purity bands are reported only, or individually pass/fail.
