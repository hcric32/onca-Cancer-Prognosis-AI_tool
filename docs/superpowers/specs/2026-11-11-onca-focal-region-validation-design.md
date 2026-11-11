# Onca sub-project 6, stage 1c: focal-region validation — design

Date: 2026-11-11. Status: draft, awaiting Harry's approval.

## 1. Intent and why

Focal regions are the last main Onca output with no caller check (spec 2026-11-06 §8).
A region is a run of neighbouring segments that are all amplified (each ≥
`gene.amp_ploidy_factor` × ploidy, default 2.0) or all deep-deleted (each <
`gene.deep_deletion_cn`, default 0.5 copies), merged across unmeasured gaps up to
`region.max_gap` (default 100 kb), never across another segment or the centromere
(`src/onca/tools/gene_cn.py`, `_region_finding`).

What exists today:

- Four known-biology checks on regions passed on 2026-11-05 (Zack 2013 GISTIC peaks: EGFR and
  CDKN2A in GBM, ERBB2 in BRCA, CCNE1 in OV). They show the right cancer types carry these
  regions more often. They say nothing about whether a given tumour's regions are right.
- No per-tumour check of regions against any other caller.

Harry's aim (2026-11-11): "everything needs to be backed by papers". Where no paper gives a
pass mark, the AI side makes "a best educated judgement of the data using what evidence is
available": Claude drafts the pass mark from the closest published evidence, writes the
reasoning next to it, and freezes it before any result is seen; Harry approves it as before.
It does **not** mean Onca decides at run time whether its own check passed.

Standing rulings still apply: the most honest answer; failures shown, never hidden; validated
only if every counting check passes (the strict rule).

## 2. Goals

1. **Per-tumour check of Onca's regions against an independent recount on ABSOLUTE.**
   Recount regions from the published TCGA ABSOLUTE allele-specific segments (Carter 2012
   method; PanCanAtlas release used by Taylor 2018), the same file pinned in stage 1b
   (`TCGA_mastercalls.abs_segtabs.fixed.txt`, SHA in `src/onca/reference/sources.py`), using
   Onca's published region definition. Compare with Onca's regions on ASCAT input, tumour by
   tumour.
2. **Amplification and deep-deletion regions judged separately**, with their own status keys,
   so one can be validated without the other (as gene copy number was split in stage 1b).
3. **Register every check with Harry's approval before anything runs.** Pass marks drafted
   with written reasoning from published evidence, frozen once approved.
4. **Show everything**: dated results, per-tumour disagreement listing, status changes reaching
   reports, chat and browser UI through the existing validation-status machinery.

## 3. Non-goals and anti-goals

- **Not** changing any Onca calculation, threshold or default. This stage measures.
- **Not** recurrent-peak frequency checks across cancer types (the four Zack checks cover a
  slice; more can be a later stage).
- **Not** the TCGA frequency display (next roadmap item).
- **Not** revisiting the gene-level deep-deletion vs GISTIC failure. Gene calls keep their
  current status; this stage only adds region keys.
- **Anti-goal: Onca judging itself.** The pass mark is fixed in the registry before the run.
- **Anti-goal: comparing different definitions and calling the gap Onca's failure** (the
  wGII-vs-`GI` mistake). The recount uses Onca's definition; GISTIC's relative −2/+2 is not
  the comparator.
- **Anti-goal: a recount that shares Onca's code.** Written independently (§4.2).
- **Anti-goal: hiding caller disagreement in one pooled number.** Listed per tumour.
- **Anti-goal: choosing the subset, matching rule or pass mark after seeing results.**

## 4. The how — decided

### 4.1 Order of work

1. Confirm the ABSOLUTE file still matches its pinned SHA-256; record the columns used.
2. Write the independent region recount (§4.2) and its unit tests.
3. Draft the check registry (§4.4) with pass marks and reasoning; give it to Harry.
   **Nothing runs before approval** (approval commit recorded).
4. Run, record, update statuses (§4.5).

### 4.2 Independent recount

- A separate script under `scripts/validation/` reads the ABSOLUTE segments directly and does
  **not** import any `onca` module (unit test checks this), as in stage 1b.
- Written from the definition in §1 only, given as text; the builder must not read
  `src/onca/tools/gene_cn.py` while writing it (in subagent-driven work: a separate subagent
  given only the definition, the ABSOLUTE file format and the arm/centromere table path).
- Copy number: ABSOLUTE `Modal_Total_CN` (clonal). Subclonal columns not used.
- Ploidy for the amplification cut: ABSOLUTE's own ploidy (abs_tables), as stage 1b did for
  wGII.
- Centromere positions: the same published hg19 cytoband source Onca uses
  (`src/onca/data/arms_GRCh37.tsv` may be read as data; it is not code).
- Output per tumour: list of regions (type, chromosome, start, end, peak/lowest CN).

### 4.3 Matching and doubling agreement

- **Region match (counting):** the comparison tool's reciprocal grouped rule,
  `match_regions` in `src/onca/compare/regions.py` at overlap 0.5: overlapping same-type
  regions on both sides form a group; the group is shared only if the overlap covers ≥ 0.5 of
  each side's total length; `shared_split` counts as shared, `partly_overlapping` does not.
  Reusing this matcher is allowed: it is the evaluator, not the recount, and it is what Onca
  users already see as "the same region". *Claude's call:* it is stricter about edges than a
  one-sided rule, so it is the more honest test of "the same region".
- **Region match (reported only):** a one-sided rule (Onca region ≥ 50% covered by a recount
  region of the same type), so a small Onca amplicon inside a large ABSOLUTE region is visible
  as such.
- **Chromosomes:** autosomes only, as in stage 1b. Regions on X and Y keep reading not
  validated, with the reason "no check covers sex-chromosome regions". *Claude's call:* sex
  chromosome copy number depends on sex and is handled differently by the two callers.
- **Per-tumour judging set:** tumours where Onca's WGD (ASCAT input) and ABSOLUTE genome
  doublings ≥ 1 agree, with the 0.75 coverage floor from stage 1b ("not representative" =
  fail under the strict rule). Amplification uses a ploidy-relative cut, so a different
  doubling solution changes the calls by design.
- **One primary tumour per participant**, same rule and step counts as stage 1b.
- Tumours with no regions in either caller are counted and reported but carry no match
  information.

### 4.4 Check registry

- New entries in `src/onca/data/independent_reference_checks.json` and
  `docs/validation/independent-reference-checks.md` (same pattern and fields as stage 1b:
  id, output key, reference with SHA, both definitions quoted, matching rule, statistic, pass
  mark, derivation, approval commit).
- At least two counting checks: one for amplification regions, one for deep-deletion regions.
- **Statistic and pass mark: drafted by Claude at step 3** with a written derivation citing
  the closest published evidence (e.g. stage 1b agreement figures, gene amplification κ vs
  GISTIC, published ASCAT/ABSOLUTE comparisons if found). If no published region-level
  agreement figure exists, the derivation says so (as the cBioPortal entry did) and explains
  the judgement.
- Reported only (not counting) unless Harry decides otherwise at approval:
  - results by ABSOLUTE purity band (≤0.4, 0.4–0.6, 0.6–0.8, >0.8, plus "no purity");
  - results on doubling-disagreeing tumours;
  - deep-deletion regions vs ABSOLUTE's own `Homozygous_deletion` flag (a published
    absolute homozygous-deletion call, the ground truth suggested in the 2026-10-01 log).
    *Claude's call.*

### 4.5 Running and recording

- Run test under the `reference` marker, writing results JSON and a per-tumour TSV under
  `~/onca-data/validation/`.
- New status keys for regions (e.g. `gene_cn.regions.amplification`,
  `gene_cn.regions.deep_deletion`); region findings read their own key instead of the gene
  call key. Old saved analyses are never rewritten and still read correctly (as stage 1b
  §5.2).
- **The four Zack region checks:** the frozen entries stay where they are, on the gene keys,
  so `gene_cn.amplification` keeps the evidence it was approved on. Copies are registered on
  the region keys with new ids, in the step 3 approval package (same pass marks, same
  sources; their 2026-11-05 results are re-run, not copied). *Claude's call.*
- **No interim downgrade:** the switch of region findings to their own keys ships in the same
  change as the recorded results, so users never see a "not checked" state. If a check fails,
  those regions read not validated with the failure shown. That is intended.
- **GISTIC checks are not inherited** by the region keys (Harry asked for Claude's best
  judgement, 2026-11-11; Claude recommended this). GISTIC ±2 is a relative log-ratio call, a
  different definition from Onca's absolute cuts (the deep-deletion investigation, 2026-10-01),
  so carrying its failure over would repeat the wGII-vs-`GI` mistake. Region keys are judged on
  the ABSOLUTE recount checks plus the copied Zack checks. If deep-deletion regions pass while
  deep-deletion gene calls stay not validated, region text says the region was judged against
  ABSOLUTE and the gene call against GISTIC.
- Recorder applies the existing strict rule; failures are recorded with cause and action in
  `concordance-thresholds.md`.
- Dated results table, methods-log entry for the day.

## 5. Constraints

- Tests in WSL: `~/.pixi/bin/pixi run test`; reference tests with `-m reference`. Ruff and
  mypy clean. Full suite takes ~9 min and needs memory free.
- No model (API) calls.
- hg19 throughout. Data stays local under `~/onca-data`.
- Saved analysis and comparison folders never rewritten.

## 6. Left to the builder

- Exact status-key names and how region findings look them up, within
  `validation_status.py`.
- Format of the per-tumour listing.
- How tumours with zero regions in both callers are summarised.

## 7. Known follow-up after this stage

- Re-judge gene-level deep-deletion calls against the same ABSOLUTE recount (absolute vs
  absolute) instead of GISTIC −2. Not in this stage.

## 8. Decisions Harry makes at the approval step

- The pass marks and statistics in the drafted registry.
- Whether any reported-only item in §4.4 counts towards status.
