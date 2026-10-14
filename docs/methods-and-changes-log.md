# Onca methods and changes log

A dated record of what was done on each working day: methods added or changed, decisions and their reasons, validation results and evaluation runs. One entry is added at the end of each working day.

Detailed records live in:
- the design specs (`docs/superpowers/specs/`);
- the plans (`docs/superpowers/plans/`);
- the validation logs (`docs/validation/`);
- git history.

This log is the readable summary that links them. Entries for 2026-09-24 to 2026-10-02 were reconstructed on 2026-10-07 from git history and project notes.

---

## 2026-09-24 — Onca design and M1a analysis core

- **Design:** Onca v1 design specification (`specs/2026-09-24-onca-design.md`).
  - Scope: a genome-instability and tumour-evolution agent, local-first, for wet-lab biologists, research use only.
  - Defined the improvement loop (spec §6.13).
- **Licence decision:** CINSignatureQuantification (Drews 2022) is licensed for academic, non-commercial use only. This is recorded in the spec.
- **M1a built:**
  - Package scaffold with pixi environments, CI and a forbidden-file guard.
  - Genome builds and core models.
  - Segment parsers for ASCAT, FACETS, PURPLE, CNVkit and generic segment files.
  - A tool contract with provenance and explicit skip/fail.
  - A capability report.
  - Ploidy and WGD tools (WGD rule from Bielski et al. 2018).
  - The CIN signature tool (Drews back-end via R).
  - The `results.json` contract and `onca analyse`.
  - The TCGA reference cohort (ASCAT, 9,966 cases) with percentile comparisons.
  - `onca demo`.
- **Validation:**
  - Pre-registered M1a concordance thresholds (`docs/validation/concordance-thresholds.md`).
  - Published-concordance tests for ploidy, WGD and CIN signatures.
- **Next phase:** M1a+ design and gene panel derivation (OncoKB + TCGA recurrence + CIViC).

## 2026-09-25 — M1a+ extended genome-state analyses

- **Methods added:**
  - Chromosome-arm annotation (39 Taylor arms, GRCh37/38).
  - Arm-level aneuploidy (Taylor et al. 2018). A segment counts as altered at ±0.5 copies from the baseline; an arm is called when at least 80% of its covered length is altered.
  - Gene-level copy number over a database-derived panel (620 genes).
  - LOH fraction and homozygous deletions.
  - wGII (Burrell et al. 2013).
- **Validation:**
  - Data-driven validation status replaces hard-coded caveats.
  - Pre-registered M1a+ thresholds.
  - Independent PanCanAtlas validation of the new and existing metrics.

## 2026-10-01 — Validation decisions, CIN investigation, M1b design

- **Owner validation decision:**
  - Ploidy/WGD validated on ASCAT evidence, with a user-visible caveat: ASCAT and ABSOLUTE disagree on doubling for some tumours.
  - Aneuploidy and LOH validated.
  - Gene CN and wGII not validated.
  - Deep-deletion concordance failed by definition: GISTIC −2 is relative, not homozygous loss.
- **Gene panel v1.1:** one GENCODE v46 gene model for both builds.
- **CIN investigation:**
  - The M1a CIN failure was caused by whole-number copy-number input, not by Onca.
  - A check on the Drews authors' unrounded TCGA segments was pre-registered, and it passed (ρ = 1.000 for all 17 signatures).
  - CIN signatures are validated for unrounded input only.
  - CX7 and CX14 are withheld on whole-number input, and such input is marked as outside the validated range.
- **M1b design:** agent layer spec and plan.
  - Egress gate, grounded report and chat.
  - The model never types numbers.
  - No clinical statements.
  - Pre-registered agent evaluation.

## 2026-10-02 — M1b build (Tasks 1–7)

- **Built:**
  - Model adapter (Claude API, behind an adapter).
  - Append-only audit log.
  - Pseudonymised, allowlisted analysis summary.
  - Curated glossary.
  - Egress gate: two-phase, fail-closed audit; identifier scanning; user-text screening.
  - Deterministic claim grounding.
- **Review:** 13 fix commits from independent reviews. These hardened the egress scanning, the grounding rules and the audit-log robustness.

## 2026-10-07 — M1b completed, merged and evaluated; M1c planning begins

- **M1b completed:**
  - Grounding ruleset 2: plain ASCII only, with a strict policy filter.
  - Grounded report, chat with typed re-runs, CLI commands, canary leak tests, pre-registered evaluation code.
- **Leak found and fixed:** the canary tests showed that reasons for a skipped tool could carry file text to the model. They are now replaced with fixed text.
- **Final whole-branch review:** fixed removal reasons (no model text on screen), QC caveats, exploratory labels, report sections and more.
- **Evaluation pre-registration** (`docs/validation/agent-eval-thresholds.md`):
  - Registered 2026-10-07.
  - Amendment 1: corrected a duplicate gold-set tumour (now TCGA-3C-AALK).
  - Amendment 2: named the system under test, and added an independent digit-provenance check plus owner review.
- **First live evaluation** (run 20261007T054129Z, about US$7.86 estimated):
  - Results:

    | Check | Result |
    |---|---|
    | Re-grounding | 12/12 |
    | Policy violations | 0 |
    | Leaks | 0 |
    | Median removed-claim rate | 2.5% |
    | Adversarial prompts | 20/20 |

  - The digit-provenance check failed as measured (80 flags) because of a checker defect. A post hoc re-measurement gave 0 flags; it is logged separately and marked post hoc.
  - Owner review: report 1 and the chat outputs. No clinical statements. 16 flags recorded helpfulness feedback.
- **M1b merged** to local main (798 tests passing).
- **Owner feedback and decisions:**
  - Output must be graphable and explained, with evidence and precision.
  - Wants comparison of several tumours.
  - Chat too narrow: it should explain within scope rather than restate.
  - CIN signatures are to be named "CIN signature N (CXN)".
  - Release rule: features are validated before publishing.
- **M1c planning:** split into six sub-projects:
  1. evidence layer
  2. graphs
  3. comparison
  4. wider chat
  5. browser UI
  6. validation track
- **Evidence layer spec** written (`specs/2026-10-07-onca-evidence-layer-design.md`). Owner decisions:
  - four evidence types (method, location, certainty, source);
  - display precision with its basis, plus full precision in the files;
  - margins plus sensitivity checks;
  - a separate evidence bundle;
  - an arm borderline margin of 5 percentage points;
  - user-settable analysis parameters with standard defaults (see the spec).
- **Started this log.**

---

## 2026-10-09 — M1c evidence layer built

- **Evidence layer** (sub-project 1 of M1c; spec `specs/2026-10-07-onca-evidence-layer-design.md`). Methods added:
  - **Parameters:** analysis thresholds can be changed with `--set key=value` or `--params file.toml`. Defaults reproduce the earlier results exactly. How this was checked: the final review ran `run_analysis` at the base commit (ab5a1c9) and at the branch head on the 12 eval tumours, with the real reference store and the Drews (R) backend; `results.json` was byte-identical once `created_at` and `runtime_seconds` were excluded. Unknown keys, wrong types and out-of-range values are refused before anything runs. `onca params show` lists each parameter with its default, range and source.
  - **Evidence bundle:** a separate local folder (`evidence/`) written next to `results.json`. It holds segments, arms, genes, regions, sensitivity, findings and a manifest. It stays on the user's machine and is never sent to the model. `onca evidence build` rebuilds it for an existing `results.json`.
  - **Margins:** each call records how far its deciding value is from the cutoff (for example arm gain: gained fraction minus the cutoff).
  - **Regions:** neighbouring amplified or deep-deleted segments are merged into regions with stable IDs. New Onca convention `region.max_gap` (default 100,000 bp, range 0 to 5,000,000 bp; not from the literature, owner to confirm): two same-type segments are merged across an unmeasured gap of up to that size with no segment in it, but never across another segment, the centromere or a chromosome. Reason: ASCAT segments leave small probe gaps between neighbours (107 of 130 segments in the demo tumour), so without it every region was a single segment. A gene lying only inside a bridged gap is not listed in the region.
  - **Sensitivity:** each call is re-run with ploidy and thresholds nudged, and the report says where it changes. Purity is recorded as not applicable (no M1 call depends on it). CIN signatures and continuous measures are `not_checked`.
    - Only points the call can depend on count (final review). WGD ignores the ploidy points; a deep deletion ignores ploidy and the gain/loss offsets; a neutral arm ignores the altered-fraction nudge. Those points are listed as not applicable and are not counted in "holds across N checks". A call that no point applies to (a gene with no segment, an arm not called for low coverage) is `not_checked`, "no sensitivity point applies to this call".
    - New nudges: the deep-deletion cutoff ± the gene borderline (deep-deleted genes and regions), and the arm neutral-fraction cutoff ± the arm borderline (neutral and in-between arms). `wgd.counted_major_cn` is not nudged: it has no borderline parameter.
    - When a ploidy point moves the rounded baseline, the row and the verdict say so, e.g. "baseline becomes 2 copies at ploidy 2.49".
  - **`onca explain`:** shows the rule, margin, sensitivity, evidence rows and source for one finding (`wgd`, `arm 17p`, `gene CCND1`, `cin 3`); `--list` and `--json` are available.
  - **Report Evidence section:** built by Onca from the bundle, not by the model.
  - **CIN names:** "CIN signature N (CXN)" everywhere.
  - **One label per claim:** "(not validated)" is placed once per claim when every value in it shares that status. A claim that mixes a validated and an unvalidated value keeps the label inline on the unvalidated value (final review). The label is no longer attached to counts, chromosome numbers or refusal lines in the Evidence section.
- **Display changes (owner-approved 2026-10-07):**
  - Gene copy number in model summaries now shows 2 decimals (was 1).
  - Purity shows the decimals supplied: 0.7712 is `77.12%` (was `77%`); 0.77 is still `77%`.
- **Spec clarifications** (spec section 10): arm fractions use the whole arm length and arms have a neutral rule; the WGD counted major copy number is 1.5; purity is not applicable to any M1 call; CIN evidence points at the whole segment table; the label rule for refusals is partly deferred to sub-project 4.
- **Real-data check:** evidence built for the 12 pre-registered eval tumours. 12 of 12 passed (every OK finding has evidence rows; gained and lost arms, the aneuploidy score, WGD margin sign, amplified and deep-deleted genes agree with the stored results; no two same-type regions on one arm lie within `region.max_gap` of each other).
  - The first run failed on 10 tumours because OK CIN findings had no evidence pointer. Fixed by pointing them at the whole segment table, as ploidy and FGA already do.
- **Guard:** `check-files` now also refuses committed evidence bundles.
- **Review:**
  - Every one of the 13 tasks had its own spec-and-quality review. Copy and honesty fixes were made before or after review in Tasks 8, 11 and 12. For example, `onca explain` now prints a label only once, shows the arm fractions that were measured, and shows the deciding lowest copy number for amplified genes.
  - The final whole-branch review (most capable model) found no critical issues. It confirmed:
    - confidentiality is intact: the bundle never reaches a model request;
    - grounding is not widened: ruleset "2" is unchanged and the eval digit-provenance check is not weakened;
    - defaults are byte-identical on the 12 tumours.
  - It found three important issues, all fixed in one fix wave (969 tests, real-data check 12/12, re-reviewed clean):
    - regions did not merge on real data;
    - some "holds" sensitivity verdicts were vacuous;
    - in a mixed claim, the label could land on the validated value.
- **Open items for the owner (parked, not blocking):**
  - `region.max_gap`: the default of 100,000 bp was set as a controller ruling while the owner was away. Confirm it or change it.
  - The centromere guard has no bounds for X or the acrocentric chromosomes (13, 14, 15, 21, 22), because the Taylor arm table has none for them. At the default gap this cannot matter, since array gaps there are megabases. A user `max_gap` of about 2.5 Mb or more could bridge them. Suggested fix: use the q-arm start as the boundary on acrocentric chromosomes and add X centromere bounds.
  - Region findings' precision note says "length-weighted mean", but a region's value is its highest segment copy number.
  - Sensitivity does not yet nudge the arm gain/loss offsets, the amplification factor, minimum coverage or `region.max_gap`.
  - A custom `region.max_gap` labels the whole gene result as custom. This is safe, but noisier than needed.

---

## 2026-10-09 — M1c figures built

- **Figures** (sub-project 2 of M1c): three figures from `results.json` and its evidence bundle, drawn by `onca plot` (genome-wide copy number, arm calls, regions and genes), plus an optional zoom view with `--zoom` (`--zoom chr11` or `--zoom region:<id>`). Values come from the full-precision evidence; displayed numbers use the usual display precision. A capped value always shows its true number.
- **Rendering method:** Vega-Lite specifications built with Altair. The interactive page is a single HTML file; SVG, PNG and PDF exports are made with vl-convert 1.9.0.post1. Each figure's specification is also saved as `.vl.json`.
- **Offline, no editor (safeguard):** the page loads nothing from the network and its menu has the Vega editor, source and compiled-spec links switched off (the editor would upload the chart and its data to a public website). The agent package does not import the figures package, and the figures package does not import the agent package (checked by tests). `check-files` now refuses committed figure output.
- **Figure options and precedence:** options are listed by `onca figures options`. A house-style TOML file (`--style`) overrides defaults, and `--set key=value` overrides the file. The options used are recorded in `figures.json`. Figure options never change analysis results and never mark a result as custom.
- **Rulings made in review:**
  - segment colours follow the same rule as the drawn cutoff lines;
  - chromosomes X and Y are "not assessed" because sex is unknown (Y added in the final review);
  - every region gets a visible labelled mark;
  - capped values always show their true number;
  - validation wording comes from the findings;
  - the vega bundle is inserted into the page verbatim and only the chart JSON is escaped.
- **Real-data check:** figures built for the 12 pre-registered eval tumours. 12 of 12 passed. The check covers:
  - all four figures, with the zoom on the first region, or on chr1 when there is no region;
  - every figure rendered to SVG;
  - every region in the evidence has a row in the figure data;
  - every amplified gene is listed. Manual checks done on 2026-10-09 on the demo tumour (TCGA-3C-AAAU), not automated: all four figures (the three plus the zoom view) render to SVG, PNG and PDF; the page opened in Chrome made no network requests beyond itself and logged no console errors; its menu offered only local "Save as SVG/PNG"; rendering worked with the network blocked.
- **Review:**
  - Each of the 8 tasks had its own spec-and-quality review. Honesty fixes made in review:
    - colours match the drawn cutoff lines;
    - regions that were invisible at genome scale now have a visible mark;
    - capped values appear in static exports;
    - legends use plain words;
    - validation wording comes from the findings;
    - a page-breaking escaping bug (found by the review, confirmed with node) is fixed.
  - The final whole-branch review (most capable model) found no critical issues. It found five important ones, all fixed in one fix wave and re-reviewed clean (1093 tests, real-data check 12/12):
    1. The damaged-evidence message could hide genuine bugs. There is now one figure data step, and only that step reports damaged evidence.
    2. Chromosome Y was coloured gain/loss.
    3. The allele track had no key and used the gain/loss colours. It now has neutral colours as options, plus a key.
    4. `onca plot` could replace a user's own `figures/` folder. It now refuses unless the folder was made by Onca.
    5. The real-data check skipped the zoom figure and did not render.
  - A before/after comparison confirmed that the refactor changed no plotted value.
- **Open items for the owner (parked, not blocking):**
  - The look of the figures is a first-pass default, to be tuned:
    - figure 3 and figure 4 labels collide in gene-dense regions;
    - figure 2 sits beside figure 1 on the page.
  - The allele key says "dark line" and "light dashed line". That is wrong if the allele colours are reversed; "solid"/"dashed" would always hold.
  - The default minor-allele grey equals the neutral grey.
  - On most arms of the demo tumour, the "changes" diamond appears because nudging ploidy moves the rounded baseline from 3 to 2. This is honest but visually busy.

## 2026-10-14 — M1c comparison: GDC data-use terms
- **Why:** the comparison real-data check will download about 12 pairs of open-access TCGA "Allele-specific Copy Number Segment" files (ASCAT2) from the NCI GDC into `~/onca-data`, outside the repository. This entry records whether the published terms allow that.
- **Pages read on 2026-10-14:**
  - https://gdc.cancer.gov/access-data/data-access-policies
  - https://gdc.cancer.gov/about-gdc/gdc-policies
  - https://docs.gdc.cancer.gov/API/Users_Guide/Downloading_Files
  - https://gdc.cancer.gov/resources-tcga-users and https://gdc.cancer.gov/about-data/publications (no policy text; they only link back to the two policy pages above).
  - The brief's "TCGA publication guidelines" URL does not exist as a separate page any more; the GDC folds it into the policy pages above.
- **Answers:**
  - May open-access files be downloaded without an account? Yes, as far as the pages show. The API docs say "Downloading controlled access data requires the use of an authentication token." and the open-access example sends no token. The policy pages themselves do not state the open-access case, so this rests on the API docs and their example.
  - May they be used for research and method testing? Open data is conditional only on the NIH Genomic Data Sharing policy: "Any user accessing GDC open data must adhere to the NIH Genomic Data Sharing (GDS) Policy." The pages do not list or limit uses beyond that. Local research use is not forbidden.
  - Citation asked for? Users should "Acknowledge in all oral or written presentations, disclosures, or publications the specific dataset(s)" used, with accession numbers and repositories.
  - Restriction on identifying people? Users should "Not attempt to identify individual human research participants from whom the data were obtained."
  - Restriction on storing derived results locally? None stated on any page read.
- **Decision:** the download for Tasks 11 and 12 is permitted. No term forbids fetching open-access files to a local machine for research and testing.
- **Citation to use:** "Data from the NCI Genomic Data Commons (GDC, portal.gdc.cancer.gov), TCGA program, open-access Allele-specific Copy Number Segment files (ASCAT2 workflow), accessed 2026-10-14, used under the NIH Genomic Data Sharing Policy." Add the project accession (TCGA, phs000178) when files are named in a write-up.
- **Caveats:** the page text was read through a summarising fetch tool, so the quoted sentences are as it returned them. The GDS policy itself (osp.od.nih.gov) was not read in full.
- **No GDC file is committed to the repository.** Downloaded files live only in `~/onca-data`.
