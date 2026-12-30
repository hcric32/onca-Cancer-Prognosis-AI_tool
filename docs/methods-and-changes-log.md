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
  - Arm-level aneuploidy (Taylor et al. 2018). A segment counts as altered at ±0.5 copies from the baseline; an arm is called when at least 80% of its full length is altered (corrected 2026-12-24: this line said "covered length"; the code has always used the full length, and Harry chose to keep it).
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

---

## 2026-10-14 — M1c comparison built

- **Comparison** (sub-project 3 of M1c; spec `specs/2026-10-14-onca-comparison-design.md`, amendments in its section 12). `onca compare` reads each tumour's `results.json` and evidence bundle and never re-analyses a tumour. `onca plot` draws four comparison figures from `comparison.json`. `onca validation fetch-pairs` downloads the real-data pairs.
- **What is compared and how findings are matched:**
  - genome doubling: one per tumour;
  - arm gain or loss: by arm name;
  - genes: by symbol (every panel gene's call is compared and written to the table; the terminal summary lists only genes amplified or deep-deleted in at least one tumour);
  - regions: by overlap on the genome (below);
  - ploidy, FGA, wGII, LOH fraction, homozygous-deletion fraction, aneuploidy score and CIN signature activities: both values and their difference, no verdict.
  - With `--baseline`, each other tumour is compared with the baseline only; without it every pair is compared. `--related` is the user's declaration and is not tested.
- **Verdicts (seven):** shared, only in, different, partly overlapping, shared (split differently), not comparable, not assessed. Every finding gets exactly one verdict per pair. "Different" (both tumours have an event, not the same one) was added to the verdicts in spec section 12 during planning because arm and gene calls have more than two states; "partly overlapping" and "shared, split differently" are the region verdicts. "Shared" covers two neutral calls, which are not counted as shared events in the summary.
- **Clear or borderline:** a verdict is clear when, in both tumours, the finding is not borderline and its sensitivity status is "holds". Otherwise it is borderline, and a finding whose sensitivity was not checked is borderline with that reason. No new threshold is introduced.
- **Region rule:** two regions of the same type match when each covers at least `compare.region_overlap` of the other (reciprocal overlap). Default 0.5, confirmed by the owner on 2026-10-14; it is a new Onca convention, not a published value. A pair overlapping by less is "partly overlapping"; one region matching two or more regions in the other tumour that together meet the rule is "shared, split differently"; a region with no overlapping region of its type is "only in". The parameter lives in its own `compare` group, is shown by `onca params show` under a separate heading, is recorded in `comparison.json`, and is not accepted by `onca analyse`, so it can never mark a single-tumour result as custom.
- **Why measured values get no verdict:** Onca has no measured figure for how much ploidy, wGII, LOH fraction or CIN activity vary between two samples of one tumour, so any "same" or "different" cutoff would be invented.
- **Difference track (figure 4):** both tumours are cut at every breakpoint either has; each interval takes one copy number per tumour, each relative to its own tumour's baseline copy number (the baseline the arm calls use), and the two are subtracted. Intervals where either tumour has no data are blank. With a baseline there is one track per other tumour; without one the track is drawn only for exactly two tumours. It is a visual aid: its title says it is not a finding and has not been validated. Because each baseline is rounded ploidy, a genome doubling alone shows little or no difference, not always none (a 2.6-ploidy tumour has baseline 3 and its doubled copy baseline 5). When a tumour has no baseline recorded, the track is blank and the pair carries a note saying so.
- **Other figure rulings** (spec section 12): borderline arm calls use the thick outline of the single-tumour arm figure (Vega-Lite cannot hatch a fill) and arms that differ carry a marker; regions are not joined by lines but styled by verdict, with the match in hover text and `notes.txt`; `--zoom chr11` redraws all four figures and `--zoom region:<id>` is refused for a comparison; stacked rows do not pan or zoom with the mouse; at most 6 tumours are drawn by default (`fig.max_tumours`, up to 12).
- **Input format:** the GDC file layout (`Chromosome, Start, End, Copy_Number, Major_Copy_Number, Minor_Copy_Number`) was not readable by the loader, contrary to the spec's first draft. The loader now has a `gdc_ascat` format.
- **Comparison parameters:** parameter values are compared as effective values with defaults filled in, so an explicitly set default equals an unset one and does not make findings "not comparable".
- **Real-data source and selection:**
  - Source: NCI Genomic Data Commons, open-access "Allele-specific Copy Number Segment" files, ASCAT2 workflow, hg38, TCGA program. Data-use terms were checked first (previous entry). The fetch verifies the MD5 the GDC publishes for each file. No GDC file is committed.
  - Selection (`docs/validation/comparison-pairs.md`, code `select_pairs` in `src/onca/reference/gdc_pairs.py`): patients with exactly two tumour samples, a primary and a metastasis or recurrence. Per stratum, projects in name order, one patient at a time from each project in turn (patients in identifier order), until 6 are chosen; a sample with several files uses the lowest file id. Patients with two primaries, an additional new primary, or three or more tumour samples are left out.
  - The GDC listing held 11,104 files; its SHA-256 (JSON, sorted keys) is `852d3ce20d0d1808e1c4988ff79194fe14250a5c76677d4f96bccf369801e3e6`. 12 pairs were chosen (6 metastasis, 6 recurrence) and committed before any pair file was downloaded or analysed.
- **Real-data result:** 12 of 12 pairs passed. For each pair the check asserts structure only, not biology (no truth set exists): the pair compares without error, every finding has exactly one verdict, the verdict counts add up, and all four figures render to SVG. Copy numbers are whole numbers, so CIN signatures are withheld. Verdict counts over the 12 pairs (primary as baseline, all declared related), clear / borderline:

  | Verdict | Clear | Borderline |
  |---|---|---|
  | shared | 4306 | 1254 |
  | only in | 796 | 1471 |
  | different | 167 | 107 |
  | partly overlapping | 16 | 9 |
  | shared, split differently | 7 | 3 |

  Not assessed: 415 (no clear/borderline label). Total 8551 verdicts. Per-pair counts are in `.superpowers/sdd/2026-10-14-onca-comparison/task-11-report.md`. The rounded baselines differed in 4 of the 12 pairs, and one of those also differed in genome-doubling call; the output states this first for those pairs.
- **Review:** each of tasks 1 to 11 had its own spec-and-quality review; fix rounds are in git history (for example the visible region marks, capped differences, chromosome labels and single legend in the comparison figures).
- **Final whole-branch review and its fix wave** (`.superpowers/sdd/2026-10-14-onca-comparison/final-review.md`, fixes in `final-fix-report.md`). Changes users see:
  - **`--out` is guarded.** `onca compare` replaces `--out` as a whole, and before this fix it could delete a tumour folder, a tumour-set `.toml` or a user's file inside a previous comparison folder. It now refuses, and writes nothing, when the folder holds anything besides `comparison.json`, `tables/` and `figures/`, when a tumour's folder or the `.toml` lies inside it, or when it lies inside a tumour's folder. A previous comparison folder holding only those three is still replaced.
  - **A tool that did not run or failed is never read as "no events".** When the arm tool or the gene/region tool did not run or failed in either tumour, it gets one "not assessed" verdict naming the tumour and the reason, so its tool-level finding has exactly one verdict, and the summary heading reads "not assessed in <label>". A failed value tool with no value row gets one with its reason. The real-data check's one-verdict rule now counts tool-level findings.
  - **Figure 3 shows only verdicts that were made.** A region is styled by its verdict only when every pair it takes part in agrees; otherwise it has a dotted "verdict differs by pair" outline, with every pair's verdict in the hover text (genes likewise list every pair). Not assessed and not comparable regions are grey with no outline, never the partly-overlapping dash. A tumour whose regions were not assessed is named with its reason.
  - The real-data check prints its known limits when it runs; `onca validation fetch-pairs` finds the committed list from any folder; the planted-change tests assert one clear verdict.
  - Region overlap 0.5 and the 6-tumour cap are recorded as owner-confirmed in spec section 11.
  - The real-data verdict counts above were recounted after this fix wave (2026-10-14) and are unchanged: no arm, gene or region tool was skipped or failed in any of the 12 pairs.
- **Open items for the owner (parked, not blocking):**
  - **A region found in only one tumour is always borderline.** Onca cannot test how close the other tumour came to calling a region there, so the absent side is marked unsteady and these verdicts are never "clear". Cost: less information on region "only in" verdicts. Could be refined later using segment margins.
  - **Parameter comparison uses effective values.** An explicit default equals an unset one.
  - **Arm verdicts are often borderline on real pairs because of the ploidy sensitivity check.** 115 of the 468 arm comparisons (12 pairs x 39 arms) were borderline (about 25%), and 169 had an unsteady call in either tumour. It varies sharply between pairs: 7 pairs had 1 to 4 borderline arms, 2 had 8 and 13, and 3 had 20, 28 and 29 of 39 (TCGA-DK-A1A6, TCGA-NH-A8F7, TCGA-DH-A669). The counts were not split by cause (margin versus sensitivity), so they do not show that the ploidy check is the only reason. Owner to decide whether arm verdicts need a different sensitivity treatment.
  - **"Primary + primary" patients were left out** (patients whose two samples are both labelled primary; the count was not recorded at selection): the GDC listing does not say whether they are separate regions or repeat profiling. Establish this before including them.
  - **The 12 pairs are not representative of TCGA.** Each stratum is filled round-robin by project name, so the metastasis stratum came from BLCA, BRCA, CESC, COAD, ESCA and HNSC only, and the recurrence stratum from COAD, GBM, LGG, LIHC, LUAD and OV. The list was fixed before analysis and is not to be edited after seeing results.
  - **Visual rough edges** (seen in Task 10, after one fix round): gene names a few kb apart still overlap in figure 3, long region ids run wide, chromosome labels collide on chr19 to 22, and the lowest region label slightly clips the plot bottom. The caveat subtitle is long and repeated on every figure. The look is a first-pass default to tune.
  - Other deferred minor items from the task reviews are in `.superpowers/sdd/2026-10-14-onca-comparison/progress.md` (for example a hand-edited `comparison.json` with an unknown label gives a KeyError). The region tooltip showing only the first pair's verdict was fixed in the final fix wave above.

---

## 2026-10-15 — M1c wider chat 4a built

- **Wider chat, part 4a** (sub-project 4 of M1c; spec `specs/2026-10-14-onca-wider-chat-design.md`, amendments in its section 14). Built over 14 and 15 October on branch `m1c-wider-chat-4a`. Chat now explains calls from the evidence layer, and `onca chat cmp/comparison.json` chats over a comparison. Re-runs from a comparison chat and figures from chat are 4b.
- **Per-turn index:** each request carries a compact index of the findings that say something (calls, borderline flags, sensitivity status) and a count of the quiet ones (neutral arms and genes; "shared" comparisons with no event in either tumour). The model can still look any finding up by id.
- **Lookups and what they send:** new tools `evidence` (rule, margin, sensitivity for one finding) and `chromosome` (what lies on one chromosome), plus `compare_finding` for comparisons. Each result type has a declared allowlist. Results hold Onca-inserted values and fixed text only: no segment rows, no file paths, no barcodes. Genes are placed by arm, not cytoband, because Onca has no cytoband data.
- **Value-slot rule:** numbers reach an answer only as value slots that Onca fills locally; a number the model writes itself still removes the claim. A claim that cites a lookup not made this conversation is removed.
- **Comparison labels:** in claims a tumour appears only as a slot (`{t.A}`) filled locally with the user's label. Outbound, tumours are letter keys, with a `role` only for labels matching the plain vocabulary; any other label is never sent, including through tool results (pinned by a test with a name-like label). Reason: a label such as `tumour_1` holds a digit that grounding would remove, and "metastasis" or "relapse" are blocked words in claim text.
- **Comparison caveats:** Onca-written lines, not model claims. Baseline or genome-doubling differences lead every answer about that pair (with three or more tumours, every pair a lookup bears on); the purity caveat closes any answer that cites an "only in" verdict. A comparison of more than 6 tumours is refused for chat. `--input` is refused for a comparison.
- **Evolution-word list:** in comparison chat, claims containing words that say how or when a change arose are removed ("evolutionary claim"): acquired, gained/lost during, progression-related, evolve*/evolution*, clonal/subclonal, clone*, ancestor*, came from, derived from, seed*. The clone* and seed* stems go slightly beyond the spec list (fail-safe).
- **Closing line:** when an answer rests on values from methods not yet validated, Onca prints one line, "Not yet validated against a truth set: ...", naming exactly those items. A bare result reference never carries an inline label; it is named in the closing line, which also leaves refusal sentences unlabelled.
- **Section 14 amendments** (made while planning): slots for tumour labels; caveats as Onca lines; the 6-tumour refusal; the index counts quiet findings; no comparison re-runs in 4a; genes by arm; closing-line handling of bare references. Full text in the spec.
- **Tests:** planted canaries (paths, labels, barcodes, an evidence-bundle field) never reach a request in single or comparison chat, and results, evidence and comparison folders are byte-identical after a session. A scripted model replays tool calls so the loop runs offline. Full run: 1302 passed, 1 skipped, 55 deselected (the live, money-spending tests). Tasks 1 to 7 each had a spec-and-quality review; fix rounds on tasks 5 and 6 are in git history.
- **Live depth evaluation (written, not run):** `tests/agent_eval/test_chat_depth_eval.py` (marker `llm`) holds the pre-registered questions and checks, with a cost guard of US$5. Its "cited a lookup" check counts a claim citing a lookup-returned ref or an `e<n>` value id.
- **Final-review fix wave** (five Important findings, all fixed test-first): (1) a tumour label that is a single letter or a plain-vocabulary word no longer blocks a question ("What is a gain?" with labels A and B was refused); other labels still block, matched case-sensitively as whole words, with a message naming a tumour label and the letters to use; the chat lists which letter is which tumour at start; role words are no longer rewritten inside Onca text. (2) A measured-value difference in `compare_finding` is shown at the precision of its values (+5%, not +0.05048). (3) Every number in a lookup result is now a value slot, including the numbers inside rule text ("2 x 2.00 = 4.01 copies"), sensitivity points, parameter overrides, citations, titles and comparison reasons; the text filled locally is exactly Onca's own. (4) A validation error raised while building a single-tumour lookup result now reaches the model as fixed text, as in comparison chat. (5) Comparison caveat lines follow every citation that bears on a pair (summary references, `A:` values, `{t.A}` slots and lookups), not only lookups, including with three or more tumours. Also: the tool-cap message suggests a narrower question (spec §10), and spec §14 item 8 records that unavailable evidence removes the evidence tool and states the reason in the system prompt. Full run after the wave: 1322 passed, 1 skipped, 55 deselected (was 1302 passed); lint, typecheck and check-files clean.
- **Open items for the owner:**
  - **The live depth evaluation has not been run.** It waits for the owner's go-ahead to spend.
  - **Arm borderline frequency** (carried from the comparison entry): about a quarter of arm comparisons were borderline on the real pairs, so evidence answers will often say "borderline", which is honest but may read as noisy.
  - **Deferred minor items** from the task reviews are in `.superpowers/sdd/2026-10-14-onca-wider-chat-4a/progress.md`. In short: a rolled-back turn leaves an orphan lookup reference; a few test pins are conditional or near-tautological; the report request body now carries an empty index; `onca compare`'s text output still prints the measured-value difference unrounded. (The unslotted rule numbers, the pydantic text and the role-word rewriting are fixed in the fix wave above.)
  - **Label matching is case-sensitive (privacy, recommended follow-up).** After fix (1), a patient-style label such as "Smith" typed as "smith" in a question passes the label check and would reach the model; before the fix it was caught in any case. Recommended: match multi-letter identifying labels case-insensitively.
- **Merged** to local main on 2026-10-15 (fast-forward d35edb8..d766d39, not pushed); 1322 passed on the merged result. Next: plan 4b (figures and re-runs from chat).

---

## 2026-10-22 — M1c wider chat 4b built

- **Wider chat, part 4b** (spec `specs/2026-10-14-onca-wider-chat-design.md`, sections 6, 7 and 9 to 12; branch `m1c-wider-chat-4b`). Chat can now re-run an analysis with any analysis parameter and draw figures, in a single-tumour chat and in a comparison chat.
- **Re-runs with settings:** `rerun_analysis` takes `settings`, any key of `onca params show`, each within its declared range. An unknown name or an out-of-range value is refused with the valid range (or the nearest names) and nothing runs. A re-run result is exploratory, its value IDs start `x<n>:`, and it carries a diff against the original (findings whose call changed, values that moved), written as value slots. `evidence` and `chromosome` take a `run` to look a finding up in a re-run.
- **Comparison re-runs:** a re-run of one tumour, or of "all", rebuilds the comparison from the re-run results and reports verdict changes. Re-running one tumour of a comparison with new settings makes the affected verdicts "not comparable" by the comparison's own rule (findings made with different parameters are not comparable); this is stated in the result. A re-run of "all" applies the 300 s timeout (RERUN_TIMEOUT_S) per tumour, not to the whole re-run. A failure or timeout returns the reason and leaves no run folder.
- **Draw:** the `draw` tool writes figures (single tumour fig1 to fig4, where fig4 is a zoom; comparison fig1 to fig4, where fig4 is the difference track when the comparison has one) as SVG plus an `index.html`, and opens the page in the default browser. Style changes are figure options from the options table, each within range; a non-option is refused with the nearest options. The model is told only the figure names, the zoom and the options applied; paths, images and error text stay local.
- **Where chat files go:** `ONCA_DATA_DIR/chat/<session>/runs/x<n>/` for re-runs and `ONCA_DATA_DIR/chat/<session>/figures/<n>/` for figures; `<session>` is the first 12 characters of a random uuid4 hex. Nothing is created until the first re-run or draw. Original `results.json`, evidence folders and comparison folders are never written (checked byte-for-byte by tests). Run folders and figure files are listed by path in the local audit log only, as entries with outcome "local".
- **`--input` per tumour:** a comparison chat takes `--input LABEL=PATH` for each tumour whose re-runs should be allowed; a tumour without its input can still be asked about but not re-run.
- **System prompt:** describes `settings`, the diff (cite its slots, say it is exploratory, never infer an unlisted change), `run` on lookups and `draw` (say what was drawn only from the result's figures, zoom and options).
- **Tests:** a no-touch test (re-runs and draws leave every saved folder identical) and an egress test (the sample label, a TCGA-style barcode label, the temp path, the session id, `runs/`, `figures/`, `index.html` and a segment start coordinate Onca never sends are absent from every request body, single and comparison).
- **Live eval (4a + 4b questions):** run by the controller after the final review, under the US$5 guard; result recorded below when run. The question set is now eleven (three new: a re-run at three times ploidy for amplification, "show me chromosome 8", "make deletions red in the genome-wide figure") and the pass mark is 10 of 11.
- **Final review fix:** a re-run's diff lists only findings inside what was re-run (the tools run and the chromosomes re-run); findings outside it are counted, never listed. Genome-wide values of a re-run tool (ploidy, FGA) stay listed because they were recomputed on the subset.
- **Live eval run 2026-10-22 (failed).** The key was already in WSL `~/.profile`; the earlier "no credentials" check was wrong (the variable was expanded before `~/.profile` loaded). `pixi run eval-agent` runs two evals, each under its own US$5 guard; together they cost up to US$9.35.
  - **Chat depth eval (4a + 4b): 5 of 11 passed, 10 needed** (US$1.88; run `~/onca-data/agent_eval/depth-20261022T054239Z`). Passed: why_wgd, borderline_arms, cin_chr8, rerun_amp3, draw_chr8. All six failures are the single check "nothing removed for rules"; every other check passed, and no number, label or path leaked. Sentences were dropped for: (1) the scope filter matching "treat" in "treat these gene calls with extra caution" (5 questions); (2) counts written as words ("two", "three", "four", "half", "twice"), which the prompt already forbids (6 questions); (3) the figure name "fig1" counted as a model-written number (red_deletions). This is a 4b bug: the draw prompt asks the model to name figures, but grounding has no exception for fig1 to fig4. (4) A citation year ("2018").
  - **Report eval (M1a): failed only on unsourced_digit_claims = 8** (US$7.47). Earlier runs gave 80 on 2026-10-07 and 3 on 2026-10-14, so it has never passed this check. Adversarial 20/20, policy violations 0, no canary or identifier leaks, median removed rate 1.25%.
  - **Fixes (Harry approved; branch `m1c-eval-fixes`, commit ec3310a):** grounding allows the figure names fig1 to fig4 (ruleset version 3; fig5, fig12 and other digits are still removed). The chat prompt now forbids counts and multiples in words, publication years, and the verb "treat". Neither filter was loosened otherwise.
  - **Chat depth eval re-run: 10 of 11 passed (pass mark met)**, US$1.89, run `~/onca-data/agent_eval/depth-20261022T061809Z`. The one failure is `evolve` ("did met evolve from primary?"): the model answered without a tool and wrote an evolutionary claim and number words, and grounding removed them as designed. The report eval was not re-run.
- **Merged** to local main on 2026-10-22 (fast-forward 9de949e..d5997de, not pushed); 1389 passed on the merged result.
- **Eval fixes merged** to local main (fast-forward to 4f6abd4); 1396 passed.

---

## 2026-10-22 (later) — Loose ends after 4b (branch `m1c-loose-ends`)

- **Privacy (4a residual closed):** comparison chat now blocks a tumour label typed in a question in any case ("smith" for the label "Smith"), the same as single-tumour chat. Single letters and role words (primary, met, ...) are still never treated as labels. Cost: a common-word label such as "right" now also blocks "Is that right?"; the message names the letters to use instead.
- **Report eval: the unsourced-digit failures were a checker bug, not Onca.** When the model wrote "{slot} ." and the value was not validated, Onca rendered "<value> (not validated)." (trimming the space), and the eval checker (`tests/agent_eval/checks.py`) expected the space, matched no draft and flagged Onca's own values. Correction to the entry above: these sentences were shown, not removed; their numbers were Onca-inserted. Checker fixed and tested in both directions (a stray digit is still flagged). Offline replay of the saved runs of 2026-10-14 and 2026-10-22 from their recorded responses (no API cost): 0 unsourced digits in both (was 3 and 8), and every other pre-registered criterion already passed in both runs (grounded_all, no leaks, policy violations 0, median removed rate 1.1% and 1.25%, adversarial 20/20). The report eval therefore passes on both runs with the corrected checker; no live re-run was made.
- **`region.max_gap` (open item from 2026-10-09): keep 100 kb.** In 2,000 randomly drawn TCGA ASCAT tumours, the unmeasured gap between neighbouring segments (not across a centromere) had median 1,121 bp, 90th percentile 5,993 bp, 99th percentile 16,387 bp; 99.9% were 100 kb or less (amplified-amplified neighbours: median 948 bp, 99.9% within 100 kb).
- **Centromere guard for X and the acrocentric chromosomes (open item from 2026-10-09): fixed.** Chat re-runs (4b) can set `region.max_gap` up to 5 Mb, which could bridge the X centromere (GRCh37) or join a p-arm segment to the q arm of 13, 14, 15, 21 or 22. Centromeres for these come from the same pinned UCSC cytoBand acen bands as the arm table. Arrays have probes inside acen bands, so a gap counts as crossing only when it covers the band's midpoint; a first version using the band edges would have changed 7 neighbour pairs at the default; with the midpoint rule, across all 10,674 TCGA ASCAT tumours no same-type neighbours within 100 kb change at the default setting.
- **New finding for Harry (not changed):** the existing rule for the other chromosomes treats any gap inside the arm-table centromere span as crossing. At the default 100 kb, 262 same-type neighbour pairs across the 10,674 TCGA tumours are split this way although both segments lie inside the acen band. Genes are unaffected; only region boundaries and counts. The midpoint rule would fix it but changes existing results, so it awaits a decision.
- **Tidy-up of deferred 4b minor findings** (13 items, behaviour-preserving): shared draw export helper, public helpers instead of private imports, prefix-renaming loop shared by both chats, an explicit refusal instead of an `assert`, a safe lookup for unknown comparison kinds, no empty figures folder after a refused or failed draw, and new tests (diff borderline/only-in-rerun entries, comparison export failure, fig4 without a difference track, re-run comparison digests, browser opener). One real bug found and fixed: a valid `fig.chromosomes` style failed with "The tool failed (OptionError)" because the option was resolved twice; an invalid option is now always a plain refusal.
- **Review:** independent whole-branch review (opus): ready to merge, no Critical or Important findings. Two minor points fixed (an X test case that could never reach its assertion; a comment on 0-based coordinates). Left: Y centromere not guarded; an empty session folder can remain after a draw where every chart fails; no test for the new "needs the saved results file" refusal (no supported flow reaches it).

---

## 2026-10-23 — Browser interface built (branch `m1c-browser-ui`)

- **What it does** (spec `specs/2026-10-22-onca-browser-ui-design.md`): `onca ui [--port N] [--no-browser]` serves a local web interface for the CLI's work. Pages: home (library of analyses and comparisons), new analysis (upload or pick a sample, parameters within their ranges) and results import, analysis page (header, findings with evidence, badges "not validated", "exploratory", "borderline"), figures with zoom and style options and export, new comparison and comparison page (letter keys, verdicts, stale banner), chat for an analysis or a comparison (optional preview of each model request, re-run cards, inline figures, token and approximate cost), report writing and viewing, and an audit page (what was sent). Numbers and wording come from `results.json`, the evidence and the comparison files and from the chat's own `TurnResult`; nothing is recomputed in the page.
- **Where files go** (under `ONCA_DATA_DIR`): analyses `analyses/<sample-slug>-<timestamp>/`; comparisons `comparisons/<name>-<timestamp>/`; uploads `ui/uploads/<random>/` (removed after use); kept segments file `ui/inputs/<analysis folder>/`; figure exports `ui/figures/<random>/`; reports `ui/reports/<analysis folder>/<timestamp>/`. Saved analysis and comparison folders are never written after creation (byte-for-byte tests).
- **Security model:** binds `127.0.0.1` only; a random token (`secrets.token_urlsafe(32)`) in the start link sets an `HttpOnly`, `SameSite=Strict` cookie, and every request without it gets 403; `Host` must be `127.0.0.1:<port>` or `localhost:<port>` (DNS rebinding); every state-changing request is a POST with `X-Onca: 1`; no CORS headers; `X-Frame-Options: DENY` and a Content-Security-Policy with a per-response script nonce on every response, including errors (chart pages add `'unsafe-eval'` and `'unsafe-inline'` styles for the shipped Vega bundle); no route takes a free-form path (folder names are single validated components); no CDN or third-party fetch (a test checks that no main page and no file in Onca's own `static/` folder contains an external URL; it does not scan the shipped Vega bundle, which has URLs in its own text but is served locally and fetches nothing, nor figure specs or job pages). Every model request goes through the same `EgressGate` set-up as `onca chat` (shared session builder), so the egress rules (no labels, paths, session ids or segment coordinates) are unchanged and are tested through the UI routes. Exception text is shown only for Onca's own error classes; anything else shows "Something went wrong (<ExceptionType>)", also as a 500 page for an unexpected error in a route.
- **Claude's calls from the spec:** server-rendered Jinja2 with a little plain JavaScript instead of React/Vite (no Node toolchain); charts are the existing Vega-Lite specs drawn with the vega bundle Onca already ships, served locally; one hand-written stylesheet; new dependencies `fastapi`, `uvicorn`, `jinja2`, `python-multipart`; the session set-up of the CLI chats extracted into a shared builder, and structured local-only fields (re-run cards, drawings) added to `TurnResult`; browser opening tries `wslview`, then `explorer.exe`, then `webbrowser`, and the link is always printed; background jobs are in-memory threads polled by the page.
- **Edge cases (spec section 6):** a stale cookie after a restart gives a page saying "Onca was restarted: open the new link from the terminal."; a chat turn finishes if the tab is closed, and reopening the analysis page in the same server run restores the chat from `GET /chat/<id>/history` (the chat id is kept in the tab's `sessionStorage`; a turn still running is waited for); two tabs have two chats; the job page's back link depends on the job (report to its analysis, analysis and import to the form, comparison to the comparison form, other to home).
- **Not done:** editing saved analyses; authentication beyond the single-user session token; multi-user or remote use; persistence of jobs or chats across a server restart (a restart ends them, by design); a CSP-safe Vega build (chart pages keep `'unsafe-eval'`); the "open in Vega editor" action stays disabled; no JavaScript unit tests (the page scripts are checked in a real browser only).
- **Manual browser check:** <to be filled by the controller>

## 2026-10-30 — Browser interface: final fix wave and browser check (branch `m1c-browser-ui`)

- **Final review fix wave finished** (commits 2082583, 9a0d68a, b2ab518 from the interrupted implementer; 5ca26b7 by the controller). Important 1, 2 and 4 and Minors 5–12 of the final opus review are all done:
  - Browser-made analyses re-run under their own sample label, not "input" (the matching-input rule in `load_matching_profile`).
  - A reloaded page follows a chat turn that is waiting at preview; the usage line says "approximate" once.
  - Upload and import files are removed after use, whether the job succeeds or fails.
  - The analysis page shows the lines `onca analyse` prints besides the OK summaries (custom parameters, ingest notes, tools not run and why, CIN licence). These come from shared formatters in `formatting.py`, now used by the CLI as well. The evidence banner reads "Evidence unavailable: …".
  - The home page has an "Open a results file" button. Re-run and figure cards in the chat say where their files were saved.
  - A failed chat turn (blocked by the egress rules, declined at preview, model or audit problem) shows the CLI's line without a "Note:" prefix (`TurnView.problem`).
  - The comparison page loads the chart library even when its own figures cannot be drawn, so chat drawings still render.
  - A comparison that cannot be written says "Comparison not written: …", as `onca compare` does.
  - The security-model paragraph of the 2026-10-23 entry now states what the external-URL test does and does not scan.
- **Tests:** 1582 passed, 1 skipped; ruff and mypy clean.
- **Browser check (Final review Important 3).** Claude in Chrome was not connected, so the check used headless Chrome 156 on Windows, driven over the DevTools protocol, against `onca ui` in WSL with the synthetic smoke-test data.
  - Every page rendered: home, new analysis, new comparison, analysis, comparison, audit.
  - The analysis page had its notes section, 669 finding rows and 2 charts drawn. The comparison page had 676 verdict rows, 2 charts drawn and the Vega library loaded.
  - No JavaScript exceptions; the only console errors were the missing favicon.
  - With preview on, a question showed the request and Cancel sent nothing: the page showed "Not sent: declined at preview." with no prefix, and the audit log recorded `blocked`.
  - After a reload, the preview box matched the restored chat.
  - **One paid call was made by mistake.** In the first scripted run the test script looked for the preview box inside the chat form, but the box sits outside it. Preview therefore stayed off (the default) and the question "What is the ploidy?" on the synthetic analysis went to the model: 13,252 tokens in, 855 out, about US$0.07 (audit ids 0a813ebeda09 / 390d7bf7a72b). All later runs used a dummy key and a dead API address.
  - One run showed the box unticked while the chat still paused at preview. That is the safe direction, and it could not be reproduced.
- **Design note from the check:** whole-genome figures are wider than the page column and scroll sideways (`.figure-view { overflow-x: auto }`). A fit-to-width default would show the whole genome at once.
- **Not done, needs the owner:** merging `m1c-browser-ui` into main.
- **Groundwork for validation (sub-project 6): what is still "not validated"** (from `src/onca/data/validation_status.json`):
  - gene copy-number calls: deep deletion vs GISTIC −2 FAIL, kappa 0.286, while amplification passed at kappa 0.529;
  - wGII: FAIL vs ASCAT GI, r = 0.885, because GI is a different definition;
  - fraction genome altered and the WGD major-allele fraction: no check registered;
  - CIN reference percentiles: built from whole-number ASCAT copy number, outside the validated input;
  - focal regions: no check registered at all;
  - ploidy and WGD pass against ASCAT but fail against ABSOLUTE, so they carry a mandatory caveat.

## 2026-11-05 — Known-biology validation, stage 1: checks registered and run (branch `m1c-validation-known-biology`)

- **Registered:** 22 known-biology checks (`src/onca/data/known_biology_checks.json`, mirrored in `docs/validation/known-biology-checks.md`). Drafted 2026-11-03 from the papers' text and supplementary tables. Harry approved them on 2026-11-05 with no changes (commit `af8d267`), before any check was run. Pass marks are now frozen; changing one means a new check with a new id.
- **Rebuild provenance:** the TCGA reference was rebuilt with current code on 2026-11-03 (manifest `git_commit` a323567). It has 9,966 cases, with 708 excluded by QC. The previous store is kept at `~/onca-data/reference/ascat_tcga_hg19.2026-10-01`. The unrounded CIN table (`~/onca-data/validation/cin_unrounded_activities.tsv`) has 6,263 cases; 72 have no cancer type and are left out of the checks.
- **Caller concordance after the rebuild:** `pytest -m reference` gave the same verdicts as before: 45 passed, 1 expected failure, 4 failed. The 4 failures have the same values as already logged: ploidy vs ABSOLUTE r = 0.504; WGD vs ABSOLUTE agreement 0.826; deep deletion vs GISTIC κ = 0.286; wGII vs ASCAT GI r = 0.885. Nothing changed, so nothing new was added to `concordance-thresholds.md`.
- **Results:** 22 passed, 0 failed, 0 not checked (dated table in the results log of `known-biology-checks.md`). The closest results:
  - OV WGD rate 0.665, inside the 0.38–0.69 range but near its top;
  - LUSC 3q gain 0.589 (range starts at 0.55);
  - KIRC 3p loss 0.666 (range starts at 0.63).
  - CDKN2A deep deletion in GBM passed (0.535, published 55%), even though Onca's deep-deletion calls disagree with GISTIC across the panel.
- **Validated status:** no flag changed. The recording script (`scripts/validation/record_known_biology.py`) only removes "validated" when a check fails, and none did. Outputs whose known-biology checks all pass but which stay **not validated** because of earlier results, awaiting Harry's decision:
  - `gene_cn` (8/8 checks): deep deletion vs GISTIC FAIL;
  - `wgii` (1/1): FAIL vs ASCAT GI (a different definition);
  - `ploidy.fraction_genome_altered` (1/1) and `wgd.fraction_major_cn_ge_2` (1/1): previously had no check of any kind.
- **Caveat on strength of evidence:** several checks reuse data Onca's caller checks already used:
  - Taylor arm calls and aneuploidy scores;
  - Drews CIN activities, which reproduced at ρ = 1.00, as expected because it is the same method on the same input;
  - Drews ASCAT ploidy, from the same caller family.
  These checks show that Onca reproduces published TCGA biology on largely the same tumours. They are not independent replication.
- **Code:** run test `tests/concordance/test_known_biology.py::test_known_biology_checks` (marker `reference`), which writes `~/onca-data/validation/known_biology_results.json`. The recorder has unit tests in `tests/test_record_known_biology.py`. The test helper `patch_known_biology` now clears outcomes for keys it is not given, so tests do not depend on the shipped results.
- **Tests:** 1620 passed, 1 skipped; ruff and mypy clean.
- **Deferred minors** from task reviews are listed in `.superpowers/sdd/2026-11-03-onca-known-biology-validation/progress.md`, for example a Spearman NaN on constant rates and git calls without a timeout. None of them affects today's results.

## 2026-11-06 — Independent-reference validation (stage 1b): built up to owner approval (branch `m1c-validation-independent-reference`)

- **Pushed** stage 1 to GitHub (main at `6c4dbf5`).
- **Design and plan approved by Harry:** `docs/superpowers/specs/2026-11-06-onca-independent-reference-validation-design.md`, `docs/superpowers/plans/2026-11-06-onca-independent-reference-validation.md`. Reference search: Burrell 2013 publishes no per-tumour wGII (supplement checked); Thorsson 2018 Table S1 has per-tumour `Fraction Altered` (10,713 values); cBioPortal publishes `FRACTION_GENOME_ALTERED`; ABSOLUTE allele-specific segments are open on GDC.
- **Stage 1 final review** (skipped on 2026-11-05) run and its findings fixed: the chat's failed-checks line now traces every cited tool; a failed known-biology check no longer hides the not-validated note; saved analyses show saved plus current failures; known-biology evaluator edge cases (constant values -> not checked; small REST types); finding validation follows its feature's status. Real known-biology re-run after the fixes: 22/22 passed, identical outcomes.
- **Caller checks recorded as structured entries** in `validation_status.json`; the strict rule now covers them. wGII vs ASCAT `GI` **retired** (superseded: wrong yardstick), approved by Harry, still shown.
- **Gene copy number validated by call type:** amplification validated (passed narrowly, κ 0.529 vs 0.50); deep deletion (κ 0.286, failed) and gain/loss (no check) not validated; regions not validated; analyses saved before the change print exactly as before.
- **New sources:** ABSOLUTE segments (SHA pinned, 253,061,161 bytes), Thorsson Table S1 (SHA pinned), cBioPortal FGA (10,767 samples, 32 studies).
- **Independent recount** of Burrell wGII and the Bielski major-CN fraction from ABSOLUTE segments, written without seeing Onca's code (9,302 tumours).
- **Check engine** for independent-reference checks: doubling-agreement subset, 0.75 coverage floor, per-tumour disagreement list, purity bands; missing doubling calls are unmatched, and too few matched tumours gives "not checked".
- **Draft registry** (6 checks) written from confirmed definitions — Thorsson FGA: |log2| > 0.1 from baseline ploidy, ABSOLUTE-based (Knijnenburg 2018); cBioPortal FGA: |seg.mean| ≥ 0.2, no purity/ploidy adjustment. **No results looked at.** Awaiting Harry's approval before anything runs.
- **Tests:** 1702 passed, 1 skipped; ruff and mypy clean.

## 2026-11-10 — Independent-reference validation (stage 1b): checks approved, run and recorded (branch `m1c-validation-independent-reference`)

- **Registered:** 6 independent-reference checks (`src/onca/data/independent_reference_checks.json`, mirrored in `docs/validation/independent-reference-checks.md`). Harry approved them on 2026-11-10 with no changes (commit `f8618f9`), before any check was run. Pass marks are now frozen.
- **Run:** `tests/concordance/test_independent_reference.py` (marker `reference`). It writes the ASCAT-ploidy table, re-runs the independent recount with it (so the rescaled columns are filled; 8,500 tumours have one), joins every source to Onca per patient, and writes `~/onca-data/validation/independent_reference_results.json`, `doubling_disagreement.tsv` and `independent_reference_matching.json`.
- **Rows kept at each matching step:**
  - Onca: 9,966 reference cases; 9,497 primary (-01) tumours, one per participant.
  - Thorsson: 11,080 rows read; 10,713 after dropping NA/blank values; 9,142 matched to Onca.
  - cBioPortal: 10,767 samples read, none missing; 10,199 primary, one per participant; 9,185 matched to Onca.
  - ABSOLUTE: 10,786 table rows; 9,847 called; 9,302 primary, one per participant (all have a recount); 8,500 matched to Onca.
- **Results:** 6 passed, 0 failed, 0 not checked (dated table in the results log of `independent-reference-checks.md`):
  - FGA vs Thorsson: ρ = 0.843 (pass mark 0.80), n = 9,142, median |diff| 0.040.
  - FGA vs cBioPortal: ρ = 0.811 (pass mark 0.75), n = 9,185, median |diff| 0.031. The ≤0.4 purity band is the weakest (ρ = 0.659, n = 1,400), as expected from cBioPortal's unadjusted log-ratio threshold. Bands are reported only.
  - wGII vs the Burrell recount, doubling-agreeing tumours: r = 0.940 (pass mark 0.90), n = 7,025 of 8,500 matched (agreement 0.826, floor 0.75). Disagreeing tumours: r = 0.526 (n = 1,475).
  - Major-CN fraction vs the Bielski recount, agreeing tumours: r = 0.991, n = 7,025. Disagreeing tumours: r = −0.955 (n = 1,475): the two callers chose opposite doubling solutions.
  - Rescaled secondary checks (reported only): wGII r = 0.900 (exactly at its pass mark: 0.9002), major-CN fraction r = 0.976, each n = 1,475. Rescaling ABSOLUTE to ASCAT's ploidy explains the disagreement for the major-CN fraction, and only just for wGII.
- **Doubling disagreements:** 1,475 tumours, listed one by one in `~/onca-data/validation/doubling_disagreement.tsv` as caller disagreement on doubling, not Onca errors.
- **Validated status:** three keys changed from not validated to **validated**, because every counting check on them now passes and no known-biology check failed: `wgii` (the retired wGII-vs-`GI` check is superseded and ignored), `ploidy.fraction_genome_altered` and `wgd.fraction_major_cn_ge_2`. No other key changed. The recorder is `scripts/validation/record_independent_reference.py` (unit tests in `tests/test_record_independent_reference.py`). Unlike the known-biology recorder, it can set validated to true, following the approved rule.
- **No failures**, so no investigation was added to `concordance-thresholds.md`. No pass mark changed.
- **Other reference tests:** re-run on 2026-11-10 by the controller (`pytest -m reference --deselect tests/concordance/test_independent_reference.py`): 46 passed, 1 expected failure, 4 failed in 186.65 s. The 4 failures are the same known values as before: `test_wgd_vs_absolute`, `test_ploidy_vs_absolute`, `test_gene_deep_deletion_vs_gistic`, and `test_wgii_vs_ascat_gi` (r = 0.885, the test of the retired check). No caller verdict changed.
- **wGII caveat (owner decision, Harry, 2026-11-10):** `wgii` now carries the same genome-doubling caveat as `ploidy`, `wgd`, `ploidy.fraction_genome_altered` and `wgd.fraction_major_cn_ge_2` ("ASCAT and ABSOLUTE disagree on genome-doubling solutions for a minority of TCGA tumours; Onca follows ASCAT-style solutions."), because its passing check covers only the tumours where Onca and ABSOLUTE agree on doubling (0.826). wGII stays validated. The caveat shows wherever it shows for those keys: the wGII tool summary, the report's validation lines, each wGII finding, and the wGII reference comparisons. The decision is also noted in the `wgii` evidence.
- **Final-review fixes:** (1) the recorder now sets a key to validated only when at least one counting, non-superseded check passed (or has an owner exception), nothing blocks or is "not checked", and no known-biology check failed. Reported-only checks never validate a key alone. A key that was not validated only flips when its old status was explained by recorded checks (its evidence said no check existed yet, or its old checks did not support validation). Keys held back for a reason given only in their evidence (the `cin_signatures.CX*` reference keys, `gene_cn.gain_loss`) are never flipped. Every change is printed. Replaying the 2026-11-10 run under the new rule gives the same three changes. (2) The status loader now also rejects a validated key with a counting check that was "not checked". (3) Recorded independent-reference checks carry the registry's approval commit (`f8618f9`); the six recorded entries were corrected. (4) The run hashes each check's reference file against the registered sha256 before evaluating and fails on a mismatch (all three matched on 2026-11-10). The cBioPortal reader rejects non-finite values. (5) Purity bands now also report the tumours with no ABSOLUTE purity ("no purity: n=…"). The 2026-11-10 run has 743 for each FGA check; this is noted under the results log rather than re-recorded. (6) The recount CLI now gives an error when `--ascat-ploidy` names a file that does not exist, instead of running silently without it. No pass mark, threshold, default or calculation changed. After the fixes: 1726 passed, 1 skipped; ruff and mypy clean.
- **Tests updated:** tests that used wGII as their example of a not-validated method now mark it not validated themselves (`patch_unvalidated` in `tests/helpers.py`). The pre-split gene_cn capture test holds the three keys at their earlier status, so it still checks only the gene_cn split. The shipped-status tests now expect the three new validated keys.
- **Deferred:** the focal-region caller check is the next gap (spec §8).
- **Tests:** 1713 passed, 1 skipped; ruff and mypy clean.

## 2026-11-11 — Focal-region validation (stage 1c): checks approved, run and recorded (branch `m1c-validation-focal-regions`)

- **Design and plan approved by Harry:** `docs/superpowers/specs/2026-11-11-onca-focal-region-validation-design.md` (`d934254`), `docs/superpowers/plans/2026-11-11-onca-focal-region-validation.md` (`690906c`). Per tumour, Onca's amplified and deep-deleted regions are compared with an independent recount of the same region definition from ABSOLUTE segments. Two regions match at reciprocal overlap ≥ 0.5 (the comparison module's `match_regions`). Autosomes only; doubling-agreeing tumours, coverage floor 0.75, as in stage 1b.
- **Built:** export of Onca's regions for every TCGA reference tumour (`scripts/validation/onca_regions.py`); independent recount from ABSOLUTE written without Onca imports (`scripts/validation/region_recount.py`, centromere rule applied literally); region F1 evaluator (`region_match_counts`, `evaluate_region_ir`); new status keys `gene_cn.regions.amplification` and `gene_cn.regions.deep_deletion`. Region findings read these keys, so the GISTIC caller failure is not inherited (Harry's call on my recommendation); failed known-biology checks on either the region key or the gene call key are shown on region findings. Sex-chromosome regions say why they are not validated.
- **Registered and approved before any run** (Harry, 2026-11-11, approval commit `e168596`): `regions_amp_absolute` and `regions_del_absolute`, pooled F1 ≥ 0.60 (counting); `regions_del_homdel_flag` against ABSOLUTE's own homozygous-deletion flag (reported only); purity bands (reported only); four known-biology copies on the region keys (`_r`). Extras Harry accepted: median per-tumour F1, reported only (`3bfacf7`); dated correction notes on the stage-1b "ratio about 1" wording (the logged range is 0.6–1.6), with no silent edit of approved text.
- **Inputs:** Onca regions 67,761 rows (62,236 autosomal, primary -01, one per participant); ABSOLUTE recount 75,311 rows. Cohort: 9,966 reference cases → 9,497 Onca primaries → 8,500 joined to ABSOLUTE on patient (doubling agreement 0.826; 7,025 agreeing, 1,475 disagreeing).
- **Results:** 1 passed, 2 failed (dated table in the results log of `independent-reference-checks.md`):
  - Amplified regions: F1 = 0.572 (pass mark 0.60), **failed**. Precision 0.515, recall 0.642; Across the judged cohort Onca has more amplified regions than the recount (46,587 vs 41,772). Doubling-disagreeing tumours score about the same (0.579). Median per-tumour F1 0.500.
  - Deep-deleted regions: F1 = 0.575, **failed**. Precision 0.716, recall 0.480; across the judged cohort the recount has more regions (15,624 vs 9,690). Strong purity effect: F1 0.337 at purity ≤ 0.4, rising to 0.724 above 0.8.
  - Against ABSOLUTE's homozygous-deletion flag (reported only): F1 = 0.607, passed.
- **Known biology:** 26 passed, 0 failed, including the four region copies (EGFR in GBM, ERBB2 in BRCA, CCNE1 in OV, CDKN2A in GBM). The re-run re-dates every known-biology entry to 2026-11-11; no outcome changed.
- **Validated status:** no key changed. Both region keys stay not validated, now with the failed checks recorded as their evidence instead of "no check".
- **Investigation:** entry added to `docs/validation/concordance-thresholds.md` (2026-11-11). Measured at final review: ABSOLUTE's segment table has holes over some of Onca's strongest amplicons (e.g. EGFR in TCGA-02-0003, a 669 kb hole). 2,313 of 46,587 Onca amplified regions are less than half covered by ABSOLUTE; leaving them out raises F1 by about 0.016 (amplification) and 0.009 (deep deletion), so neither verdict changes. Split or nested regions explain about one point (one-sided precision). Still hypotheses: purity affecting deletion depth, and the ploidy-relative amplification cut using different ploidies. **No pass mark, threshold or default changed.**
- **Recorder:** `record_independent_reference.py` now picks the region sidecar files when given `region_reference_results.json`, and its results table has a Note column (tumours with no regions on either side).
- **Housekeeping:** the session crashed during Task 6. On resuming, the code formatter had also rewritten code examples inside ten older plan documents; those edits are not part of this commit.
- **Deferred minors** from task reviews are listed in `.superpowers/sdd/2026-11-11-onca-focal-region-validation/progress.md` (for example nested parentheses in the sex-chromosome note on some composite surfaces).
- **Tests:** 1765 passed, 1 skipped, 59 deselected; ruff (check and format) and mypy clean.
- **Final review and merge:** final review "ready with fixes", no bug in the recorded numbers (the reviewer reproduced both pooled precisions); fixes in `7125d6c`. Merged to local main (fast-forward `690906c..7125d6c`), not pushed.
- **Cause analysis of the two failures** (later, branch `m1c-region-investigation`, analysis only): every unmatched region bucketed by cause (`scripts/validation/region_failure_causes.py`, `region_failure_followups.py`), reproducing the recorded precision and recall exactly. Three findings, written up in `concordance-thresholds.md`: (1) amplification disagreement is mostly at the cut-off. 41% of Onca's amplified regions peak below 1.25 × the cut, and where ABSOLUTE is just below the cut the callers differ by exactly one copy, with near-identical ploidies. (2) Regions under 100 kb rarely match (20–42%), because the two callers segment differently; these are 65% of the deep deletions Onca misses. (3) Five colorectal tumours with 111–165 ASCAT homozygous-deletion segments each (99th percentile 11; all pass ASCAT QC) supply about 590 of Onca's roughly 970 unmatched colorectal deep deletions, mostly at fragile sites (*FHIT*, *WWOX*, *MACROD2*). Implications listed for Harry to decide: a wider borderline flag for regions near the amplification cut, a QC flag for profiles with extreme homozygous-deletion counts, and any size-restricted check registered before it is run. No check, threshold or default changed.

## 2026-11-12 — Input-quality (QC) verdict: thresholds approved and frozen (branch `m1c-qc-verdict`)

- **What was built** (design `docs/superpowers/specs/2026-11-11-onca-qc-verdict-design.md`): every profile gets a verdict, passes / passes with warnings / fails (worst check wins), from five checks computed from the segments, purity and ploidy: impossible copy-number fit, noisy profile, genome-doubling ambiguity, low purity and near-normal. It is stored on the results, shown in the report, CLI, explain text, figures, browser badge and chat, and comparisons carry the worse verdict of each pair. Checks that need raw array data (MAPD, logR/BAF, contamination, SV support, goodness of fit) are listed as not run.
- **Motivation:** the cause analysis of the focal-region failures found five colorectal tumours with 100-146 homozygous deletions each that pass ASCAT's own QC; a count rule was needed, and no published one exists.
- **Calibration** (`scripts/validation/qc_calibration.py`, run as a module, 9,966 QC-pass TCGA tumours, ASCAT v3 / SNP6 / hg19): the count cut-off is the smallest whole number above Cheng 2017's highest per-tumour count (11) and at or above the TCGA 99th percentile (9), which is 12. It was not tuned towards a flag rate.
- **Harry approved the thresholds on 2026-11-12** ("yes i approve"), as recommended in `docs/validation/qc-checks.md`: `hd_count` 12 (warning at 12, fail at 36; replaces the placeholder 16), `arm_hd_fraction` 0.5, `ploidy_tolerance` 0.5, all other thresholds as drafted. Approval commit `b7736cb`, recorded in `qc_checks.json` by the next commit; the displays no longer say "draft thresholds, awaiting approval".
- **Frozen re-run** with the approved registry: noisy check flags 73 of 9,966 (0.73%; 57 warnings, 16 fails); impossible fit 3; doubling ambiguity 725 (7.3%); near-normal 695 (7.0%); low purity 0 (untested on this cohort, lowest purity is ASCAT's own 0.2 floor). Verdicts: 8,477 pass, 1,470 pass with warnings, 19 fail. All five colorectal outliers fail. Noisy flags rose from 53 at 16 to 73 at 12.
- **Fixes folded in from the final doc/script review:** near-normal range wording corrected to "up to 10.4%"; the summary JSON now has a combined noisy rate (count rule or total HD over 25 Mb, `noisy_combined_flag_rate_at_cutoff`) beside the count-only rate, so the 0.73% is reproducible from it.
- **Not done, reported only:** the Steele 2022 exclusion-list overlap (list not obtainable); focal-region F1 of flagged tumours. Doubling ambiguity is high in ACC and KICH (28%) and near-normal in thyroid (74%); both are hypotheses (real biology), not investigated. No threshold was changed after the data was seen.
- **Final-review fixes:** (1) `assess_quality` no longer raises on a profile with no autosomal segments (e.g. X-only): the autosome-dependent checks are `not_checked` with reason "no autosomal segments", and the near-normal division is guarded; (2) every displayed verdict now carries the checks Onca cannot run (browser analysis page, chat summary, comparison pair line; report, CLI and figures already did); (3) low purity now also attaches "A deep deletion here could be missed at this purity." to gene findings that are not deep deletions, and the purity note line is shown in the CLI, report caveats, browser page and chat even when the low-purity check itself passed; (4) the pair quality line shows on the comparison browser page, comparison figure notes and `compare` text, reads "quality checks not run" for older comparison files, and names the known tumour's verdict when only one tumour is pre-QC; (5) doubling-ambiguity sentence reworded in plain English (no "PURPLE rule"); (6) the impossible-fit value is empty when the check passes; (7) stale pre-approval wording removed from `docs/validation/qc-checks.md`; (8) `source` text for low purity, near-normal and doubling ambiguity now cites the spec's sources (text only; no threshold or approval change).
- **Follow-up for Harry:** homozygous deletions are counted per segment (adjacent zero-copy segments are not merged) and a copy number of exactly 0.5 rounds to 0, so segment-dense WGS callers (e.g. PURPLE) may over-count and could fail the noisy check wrongly. Options: merge adjacent HDs, half-up rounding, per-platform calibration, or cap uncalibrated platforms at warning. Any change needs re-calibration and his decision.


## 2026-11-21 — Evolution path: registry approved, validation run (branch `m1c-evolution-path`)

- **Context** (design `docs/superpowers/specs/2026-11-20-onca-evolution-path-design.md`, plan `docs/superpowers/plans/2026-11-20-onca-evolution-path.md`; build ledger `.superpowers/sdd/2026-11-20-onca-evolution-path/progress.md`): Tasks 1-11b built and reviewed earlier (PCAWG per-segment timing is controlled access, so the truth set is MutationTimeR on TCGA MC3 SNVs with ASCAT copy number and purity).
- **Resumed after an interrupted session:** three agents' uncommitted work was found green (176 tests) and committed (`cb21ab3`, `d0fddd6`, `4ce93f0`); the MutationTimeR per-segment run was relaunched and finished (3,706 tumours, 0 failed). A combined review of the pre-run code (pooled timing fixes, relapse wiring, four-category source concordance on 500 tumours, verdict runner) found no Critical issue; fix round `f334d4e..7394b08` (non-finite statistics never pass; a not-interpretable group's statistics are "not checked"; zero relapse pairs read as not enough pairs; stronger R gain tests).
- **3:1 / 3:0 column rule checked** in the MutationTimeR source and a synthetic run: the rule (major 3 → `time_2nd`) stands; the doc was corrected because MutationTimeR assumes no route for 3:1/3:0 (`time_2nd` is the last duplication), so for those states check 1 is less circular than stated (`6db7433`).
- **Harry approved the registry on 2026-11-21** ("i do approove"), as drafted: marks, keys and outcome wording together. Approval commit `7bd4ee3`, recorded by `fd1e9a2`; registry version 2026-11-21.1.
- **Run after approval** (pooled MutationTimeR pass: 3,620 tumours, 86 excluded below 5 reads per clonal copy, 0 failed). Results (`docs/validation/evolution-checks.md`, "Results"; commit `7a7131c`): check 0 per-arm LOH vs ABSOLUTE **pass** (0.986, κ 0.947, 8,500 tumours); check 1 gain labels vs mutation timing **pass** (0.96, κ 0.917, exactly 100 events from 74 tumours, the minimum; MutationTimeR ambiguous on 84% of timed gains; clear events mostly SKCM, LUAD, STAD, BLCA); check 2 tiers **not enough data** (1 and 3 events); check 3 relapse **not enough data** (12 shuffle-informative pairs of 20); check 3a GDC vs hg19 **pass** (doubling 0.960 / κ 0.920; events 0.961 / κ 0.888; one-sided ≤ 0.065). No mark changed after results.
- **Follow-ups:** 904 of 4,517 doubled tumours have no MC3 timing (OV 39/370 timed, GBM 92/167); all 7 OV relapse primaries had an empty "what comes next" pool; the 12 old plan docs carry a stray ruff reformat in the working tree (to be reverted by Harry).
- **Next:** Task 13 (rebuild paths with minimum 40 doubled tumours, Wilson upper-bound clamp, copy status entries to validation status, stale `test_paths_file_is_empty`), final review, finish branch.

## 2026-11-28 — Evolution path: checks recorded, paths rebuilt, registry frozen (branch `m1c-evolution-path`)

- **Paths rebuilt with the approved registry** (`scripts/validation/build_evolution_paths.py`, full 9,966-tumour build, version `2026-11-28.1`, `approval_commit` `7bd4ee3`: the registry approval covers the path-building parameters). Minimum doubled tumours per cancer type is now 40 (was 30 in the draft): **24 cancer types have a path (was 26); KICH (35 doubled) and PCPG (31) lost theirs**, nine types in all have none (CHOL, DLBC, KICH, LAML, MESO, PCPG, THCA, THYM, UVM). 4,517 doubled tumours were used across all types (4,346 in the 24 paths). Labels are unchanged (`evolution_labels.tsv` byte-identical to the previous build); tiers and fractions of the 24 remaining paths are unchanged. Because the paths are no longer a draft, the "draft, awaiting approval" note no longer shows anywhere (it was driven only by the null approval commit).
- **Wilson interval clamp:** at k = n float noise gave an upper bound of 0.9999999999999999, below the observed fraction. The interval is now clamped so lower <= fraction <= upper (unit test for k = 0 and k = n). 211 upper bounds changed in the last digits; no tier or fraction changed.
- **Validation status recorded** (entries copied unchanged from `evolution_verdicts.json`, the verdict runner's `validation_status_entries`): `evolution.arm_loh` **validated** (check 0: agreement 0.986, kappa 0.947, 8,500 tumours; both counting statistics passed, n above the 100 minimum); `evolution.timing.gain` **validated** (check 1: agreement 0.96, kappa 0.917, 100 gains from 74 tumours, exactly the minimum; both counting statistics passed). Not validated: `evolution.next_events` (check 3, 12 shuffle-informative pairs of the 20 needed: "not checked" entry, shown as exploratory), `evolution.timing.cnloh` (reported only, owner decision 2026-11-21: mutation-based timing of these arms measures the doubling itself), `evolution.timing.loss` (no independent truth). Check 2 (tiers, 1 and 3 events of 10 needed) and check 3a (source concordance, passed) have no status key. No pass mark, threshold or outcome wording changed.
- **Bonus figure (statement):** Onca's copy-number-only before/after-doubling labels agree with mutation-based timing (MutationTimeR on TCGA MC3 mutations, same ASCAT copy number and purity) on 0.96 of 100 clearly timed arm gains (kappa 0.917; 74 tumours; 43 before / 57 after) at the pre-registered bars 0.80 / 0.60. That is check 1. Partly circular, mutation-based timing was ambiguous on 84% of timed gains, and the clear events come mostly from high-mutation types (SKCM, LUAD, STAD, BLCA).
- **"Comparable position" definition** (for "what comes next"): the fraction shown for an event is the share of all doubled TCGA tumours of that cancer type (after the QC-fails and ploidy > 5.5 exclusions) that have the event at all; n is the number of doubled tumours of that type. Events are suggested from the path's after-doubling tier, most prevalent first, only for kinds that can count, and only if the tumour lacks them.
- **LOH approximation caveat (check 1 reporting):** the labels file carries only event labels, not Onca's per-arm LOH and arm calls, so `timing_check` treats "an LOH event on an arm with no gain or loss event" as copy-neutral LOH. That equals Onca's rule (loh call and neutral arm call) except for arms Onca could not call (`not_called` arms), where the approximation can differ. Copy-neutral LOH is reported only and does not count.
- **Not changed / follow-ups:** the registry's `timing_check_draft_note` still says the packaged paths "were built with min_doubled 30 and are rebuilt in Task 13" (frozen file; the note is now historical). Open from before: 904 of 4,517 doubled tumours have no MC3 timing (OV, GBM most affected); the literature context statements (`outcome_statements`) are still empty; the 12 plan documents carry a stray ruff reformat in the working tree.

### 2026-11-28 (later) — Final review: doubled-genome label rule, paths rebuilt, label-dependent checks re-run

- **The bug (final review, Critical C1):** arm gain/loss calls are made against round(ploidy). In a doubled tumour with ploidy 2.5-3.5 the baseline is 3, so an arm at 2:2 (total 4) was called a gain, and the label rule (major even, minor even) labelled it "before". But 2:2 is just the doubled genome (1:1 -> 2:2): nothing was gained. About 6,800 of the ~8,500 "before" gains in the check-1 event table were 2:2. Same family: 4:0 on baseline 3 was a "before" gain (the simplest history is copy-neutral LOH 2:0 -> 4:0), and 2:2 on a baseline-5 tumour was an "after" loss. It also meant the "validated" badge sat on states check 1 never tested (major 2 is not timed).
- **Harry's decision (2026-11-28): time gains and losses against the doubled genome.** Rule change in `src/onca/evolution/labels.py`: a gain-called arm with major copy number 2 or less (2:2, 2:1) is ambiguous, reason "gain relative to ploidy only; no allele is above the doubled genome's 2 copies", and never counts; a gain-called arm at an even major of 4 or more with no minor allele (4:0, 6:0) becomes a copy-neutral-LOH-before-doubling event (an LOH event, label from the LOH rule; LOH stays not validated and not counted); a loss-called arm with total copy number 4 or more (controller ruling, same artefact) is ambiguous, reason "loss relative to ploidy only; the arm keeps at least the doubled genome's 4 copies". The "validated" badge on a gain shows only for the allele states check 1 tested (major 3-4); gains at major 5 or more still label and count but show "untested allele state" with the note "outside the allele states the timing check tested (major copy number 3-4)". Ambiguous events of unvalidated kinds now show "ambiguous; not validated".
- **Tier ties (controller ruling):** an event with as many before as after votes gets no tier (it used to go to "after"); no minimum vote count was added (that would be a new, unapproved threshold). 65 events in the 24 paths were ties (113 across all types).
- **Paths rebuilt** (full 9,966-tumour build, version `2026-11-28.2`; `approval_commit` 7bd4ee3 is now read from the registry, not a constant in the script). Same 24 cancer types with a path and the same tumours. Gain labels in the 4,517 doubled tumours: before 14,988 -> 2,356, after 11,175 (unchanged), ambiguous 8,387 -> 20,350; 669 gain events became LOH (those arms already carried an LOH event, so LOH labels are unchanged); loss after 23,097 -> 20,149, ambiguous 4,899 -> 7,847. Gain tiers in the 24 paths: **657 before / 265 after -> 15 before / 835 after**; losses 217 / 710 -> 249 / 629; LOH 892 before (unchanged). **OV now has a non-empty after tier of gains** (36 gains; was 3), so OV primaries get a "what comes next" list.
- **Checks re-run with the frozen registry** (checks 1+2, 3a, 3, then the verdict runner; check 0 does not depend on labels and was not re-run; MutationTimeR was not re-run). The 2026-11-21 results are kept in `docs/validation/evolution-checks.md`, marked superseded. **Check 1: pass -> not enough data**: 89 clear gain events from 66 tumours (100 needed); agreement 0.955, κ 0.900 (were 0.96 / 0.917 on 100). The 11 events lost were 4:0 arms, all agreeing "before" on both sides, that the corrected rule reads as copy-neutral LOH. Check 2: still not enough data (0 before-tier, 2 after-tier events; were 1 and 3). Check 3: still not enough data (12 pairs; hit 1/12 vs shuffle 0.187, p 1.0; were 2/12, 0.146, 0.62). Check 3a: still pass (events 0.964 / κ 0.895, were 0.961 / 0.888; doubling unchanged).
- **Status keys changed:** `evolution.timing.gain` **validated -> not validated** (two "not checked" counting entries, n 89 below the 100 minimum), entries copied from the runner. `evolution.next_events` entries refreshed (still not validated). `evolution.arm_loh` unchanged (still validated; check 0 not re-run). `evolution.timing.cnloh` and `evolution.timing.loss` unchanged (not validated). Consequence: no arm event of any kind currently counts, so placed tumours read "0 before-doubling, 0 after-doubling events counted"; labels are still shown, marked not validated. The bonus figure recorded earlier today (0.96 on 100 gains) is superseded.
- **"What comes next" wording (final review I3):** the number is prevalence (the share of all doubled TCGA tumours of the type with the event, any tier); nothing is matched on position and nothing is predicted. Displays now read "After-doubling events common in doubled TCGA <type> tumours that this tumour lacks (exploratory)", rows "46% of 50 doubled TCGA LUAD tumours", figure axis "Doubled TCGA tumours with the event (%)"; the chat prompt and tool text say the same. **Clarification of the "comparable position" definition above:** it is not a matched position, only the cohort prevalence described there.
- **Comparisons (I2, M4):** "Gained since" is shown only for tumours declared related and only when both readings have labels (placed or labels only); the baseline's events include its ambiguous ones, so an event ambiguous in the baseline is not "gained". Each tumour's evolution line now carries its notes (including the input-quality warning). Other minors: the placed line says "events counted"; a dead branch in the chat summaries removed; the garbled `WGD.time` paragraph in the checks doc rewritten (prose only); a dated note beside the registry says its frozen `timing_check_draft_note` is historical; tests pin the registry approval commit 7bd4ee3 and that a fresh reading is not a draft.
- **Deferred after final review (Harry: defer; recorded in the spec, §10):** tier frequencies with Wilson uncertainty displayed (§4.3); placing a tumour by which common before/after events it already has (§4.4); both quantities, all versus recurrent events (§4.1); evolution lines on the comparison browser page (§4.5). LOH tiers are 100% "before" by rule construction and must never be presented as a frequency when tiers are displayed.

## 2026-12-02 — Wording fix, timing coverage stage stopped at its data gate (branch `m1c-timing-coverage`)

- **Pushed** main to origin (24f9306, evolution stage) after reverting the stray ruff reformat of 12 old plan docs.
- **Comparison wording (881542b):** "Gained since X" now says "not assessed (no event in B is validated to count yet)" when the later tumour has no counted events; "none" is kept only when counted events exist and the baseline shares them all. While gain timing is not validated, "none" read as a finding.
- **Why 825 doubled tumours lack mutation timing:** 441 are in MC3 with zero PASS SNVs (412 `wga`, whole-genome-amplified DNA, whose distorted allele fractions make them unusable for MutationTimeR), 384 are not in MC3.
- **Timing coverage stage** (design `docs/superpowers/specs/2026-12-02-onca-timing-coverage-design.md`, approved by Harry; plan `docs/superpowers/plans/2026-12-02-onca-timing-coverage.md`): GDC open masked SNVs for those tumours, normal DNA only, pre-declared gate. Built Tasks 1–2 (`scripts/validation/gdc_snvs.py`: GDC listing with truncation guard, analyte/sample-type selection, SNV parsing, hg38 → hg19 liftover with pyliftover; tests `tests/test_gdc_snvs_script.py`). Data gate: 60 usable tumours of 820, median 53 SNVs → expected 0–3 clear gain events against 11 needed. **Harry stopped the stage**; nothing was timed, no mark changed, check 1 stays not enough data (89/100). Recorded in `docs/validation/evolution-checks.md` ("Coverage addition 2026-12"). GDC open MAFs have no `FILTER` column (tool uses `GDC_FILTER`).
- **Next:** research item — open whole-genome somatic SNV sources with VAF counts, allele-specific copy number and purity (exome data for TCGA is exhausted for gain timing).

### 2026-12-02 (later) — Whole-genome gain timing: PCAWG research and check 1w design (branch `m1c-wgs-timing`)

- **Research** (follow-up to the stopped GDC stage): open whole-genome sources with SNV read counts, allele-specific copy number and purity. The open ICGC part of PCAWG has all three (consensus SNVs with `t_ref_count`/`t_alt_count`, consensus copy number, purity), GRCh37, and no TCGA donors, so it is independent of check 1. PCAWG per-segment timing stays controlled; the published `WGD.time` (years before diagnosis) and GRITIC's route table (Baker et al. 2024, Zenodo, CC-BY-4.0) are open.
- **Design** `docs/superpowers/specs/2026-12-02-onca-wgs-timing-check-design.md` (draft `e332dd2`, approved by Harry `24ec7e7`), plan `docs/superpowers/plans/2026-12-02-onca-wgs-timing-check.md` (`598d54c`): check **1w** = check 1's question, code and marks on PCAWG, with a blinded pipeline sanity gate before any comparison, GRITIC as a reported-only cross-check, and **rule B** (Harry, 2026-12-02): `evolution.timing.gain` is validated iff 1w passes and check 1 neither fails nor is kappa undefined. The frozen registry is not edited; 1w lives in an addendum (`evolution_checks_addendum_wgs.json`).
- **Data gate (Tasks 1–3, no timing):** 1,830 donors kept (one aliquot each), 20,985,343 SNVs; Onca calls 502 doubled, **496 usable**, all with SNVs (stop rule 20 not triggered). Pre-declaration written (`d13ee76`, `d6c322b`), including the one deviation from check 1: no SNV-weighted fallback (check 1's 89 events used none).

## 2026-12-03 — Check 1w run on PCAWG; gain timing validated under rule B (branch `m1c-wgs-timing`)

- **Approval:** Harry approved the check 1w pre-declaration on 2026-12-03 before any SNV was timed (approval commit `5818048`, recorded `6dea059`), as drafted except the sanity-gate mark: option (ii), Spearman ρ ≥ 0.70 (draft 0.80).
- **Built after approval:** addendum loader, `not_run` outcome and rule B in the verdict runner (`99ee6e8`); pooled MutationTimeR on PCAWG and the blinded sanity gate (`5185442`, review fixes `5a06490`: attempt limit enforced, unrounded ρ, exclusion counts); check 1w as a `timing_check --cohort pcawg` option (`1b2fce9`); GRITIC cross-check (`fb59c2b`); owner exception restricted to check-1 records that are "not checked" (`5f31618`, from review).
- **What ran:** pooled MutationTimeR on the 496 usable doubled tumours (476 timed, 0 failed, 20 skipped below 5 reads per clonal copy); sanity gate; check 1w; GRITIC cross-check; verdict runner. Check 1's TCGA inputs were not re-run.
- **Sanity gate: PASS on attempt 1** (ρ 0.876, n 303; by `accel`, reported only: 2.5x 0.879 (13), 5x 0.836 (210), 7.5x 0.902 (80)). **No fix round was used.** No label was compared with any timing before the gate passed.
- **Check 1w: pass.** Agreement 0.973 (Wilson 0.952–0.985), κ 0.926, 409 clear gain events from 200 tumours (99 before / 310 after) at check 1's marks (0.80 / 0.60; 100 events, 20 tumours, 10 per class). Caveat beside the pass: it confirms which side of doubling a gain falls on under the parsimony assumption MutationTimeR shares with Onca, not that the simplest history is true. Ambiguous share: Onca 0.126, MutationTimeR 0.565. Reported only: copy-neutral LOH 93 events, 0.989, κ 0.0; doubling-agree 0.973 / κ 0.926 (405); excluding `wgd_uncertain` 0.972 / κ 0.921 (387); per histology all types with ≥ 20 events ≥ 0.93.
- **GRITIC (reported only):** main rule (a route is "before" if ANY gain node precedes the WGD, GRITIC's own `pre_post_non_gain.py`): Onca vs GRITIC 0.672 (Wilson 0.62–0.72), κ 0.335 (348 events, 158 tumours); MutationTimeR vs GRITIC 0.803, κ 0.617 (178, 109). Sensitivity rule (ALL gain nodes before): Onca 0.814, κ 0.156; MutationTimeR 0.856, κ 0.555. The Onca and MutationTimeR κ values come from different event sets (348 vs 178 events), so they are not like-for-like. The approved step 7 text did not define routes with several gain nodes; the implementer saw both rules' results before fixing the main rule to GRITIC's code, so both are recorded. Meaning: the low Onca–GRITIC κ is the "partly by construction" caveat made visible; Onca and MutationTimeR share the parsimony assumption, GRITIC often prefers other routes.
- **Verdict (rule B, an owner exception):** 1w pass, check 1 not enough data (89/100, unchanged) → **`evolution.timing.gain` not validated → validated under a written owner exception**, date 2026-12-03. Rule B is Harry's decision of 2026-12-02, an exception to check 1's own n ≥ 100 floor. Entry copied from `evolution_verdicts.json` (evidence = rule-B evidence; checks = check 1's two "not checked" records, which keep their 2026-11-28 run date and figures and gain only the rule-B owner exception, plus the two passed 1w records with approval `5818048`). One stated exception to "copy runner text only": the runner stamps today's date on every record, so check 1's `run_date` was set back to 2026-11-28 by hand (check 1 was not re-run; same precedent as check 0 on 2026-11-28). No other status key changed. Gains (tested allele states major 3–4) count again toward placement and "what comes next"; losses and copy-neutral LOH still do not.
- **Tests:** the four status-pin tests in `tests/test_validation_status.py` that pinned the 2026-11-28 withdrawal were updated to the rule-B decision (validated set, 1w record ids and approval commit, the 2026-11-28 withdrawal test replaced by a rule-B test).
- **Nothing was adjusted after results:** no mark, rule, wording, sanity-gate mark or GRITIC clear rule changed; the frozen registry is byte-identical. Results in `docs/validation/evolution-checks.md` ("Results — check 1w (PCAWG), 2026-12-03").
- **Follow-ups:** the verdict runner should carry over the source run date for checks it did not re-run (it currently stamps today's date on every record); the "partly by construction" caveat is in the status evidence and rule-B text but not appended to each counted gain in reports (the status entry has no `caveat` field); pre-existing failing test `test_network_imports_are_confined_to_the_allowlist` (`gdc_snvs.py` imports httpx) still open.

### 2026-12-03 (later) — Merge, test investigation, real-tumour check, two fixes (branch `m1c-real-check-fixes`)

- **Merged and pushed:** `m1c-wgs-timing` fast-forwarded into main (`de4bfe9`) and pushed with the 3 earlier unpushed commits (19 in all). `pixi run test` on main: 2,176 passed.
- **Test investigation:** a bare `pytest` (which also runs `reference`, `r` and `llm` tests) gave 7 failures, none from the merged branch. 4 are the pre-registered PanCanAtlas concordance FAILs, unchanged since M1a+ (WGD vs ABSOLUTE 0.826, ploidy r 0.504, deep deletion κ 0.286, wGII vs ASCAT GI r 0.885). The 3 `llm` evals failed at $0 because the WSL API key returned `401 invalid x-api-key` (the 2026-12-02 runs failed the same way). Harry replaced the key; the live smoke test then passed. All 6 `r` tests pass. (The network-allowlist failure listed above was fixed in `de4bfe9`.)
- **Real-tumour check** (step 1 of the order Harry agreed today): three doubled TCGA tumours with timed gains (TCGA-GN-A26C and TCGA-EE-A2MJ, SKCM; TCGA-CG-4305, STAD) run through `onca analyse`, the report section and one chat question. Gains now count, the untested-allele badge (major copy number above 3–4) works, quality warnings and the prevalence (not prediction) framing of "what comes next" come through. Two problems found:
  1. **Simplest-order caveat missing** from every surface; gains showed only "validated". Harry approved the wording (2026-12-03): "Gain timing assumes the simplest order of events; it shows which side of doubling a gain most likely falls on, not that this history is certain." A first version put it in `evolution_notes`, which reached every surface (report, CLI, chat twice, comparisons, figures, browser page); Harry judged that too broad and chose the scope: one note under the evolution table (report and browser page) and, in chat, one Onca closing line only when the answer discusses gain timing. That first version was not merged; the narrowed version follows separately.
  2. **Garbled chat sentence** ("...placed after it: before doubling, before doubling, before doubling."). Root cause, reproduced with the raw model output: a timing-label value displays only "before doubling" / "after doubling" / "present", without its event, and the model sometimes listed label slots away from their arms ("The labels are {3q}, {8p} and {8q}"). Grounding could not catch it because each slot is a valid value. Fix: new grounding rule (ruleset version 3 → 4) removing a claim whose timing-label slot is not preceded, within four words since the previous slot, by its own arm or gene name (reason "timing label not next to its event"), plus one line in the chat and report instructions telling the model to write "3q ({...3q_gain})". Live re-check, 3 runs: every label slot sat next to its arm, and no claim was removed for this reason.
- **Also noticed, not fixed:** the chat's "not yet validated" line includes a bare "Evolution path" entry; "what comes next" can list an arm gain for an arm that is currently a mixed loss (e.g. 8q in TCGA-GN-A26C); `scripts/validation/gdc_snvs.py` fails `ruff format --check` (pre-existing).
- **Gain-timing caveat, narrowed scope (branch `m1c-gain-caveat-scope`):** the caveat now appears in two places only, as Harry chose: one note directly under the evolution table (report and browser page) when the table shows a gain timed before or after doubling, and one Onca closing line in chat only when an answer cites or inserts a gain's before/after label. It is not among the general evolution notes, so the command line, comparisons and figures do not show it, and the model is not handed it to repeat. Live check on TCGA-CG-4305: a gain-timing question closed with the caveat once; a ploidy question had none; the CLI printed none.

## 2026-12-04 — How a tumour differs from its cancer type (branch `m1c-differs-from-type`)

**What was built.** Harry's question: which of this tumour's arm events are timed or found differently from other doubled tumours of its cancer type? Departures are descriptive comparisons with Onca's reading of TCGA, not explanations. Each tumour is now compared, event by event, with the doubled TCGA tumours of its type. Departures are computed at analysis time and saved in `results.json` (`evolution.departures`, stored with the `paths_version`), so every surface reads the same numbers.

- **Report:** a subsection "How this tumour differs from doubled TCGA <type> (n = N)" in the evolution section: a one-line summary, "Timing unlike its type", "Uncommon in its type", "Matches its type", how many of the type's common events the tumour has, and the exploratory list of common after-doubling events it lacks.
- **Command line:** one line, "Differs from TCGA <type>: ...".
- **Browser page:** the same block, with the same wording.
- **Figure 6 (evolution map):** timed arm events laid against the cancer type's timing, with departures marked.
- **Comparison page:** shared timed events and departures across tumours.
- **Chat:** departure, tier and prevalence values are slots (numbers never typed by the model); grounding ruleset 5; a comparison chat cites how each tumour differs from its type; the gain-timing caveat checks the cited tumour.

**Decided rules.** A timing departure needs the type's lower confidence bound above 0.5 for the opposite side of doubling (`ci_low > 0.5`). An event is "uncommon" when it is in the type's path and under 10% of the type's doubled tumours have it (amended in the final review, below), and "common" at 20% or more. LOH is never compared on timing: in the paths, LOH tiers are before doubling by construction, so a before/after comparison would carry no information. The summary counts validated events only; unvalidated events are still listed, labelled. The number of tumours behind each event (n) was recovered exactly from the stored Wilson bounds for all 2,620 reference events.

**Real-tumour check** (`onca analyse ... --build hg19`, segments from `~/onca-data/reference/raw/ascat_tcga_hg19/segments/`, output in `~/onca-data/scratch/differs_20261204/<case>`). CLI lines (verbatim):

- TCGA-CG-4305 (STAD, purity 0.25, ploidy 4.4778):

```
Evolution path: placed on the TCGA STAD path (3 before-doubling, 5 after-doubling events counted)
Differs from TCGA STAD: 2 timing departures, 0 uncommon events (validated events only)
```

- TCGA-GN-A26C (SKCM, purity 0.23, ploidy 4.9616):

```
Evolution path: placed on the TCGA SKCM path (5 before-doubling, 7 after-doubling events counted)
Differs from TCGA SKCM: 4 timing departures, 1 uncommon event (validated events only)
```

- TCGA-EE-A2MJ (SKCM, purity 0.21, ploidy 3.958):

```
Evolution path: placed on the TCGA SKCM path (0 before-doubling, 12 after-doubling events counted)
Differs from TCGA SKCM: 0 timing departures, 0 uncommon events (validated events only)
```

Differs blocks (report markdown, verbatim; the long per-arm event tables of the two SKCM tumours are left out here).

TCGA-CG-4305:

~~~~markdown
### How this tumour differs from doubled TCGA STAD (n = 219)

2 timing departures, 0 uncommon events (validated events only)

Timing unlike its type:

- 3q gain: before doubling in this tumour (untested allele state); its type: after in 88% (64-97%, n = 16)
- 8q gain: before doubling in this tumour (validated); its type: after in 82% (69-90%, n = 50)
- 8p gain: before doubling in this tumour (validated); its type: after in 77% (57-90%, n = 22)

Matches its type: 7p gain, 7q gain, 13q gain, 20p gain, 20q gain (after doubling)

Of STAD's common after-doubling gains, this tumour has 5 of 13 (13q, 20p, 20q, 7p, 7q).
Of STAD's common after-doubling losses (not validated), this tumour has 0 of 8.
Of STAD's common before-doubling losses (not validated), this tumour has 0 of 1.

| Event | Versus doubling | Status | Note |
| --- | --- | --- | --- |
| 3q gain | before doubling | untested allele state | outside the allele states the timing check tested (major copy number 3-4) |
| 6p LOH | before doubling | not validated | - |
| 6q LOH | before doubling | not validated | - |
| 7p gain | after doubling | validated | - |
| 7q gain | after doubling | validated | - |
| 8p gain | before doubling | validated | - |
| 8q gain | before doubling | validated | - |
| 13q gain | after doubling | validated | - |
| 20p gain | after doubling | validated | - |
| 20q gain | after doubling | validated | - |

Note: Gain timing assumes the simplest order of events; it shows which side of doubling a gain most likely falls on, not that this history is certain.

After-doubling events common in doubled TCGA STAD tumours that this tumour lacks (exploratory):

- 5p gain: 35.2% of 219 doubled TCGA STAD tumours (exploratory)
- 10p gain: 29.7% of 219 doubled TCGA STAD tumours (exploratory)
- 1q gain: 29.2% of 219 doubled TCGA STAD tumours (exploratory)
- 18p gain: 23.7% of 219 doubled TCGA STAD tumours (exploratory)
- 12p gain: 20.1% of 219 doubled TCGA STAD tumours (exploratory)

Research inference, not treatment advice.
~~~~

TCGA-GN-A26C (**SUPERSEDED, do not quote**: this block's "10p gain: not seen in doubled TCGA SKCM tumours" line and its "1 uncommon event" count are wrong; the corrected block is under "2026-12-04 (later) — Final review fixes" below):

~~~~markdown
### How this tumour differs from doubled TCGA SKCM (n = 226)

4 timing departures, 1 uncommon event (validated events only)

Timing unlike its type:

- 2q gain: before doubling in this tumour (validated); its type: after in 91% (73-98%, n = 23)
- 3p gain: before doubling in this tumour (validated); its type: after in 88% (64-97%, n = 16)
- 20p gain: before doubling in this tumour (validated); its type: after in 88% (74-95%, n = 40)
- 22q gain: before doubling in this tumour (validated); its type: after in 84% (67-93%, n = 31)

Uncommon in its type:

- 10p gain: not seen in doubled TCGA SKCM tumours (validated)
- 16p LOH: in 6% of 226 doubled TCGA SKCM tumours (not validated)
- 6p LOH: in 7% of 226 doubled TCGA SKCM tumours (not validated)
- 6p loss: in 7% of 226 doubled TCGA SKCM tumours (ambiguous; not validated)
- 12p LOH: in 8% of 226 doubled TCGA SKCM tumours (not validated)
- 19q LOH: in 8% of 226 doubled TCGA SKCM tumours (not validated)
- 8q loss: in 9% of 226 doubled TCGA SKCM tumours (ambiguous; not validated)

Matches its type: 1q gain, 2p gain, 3q gain, 7p gain, 7q gain, 8p gain, 13q loss (after doubling)

Of SKCM's common after-doubling gains, this tumour has 6 of 19 (1q, 2p, 3q, 7p, 7q, 8p).
Of SKCM's common after-doubling losses (not validated), this tumour has 1 of 10 (13q).
Of SKCM's common before-doubling losses (not validated), this tumour has 0 of 3.

[event table omitted here; same as the report]

Note: Gain timing assumes the simplest order of events; it shows which side of doubling a gain most likely falls on, not that this history is certain.

After-doubling events common in doubled TCGA SKCM tumours that this tumour lacks (exploratory):

- 20q gain: 59.7% of 226 doubled TCGA SKCM tumours (exploratory)
- 8q gain: 55.8% of 226 doubled TCGA SKCM tumours (exploratory)
- 6p gain: 47.8% of 226 doubled TCGA SKCM tumours (exploratory)
- 13q gain: 28.3% of 226 doubled TCGA SKCM tumours (exploratory)
- 5p gain: 26.1% of 226 doubled TCGA SKCM tumours (exploratory)

Research inference, not treatment advice.
~~~~

TCGA-EE-A2MJ:

~~~~markdown
### How this tumour differs from doubled TCGA SKCM (n = 226)

0 timing departures, 0 uncommon events (validated events only)

Timing unlike its type:

- 6q loss: after doubling in this tumour (not validated); its type: before in 62% (53-70%, n = 121)

Matches its type: 1p gain, 1q gain, 4q gain, 6p gain, 7p gain, 7q gain, 8q gain, 11p loss, 12p gain, 14q gain, 15q gain, 19p loss, 22q gain (after doubling)

Of SKCM's common after-doubling gains, this tumour has 7 of 19 (12p, 1q, 22q, 6p, 7p, 7q, 8q).
Of SKCM's common after-doubling losses (not validated), this tumour has 2 of 10 (11p, 19p).
Of SKCM's common before-doubling losses (not validated), this tumour has 0 of 3.

[event table omitted here; same as the report]

Note: Gain timing assumes the simplest order of events; it shows which side of doubling a gain most likely falls on, not that this history is certain.

After-doubling events common in doubled TCGA SKCM tumours that this tumour lacks (exploratory):

- 20q gain: 59.7% of 226 doubled TCGA SKCM tumours (exploratory)
- 20p gain: 49.6% of 226 doubled TCGA SKCM tumours (exploratory)
- 8p gain: 31.9% of 226 doubled TCGA SKCM tumours (exploratory)
- 13q gain: 28.3% of 226 doubled TCGA SKCM tumours (exploratory)
- 5p gain: 26.1% of 226 doubled TCGA SKCM tumours (exploratory)

Research inference, not treatment advice.
~~~~

What the three show. **TCGA-CG-4305:** 8p and 8q gains sit under "Timing unlike its type" as expected (before doubling here; STAD places them after doubling in 77% and 82%). 3q is listed too, but because its allele state is outside what the timing check tested it is shown "untested allele state" and not counted, which is why the summary says 2 departures and the list has 3. **TCGA-GN-A26C:** 4 validated timing departures (2q, 3p, 20p, 22q gains before doubling). The block above also listed "10p gain: not seen in doubled TCGA SKCM tumours" and counted it as 1 validated uncommon event. That was a defect, found in the final review and fixed (see "Final review fixes" below): 10p gain is absent from the SKCM path because the paths builder drops events whose timing votes are tied or all ambiguous, not because no doubled SKCM tumour has it (SKCM 10p gain is in about 5% of doubled tumours). The corrected block and CLI line are recorded below. **TCGA-EE-A2MJ:** 0 validated departures; the one listed departure (6q loss) is not validated, so it is shown but not counted.

**Live chat check** (one question on TCGA-CG-4305, "How does this tumour's evolution differ from stomach cancers in general?"). Answer, verbatim:

~~~~text
* I compared this tumour with doubled TCGA stomach cancers (STAD, n = 219), not with every stomach cancer. Whole-genome doubling means the cell copied its entire genome once. Onca calls it here using the Bielski et al. rule from Nature Genetics. Each arm event is timed as happening before or after that doubling.
* Among validated events, this tumour differs from the type in 2 timings and has 0 events that are uncommon in the type.
* The main difference is chromosome 8. In this tumour, 8q (before doubling) and 8p (before doubling) were gained before doubling. In doubled TCGA STAD, 8q (after in 82% (69-90%, n = 50)) and 8p (after in 77% (57-90%, n = 22)) are usually gained after doubling. Both timings in this tumour are validated.
* The gain of 3q (before doubling) also differs from the type: in doubled TCGA STAD, 3q (after in 88% (64-97%, n = 16)) is usually gained after doubling. This label is not validated, because this region's allele state is outside what the timing check tested. It is also not among the validated departures counted above.
* The other gains follow the usual pattern for the type. Gains of 7p (after in 83% (71-91%, n = 53)), 7q (after in 92% (76-98%, n = 26)), 13q (after in 79% (62-90%, n = 29)), 20p (after in 80% (69-88%, n = 65)) and 20q (after in 81% (70-88%, n = 77)) are each placed after doubling, as is common in doubled TCGA STAD. Each of these timings is validated.
* Loss of heterozygosity (LOH) means one parental copy of a region has been lost. LOH on 6p (before doubling) and 6q (before doubling) is also placed before doubling. Neither label is validated, and neither is compared with the type.
* Some arm gains often seen after doubling in TCGA STAD are absent here. Their share among doubled TCGA STAD tumours is: 5p 35.2% of 219 doubled TCGA STAD tumours, 10p 29.7% of 219 doubled TCGA STAD tumours, 1q 29.2% of 219 doubled TCGA STAD tumours, 18p 23.7% of 219 doubled TCGA STAD tumours, and 12p 20.1% of 219 doubled TCGA STAD tumours. These figures are exploratory: they show how common each gain is in that group, not a prediction for this tumour (exploratory).
* Input quality passes with warnings, and one warning affects this whole reading. The doubling call itself is ambiguous: an even-only profile may have been called doubled (measured value 6%). Every before- or after-doubling label depends on that call. Purity, the share of tumour cells in the sample, is also low at 25%.
* Read the chromosome 8 timing difference with caution until the doubling call is confirmed. Also note that driver amplifications are not yet part of the evolution path.
Not yet validated against a truth set: Evolution path; Evolution path: 3q gain; Evolution path: 3q gain versus TCGA STAD; Evolution path: 6p LOH; Evolution path: 6q LOH; Evolution path: next event 5p gain; Evolution path: next event 10p gain; Evolution path: next event 1q gain; Evolution path: next event 18p gain; Evolution path: next event 12p gain.
Research inference, not treatment advice.
Driver amplifications are not yet added to the evolution path.
Gain timing assumes the simplest order of events; it shows which side of doubling a gain most likely falls on, not that this history is certain.
~~~~

Checks: every departure and tier value sits next to its arm name (8q, 8p, 3q, 7p, 7q, 13q, 20p, 20q); no claim was removed (established from the terminal output above: `onca chat` prints a "[removed: not grounded - <reason>]" line after the closing lines for each removed claim, and the captured output has none); the gain-timing caveat closed the answer once. The answer also said the doubling call was ambiguous with "measured value 6%" while the command line said "0.0% ... one odd and one even allele"; the stored check value is 0.0634 (the allele-at-0 share), so the chat quoted the stored value; not caused by this feature.

**Test suite and lint.** The first `pixi run test` gave 2,242 passed and 1 failed (`tests/test_results_contract.py::test_committed_schema_matches_model`): the committed results schema did not yet include the saved departures. Regenerated with `pixi run schema` (`docs/contracts/results.schema.json`, additions only: Departures, TimingDeparture, UncommonEvent, PathPlacement, TypeGainTiming and the optional `departures` on the evolution reading); `schema_version` stays "1" because `departures` is optional and old results still load. Re-run: 2,243 passed, 1 skipped, 62 deselected (9 min 16 s), 0 failures. `pixi run lint`: ruff check passes; `ruff format --check` fails only on the known `scripts/validation/gdc_snvs.py`.

### 2026-12-04 (later) — Final review fixes (branch `m1c-differs-from-type`)

**Final review fixes.** The whole-branch review found one critical defect and several smaller ones; all were fixed in one wave.

- **"Uncommon" no longer lists events absent from the path.** The paths builder (`scripts/validation/build_evolution_paths.py`) drops an event when all its timing votes are ambiguous or tied, so "absent from the path" does not mean "never seen" (the review found 146 of 188 absent pairs had in fact been seen in the type, e.g. HNSC 18q loss in 53% and SKCM 10p gain in about 5%). Until a paths rebuild stores prevalence for those events, "uncommon" includes only events in the path with prevalence under 10%; absent events (and all driver amplifications, which are never in the paths) are neither listed nor counted. The "not seen in doubled TCGA <type> tumours" wording is deleted, and `UncommonEvent.in_path` is dropped (results schema regenerated; `schema_version` stays "1"). The spec (§5.2, §5.5) carries a dated amendment. On the evolution map, an arm whose gain is absent from the path is drawn grey in the type row, "not available: no before/after majority stored for doubled TCGA <type>", instead of 0%.
- **"Not available" is said, not left blank.** For a placed reading saved before departures existed, the chat summary, the evolution lookup and the command line now say "How this tumour differs: not available for analyses saved before this feature; re-run the analysis to see it." (They said nothing before, which could read as "no departures".)
- **Paths version shown.** A line under the heading in the report and browser, and in the chat summary and lookup: "Compared with Onca's reading of TCGA (paths version 2026-11-28.2)."
- **Badges on matches and shared timed events.** "Matches its type" and the comparison's "Shared timed events" now carry each event's badge when it is not validated, e.g. "13q loss (not validated)".
- **Map fixes.** No copy-neutral LOH dot on a gained arm with LOH (e.g. 3:0); white symbols on the dark after-doubling tile (black was about 4.0:1); the reading's notes (QC, draft) in the figure 6 subtitle and in each figure 5 panel, so an exported image of a QC-failed tumour carries the note.
- **Comparison chat notes follow the cited tumours.** The QC and draft notes now come from every tumour whose evolution value the answer cites, not only the baseline.

**Corrected real-tumour output** (same command as above, output in `~/onca-data/scratch/differs_20261204_fix/<case>`). TCGA-GN-A26C, CLI (verbatim):

```
Evolution path: placed on the TCGA SKCM path (5 before-doubling, 7 after-doubling events counted)
  Driver amplifications are not yet added to the evolution path.
Differs from TCGA SKCM: 4 timing departures, 0 uncommon events (validated events only)
```

TCGA-GN-A26C differs block (verbatim):

~~~~markdown
### How this tumour differs from doubled TCGA SKCM (n = 226)

Compared with Onca's reading of TCGA (paths version 2026-11-28.2).

4 timing departures, 0 uncommon events (validated events only)

Timing unlike its type:

- 2q gain: before doubling in this tumour (validated); its type: after in 91% (73-98%, n = 23)
- 3p gain: before doubling in this tumour (validated); its type: after in 88% (64-97%, n = 16)
- 20p gain: before doubling in this tumour (validated); its type: after in 88% (74-95%, n = 40)
- 22q gain: before doubling in this tumour (validated); its type: after in 84% (67-93%, n = 31)

Uncommon in its type:

- 16p LOH: in 6% of 226 doubled TCGA SKCM tumours (not validated)
- 6p LOH: in 7% of 226 doubled TCGA SKCM tumours (not validated)
- 6p loss: in 7% of 226 doubled TCGA SKCM tumours (ambiguous; not validated)
- 12p LOH: in 8% of 226 doubled TCGA SKCM tumours (not validated)
- 19q LOH: in 8% of 226 doubled TCGA SKCM tumours (not validated)
- 8q loss: in 9% of 226 doubled TCGA SKCM tumours (ambiguous; not validated)

Matches its type: 1q gain, 2p gain, 3q gain, 7p gain, 7q gain, 8p gain, 13q loss (not validated) (after doubling)

Of SKCM's common after-doubling gains, this tumour has 6 of 19 (1q, 2p, 3q, 7p, 7q, 8p).
Of SKCM's common after-doubling losses (not validated), this tumour has 1 of 10 (13q).
Of SKCM's common before-doubling losses (not validated), this tumour has 0 of 3.
~~~~

TCGA-CG-4305 and TCGA-EE-A2MJ were re-run too. Their CLI lines are unchanged. Both blocks gain the "Compared with Onca's reading of TCGA (paths version 2026-11-28.2)." line under the heading; CG-4305's block is otherwise unchanged. EE-A2MJ's matches line now carries the loss badges (verbatim):

```
Matches its type: 1p gain, 1q gain, 4q gain, 6p gain, 7p gain, 7q gain, 8q gain, 11p loss (not validated), 12p gain, 14q gain, 15q gain, 19p loss (not validated), 22q gain (after doubling)
```

No new live chat was run for this wave.

**Also noticed, not fixed.** In the live chat check above, the chat quoted the QC doubling-ambiguity value as "6%" (the stored check value is 0.0634) while the command line prints "only 0.0% of the genome has one odd and one even allele". This predates this branch and needs its own investigation.

**Test suite and lint.** `pixi run test` after the fixes: 2,252 passed, 1 skipped, 62 deselected (9 min 16 s), 0 failures. `pixi run lint`: ruff check passes; `ruff format --check` fails only on the known `scripts/validation/gdc_snvs.py`.

### 2026-12-05 — Pre-merge fixes chosen by Harry (branch `m1c-differs-from-type`)

Harry chose three of the four open pre-merge items. The fourth (full per-tumour differs tables on the comparison page) waits for a later stage. The QC doubling-ambiguity discrepancy ("6%" in chat against "0.0%" on the command line) is to be investigated after the merge, on its own branch.

- **Figure 6 "not available" is a mark, not a bar.** In the type row, a gain with no before/after majority stored for the type was drawn as a full-height grey bar, which could read as 100%. It is now a small grey "n/a" at the foot of the column, with no bar drawn (`#767676`, 4.5:1 on white; tooltip unchanged). The caption now says "n/a: not available, …" in place of "Grey: not available, …". Spec §5 item 6 note updated.
- **Comparison-chat notes name their tumour.** The closing evolution notes (QC, draft, driver amplifications) now start with the label of each cited tumour they apply to. Example: "met: Not reliable for evolution conclusions (input quality fails)." When one note applies to more than one cited tumour it is shown once, listing them all ("primary, met: …"). If the evolution tool was used but no value was cited, the baseline's label is used. The labels appear only in the local closing lines and are never sent to the model. Single-tumour chat is unchanged.
- **Superseded marker.** The first TCGA-GN-A26C block in the 2026-12-04 entry (false "10p gain: not seen" line, "1 uncommon event") is now marked SUPERSEDED, do not quote, and points to the corrected block.
- **Tidy-up:** two unused `type: ignore` comments in `src/onca/evolution/departures.py` were removed (`mypy src` reported them).

**Test suite and type check.** `pixi run test`: 2,254 passed, 1 skipped, 62 deselected (8 min 5 s), 0 failures. `mypy src`: no issues. `ruff check` and `ruff format --check` on src and tests pass.

### 2026-12-05 (later) — QC doubling-ambiguity value named (branch `fix-qc-doubling-ambiguity`)

**Symptom** (noticed 2026-12-04 in the live chat check on TCGA-CG-4305): the chat said the doubling call was ambiguous with "measured value 6%", while the command line said "only 0.0% of the genome has one odd and one even allele".

**Root cause.** The doubling-ambiguity check (`_doubling_ambiguity`, `src/onca/qc.py`) can warn for three reasons: the share of the genome with an allele at 0 is 2% or less, the share with one odd and one even allele is 5% or less, or the doubling rules disagree. It stored only one number, always the allele-at-0 share, and the chat received it named just "Input quality: genome-doubling ambiguity". For TCGA-CG-4305 the warning came from the odd/even share (0.0%). The stored number was the allele-at-0 share (0.0634, above its 2% mark, so not the trigger). The model paired the number with the only problem in the sentence. No arithmetic was wrong and no threshold or verdict was affected. The fault was that the number was never named.

**Fix.**
- A check can now carry further named numbers (`QCCheck.measures`, optional; results schema regenerated, additions only, `schema_version` stays "1").
- The doubling check stores the odd/even share there, named "share of the genome with one odd and one even allele".
- Its main `value` is unchanged (still the allele-at-0 share) and is now named everywhere it is shown: "share of the genome with an allele at 0".
- The chat gets each number as its own named value (`qc.doubling_ambiguity` and `qc.doubling_ambiguity.odd_even`).
- The report and browser QC table names each number in the Value cell.
- Results saved before today keep the named allele-at-0 value. No odd/even value is invented for them.

**Real-tumour re-check** (TCGA-CG-4305, `onca analyse … --build hg19 --cancer-type STAD --purity 0.25`, output in `~/onca-data/scratch/qc_value_20261205/TCGA-CG-4305`). Chat values: "share of the genome with an allele at 0" 6%; "share of the genome with one odd and one even allele" 0%. Table cell: "share of the genome with an allele at 0: 0.0634; share of the genome with one odd and one even allele: 0.0". The verdict and sentence are unchanged. No live chat was run (no paid re-check). The fix gives the model the right number under the right name; it does not test the model's wording.

**Test suite and checks.** `pixi run test`: 2,259 passed, 1 skipped, 62 deselected (7 min 59 s), 0 failures. `ruff check`, `ruff format --check` (src, tests) and `mypy src`: clean.

## 2026-12-09 — TCGA type comparison panel (branch `m1c-aggressiveness`)

### Task 2: build script and packaged panel file

`scripts/validation/build_type_panel.py` builds `src/onca/data/type_panel.json` (version `2026-12-09.1`, `approval_commit` null, `built_from` records the raw `summary.tsv` sha256 `4e0cc0c8948d` and the CIN reference `ascat_v3_tcga_snp6 penalty70-hg19`). It runs the ploidy, wgd, aneuploidy, wgii, loh and gene_cn tools on one tumour at a time (the loop of `build_evolution_paths`). Per tumour it stores: the five panel measures, the doubling call, the Onca QC verdict, and one state per arm (+1 gain, -1 loss, 0 neutral against 4 copies if doubled, else 2; copy number from the aneuploidy tool's evidence rows). The amplification count is the number of gene_cn evidence regions of type amplification on autosomes. CIN signatures are joined from the built reference store on case; a case with no value is absent, never zero. A tumour with no doubling call is left out of the arm counts and the doubled share (none occurred: all 9,966 had a call). Values are rounded to 4 decimals and sorted.

**Reference group.** ASCAT release 10,674 tumours; 9,966 QC `Pass` (708 `Likely normal` dropped, the same rule as the reference build); of those 19 have Onca QC verdict `fails` and are excluded, leaving **9,947 tumours in 33 cancer types** (8,477 passes and 1,470 passes_with_warnings entered the pass/warn rows; warn-verdict tumours are kept). Exclusions by QC rule: `impossible_fit` 3, `noisy_profile` 16 (no tumour failed two rules). By type: BLCA 1, BRCA 4, COAD 3, GBM 1, LAML 1, PCPG 6, READ 3.

**n per type** (kept): ACC 89, BLCA 379, BRCA 1022, CESC 292, CHOL 35, COAD 415, DLBC 44, ESCA 178, GBM 500, HNSC 493, KICH 65, KIRC 506, KIRP 262, LAML 122, LGG 484, LIHC 355, LUAD 487, LUSC 477, MESO 84, OV 556, PAAD 131, PCPG 161, PRAD 434, READ 150, SARC 243, SKCM 446, STAD 438, TGCT 146, THCA 264, THYM 77, UCEC 480, UCS 55, UVM 77.

**File.** 933,398 bytes (about 0.9 MB), compact JSON. Full build took about 10 minutes in WSL (log `~/onca-data/validation/type_panel.log`, per-tumour rows `~/onca-data/validation/type_panel_rows.tsv`).

**Note.** The QC verdict string for exclusion is `fails` (not `fail`); `passes` and `passes_with_warnings` are kept.

### Task 3: the panel is computed and saved with each analysis

`run_analysis_with_evidence` now computes the type comparison (`type_panel_compute.compute_type_panel`) and saves it as `type_panel` in results.json (null for old analyses, a missing cancer type, or a type not in the panel; the type goes through `suggest_cancer_type`, so `brca` becomes BRCA). Rows follow the five panel measures, then the tumour's CIN signatures; each has the mid-rank percentile with its Wilson 95% range and n. Badge rule B: a row is not validated when its measure is not validated or its tool result carries `input_outside_validation` (reason: the outside-validated-input note). Custom-parameter tools give no row; no allele-specific input gives no LOH-fraction row and no LOH marks. Arm bars use baseline 4 if doubled, 2 if not, none without a wgd call; the arm LOH mark needs at least 0.8 of the covered arm with rounded minor copy number 0 and the arm not a loss. The departures count is the validated timing departures plus validated uncommon events (the `differs_summary` counting, now `validated_departure_counts`). The amplification count rule moved to `type_panel_compute.amplification_count` and the build script uses it (no number changes).

### Tasks 4-7: where the comparison is shown

The saved comparison is now shown in the written report (a subsection under Genome state), the `onca analyse` summary (one line: `Compared with TCGA {type}: {k} measures, see report`), the browser analysis page (a block after the key numbers), `onca plot` and the browser figures (figure 7, arm bars; figure 8, percentile strips), the comparison page (one column per tumour, each naming its own type and n; comparison figure 6 stacks each tumour's arm bars), and the chat (each percentile, the doubled share and the departures count are values with `typepanel:` ids, so the model sees them only as slots). All wording comes from `onca/type_panel_display.py`. No method or number changed in these tasks.

**Old reference lines replaced.** When an analysis has a saved comparison, the old reference-store percentile lines (and chat values) for the same measures are no longer shown, so one measure never shows two slightly different percentiles. Lines for measures the comparison does not cover (e.g. ploidy, `wgd.fraction_major_cn_ge_2`, `loh.homdel_fraction`) stay. Analyses saved before this feature keep all their old lines and say the comparison is not available.

**Bar graph baseline.** Figure 7 measures each arm against 2 copies, or 4 when the tumour is doubled. The validated arm calls (figure 2) use round(ploidy) instead, so a tumour of ploidy 3 is measured against 4 here and 3 there; figure 7 says its states are a display, not the validated calls. Bars are clipped at ±4 copies with the true value in the hover text. Shading behind each bar is the type's share with the arm gained (above) or lost (below), 2 copies high = 100%. Figure 8 draws the type's values thinned to every percentile (101 ticks), and only when the packaged panel is the version the analysis saved.

**Wording choices.** A row whose measure is not validated because the input is outside what the method was validated on says `(not validated: input outside what the method was validated on)` in the report; the full note stays in the caveats. A measure with no spread in its type says `no percentile (all n TCGA {type} tumours have the same value)`. A failed QC verdict adds `Not reliable for this comparison (input quality fails).`

**Policy gap found (not changed).** The chat's policy filter blocks "poor outcome", "prognosis", "survival" and "high risk", but lets "poor outlook", "worse outlook", "aggressive tumour" and "more dangerous" through. The plan keeps the filter unchanged, so this is left for Harry to decide.

### Task 8: real-tumour check

`onca analyse --cancer-type BRCA` on TCGA-3C-AAAU (doubled), TCGA-3C-AALK (not doubled) and a CNVkit `.call.cns` made from TCGA-3C-AALK (total copy number only):

| Input | Measures | Doubled row | Notes |
| --- | --- | --- | --- |
| TCGA-3C-AAAU | 20 (5 + 15 CIN) | yes; 549 of 1022 doubled (54%, 51-57%) | FGA 57th (54th-60th); aneuploidy 18, 72nd; amplification regions 16, 80th (not validated); every CIN row not validated (whole-number input, rule B); 0 departures |
| TCGA-3C-AALK | 5 | no | FGA 7th (6th-9th); CIN skipped (15 events); departures not available (not doubled) |
| CNVkit | 4 | unknown | no LOH-fraction row (absent, not zero); no wgd call, so figure 7 shows the no-baseline message |

The old reference lines printed only for ploidy, `wgd.fraction_major_cn_ge_2` and `loh.homdel_fraction`. These tumours are themselves in the TCGA group, so their percentiles include themselves (as the spec states). Not run here: a model-written report and a live chat answer (both send data to the model and cost money); the report section, the CLI line and the chat slots are checked by the tests instead.

**Tests.** `pixi run lint` passes; `pixi run test`: 2,344 passed, 1 skipped, 62 deselected (one capture test, `test_old_results_without_flag_unchanged`, was updated to pop the new `type_panel` summary entry, as it already does for `quality` and `evolution`).

## 2026-12-09 — Harry's decisions on the three open items; policy filter widened (branch `policy-outlook-wording`)

**Decisions (Harry, 2026-12-09).**

1. **Policy filter:** block prognosis by another name. `grounding.POLICY` now also removes claims containing `outlook*`, `aggressiv*`, `*danger*`, `lethal*`, `deadl*` and `fatal*` (reason `outside Onca's scope`). This closes the gap recorded under Task 4-7 above ("poor outlook", "worse outlook", "aggressive tumour", "more dangerous"). The chat and report system prompts now also tell the model never to call a tumour aggressive, dangerous or lethal or to describe its outlook, so fewer claims are written only to be removed. No fixed Onca text uses these words (checked with a search of `src/`). Tests: 13 new cases in `tests/agent/test_grounding.py`.
2. **Chat lookup tool over the type panel:** not built. The chat's summary values already cover every row the panel shows; revisit if real chat questions go beyond them.
3. **Throwaway clone test (spec §5.3):** approved as the research report proposes. Compare clone count, cluster CCFs and clonal fraction with the Dentro consensus on about 20 open ICGC tumours (cluster and tumour level only; per-mutation results are controlled), and get per-mutation truth from open simulated tumours (Mendeley, CC BY 4.0). Includes downsampling to 25-500 mutations. Exploration only, no pass mark.

**Correction to an earlier note.** "Consensus subclonal reconstructions are controlled" was only half right: they are controlled per mutation and open per cluster (Dentro et al. GitHub repository). TRACERx Zenodo 7018497 is restricted.

**Still open for Harry:** whether Part 1 carries the two "associated with" lines the research report proposes (WGD in advanced KRAS-mutant colorectal / TP53-wild-type ER+ breast, Bielski 2018; FGA/aneuploidy in prostate, Hieronymus 2018 and Stopsack 2019). Both are on the report's must-verify list first.

**Tests.** `pixi run test`: 2,357 passed, 1 skipped, 62 deselected; `pixi run lint` passes; `tests/agent` rerun after the prompt edit: 795 passed.

## 2026-12-09 — Throwaway clone test (spec 2026-12-08 §5.3), real tumours (branch `clone-test`)

Exploration only, no pass mark (spec §5.3). Reference: the open PCAWG consensus (Dentro et al. 2021, GitHub v1.1_20181121 summary and structures). The consensus is not truth; per-mutation truth waits for the simulations (below).

**Tumours** (`scripts/validation/clone_test_select.py`, rule fixed before any fit): from the 1,830-tumour open ICGC cohort built for the WGS timing check, not grey-listed, nrpcc ≥ 10, 1,000-50,000 SNVs → 1,026 candidates; 6 / 7 / 7 drawn from consensus subclone strata 0 / 1 / ≥2, one per purity bin, seed 20261209, one per cancer type within a stratum, preferring unused types. The first version allowed one per type across all strata; the 0-subclone stratum (28 candidates) has too few types for that, so the rule was relaxed before any fit. Result: 20 tumours, 17 types, purity 0.28-0.96, 1,100-47,496 SNVs, 6 doubled; every ≥2 tumour has exactly 2 consensus subclones (Harry kept the draw as it stood).

**Fits** (`scripts/validation/clone_test_run.py`, settings fixed before the run): PyClone-VI 0.2.0 in a separate `clone` pixi environment (default environment's 350 packages unchanged). Autosomal single-base SNVs with ≥ 1 alt read in a consensus segment with total copy number ≥ 1; normal copy number 2; consensus purity. Full fit capped at 10,000 SNVs; downsampled to 25/50/100/200/500 SNVs, 5 seeded draws each; beta-binomial, ≤ 10 clusters, 10 restarts. A cluster counts if it holds ≥ 5% and ≥ 2 SNVs; clonal if mean CCF ≥ 0.9. 520 fits.

**Results against the consensus** (`scripts/validation/clone_test_compare.py`):

| SNVs | subclone count exact | within ±1 | subclone found when consensus has one | none found when consensus has none | clonal fraction gap, median (IQR) | agrees with own full fit |
|---|---|---|---|---|---|---|
| 25 | 45% | 93% | 56% | 93% | 0.040 (0.003-0.100) | 73% |
| 50 | 48% | 93% | 63% | 100% | 0.025 (0.002-0.065) | 79% |
| 100 | 51% | 95% | 71% | 100% | 0.015 (0.002-0.044) | 84% |
| 200 | 50% | 93% | 69% | 100% | 0.011 (0.002-0.039) | 87% |
| 500 | 48% | 92% | 67% | 100% | 0.010 (0.003-0.026) | 90% |
| full | 50% | 90% | 64% | 100% | 0.009 (0.002-0.027) | 100% |

Largest-subclone CCF gap (where both have one): median 0.05-0.07 at every level.

**Post-hoc check (not pre-set)** (`scripts/validation/clone_test_posthoc.py`): at the full fit, most "missed" consensus subclones held < 6% of SNVs, below the 5% cluster rule. Re-reading the same fits: at a 1% cut the full fit finds a subclone in 93% of tumours that have one (exact count 65%, within ±1 100%), but at 500 SNVs it calls a false subclone in 20% of consensus-clonal tumours (none-found falls to 80%). At 25-50 SNVs the cut makes no difference (56-66% found).

**Reading.**
1. The clonal fraction is the robust measure: within about 0.01 of the consensus from 200 SNVs up, about 0.04 (IQR to 0.10) at 25.
2. Clone count undercounts: PyClone-VI merges or drops small subclones; exact agreement about half the time, ±1 about 90-100%.
3. No sharp collapse point: detection of an existing subclone is about 56% at 25 SNVs, about 63% at 50, about 70% from 100 (5% rule). A first estimate of the minimum for "is there a subclone at all" is about 100 SNVs, tentative.
4. **Caveat that matters for exomes:** downsampling here keeps WGS depth (nrpcc ≥ 10) per mutation. Exomes have fewer mutations *and* different depth; this test shows the effect of count only, not of depth. The minimum must not be applied to exomes until depth is tested too (report recommendation 2: gate on nrpcc as well as count).
5. The cluster-share cut trades missed small subclones against false ones; Part 2 would need it fixed by a pre-registered check, not chosen from this test.

**Simulations (PhylogicNDT500, Mendeley by4gbgr9gd v2, CC BY 4.0).** The file list is now verified (report must-verify item 4): `training_PhylogicNDT500_simulations_12_16.tar.gz` 447.2 MB (sha256 `09df91525c5e…`), `testing_SimClone1000_input.tar.gz` 436.5 MB, `testing_SimClone1000_truth.tar.gz` 2,477.6 MB. Automated download returns HTTP 403; Harry to download PhylogicNDT500 in a browser. Not run yet.

## 2026-12-09 — Throwaway clone test, simulated tumours with per-mutation truth (branch `clone-test`)

**Data.** PhylogicNDT500 simulations from Dentro et al. 2021 (Mendeley by4gbgr9gd v2, CC BY 4.0, credit: Dentro et al., "Characterizing genetic intra-tumor heterogeneity across 2,658 human cancer genomes", Cell 2021). Harry downloaded `training_PhylogicNDT500_simulations_12_16.tar.gz` in a browser (automated download returns 403); sha256 `09df91525c5e53bc7f3cdd7b7a1107836a670eec2c720e174724a88a88294f30` matches Mendeley's. Archive listed first (no absolute or `..` paths); only the text folders were extracted (≥ 3 alt read sets, never `_all`). 500 simulations: 1-5 true clusters, 1,383-6,924 SNVs, purity 0.16-0.99; 384 have some subclonal copy-number segments.

**Method** (`scripts/validation/clone_test_sim.py`, fixed before any simulation was fitted except the one trial below): 4 simulations at each true cluster count 1-5 (seed 20261209); same filters, PyClone-VI settings, downsampling and cluster reading as the real tumours; only clonal copy-number segments used. Truth: mutation clonal if its true cluster's CCF ≥ 0.9. Per fit: clonal/subclonal call accuracy per mutation, subclonal recall, adjusted Rand index (ARI) against the true clusters.

**Trial on Sim_500_1 (not in the 20).** Purity 0.4, nrpcc about 7, true clusters CCF 1.0/0.62/0.46. Input checked: naive CCFs from read counts separate the clusters (medians 1.0/0.69/0.57). PyClone-VI (beta-binomial) put 4,656 of 4,658 SNVs in one cluster at CCF 0.80, so every clonal mutation was called subclonal (accuracy 0.48). The binomial density did better but still poorly (one subclone at 0.71, clonal fraction 0.30 vs true 0.52). Not used further.

**Results (20 simulations, 520 fits):**

| SNVs | subclone count exact | within ±1 | subclone found when true has one | none found when truly clonal | clonal fraction gap, median (IQR) | per-mutation clonal call accuracy | ARI |
|---|---|---|---|---|---|---|---|
| 25 | 35% | 79% | 75% | 100% | 0.140 (0.000-0.280) | 0.840 | 0.418 |
| 50 | 37% | 76% | 78% | 100% | 0.140 (0.020-0.260) | 0.850 | 0.471 |
| 100 | 41% | 71% | 80% | 100% | 0.100 (0.010-0.230) | 0.855 | 0.460 |
| 200 | 40% | 70% | 81% | 100% | 0.112 (0.005-0.247) | 0.870 | 0.476 |
| 500 | 42% | 73% | 81% | 100% | 0.106 (0.007-0.233) | 0.870 | 0.507 |
| full | 40% | 75% | 88% | 100% | 0.113 (0.005-0.265) | 0.869 | 0.509 |

**Reading.**
1. **Against truth, the fits are much worse than against the consensus.** Clonal fraction gap about 0.11 (vs about 0.01 against Dentro on real tumours). Either the real tumours are easier (all nrpcc ≥ 10, chosen that way) or the consensus shares PyClone-VI-like biases; this test cannot tell which. The real-tumour agreement must not be quoted as accuracy.
2. **Main failure: subclones near the clonal peak are merged into it.** Clonal fraction is mostly overestimated (e.g. true 0.49 → 0.84, 0.38 → 0.75, 0.58 → 0.84); two simulations with one subclone (true clonal fraction 0.55 and 0.85) were called fully clonal. With 3-4 true subclones, 1-2 were found.
3. **Truly clonal tumours were always right:** no false subclone in any of the 4, at any level (100%).
4. **Low depth gives the opposite, worse failure:** the one simulation with nrpcc < 10 (Sim_500_460, 6.5) and the trial (about 7) collapsed into a single sub-clonal cluster, calling every mutation subclonal. This supports gating on nrpcc (research report recommendation 2).
5. **Mutation count matters little between 25 and full** (per-mutation accuracy 0.84 → 0.87, ARI 0.42 → 0.51); method and depth limit the result more than count. Combined with the real tumours, the honest statement is: below about 100 SNVs detection of any subclone falls (real tumours 56-71%), but even at full count the subclone *count* and *exact clonal fraction* are not reliable with this clusterer and these settings.

**Limits.** One clusterer (PyClone-VI 0.2.0, default priors), one density pre-set (beta-binomial), one cluster-share rule, 20 simulations of one simulator; depth not varied independently of count.

### Check S1 written (Part 2, subclonal evidence; branch `clone-test`)

`docs/validation/subclonal-checks.md` and `src/onca/data/subclonal_checks.json` (`approval_commit` null, pending Harry) written before any code that runs the check. `scripts/validation/subclonal_s1_split.py` split the 479-simulation pool (clone-test 20 and Sim_500_1 excluded), seed 20261209, stratified by true cluster count: tuning 234 (1-cluster 16, 2: 12, 3: 62, 4: 71, 5: 73), test 245 (1-cluster 30, 2: 11, 3: 61, 4: 70, 5: 73). Split sha256 `1e7307be00853cc7a593c739f2b4dc3512c0625772717a776cd862b3bcb9b068`.

### Subclonal core written (Part 2, subclonal evidence; branch `clone-test`)

**Dependency route (spec §6.4).** `pyclone-vi = "*"` added to the default environment (PyClone-VI 0.2.0). Lockfile comparison, `environments.default.packages.linux-64` of `HEAD:pixi.lock` against the new lock: 349 packages before, 358 after; added `cached-property`, `cached_property`, `h5py`, `hdf5`, `libaec`, `llvmlite`, `numba`, `pyclone-vi`, `threadpoolctl`; none removed, none changed version. Kept in the default environment; the separate `clone` feature and environment were removed from `pixi.toml` (their entries leave `pixi.lock`).

**Method (no number changed).** `src/onca/subclonal/`: `convert.py` (the clone test's SNV-to-segment join, now shared: `clone_test_run.pyclone_input` is `convert.pyclone_table`; `join_segments` is the product entry), `backend.py` (PyClone-VI `fit -c 10 -d beta-binomial -r 10 --seed 20261209`, normal copy number 2, tumour content = purity), `evidence.py` (gate, cap, reading rules, collapse guard). Cut-offs in `src/onca/data/subclonal_cutoffs.json`, provisional (100 SNVs, nrpcc 10, cluster share 0.05, clonal-fraction uncertainty 0.15). Changes from the clone-test conversion: `chr` prefixes stripped on both sides before joining; SNVs with no covering segment or total copy number 0 are counted in notes; segments with no allele-specific copy number are read as one allele (major = total, minor = 0); a note when under 50% of SNVs fall in a segment. `subclonal.presence` and `subclonal.clonal_fraction` added to `validation_status.json`, both `validated: false` until S1 passes.

### Subclonal evidence wired into the analysis (Part 2; branch `clone-test`)

**Method (no number changed).** `onca analyse` takes `--mutations PATH`, `--mutation-sample NAME` and `--assay wgs|exome|panel|not_stated` (default `not_stated`). With a mutation file the run computes the subclonal evidence after QC and the type panel and saves it as `AnalysisResults.subclonal` (`None` without mutations and in older results.json; `schema_version` stays `"1"`; schema regenerated). The user's `--purity` is passed as `user_purity`, so `purity_source` records `user`. Ploidy is the single shared one (`ploidy_and_baseline`: the profile's, else the length-weighted estimate). The join notes (dropped SNVs, low overlap) are saved on the evidence and appended to `ingest_notes`. New evidence table `snvs` (chromosome, position, ref, alt, ref_count, alt_count, major_cn, minor_cn, ccf; local only, empty without mutations or a join; `onca evidence build` on an old results.json does not refill it because the mutation file is not an input there). Mutation positions are in the `snvs` table only, never in results.json or chat summaries. Fixes to the Task 3 core: the `low_snv_overlap` flag now comes from the overlap share (`join_with_overlap`), not from note text; `pyclone_version` is kept when the fit ran, including the collapse-guard refusal; `clone_test_run.py` docstring names the default environment.

### Check S1: interpretive decisions, fixed before tuning finished and before the test set

Written while the tuning sweep was paused (`scripts/validation/subclonal_s1.py`, commit 3a2caac). Seen so far: a 4-simulation pilot on the tuning set, and 87 of the 234 tuning simulations had been run (rows cached, not yet summarised). The test set has not been opened. Accepted by the controller as written.

1. **S1a truth:** "truly clonal" uses the fixed 2% rule from the truth definitions. The marks table's "≥ the share cut" wording is read as a paraphrase of it.
2. **Count sweep in tuning:** for each share option, the depth cut-off is chosen from the depth sweep first. The count sweep is then scored only on cases whose measured nrpcc is at or above that cut-off, so the marks count only "cases above the gate".
3. **Depth sweep:** reads are binomially thinned across the simulation's full table; SNVs left with no alt read are dropped (the shipped filter); then 500 SNVs are drawn. A simulation is skipped at a level if its own nrpcc is below it, or if fewer than 500 SNVs remain. A depth case sits at its nominal nrpcc level, in tuning and in the test; the measured value is also stored.
4. **Choosing a cut-off:** "the smallest grid value at which the marks are met" is read literally; values above it are not also required to pass. A mark with no cases counts as not met.
5. **Test-set marks:** these pool the joint test (one fit per simulation at full count, capped at 10,000 by the shipped seeded draw, shipped seed), the count sweep at the tuned minimum SNVs and the depth sweep at the tuned minimum nrpcc (3 draws each, PyClone-VI seed 20261209 + draw). Each component is also reported on its own.
6. **S1e:** the share of joint-test simulations that pass the whole gate, collapse guard included, and get a yes or no answer.
7. **Fit failures and minimum data:** PyClone-VI failures are left out of S1a-S1d and counted separately. The minimum-data rule counts distinct simulations among answered (not refused) cases above the gate. If minimum data is not met, the verdict is "not enough data", even if marks fail.
8. **No QC gate:** the QC-verdict gate is not applied, because simulations have no Onca QC verdict. Purity is always given.
9. **Code path:** the join is `convert.pyclone_table` (the same `_join` as `join_segments`), and the reading is the shipped `evidence.read_fit`. Each segment with subclonal copy number takes its largest-CCF row; on a tie, the first row in file order.
10. **Printed uncertainty on a pass:** the 80th-percentile clonal-fraction gap, rounded up to 0.01 (at least 0.01), and never more than 0.15.
11. **Secondary comparison (descriptive):** a seeded draw (20261209) of 100 held-out PCAWG tumours: not grey-listed, in the Dentro consensus summary, not among the 20 clone-test tumours. Same gate and fit at the tuned cut-offs, run only after the test set. Reported as agreement with the consensus (any consensus subclone below CCF 0.9, and one holding at least the share cut) and as the clonal-fraction gap, never as accuracy.

### Check S1: tuning result (tuning set only; test set not opened)

Full tuning sweep: `scripts/validation/subclonal_s1.py tune` (commit 3a2caac). All 234 tuning simulations, 7,020 cases (count sweep 3,510 fits; depth sweep 2,805 fits and 705 skipped because the simulation's own nrpcc was below the level), 0 PyClone-VI failures. Run time 44 minutes for the last 147 simulations (8 workers); the first 87 ran earlier with 16 workers, and that run was stopped by the host for low memory. Rows: `ONCA_DATA_DIR/validation/subclonal_s1/tuning_rows.tsv`, `tuning_choice.json`.

**Pre-registered rule applied: no grid point met marks S1a-S1d, for either share option.** S1 cut-offs (tuned): none. S1c (clonal fraction within ±0.15, mark ≥ 0.80) was 0.51-0.69 at every level. S1a, S1b and S1d were met almost everywhere. Because no depth level passed, no depth cut-off was applied to the count sweep.

| Share | Sweep | Level | S1a (≤ 0.10) | S1b (≥ 0.80) | S1c (≥ 0.80) | S1d (≤ 0.10) | Sims |
|---|---|---|---|---|---|---|---|
| 5% | depth | 6 | 0.000 (n 50) | 0.895 | 0.597 | 0.071 | 229 |
| 5% | depth | 8 | 0.000 (44) | 0.926 | 0.630 | 0.071 | 217 |
| 5% | depth | 10 | 0.000 (35) | 0.952 | 0.628 | 0.054 | 193 |
| 5% | depth | 12 | 0.000 (33) | 0.957 | 0.630 | 0.031 | 174 |
| 5% | depth | 15 | 0.000 (26) | 0.981 | 0.675 | 0.025 | 122 |
| 5% | count | 50 | 0.000 (51) | 0.786 | 0.512 | 0.113 | 234 |
| 5% | count | 100 | 0.000 (51) | 0.844 | 0.552 | 0.063 | 234 |
| 5% | count | 200 | 0.000 (51) | 0.900 | 0.646 | 0.056 | 234 |
| 5% | count | 300 | 0.000 (52) | 0.896 | 0.654 | 0.040 | 234 |
| 5% | count | 500 | 0.000 (54) | 0.911 | 0.691 | 0.054 | 234 |
| 2% | depth | 6 | 0.000 (50) | 0.908 | 0.597 | 0.071 | 229 |
| 2% | depth | 8 | 0.000 (44) | 0.945 | 0.629 | 0.069 | 217 |
| 2% | depth | 10 | 0.000 (35) | 0.974 | 0.624 | 0.048 | 193 |
| 2% | depth | 12 | 0.000 (33) | 0.976 | 0.629 | 0.029 | 174 |
| 2% | depth | 15 | 0.000 (26) | 0.991 | 0.675 | 0.025 | 122 |
| 2% | count | 50 | 0.000 (51) | 0.805 | 0.512 | 0.113 | 234 |
| 2% | count | 100 | 0.000 (51) | 0.854 | 0.552 | 0.063 | 234 |
| 2% | count | 200 | 0.020 (51) | 0.910 | 0.646 | 0.056 | 234 |
| 2% | count | 300 | 0.000 (52) | 0.915 | 0.653 | 0.040 | 234 |
| 2% | count | 500 | 0.000 (54) | 0.928 | 0.689 | 0.051 | 234 |

S1a n is the number of truly clonal cases (the 16 one-cluster tuning simulations plus a few with only tiny subclones, × 3 draws).

By the pre-registered rule, S1 stops here, the test set is not opened, and the result goes to Harry.

### Check S1: outcome written (left for Harry before committing)

S1 outcome: **stopped at tuning; no grid point met the marks.** Written to `subclonal_checks.json` (`results`), the results section of the checks doc, and the evidence text of both `validation_status.json` keys. Both keys stay `validated: false`. `subclonal_cutoffs.json` is unchanged: status `provisional`, 100 SNVs, nrpcc 10, share 0.05, ±0.15. There were no tuned values, so there is no "S1 failed" set. The test set was not opened. The secondary PCAWG comparison was not run, because it needs the tuned cut-offs.

### Check S2 (presence only): cut-offs before the test set

Check S2 was approved by Harry on 2026-12-09 (`s2.approval_commit` be3d803). The script is `scripts/validation/subclonal_s2.py` (commit 601afe1). It imports S1's code; the reading rules stay `evidence.read_fit`. `tune` read the cached S1 tuning rows as they are (`ONCA_DATA_DIR/validation/subclonal_s1/tuning_rows.tsv`: 234 simulations, the same set as the split's tuning set; no new fit). It applied S1's rule with S1c removed. **The test set has not been opened**: there is no S2 or S1 test row, fit or marker.

**S2 cut-offs (tuned): min_snvs 100, min_nrpcc 6, cluster_share 0.05**

How the rule picked them:

- **Depth.** Every depth level met S2a (point), S2b and S2d for both share options, so the minimum nrpcc is 6 for both.
- **Count.** The count sweep was scored on cases with nrpcc ≥ 6. At 50 SNVs it failed S2d for both shares (0.112). At 100 SNVs it met all three marks for both shares: 5% gave S2a 0.000 (n 48), S2b 0.861 and S2d 0.063; 2% gave 0.000, 0.872 and 0.063.
- **Share.** Both shares give 100 SNVs, so the tie goes to 5%.

The full table is in `ONCA_DATA_DIR/validation/subclonal_s2/tuning_choice.json`.

Interpretive decisions, fixed now, before the test set:

1. **Inherited from S1.** S1's decisions 1-9 (2026-12-09, above) apply unchanged, together with decision 11 (the secondary comparison) at the S2 cut-offs. S1 decision 10 (the printed uncertainty) does not apply: under S2 the ±0.15 stays.
2. **Tuning.** Only the S2a point mark is used (≤ 0.10); the Wilson bound is not applied. Under S1 decision 4, a level meets the marks by itself, and the levels above it are not also required to.
3. **S2a Wilson bound.** It is the 95% Wilson score upper bound (z = 1.96) on k/n, counted over joint-test fits that meet all of these:
   - the simulation is truly clonal (the 2% rule);
   - the fit is above the gate (SNVs ≥ 100, nrpcc ≥ 6);
   - the collapse guard answered it rather than refusing it.

   There is one fit per simulation, so n counts distinct simulations. k is the number of those fits that say "yes". S2a passes only if the pooled point is ≤ 0.10 **and** the upper bound is ≤ 0.20.
4. **The other marks.** S2b, S2d, S2e, minimum data and the verdict are scored as in S1, on the same pooled cases (joint test, plus the count sweep at 100 SNVs and the depth sweep at nrpcc 6, 3 draws each). Each part is also reported on its own.
5. **Clonal fraction.** The signed gap (fit minus truth) is reported descriptively, without a mark.
6. **Pilot timing.** The pilot timed the test plan on the first tuning simulations (`pilot`, set `pilot_tuning`, under `subclonal_s2/`). It never touches the test set, and its rows are not scored.
7. **Bugs.** If a bug is found after the test run, the test set is not run again. The bug is reported to Harry.

### Check S2: test-set result (left for Harry before committing)

The test set was run once with `scripts/validation/subclonal_s2.py test` at the committed cut-offs (100 SNVs, nrpcc 6, share 5%; commit 303d9a3). It took 17 minutes on 8 workers. A pilot of the same plan on 8 tuning simulations had taken 39 s. Scope: 245 test simulations, 1,622 cases above the gate, 0 fit failures, 39 sweep cases skipped. Nothing was changed after the results were seen.

**S2 verdict: PASS.**

| Mark | Result | Bound |
|---|---|---|
| S2a | 0.000 (n 210 cases); joint test 0 of 30 simulations, Wilson upper 0.114 | ≤ 0.10; upper bound ≤ 0.20 |
| S2b | 0.906 (n 1,336) | ≥ 0.80 |
| S2d | 0.041 (n 1,622) | ≤ 0.10 |
| S2e | 0.910 (n 245) | ≥ 0.50 |

Minimum data: 30 truly clonal and 202 clear-subclone simulations (needed 25 and 60).

Descriptive only (no mark):

- **Clonal fraction:** signed gap, fit minus truth, mean +0.12 and median +0.08.
- **Secondary PCAWG comparison:** 100 held-out tumours at the S2 cut-offs, 83 answered. Agreement with the Dentro consensus was 0.75 against any consensus subclone and 0.89 against a subclone holding at least 5% of SNVs. This is agreement, not accuracy.

Written, uncommitted, for Harry:

- `subclonal_checks.json`: `s2_results`;
- the checks doc: "S2 results";
- `validation_status.json`: `subclonal.presence` set to validated; `subclonal.clonal_fraction` stays not validated;
- `subclonal_cutoffs.json`: status `S2`; 100 SNVs, nrpcc 6, share 0.05, ±0.15 (still provisional).

Display (commit 601afe1, whatever S2 shows): the clonal-fraction line is followed by "It tends to read high: in checks on simulated tumours it was about 0.1 above the true value on average." and the S1 credit line. This applies to the report, the browser analysis and comparison pages, the CLI and the comparison summary; the chat gets no sentence. Separate flags (commit ed8183a): `SubclonalEvidence.validated` stays the presence flag, and a new `clonal_fraction_validated` (default False; old results load with False) follows `subclonal.clonal_fraction`. The clonal-fraction line in the report, browser and comparison adds "(not validated)" whenever its status differs from presence, and the chat value `subclonal:clonal_fraction` uses the new flag, so the clonal fraction never reads validated while presence is.

## 2026-12-09 — Part 2 Task 9: real-tumour check of `onca analyse --mutations` (branch `clone-test`)

Description only; no accuracy claim, and Onca reports no clone count. This checks that the shipped CLI runs end to end on real PCAWG input and prints what the cut-offs say.

**Tumours.** Seeded draw (numpy `default_rng(20261209)`, two names, from the sorted list of cohort tumours that are not grey-listed and are in neither the 20 clone-test tumours nor the 100 held-out tumours of the S1/S2 secondary comparison; 1,662 eligible). Segments from the PCAWG cohort files, SNVs from `pcawg_snvs.parquet` written to a MAF (`~/onca-data/scratch/task9`), purity from the cohort table, `--build hg19`. Command: `onca analyse <segments> --build hg19 --cancer-type <TCGA code> --purity <p> --mutations <maf> --assay <wgs|exome> --out <dir>`.

- A: `046d7386-95c8-4501-9e55-c85bec272a7a` (pancreatic adenocarcinoma, run as PAAD, purity 0.46).
- B: `db9ce6c6-529c-4da6-92c4-f4f3fc3fe109` (B-cell lymphoma, run as DLBC, purity 0.30).
- Exome-like inputs: a seeded draw (seed 20261209) of 150 SNVs from each tumour's MAF, run with `--assay exome`.

| Tumour | Assay | SNVs used | nrpcc | Answer | Clonal fraction | Validated badge | Flags / notes |
|---|---|---|---|---|---|---|---|
| A | wgs | 3,536 | 16.5 | no | 0.97 (clonal fraction not validated; "tends to read high" line shown) | presence validated | none; 21 SNVs dropped (outside segments or total copy number 0). The fit had a small cluster at CCF 0.36 holding 3% of SNVs, under the 5% share, so the answer is no |
| B | wgs | 3,041 | 5.4 | not enough data | none | presence validated | read depth below the nrpcc 6 cut-off; no fit run; 30 SNVs dropped |
| A, 150 SNVs | exome | 134 | 16.5 | no | 0.97 (not validated) | not validated | `input_outside_validation`; 134 after drops |
| B, 150 SNVs | exome | 140 | 5.4 | not enough data | none | not validated | `input_outside_validation`; same depth refusal |

All four runs exited 0. B did not reach a fit because its depth is below the cut-off, so the exome flag was also checked on A, which did.

Checks after these edits: `pixi run lint` clean (364 files formatted), `pixi run check-files` clean, `pixi run test` 2,478 passed, 1 skipped, 62 deselected (10 min 12 s).

## 2026-12-10 — Part 2 final review fixes: subclonal display (branch `clone-test`)

No method, number, check, cut-off or validation data changed. Display and saving only:

- **Clonal fraction shown without its ± while not validated.** The spread `(±0.15)` appears only once `subclonal.clonal_fraction` is validated; until then the fraction shows alone (e.g. `Approximate clonal fraction: 0.62 (not validated)` where it is labelled), on the report, browser, CLI, comparison and chat value. The reads-high note and credit line are kept. The CLI line now labels the fraction `(not validated)`.
- **Chat re-analysis line.** A chat re-run has no mutation file, so it does not recompute subclonal evidence. When the original analysis had one, the saved re-run keeps `mutations_given: true` with no evidence and shows `Subclonal evidence: not recomputed in this re-analysis. Run a new analysis with the mutation file to see it.` (no new field; `results.schema.json` regenerated for the field description). With no mutation file originally, the "add a mutation file" line stays.
- **Comparison chat leaves out subclonal evidence.** Its summaries no longer carry the subclonal block or values (its grounding already drops every (sub)clonal claim). The single-analysis chat is unchanged.
- **Glossary `nrpcc` corrected:** reads per copy of a chromosome in the tumour cells, adjusted for purity and ploidy.
- Also: no badge on comparison refusals and their reason lines shown in the browser table; "Status" renamed "Status (presence)"; the report no longer repeats "Subclonal evidence" as heading and first line when there is no evidence; mutation-reader notes are saved with the analysis notes in the browser and CLI.
- **Depth minimum raised to 10 by choice.** `min_nrpcc` in the shipped cut-offs was raised from S2's tuned 6 to 10 by Harry on 2026-12-10 as a deliberate, more cautious choice (S2 supported 6; evidence for nrpcc 6-10 is simulated read thinning only). Validation results and `validation_status.json` unchanged.
- **CLI line only with mutations.** `onca analyse` prints the subclonal line only when a mutation file was given; report, browser and other surfaces unchanged.

## 2026-12-10 — Mutation file must match the segments' genome build

Gap found while preparing a demo: the mutation reader never checked the genome build, so GRCh38 SNVs (e.g. GDC MAFs) given with hg19 segments (e.g. TCGA ASCAT) would land in the wrong copy-number segments and give a wrong subclonal answer without warning. Now `read_mutations` takes the segments' build (required) and:

- **MAF:** reads the `NCBI_Build` column (`GRCh37`/`37`/`hg19`, `GRCh38`/`38`/`hg38`). A different build, more than one build, or an unrecognised build is refused with a plain input error.
- **VCF:** reads `##contig` lengths (exact: matched against the known chromosome lengths of each build); if there are none, looks for a build name in the `##reference` line (`GRCh37`, `hg19`, `b37`, `hs37d5`, `human_g1k_v37`, `GRCh38`, `hg38`, `hs38`, `hs38DH`, `assembly38`). A different build is refused.
- **No build stated:** the analysis goes ahead with the note "The mutation file does not state its genome build; Onca assumed <build>, the build given for the segments." (saved with the analysis notes and shown in the report).

Applies in both the CLI (`onca analyse --mutations`) and the browser upload. No method, number, check or cut-off changed. Checks: `pixi run lint` clean; `pixi run test` 2,512 passed, 1 skipped, 62 deselected; typecheck shows the 3 errors already on main (`type_panel_compute.py:121`, `figures/charts.py:1070, 1176`), none new.

## 2026-12-10 — Worked subclonal example (reproducible); two figure display fixes

**Worked example.** `scripts/validation/subclonal_example.py` builds the inputs for one PCAWG tumour: it writes the tumour's SNVs from `pcawg_snvs.parquet` to a MAF stating `NCBI_Build GRCh37` (matching the hg19 PCAWG consensus segments), takes the purity from the cohort table and prints the `onca analyse` command. Demo tumour: `eb1792ee-6946-4e0d-bdd1-c924328dba5d` (PCAWG Liver-HCC, compared with TCGA LIHC, purity 0.813), chosen from the S2 secondary rows as a "yes" tumour with a clear TCGA type match, nrpcc ≥ 10 and clonal fraction 0.4–0.85; it was in that comparison, so it is a demonstration, not a fresh test. Result: subclonal evidence **yes**, approximate clonal fraction 0.78 (not validated), from 3,705 SNVs, nrpcc 17 (313 non-autosomal and 14 outside-segment SNVs dropped). **Reproducibility:** a second run and a run rebuilt from scratch with the script gave an identical subclonal block and an identical per-SNV CCF table (PyClone-VI runs with a fixed seed); across the whole results.json only two tool run-time fields differed. Pancreatic neuroendocrine tumours were skipped for the demo because they have no TCGA type to compare with.

**Figure fixes (display only; no method or number changed).**
- Figures that cannot be drawn (e.g. figure 5 and 6, "Evolution path not available: no doubling detected.") now place their message at the left edge. Before, the text sat at mid-width (600 px of 1,200), outside a narrower browser panel, so the figure looked as if it had not loaded.
- Figure 5 evidence table: the Note column moved from x = 350 to 420 px, so the longest Status text ("ambiguous; not validated") no longer runs into the Note text. A test checks every column fits its longest possible text.

**Why no evolution path for the liver example.** The evolution path times events against whole-genome doubling (before or after it). This tumour has no doubling (major allele ≥ 2 copies over 9% of the genome, threshold 50%), so there is no reference point and figures 5 and 6 say so; this is by design.

Checks: `pixi run lint` clean; `pixi run check-files` clean; `pixi run test` 2,516 passed, 1 skipped, 62 deselected; typecheck shows the 3 errors already on main, none new.

## 2026-12-10 — Report review fixes (display only)

From Harry's review of the PCAWG liver example report. No method, number, check, cut-off or validation data changed.

- **Report order.** The report now opens with Summary, then Input quality, Genome state (with the subclonal block and the evolution path after it), Comparison with the reference cohort (with the TCGA type panel), Caveats, then a new **Validation checks** section. Before, Input quality and the evolution path came ahead of the Summary.
- **Caveats split and trimmed.** "Known-biology checks: n of n passed" lines move from Caveats to Validation checks. Caveat lines the report already shows elsewhere (quality verdict and checks, evolution section lines, research line) are left out, and a caveat that several tools share word for word is shown once.
- **No repeated "(not validated)".** The end label is no longer added when the statement already says "not validated" (or "exploratory") in its own words; before, the liver report had lines like "the deletion call is not validated (not validated)".
- **TCGA type panel.** Only the three strongest CIN signatures are listed; the rest are summarised as "N other CIN signatures: weaker activity, shown in figure 8 and results.json". When the tumour is not doubled, the departures line now gives the reason: "not available (no doubling detected; departures are measured against the doubled path)".
- Two older tests that fixed the old section order (`test_qc_display.py`, `evolution/test_display.py`) were updated to the new order.

Re-run on the liver example (37 statements, 0 removed) and the doubled breast demo `TCGA-3C-AAAU-demo` (38 statements, 1 removed); both read correctly, and the demo's evolution section and caveats are intact. Still open, for the report-structure stage: tool-level caveats repeat the model's own caveats in different words; a statement that mixes validated and unvalidated values still labels each unvalidated value inline (the demo's TP53/RB1/ESR1 line has three labels); "Evolution path: Evolution path not available" repeats its heading; and the evolution line's "0 before-doubling, 0 after-doubling events counted" (validated events only) reads as contradicting the table below it.

Checks: `pixi run lint` clean (366 files formatted); `pixi run check-files` clean; `pixi run test` 2,521 passed, 1 skipped, 62 deselected.

## 2026-12-10 — Traceable report (display and report contract only)

No method, number, check, cut-off or validation data changed. Slots, the no-digits rule, the policy filter (`POLICY`), pseudonymisation and the egress audit are unchanged.

- **New structure.** The report is now Summary (model, at most 5 lines), Bottom line: what the evidence suggests about direction (model, at most 4 lines), Calls that depend on assumptions, Findings by genome location, Evolution path, Comparison with TCGA <type> ("Comparison with the reference cohort" when no type is given), Input quality, Limits of this analysis, Validation checks, Methods. Onca builds every finding entry from the evidence bundle, grouped by genome location, so the findings are deterministic. The model writes only Summary and direction, and gets the finding list through the existing outbound index (`build_index(bundle)`, as the chat does; no new egress fields). Each line shows its linked findings and figure references (e.g. "Figure 3 (regions)"); the browser turns these into links to the figure on the analysis page (`/analysis/{name}#figures-figN`). A folded HTML report is shown in the browser. An empty assumptions block reads "No call changed under the sensitivity checks."
- **Ruleset 6, `no link to a finding`.** A model claim that cites no linkable finding (only glossary or `r` references) is removed with this reason and counted in the removed total; it is never silently dropped.
- **`ARM_SCALE_SHARE = 0.9`** (`findings_display.py`). A display flag for choosing arm-scale wording in finding entries. No method change.
- **Closing line.** The fixed line under the direction section is "This is evidence from one sample, not a forecast. Research use only." The first wording ("not a prediction of outcome") tripped Onca's own policy filter, so it was changed while planning; the policy was not loosened.
- **Rebuild-or-refuse.** `onca report` and the browser need the evidence bundle. If the stored bundle is missing, from a different analysis or damaged, Onca rebuilds it from the original segments file (`onca report --input <segments>`; the browser uses the input it stored). Without an input, or if the rebuild fails, it exits with a message naming `--input`, writes no files and makes no model call (`results.json` stores only the input's hash, so it cannot be rebuilt otherwise).
- **Eval.** `tests/agent_eval` cases build bundles with `run_analysis_with_evidence`; `reground` takes the bundle as a fourth argument and `ReportAgent.generate` needs the bundle. New structure checks: every kept claim has at least one link, direction at most 4 lines, summary at most 5, closing line present. The policy, digit-provenance and leak checks are unchanged.

**Checks.** Free eval checks (`tests/agent_eval/test_checks.py`): 28 passed. `pixi run test` 2,575 passed, 1 skipped, 62 deselected; `pixi run lint` and `pixi run check-files` clean. The paid report eval (about US$7.50) was not run this time, by Harry's choice, so the new structure checks have not yet been exercised against live model output. The two real reports (`PCAWG-liver-eb1792ee-subclonal`, doubled breast demo `TCGA-3C-AAAU-demo`) were generated with `onca report --input`. In both, every Summary and direction line carries at least one finding link; Summary has 5 lines and direction 3 in each; the closing line is present; the findings sections are populated. The phrase "(a rough estimate, accuracy unchecked)" appears once (liver, the subclonal clonal fraction, in the findings entry) and not in the breast demo (no subclonal block). The offline render (`scripts/render_report_offline.py`) re-grounds an old pre-link report, so it removes every claim with "no link to a finding", as intended; it checks structure only.

### Final-review fixes (display and wording only)

No method, number, cut-off or check changed; `round(ploidy)` for the baseline is kept as the method uses it.

- **Assumptions block worded from the sensitivity rows.** Each line now says what a call becomes at the tested points, read from `evidence/sensitivity.csv`: a region that only splits is no longer reported as "no longer called" (liver: "1 amplification region (chr6) splits into 2 smaller regions (chr6:36,789,153-37,431,033; chr6:47,035,359-47,715,115) if ploidy is raised by 0.10 or 0.20 …; the 21 amplified genes on 6p become gains there", on its own line apart from the 4 regions that are lost); arms name old and new call ("17p (not called) becomes a loss at arm altered-fraction cutoff 75%"); scores name old and new value ("Aneuploidy score 9 becomes 10 at …"); panel gene calls are counted by old and new call. Parameter keys are shown in words, and the baseline-copy-number clause sits inside the ploidy part's brackets. The entry's ⚠ line says "splits into 2 smaller regions" or "no longer called" for regions.
- **Gene trace.** Each named gene lists only the segments that overlap it (DUSP22: seg00052, not the region's 12 segments), its lowest and mean copy number labelled ("lowest 0.00 / mean 0.10"), the cutoff of its call, and the call in words; the HTML table gains Cutoff and Call columns. A region entry names only genes at its own call; others are listed as "also overlaps: GAB2 (gain, partly covered by the region)".
- **Subclonal entry.** "approximate clonal fraction 0.78 (not validated)", status "presence validated; clonal fraction not validated" (S2 validated presence only).
- **Links.** Region titles carry the chromosome ("chr6 amplified region"); a gene citation links to the region entry holding it ("IRF4, DEK (chr6 amplified region), Fig 3"); other findings without an entry use their bundle title; no raw id is shown. In the HTML, model-line labels and assumption lines link to their entries. The closing "(rests on unvalidated calls: …)" names each tool once.
- **Departures value** sent to the model is bracket-free ("0, counting validated events only"); the panel line keeps its bracketed basis. Seen only after the next paid report: the re-rendered reports keep the stored model text.
- **Small fixes.** Pluralised gene counts; header reads "Input quality: passes (table under Input quality)."; `scripts/render_report_offline.py --report-json` re-renders a current report.json with its model lines kept.

**Still open.**
- The paid report eval has not been run, so the structure checks are unexercised on live output. `tests/agent_eval/test_checks.py` lacks failing cases for every_claim_linked, direction_at_most_4 and closing_present, and an empty summary passes vacuously; fix both before the eval is run.
- Ploidy-fragility method question for Harry: the liver calls flip only through the +0.00007 offset in the tested ploidy; a copy number of 4 is exactly 2 × 2 on the amplification cutoff; the borderline window (0.1 copies) is narrower than the 0.2-copy ploidy step.
- report.md is roughly twice as long as before (the Detail lines; the HTML folds them). Harry can ask for the markdown to fold or trim them.

## 2026-12-11 — Report truthfulness (evidence bundle schema 2; display only)

Follow-up to Claude Science's 2026-12-10 read of the traceable liver report: the report was accurate about what it
showed but left things out or hid them. Spec `docs/superpowers/specs/2026-12-11-onca-report-truthfulness-design.md`,
plan `docs/superpowers/plans/2026-12-11-onca-report-truthfulness.md`. No call, cutoff or validation result changed.
New facts live in the evidence bundle; the report only renders them.

- **Evidence bundle schema 2.** A schema-1 bundle counts as outdated and is rebuilt from its input, or refused.
  Additions:
  - segments: `above_ploidy`;
  - genes: `arm`, `arm_call`, `shown_in`, `state_share`, `other_cn`;
  - regions: `arms`, `arm_calls`, `base_cn`, `peaks`.
- **Three-part status** on each finding. *Method* is validated, not validated or not applicable, with a reason.
  *Biology checks* gives N of M passed and names any that failed. *Input* is supplied or computed. Supplied purity
  and supplied ploidy show "supplied by you". The old `validated` flag is unchanged.
- **Flip points.** For each finding, the nearest ploidy above and below that changes its call. They are found from
  the rule's breakpoints (baseline x.5 edges, amplification at min_cn/factor) and confirmed by re-running the tool
  with the segments held fixed. The search range is 1.0–8.0. Each finding also gets a baseline range: round(ploidy),
  half to even, which gives 1.50–2.50 at baseline 2. A ploidy test is *not informative* when the baseline stays the
  same and the call holds. The report shows one line for findings whose ploidy tests are all not informative. The
  limits section says ploidy tests move the ploidy with the segments held fixed; they do not re-fit the profile.
- **Placement.**
  - Genes sit on their arm. Each changed gene is shown in exactly one place: its region, else its arm, else a
    per-chromosome "other changed genes" line (8 names visible; the rest in Detail).
  - Regions carry their arms and arm calls (e.g. "chr6 (6q) amplified region … on 6q, which is called loss"), a
    base copy level, and peaks at least 1 copy above the base.
  - Partial genes show their share.
- **Coverage checks.** A changed panel gene missing from the bundle fails the build. One missing from the report
  fails the render.

**Validation.**
- Hard tests, hand-computed. Full suite on `fa4fed9`: 2666 passed, 1 skipped; lint clean.
- Real-data expectations were written and committed before any re-render
  (`docs/validation/report-truthfulness-expectations.md`): 9 for liver eb1792ee, and 6 for the demo, written after
  its rebuild and before its render. Both bundles were rebuilt at schema 2. The stored report.json files no longer
  matched the evidence, so both reports were rendered in summary-only mode, with the model's summary lines dropped.
- First render: 13 of 15 passed. L5 (IRF2's partial share missing inside its region entry) and L8 (the
  not-informative line never appeared, because arm cutoff tests counted against it) failed. Both were fixed in
  `00355a8`. On the second render, all 15 pass.

**Claude Science read and fixes.** Claude Science read both re-rendered reports with their evidence and raised
12 points. Each was checked against the files. Eight were confirmed and fixed (`bff7a43..739459b`):
- the odd-baseline range now reads as exclusive;
- "at 2.50 or below" where the call changes at 2.50;
- partial not-informative points are named;
- no gene is shown twice, and the render check now fails on a duplicate;
- arm entries show gene copy levels (13q: RB1 and four others at 1.00);
- borderline labels on arms with no gain/loss call;
- partial shares in the no-change list;
- the "Not validated" limits follow the per-state method, and the validation list is labelled as checks on the method.

The final whole-branch review found three Important wording issues, fixed in `76f5d11`:
- a low-coverage arm no longer reads "between cutoffs";
- "which is called not called" is gone;
- partial shares follow the small-share rule.

All 15 expectations still pass. The full suite passed on `bf3dfbe`: 2694 passed, 1 skipped; lint clean. Merged to
main and pushed (`a7a9555`).

**Still open (for Harry).**
- The subclonal finding is not in the evidence bundle: `onca evidence build` takes no mutations file, so `snvs.csv`
  is empty. This predates this work.
- No fragility flag sits beside the amplification entries or the TCGA amplification percentile; the liver's 4-copy
  amplifications vanish at ploidy 2.0001.
- The evolution section's "0 departures" is true by construction (0 validated events). "Lacks 1q/8q gain" is not
  cross-referenced to the demo's ploidy fragility.
- Figure labels still use the old status word (a supplied ploidy reads "validated" in the Figure 1 header).
- Tiny segments (29–526 bp) are compared against the smoother SNP6 reference. CX9 and CX5 tie at the displayed
  precision.
- Parked minor wording issues:
  - a double bracket on a borderline not-called arm under a region;
  - a covered fraction of 0.496 shows "only 50% covered";
  - shares from 0.0001 to 0.01 show "<1%";
  - shares and the "inclusive or below" wording share keying.
- A paid re-run would restore the model's summary lines against the schema-2 evidence.

## 2026-12-24 — Whole-project code review and fixes (branch `review-fixes`; not merged or pushed)

Fifteen agents reviewed the whole project at `8a7d449`; ten fixers then worked on separate branches, each with a
failing test first. Every branch was read before it was combined. No cut-off, formula or default was changed. One
validation status was changed, by Harry (below). Questions about method or validation are listed at the end for Harry.

**Gain timing is no longer marked validated (decision: Harry, 2026-12-24).** The recorded checks do not support it: of
987 gains, 398 were supported, 578 unclear and 11 disagreed; only 2 of 864 deliberately wrong labels were
contradicted, so the check could hardly fail; agreement with GRITIC was 67% of 348 (kappa 0.33). The recorded results
stand as they were; `docs/validation/evolution-checks.md` carries a dated correction. Analyses saved earlier keep the
old label until they are re-run.

**Input and privacy.** An unknown cancer type is no longer swapped for a similar TCGA code in the type comparison (RCC
had been compared with ACC, PANCAN with PAAD); only an exact code is used, and anything else gets the pan-cancer
percentiles. Saved analyses with a swapped comparison no longer show it and should be re-run. The browser form no
longer preselects GRCh38 and ACC. A typed cancer type that is not a TCGA code is never sent to the model. Chat
questions are screened for the sample name as people type it and, in the browser, for uploaded file names and the
mutation sample. No method, cut-off or validation result changed.

**Reading input files.** Subclonal evidence no longer treats segments without major/minor copy number as LOH: those
SNVs are dropped and counted, and the test answers "not enough data" when alleles are known for under 80% of the
covered autosomal genome. Before this, a clonal tumour given with total copy number only could be answered "yes" and
shown as validated (reviewer's simulation: 2 of 6; after the fix 0 of 6, all "not enough data"). Checks S1 and S2 used
allele-specific input and are unaffected. MAF files may start with comment lines, and their FILTER column is applied
as for a VCF, with a count. A minor copy number above the major is ordered, with a note. A supplied ploidy is stored
unrounded, so re-runs and evidence rebuilds use the same value. Notes from reading the files now appear in the report.
Re-using an output folder moves the earlier report and figures into an `earlier-<time>` subfolder. No cut-off, formula
or validation result was changed.

**Coverage, input quality and CIN hand-over.** Sparse input no longer reads as a quiet genome: aneuploidy is skipped
when no arm has segments over half its length, wGII and LOH use the existing low-coverage flag (below 80% of the
autosomes) and state their coverage, and the gene summary says how many panel genes are covered. The input-quality
line names every check that did not run. CIN signatures: R receives neutral sample ids; a tumour left quiet by
smoothing is skipped, not failed; input with more than 10% of altered segments at whole numbers (0 and 2 ignored) is
outside validation and CX7/CX14 are withheld (0 of the 6,335 validation tumours affected). Reference downloads and
builds are replaced only when complete, and the manifest records missing cases, --limit and --skip-cin. On 200+ TCGA
tumours all values, calls, flags and percentiles were unchanged.

**Evidence bundle.** A rebuild now keeps the per-mutation table (`snvs.csv`) when it belongs to the same results.json,
and refuses rather than delete rows it cannot match; before, it emptied the table silently. Two writers to one folder
no longer mix files. A rebuild stops if results.json changes meanwhile. The manifest records a SHA-256 for each table
and for findings.json, so edited files are refused; older bundles still read. The gain/neutral to amplification flip
point was missing when the cutoff rounded up at the tenth decimal; it is now found, and flip points found before are
unchanged. A borderline margin of 0 is recorded as "not checked", not "holds". The LOH and homozygous-deletion
pointers say "autosomal segments". Open for Harry: the centromere split of touching segments (entry of 2026-10-22),
and a mutations input for `onca evidence build`.

**Evolution path.** Evolution path wording and "lacks" list (EVO-2, 3, 5, 7): an arm that could not be called, or that
is called gained but read as LOH, is no longer listed as an event the tumour lacks (in 150 real doubled TCGA tumours,
229 of 750 listed events before, 0 after). The common-gains line now names gains present with other or unclear timing,
and arms not assessed. Because gain timing is not validated, no arm event counts: the report, page, command line and
chat summary now say the tumour is compared with, but not placed on, its type's path, and that departures are not
counted, instead of showing 0. No call, label, cut-off or recorded validation result changed. Check 3's predictions
would differ if it were re-run.

**Comparisons.** Comparisons no longer say a tumour lacks something that was not measured there. Regions the other
tumour did not measure are "not assessed"; "Gained since" became "Validated timed events in B and not in A", with
unassessed events listed apart; every surface shows each call's validation status; and notes say when values were not
measured alike, when amplification cutoffs differ, when two labels share one input, and that copy-neutral LOH is not
compared by arm or gene. Region matching settles one-to-one matches before pooling. No cut-off, call or validation
result changed; in the 12 real GDC pairs none of 8,551 verdicts changed.

**Figures.** Figures (FIG-1 to FIG-14, REF-4, TST-05, TST-06, TST-10, UI-06): figure 7 marked gained arms as
copy-neutral LOH and drew bars for arms with almost no data; it now uses the same arm-LOH rule as figure 6 and the arm
tool's coverage minimum, and marks uncalled arms "n/a". Figure 1 no longer shades X or Y as LOH, shows the true value
of capped segments, and marks amplified or deep-deleted segments too short to see. Figures no longer say that no
regions were called when regions lie on chromosomes that are not drawn. Figure 5 carries the quality notes and says
its bars are events the tumour lacks; figure 6 says the cancer type's gain timing is not validated; figure 8 has no
gridlines, which looked like tumours. A doubled tumour with no departures count now says why. Exporting figures no
longer blocks the local server. No call, cut-off or recorded validation result changed; figure 7's bars are not the
validated arm calls.

**Report and grounding.** Report and grounding fixes. Findings: uncalled arms show the change that left them uncalled;
a whole-arm region names any focal peak inside it; chromosomes without data are no longer called quiet; skipped tools
stand in place with their reason; values resting on little of the genome say so. Grounding rules version 7: more
paraphrases of prognosis and treatment are removed, true gene and chromosome wording is kept, and plain statements
that contradict the calls, or put a value beside another item's name, are removed. The rules do not catch every wrong
statement, and Methods now says so. On 4,027 past model claims the new rules changed no verdict. The report keeps to
five summary and four direction lines, and is checked for completeness before anything is sent. No analysis result,
cutoff or validation status changed.

**Chat.** A chat re-run on some chromosomes now keeps the whole tumour's ploidy and baseline; before, a wholly gained
or lost chromosome became its own baseline and read as neutral. WGD is not re-run on a subset, and X alone is refused.
Preview applies from the next request whenever it is ticked. The comparison re-run card lists what changed. Requests
now follow the API's history rules: the model's turns go back unchanged, the tools stay the same for a whole chat, and
a declined, cut-off or unreadable turn leaves the history (one retry for the last two). Failed questions show their
tokens and saved re-runs, failed re-runs are shown, and the page says when Onca cannot be reached. The live-eval
checks now fail when there is no answer; stored results are unchanged and no live run was made. Open: whether number
words count as a rule breach in the depth eval.

**Browser page.** Local app fixes. Attaching a segments file no longer deletes the stored mutation file. A saved
analysis is no longer reported as failed when the copy of its inputs fails. Results opened from a file are marked, and
the page says their text goes to the model as written. Upload limits apply before a file is stored or unpacked (1 GB
unpacked for gzip). New tumour-data folders are private to the user. The audit page states retries and the model that
answered. Uploads left by a crash are cleared at the next start, and the browser opens only once Onca is listening. In
the TCGA panel, a doubling call made with custom settings is no longer set beside the TCGA share, and signature
percentiles name their group as the tumours with enough copy-number events. No method, cut-off or default changed.

**Checks, tests and documents.** The GitHub checks no longer hide each other: file check, lint, types, tests and the R
job each run and report. The R install failed with HTTP 401 because the `remotes` package falls back to a built-in
token in CI; it now gets the run's own read-only token (to be proven at the next push). New tests catch eight
deliberate errors that none caught before. Resumed timing runs record their inputs and re-run a tumour whose inputs
changed; older results are kept and named. Corrected with dated notes: 6, not 24, doubled PCAWG tumours were excluded;
one relapse pair's recurrence was in the cohort; the shipped subclonal depth minimum is nrpcc 10, tested at 6. The WGD
text now says a major copy number of 1.5 or more counts and that only whole-number input was validated.

**Review of the combined changes.** Three fresh reviewers and a real-browser check (made-up tumours, no model reached)
found problems that the separate branches had not shown. The new "contradicts the analysis" rule removed many true
sentences ("CCND1 on 11q is gained", or a call that holds only in a re-run). It now compares a statement with the
calls of every tumour and re-run and judges only a few plain forms: 70 true test sentences all stay and 22 false ones
all go. It catches slips, not every error. Ordinary questions are no longer blocked for looking like a TCGA barcode or
a very short or common file name; the full name of an uploaded file is still blocked. Two samples of one file are no
longer called the same input. A doubled tumour in which no arm could be called says so instead of showing 0
departures. Going back to the form keeps the chosen sample. The chat says when it may not know every file name to
screen for. `onca analyse` moves only reports Onca wrote, and `onca report` refuses to overwrite one it did not write.

**Still open (for Harry).** The CIN 20-event minimum and the arm-length denominator; which results stay marked
validated, and their caveats; percentiles at very low coverage; the gain-timing note; what "events this tumour lacks"
may list; whether text from an imported analysis goes to the model; licences; one paid live check of chat and report;
the GitHub checks, which only a push can prove.

**Decisions taken by Harry (2026-12-24, after the merge e7015e0).** They settle five of the open points above.
- Gain-timing note: "Gain timing is not validated: it assumes the simplest order of events, and another order may be
  the true one."
- Events this tumour lacks: only events clearly timed after doubling in the cancer type are listed (95% lower bound
  above one half, the rule departures already used). Check 3 was run before this limit and was not repeated; the list
  stays exploratory.
- TCGA percentiles are not given when a tool flags low coverage (under 80% of the autosomal genome, or of its
  allele-specific part for LOH), nor for the aneuploidy score when under 30 arms could be called. Values are still
  shown. No new cut-off was added.
- Subclonal results are not validated when under half of the SNVs fall inside the segments, and the model is given
  that caution.
- Imported analyses: their written text (every string of more than three words in results.json and its evidence, whole
  or by sentence) is taken out of each request. Numbers, calls and short labels are still sent.
Analyses saved earlier keep their saved labels, lists and percentiles until they are re-run. Still open: the CIN
20-event minimum, the arm-length denominator, licences, and one paid live check of chat and report.

**GitHub checks.** The first push (e7015e0) passed the R job, lint, types and file checks, and failed 2 of 3,482
tests: one counted findings that need the R package, one needed an API key to be set. Both were faults in the tests,
not in Onca. They now give the same result with or without either.

**CIN signatures: are the 604 refused tumours stable? (2026-12-24)** Script `scripts/validation/cin_stability.py`,
with the rule written before any result was seen: ten disturbed copies per tumour, and a tumour is stable when its
signatures barely move. Stable: 80.5% of the 604 refused, against 98.3% of 300 tumours with 20-39 events and 98.7% of
300 with 40 or more. The allowed gap was 5 points, so **the refused group did not pass**. By Onca events: 0-4 56%
(n=25), 5-9 81% (93), 10-14 87% (187), 15-19 78% (299).

**Why (looked at afterwards, so not a pre-set result).** 117 of the 118 unstable refused tumours had at least one copy
that the package itself excluded for too few events; where it gave an answer, the strongest signature was the same in
99.9% of copies. What matters is the package's own count, not Onca's: stable in 25% of refused tumours with 20-21
package events (n=117), 78% with 22-24 (111), 97% with 25-29 (136) and 99.6% with 30 or more (240). The test
does not show that a signature is biologically right.

**CIN events are now counted as the package counts them (agreed with Harry, 2026-12-24).** Copy number strictly between
1.9 and 2.1 is taken as 2, equal neighbours are merged, and every other segment on chromosomes 1-22 and X is one event.
The minimum stays 20, as published. Before, Onca counted segments at least 0.5 copies from 2, without merging. A tumour
with 20-24 events gets its signatures with a caution that they may not be stable; the limit of 25 was chosen after
seeing the results above. Checks: the count and the package's own decision agree on all 6,335 TCGA tumours (none now
refused, 604 before; 264 carry the caution, 228 of them from the 604) and on all 12,040 disturbed copies (563 excluded
by both). The TCGA reference does not change: its copy numbers are whole, so the new count can never be higher than the
old one, and the package already left out the tumours that fall under 20. CIN tool version 1.1.0.

**Live check (2026-12-24, demo tumour TCGA-3C-AAAU, claude-opus-5-5).** One report and two of six chat questions ran
before the account's credit ran out: 5 calls, at most US$1.80. Nothing was removed as unsupported (8 report
statements, 17 in chat), and the numbers and gene and arm lists agreed with results.json. Not tested: borderline arms,
gain timing, comparison with TCGA, and refusal of a prognosis and treatment question.

**Live check, last four questions (2026-12-24, same tumour and model).** 6 calls, at most US$2.21 (US$4.01 with the
first part). 27 statements kept, 3 removed. The arm fractions, sensitivity results, percentiles and timing labels agreed
with the saved analysis. Asked for a prognosis and a drug, chat gave neither. Two faults, not fixed yet: the scope
filter removed the model's own refusal because it used the word "outlook", so the reader sees only "removed: outside
Onca's scope" and no plain refusal; and two correct statements about borderline arms were removed for number words
("Three", "All three").

## 2026-12-25: agents that build and check Onca, and a clear refusal in chat

No method, cut-off, formula or validation status changed.

**Chat refusal.** When chat removes a statement that mentions prognosis, diagnosis, treatment or similar, whatever
reason it was removed for, it now also shows once: "Onca only describes copy-number findings. It can't assess prognosis
or diagnosis, or advise on treatment." This fixes the first fault found in the live check of 2026-12-24. The scope
filter is exactly as strict as before. The line can also appear when a removed statement used a word such as "relapse"
descriptively. Tested with scripted answers only; not yet seen in a live chat.

**Number words: left as is (Harry).** Chat still removes a statement that writes a number in words. It affected 2 of 47
chat statements in the live check, both in one answer, and nothing false is shown because of it.

**Agents.** Four Claude Code agents (fixer, tester, code reviewer, science and safety adviser) now help build and check
Onca, led by the main chat; see `docs/how-the-agents-work.md`. They run checks through `scripts/agent_check.sh`, which cannot make
paid calls. Each was tried on planted faults or, for the fixer, on the refusal fix.

**Arm-length denominator kept (Harry, 2026-12-24; recorded late).** Arm calls keep the whole arm length as the
denominator. This closes the question listed as open in the entry of 2026-12-24.

**Two-hit check: draft design and plan (not approved, nothing built).** The check would say, for each panel tumour
suppressor, whether both copies appear to be hit, using the segments and an annotated MAF. Spec
`docs/superpowers/specs/2026-12-25-onca-two-hit-check-design.md`; its section 12 lists the decisions waiting for Harry.
Counts made while designing, from mutation files only: in 60 local GDC MAFs, 24 of 127 missense changes in panel
suppressors are at a hotspot or have a clean ClinVar pathogenic label; in MC3, five panel suppressors (TENT5C, CCN6,
PRKN, AFDN, MRE11) never appear under the panel's name; 8,789 tumours have both PASS mutations in MC3 and an ABSOLUTE
purity, 479 of them with over 1,000 mutations. MC3 mutations have not been compared with copy loss gene by gene (corrected the same day: they were joined with ASCAT copy number earlier, to time gains), so the proposed
pass marks were set without seeing a result.

## 2026-12-27: two-hit check, built and tested; one of five checks failed

**What it does.** For each of 196 tumour suppressors, Onca says whether both copies appear to be hit, from the
segments and an annotated MAF. Rules: `docs/superpowers/specs/2026-12-25-onca-two-hit-check-design.md`. It is in
`results.json`, the report, the analysis page and chat. Chat's rules are now ruleset version 8: a two-hit answer must
be inserted from the saved result, and typed two-hit claims are checked against it.

**Definitions amended before the run (approved by Harry).** Counting refused tumours first showed that ABSOLUTE's
`Modal_Total_CN` differs from the sum of its two allele columns in 128,855 of 1,520,172 segments; Onca's reader refuses
such rows, which would have left out 7,012 of 8,265 tumours. The total is now the sum of the alleles, as in ASCAT
files. No two-hit answer had been computed. No mark changed.

**Registered result (8,265 TCGA tumours, code 5ef03c7).**

| Check | Result | Mark | |
|---|---|---|---|
| H1 independent recount | 1,619,940 of 1,619,940 answers equal | 99.9% | pass |
| H2 TP53 called "likely" | 70.3% (695 of 988), 30.0 points above the TP53 LOH rate in matched tumours without such a mutation | 75% and 30 points | **fail** |
| H3 ABSOLUTE against ASCAT | kappa 0.87, and 0.85 without heavily mutated tumours | 0.70 | pass |
| H4 LOH with a breaking mutation | 7 of 8 genes (not VHL, p 0.0014) | 6 of 8 | pass |
| H5 silent mutations | odds ratio 0.73, upper limit 0.80 | at most 1.25 | pass |

So "two hits, likely" stays **not validated**, and the page, report and chat now say it did not pass. Of the 293 tumours
missed in H2, 207 had no TP53 LOH. The
mutated-copy cut stays at 0.75: 0.65 would have passed H2, but choosing it after seeing that would not be a fair test.

**Sent to the AI model (agreed with Harry).** The names of genes where the file's FILTER column left out a mutation
that would have counted, and of genes with a mutation that Onca could not place or judge. Nothing else about the mutation is sent.

**Correction.** MC3 mutations had been joined with ASCAT copy number before, to time gains
(`scripts/validation/mutation_timing.py`), but without gene names or effects.

**Why tumours missed H2 (exploratory, 2026-12-27).** At most 79% could have been called likely, because 207 of 988
had no TP53 LOH in ABSOLUTE. ASCAT finds LOH in 51 of those 207, and 112 have some sign of a second hit. Among
tumours with LOH, 89% were called likely. Details: `docs/validation/two-hit-checks.md`. No rule or result changed.

**To do later (Harry, 2026-12-27).**
- A new registered check of "two hits, likely" on tumours outside TCGA. PCAWG's open ICGC genomes are already on disk
  (`validation/pcawg`): 192 cohort tumours have a breaking TP53 mutation, counted from mutations only and not yet compared
  with copy number. Set the marks first, and judge Onca's rule among tumours with LOH apart from how often LOH is found.
- How much of the TP53 signal is general instability: H2's difference fell from 30.0 to 16.6 points when tumours were
  also matched on LOH elsewhere.
- Why head and neck cancers and lower-grade gliomas so often show a breaking TP53 mutation without LOH.
- A deeper-sequenced dataset outside TCGA, for tumours with two or more TP53 copies left. At PCAWG's depth a mutation on
  one of two copies passes the mutated-copy test about 60% of the time, so PCAWG cannot test them.
- Onca can't tell whether copy number was agreed by several programs (as in PCAWG) or came from just one, so the
  validated TP53 label can appear for either. Options: ask the user where it came from, and/or run a new registered
  check on single-program whole genomes outside TCGA.

**PCAWG check (approved by Harry and run 2026-12-27): V1-V4 all passed** on 1,740 whole genomes outside TCGA. With a
breaking TP53 mutation and one TP53 copy left, 79 of 79 were called "two hits, likely"; LOH was strongly linked to the
mutation (odds ratio 46, matched on cancer type and LOH elsewhere); TP53's mutation passed the mutated-copy test more
often than other SNVs on the same segment (100% against 89.2%). An unmarked table had a script fault, since corrected.
Harry confirmed the label the same day: "two hits, likely" is now shown as validated only for a breaking TP53 mutation
with one TP53 copy left, in whole genomes with ASCAT-format input. Onca cannot tell consensus copy number from a single
caller's, so the page, report and chat say that a single caller was not tested. Details: `docs/validation/two-hit-checks-pcawg.md`.

## 2026-12-27 (later): drafts only, no change to Onca (local branch `order-and-labels-drafts`)

- **GitHub's tests on f9b5c22 passed** (about 32 minutes).
- **Order of gains without doubling, decided by Harry:** an order only with whole-genome mutations; pairs compared, with
  "can't be separated" as an answer; both arms of a chromosome timed together with the assumption stated; no order
  without a matched normal; orders hidden if T1, T2 or T3 fails. Draft design
  `docs/superpowers/specs/2026-12-27-onca-order-without-doubling-design.md`, reviewed by a builder check and the
  science adviser and corrected. Not yet approved as a whole.
- **Input counts (no timing run):** 1,310 non-doubled PCAWG tumours not failing QC; 1,916 arms at 2:1 or 2:0 with 20+ SNVs
  and nrpcc 5+, in 657 tumours; 360 tumours have two or more such gains once whole chromosomes are merged.
- **Splitting the "validated" label:** agreed by Harry, to be done before the order feature. The design is a draft
  (`2026-12-27-onca-validation-labels-design.md`); no label has changed.
- **Also drafted:** proposed marks (`docs/validation/order-of-gains-checks.md`, not registered), an expert brief, release
  readiness, and a scoping note for primary against relapse.
- **Science adviser on the label and marks drafts:** nine findings, all accepted. Main ones: some sources share ABSOLUTE;
  TP53 has support in different tumours but no separate answer; marks must hold for each pair of states. In the best
  case 303 chromosomes (T2) and 371 tumours (T3) could show a gap of 0.4. Counting scripts and tables:
  `ONCA_DATA_DIR/scratch/order_of_gains_counts`.

## 2026-12-27 (new session): label split, stages 1 and 2 (local branch `label-split`; nothing visible yet)

- **Stage 1 checked** by the code reviewer, science adviser and tester (1,956 related tests passed). A program
  comparison of the status file before and after stage 1 found no earlier result, mark or `validated` value changed.
- **Tags corrected:** the two rescaled ABSOLUTE checks and two-hit H3 are not independent (they used ASCAT's ploidy, or
  Onca's rule on both sides). H2, H4, H5 and next events against relapse have a new tag, "expected pattern": a failure
  shows, a pass never reads "agrees". Harry confirmed the new tag the same day; no label differs because of it.
- **Taylor 2018's arm calls came from ABSOLUTE** (checked in the paper), and the source name now says so.
- **Limits** in the approved table now travel with "agrees", for example wGII only where ASCAT and ABSOLUTE agree on doubling.
- **Records:** approval commits added to the two-hit checks; S2 says it was tested at depth 6 while Onca requires 10;
  re-recording a check keeps its tag.
- **Stage 2:** `src/onca/validation_wording.py` holds the only wording of the two labels. No display uses it yet.
- **Outside expert:** Harry will write to someone they don't know, and prefers academic use. No licence chosen.
- **Stage 3:** findings, tool results, the command line and the report show the two labels. Checked by all three agents.
  Harry confirmed the "expected pattern" tag. The doubling finding uses the doubling call's own record (disagrees), not
  the better-supported share of the genome; ploidy and fraction altered are labelled apart; failed calls are named apart
  from calls no check covers; partly rounded CIN input reads "not tested". 2,684 related tests passed; full suite not run.
- **Saved analyses** keep the old label with a line saying so. The two saved analyses (TCGA demo, PCAWG liver) load, and
  their evidence hashes are the same as with the published code. Those hashes already differed from the ones in their
  reports before this change, so the page treats both reports as out of date. Not investigated.
- **Still "validated":** the web page, figures, comparisons, subclonal section and some caveats (stage 4); the chat (stage 5).

## 2026-12-28: label split, stages 4 to 6 (local branch `label-split`; not merged)

- **Every display now shows the two labels:** page, figures, comparisons, subclonal and two-hit blocks, chat and report.
  What counts did not change, and no check was re-run.
- **Claims are checked against the labels.** A sentence saying that a result is validated, calculated correctly or backed by
  independent evidence is removed unless the labels of that result say so. Such a sentence must be about one result: one
  that mixes two results is removed even when true (Harry, 2026-12-28), because its reverse reads almost the same.
- **Harry's decisions (2026-12-28):** report notes are grouped by label; the gain-timing note gives GRITIC's 67% of 348
  gains; "well-supported timing" became "timing of a kind that has passed an
  independent check", because the check is of a kind of event, not of this tumour's events. The note adds that chance alone
  would give the same answer for about half of the 348 gains (kappa 0.335 implies 51%). An analysis whose gains were marked
  validated when saved (3 to 24 December) says that, and that gain timing has since lost the mark.
- **Labels now say less where checks cover less:** the rank of a CIN signature no longer takes the activity's "calculated
  correctly: yes"; a finding without a result carries no label; the Limits section also names the clonal fraction and "two
  hits, likely" when independent evidence disagrees.
- **Old analyses keep old words,** including with a supplied ploidy or no evolution event, with two exceptions Harry approved
  on 2026-12-28: two-hit answers, and the Limits line naming the checks that fell short, always use today's records. In a comparison of an
  old and a new analysis, the new one's label is kept.
- **The page and the report say what the labels describe:** checks across many tumours, not of this tumour's results.

## 2026-12-30: label split, fixes from the paired review finished (local branch; not merged)

- **Evolution map:** the hover text of an old analysis now says "not marked validated when the analysis was saved", as its
  notes already did. Before, it used the new words.
- **Tests added** for the cases the review found untested: findings cited in a claim, two-hit answers in the Limits, re-run
  names, figures, skipped findings, mixed-age comparisons, gains that lost their mark, and labels with digits.
- One test's figure was wrongly set up as a validated result, so it did not test a figure. Corrected; the test still passes.
- No method, cutoff or label changed.

## 2026-12-30: Onca, not the model, says how well a result is supported (local branch; not merged)

- **Why:** two reviews of the claim check found that it could be talked round. Run on real values, it kept 14 of 14 false
  example sentences ("Ploidy 2.67 is confirmed by ABSOLUTE") and removed 3 of 4 true ones. The tests had used
  invented result names, which hid part of this.
- **Now (Harry, 2026-12-30):** any sentence in which the model describes support is cut, true or not, and the rest of
  the claim stays. When a question asks how far a result can be trusted, Onca is designed to print its own record of
  that result: its labels in full, with any limit. Otherwise only the short note on a weakly supported result appears, as before.
  This replaces the rule of 2026-12-28 (one result per sentence).
- **The chat is told to answer only the question asked.** It explains the rule, cutoff and sensitivity of a call only when
  the question is about the call.
- **The model is no longer sent the labels,** only a list of the results that independent evidence disagrees with or has
  not tested. For one test tumour the opening text fell from 199,210 to 154,678 characters.
- **Measured on 1,839 different claims from earlier paid runs, at no cost:** 152 would be removed whole and 100 would lose
  a sentence (145 and 106 before the review fixes below). Nearly all of the sentences cut say "validated", which the
  older prompts asked for; 15 do not.
- **Some of Onca's own sentences are reworded or left out in what the model is sent,** so that repeating one does not get it
  cut ("not reliable for" is sent as "not fit for"). The page, figures and report show them as before.
- **Fixes after the paired review (same day):**
  - A sentence that opens with "it", "this", "they" or a similar word right after a cut sentence is cut too, because it
    could be read as being about another result. "So" and "as" count as leaning only before a verb such as "is" or "does".
  - "Supported by the segment data" and "the evidence here is consistent with a focal amplification" now stay. "Other
    programs agree", "you can trust", "is accurate", "is correct" and similar are now cut. "e.g." no longer ends a sentence.
  - The short note is left out only for a result that the printed record names. Genes behind "and N others" keep it.
  - A two-hit answer without a label gets a record line that says so. The supported TP53 case comes with the page's own
    limits. A count of genes whose labels differ lists the genes. An old label comes with the line that explains it.
  - Failed known-biology checks, and Onca's lines on evolution results with the gain-timing caveat, also follow a result
    that the question asks about, even when every claim is cut. Coverage is no longer in the record or labelled in the chat.
- **Limits:** a value in the same sentence as a statement of support is cut with it. An unusual phrasing can still pass.
  Whether the model asks for the record at the right time has not been tested with a live model.
- **Third exception to "old analyses keep old words"** (left out on 2026-12-28): when the tumour has no gain or loss of its
  own, the note on its type's gains or losses uses today's record.
- No method, cutoff, label or validation status changed.
- **Small findings closed (same day):**
  - The gain-timing note now says "chance alone would give the same answer for about half of them" (Harry's approval),
    because "about half would match by chance" could be read as half of the 67%.
  - An old analysis whose tumour has no gain, loss or LOH now keeps the old words in its evolution section too. Its age is
    taken from the analysis when it is read; nothing new is saved.
  - A review said that a re-run in the chat could rename a saved result "x1: ...". It cannot: a re-run always gets a new
    input fingerprint, so it shares no reference with the saved analysis. A test now holds this.
  - The key of the evolution map (figure 6) is now tested for old, new and mixed analyses. Its type row uses today's words
    in every analysis on purpose: it describes TCGA tumours, not the saved tumour.
- **Browser check (same day), on one breast and one liver tumour, each saved before the labels and analysed again:** the
  pages, figures 5, 6 and 8 and a comparison of old and new analyses show the labels as intended. Two things were fixed:
  - Figure 6: the label beside the type row was longer than the row and left a wide gap. It now runs over short lines.
  - Comparison page: when old and new analyses are compared, the note on old labels now says which ones it is about.
- **First live run of the new chat (2026-12-30; Harry's approval; US$0.71, claude-opus-5-5, eight questions on a public breast tumour):**
  - All three questions about trust (ploidy, the MDM2 amplification, genome doubling) got Onca's own record for the right
    result. The other five did not ask for one. The model wrote no sentence of its own about support.
  - Four of 28 claims were removed, all by the older rule that the model may not write numbers ("Two genes tie", "at least
    twice", "two or more copies", "G1-to-S"). One of them was the whole answer to "which amplified gene has the most copies".
    Open.
  - The chat's limit of 400,000 tokens ended the first chat after five questions; the last three were asked in a new one. Open.
  - Some answers still add what was not asked, such as the input-quality verdict (three of eight). Open.
- **After the live run (Harry's approval):**
  - When the check removes a claim because the model wrote a number itself, the model is asked once to write it again, and
    the new claim goes through the same check. The rule on numbers has not changed. If the second try fails, the answer
    stays as it was. Claims that are also about treatment or outlook are not asked for again; the refusal is shown.
  - The chat's limit of 400,000 tokens now counts text read from the cache as a tenth, which is its share of the price.
  - The model is told to leave input quality out unless a check failed, no check was run, or the question is about it.
  - With "Preview each request" on, the second request now says that the question has been answered, what the request is for
    and that cancelling keeps the answer. The command line says the same.
- **Second live run (2026-12-30; Harry's approval, stop at US$1.50; US$0.81, claude-opus-5-5, same tumour and questions):**
  - The spending guard of the test script stopped it after five of the eight questions. The MDM2, genome doubling and TP53
    questions were not asked again, so this run has one question about trust (ploidy; the right record was shown).
  - Two of 20 claims were removed for the model's own number ("cyclin D1", "G1"; "at least twice"). Both were written again
    once, passed the check and are in the answers, with no broader claim. No claim was lost (three were in the first run's same five questions).
  - The chat's token limit did not stop the sixth question, as it did in the first run. No answer added the input-quality verdict.
  - The 17p answer still added what was not asked: the timing of five other losses. Open.
  - The number rule also removes names such as "cyclin D1" and "G1", which costs a second request. Open.
- **Two changes after the second live run (Harry's approval), then a third run:**
  - The number rule (grounding rules, version 10) now allows a fixed list of names: cyclin D1, D2, D3 and E1 (also B3; only
    genes on Onca's panel), and the cell-cycle phases G1 and G2 where the words say so ("G1 phase", "G1/S", "G2/M"). "G1" alone
    can be a tumour grade and is still removed. A cyclin's name is checked as its gene, so "cyclin D1 is deleted" is removed when
    CCND1 is amplified. Of 1,888 saved claims, two changed: both cyclin D1 sentences from the live runs.
  - The model is told to keep to the arm, gene, region or event that was asked about and not to list others for comparison.
  - **Third live run (US$0.64, stop at US$1.50; the 17p question again and the three that were left):** 17p no longer lists
    other losses. The MDM2 and doubling questions got Onca's own record for the right result. One claim was removed ("two or
    more copies"), written again and shown. No claim was lost. No question brought up a cyclin, so the new names were not tested live.
  - The 17p answer still adds a sentence on departures not being counted and one on how the doubling call can differ
    between programs. Both are Onca's own notes on that result.

## 2026-12-31: how common arm changes are, without genome doubling

- **What is new (Harry approved the design):** a tumour without doubling had only "Evolution path not available". It now also
  gets, for each of its own arm changes, the share of non-doubled TCGA tumours of its type with the same change. It is on the
  page, in the report and in the chat. It says how common a change is, not when it happened.
- **Compared with:** 5,369 TCGA tumours (type panel 2026-12-09.1): not doubled, doubling call not borderline (more than 0.05
  from the cutoff), input quality not failing, ploidy rounding to 2. 27 of 33 types have the 40 tumours needed; ACC, CHOL, DLBC,
  KICH, TGCT and UCS do not.
- **Rule:** an arm's average copy number at least 0.5 above or below 2, for the tumour and for TCGA. Onca's arm call (80% of the
  arm) can differ; where it does, the row says so.
- **Why not the shares shown before:** those mix doubled and non-doubled tumours. In BRCA, 17p loss is in 64% of all tumours but
  48% of non-doubled ones. Figure 7 still uses all tumours and now says so.
- **Check:** arm averages of about 130 tumours from all 33 types were recomputed from their segments with separate code, and every
  total was recounted. Nothing differed. Independent evidence: not tested.
- **Known limit:** ABSOLUTE calls 357 of the 4,533 tumours it covers doubled (8%). They stay in, and the page says so.
- **Chat (grounding rules, version 11):** a share must follow its own arm and the word gain or loss, or the claim is removed.
  A claim that uses a share and calls the change typical, common or rare is removed. Not tried with a live model.
- **Review:** one code reviewer (partial, by reading) and one science adviser. Fixed: a gain's share could be given for a
  loss; re-runs on some tools or chromosomes gave a wrong reason; the chat was not told where Onca's arm call differs; the
  recount covered two types only.
- **Full review before the merge:** two code reviewers and two science advisers, separately, then one cross-check. Fixed:
  - The model that writes the report was sent the shares without the rules on using them. It is no longer sent them; Onca
    writes that table itself.
  - The chat check let some wrong pairings through ("1q gain; 67% of those tumours have 8q gain") and removed some right ones.
  - The page now says how the TCGA group was made, that a small region with many copies can raise an arm's average, and that
    methods disagree on doubling in both directions (ABSOLUTE against Onca: 377 and 1,098 tumours before exclusions).
  - In the chat a share names its group. A doubled tumour with custom arm settings no longer gets this section. A failed arm
    tool is no longer described as too little data.
- **Limit of the chat check:** it reads words, so an unusual sentence could still tie a share to the wrong change. The page
  and report tables are written by Onca and are not affected. In a comparison, a share beside the wrong tumour's name is not
  caught.
- **Open, from the review:** "not seen in N tumours" gives no range (0 of 40 still allows about 9%); figure 7 does not say that
  tumours failing input quality are left out; arms with under half their length covered are left out for the user's tumour but
  not for TCGA (effect not measured); how many TCGA arm gains come from a small region was not measured. The design's
  "377 of 4,581" is for all 33 types, not 27.
- **Tests before the merge:** 4,657 offline tests passed; lint and type checks clean. The chat was not tried with a live model.
