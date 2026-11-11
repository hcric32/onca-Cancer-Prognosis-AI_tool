# Onca input-quality (QC) verdict — design

Date: 2026-11-11. Status: **APPROVED by Harry 2026-11-11** ("ok sounds good"), after the builder check; Harry's answers folded in.
Research: `reports/Copy number profile QC methods.md` (notes in
`research_notes/Copy number profile QC methods/`). Investigation that motivated the noisy-profile
flag: `docs/validation/concordance-thresholds.md`, entry 2026-11-11 and its cause analysis.

## 1. Intent and why

Onca exists to study **genome instability and tumour evolution**: read a tumour's instability,
reconstruct its evolutionary path, and reason about progression and resistance. The next major
stage is the evolution work itself (ordering and timing events around genome doubling, then
primary-vs-relapse). Before it, Onca needs a lean verdict on whether a profile is good enough to
support those conclusions.

Evolution reasoning amplifies bad input. A noisy profile does not just give one wrong number: it
invents copy-number events, and an evolution tool would order and time invented events into a
confident history. The verdict answers one question for the user: **can I trust what this profile
says about instability and evolution?** Concretely (agreed with Harry 2026-11-11):

- **Noise must not pass as instability.** Noisy profiles (for example the five TCGA colorectal
  tumours with 111–165 homozygous-deletion segments each, against a cohort 99th percentile of 11)
  look highly unstable and would inflate wGII, aneuploidy and CIN scores.
- **Genome doubling is where the verdict matters most.** Doubling is a turning point in a tumour's
  history, and choosing between a solution and its doubled or halved twin is exactly where callers
  disagree (ASCAT vs ABSOLUTE, 17% of 8,500 TCGA tumours). When the profile cannot tell, the user
  must be told.
- **Low purity hides changes rather than inventing them**, especially deep deletions (Onca's
  focal-region validation: deep-deletion agreement collapses at purity ≤ 0.4).
- **Comparisons are only as trustworthy as the weaker profile.**

## 2. Goals

1. One overall verdict per analysis: **passes**, **passes with warnings**, or **fails**; the worst
   check decides it.
2. A small set of checks computed from what Onca already receives (segments, and purity/ploidy
   when supplied), each with its value, threshold, status and one plain sentence.
3. Warnings attached to the findings they affect, not only to a banner.
4. The verdict visible everywhere results appear: report, browser interface, chat, figures notes,
   comparisons.
5. Every threshold traceable to a published source, or labelled as an Onca rule of thumb with its
   reasoning, approved by Harry before the checks are frozen.
6. The checks themselves tested on the TCGA reference cohort (§4.6) so their flag rates are known.

## 3. Non-goals and anti-goals

Non-goals (this stage):
- The TCGA-frequency context (how common a change is in that cancer type). Deferred; same roadmap
  item, separate stage.
- Checks that need raw array or sequencing data (MAPD, logR/BAF disagreement, contamination, SV
  support, goodness of fit). Onca lists them as "not run by Onca" instead.
- Resolving doubling ambiguity. Without allele fractions or the caller's alternative solutions it
  can be flagged, not resolved; resolving it belongs to the evolution stage.
- Echoing upstream QC (ASCAT goodness of fit, PURPLE status) when supplied. Follow-up (§7).
- Any change to existing calls, defaults, validation status or the frozen validation checks.

Anti-goals (would make this a failure even if it works):
- **Hiding results.** A failed tumour still shows every result, clearly marked as unreliable for
  evolution conclusions (Harry, 2026-11-11). Nothing is suppressed.
- **Penalising real instability as noise.** Total segment count alone is not a noise check: it
  rises with genuine instability (Steele 2022).
- **"Passes" read as full clearance.** The verdict always states it covers only the checks Onca can
  make from segments.
- Silent or unexplained thresholds.

## 4. The how — decided

### 4.1 Verdict and check statuses

Each check returns **passed**, **warning**, **failed** or **not checked** (with the reason, for
example "purity not supplied" or "input has no allele-specific copy number"). Overall verdict:
any failed → **fails**; else any warning → **passes with warnings**; else **passes**. "Not
checked" never makes a verdict worse, but is always listed. The verdict text always ends with the
checks Onca cannot run (§3).

### 4.2 Failed tumours

All results stay visible. The report, interface and chat mark them as unreliable for instability
and evolution conclusions and say why (Harry's decision).

### 4.3 The checks (lean set)

Thresholds below are the drafted values; exact numbers are confirmed at the approval step (§8).
"Onca rule of thumb" means no published value exists and the number is Claude's reasoned draft.

| Check | Status when triggered | Rule (draft) | Source |
|---|---|---|---|
| Impossible fit | failed | most common autosomal major copy number is 0; or any homozygous deletion ≥ 20 Mb, total ≥ 40 Mb, or covering a whole chromosome arm; or supplied ploidy differs from Onca's segment-weighted ploidy by more than a tolerance | ASCAT TCGA release "Wrong fit" and "HD size"; PCAWG (arm-scale HDs "should not occur"); tolerance: Onca rule of thumb |
| Noisy profile | warning; **failed** when the count is at least 3 × the cut-off (about 50+; Harry, 2026-11-11) | homozygous-deletion count, excluding known fragile sites, above a cut-off; or total homozygous deletion > 25 Mb | count: Onca rule of thumb (no published count rule; draft 15–20, above every tumour in Cheng 2017 and the TCGA 99th percentile of 11, calibrated in §4.6 to flag about 1–2% of TCGA, the artefact rate Steele 2022 excluded); 25 Mb: Steele 2022 |
| Doubling ambiguity | warning | genome share with an allele at 0 ≤ 0.02, or share with one odd and one even allele ≤ 0.05; or Onca's doubling rule, PURPLE's rule (> 10 autosomes with major copy number > 1.5) and the modal-major-allele rule disagree | ASCAT's acceptance filters (the doubled-solution fingerprint); PURPLE; ASCAT metrics |
| Low purity | warning below 0.2; note at ≤ 0.4 on deep deletions | supplied purity | PURPLE WARN_LOW_PURITY, ASCAT MINRHO, FoundationOne CDx (20% floor; 35% for PTEN homozygous deletion); Onca focal-region validation |
| Near-normal profile | warning | ASCAT "likely normal" rule, or ≥ 97% of the genome at 1+1 | ASCAT TCGA release; PURPLE HIGHLY_DIPLOID; ABSOLUTE "non-aberrant" |

*Claude's calls after the builder check (2026-11-11):*
- **Doubling ambiguity, "could be halved" half:** the allele-at-0 and odd/even tests run only when
  Onca calls doubling. They detect a doubled solution that could be halved, which is what ASCAT's
  filters guard against; on a near-diploid undoubled profile they would fire on almost every quiet
  tumour (1+1 has no zero allele and is odd/odd). The rule-disagreement half runs on every
  profile. The opposite direction (an undoubled call that should be doubled) cannot be detected
  from segments and is stated as a limitation.
- **Platforms:** the size rules (Mb) apply to every input. The homozygous-deletion count cut-off is
  calibrated on TCGA SNP6. On other genome-wide input (WGS, other arrays) the check runs and its
  sentence says it was calibrated on SNP6 arrays. On targeted input (panels, exome target-only
  segments) the count rule is "not checked", because deletions are seen only where targets are.
  Fractional copy numbers are rounded to the nearest whole number before the state tests (allele
  at 0, odd/even, modal major = 0, homozygous deletion = total copy number 0).
- **Calibration:** the count cut-off must sit above every per-tumour maximum in Cheng 2017 and
  above the TCGA 99th percentile; that floor wins over the flag-rate target. "About 1–2%" is the
  expected upper bound for the whole noisy check (count and 25 Mb rules together), reported at
  the freeze step, not a number to tune towards.

**Extreme noise fails (Harry's decision, 2026-11-11):** a non-fragile-site homozygous-deletion
count of at least three times the calibrated cut-off (about 50 or more) makes the noisy check
**failed**, so the verdict is "fails"; between the cut-off and that level it is a warning. The five
TCGA colorectal outliers (111–165) must fail. As with every failure, all results stay visible.

Fragile sites excluded from the noisy count: at least *FHIT*, *WWOX*, *MACROD2*, *PARK2*, *PTPRD*,
*DMD* (Cheng 2017; colorectal *MACROD2* deletion 17–30%). The doubling-ambiguity check keeps the
doubling call visible and labels it "ambiguous"; it does not replace it.

### 4.4 Where the verdict appears

- **Report:** the verdict near the top; a table of every check (value, threshold, status,
  sentence) with the methods; a limitations line naming the checks Onca cannot run.
- **Per-finding warnings:** noisy profile → instability scores (wGII, fraction altered,
  aneuploidy, CIN signatures), regions and deep-deletion calls; doubling ambiguity → the doubling
  call and ploidy-relative calls; low purity → deep deletions and any "nothing found" statement;
  near-normal → "absence of changes is not informative"; impossible fit → everything.
- **Chat:** can read the verdict and each check, and mentions it when relevant, under the existing
  grounding rules.
- **Figures:** the verdict in figure notes.
- **Comparisons:** each pair carries the worse of the two tumours' verdicts, with both shown.
- **Browser interface:** the verdict as a visible badge on each analysis.

### 4.5 Data and settings

The verdict is stored with the analysis results. Analyses saved before this stage show "quality
checks not run" and are otherwise unchanged. Thresholds live in one packaged registry with each
check's source and the approval commit, like the validation registries. *Claude's call:*
thresholds are not user-adjustable in this stage, so a user cannot pass a bad profile by moving a
cut-off; revisit if users ask.

### 4.6 Testing the checks on TCGA

Run every check on the ~10,000-tumour TCGA reference cohort and report each check's flag rate,
overall and by cancer type. Required: the five colorectal outliers fail the noisy check. The
noisy-count cut-off is calibrated here (target about 1–2%) and then frozen. If Steele 2022's
exclusion list can be obtained, report how many flagged tumours it contains (reported only).
Also report, as a sanity check, whether flagged tumours score lower in the focal-region
validation (reported only).

## 5. Constraints

- Deterministic code only; no language model decides a verdict.
- Inputs: segments, and purity/ploidy when supplied. Allele-dependent checks report "not checked"
  on total-copy-number-only input.
- No change to any existing call, default, validation status or frozen check.
- Local-first and research-use-only wording, as for the rest of Onca.
- Professional standard: tests first, ruff, mypy, full suite green, methods log entry.

## 6. Left to the builder

Code layout and names; the impossible-fit ploidy tolerance draft; fragile-site coordinates and
how "excluding fragile sites" is matched; exact wording of check sentences (plain English, no
jargon); how the badge looks; the results-schema change and how old analyses are detected.

## 7. Known follow-up after this stage

- TCGA-frequency context (rest of the roadmap item).
- Echo upstream QC when supplied (ASCAT goodness of fit < 80 → warning; PURPLE status).
- Evolution stage: ordering and timing events around doubling; primary-vs-relapse.
- Hyper-segmentation check calibrated per platform (deliberately left out: segment counts track
  real instability).

## 8. Decisions Harry makes at the approval step

1. Approve this design.
2. Before freezing: approve the threshold list, including the drafted rules of thumb, and the
   calibrated noisy-count cut-off once §4.6 has run.
