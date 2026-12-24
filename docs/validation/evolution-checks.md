# Evolution path validation

## Correction — 2026-12-24: gain timing is not validated

**Harry's decision (2026-12-24): `evolution.timing.gain` true → false.** The rule B owner exception
of 2026-12-02 is withdrawn. The results, marks and pre-registered wording below are kept as
recorded; where they differ from this section, this section applies.

- **Why:** check 1w met its marks, but it cannot show that a label's history is wrong.
  MutationTimeR assumes the same order of events as Onca, and gains it finds ambiguous leave the
  denominator. In simulated arms with a known history (1,728 arms, clean copy number and purity)
  it contradicted 2 of 864 wrong labels; simulated cohorts with 50% or 70% wrong labels passed
  every time. It does catch flipped or shuffled labels.
- **Weakest state, 3:2:** for gain → doubling → loss of one copy, the timing column used reads
  "after" although the gain came before. 225 of the 398 confirmations are at 3:2.
- **Full counts for 1w:** of 987 gains timed and clearly labelled by Onca, 398 supported (40%),
  578 ambiguous (59%), 11 contradicted (1%). The 0.97 agreement covers only the 409 clear ones.
  GRITIC, which weighs other histories, agreed on 67% of 348 gains (kappa 0.33).
- **Bias direction corrected:** the text below says that forcing subclonal SNVs to multiplicity 1
  biases times late. It is the reverse. Time is the share of mutations acquired before the
  duplication, so extra single-copy mutations lower it: times read **early**. With 20% subclonal
  SNVs the simulated doubling time moved by -0.08. The doubling time and the gain times move
  together, so the effect on before/after labels is small.
- **In the product:** gain labels are still shown, marked not validated, and no longer count toward
  placement or "what comes next". Analyses saved earlier keep their old status until re-run.
- **The verdict script** (`evolution_verdicts.py`) still applies the pre-registered rule B and
  will still suggest "validated". Do not copy that suggestion into `validation_status.json`.
- The simulation was run after the results were known and was not pre-registered. It supports
  withdrawing the claim, not a new validation claim.

## Data gate

Run 2026-11-20 with `scripts/validation/pcawg_gate.py` against the open bucket
`https://object.genomeinformatics.org/icgc25k-open` (unauthenticated S3 listing). Files are in
`~/onca-data/validation/pcawg/` (listing.json, gate.json). The three prefixes listed were
`PCAWG/evolution_and_heterogeneity/`, `PCAWG/consensus_cnv/` and `PCAWG/subclonal_reconstruction/`.

### Verdict

- Per-segment timing is NOT open. The `evolution_and_heterogeneity` README lists
  `2018-07-19-allSegmentsTimeRaw.{icgc,tcga}.controlled.txt.gz` and
  `2018-07-25-allSegmentsTime.{icgc,tcga}.controlled.txt` (and driversTiming) as "controlled" access
  (DACO/dbGaP). None of them appear in the open listing (no key contains `allSegmentsTime`).
- Open timing is per tumour only: `2018-07-24-wgdMrcaTiming.txt` (WGD time and MRCA time per sample).
- Allele-specific consensus copy number IS open (major_cn and minor_cn per segment, all 2,778 tumours).
- The open subclonal_reconstruction folder holds only a README; its tarballs are controlled.

### Files downloaded (source: README.md in each folder gives access status)

| File (under PCAWG/) | Bytes | sha256 |
|---|---|---|
| evolution_and_heterogeneity/README.md | 1646 | 7eb47bbf2b32fa9b3588c6ba262505a9e3ff95317bc5c227544e1432323e8198 |
| evolution_and_heterogeneity/2018-07-24-wgdMrcaTiming.txt | 518158 | cb175180c14e7f2ca6ce214a335842d7bedad8d1bcb1cec82e916a7d896e5fb1 |
| evolution_and_heterogeneity/2018-07-25-timelineInfo.zip | 19413 | f21845fdc0d99d0581937fba18ad1821f7d3a5acd4a1ba5b74f1a6affe069e35 |
| evolution_and_heterogeneity/icgc_sample_annotations_summary_table.txt | 778893 | de632edebfa348599e41f2102a5a073ff0836e38cc686c58ee923a5667880f59 |
| consensus_cnv/README.md | 780 | 7557b6b7a38ac81422c047b42be2fbd8f5b8e89bcc64188bfb445fa5049719da |
| consensus_cnv/consensus.20170217.purity.ploidy.txt.gz | 74870 | 5b37dc523a01f44ed57380a8d0c0d10580ac6a7e15bd6837613a5bacd5bfa3f3 |
| consensus_cnv/consensus.20170119.somatic.cna.icgc.public.tar.gz | 4840980 | 1f30a11c0dfedd69cfd92f4b6d969d0fec74ad729538e5efdce506b47455813f |
| consensus_cnv/consensus.20170119.somatic.cna.tcga.public.tar.gz | 3078325 | ecdb09c35d1b855edcf76d9b86ad452ffc360fef3af6df33ad279e0732d141e4 |
| consensus_cnv/consensus.20170119.somatic.cna.annotated.tar.gz | 34692733 | 532bdf5ab788b06c2637791bfe6ddb19a3df620d7cd96a43020b01c847de5287 |
| subclonal_reconstruction/README.md | 1571 | ade43371f383c4fa6c0cd9506842ff64595afdb7ec3604ae12269ea755457df5 |

Total about 44 MB. The bucket drops long transfers early, so the script resumes with HTTP Range.

### Columns (observed by opening the files)

- `consensus.*.somatic.cna.txt` (one file per tumour; 1,950 icgc + 828 tcga = 2,778):
  `chromosome, start, end, total_cn, major_cn, minor_cn, star`. Allele-specific per segment: yes.
- `consensus.*.somatic.cna.annotated.txt` (2,778 files): the same seven columns plus `level`,
  `methods_agree`, and per-caller columns (ABSOLUTE, ACEseq, Battenberg, CloneHD, Sclust, JaBbA copy
  numbers and fractions).
- `consensus.20170217.purity.ploidy.txt.gz`: `samplename, purity, ploidy, purity_conf_mad,
  wgd_status, wgd_uncertain`.
- `2018-07-24-wgdMrcaTiming.txt` (2,778 rows): `uuid, icgc_sample_id, icgc_donor_id, tissue, WGD,
  ploidy, eff_ploidy, purity, age, n_snv_mnv, CpG_TpG_trunk_pwradj, CpG_TpG_subclonal_branch_pwradj,
  CpG_TpG_subclonal_linear_pwradj, TiN, remove, accel, WGD.time (+ .10% and .90%),
  WGD.CpG_TpG_total, MRCA.time.branching (+ .10%/.90%), MRCA.time.linear (+ .10%/.90%)`.
- `2018-07-25-timelineInfo.zip`: cohort-level tables only (ages, league-model event clonality per
  cancer type, precursors, real-time estimates, signature weights); not per segment or per tumour.

### Which events are timed

Not answerable from open data. Segment-level timing (the controlled `allSegmentsTime` files) is
absent, so which event types (gains, copy-neutral LOH) are timed and what its timing classes are
cannot be read from any open file. Neither open README nor the open files define per-segment timing
classes, so no class meanings are stated here; any such statement would be unsourced.

What the open file does give, for WGD tumours: `WGD.time`, a per-tumour molecular-time estimate
of the doubling. Its scale is not defined in any open README. It cannot be assumed to run from 0
to 1: the MRCA columns of the same file hold values from 0.89 to 1.44, above 1. Inferred only, not
verified against the paper text here: it is a CpG>TpG-based fraction of mutations acquired before
the doubling, relative to the tumour's mutation burden, as in the PCAWG evolution paper (Gerstung
et al. 2020).

### Tumours with WGD

- Consensus purity/ploidy file: 2,778 tumours; `wgd` 818 (57 flagged `wgd_uncertain`), `no_wgd` 1,960
  (61 flagged uncertain).
- WGD timing file: `WGD` is TRUE for 818 tumours (matches); 571 of them have a `WGD.time` value; no
  non-WGD tumour has one. 619 + 124 rows carry `remove` = TRUE (743 flagged for removal in total
  across both WGD states), though every one of the 571 timed tumours has `remove` = FALSE.

### Decision

Gate fails for the planned validation: per-segment timing is controlled access. Open alternatives
(for the controller and Harry to choose; not decided here): validate only the WGD call and WGD
timing per tumour from the open files, or apply to DACO for the controlled `allSegmentsTime` files.

## TCGA cancer-type paths

Built by `scripts/validation/build_evolution_paths.py` (version 2026-11-28.2, `approval_commit: 7bd4ee3`, now read from the registry: the registry approval covers the path-building parameters; rebuilt 2026-11-28 with the approved registry, then rebuilt again the same day under the doubled-genome label rule, see below) from the QC-pass ASCAT TCGA hg19 tumours. Only the ploidy, WGD, aneuploidy and gene copy-number tools were run per tumour. Every event's timing label is taken whether or not its kind is validated; ambiguous labels are excluded from the before/after vote, and an event with as many before as after votes (a tie) gets no tier (from version 2026-11-28.2; before that a tie went to 'after'). Doubled tumours are excluded if the QC verdict is `fails` or ploidy is above 5.5. A path is built when a type has at least 40 doubled tumours remaining (the approved `min_doubled_per_cancer_type`; the first draft used 30, which also built KICH and PCPG). The Wilson interval is clamped so the lower bound never exceeds and the upper bound never falls below the observed fraction (float noise gave 0.9999999999999999 for k = n; 211 upper bounds changed in the last digits only, no tier or fraction changed). Driver-amplification events carry no before/after label, so none appear in the paths (they are counted under 'events without a timed label' per type, with any other event that never had a before/after label).

**Comparable position definition:** the "what comes next" fraction for an event is the share of all doubled TCGA tumours of that cancer type (after exclusions) that have the event at all; n is the number of doubled tumours of that type.

**Clarification (2026-11-28):** despite the name, nothing is matched on the tumour's position: the fraction is plain prevalence in the cohort (any tier), shown for after-doubling-tier events the tumour lacks, and it predicts nothing (check 3 had not enough data). Displays now say so: "After-doubling events common in doubled TCGA <type> tumours that this tumour lacks (exploratory)", each row "46% of 50 doubled TCGA LUAD tumours", figure axis "Doubled TCGA tumours with the event (%)".

| Cancer type | n_total | doubled (all) | excluded QC fails | excluded ploidy > 5.5 | n_doubled used | events without a timed label | events tied (no tier) | path built |
|---|---|---|---|---|---|---|---|---|
| ACC | 89 | 75 | 0 | 0 | 75 | 6 | 1 | yes |
| BLCA | 380 | 251 | 0 | 0 | 251 | 0 | 1 | yes |
| BRCA | 1026 | 552 | 3 | 0 | 549 | 0 | 0 | yes |
| CESC | 292 | 136 | 0 | 1 | 135 | 0 | 1 | yes |
| CHOL | 35 | 12 | 0 | 0 | 12 | 15 | 7 | no |
| COAD | 418 | 206 | 0 | 0 | 206 | 3 | 0 | yes |
| DLBC | 44 | 15 | 0 | 0 | 15 | 23 | 5 | no |
| ESCA | 178 | 124 | 0 | 0 | 124 | 2 | 2 | yes |
| GBM | 501 | 168 | 0 | 1 | 167 | 0 | 2 | yes |
| HNSC | 493 | 251 | 0 | 1 | 250 | 0 | 1 | yes |
| KICH | 65 | 36 | 0 | 1 | 35 | 3 | 2 | no |
| KIRC | 506 | 143 | 0 | 0 | 143 | 1 | 4 | yes |
| KIRP | 262 | 45 | 0 | 1 | 44 | 9 | 8 | yes |
| LAML | 123 | 13 | 0 | 0 | 13 | 0 | 2 | no |
| LGG | 484 | 138 | 0 | 1 | 137 | 6 | 3 | yes |
| LIHC | 355 | 151 | 0 | 0 | 151 | 1 | 2 | yes |
| LUAD | 487 | 308 | 0 | 0 | 308 | 0 | 1 | yes |
| LUSC | 477 | 283 | 0 | 2 | 281 | 1 | 3 | yes |
| MESO | 84 | 27 | 0 | 0 | 27 | 9 | 4 | no |
| OV | 556 | 370 | 0 | 0 | 370 | 1 | 3 | yes |
| PAAD | 131 | 42 | 0 | 0 | 42 | 12 | 5 | yes |
| PCPG | 167 | 31 | 0 | 0 | 31 | 4 | 4 | no |
| PRAD | 434 | 105 | 0 | 0 | 105 | 12 | 4 | yes |
| READ | 153 | 90 | 2 | 1 | 87 | 8 | 1 | yes |
| SARC | 243 | 155 | 0 | 0 | 155 | 1 | 7 | yes |
| SKCM | 446 | 226 | 0 | 0 | 226 | 1 | 1 | yes |
| STAD | 438 | 219 | 0 | 0 | 219 | 1 | 2 | yes |
| TGCT | 146 | 135 | 0 | 0 | 135 | 4 | 8 | yes |
| THCA | 264 | 13 | 0 | 0 | 13 | 13 | 6 | no |
| THYM | 77 | 15 | 0 | 0 | 15 | 11 | 17 | no |
| UCEC | 480 | 144 | 0 | 0 | 144 | 4 | 1 | yes |
| UCS | 55 | 42 | 0 | 0 | 42 | 8 | 4 | yes |
| UVM | 77 | 10 | 0 | 0 | 10 | 23 | 1 | no |

Overall: 9966 QC-pass tumours in 33 cancer types; 4531 doubled; 5 excluded for QC fails; 9 excluded for ploidy above 5.5; 4517 doubled tumours used; 24 cancer types with a path, 9 without (fewer than 40 doubled tumours: CHOL, DLBC, KICH, LAML, MESO, PCPG, THCA, THYM, UVM). The 24 paths use 4,346 doubled tumours. Compared with the first draft (26 paths, minimum 30), KICH (35 doubled) and PCPG (31) lost their paths; every other path has the same tumours and tiers.

**Rebuild 2026-11-28 (version 2026-11-28.2) under the doubled-genome label rule** (Harry's decision after the final review: gains and losses are timed against the doubled genome 2:2, not against round(ploidy); see the methods log). Same tumours, exclusions and 24 paths (the counts columns above other than the two event columns are unchanged). In the 4,517 doubled tumours used, arm-gain labels went from 14,988 before / 11,175 after / 8,387 ambiguous to **2,356 before** / 11,175 after / 20,350 ambiguous (gains at 2:2 and 2:1 are now ambiguous, "gain relative to ploidy only"; 669 gain events at 4:0-type states are no longer gains but copy-neutral LOH, which those arms already carried as an LOH event, so LOH labels are unchanged at 21,228 before / 11,406 ambiguous); loss labels went from 17,286 before / 23,097 after / 4,899 ambiguous to 17,286 / 20,149 / 7,847 (losses with total copy number 4 or more are now ambiguous). In the 24 paths the gain tiers went from **657 before / 265 after to 15 before / 835 after**; loss tiers from 217 / 710 to 249 / 629; LOH tiers unchanged (892 before, none after: by rule construction LOH is never labelled after). 65 events in built paths were ties and now have no tier (113 across all types). OV's after tier, which held three gains (5p, 21q, 22q) and losses, now holds 36 gains, so OV primaries can have a non-empty "what comes next" list.

## Validation registry — APPROVED by Harry 2026-11-21 (Task 12)

**Status: APPROVED by Harry on 2026-11-21, as drafted (marks, keys and outcome wording together), before any check was run on real data.** The 3:1/3:0 column explanation was corrected (6db7433) before approval; no mark changed. Every pass mark here is written
before any result exists, so it cannot be tuned to the results. The machine-readable copy is
`src/onca/data/evolution_checks.json` (`approval_commit: 7bd4ee3`). Once
approved, marks are never changed after results are seen; failures are shown, never hidden.

**Correction note (2026-11-28; the frozen JSON is not edited).** The registry field
`timing_check_draft_note` still says the packaged paths "were built with min_doubled 30 and are
rebuilt in Task 13". That sentence is historical. The paths were rebuilt on 2026-11-28 with the
approved minimum of 40 doubled tumours (version 2026-11-28.1), then rebuilt again the same day
under the doubled-genome label rule (version 2026-11-28.2; see "TCGA cancer-type paths" and the
2026-11-28 results below). No mark, threshold or wording in the registry changed.

**Your decisions of 2026-11-21 on the first draft (d517ad4), now written in:** (1) pooled timing
as PCAWG did it, with the SNV-weighted mean only as a per-tumour fallback when pooling fails;
(2) the per-state column rule, and check 1's "partly circular" framing stated wherever its
result appears; (3) check 1 mark 0.80 / κ 0.60; (4) minimum cohort 40 (KICH and PCPG lose their
paths); (5) driver amplifications deferred this stage, shown as "not yet added"; (6) check 3a
sample 500; (7) the 3a one-sided share ≤ 0.15 is a gate; (8) the user-facing wording of every
check outcome is drafted below ("Outcome wording") so marks and wording are approved together.

### How to read this section

- **Agreement** = the share of items where Onca and the reference give the same answer.
- **Cohen's kappa (κ)** = agreement corrected for the agreement you would get by luck. If 90% of
  arms have no LOH, two callers that both always say "no LOH" agree 90% of the time while
  knowing nothing; κ for them is 0. κ = 1 is perfect, 0 is chance level. A common (but
  opinion-based) reading, Landis & Koch 1977, calls 0.61–0.80 "substantial" and 0.81–1.00
  "almost perfect" (checked in secondary sources, not in the 1977 paper itself).
- **Wilson interval** = the 95% range a measured share would plausibly fall in if the study were
  repeated. It shrinks as n grows. It is used here to choose sample-size floors.
- **One-sided permutation p-value** = shuffle the data in a way that destroys the effect being
  tested, many times, and count how often the shuffled data look at least as good as the real
  data. p < 0.05 means fewer than 1 in 20 shuffles did.
- **Basis** of each mark: *published bar* (a bar already registered for Onca or taken from a
  paper), *Onca rule of thumb* (no paper gives a mark; the reasoning is stated), or *reported
  only* (shown, never decides pass/fail).
- A check with too few items is recorded as **"not enough data"**: not a pass, not a fail. The
  feature stays "not validated" / "exploratory".

### Summary table

| Check | Question in plain words | Statistic | Pass mark | Basis | n needed |
|---|---|---|---|---|---|
| 0 | Does Onca's per-arm LOH call match LOH recounted from ABSOLUTE? | agreement **and** κ, arms called by both | ≥ 0.85 **and** ≥ 0.70 | published bar (Onca arm-call row vs Taylor 2018) | ≥ 100 tumours |
| 1 | Do Onca's before/after labels for arm **gains** match mutation-based timing? | agreement **and** κ, gains both sides label clearly | ≥ 0.80 **and** ≥ 0.60 | Onca rule of thumb (approved mark) | ≥ 100 events, ≥ 20 tumours, ≥ 10 per mutation-timing class |
| 1 (LOH) | Same for copy-neutral LOH | as above | **reported only** | your decision 2026-11-21 (4) | — |
| 2 | Do the path's before-tier (and after-tier) events mostly fall on the same side by mutation timing? | share of tier events whose mutation-timing majority matches, pooled, each tier | ≥ 0.70 **and** sign test p < 0.05, each tier | Onca rule of thumb | ≥ 10 events per tier |
| 3 | Does a relapse gain the events Onca predicted for its own primary more than other patients' predictions? | hit rate vs cross-patient shuffle within cancer type | one-sided p < 0.05 | Onca rule of thumb; null chosen by you | ≥ 20 shuffle-informative pairs; **3a must pass** |
| 3a | Does Onca read the same tumour the same way from GDC hg38 and from the hg19 cohort? | doubling agreement and κ; event agreement and κ (absent/before/after/ambiguous); one-sided event share | ≥ 0.90, ≥ 0.80; ≥ 0.85, ≥ 0.70; ≤ 0.15 each way (all gates) | Onca rule of thumb tied to existing bars | ≥ 100 tumours (doubled on both sides for event gates); sample 500 |
| min cohort | How many doubled TCGA tumours a cancer type needs for a path | count | ≥ 40 (decided) | Onca rule of thumb (Wilson arithmetic) | — |
| drivers | Recurrent driver amplifications on the path | — | **deferred: "not yet added"** | your decision 5 | — |

### Check 0 — per-arm LOH vs ABSOLUTE

- **Question:** when Onca says an arm has lost one parental copy (LOH), does an independent
  caller (ABSOLUTE, its own segments and allele copy numbers) say the same?
- **Statistic:** agreement and κ over (tumour, arm) pairs called by both (loh / no_loh); arms
  "not called" on either side are excluded and counted. Also reported: the same on tumours where
  Onca and ABSOLUTE agree on doubling.
- **Pass mark:** agreement ≥ 0.85 **and** κ ≥ 0.70. **Source:** the arm-call bar already
  registered for Onca (`docs/validation/concordance-thresholds.md`, M1a+ table, "Arm calls"
  row; Onca achieved 0.926 / κ 0.845 vs Taylor 2018). Same kind of call (one category per arm,
  Onca vs another caller), so the bar is reused unchanged.
- **n:** ≥ 100 tumours (a floor; about 9,000 are expected).
- **On fail:** per-arm LOH is shown "not validated" and never counts toward placement.

### Check 1 — labels vs mutation-based timing (the bonus result)

- **Question:** Onca labels a gained arm "before doubling" or "after doubling" from copy number
  alone. A different method — MutationTimeR (Gerstung 2020), which reads the variant allele
  fractions of SNVs — also times the gain. Do they agree? This is independent because Onca's
  labels never use mutations.
- **Statistic:** agreement and κ over gain events that **both** sides label clearly; ambiguous
  labels on either side are excluded and counted. Counts clear labels regardless of validated
  status (your decision 2026-11-21 (2)).
- **Pass mark (gains):** agreement ≥ 0.80 **and** κ ≥ 0.60 (approved 2026-11-21). **Onca rule of
  thumb.** No paper has
  published how often copy-number-only timing agrees with SNV timing (research report, "Open
  truth sets" section; this is the gap Onca fills). Reasoning: at most one clear label in five
  contradicted; a little below the arm-call bar (0.85 / 0.70) because (a) the truth is noisy on
  exome data, (b) GRITIC (Baker 2024, PMC7616501, Results, "Non-parsimony is common in WGD
  tumour gain evolution") found 29.8% of posterior probability on gained segments of doubled
  tumours on non-parsimonious routes, so perfect agreement is not expected; κ 0.60 is the
  lower edge of "substantial". At n = 100 and 0.80, the 95% Wilson interval is 0.71–0.87.
- **n:** ≥ 100 clear gain events from ≥ 20 tumours, with ≥ 10 events in each mutation-timing
  class (κ is meaningless if one class is nearly empty). Below that: "not enough data".
- **Copy-neutral LOH: reported, not counted;** LOH timing stays not validated (your decision 4).
  Reason found in MutationTimeR's code (function `piToTime`, pinned commit `e4e266a`): for a
  2:0 segment the only duplication it times is the duplication of the retained allele, which in
  a doubled tumour **is the doubling**. So the "LOH time" it returns is the doubling time and
  says nothing about when the LOH happened. In the pooled pass, 2:0 (major 2) is never timed:
  those arms appear as `major_not_timed`, and only their counts are reported.
- **On fail:** gain timing stays "not validated"; gains do not count toward placement.
- **Honest caveat — partly by construction.** For the states that decide Onca's labels,
  MutationTimeR's own model assumes the same route as Onca's parsimony rule: it times 4:2 as
  1:1 → 2:1 → 4:2 (gain, then doubling) and 3:2 as 1:1 → 2:2 → 3:2 (doubling, then gain)
  (code comments "Hotfix for 4+2 / 3+2 regions" in `piToTime`; the README grades these `**`,
  "need certain assumptions about their temporal sequence"). So the check does **not** test
  whether the route is right (only GRITIC on whole genomes can); it tests whether the SNVs place
  the gain clearly on the side of the tumour's doubling time that the label says. Disagreements
  will mostly show up as "ambiguous" rather than as the opposite label. That is why ambiguity
  shares are always reported next to agreement. **This framing (accepted 2026-11-21) is stated
  wherever check 1's or check 2's result appears** — in this file, in the validation-status
  evidence, and in every user-facing sentence (see "Outcome wording").

#### Check 1 inputs

- **Minimum clonal SNVs per arm: 20.** *Verified:* GRITIC (Baker 2024, PMC7616501, Discussion):
  "we focus on segments with no more than 500 possible routes and at least 20 SNVs". Also
  verified in the PCAWG analysis code (gerstung-lab/PCAWG-11, `code/PCAWG-functions.R`,
  `findMainCluster`): only segments with `n.snv_mnv > 20` are used to find the doubling time.
  Both apply 20 to one segment of whole-genome data; here it applies to the arm's **pooled**
  segment (below), the same statistical use (about 20 mutations to estimate the ratio of
  duplicated to single-copy mutations). On MC3 the count is approximate (see "'Clonal SNVs' is
  approximate" below).
- **Minimum reads per clonal copy: 5 (new).** *Verified:* GRITIC Methods, Data Collection: "Only
  samples with a number of reads per clonal copy of at least five were considered". Computed per
  tumour from median MC3 depth, purity and ploidy: depth × purity / (purity × ploidy +
  2 × (1 − purity)). Tumours below are excluded and counted.
- **Minimum clonal SNVs for the doubling time: 20** (same floor, on the pooled 2:2 segment). Not
  100: PCAWG's `> 100` (in `computeWgdParamDeam`) is for CpG>TpG-only real-time estimates, a
  different purpose.
- **Arm coverage ≥ 0.5, dominant state ≥ 0.8 of the arm** (unchanged; mirror Onca's own labels).
- **Doubling time — what PCAWG actually did (verified from code, not from paper text).** The
  paper's Methods give the 2+2 formula T = 2n₂/(2n₂ + n₁) (n₂ = mutations on both copies, n₁ = on
  one) and send details to Supplementary Information sections 2 and 5, which I could not
  retrieve. The PCAWG code (`PCAWG-final.R`, `computeWgdParamDeam`; `PCAWG-functions.R`,
  `findMainCluster`) does: (1) find the main cluster of segment times (the time covered by the
  largest genome length of segment intervals, using segments with > 20 SNVs); (2) keep segments
  whose interval includes it; (3) **pool** the mutations of all major-copy-2 segments of each
  state (2:2, 2:1, 2:0) into one merged segment and time it once. So the PCAWG doubling time is
  a **pooled** estimate, not a median of segment times. The plan's draft "median of 2:2
  segments" was not PCAWG's definition.
- **Doubling time (decided): pool all 2:2 SNVs into one segment and time it once with
  MutationTimeR** (`timing_wgd_time_method: pooled_2_2`). Differences from PCAWG, stated: all
  SNVs, not only CpG>TpG (the CpG restriction is for the real-time clock); no main-cluster
  filter (exome segments rarely reach 20 SNVs, so the cluster cannot be found reliably); 2:2
  only. Its interval comes straight from MutationTimeR and narrows honestly with more SNVs.
  Rejected: unweighted median (a segment with 2 SNVs gets the same vote as one with 60, and its
  time is mostly noise); "median lo .. median up" (not the interval of any estimate).
  **Fallback only when pooling fails for a tumour** (`timing_pooling_fallback: snv_weighted`):
  SNV-weighted mean of 2:2 segment times and bounds, the row marked `wgd_method = weighted_mean_fallback`, counted and
  reported separately; it is a heuristic.
- **Arm time (decided): pool the arm's dominant-state SNVs into one segment and time it once**
  (`timing_arm_time_method: pooled_arm_state`). The ≥ 20 rule then applies to that pooled
  segment, as GRITIC applies it to a segment. Rejected: the SNV-weighted mean of segment bounds
  (the first-draft code; averaging interval ends is not the interval of any estimate and ignores that
  pooling narrows the uncertainty); the stricter "every segment on the same side" rule (on exome
  data almost no segment has enough SNVs, so nearly everything becomes ambiguous). Fallback,
  only when pooling fails: the current weighted mean, marked `time_method = weighted_mean_fallback` and counted.
- **Which MutationTimeR column times the gain — per state (verified in `piToTime`; rule
  approved 2026-11-21).**
  `time` is the time of the **first** duplication on the segment, `time.2nd` the (cumulative)
  time of the **second**:

  | Dominant state | MutationTimeR route | `time` = | `time.2nd` = | Column used | Onca label |
  |---|---|---|---|---|---|
  | 2:2 | 1:1 → 2:2 | the doubling | — | (doubling time) | not a gain |
  | 2:0, 2:1 | one duplication | the doubling | — | not timed ("only the doubling") | not gains |
  | 3:2 | 1:1 → 2:2 → 3:2 (doubling, then gain; route assumed in `piToTime`) | the doubling | the gain | **`time_2nd`** | after |
  | 3:1, 3:0 | no route assumed by MutationTimeR (no transform or route label) | the first duplication | the last duplication | **`time_2nd`** | after |
  | 4:2 | 1:1 → 2:1 → 4:2 | the gain | the doubling | **`time`** | before |
  | 4:0 | 1:1 → 2:0 → 4:0 | the first duplication | the doubling | **`time`** | before (LOH kind) |
  | 4:4 | 1:1 → 2:2 → 4:4 | the first doubling | — | **`time`** | before |
  | 4:1, 4:3 | not uniquely timed | first gain | — / NA | `time` (Onca says ambiguous anyway) | ambiguous |
  | major ≥ 5 | not timed (MutationTimeR type NA for major > 4 with minor ≥ 2) | — | — | excluded | — |

  **3:1 and 3:0 (checked 2026-11-21 in the MutationTimeR 1.0.2 source and a synthetic run):**
  MutationTimeR times the first and the last duplication of the major allele without assuming
  which was the doubling. Under Onca's parsimonious route for a doubled tumour (e.g. 1:1 → 2:2 →
  2:1 → 3:1) the last duplication is the gain, so `time_2nd` times the gain. If the true history
  was different (e.g. a gain before doubling followed by losses), the last duplication is the
  doubling itself, `time_2nd` falls on the doubling interval and the arm comes out ambiguous,
  not as the opposite label. For these two states MutationTimeR does not share Onca's route
  assumption, so the "partly circular" caveat applies less to them than to 3:2 and 4:2. In the
  synthetic run `time_2nd` separated early (mostly single-copy SNVs) from late (mostly two-copy
  SNVs) gains in all three major-3 states (e.g. 3:1: 0.28 vs 1.0), and `time` is 0 when no SNV
  sits on all three copies — another reason it is not used for major 3.
  Rule (`timing_gain_column_by_major`): **major 3 → `time_2nd`; major 4 → `time`; others
  excluded and counted.** It uses the copy-number state (the same ASCAT input both sides see),
  never Onca's label. The first-draft script used `time` for every state, which put every 3:x gain
  at the doubling time (so ambiguous); fixed in 8921d86.
- **Interval rule (unchanged):** arm interval entirely below the doubling interval → before;
  entirely above → after; overlapping or touching → ambiguous.
- **Exome sparsity caveat.** MC3 is whole-exome: roughly 1–2% of the genome. At typical TCGA
  burdens (a few mutations per megabase) an arm holds far fewer than 20 coding SNVs, so most
  arms of most tumours will not qualify. Qualifying tumours will be mostly high-burden types
  (e.g. UCEC, SKCM, LUSC, LUAD, BLCA, STAD, COAD), so check 1's result speaks for those and may
  not carry to low-burden types. The run must report qualifying tumours by cancer type and their
  mutation counts against all doubled tumours. MutationTimeR also widens the interval of
  low-count segments (pseudo-count 5 in `mtToTime`), which increases ambiguity — honestly.
- **"Clonal SNVs" is approximate (pooled-pass review).** MC3 carries no subclonal clustering, so
  the pooled run uses one clonal cluster at the tumour's purity. The "≥ 20 clonal SNVs" count is
  really the SNVs that receive a timing posterior; subclonal SNVs cannot be separated and are
  forced to multiplicity 1, which adds late-looking mutations and **biases times late** (towards
  "after"). This is stated in the check 1 wording (the late-bias sentence).
- **Sex chromosomes:** in male tumours chrX and chrY are left out of the pools, because
  MutationTimeR's sex handling cannot apply to a pooled synthetic contig. Onca's arm labels are
  autosomal anyway.
- **κ undefined:** if either method puts every clearly timed gain in one class, κ cannot be
  computed; the outcome is `kappa_undefined` — not passed, with its own wording (below).

### Check 2 — tiers vs mutation-based timing

- **Question:** Onca's TCGA path says "event X is mostly before doubling in cancer type Y". Is it
  mostly before doubling by mutation timing too? Now also asked the other way for after-tier
  events, so a timer that called everything "before" cannot pass.
- **Statistic:** pooled over cancer types with ≥ 10 qualifying tumours; for each tier event with
  ≥ 5 tumours labelled clearly by mutation timing, does the mutation-timing majority (strictly
  more before than after, or the reverse) match the tier? Share of matching events, per tier.
- **Pass mark:** each tier ≥ 0.70 **and** a one-sided sign test vs 0.5 at p < 0.05 (with 10
  events this needs 9 of 10; with 20, 15 of 20). **Onca rule of thumb.** Gerstung 2020 shows
  cohort timing distributions (Fig. 1c) but no mark for this comparison. Chance is about 0.5;
  0.70 leaves a margin; the sign test stops a handful of events passing by luck.
- **n:** ≥ 10 events per tier, pooled. Per-type figures reported only.
- **Note:** check 2 re-uses check 1's data aggregated to the cohort level, so it is not
  independent of check 1. Gain events only (LOH reported). The sign-test p is approximate:
  events within a cancer type share tumours, so they are not fully independent.
- **On fail:** tiers shown as "not confirmed by mutation timing".

### Check 3 — "what comes next" vs TCGA primary–relapse pairs

- **Question:** for a patient with a primary and a recurrence, did the recurrence gain the events
  Onca predicted for that primary — more often than it gained events predicted for **other**
  patients of the same cancer type?
- **Statistic:** hit rate (recurrence gained ≥ 1 of the primary's top-5 next events) vs the
  **cross-patient shuffle within cancer type** (your decision 1): recurrences are shuffled
  across primaries of the same type, 1,000 times (seed 2026); one-sided permutation p. Events
  counted: all clear labels (`--include-unvalidated`, your decision 2). Gains in the recurrence
  count whatever their label (after-only reported).
- **Pass mark:** p < 0.05. **Onca rule of thumb** (conventional bar; spec 4.6 item 4).
- **Single-pair cancer types (decided here):** a pair alone in its type can only be "shuffled"
  with itself, so it adds the same hit to the real rate and to every shuffled rate. It cannot
  change p, but it inflates n. So **n and the headline hit rate count only pairs in cancer types
  with ≥ 2 usable pairs** ("shuffle-informative pairs"); single-pair types are reported
  separately.
- **n:** ≥ 20 shuffle-informative pairs. GDC has 51 open primary+recurrent pairs (GBM 13, LGG 14,
  OV 16, others ≤ 2) before exclusions (doubled, placed primary; doubled recurrence; QC; high
  ploidy). GBM and LGG double less often, so **"not enough pairs" is a likely outcome**; check 3
  then stays exploratory, which is acceptable and honest.
- **Training-cohort overlap (decided here): included in the headline; the figure without them is
  reported.** Nearly every pair's primary is in the TCGA hg19 cohort the paths were built from,
  so excluding them would leave almost no pairs. The leak is small: the patient's own primary is
  one tumour among the type's doubled tumours (≤ 1/40 = 2.5% at the minimum cohort; GBM 167,
  LGG 137, OV 370), and the recurrences were never in the cohort.
  *Correction, 2026-12-24: one recurrence was. For TCGA-61-1916 the cohort holds the recurrence
  (02A), not the primary (01A). Recounted over all 51 pairs, it is the only one. The pair was
  excluded from check 3 (its primary is not doubled), so no result changes. The script matches the
  cohort by patient, so its `in_reference` column cannot tell the two cases apart.*
- **Requires check 3a.** Check 3 runs Onca on GDC hg38 segments with Onca's own ploidy, but the
  paths come from hg19 with ASCAT's ploidy. If the two readings of the same tumour differ, the
  predictions are not the ones the path would make. So **check 3 can pass only if 3a passes**;
  otherwise its result is shown as "not interpretable (GDC and hg19 readings differ)".
- **Reported only:** random-from-pool baseline (ranking only), outside-top-5 gain rate, after-only
  hit rate, per type, hit rate without cohort patients.
- **On fail:** "what comes next" stays exploratory.

### Check 3a — source concordance (GDC hg38 vs hg19 cohort)

Built in parallel (`scripts/validation/source_concordance.py`); the script reads these marks
from the registry by id.

- **Question:** read the same TCGA primary two ways — from GDC hg38 ASCAT2 segments (Onca
  estimates ploidy) and from the hg19 ASCAT cohort (ASCAT purity and ploidy supplied). Same
  doubling call? Same arm events with the same labels?
- **Doubling call:** agreement ≥ **0.90** **and** κ ≥ **0.80** (S1: gate on κ too — about half of
  TCGA primaries are doubled, so κ is informative and stops a one-class sample passing).
  Reasoning: same caller family on the same tumour, so this is like the M1a WGD-vs-ASCAT check
  (bar 0.90, result 0.996), not the cross-caller ABSOLUTE check (bar 0.85); Bielski 2018's 99%
  same-caller cross-platform concordance is the ceiling. S4: the flip rate is 1 − agreement, so
  ≤ 10% of tumours may flip between "placed" and "no doubling"; the direction of flips is
  reported, not separately gated.
- **Events (S2, S3):** in tumours both sources call doubled, every (tumour, arm, kind) cell for
  gain and copy-neutral LOH, with **four categories: absent / before / after / ambiguous**.
  Agreement ≥ **0.85** and κ ≥ **0.70** (the registered arm-call bar). Why the union with
  "absent" (the reviewer's preference, agreed): check 3 depends on whether an event is present
  and clearly labelled, so presence and ambiguity must count; dropping them would hide exactly
  the differences that move check 3. Ambiguous vs clear counts as disagreement (S3); no separate
  cap on the ambiguous share (reported). Are the arm-call marks right for this quantity? They
  were set for a cross-caller per-arm call, so for the same caller they are lenient; they are
  used as a floor because they are Onca's registered bar for a per-arm categorical call.
  Co-labelled-only agreement is reported.
- **One-sided events (S2), a gate (approved 2026-11-21):** events present on one side only, each
  direction, ≤ **0.15** of events present on either side. A one-sided excess would change which events the primary
  "lacks" and so the prediction pool, even if κ looks fine.
- **Ploidy propagates.** Gain/loss arm calls are relative to ploidy, and the GDC side uses Onca's
  segment-weighted ploidy while hg19 uses ASCAT's. Ploidy disagreement therefore flows into the
  event figures; the script reports source and estimator effects separately.
- **S5:** high-ploidy and QC exclusions on one side only are reported, not gated (too few: 9
  high-ploidy tumours in the whole cohort).
- **S6, n:** ≥ 100 compared tumours for the doubling gates; ≥ 100 tumours **doubled on both
  sides** for the event gates. At agreement 0.90 and n = 100 the Wilson interval is 0.83–0.95.
- **S7, sample 500 (decided 2026-11-21):** the committed 300 (≤ 30 per type, relapse primaries
  first) are kept, and 200 more are added by the same seeded rule, chosen and committed before any
  comparison is run (`source_concordance_sample_size: 500`). With about 45% of TCGA primaries
  doubled, about 225 are expected doubled on both sides — comfortably above 100 for the event
  gates (at 0.85 and n = 225 the Wilson interval is about 0.80–0.89). Judgement stays **pooled
  only** (about 15 per type); per-type figures (GBM, LGG, OV first) are reported.
- **S8, failure pre-committed:** if 3a fails or has too few tumours, check 3 cannot pass and is
  shown as not interpretable; GDC readings are not used for any validated claim; **no
  calibration is fitted after seeing results**; the limitation is written up. 3a itself sets no
  feature to validated.

### Minimum doubled tumours per cancer type (a path is built only at or above it)

- **40 (decided 2026-11-21; was 30).** The "what comes next" fraction for an event is a share of the type's
  doubled tumours. The 95% Wilson interval of a 50% share (the widest case) is: n = 30 → 0.337
  wide; 35 → 0.315; 38 → 0.303; **39 → 0.299; 40 → 0.296**; 45 → 0.280; 50 → 0.267. Width
  ≤ 0.30 needs n ≥ 39; 40 is the round figure. **Onca rule of thumb** (why 0.30: a 50% event
  shown as "35–65%" still says "common"; any wider and the figure says little).
- **Effect on the paths (first draft built with 30; rebuilt 2026-11-28 with 40):** KICH (35 doubled) and PCPG (31) lost
  their paths; PAAD (42), UCS (42) and KIRP (44) keep theirs; 24 types have a path.
- The before/after fractions inside a path have smaller denominators (only tumours with the event
  and a clear label); they are always shown with their own interval and n.
- `timing_min_tumours_per_cancer_type` 10 and `timing_min_tumours_per_event` 5 stay (Onca rules
  of thumb: 5 clear tumours is the least that can show a 3-to-2 majority; check 2's sign test
  then decides).

### Driver amplification lists (Step 1) — DEFERRED this stage (decided 2026-11-21)

- **Decision:** `driver_amplifications` stays empty for this stage. Users are told plainly:
  **"Driver amplifications are not yet added to the evolution path."** (shown in the report,
  CLI, chat closing lines, figure and browser wherever the evolution notes appear, for any
  reading with events; `onca.evolution.display.DRIVERS_NOTE`). The facts below are kept for when
  the lists are added.
- Zack 2013 (doi 10.1038/ng.2760, PMC3966983) analysed **11 types** (bladder, breast,
  colorectal [colon + rectum combined], glioblastoma, head and neck, kidney clear cell, lung
  adeno, lung squamous, ovarian, endometrial, AML; 4,934 tumours). The **per-type** peak lists
  are in **Supplementary Table 3** (main text: "a median of 74 peak regions for each lineage …
  Supplementary Table 3") and Supplementary Fig. 3; pan-cancer peaks are in Supplementary
  Table 2.
- **Could not be read:** PMC serves supplements only to browsers (the scripted download and the
  Europe PMC supplementary-files API returned nothing usable), and Nature's page needs a login.
- **What the main text verifies (pan-cancer, not per type):** seven of the top ten amplified
  regions contain CCND1, EGFR, MYC, ERBB2, CCNE1, MCL1, MDM2; lineage-only analyses add MET,
  CCND2, ERBB3, MYCN (types not named in the text). Fig. 3a shows per-lineage frequencies for the
  top ten peaks, but only as an image.
- **So `driver_amplifications` stays empty** (no driver events on any path), rather than applying
  a pan-cancer list to every type, which would be wrong (e.g. ERBB2 in GBM).
- Even when read, Zack covers only 11 of Onca's 26 path types (AML has no path; COAD and READ
  both map to Zack's combined colorectal lineage); ACC, CESC, ESCA, KICH, KIRP, LGG, LIHC,
  PAAD, PCPG, PRAD, SARC, SKCM, STAD, TGCT and UCS would need another published source.

### Registry keys for the implementers

Every key below is in `src/onca/data/evolution_checks.json` and typed in
`src/onca/evolution/registry.py` (`load_evolution_registry()`). Scripts read the key; they never
copy the value.

| Key | Value | Used by | Meaning |
|---|---|---|---|
| `timing_wgd_state` | `[2, 2]` | pooled timing, timing_check | state whose SNVs time the doubling |
| `timing_wgd_time_method` | `"pooled_2_2"` | timing_check | doubling time = the pooled 2:2 row |
| `timing_arm_time_method` | `"pooled_arm_state"` | timing_check | arm time = the pooled arm row |
| `timing_pooling_fallback` | `"snv_weighted"` | timing_check | only if pooling failed for a tumour: SNV-weighted mean of segment `time`/bounds, rows marked `time_method` / `wgd_method = weighted_mean_fallback`, counted and reported |
| `timing_gain_column_by_major` | `{"3": "time_2nd", "4": "time"}` | pooled timing, timing_check | column timing the gain, by dominant major copy number; other majors not timed (`major_not_timed`); missing `time_2nd` → `no_second_time` |
| `timing_min_clonal_snv_per_arm` | `20` | pooled timing | pooled arm needs ≥ 20 clonal SNVs |
| `timing_min_clonal_snv_wgd_time` | `20` | pooled timing | pooled 2:2 needs ≥ 20 clonal SNVs |
| `timing_min_reads_per_clonal_copy` | `5.0` | pooled timing | tumour filter (GRITIC) |
| `timing_min_arm_coverage` | `0.5` | pooled timing, timing_check | arm coverage floor |
| `arm_state_dominant_fraction` | `0.8` | pooled timing, timing_check | dominant-state floor |
| `check1_min_tumours` | `20` | timing_check check 1 | clear gain events must come from ≥ 20 tumours |
| `check1_min_events_per_class` | `10` | timing_check check 1 | κ judged only with ≥ 10 events per mutation-timing class |
| `check2_sign_test_alpha` | `0.05` | timing_check check 2 | one-sided sign test vs 0.5, each tier |
| `timing_min_tumours_per_cancer_type` | `10` | timing_check check 2 | type qualifies for check 2 |
| `timing_min_tumours_per_event` | `5` | timing_check check 2 | event evaluated in check 2 |
| `min_doubled_per_cancer_type` | `40` | build_evolution_paths | path built at or above |
| `high_ploidy` | `5.5` | paths, relapse, 3a | exclusion above |
| `check3_min_pairs_per_cancer_type_for_shuffle` | `2` | relapse_next_events | shuffle-informative pairs |
| `source_concordance_sample_size` | `500` | source_concordance | 300 committed + 200 by the same seeded rule |
| `checks[]` (by `id`) | `min_value` / `max_value` / `min_n` / `requires` | every check, the runner | the pass marks above |
| `check_outcomes[]` (by `group`, `outcome`) | `evidence`, `user_text` | the runner, validation_status.json | the approved wording below |
| `driver_amplifications` | `{}` | reading, display | deferred: "not yet added" |

Check 1 gate entries: `timing_gain_agreement` (min 0.80, min_n 100) and `timing_gain_kappa`
(min 0.60); n conditions: ≥ 100 clear events, ≥ 20 tumours, ≥ 10 per mutation-timing class.
Check 2: `tiers_before_majority`, `tiers_after_majority` (min 0.70, min_n 10, sign test
p < 0.05). Check 3: `next_events_vs_relapse_shuffle` (max_value 0.05 on p, min_n 20,
requires `3a`). Check 3a: `source_concordance_wgd_agreement` 0.90, `_wgd_kappa` 0.80,
`_event_agreement` 0.85, `_event_kappa` 0.70, `_one_sided_events` max 0.15, `_min_tumours` 100.

### Required code changes before the run

Status on 2026-11-21: items 1–3 are done — the pooled pass
(`scripts/validation/mutation_timing_pooled.R` / `.py`, commit bf1a4d9; the per-segment pass is
untouched and serves the fallback) and the `timing_check.py` changes (commit 8921d86, which reads
the keys in the table above and the check ids `timing_gain_agreement`, `timing_gain_kappa`,
`tiers_before_majority`, `tiers_after_majority`). Items 4–6 are done in d0fddd6 (relapse
registry wiring, four-category source concordance on 500, verdict runner). A review fix round
followed: non-finite statistics are judged undefined, never pass (f334d4e); statistics of a
not-interpretable group are recorded "not checked" with "requires <id> to pass", an undefined kappa
outside check 1 is `kappa_undefined` ("all one class") and not "too few tumours", and wording is
chosen by (group, outcome) with an explicit "no wording row" note when none exists (1cde92b);
zero or few relapse pairs read as not enough pairs and `evaluable` is judged on shuffle-informative
pairs only (f0586bc); a failing agreement is reported before an undefined kappa in the check-1
verdict (2c45257); the R-backed gain tests check early against late times and interval bracketing
(0975862); tab/newline escapes in the pooled R script (3bac79a).

1. **Pooled timing (done, bf1a4d9):** one pooled 2:2 segment per tumour and one pooled
   dominant-state segment per arm, timed once by MutationTimeR, `n.boot` 200.
2. **Reads per clonal copy filter (done, bf1a4d9).**
3. **`scripts/validation/timing_check.py` (done, 8921d86):**
   - read the pooled table; `_wgd_time` and `_arm_timing` per `timing_wgd_time_method` /
     `timing_arm_time_method`, with `timing_pooling_fallback` only for tumours whose pooling
     failed (flagged and counted);
   - column by `timing_gain_column_by_major`; `major_not_timed` / `no_second_time` exclusions;
   - `check2`: after-tier direction, pooled share per tier, one-sided sign test, per type reported;
   - `check1`: ≥ 20 tumours / ≥ 10 per class, Wilson intervals, qualifying tumours by type with
     mutation counts; the circular sentence in the summary;
   - tests for each.
4. **`scripts/validation/relapse_next_events.py` (done, d0fddd6):** pair floor from `min_n` of
   `next_events_vs_relapse_shuffle` and `check3_min_pairs_per_cancer_type_for_shuffle` instead of
   `MIN_USABLE_PAIRS_DRAFT`; headline hit rate, shuffle null and `enough_pairs` on
   shuffle-informative pairs; single-pair types reported separately.
5. **`scripts/validation/source_concordance.py` (done, d0fddd6):** gate on the union with
   absent/before/after/ambiguous categories (round 2 already reports it); one-sided shares as a
   gate; event n on tumours doubled on both sides; sample extended to
   `source_concordance_sample_size` (500) by the same seeded rule before any comparison.
6. **Runner (done, d0fddd6; review fixes above):** reads every `counts_toward_status` entry (`min_value` / `max_value` /
   `min_n` / `requires`), decides pass / fail / not enough data / not interpretable / not
   evaluable per group, fills the matching `check_outcomes` wording, and writes the
   validation-status entries.

### Outcome wording (drafted for approval with the marks)

What users and the validation-status file will say for each outcome. `{name}` is filled from the
check's result (shares and κ to 2 decimals). The exact strings live in `check_outcomes` in the
registry; they are copied here for reading. Tone follows Onca's existing notes ("This method has
not yet passed its pre-registered validation", "Research inference, not treatment advice."):
plain, says what was checked against what, never more than the evidence.

The circular sentence used for checks 1 and 2 is: *"Partly circular: the mutation-timing model
assumes the same order of events as Onca's rule, so it confirms which side of doubling a gain
falls on, not that the simplest history is the true one."*

**Check 0 → `evolution.arm_loh`**
- Pass: "Per-arm LOH calls are validated: they matched an independent caller (ABSOLUTE) on
  {agreement} of arms (kappa {kappa}; {n_tumours} TCGA tumours) (see …)."
- Fail: "Per-arm LOH calls are not validated: they matched an independent caller (ABSOLUTE) on
  {agreement} of arms (kappa {kappa}), below the pre-registered bar (0.85 and 0.70). LOH events
  are shown but do not count toward the path (see …)."
- Not enough data: "Per-arm LOH calls are not validated: too few tumours could be compared with an
  independent caller ({n_tumours}; 100 needed) (see …)."

**Check 1 → `evolution.timing.gain`**
- Pass: "Before/after-doubling labels for arm gains are validated against mutation-based timing
  (MutationTimeR on TCGA exome mutations): they agreed on {agreement} of {n_events} gains in
  {n_tumours} tumours (kappa {kappa}). *[circular sentence]* Most tumours that could be timed
  were high-mutation cancers. *[late-bias sentence]* (see …)"
- Fail: "Before/after-doubling labels for arm gains are not validated: they agreed with
  mutation-based timing on {agreement} of {n_events} gains (kappa {kappa}), below the
  pre-registered bar (0.80 and 0.60). Gain labels are shown but do not count toward the path.
  *[circular sentence]* Most tumours that could be timed were high-mutation cancers.
  *[late-bias sentence]* (see …)"
- Not enough data: "Before/after-doubling labels for arm gains are not validated: exome mutations
  timed too few gains clearly ({n_events}; 100 from at least 20 tumours needed). *[circular
  sentence]* (see …)"
- Kappa undefined (`kappa_undefined`; not passed): "Before/after-doubling labels for arm gains
  are not validated: every clearly timed gain fell on the same side of doubling for one of the
  two methods, so agreement could not be told apart from chance. *[circular sentence]* (see …)"
- The late-bias sentence: *"The mutation data carry no subclone information, so some later
  mutations are counted as early-clonal copies of one, which can make gains look later than they
  are."*
- Copy-neutral LOH, always (`evolution.timing.cnloh`): "Timing of copy-neutral LOH is not
  validated: mutation-based timing of these arms measures the doubling itself, not the LOH, so no
  independent check exists yet (see …)."

**Check 2 → no status key (shown with the path's tiers)**
- Pass: "The before/after-doubling tiers of the TCGA paths matched mutation-based timing for
  {share_before} of before-doubling and {share_after} of after-doubling events that could be
  timed. This uses the same partly circular comparison as the gain-timing check (see …)."
- Fail: "The before/after-doubling tiers of the TCGA paths were not confirmed by mutation-based
  timing ({share_before} of before-doubling and {share_after} of after-doubling events matched;
  0.70 each needed). This uses the same partly circular comparison as the gain-timing check
  (see …)."
- Not enough data: "The before/after-doubling tiers of the TCGA paths have not been checked
  against mutation-based timing: too few events could be timed from exome mutations. This uses
  the same partly circular comparison as the gain-timing check (see …)."

**Check 3 → `evolution.next_events`**
- Pass: "'What comes next' passed its relapse check: in {n_pairs} TCGA primary-relapse pairs,
  recurrences gained the events listed for their own primary more often than events listed for
  other patients of the same cancer type ({hit_rate} vs {null_mean}; p = {p}). It shows which
  events are common next in similar tumours; it is a research inference, not a prediction for
  this tumour (see …)."
- Fail: "'What comes next' is exploratory: in {n_pairs} TCGA primary-relapse pairs, recurrences
  did not gain the events listed for their own primary more often than other patients' events
  ({hit_rate} vs {null_mean}; p = {p}) (see …)."
- Not enough data: "'What comes next' is exploratory: too few TCGA primary-relapse pairs could be
  tested ({n_pairs}; 20 needed) (see …)."
- Not interpretable (3a did not pass): "'What comes next' is exploratory: its relapse check could
  not be interpreted, because Onca read the same tumours differently from the two TCGA data
  sources the check relies on (see …)."
- Not evaluable: "'What comes next' is exploratory: no recurrence had an event Onca could count,
  so the relapse check could not be scored (see …)."

**Check 3a → no status key (a gate for check 3)**
- Pass: "Onca read the same TCGA tumours consistently from both data sources (doubling call agreed
  for {wgd_agreement}; arm events for {event_agreement}) (see …)."
- Fail: "Onca read the same TCGA tumours differently from the two data sources (doubling call
  agreed for {wgd_agreement}; arm events for {event_agreement}), so the relapse check cannot be
  interpreted (see …)."
- Not enough data: "Too few TCGA tumours could be read from both data sources to check that they
  agree, so the relapse check cannot be interpreted (see …)."

"(see …)" is "(see docs/validation/evolution-checks.md)" in every string. Each outcome also has a
shorter technical `evidence` string (statistic, bar, n, and for checks 1–2 the circular sentence)
for `validation_status.json`.

**Separate from these:** the plan's literature context statements (e.g. Bielski 2018's doubling
hazard ratio) — `outcome_statements` in the registry — are still empty. No such statement is shown
to users until its figure has been read in the full paper.

### What was verified and what was not

| Item | Status | Where |
|---|---|---|
| GRITIC ≥ 20 SNVs per segment | verified (paper text) | Baker 2024, PMC7616501, Discussion |
| GRITIC ≥ 5 reads per clonal copy | verified (paper text) | Methods, Data Collection |
| GRITIC 29.8% non-parsimonious | verified (paper text) | Results |
| GRITIC data are whole-genome (WES not mentioned) | verified | Methods |
| PCAWG doubling time = pooled major-copy-2 mutations of WGD-compatible segments; > 20 SNVs per segment to find the cluster | verified (analysis code, not paper text) | gerstung-lab/PCAWG-11 `PCAWG-final.R`, `PCAWG-functions.R` |
| Gerstung 2020 2+2 formula T = 2n₂/(2n₂ + n₁) | verified (paper Methods) | Nature 578:122, Methods, "Timing of gains" |
| Gerstung 2020 Supplementary Information §2 / §5 wording | **not read** (not retrievable) | — |
| MutationTimeR `time` / `time.2nd` per state | verified (source at the pinned commit) | `R/MutationTime.R`, `piToTime`, `mtToTime` |
| MutationTimeR README on `**` gains | verified | GitHub README |
| Landis & Koch κ bands | secondary sources only | — |
| Zack 2013 per-type peaks | **not read** (supplement blocked); drivers deferred | Supplementary Table 3 |
| Literature context statements (plan Step 3, `outcome_statements`) | **not done**; nothing shown until verified | — |

### Still open for you

1. **Approve the registry as a whole** (marks, keys and the outcome wording above). Nothing in
   Task 13 starts before that.
2. **Literature context statements** (`outcome_statements`, e.g. Bielski 2018 doubling HR): a
   separate verification step before they can be shown; until then none appear.

## Results — 2026-11-28, after the doubled-genome label-rule correction (registry approval 7bd4ee3)

Why re-run: the final review found that arm gain/loss calls are made against round(ploidy), so in
doubled tumours the doubled genome itself (2:2) was labelled a "before" gain and 4:0 arms were
labelled "before" gains (Harry's decision 2026-11-28: time against the doubled genome; see the
methods log and the paths section above). Check 1 counted 4:0 arms as major-4 gains, so its n
could change. Re-run with the frozen registry (no mark, threshold or wording changed), in order:
`python -m scripts.validation.build_evolution_paths` (full build, version 2026-11-28.2),
`python -m scripts.validation.timing_check` (checks 1 and 2, existing pooled MutationTimeR
outputs; MutationTimeR was not re-run), `python -m scripts.validation.source_concordance` (3a),
`python -m scripts.validation.relapse_next_events --source-concordance
~/onca-data/validation/source_concordance/source_concordance_summary.json` (3), then
`python -m scripts.validation.evolution_verdicts`. Check 0 does not depend on labels and was not
re-run (its 2026-11-21 summary was read by the runner unchanged). Previous outputs are kept beside
the new ones as `*.pre_c1_20261128.*` in `~/onca-data/validation/`.

| Check | Outcome (was 2026-11-21) | Result now (was) | Mark |
|---|---|---|---|
| 0 per-arm LOH vs ABSOLUTE | **pass** (pass) | not re-run: 0.986, κ 0.947 (8,500 tumours) | ≥ 0.85, ≥ 0.70 |
| 1 gain labels vs MutationTimeR | **not enough data** (pass) | agreement 0.955 (Wilson 0.89–0.98), κ 0.900; **89 events** from 66 tumours, 32 before / 57 after (was 0.96, κ 0.917, 100 events, 74 tumours, 43 / 57) | ≥ 0.80, ≥ 0.60; n ≥ 100 |
| 1 copy-neutral LOH | reported only | 43 events, all "before" on both sides (was 32) | — |
| 2 tiers vs mutation timing | **not enough data** (not enough data) | before tier 0 events, after tier 2 (was 1 and 3); 3 cancer types qualify (was 4) | ≥ 10 events per tier |
| 3 relapse "what comes next" | **not enough data** (not enough data) | 12 shuffle-informative pairs (unchanged); hit 1/12 vs shuffle mean 0.187, p 1.0 (was 2/12, 0.146, p 0.62); all 14 usable pairs now have a non-empty next-event pool (was 7; the 7 OV primaries now have one) | ≥ 20 pairs |
| 3a GDC hg38 vs hg19 | **pass** (pass) | doubling 0.960 / κ 0.920 (unchanged); events 0.964 / κ 0.895 (was 0.961 / 0.888); one-sided max 0.065 (unchanged to 2 d.p.) | ≥ 0.90/0.80; ≥ 0.85/0.70; ≤ 0.15 |

What changed and why:

- **Check 1 fell below its minimum n (89 of 100 clear events) and is now "not enough data".**
  The 11 events lost were all "before" gains: arms at 4:0-type states, which the corrected rule
  reads as copy-neutral LOH before doubling, not as gains (they now appear in the copy-neutral
  LOH row, 32 → 43). Agreement and κ on the remaining 89 stay well above the marks (0.955, κ
  0.900), but the pre-registered n floor decides: per the frozen registry,
  `evolution.timing.gain` is **no longer validated**. Nothing was adjusted to avoid this.
  Gains at 2:2 and 2:1 never entered check 1 (major 2 is not timed), so the check never tested
  the mislabelled states; the old validated badge on them was not supported by it.
- Status changes (copied from `evolution_verdicts.json`, `validation_status_entries`, into
  `src/onca/data/validation_status.json`): `evolution.timing.gain` true → **false** (two "not
  checked" counting entries, n 89 below 100; evidence string from the runner).
  `evolution.next_events` stays false (entries refreshed: p now 1.0, still 12 pairs).
  `evolution.arm_loh` unchanged and its entries not rewritten (check 0 was not re-run).
  `evolution.timing.cnloh` and `evolution.timing.loss` unchanged (false). Checks 2 and 3a have
  no status key.
- Consequence in the product: no gain label counts any more (gains are shown "not validated"),
  so placed lines count only events of validated kinds; with `evolution.timing.gain` false and
  copy-neutral LOH timing not validated, currently no arm event counts.

## Coverage addition 2026-12 (GDC open SNVs) — NOT PURSUED after the data gate

Design `docs/superpowers/specs/2026-12-02-onca-timing-coverage-design.md` (approved 1690af3,
amended fcb68b8); plan `docs/superpowers/plans/2026-12-02-onca-timing-coverage.md`. Aim: time the
doubled tumours that have no MC3 PASS SNVs from GDC's open masked aliquot MAFs (normal DNA only,
analyte `D`; amplified DNA `W`/`G`/`X` excluded; primary tumour `01`), to give check 1 more data.
Nothing was timed and no mark was touched; check 1 stays **not enough data (89/100)**.

Why the 825 had no timing (counted 2026-12-02): 441 are in MC3 with zero PASS SNVs (412 flagged
`wga`, amplified DNA; OV 210, BRCA 131), 384 are not in MC3.

Data gate (`scripts/validation/gdc_snvs.py`, listing 2026-12-02, 10,640 open WXS masked MAFs, not
truncated): 820 targets (QC-pass, doubled, not excluded, no MC3 PASS SNV) → **60 usable tumours**
(BRCA 18/162, COAD 18/66, OV 5/331, READ 5/36, LIHC 4/7, KIRC 3/46, GBM 0/75). Dropped: 462
amplified DNA, 12 not primary; the rest have no open WXS file. After the SNV rule and hg38 → hg19
liftover: 7,379 SNVs, **median 53 per tumour**; only 3 tumours have ≥ 500 SNVs (MC3 tumours that
gave a clear gain had a median of ~500–1,200). Expected clear check-1 events ≈ 0–3, against 11
needed, so the gate, timing and re-run were not built (Harry, 2026-12-02: "stop this stage here").

Found at the gate: GDC open masked MAFs have no `FILTER` column; the fetch tool reads `GDC_FILTER`
(empty = pass) instead, and every SNV already has ≥ 2 callers. Not approved as a rule, since
nothing was timed.

Conclusion: open exome data for TCGA is exhausted for gain timing. The next lever is whole-genome
truth (research item: open WGS somatic SNVs with VAF counts, allele-specific CN and purity).

## Check 1w — whole-genome gain timing (PCAWG open tier) — APPROVED by Harry 2026-12-03

**Status: APPROVED by Harry on 2026-12-03 (Task 4 human gate), before any SNV was timed.** He
approved everything as drafted except one choice: the sanity-gate mark is option (ii), ρ ≥ 0.70,
not the drafted 0.80. At approval no SNV had been given to MutationTimeR, no WGD-pool time
existed, and no Onca label had been compared with any timing. Everything below was written from
the data-gate counts (Tasks 1–3) and from reading the downloaded files. Items tagged "APPROVED
2026-12-03" were the items put to Harry. Nothing here changes after results exist.

Design: `docs/superpowers/specs/2026-12-02-onca-wgs-timing-check-design.md` (approved 2026-12-02).
Machine-readable copy: `src/onca/data/evolution_checks_addendum_wgs.json` (version
`2026-12-wgs.1`, `approval_commit: 5818048`). The frozen registry
`src/onca/data/evolution_checks.json` is **not edited** (byte-identical to main; a test checks its
sha256).

### What 1w asks

Check 1's question, asked again on a new and independent cohort: do Onca's copy-number-only
"before doubling" / "after doubling" labels for arm gains agree with mutation-based timing
(MutationTimeR, which reads SNV allele fractions)? Same code and same marks as check 1, and the
same method except one declared deviation: no SNV-weighted fallback (step 4). The cohort is the open ICGC part of PCAWG: whole genomes (not exomes), GRCh37, no TCGA donors.
Onca's labels never use mutations, so the two sides stay independent.

### Data gate counts (Tasks 1–3; no timing)

Source: `~/onca-data/validation/pcawg/cohort/cohort_counts.json` and
`evolution_labels_pcawg.tsv` (Tasks 2 and 3, commits affb36e and 2f60390).

- **Aliquots.** 1,950 ICGC aliquots with consensus copy number. All 1,950 have purity and SNVs.
  **1,830 kept, one per donor.** The other 120 are further aliquots of the same donors, not kept.
- **Which aliquot per donor.** The rule is: in the open timing table first, then a "Primary
  tumour*" specimen, then the smallest aliquot id. Every aliquot was in the timing table, so the
  first step never separated two aliquots. 1,768 donors had only one aliquot. 5 were decided by
  the primary-specimen step and 57 by the smallest id. That last choice is arbitrary but
  deterministic.
- **Exclusion and grey lists.** The exclusion list (176 donors, 6 WGS aliquots) matched **0** kept
  candidates: excluded donors are not in the open data. 48 grey-listed donors are kept and
  flagged.
- **Sex.** Known for all 1,830 (XY 1,088, XX 742), from the open donor clinical table.
- **Segments.** 13,507 segments with NA major/minor copy number were dropped. Every aliquot had
  at least one.
- **SNVs** (open consensus MAF, `Variant_Type == SNP`, both read counts present): 20,985,343 in
  the kept aliquots. Per aliquot: median 4,597.5, quartiles 2,058 and 9,905, minimum 21.
- **Onca labels** (same tools, QC and exclusions as the TCGA build). Onca calls 502 tumours
  doubled. 24 of them are excluded (QC fail 21, ploidy above 5.5: 3). **496 doubled tumours are
  usable, and all 496 have SNVs.** That second fact is true by construction: the cohort
  required SNVs. The stop rule needs 20, so it was **not triggered**.
  *Correction, 2026-12-24: the 24 exclusions are among all 1,830 tumours, not the 502 doubled ones.
  Recounted from the saved labels: 6 doubled tumours are excluded (QC fail 3, ploidy above 5.5: 3)
  and 18 not-doubled ones (all QC fail). 502 - 6 = 496, so the usable number is right and no result
  changes.*
- **Doubled and usable, by histology:** Panc-AdenoCa 94, Liver-HCC 63, Eso-AdenoCa 61,
  Breast-AdenoCa 48, Ovary-AdenoCa 46, Skin-Melanoma 38, CNS-Medullo 37, Bone-Osteosarc 26,
  Panc-Endocrine 24, Lymph-BNHL 11, Stomach-AdenoCa 10, Biliary-AdenoCa 9, Kidney-CCRCC 9,
  Prost-AdenoCa 8, Head-SCC 4, Breast-LobularCa 3, Breast-DCIS 2, CNS-PiloAstro 2, Bone-Epith 1.
- **Onca vs PCAWG doubling call** (all 1,830): they agree on 1,806 (both doubled 480, neither
  1,326). 22 are doubled by Onca only and 2 by PCAWG only.
- **Published WGD times (for the sanity gate).** 313 of the 496 have a published `WGD.time`. All
  313 have an age. Their `accel` values are 5x for 216, 7.5x for 84 and 2.5x for 13. 83 of the
  496 are flagged `remove` in the published table and have no `WGD.time`. Every cohort tumour
  with a published `WGD.time` is among the 496.
- **GRITIC coverage.** 1,223 of the 1,830 kept tumours join to the GRITIC route table, and 409 of
  the 496 doubled usable ones. The join is `Sample_ID` = `icgc_sample_id`, using the timing
  table's `uuid`. The route table holds 1,896 samples; 673 of them are not in our cohort.

### Must-verify items, settled from files (2026-12-02)

1. **Unit of `WGD.time`: years before diagnosis.** No file states the unit, so this is inferred.
   The evidence:
   - For all 571 tumours with a value, `WGD.time` is at or below `age`.
   - The per-histology medians in `2018-07-24-wgdMrcaTiming.txt` track the `wgd_50` column of
     `timeline_info/timelines_realTimeEstimates.txt` in `2018-07-25-timelineInfo.zip`. That file
     is the per-histology "real time" estimates. Many are identical (Ovary 14.1 vs 14.1,
     Eso-AdenoCa 8.2 vs 8.2, Panc-AdenoCa 4.0 vs 4.0); the rest are within 1.3 years (largest
     gap CNS-GBM 3.6 vs 4.9; Breast 7.2 vs 6.5).
   - The example row (11.93, age 54) fits the same reading.

   The evolution README lists files and access only and says nothing about units. The real-time
   estimate is a CpG>TpG-only clock: the column `WGD.CpG_TpG_total` sits beside it, and PCAWG's
   `computeWgdParamDeam` (see "Check 1 inputs" above) does this. It also depends on `accel`, the
   per-histology rate-acceleration factor.
2. **No open molecular-time (0–1) WGD column exists.** None of these has one:
   `2018-07-24-wgdMrcaTiming.txt`, the five files in `2018-07-25-timelineInfo.zip` (ages, league
   model events, precursors, real-time estimates, signature weights), or
   `icgc_sample_annotations_summary_table.txt`. The latter has `wgd_status` but no time.
   Molecular segment times are only in the controlled `allSegmentsTime` files. GRITIC's route
   table does have a molecular `WGD_Timing`, but GRITIC is a different model and only a
   cross-check, so it is not used for the gate.
3. **GRITIC build: GRCh37.** No documentation in the zip says so; it is inferred from the
   coordinates. The zip holds six TSVs: route table, two posterior tables, WGD table, WGD calling
   info and an NRPCC table. The route table (386 MB uncompressed) was streamed, never extracted.
   It has 1,992,137 rows, 1,896 samples and coordinates rounded to 1 kb. Its largest segment end
   on each chromosome matches the hg19 length rounded to the nearest kb (chr1 249,251,000 vs hg19
   249,250,621; chr17 81,195,000 vs hg19 81,195,210). On several chromosomes GRITIC's segments
   run past the end of the hg38 chromosome, which is impossible on hg38 (chr1 249,251,000 vs
   hg38 248,956,422; chr9 141,213,000 vs hg38 138,394,717). Columns used later:
   `Segment_ID, Chromosome, Segment_Start, Segment_End, Major_CN, Minor_CN, Route, Probability,
   Node, Timing, WGD_Status, WGD_Timing, Sample_ID`.
4. **Licence: none found in the bucket.** None of the five downloaded bucket READMEs
   (`clinical_and_histology`, `consensus_cnv`, `consensus_snv_indel`,
   `evolution_and_heterogeneity`, `subclonal_reconstruction`) has any licence, terms or copyright
   text. Nor does any downloaded text file; a keyword search found nothing. Not downloaded and
   not read: `clustered_mut_processes/README.md` and the clinical README PDFs. Following the
   design, Onca records the absence and cites PCAWG (ICGC/TCGA Pan-Cancer Analysis of Whole
   Genomes Consortium, Nature 2020) and Gerstung et al. (Nature 2020, 578:122). GRITIC's Zenodo
   record 12010145 is CC-BY-4.0. That comes from the research report (Zenodo API, 2026-12-02);
   the zip has no licence file and the record was not re-read in this task. Cite Baker et al.,
   Cancer Discovery 2024.

### Rules (pre-declared; spec steps 2–7)

**Step 2 — data gate (done, counts above).** Kept aliquot per donor: in the timing table, then
primary specimen, then smallest id. Excluded aliquots or donors are dropped (none were present);
grey-listed ones are kept and counted. Stop rule: fewer than 20 usable Onca-doubled tumours with
SNVs means stop and record 1w as "not run". There were 496, so the gate does not stop. No event
count was projected or used to tune anything.

**Step 3 — Onca labels (done).** Each kept aliquot's consensus segments become an Onca profile.
The tools are the same as `build_evolution_paths.py` (ploidy, wgd, aneuploidy, gene_cn), with the
same QC verdict and the same high-ploidy exclusion (> 5.5). TCGA's ASCAT `QC == Pass` prefilter
has no PCAWG counterpart; the PCAWG exclusion list stands in for it. NA major/minor segments are
dropped and counted. `star` (consensus confidence) is kept as a column, never filtered on.

**Step 4 — SNVs and timing (after approval only).**
- SNV rule: `Variant_Type == SNP` (no MNVs or indels), with `t_ref_count` and `t_alt_count`
  present. The file is already PASS-only consensus (≥ 2 of 4 callers), so there is no extra
  caller filter. GRCh37, no liftover, "chr" prefix stripped.
- Timing: `mutation_timing_pooled.py` / `.R`, unchanged in method except for the fallback
  deviation below. That means pooling, ≥ 20
  clonal SNVs per pooled arm and for the pooled 2:2 WGD segment, ≥ 5 reads per clonal copy, arm
  coverage ≥ 0.5, dominant state ≥ 0.8, gain column by major copy number (3 → `time_2nd`, 4 →
  `time`), and `n.boot` 200. It is fed the same consensus segments and purity the labels came
  from. Segments are treated as clonal. Sex comes from the clinical table (known for all).
- Reads per clonal copy use the median `t_ref + t_alt` from the MAF. Whole-genome depth is lower
  than exome depth, so this frozen filter may drop more low-purity tumours. That is a
  consequence of the rule, not a reason to change it.
- Only the 496 usable Onca-doubled tumours are timed. Outputs go to
  `validation/pcawg/mutation_timing_pooled/`; the MC3 outputs are untouched.
- **Deviation from check 1 — no weighted fallback — APPROVED 2026-12-03.** Check 1's frozen registry
  sets `timing_pooling_fallback: "snv_weighted"`: if pooling fails for a tumour, the SNV-weighted
  mean of per-segment times is used and flagged. 1w has no per-segment MutationTimeR run for
  PCAWG, so it has no fallback. A tumour or arm whose pooling fails is counted as an exclusion
  instead. How much this matters for the comparison with check 1: of check 1's 89 clear gain
  events (66 tumours), **0 events from 0 tumours** used the fallback. All 89 have
  `time_method` and `wgd_method` = `pooled`. This was counted from
  `~/onca-data/validation/timing_check_events.tsv` (rows with `kind == gain` and both labels
  before/after) on 2026-12-02. So check 1's result rests on pooled times only, the same estimator
  1w will use.

**Step 5 — pipeline sanity gate (blinded) — APPROVED 2026-12-03 (mark, column, transform).**
- Before any Onca label is compared with any timing, **our** WGD-pool `time` (rows `kind ==
  "wgd"`, `status == "ok"`) is compared with the published `WGD.time` for tumours in both. The
  join is the published `uuid` = aliquot name. The gate never reads labels or arm rows.
- **Statistic and mark:** Spearman ρ ≥ **0.70** on ≥ **50** tumours (Onca rule of thumb).
  **Harry chose option (ii), ρ ≥ 0.70, on 2026-12-03, before any SNV was timed.** The design
  had drafted 0.80; see "Choosing the mark" below. At most 313 tumours are available; fewer will
  remain after the timing filters.
- **Column and transform:** `WGD.time` with `transform = 1 - WGD.time / age`. This turns years
  before diagnosis into an approximate molecular time (0 = birth, 1 = diagnosis).
- **Why a transform is needed even with ranks.** Spearman ignores units only under one monotone
  map shared by all tumours. Here the map differs per tumour, because each has its own age (and
  its own `accel`). Raw years would rank an older patient's doubling as "earlier" just because
  the patient is older.
- **Caveats, stated now so they cannot be used as excuses later.** Even with a correct pipeline,
  the two times differ in four ways:
  - (a) The transform assumes a constant mutation rate from birth and ignores `accel` (2.5x / 5x
    / 7.5x).
  - (b) PCAWG's real-time estimate counts CpG>TpG mutations only; our time uses all SNVs.
  - (c) PCAWG's timing used the consensus subclonal clusters. Ours assumes one clonal cluster at
    purity: the open files carry no subclonal reconstruction, which is controlled. Subclonal
    SNVs are then forced to multiplicity 1, which biases our time late. The size of that bias
    varies per tumour with its subclonal share.
  - (d) PCAWG's WGD time is `computeWgdParamDeam`'s main-cluster estimate. That estimate takes
    segments whose interval includes the main cluster of segment times and pools their
    major-copy-2 states (2:2, 2:1, 2:0). Ours is the pooled 2:2 segment only, with no
    main-cluster filter. These are different estimators.
- **What this means.** A correct pipeline may still land near or below the drafted 0.80. The
  frozen rules say the fix round is for a bug only and that nothing is relaxed. So a fail with no
  bug behind it would make 1w "not run", and gain timing would stay not validated. Harry chose
  the mark knowing this. The approved mark, 0.70, follows the same rules: one bug-only fix round,
  no relaxing.
- **Choosing the mark — APPROVED 2026-12-03: option (ii). The options as drafted are kept below as history.**
  - (i) **Keep ρ ≥ 0.80** (the design's draft and the addendum's value before approval). This is the
    strictest. It carries the risk above of a no-bug fail.
  - (ii) **ρ ≥ 0.70.** It still catches gross adapter bugs, such as wrong units, swapped purity or
    shifted coordinates, which typically give ρ of about 0–0.4. That figure is a rule of thumb,
    not measured here. It leaves room for caveats (a)–(d).
  - (iii) **Exact inversion of PCAWG's real-time model**, using `accel` and the PCAWG-final.R code
    at a pinned commit. **Feasibility is not settled from local files.**
    - The code is not in the repo or under `~/onca-data`. The open
      `2018_05_acceleration.txt` was listed in the bucket but not downloaded.
    - The timing table does carry `age`, `accel`, `CpG_TpG_trunk_pwradj` and
      `WGD.CpG_TpG_total`. Whether the model needs further parameters that are not open is
      unknown until the code is read.
    - Even an exact inversion would only remove caveat (a). It would recover PCAWG's CpG>TpG,
      subclone-aware, main-cluster molecular time, so caveats (b)–(d) would remain.
  - (iv) **Decide on the within-`accel` stratified ρ.** Compute ρ inside each `accel` group, which
    removes most of caveat (a)'s distortion between groups. The rule for combining groups would
    need fixing now, for example every group with ≥ 20 tumours meeting the mark. Groups now:
    5x 216, 7.5x 84, 2.5x 13 tumours before timing filters, so the 2.5x group would likely be
    too small.
- **Reported only (whatever is chosen):** ρ within each `accel` group.
- **Outcomes.** Pass: go to step 6. Fail: 1w is not run. One documented fix round is allowed, for
  a pipeline bug only (units, purity, coordinates). It is logged in the methods log before any
  label–timing comparison, and the gate is re-run once. A second fail, or fewer than 50 tumours
  at the gate, means 1w = **not run**, recorded with the reason.

**Step 6 — check 1w (decides).** `timing_check.py`'s event table and `check1` logic run unchanged
on the PCAWG labels and timings, with no fallback timing input (the step 4 deviation). That includes the clarity rule (arm interval entirely below the
WGD interval → before, entirely above → after, otherwise ambiguous), the excluded categories and
`_kind_stats`. **Marks, check 1's verbatim:** agreement ≥ 0.80 **and** κ ≥ 0.60, on ≥ 100 clear
gain events from ≥ 20 tumours, with ≥ 10 per mutation-timing class. Below that: "not enough
data". If κ cannot be computed: `kappa_undefined` (not passed). Check 2 is not run on PCAWG.
1w's events are never pooled into check 1's n.
- **Reported only (never decide):**
  - the copy-neutral LOH row
  - agreement where Onca's doubling call matches PCAWG `wgd_status`
  - the same, excluding `wgd_uncertain`
  - per histology
  - ambiguity shares on each side
- **Outcome values:** pass / fail / not enough data / kappa undefined / **not run**. "Not run"
  covers a stopped data gate, the sanity gate failing twice (or too few tumours at the gate), or
  a missing input. Under rule B, "not run" counts like "not enough data". This is declared now,
  so the label is not chosen after a failure.

**Step 7 — GRITIC cross-check (reported only; never changes an outcome) — APPROVED 2026-12-03 (clear
rule).**
- Input is the route table from `PCAWG_timing_data.zip`, streamed. Segments are mapped to Onca's
  GRCh37 arms with the same dominant-state rule as the timing.
- A route puts a gain before the WGD when the gain node's `Timing` < `WGD_Timing` (as in
  `gritic_analysis/arm_pre_post.py`). Routes are weighted by `Probability`, normalised per
  segment.
- **Clear rule:** an arm is "before" or "after" if one side has posterior ≥ **0.80**; otherwise
  it is ambiguous.
- Reported: Onca vs GRITIC agreement and κ; MutationTimeR vs GRITIC agreement and κ. The second
  measures the "partly by construction" caveat directly.
- If the build were not GRCh37, or the ids could not be joined, the cross-check would be "not
  run" with the reason. The build is GRCh37 and 409 of the 496 doubled tumours join.

### Rule B and the owner exception — APPROVED 2026-12-03 (text)

Rule B (Harry, 2026-12-02; this key only):
- `evolution.timing.gain` is validated **if and only if** the 1w outcome is pass **and** check
  1's outcome is neither fail nor kappa undefined.
- Check 1's "not enough data" does not block.
- A 1w fail, not enough data, kappa undefined or not run all leave gain timing not validated.
- Check 1's frozen entry, marks and result stay as they are.

How it is recorded:
- Check 1's two status entries keep result "not checked" and n 89.
- If rule B validates the key, they gain this `owner_exception` text. The placeholders are
  filled with **1w's** figures:

> Owner exception (rule B, approved by Harry on 2026-12-02, for evolution.timing.gain only): check
> 1 (TCGA exome) stays 'not enough data (89/100)' and its marks and result are unchanged. Gain
> timing is validated because check 1w passed on PCAWG whole genomes (agreement {agreement},
> kappa {kappa}; {n_events} gains in {n_tumours} tumours) and check 1 did not fail or come out
> undefined (kappa).

What users see for each combination:
- **1w pass, check 1 pass or not enough data → validated:**
  - "Before/after-doubling labels for arm gains are validated under a written owner exception
    (rule B, approved 2026-12-02): they passed the whole-genome check on PCAWG (agreement
    {agreement} of {n_events} gains in {n_tumours} tumours, kappa {kappa}) and the exome check on
    TCGA did not fail or come out undefined (kappa). The exome check is still shown with its own result. *[circular sentence]*
    (see …)"
  - Check 1 is still shown as "not enough data (89/100)" with its own wording.
- **1w pass, check 1 fail or kappa undefined → not validated:** "Before/after-doubling labels for
  arm gains are not validated: they passed the whole-genome check on PCAWG, but the exome check
  on TCGA did not pass cleanly (it failed, or its kappa could not be computed), and the rule needs
  both. Gain labels are shown but do not count toward the path. *[circular sentence]* (see …)"
- **1w not pass → not validated:** the 1w outcome sentence below is shown, together with check 1's
  own sentence.

### Check 1w outcome wording — APPROVED 2026-12-03

Each row carries check 1's "partly by construction" caveat word for word (the *circular
sentence*: "Partly circular: the mutation-timing model assumes the same order of events as Onca's
rule, so it confirms which side of doubling a gain falls on, not that the simplest history is
the true one."). The pass and fail rows also carry the late-bias sentence. The open files have no
subclonal fractions, so the same single-clonal-cluster bias applies. Check 1's "most tumours were
high-mutation cancers" sentence is dropped: it was an exome-sparsity statement. Exact strings
(with `evidence`) are in the addendum.

- **Pass:** "Whole-genome check: before/after-doubling labels for arm gains agreed with
  mutation-based timing (MutationTimeR on PCAWG whole-genome mutations) on {agreement} of
  {n_events} gains in {n_tumours} tumours (kappa {kappa}), meeting the pre-registered bar (0.80
  and 0.60). *[circular sentence]* *[late-bias sentence]* (see …)". This row does not say
  "validated": rule B decides that, worded above.
- **Fail:** "Before/after-doubling labels for arm gains are not validated: on whole genomes
  (PCAWG) they agreed with mutation-based timing on {agreement} of {n_events} gains in
  {n_tumours} tumours (kappa {kappa}), below the pre-registered bar (0.80 and 0.60). Gain labels
  are shown but do not count toward the path. *[circular sentence]* *[late-bias sentence]*
  (see …)"
- **Not enough data:** "Before/after-doubling labels for arm gains are not validated: whole-genome
  mutations (PCAWG) timed too few gains clearly ({n_events}; 100 from at least 20 tumours
  needed). *[circular sentence]* (see …)"
- **Kappa undefined:** "Before/after-doubling labels for arm gains are not validated: on whole
  genomes (PCAWG) every clearly timed gain fell on the same side of doubling for one of the two
  methods, so agreement could not be told apart from chance. *[circular sentence]* (see …)"
- **Not run:** "Before/after-doubling labels for arm gains are not validated: the whole-genome
  check (PCAWG) could not be run, so no result exists for it. *[circular sentence]* (see …)". The
  reason goes in the verdict's evidence.

"(see …)" is "(see docs/validation/evolution-checks.md)", as for the other checks.

### Expected outcome (said before running, from the design)

A few hundred doubled tumours with whole-genome SNVs should give well over 100 clear gain events.
Agreement should be near check 1's 0.955, and a lower figure would not be surprising: whole
genomes time more arms near the WGD time, so more labels may come out ambiguous. The real risk is
a genuine fail, not "not enough data". This is the first test with enough power to fail. Whatever
comes out is reported. There is no relaxing and no second attempt.

## Results — check 1w (PCAWG), 2026-12-03 (addendum approval 5818048)

Run after Harry's approval of 2026-12-03, with the approved addendum (version `2026-12-wgs.1`)
and the frozen registry (byte-identical; no mark, threshold, rule or wording changed). In order:
`python -m scripts.validation.pcawg_timing run` (pooled MutationTimeR on the 496 usable doubled
tumours), `python -m scripts.validation.pcawg_timing sanity --attempt 1` (blinded gate),
`python -m scripts.validation.timing_check --cohort pcawg` (check 1w),
`python -m scripts.validation.gritic_crosscheck` (reported only), then
`python -m scripts.validation.evolution_verdicts`. Outputs are in
`~/onca-data/validation/pcawg/` and `~/onca-data/validation/evolution_verdicts.json`. Check 1's
TCGA inputs were not re-run or changed.

**Timing run.** 496 tumours selected; 476 timed (473 run in the final pass, 3 already done), 0
failed; 20 skipped below the frozen 5 reads per clonal copy (whole-genome depth; values 2.7–5.0).
No fallback timing exists or was used (the declared step 4 deviation).

**Sanity gate (step 5): PASS on attempt 1.** Spearman ρ **0.876** on **303** tumours (mark ρ ≥
0.70 on ≥ 50, Harry's option (ii)). Our WGD-pool time was "ok" for 471 tumours, all joined to the
published table; 168 had no usable published value (no numeric `WGD.time`, or no usable age)
and were excluded. Reported only, by `accel`: 2.5x ρ 0.879 (13), 5x 0.836 (210), 7.5x 0.902 (80). The
attempt-2 fix round was **not used**; no code or rule changed between the gate and the
comparison. Only after the gate passed was any Onca label compared with any timing.

| Check | Outcome | Result | Mark |
|---|---|---|---|
| 1 gain labels vs MutationTimeR (TCGA MC3 exomes) | **not enough data** (unchanged) | agreement 0.955 (Wilson 0.89–0.98), κ 0.900; **89 events** from 66 tumours (not re-run; 2026-11-28 result) | ≥ 0.80, ≥ 0.60; n ≥ 100 |
| 1w gain labels vs MutationTimeR (PCAWG open whole genomes) | **pass** | agreement **0.973** (Wilson 0.952–0.985), κ **0.926**; **409 events** from **200 tumours**, 39 arms; 99 before / 310 after (MutationTimeR class) | ≥ 0.80, ≥ 0.60; n ≥ 100 from ≥ 20 tumours, ≥ 10 per class |

Check 1w detail:
- **Ambiguity** (share of timed gain events each side calls ambiguous): Onca 0.126, MutationTimeR
  0.565 (1,129 timed gain events). As expected, whole-genome timing is still often unclear near
  the WGD time; the clear events are what the check counts.
- **Excluded gain events (counted, per the frozen rules):** major copy number not timed 2,156,
  mixed state 620, no WGD time 85, too few clonal SNVs 47. Not in the check: losses 4,613, LOH
  from loss 2,463, LOH with gain 54.
- **Reported only (never decide):**
  - Copy-neutral LOH: 93 events from 49 tumours, agreement 0.989 (Wilson 0.942–0.998), κ 0.0
    (Onca labels all of them "before" by rule construction; MutationTimeR 92 before / 1 after).
  - Onca's doubling call agrees with PCAWG `wgd_status`: agreement 0.973 (Wilson 0.952–0.985),
    κ 0.926, 405 events from 197 tumours.
  - The same, excluding `wgd_uncertain`: agreement 0.972 (Wilson 0.950–0.984), κ 0.921, 387
    events from 188 tumours.
  - Per histology (types with ≥ 20 clear events): Eso-AdenoCa 0.930, κ 0.789 (86 events);
    Panc-AdenoCa 1.0 (55); Liver-HCC 0.981, κ 0.941 (54); Skin-Melanoma 0.981, κ 0.945 (53);
    Ovary-AdenoCa 0.977, κ 0.932 (43); CNS-Medullo 1.0 (33); Breast-AdenoCa 0.967, κ 0.927
    (30). The only type below 0.80 is Stomach-AdenoCa, 2 of 3 events.

**GRITIC cross-check (step 7; reported only, never changes an outcome).** Build GRCh37; 322 of
the check 1w tumours have a GRITIC WGD time. Clear rule as approved: posterior ≥ 0.80 on one
side.

| Comparison | Main rule (ANY gain node before WGD) | Sensitivity rule (ALL gain nodes before WGD) |
|---|---|---|
| Onca vs GRITIC | agreement 0.672 (Wilson 0.621–0.720), κ **0.335**; 348 events, 158 tumours (169 before / 179 after, GRITIC class) | agreement 0.814 (Wilson 0.777–0.847), κ **0.156**; 485 events, 204 tumours (41 / 444) |
| MutationTimeR vs GRITIC | agreement 0.803 (Wilson 0.739–0.855), κ **0.617**; 178 events, 109 tumours (106 / 72) | agreement 0.856 (Wilson 0.802–0.898), κ **0.555**; 209 events, 119 tumours (37 / 172) |

How the GRITIC rule was fixed, stated plainly:
- The approved step 7 text says a route puts a gain before WGD when "the gain node's `Timing` <
  `WGD_Timing`". It did **not** say what to do with routes that have several gain nodes (for
  example major 3 reached by two gains, one either side of the doubling).
- The main rule is GRITIC's own code: a route is "before" if **any** of its gain nodes is before
  the WGD. The controller checked `GRITIC_Analysis/pre_post_non_gain.py` line 11:
  `(Gain_Timing < WGD_Timing).any()`. The sensitivity rule ("before" only if **all** gain nodes
  are before; the latest gain decides) is the other natural reading.
- **The implementer saw both rules' results before fixing the main rule.** The choice rests on
  matching GRITIC's published code, not on the numbers, but it was not blind; both numbers are
  given above for that reason.
- The rules are not symmetric with what Onca and MutationTimeR measure. For major-4 "before"
  arms, "a gain before doubling" matches the question directly.
  For major-3 "after" arms, MutationTimeR times the **second** gain (`time_2nd`), while the ANY
  rule effectively asks about the **first**: any route that places one gain before the WGD, even
  a non-parsimonious one, counts as "before" and so against Onca's "after". The ALL rule leans the
  other way (mostly "after", 444 of 485): its agreement is higher, but with one class so dominant its κ
  is lower.

What the low Onca–GRITIC κ means: it is the "partly by construction" caveat made visible.
MutationTimeR and Onca share the parsimony assumption (the simplest history: one route per allele
state), and they agree closely (κ 0.926). GRITIC weighs many routes for the same state and often
prefers a non-parsimonious one, so it agrees less with both, and least with Onca (κ 0.335 under
its own rule; MutationTimeR 0.617). Those two κ values are not like-for-like: they come from
different event sets (Onca vs GRITIC 348 events in 158 tumours; MutationTimeR vs GRITIC 178 in
109, the arms MutationTimeR times clearly), so the gap is indicative, not a paired comparison.
So check 1w's agreement with MutationTimeR confirms which
side of doubling a gain falls on **under the parsimony assumption**, not that the simplest
history is the true one. The GRITIC figures never change an outcome.

**Rule B decision (copied from `evolution_verdicts.json`, `rule_b`):** 1w **pass**, check 1
**not enough data** → `evolution.timing.gain` **validated under a written owner exception**
("validated under rule B: 1w passed and check 1 did not fail"; decision date 2026-12-02).

- **This is an owner exception, in so many words:** rule B is Harry's decision of 2026-12-02, an
  exception to check 1's own n ≥ 100 floor. Check 1 alone would leave gain timing not validated
  (89 of 100 clear events); the key is validated only because Harry decided in advance that a 1w
  pass plus a check 1 that did not fail is enough.
- Status change (copied from the runner into `src/onca/data/validation_status.json`; no sentence
  written by hand): `evolution.timing.gain` false → **true**, date 2026-12-03, evidence = the
  runner's rule-B evidence (1w evidence | check 1 evidence | rule-B sentence). Checks: check 1's
  two records keep their 2026-11-28 run date and figures ("not checked", n 89, approval 7bd4ee3)
  and gain only the rule-B `owner_exception`, filled with 1w's figures; plus the two 1w records
  ("passed", n 409, approval 5818048, run date 2026-12-03). The owner exception goes only on
  check-1 records that are "not checked" (a passed record would need none). No other status key
  changed.
- **One stated exception to "copy runner text only":** the runner stamps today's date on every
  record, including check 1's, which was not re-run. Their `run_date` was set back to 2026-11-28
  by hand, following the 2026-11-28 precedent (check 0 not re-run, its entries not rewritten).
  Follow-up: the runner should carry over the source run date for checks it did not re-run.
- Check 1 stays **not enough data (89/100)** with its own result and wording, shown beside 1w.
- **"Partly by construction" caveat** (word for word in every 1w and rule-B sentence): "Partly
  circular: the mutation-timing model assumes the same order of events as Onca's rule, so it
  confirms which side of doubling a gain falls on, not that the simplest history is the true
  one." The late-bias sentence also applies: the open files have no subclonal fractions, so times
  may be biased late.
- **Consequence in the product (purpose: copy-number events → tumour trajectory):** arm gains
  count again toward a tumour's placement on its cancer type's path and toward "what comes next"
  (the validated badge shows for the tested allele states, major 3–4). Losses and copy-neutral
  LOH still do not count. The caveat belongs with every counted gain: Onca's gain timing is the
  parsimonious reading, confirmed against a model with the same assumption, and an independent
  multi-route model (GRITIC) often reads the history differently. Today it is carried in the
  status evidence and the rule-B user text; the status entry has no `caveat` field, so it is not
  yet appended to each counted gain in reports (open follow-up; not changed here because this
  task copies runner text only).
- Nothing was adjusted after results: marks, rules, wording, sanity-gate mark and the GRITIC
  clear rule are as approved; the sanity gate passed on its first attempt.

## Results — run 2026-11-21 (registry approval 7bd4ee3) — SUPERSEDED 2026-11-28

**Superseded** by the 2026-11-28 block above (labels corrected; checks 1, 2, 3 and 3a re-run).
Kept unchanged below as the record of the first run.


Run after approval; marks unchanged. Verdicts from `scripts/validation/evolution_verdicts.py`
(`~/onca-data/validation/evolution_verdicts.json`).

| Check | Outcome | Result | Mark |
|---|---|---|---|
| 0 per-arm LOH vs ABSOLUTE | **pass** | agreement 0.986, κ 0.947 (8,500 tumours, 303,805 arms); doubling-agree subset 0.992 / κ 0.967 (7,025) | ≥ 0.85, ≥ 0.70 |
| 1 gain labels vs MutationTimeR | **pass** | agreement 0.96 (Wilson 0.90–0.98), κ 0.917; **100 events** (exactly the floor), 74 tumours, 43 before / 57 after | ≥ 0.80, ≥ 0.60; n ≥ 100 |
| 1 copy-neutral LOH | reported only | 32 events, all "before" on both sides (agreement 1.0, κ undefined) | — |
| 2 tiers vs mutation timing | **not enough data** | before tier 1 event, after tier 3 events (4 cancer types qualify) | ≥ 10 events per tier |
| 3 relapse "what comes next" | **not enough data** | 12 shuffle-informative pairs (GBM 2, LGG 3, OV 7); reported hit 2/12 vs shuffle mean 0.146, p 0.62 | ≥ 20 pairs |
| 3a GDC hg38 vs hg19 | **pass** | doubling 0.960 / κ 0.920 (500); events 0.961 / κ 0.888 (221 doubled both); one-sided GDC 0.020, hg19 0.065 | ≥ 0.90/0.80; ≥ 0.85/0.70; ≤ 0.15 |

What the results do and do not say:

- **Check 1 passed at exactly the minimum n (100 clear events).** The truth is sparse: of 741
  gain events MutationTimeR could time, it called 84% ambiguous (Onca: 10%); the pass speaks for
  the 100 that both placed clearly. Disagreements showed up as ambiguity, not as opposite labels,
  as the "partly circular" caveat predicted. Clear events came mostly from high-burden types (SKCM
  36, LUAD 17, STAD 15, BLCA 9); most types contributed none. Exclusions: no doubling time 10,184,
  major not timed 8,109, too few SNVs 6,010, mixed state 3,185.
- **Coverage gap:** 904 of 4,517 doubled tumours have no MC3 timing file; OV (39 of 370) and GBM
  (92 of 167) are most affected (not yet investigated; likely MC3 sample filtering).
- **Check 3:** 51 GDC pairs → 27 primaries undoubled, 9 recurrences undoubled, 1 QC fail → 14
  usable → 12 shuffle-informative. All 7 OV primaries had an empty next-event pool (follow-up).
- Status changes: `evolution.arm_loh` and `evolution.timing.gain` validated;
  `evolution.next_events` and the tiers stay exploratory; copy-neutral LOH timing stays not
  validated. 3a sets no feature to validated.

**Recorded 2026-11-28.** The `checks` entries and evidence strings were copied unchanged from `evolution_verdicts.json` (`validation_status_entries`) into `src/onca/data/validation_status.json`. Keys changed: `evolution.arm_loh` false to true (check 0 passed on both counting statistics, n 8,500 ≥ 100); `evolution.timing.gain` false to true (check 1 passed on both counting statistics, n 100 ≥ 100). Unchanged (still false): `evolution.timing.cnloh` (evidence now states the approved reason: reported only, mutation-based timing measures the doubling itself), `evolution.timing.loss` (no independent truth), `evolution.next_events` (check 3 not enough data: a recorded "not checked" entry blocks validation, so the key shows the 12-pair result as its evidence). Checks 2 and 3a have no status key. The check-3 entry reuses kind `independent_reference` because `CheckKind` has no relapse value.
