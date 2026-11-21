# Evolution path validation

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

What the open file does give, for WGD tumours: `WGD.time` is a molecular-time estimate (0 to 1 scale
is inferred from values such as 0.89 to 1.44 in MRCA columns, which exceed 1, so the scale is NOT
simply 0 to 1; its definition is not in an open README. Inferred only: it is a CpG>TpG based
fraction of mutations acquired before WGD, relative to the tumour's mutation burden, as in the
PCAWG evolution paper (Gerstung et al. 2020). Not verified against paper text here).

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

## TCGA cancer-type paths (draft)

Built by `scripts/validation/build_evolution_paths.py` (version 2026-11-20.1, `approval_commit: null`) from the QC-pass ASCAT TCGA hg19 tumours. Only the ploidy, WGD, aneuploidy and gene copy-number tools were run per tumour. Every event's timing label is taken whether or not its kind is validated; ambiguous labels are excluded from the before/after vote. Doubled tumours are excluded if the QC verdict is `fails` or ploidy is above 5.5. A path is built when a type has at least 30 doubled tumours remaining. Driver-amplification events carry no before/after label, so none appear in the paths (they are counted under 'events without a timed label' per type, with any other event that never had a before/after label).

**Comparable position definition:** the "what comes next" fraction for an event is the share of all doubled TCGA tumours of that cancer type (after exclusions) that have the event at all; n is the number of doubled tumours of that type.

| Cancer type | n_total | doubled (all) | excluded QC fails | excluded ploidy > 5.5 | n_doubled used | events without a timed label | path built |
|---|---|---|---|---|---|---|---|
| ACC | 89 | 75 | 0 | 0 | 75 | 2 | yes |
| BLCA | 380 | 251 | 0 | 0 | 251 | 0 | yes |
| BRCA | 1026 | 552 | 3 | 0 | 549 | 0 | yes |
| CESC | 292 | 136 | 0 | 1 | 135 | 0 | yes |
| CHOL | 35 | 12 | 0 | 0 | 12 | 5 | no |
| COAD | 418 | 206 | 0 | 0 | 206 | 1 | yes |
| DLBC | 44 | 15 | 0 | 0 | 15 | 10 | no |
| ESCA | 178 | 124 | 0 | 0 | 124 | 0 | yes |
| GBM | 501 | 168 | 0 | 1 | 167 | 0 | yes |
| HNSC | 493 | 251 | 0 | 1 | 250 | 0 | yes |
| KICH | 65 | 36 | 0 | 1 | 35 | 0 | yes |
| KIRC | 506 | 143 | 0 | 0 | 143 | 0 | yes |
| KIRP | 262 | 45 | 0 | 1 | 44 | 2 | yes |
| LAML | 123 | 13 | 0 | 0 | 13 | 0 | no |
| LGG | 484 | 138 | 0 | 1 | 137 | 3 | yes |
| LIHC | 355 | 151 | 0 | 0 | 151 | 1 | yes |
| LUAD | 487 | 308 | 0 | 0 | 308 | 0 | yes |
| LUSC | 477 | 283 | 0 | 2 | 281 | 0 | yes |
| MESO | 84 | 27 | 0 | 0 | 27 | 1 | no |
| OV | 556 | 370 | 0 | 0 | 370 | 0 | yes |
| PAAD | 131 | 42 | 0 | 0 | 42 | 2 | yes |
| PCPG | 167 | 31 | 0 | 0 | 31 | 1 | yes |
| PRAD | 434 | 105 | 0 | 0 | 105 | 3 | yes |
| READ | 153 | 90 | 2 | 1 | 87 | 1 | yes |
| SARC | 243 | 155 | 0 | 0 | 155 | 1 | yes |
| SKCM | 446 | 226 | 0 | 0 | 226 | 1 | yes |
| STAD | 438 | 219 | 0 | 0 | 219 | 0 | yes |
| TGCT | 146 | 135 | 0 | 0 | 135 | 1 | yes |
| THCA | 264 | 13 | 0 | 0 | 13 | 4 | no |
| THYM | 77 | 15 | 0 | 0 | 15 | 0 | no |
| UCEC | 480 | 144 | 0 | 0 | 144 | 2 | yes |
| UCS | 55 | 42 | 0 | 0 | 42 | 5 | yes |
| UVM | 77 | 10 | 0 | 0 | 10 | 1 | no |

Overall: 9966 QC-pass tumours in 33 cancer types; 4531 doubled; 5 excluded for QC fails; 9 excluded for ploidy above 5.5; 4517 doubled tumours used; 26 cancer types with a path, 7 without (fewer than 30 doubled tumours).

## Validation registry — DRAFT for Harry's approval (Task 12, 2026-11-21)

**Status: draft. Nothing below has been run on real data.** Every pass mark here is written
before any result exists, so it cannot be tuned to the results. The machine-readable copy is
`src/onca/data/evolution_checks.json` (`approval_commit: null` until you approve). Once
approved, marks are never changed after results are seen; failures are shown, never hidden.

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
| 1 | Do Onca's before/after labels for arm **gains** match mutation-based timing? | agreement **and** κ, gains both sides label clearly | ≥ 0.80 **and** ≥ 0.60 | Onca rule of thumb | ≥ 100 events, ≥ 20 tumours, ≥ 10 per mutation-timing class |
| 1 (LOH) | Same for copy-neutral LOH | as above | **reported only** | your decision 2026-11-21 (4) | — |
| 2 | Do the path's before-tier (and after-tier) events mostly fall on the same side by mutation timing? | share of tier events whose mutation-timing majority matches, pooled, each tier | ≥ 0.70 **and** sign test p < 0.05, each tier | Onca rule of thumb | ≥ 10 events per tier |
| 3 | Does a relapse gain the events Onca predicted for its own primary more than other patients' predictions? | hit rate vs cross-patient shuffle within cancer type | one-sided p < 0.05 | Onca rule of thumb; null chosen by you | ≥ 20 shuffle-informative pairs; **3a must pass** |
| 3a | Does Onca read the same tumour the same way from GDC hg38 and from the hg19 cohort? | doubling agreement and κ; event agreement and κ (absent/before/after/ambiguous); one-sided event share | ≥ 0.90, ≥ 0.80; ≥ 0.85, ≥ 0.70; ≤ 0.15 | Onca rule of thumb tied to existing bars | ≥ 100 tumours (doubled on both sides for event gates) |
| min cohort | How many doubled TCGA tumours a cancer type needs for a path | count | ≥ 40 | Onca rule of thumb (Wilson arithmetic) | — |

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
- **Pass mark (gains):** agreement ≥ 0.80 **and** κ ≥ 0.60. **Onca rule of thumb.** No paper has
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
  says nothing about when the LOH happened.
- **On fail:** gain timing stays "not validated"; gains do not count toward placement.
- **Honest caveat — partly by construction.** For the states that decide Onca's labels,
  MutationTimeR's own model assumes the same route as Onca's parsimony rule: it times 4:2 as
  1:1 → 2:1 → 4:2 (gain, then doubling) and 3:2 as 1:1 → 2:2 → 3:2 (doubling, then gain)
  (code comments "Hotfix for 4+2 / 3+2 regions" in `piToTime`; the README grades these `**`,
  "need certain assumptions about their temporal sequence"). So the check does **not** test
  whether the route is right (only GRITIC on whole genomes can); it tests whether the SNVs place
  the gain clearly on the side of the tumour's doubling time that the label says. Disagreements
  will mostly show up as "ambiguous" rather than as the opposite label. That is why ambiguity
  shares are always reported next to agreement.

#### Check 1 inputs

- **Minimum clonal SNVs per arm: 20.** *Verified:* GRITIC (Baker 2024, PMC7616501, Discussion):
  "we focus on segments with no more than 500 possible routes and at least 20 SNVs". Also
  verified in the PCAWG analysis code (gerstung-lab/PCAWG-11, `code/PCAWG-functions.R`,
  `findMainCluster`): only segments with `n.snv_mnv > 20` are used to find the doubling time.
  Both apply 20 to one segment of whole-genome data; here it applies to the arm's **pooled**
  segment (below), the same statistical use (about 20 mutations to estimate the ratio of
  duplicated to single-copy mutations).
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
- **Recommended doubling time: pool all 2:2 SNVs into one segment and time it once with
  MutationTimeR** (`timing_wgd_time_method: pooled_2_2`). Differences from PCAWG, stated: all
  SNVs, not only CpG>TpG (the CpG restriction is for the real-time clock); no main-cluster
  filter (exome segments rarely reach 20 SNVs, so the cluster cannot be found reliably); 2:2
  only. Its interval comes straight from MutationTimeR and narrows honestly with more SNVs.
  Rejected: unweighted median (a segment with 2 SNVs gets the same vote as one with 60, and its
  time is mostly noise); "median lo .. median up" (not the interval of any estimate). Fallback
  if you do not want the R change: SNV-weighted mean of 2:2 times, labelled a heuristic.
- **Recommended arm time: pool the arm's dominant-state SNVs into one segment and time it once**
  (`timing_arm_time_method: pooled_arm_state`). The ≥ 20 rule then applies to that pooled
  segment, as GRITIC applies it to a segment. Rejected: the SNV-weighted mean of segment bounds
  (current code; averaging interval ends is not the interval of any estimate and ignores that
  pooling narrows the uncertainty); the stricter "every segment on the same side" rule (on exome
  data almost no segment has enough SNVs, so nearly everything becomes ambiguous). Fallback:
  the current weighted mean, labelled a heuristic.
- **Which MutationTimeR column times the gain — per state (verified in `piToTime`).**
  `time` is the time of the **first** duplication on the segment, `time.2nd` the (cumulative)
  time of the **second**:

  | Dominant state | MutationTimeR route | `time` = | `time.2nd` = | Column used | Onca label |
  |---|---|---|---|---|---|
  | 2:2 | 1:1 → 2:2 | the doubling | — | (doubling time) | not a gain |
  | 2:0, 2:1 | one duplication | the doubling | — | not timed ("only the doubling") | not gains |
  | 3:2, 3:1, 3:0 | doubling, then gain | the doubling | the gain | **`time_2nd`** | after |
  | 4:2 | 1:1 → 2:1 → 4:2 | the gain | the doubling | **`time`** | before |
  | 4:0 | 1:1 → 2:0 → 4:0 | the first duplication | the doubling | **`time`** | before (LOH kind) |
  | 4:4 | 1:1 → 2:2 → 4:4 | the first doubling | — | **`time`** | before |
  | 4:1, 4:3 | not uniquely timed | first gain | — / NA | `time` (Onca says ambiguous anyway) | ambiguous |
  | major ≥ 5 | not timed (MutationTimeR type NA for major > 4 with minor ≥ 2) | — | — | excluded | — |

  Rule (`timing_gain_column_by_major`): **major 3 → `time_2nd`; major 4 → `time`; others
  excluded and counted.** It uses the copy-number state (the same ASCAT input both sides see),
  never Onca's label. The current script uses `time` for every state, which puts every 3:x gain
  at the doubling time (so ambiguous) — it must change before the run.
- **Interval rule (unchanged):** arm interval entirely below the doubling interval → before;
  entirely above → after; overlapping or touching → ambiguous.
- **Exome sparsity caveat.** MC3 is whole-exome: roughly 1–2% of the genome. At typical TCGA
  burdens (a few mutations per megabase) an arm holds far fewer than 20 coding SNVs, so most
  arms of most tumours will not qualify. Qualifying tumours will be mostly high-burden types
  (e.g. UCEC, SKCM, LUSC, LUAD, BLCA, STAD, COAD), so check 1's result speaks for those and may
  not carry to low-burden types. The run must report qualifying tumours by cancer type and their
  mutation counts against all doubled tumours. MutationTimeR also widens the interval of
  low-count segments (pseudo-count 5 in `mtToTime`), which increases ambiguity — honestly.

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
  independent of check 1. Gain events only (LOH reported).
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
- **One-sided events (S2):** events present on one side only, each direction, ≤ **0.15** of
  events present on either side. A one-sided excess would change which events the primary
  "lacks" and so the prediction pool, even if κ looks fine.
- **Ploidy propagates.** Gain/loss arm calls are relative to ploidy, and the GDC side uses Onca's
  segment-weighted ploidy while hg19 uses ASCAT's. Ploidy disagreement therefore flows into the
  event figures; the script reports source and estimator effects separately.
- **S5:** high-ploidy and QC exclusions on one side only are reported, not gated (too few: 9
  high-ploidy tumours in the whole cohort).
- **S6, n:** ≥ 100 compared tumours for the doubling gates; ≥ 100 tumours **doubled on both
  sides** for the event gates. At agreement 0.90 and n = 100 the Wilson interval is 0.83–0.95.
- **S7:** the draft sample of 300 (≤ 30 per type, relapse primaries first) gives about 8–10 per
  type, so judgement is **pooled only**; per-type figures (GBM, LGG, OV first) are reported. With
  about 45% doubled, 300 gives roughly 130 doubled on both sides — just above 100. See decisions.
- **S8, failure pre-committed:** if 3a fails or has too few tumours, check 3 cannot pass and is
  shown as not interpretable; GDC readings are not used for any validated claim; **no
  calibration is fitted after seeing results**; the limitation is written up. 3a itself sets no
  feature to validated.

### Minimum doubled tumours per cancer type (a path is built only at or above it)

- **Draft: 40** (was 30). The "what comes next" fraction for an event is a share of the type's
  doubled tumours. The 95% Wilson interval of a 50% share (the widest case) is: n = 30 → 0.337
  wide; 35 → 0.315; 38 → 0.303; **39 → 0.299; 40 → 0.296**; 45 → 0.280; 50 → 0.267. Width
  ≤ 0.30 needs n ≥ 39; 40 is the round figure. **Onca rule of thumb** (why 0.30: a 50% event
  shown as "35–65%" still says "common"; any wider and the figure says little).
- **Effect on the current draft paths (built with 30):** KICH (35 doubled) and PCPG (31) lose
  their paths; PAAD (42), UCS (42) and KIRP (44) keep theirs; 24 types remain. Paths are rebuilt
  in Task 13 with the approved value.
- The before/after fractions inside a path have smaller denominators (only tumours with the event
  and a clear label); they are always shown with their own interval and n.
- `timing_min_tumours_per_cancer_type` 10 and `timing_min_tumours_per_event` 5 stay (Onca rules
  of thumb: 5 clear tumours is the least that can show a 3-to-2 majority; check 2's sign test
  then decides).

### Driver amplification lists (Step 1) — NOT completed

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
  both map to Zack's combined colorectal lineage); ACC, CESC, ESCA, KICH, KIRP, LGG, LIHC, PAAD, PCPG, PRAD, SARC, SKCM,
  STAD, TGCT and UCS would need another published source. See decisions.

### Required code changes before the run (not implemented in this draft)

1. **`scripts/validation/mutation_timing.R`:** add pooled timings — one pseudo-segment per
   tumour for all 2:2 SNVs (doubling time) and one per arm for the arm's dominant-state SNVs
   (PCAWG's trick in `computeWgdParamDeam`: put the pooled SNVs on one synthetic contig and time
   one segment with that state's major/minor); write them to an extra table (`<case>.pooled.tsv`:
   pool id, major, minor, n clonal SNVs, time/lo/up, time_2nd/lo/up). Raise `n.boot` from 50 to
   MutationTimeR's default 200 (more stable intervals).
2. **`scripts/validation/mutation_timing.py`:** write each tumour's arm pools (Onca's GRCh37 arm
   coordinates, dominant state as in `timing_check._arm_timing`) for the R script; compute reads
   per clonal copy (median MC3 depth × purity / (purity × ploidy + 2(1 − purity))) and skip
   tumours below `timing_min_reads_per_clonal_copy`, counted.
3. **`scripts/validation/timing_check.py`:**
   - `_wgd_time`: use the pooled 2:2 row (`timing_wgd_time_method`), not the median of segments.
   - `_arm_timing`: use the pooled arm row (`timing_arm_time_method`); pick the column by the
     dominant major copy number from `timing_gain_column_by_major` (3 → `time_2nd`,
     4 → `time`); other majors excluded as `major_not_timed`; a missing `time_2nd` excluded as
     `no_second_time`. Read the `time_2nd*` columns.
   - `check2`: add the after-tier direction, the pooled share per tier and the one-sided sign
     test; per type reported.
   - `check1`: add the ≥ 20 tumours / ≥ 10 per class conditions, Wilson intervals, and the
     qualifying-tumour breakdown by cancer type with mutation counts.
   - Tests for each.
4. **`scripts/validation/relapse_next_events.py`:** read the pair floor (`min_n` of
   `next_events_vs_relapse_shuffle`) and `check3_min_pairs_per_cancer_type_for_shuffle` from the
   registry instead of `MIN_USABLE_PAIRS_DRAFT`; compute the headline hit rate, shuffle null and
   `enough_pairs` on shuffle-informative pairs; report single-pair types separately; make the
   shuffle p the registered result.
5. **`scripts/validation/source_concordance.py`** (the other agent's file): event gates over the
   union of cells with absent/before/after/ambiguous categories; one-sided event shares; event
   n counted on tumours doubled on both sides.
6. A small runner that reads every `counts_toward_status` entry (`min_value` / `max_value` /
   `min_n` / `requires`) and decides pass, fail or not enough data per check group.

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
| Zack 2013 per-type peaks | **not read** (supplement blocked) | Supplementary Table 3 |
| Outcome statements (plan Step 3) | **not done in this draft** | `outcome_statements` left empty |

### Decisions needed from you

1. **Pooled timing (R change) or the weighted-mean fallback** for the doubling time and arm
   times? I recommend pooled (it is what PCAWG's code does).
2. **Approve the per-state column rule** (3:x → `time_2nd`, 4:x → `time`, others not timed) and
   the "partly by construction" framing of check 1.
3. **Check 1 marks:** 0.80 / κ 0.60 with ≥ 100 events — or the stricter arm-call bar
   0.85 / 0.70?
4. **Minimum cohort 40** (KICH and PCPG lose their paths) or keep 30 (interval width 0.34)?
5. **Driver lists:** (a) download Zack 2013 Supplementary Tables 2–3 in a browser into `papers/`
   (files `NIHMS517488-supplement-*.xlsx` on PMC3966983) so the 11 covered types can be filled
   mechanically; (b) for the other path types: another published per-type source, or no driver
   events for them?
6. **Check 3a sample size:** 300 gives about 130 doubled-on-both tumours (just above 100). Raise
   to 500 (downloads are small) for margin?
7. **Check 3a one-sided cap 0.15:** keep as a gate, or report only?
8. **Outcome statements (plan Step 3):** do them as a separate step before approval, or approve
   the registry without them (no statements shown to users until verified)?
