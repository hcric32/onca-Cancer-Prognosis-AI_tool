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
