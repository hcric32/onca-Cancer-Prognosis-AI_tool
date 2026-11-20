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
