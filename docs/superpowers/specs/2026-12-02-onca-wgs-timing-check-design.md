# Onca — whole-genome gain-timing check on PCAWG open data — design

Status: DRAFT for Harry's approval (2026-12-02; builder check done, its points settled as marked "my call"). Branch to be `m1c-wgs-timing` (branch in place, as before).

## Why

`evolution.timing.gain` is not validated. Check 1 (TCGA exome, MC3 SNVs) gave agreement 0.955 and
κ 0.900, but on only **89 clear gain events against a frozen floor of 100**
(`docs/validation/evolution-checks.md`, results 2026-11-28). The GDC exome top-up was stopped at
its data gate on 2026-12-02, because open exome data for TCGA is used up. While gain timing is not
validated, no arm event counts toward placement or "what comes next". That cuts off the
forward-looking part of Onca (CN events → where the tumour is heading → resistance/aggression).

Research (`reports/Open whole genome timing data.md`, 2026-12-02) found an open whole-genome route.
The PCAWG ICGC open tier has PASS consensus SNVs with read counts, allele-specific consensus copy
number, purity and ploidy for the same 1,950 aliquots on GRCh37. 504 of them are doubled. Whole
genomes give roughly 30–100× more SNVs per arm than exomes, so the n floor stops being the limit.

## Goal

Ask check 1's question on a new, independent whole-genome cohort, with check 1's own method and
marks, under rules written down and approved before any SNV is timed. Then decide
`evolution.timing.gain` by the rule Harry chose (below).

## Harry's decisions (2026-12-02)

1. **Decision rule "B" (written exception to the strict rule, this key only).**
   `evolution.timing.gain` becomes validated if **the new PCAWG check passes AND check 1 does not
   fail**. Check 1's "not enough data" does not block. A check 1 *fail* blocks, and so does a
   PCAWG fail or PCAWG "not enough data". Check 1's frozen entry, marks and result stay as they
   are; check 1 is still reported as "not enough data (89/100)" wherever it appears.
2. **Approach 1: same method as check 1.** We run MutationTimeR ourselves on the PCAWG open SNVs
   (the existing pooled pipeline), and that is the truth that decides. GRITIC (Zenodo 12010145)
   is a **cross-check, reported only**, and never decides.

## Non-goals / anti-goals

- No change to any frozen check-1 mark, n floor, clarity rule, SNV minimum or registry entry. The
  existing `src/onca/data/evolution_checks.json` stays byte-identical.
- No relaxing or second attempt if the PCAWG check misses. Whatever comes out is reported.
- No controlled data (TCGA-donor PCAWG SNVs, `allSegmentsTime`, Hartwig raw data).
- No check 2 (tiers) or check 3 on PCAWG. The tiers are TCGA cancer-type paths and PCAWG histologies
  do not map onto them cleanly. Possible later work.
- GRITIC never turns a fail into a pass, or a pass into a fail.
- Not pooling PCAWG events into check 1's n. They are two separate checks, combined only by rule B.

## Expected outcome (said before running)

Counts are not yet verified (that is the data gate's job). A few hundred Onca-doubled ICGC tumours
with whole-genome SNVs should give several hundred clear gain events, well above 100. Agreement
should be in the same region as check 1's 0.955, and lower would not be surprising. Whole genomes
time more arms near the WGD time, so more labels on both sides may come out "ambiguous". The real
risk is a genuine fail, not "not enough data". That is the point: it is the first test with
enough power to fail.

## Approaches considered

1. **Reuse the pipeline with a PCAWG cohort adapter; MutationTimeR is the truth; GRITIC is
   reported alongside (chosen).** Same method and marks as check 1, which is what makes "both
   count" fair. Cost: a MAF → pipeline SNV adapter, a PCAWG CN → Onca profile adapter, and one
   sanity gate against the published WGD times.
2. GRITIC as the main truth, no MutationTimeR. Cheaper, and it tests the route rather than only
   the side of the WGD. But it changes what check 1 measures. Its posterior output needs new
   clarity rules, and its genome build and segment coverage are unconfirmed. Not chosen; it
   survives as the cross-check.
3. Standalone scripts outside the pipeline. Ruled out: they would duplicate the timing and
   check-1 code, and two copies drift.

## Design

### Order of work and the one human gate *(my call, after builder check)*

Steps 2 (data gate counts) and 3 (Onca labels on PCAWG copy number) run first. Neither touches
SNV timing, and neither can show any agreement figure. Then step 1's pre-declaration is written
with the real cohort counts in it, and Harry approves everything in one gate: rules, the
sanity-gate mark, GRITIC's clarity rule, the rule-B record and all outcome wording. Steps 4–8 run
only after that approval.

### 1. Pre-declaration (before any SNV is timed; human gate)

- A new section in `docs/validation/evolution-checks.md`, "Check 1w — whole-genome gain timing
  (PCAWG open tier), pre-declared". It states the source, every rule below, the sanity-gate mark,
  rule B, and the outcome wording. Harry approves it, and its commit hash is recorded like the
  registry approval.
- A **registry addendum** file `src/onca/data/evolution_checks_addendum_wgs.json`, with its own
  `approval_commit`. It holds check `1w` and rule B for `evolution.timing.gain`. *My call:* a
  separate file, so the frozen registry is never edited. The verdict runner reads both.

### 2. Data gate (counts only, no timing)

Download, with sha256 into `ONCA_DATA_DIR/validation/pcawg/` (extending `pcawg_gate.py`):
`final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz` (≈ 0.93 GB), the sample sheet, and the
exclusion/grey lists. The consensus CN and purity/ploidy files are already downloaded (2026-11-20).
Record:

- ICGC aliquots with CN + purity + SNVs, by histology.
- The one aliquot kept per donor. *My call:* the aliquot in `2018-07-24-wgdMrcaTiming.txt`, else
  the primary on the sample sheet. Exclusion-list aliquots are dropped; grey-list aliquots are kept
  but counted.
- Onca-doubled and QC-pass tumours (from step 3).
- SNVs per tumour (median, quartiles).
- Licence/terms text found for the bucket (or its absence).
- GRITIC: genome build, and how many kept tumours it covers.

**Stop rule:** fewer than 20 Onca-doubled tumours with SNVs means stop and record (that is check
1's tumour floor). Otherwise continue. No event counts are projected or used to tune anything.

### 3. Onca labels on PCAWG copy number

Each kept aliquot's consensus segments (`chromosome, start, end, total_cn, major_cn, minor_cn`)
become an Onca profile. Onca runs the same tools as `build_evolution_paths.py` (ploidy, wgd,
aneuploidy, gene_cn) with the same QC and exclusion rules, and writes
`validation/pcawg/evolution_labels_pcawg.tsv` in the same columns as `evolution_labels.tsv`.
TCGA's ASCAT `QC == Pass` prefilter has no PCAWG column. *My call:* the PCAWG exclusion list
stands in for it, since the PCAWG consensus is already quality-controlled and the exclusion list
is PCAWG's own QC. Onca's own QC verdict and the ploidy exclusion then apply as for TCGA.
Segments with NA major/minor are dropped and counted. `star` (consensus confidence) is kept as a
column and reported, not filtered on. *My call:* filtering on it would be a new rule with no
check-1 counterpart.

### 4. SNVs and timing (same method as check 1)

- **SNV rule:** `Variant_Type == SNP` (no MNVs or indels); `t_ref_count` and `t_alt_count` present;
  the file is already PASS-only consensus (≥ 2 of 4 callers by construction), so no extra caller
  filter. Coordinates are GRCh37 already; no liftover. Chromosome naming is normalised.
- **Timing:** `mutation_timing_pooled.py` / `.R` unchanged in method: pooling, 20 clonal SNVs per
  arm, WGD pool on 2:2, reads-per-clonal-copy filter, bootstrap. It is fed the same consensus
  segments and purity the labels came from, so labels and truth share one copy-number profile.
  Segments are treated as clonal (the open files carry no subclonal fractions), as with TCGA ASCAT.
  Sex comes from the open PCAWG donor clinical table if one exists; otherwise it is unknown, which
  excludes chrX, as now. The reads-per-clonal-copy filter uses the median `t_ref + t_alt` from
  the MAF. Whole-genome depth is lower than exome depth, so this frozen filter may drop more
  low-purity tumours. That is a consequence of the rule, not a reason to change it.
- Outputs go to `validation/pcawg/mutation_timing_pooled/`, tagged source `pcawg`. The MC3 outputs
  are untouched.

### 5. Pipeline sanity gate (blinded; pre-declared mark)

Before any Onca label is compared with any timing, compare **our** WGD-pool time with the published
`WGD.time` for tumours in both. **Proposed mark** *(Onca rule of thumb; Harry approves at step 1)*:
Spearman ρ ≥ 0.80 on ≥ 50 tumours. *Why this:* the two runs use the same SNVs, the same method
family and the same copy number, so they should rank tumours almost identically. A lower ρ means
our adapter is wrong (units, purity, coordinates), not that biology differs. The units of
`WGD.time` are unconfirmed, so a rank statistic is used.

- **Pass:** go to step 6.
- **Fail:** the check-1w comparison is **not run**. A pipeline bug may be fixed, but only one
  documented fix round, logged in the methods log, before any label–timing comparison has been
  computed. Then the gate is re-run once. A second fail stops the stage and is recorded.

### 6. Check 1w (decides)

`timing_check.py`'s event table and `check1` logic run on the PCAWG labels and timings, unchanged.
That includes the clarity rule (interval vs WGD interval), the excluded categories and
`_kind_stats`. **Marks are check 1's, verbatim:** agreement ≥ 0.80 **and** κ ≥ 0.60, on ≥ 100
clear gain events from ≥ 20 tumours, with ≥ 10 per mutation-timing class. Below that, "not enough
data". The "partly by construction" caveat from check 1 applies word for word and is stated
wherever 1w appears.

**Reported only (never decide):** the copy-neutral LOH row; agreement on the subset where Onca's
doubling call matches PCAWG `wgd_status`; the same excluding `wgd_uncertain`; per histology; and
the ambiguity shares on each side. Check 2 is not run on PCAWG; the runner skips it for this cohort
rather than writing tier output against TCGA paths.

**Outcome values for 1w:** pass / fail / not enough data, plus **not run**. "Not run" covers the
data gate stopping, the sanity gate failing twice, or a missing input. Under rule B, "not run"
counts like "not enough data": gain timing stays not validated. This is declared now, so the label
is not picked after a failure.

### 7. GRITIC cross-check (reported only)

From `PCAWG_timing_data.zip` (route table), segments are mapped to Onca's GRCh37 arms, using the
same dominant-state rule as timing. For each arm, GRITIC's before/after-WGD call is the
posterior-weighted share of routes that put the gain before the WGD. *My call:* clear if one side
has ≥ 0.80 posterior (mirrors the agreement mark); otherwise ambiguous. Reuse the logic of
`gritic_analysis/arm_pre_post.py` where it applies. Report:

- Onca vs GRITIC agreement and κ.
- MutationTimeR vs GRITIC agreement and κ. This directly measures check 1's "partly by
  construction" caveat: how often the parsimony route MutationTimeR assumes is the route GRITIC
  favours.

If GRITIC's build is not GRCh37, or its sample IDs cannot be joined (`icgc_sample_id` ↔ aliquot
uuid via the open timing table), the cross-check is recorded as "not run" with the reason. It
never blocks.

### 8. Verdict and status

`evolution_verdicts.py` reads check 1, check 1w (and GRITIC for display only). It applies rule B
to `evolution.timing.gain` and writes `validation_status_entries` as before. The evidence string
names both checks with their n and Wilson intervals. Then:

- Update `src/onca/data/validation_status.json`.
- Add a results section to `evolution-checks.md`.
- Add a methods-log entry.

User-facing wording for each outcome combination is drafted in the step-1 pre-declaration.

**How rule B is recorded** *(my call; Harry approves the text at step 1)*.
`validation_status.json` refuses `validated: true` while a counting check is "not checked".
Check 1's two entries therefore keep their "not checked" result, n 89, unchanged, and gain an
`owner_exception` naming rule B, the approval date and the 1w result. `counts_toward_status` is
not edited. So check 1 is still recorded and shown as "not enough data", and the exception is
visible in the record.

**Downstream scope** *(my call)*. `onca/evolution/reading.py` already gates gains on
`evolution.timing.gain`, so a pass makes gains count toward placement and "what comes next",
exactly as before 2026-11-28, when gains were last validated. This stage changes no product
behaviour. It flips the status, and then runs the existing reading, report and comparison tests
with the flag on. Check 2 (tiers) stays "not enough data" and its wording stays as shown today.

## Constraints

- GRCh37 throughout. Onca arm boundaries come from `arms(GenomeBuild.GRCH37)`.
- Runs in WSL via pixi, like the existing validation scripts. Downloads are resumable with sha256.
- Data stays under `ONCA_DATA_DIR`; nothing from the bucket is committed.
- Ruff only with `--check` or the env binary (repo-wide format gotcha).

## Left to the builder

- MAF streaming and parsing (the file is ~1 GB gzipped; filter to SNPs of kept aliquots while reading).
- How the PCAWG segment table becomes an Onca profile (via `load_profile` or an adapter).
- How `build_event_table` / `mutation_timing_pooled.run_all` take a cohort parameter instead of TCGA
  defaults, keeping the TCGA path working unchanged.
- Caching, resumability, test fixtures.
- Reading the GRITIC zip without loading the 4 GB posterior tables (only the route table is needed).

## Must-verify at the data gate (from the research report)

- Donor/aliquot and SNV counts in the open MAF.
- `WGD.time` units/scale. The sanity gate uses ranks, so the gate does not depend on this.
- GRITIC genome build, and its coverage of kept tumours.
- Bucket licence/terms. If none is found, record that and cite PCAWG (Nature 2020) and Gerstung 2020.
