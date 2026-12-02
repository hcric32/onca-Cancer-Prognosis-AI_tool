# Onca — mutation-timing coverage (GDC open SNVs) — design

Status: APPROVED by Harry 2026-12-02 (calls accepted as drafted: >= 2 callers + PASS; gate 0.90 / κ 0.80 on >= 30 events; <= 300 overlap tumours, fixed seed). Branch `m1c-timing-coverage`.

## Why

Gain timing (evolution check 1) is "not enough data": 89 clear gain events, frozen floor 100
(`docs/validation/evolution-checks.md`, results 2026-11-28). While it is not validated, no arm
event counts toward placement or "what comes next" — the forward-looking part of Onca (CN events
→ where the tumour is heading). 825 of 4,531 Onca-doubled TCGA tumours have no mutation timing:

- 441 are in MC3 but have zero PASS SNVs — 412 flagged `wga` (whole-genome-amplified DNA; OV 210,
  BRCA 131), 24 `native_wga_mix`.
- 384 are not in MC3 at all (OV 121, GBM 49, KIRC 46, BRCA 32, COAD 27, …).

(Counted 2026-12-02 from the MC3 public MAF and `evolution_labels.tsv`.)

## Goal

Time the reachable missing tumours with the same MutationTimeR method, from an honest source,
under rules written down before running, and re-run check 1 with the frozen marks.

## Non-goals / anti-goals

- No change to any frozen mark, n floor, clarity rule or SNV-per-arm minimum.
- No SNVs from amplified DNA (allele fractions distorted; MutationTimeR times from them).
- No second attempt if the result misses: whatever comes out is reported, and the next lever is
  whole-genome truth (separate research item), not more relaxing.
- Not re-timing tumours that already have MC3 timing (one source per tumour).

## Expected outcome (said before running)

~2.4 clear events per 100 timed tumours, and the missing tumours are SNV-poor, so expect roughly
+5–15 events: about a coin flip to reach 100. A pass would be thin (n ≈ 100, one exome source) and
is shown with its n and Wilson interval wherever the verdict appears.

## Approaches considered

1. **GDC open masked somatic MAFs for tumours not in MC3, amplified DNA excluded (chosen).**
   Honest, same timing method, pre-declared. Cost: hg38 → hg19 SNV liftover; a second calling
   pipeline (handled by the concordance gate below).
2. Relax the MC3 filter to admit `wga` SNVs — rejected: distorted VAFs; also changes rules after
   seeing the result.
3. Relax the clarity rule / SNV minimum — rejected: frozen registry.
4. Whole-genome truth (PCAWG etc.) — the right long-term fix but controlled access; becomes a
   separate research item.

## Design

1. **Pre-declaration (first commit, before any SNV is timed).** A new section in
   `docs/validation/evolution-checks.md`, "Coverage addition 2026-12 (pre-declared)", stating the
   source, every rule below and the gate mark. Harry approves it (human gate); its commit hash is
   recorded like the registry approval.
2. **Data gate.** Query the GDC API for open "Masked Somatic Mutation" MAFs for the 825 untimed
   doubled tumours; keep primary-tumour aliquots (sample type 01) whose analyte letter (barcode
   character 20) is `D`. Exclude `W`, `G`, `X` (amplified DNA). Record counts by cancer type and
   reason. If zero tumours remain, stop and record.
3. **SNV rule (GDC):** Variant_Type SNP; t_ref_count and t_alt_count present; FILTER PASS;
   called by ≥ 2 callers in the `callers` column *(my call: closest to MC3's multi-caller
   ensemble; Harry can change it at the gate)*. Lift hg38 → hg19 with the UCSC chain; drop SNVs
   that fail or change chromosome; count drops per tumour.
4. **Timing:** same `mutation_timing.R` / pooled pass, same hg19 ASCAT segments and purity the
   Onca labels came from, so labels and truth share one copy-number profile. Outputs go to a
   separate folder tagged with source `gdc`; the MC3 outputs are untouched.
5. **Source concordance gate (pre-declared, Harry approves the mark).** On a pre-declared
   sample of tumours that have both MC3 and GDC SNVs (≤ 300, fixed seed 20261202; amended at plan
   review 2026-12-02: every MC3-timed tumour with ≥ 1 clear MC3 gain first, then random fill from
   tumours with ≥ 1 timed gain — a purely random 300 gives ~9 clear events), time with each source
   and compare clear gain labels. Proposed mark *(Onca rule of thumb, mirrors check 3a)*:
   agreement ≥ 0.90 and κ ≥ 0.80 on ≥ 30 clear events. Fail or not enough data → GDC events are
   **not** added to check 1; reported only.
6. **Re-run check 1** (and 2) with MC3 + GDC events pooled, frozen marks, report per source as
   well as pooled. Update validation status from the runner as before; methods log entry.

## Left to the builder

GDC query mechanics (reuse `src/onca/reference/sources.py` / `gdc_pairs.py` patterns), liftover
library, caching and resumability (as `mutation_timing.py`), test fixtures.

## Follow-up recorded (not this stage)

Research item: open whole-genome somatic SNV sources with VAF counts + allele-specific CN +
purity (PCAWG/ICGC open tier, POG570, Nik-Zainal 560, CPTAC WGS, Hartwig application).
