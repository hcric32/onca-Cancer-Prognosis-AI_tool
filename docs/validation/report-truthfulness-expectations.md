# Report truthfulness — real-data expectations

Spec: `docs/superpowers/specs/2026-12-11-onca-report-truthfulness-design.md`, section 6.2.
Plan: `docs/superpowers/plans/2026-12-11-onca-report-truthfulness.md`, Task 7.

Written and committed **before** the bundles were rebuilt or the reports re-rendered.
Each line is marked PASS or FAIL after the re-render; the result column is empty until then.

## How each expectation was checked against the files first (2026-12-11)

The liver bundle on disk (`~/onca-data/analyses/PCAWG-liver-eb1792ee-subclonal/evidence`) is schema 1, built
2026-12-10. It has no flip-point, peak or placement columns yet, so those lines were checked against the
underlying numbers instead:

- Ploidy is 1.90 (`ploidy_source: segments`), which rounds to 2. The baseline range is therefore 1.50–2.50.
- Region `amplification-6-39681` (chr6:39,681–57,330,015) covers seg00051–seg00062. Every segment is at 4.0,
  except seg00059 at 6.0 and seg00061 at 5.0. Arm 6p is called gain (weighted copy number 4.01).
- An amplification needs at least twice the ploidy, so the cn-4.0 segments stop counting above ploidy 2.0001.
  seg00059 and seg00061 are not next to each other (seg00060 lies between them, at 4.0), so they become two
  separate regions. Spec 6.2 says only "just above ploidy 2.00". The "splits into 2 regions" wording is the
  controller's own check, added here.
- Region `amplification-6-63885935` (seg00066, 4.0) starts at 63,885,935, past the 6q start (63,300,001).
  Arm 6q is called loss.
- In genes.csv, IRF2 has `partial=true` and copy number 0.1003 as its state share, so it should show about 10%.
- Purity is 0.813 with `purity_source: user` in results.json.
- `homdel_fraction` is 5.76e-05 (0.0058%), shown today as "0%".
- TP53, MAP2K4 and NCOR1 are 17p loss at copy number 1.0. MYC is 8q gain at 3.0. BRCA1 is 17q gain at 3.0.

Changes from spec 6.2:

- Spec wording "6q is called lost" is written here as "6q, which is called loss". That is how the report
  words arm calls.
- The two coverage checks (build and render) are added as an expectation, as the plan says.

## Liver — PCAWG eb1792ee (subclonal)

| # | Expectation | Result |
|---|---|---|
| L1 | TP53, MAP2K4 and NCOR1 (17p), MYC (8q) and BRCA1 each appear with state and copy level | |
| L2 | The 6p region shows peaks seg00059 (6.00) and seg00061 (5.00) on a 4.00 base | |
| L3 | The 6p region's flip point is just above ploidy 2.00, where it splits into 2 regions | |
| L4 | The chr6:63.9 Mb region is titled 6q and says 6q is called loss | |
| L5 | IRF2 shows as partial with its share | |
| L6 | Purity shows "supplied by you" | |
| L7 | The homozygous-deletion share shows "<0.01%" | |
| L8 | The ploidy-not-informative line appears with "1.50–2.50" | |
| L9 | No changed gene is missing: the build coverage check and the render coverage check both pass | |

## Demo — TCGA-3C-AAAU

These are written after its bundle is rebuilt, as spec 6.2 says, and before its report is re-rendered.

Checked against the rebuilt schema-2 bundle (`~/onca-data/analyses/TCGA-3C-AAAU-demo/evidence`):

- Ploidy is 2.5928 and purity is 0.77. Both are `input: supplied`. Ploidy rounds to 3, so the baseline range is
  2.50–3.50.
- No finding is marked not_informative. Sensitivity counts are 574 changes, 103 holds and 28 not checked.
  649 findings have a flip point. Arm 1p, for example, flips to gain below 2.50 and to loss at 3.50.
- `homdel_fraction` is exactly 0.
- Region `amplification-11-69232797` (CCND1, FGF19, FGF4, FGF3, FOLR1) sits on 11q, base 6.00, with peak
  seg00065 at 8.00. Region `amplification-12-68577777` (MDM2, FRS2) sits on 12q, flat at 19.00, with no peaks.
- The build coverage check passed on rebuild. A failure would have stopped the build.

| # | Expectation | Result |
|---|---|---|
| D1 | Ploidy and purity show "supplied by you" | |
| D2 | The ploidy-not-informative line is absent | |
| D3 | Ploidy tests are informative: flip-point wording appears (e.g. arm 1p with 2.50 / 3.50) | |
| D4 | The CCND1 region is placed on 11q and shows peak seg00065 (8.00) on a 6.00 base | |
| D5 | The homozygous-deletion share shows "0%" (a true zero), not "<0.01%" | |
| D6 | No changed gene is missing: both coverage checks pass | |
