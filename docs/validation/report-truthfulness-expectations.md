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
| L1 | TP53, MAP2K4 and NCOR1 (17p), MYC (8q) and BRCA1 each appear with state and copy level | PASS: TP53, MAP2K4, NCOR1 loss 1.00 on the 17p line; MYC gain 3.00 on the 8q line. BRCA1 gain 3.00 (17q) appears only in the chr17 Detail, because of the 8-name cap on the visible line |
| L2 | The 6p region shows peaks seg00059 (6.00) and seg00061 (5.00) on a 4.00 base | PASS: "6.00 copies at chr6:36.79–37.43 Mb (seg00059), 5.00 at 47.04–47.72 Mb (seg00061), on a 4.00-copy base" |
| L3 | The 6p region's flip point is just above ploidy 2.00, where it splits into 2 regions | PASS: "splits into 2 smaller regions (chr6:36,789,153-37,431,033; chr6:47,035,359-47,715,115) if Onca's ploidy estimate is just above ploidy 2.00" |
| L4 | The chr6:63.9 Mb region is titled 6q and says 6q is called loss | PASS: titled "chr6 (6q) amplified region"; "on 6q, which is called loss" |
| L5 | IRF2 shows as partial with its share | FAIL (first render): "segments differ" shown, but not the share (90% at 0.00, the rest at 1.00) |
| L6 | Purity shows "supplied by you" | PASS: "81.3% · supplied by you" |
| L7 | The homozygous-deletion share shows "<0.01%" | PASS: "<0.01% · validated method · biology checks 1 of 1 passed" |
| L8 | The ploidy-not-informative line appears with "1.50–2.50" | FAIL (first render): the line is absent. Status needs every point to be uninformative, and arm cutoff points never are |
| L9 | No changed gene is missing: the build coverage check and the render coverage check both pass | PASS: build and render both completed (each check raises if a gene is missing) |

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
| D1 | Ploidy and purity show "supplied by you" | PASS: "2.59 · supplied by you", "77% · supplied by you" |
| D2 | The ploidy-not-informative line is absent | PASS: absent |
| D3 | Ploidy tests are informative: flip-point wording appears (e.g. arm 1p with 2.50 / 3.50) | PASS: e.g. "19 arm calls change if your ploidy is just below ploidy 2.50" |
| D4 | The CCND1 region is placed on 11q and shows peak seg00065 (8.00) on a 6.00 base | PASS: "on 11q, which is called loss"; "8.00 copies at chr11:69.23–70.23 Mb (seg00065), on a 6.00-copy base" |
| D5 | The homozygous-deletion share shows "0%" (a true zero), not "<0.01%" | PASS: "0% · validated method" |
| D6 | No changed gene is missing: both coverage checks pass | PASS: build and render both completed |

## Run notes (2026-12-11)

- Bundles were rebuilt from their inputs at schema 2 (onca `fa4fed9`). Copies of the v1 bundles are in
  `~/onca-data/scratch/truthfulness/v1-backup/`.
- The stored `report.json` files were written from the v1 evidence, so their checksums no longer match. Both
  reports were therefore re-rendered in summary-only mode: the model's summary lines are dropped (no link to a
  current finding) and the deterministic report body renders in full. The expectations test only that body.
- L5 and L8 failed on the first render. Both were fixed before the Claude Science read, and the results of the
  second render are recorded below.

### Second render (after fix `00355a8`; display code only, so no bundle rebuild)

| # | Result |
|---|---|
| L5 | PASS: visible line "genes IRF2 (partial: 90% of the gene at 0.00; the rest at 1.00)"; the Detail "segments differ (90% of the gene at 0.00 …" |
| L8 | PASS: first line of "Calls that depend on assumptions": "Ploidy tests are not informative for arm calls, the aneuploidy score and gene gain/loss here: the baseline stays 2 copies for any ploidy from 1.50–2.50 … The nearest ploidy that changes these calls is just above 2.50 or just below 1.50." |
| D2 | PASS (re-checked): still absent from the demo |
| others | Unchanged: the fix touches only these two renderings |

All 15 expectations pass.

### Final render (after the Claude Science fix wave `bff7a43..739459b` and the final-review fixes `76f5d11`)

All 15 expectations re-checked against the re-rendered reports: all pass. Two wording changes the fixes intended:
- D3 now reads "at ploidy 2.50 or below", because the call changes at 2.50 itself.
- The demo's odd baseline range no longer reads as inclusive.
