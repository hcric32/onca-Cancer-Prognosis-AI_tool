# Onca M1c sub-project 3: Multi-tumour comparison (design)

Status: design approved by the owner in conversation on 2026-10-14; awaiting review of this written spec.

## 1. Purpose and context

After the first live evaluation (2026-10-07) the owner asked to compare two or more tumours side by side, and questioned why Onca answers only about a single sample. The evidence layer (sub-project 1) records every call with its distance from the cutoff, and the figures (sub-project 2) draw one tumour on a genome axis. This sub-project compares several analysed tumours and draws them together.

Later sub-projects build on it:
- the wider chat (4) answers questions about a comparison;
- the browser interface (5) renders the same chart specifications;
- a later spec adds the cohort summary and the evolutionary questions (§2).

### Owner decisions (2026-10-14)

- **Priority of uses:** related tumours from one patient first (primary and metastasis, before and after treatment), then unrelated tumours side by side, then a small cohort.
- **First question to answer: what differs.** A call-by-call comparison with the numbers behind each call. Evolutionary ordering and a relatedness test are a follow-on.
- **Direction: both.** Symmetric by default ("shared", "only in A"); directional wording when the user names a baseline.
- **Approach: compare the calls, plus a difference track.** The call comparison is the product. The difference track is a figure for checking it by eye.
- **Real data: TCGA's own paired samples**, from the Genomic Data Commons (GDC), as a fixed, pre-registered set of about 12 pairs. Simulated pairs with planted changes carry the correctness tests.
- **Defaults proposed by the controller and accepted in conversation**, listed again in §11 for confirmation: a region-overlap fraction of 0.5 and a cap of 6 tumours in stacked figures.

### What was checked on 2026-10-14

- The ASCAT release Onca uses as its reference (`ascat_v3_tcga_snp6`, 10,674 rows) has exactly one tumour per patient. It contains no pairs.
- The GDC lists open-access "Allele-specific Copy Number Segment" files for TCGA. In the ASCAT2 workflow, 134 patients have two or more distinct tumour samples:

  | Sample types | Patients |
  |---|---|
  | Primary + recurrence | 43 |
  | Primary + metastasis | 27 |
  | Primary + additional new primary | 9 |
  | Three samples, mixed types | 9 |
  | Two samples both labelled primary | 46 |

- The ASCAT3 workflow has one tumour per patient, so it has no pairs.
- The files are on hg38 and have columns `GDC_Aliquot, Chromosome, Start, End, Copy_Number, Major_Copy_Number, Minor_Copy_Number`. Copy numbers are whole numbers. The files carry no purity or ploidy; both are optional inputs in Onca. Onca cannot read this layout yet (§12).
- **Not yet checked:** the GDC data-use terms (§9).

## 2. Scope

**In scope:**
- the `onca compare` command and the tumour-set file;
- matching findings across tumours, with verdicts and clear/borderline labels;
- region matching by overlap;
- the comparison output (`comparison.json` and tables);
- four comparison figures drawn by `onca plot`;
- the GDC pair fetch and the real-data check;
- errors, confidentiality guards and tests.

**Out of scope (later):**
- evolutionary ordering (trunk and branch events) and a test of clonal relatedness;
- the cohort summary for roughly 10 to 50 tumours (recurrence counts);
- chat about comparisons (sub-project 4);
- joint re-segmentation of samples;
- lifting coordinates from one genome build to another.

## 3. Using it

```
onca compare primary/results.json met/results.json --baseline primary --out cmp/
onca compare cmp.toml --out cmp/
onca plot cmp/comparison.json
```

- Each tumour has a short label. On the command line the label is the name of the folder holding `results.json`, or is given as `label=path`. Labels must be unique.
- `--baseline <label>` is optional. Without it the comparison is symmetric.
- `--related` declares that the tumours come from one patient. Without it they are treated as unrelated.
- The tumour-set file holds the same information for three or more tumours, or to keep the setup:

  ```toml
  related = true
  baseline = "primary"

  [[tumour]]
  label = "primary"
  results = "runs/p1-primary/results.json"

  [[tumour]]
  label = "met"
  results = "runs/p1-met/results.json"
  ```

- `onca compare` reads each tumour's `results.json` and its evidence bundle. It never re-analyses a tumour and never changes a single-tumour result.

## 4. How differences are decided

### What is compared

| Kind of finding | Matched by | Result |
|---|---|---|
| Genome doubling (WGD) | one per tumour | verdict |
| Arm gain or loss | arm name | verdict |
| Amplified genes | gene symbol | verdict |
| Regions | overlap on the genome (below) | verdict |
| Ploidy, wGII, LOH fraction | one per tumour | both values and their difference; no verdict |
| CIN signatures | signature name | both values; no verdict |

Comparisons are made between each pair of tumours. With a baseline, each other tumour is compared with the baseline only. Without a baseline, every pair is compared.

### Verdicts

- **shared**: the same call in both tumours.
- **only in X**: called in tumour X and not in the other.
- **not comparable**: the two findings were made under different analysis parameters, tool versions or Onca versions. The verdict states which.
- **not assessed**: at least one tumour has no result for the finding (a skipped tool, a withheld value, or chromosomes X and Y).

Every finding in every tumour gets exactly one verdict per pair.

### Clear or borderline

Each single-tumour finding already carries its margin from the cutoff, a borderline flag and a sensitivity status. A verdict is **clear** when, in both tumours, the finding is not borderline and its sensitivity status is "holds". Otherwise the verdict is **borderline**, and the output shows both values, both margins and which tumour is near its cutoff. A finding whose sensitivity was "not checked" makes the verdict borderline, with that reason stated.

This rule introduces no new threshold.

### Numeric values

Ploidy, wGII, LOH fraction and CIN signature activities are shown as both values and the difference. Onca gives no "same" or "different" label for them, because it has no measured figure for how much these vary between two samples of one tumour. CIN signatures follow their existing rule: withheld for whole-number input.

### Regions

- Two regions of the same type match when each covers at least `compare.region_overlap` of the other (reciprocal overlap). The default is 0.5.
- A pair that overlaps by less is reported as **partly overlapping**, with both overlap fractions shown.
- One region in a tumour that corresponds to two or more regions in the other, where together they meet the overlap rule, is reported as **shared, split differently**.
- A region with no overlapping region of its type in the other tumour is **only in X**.
- `compare.region_overlap` is a comparison parameter. It is listed by `onca params show`, recorded in `comparison.json`, and never marks a single-tumour result as custom.

### Wording

- Directional wording uses the labels: "only in met", "in both primary and met". Onca never writes "acquired", "gained later" or "lost in" a tumour, because an absent call can be a purity or sampling effect.
- Relatedness is reported as "declared related by the user". Onca does not test it.

### Standing caveats

Printed at the top of every comparison and on every figure:
- Arm calls are relative to each tumour's own baseline copy number. When the tumours' WGD calls or baselines differ, the output says so first.
- "Only in" can reflect lower tumour purity or sampling in the other sample.
- Each tumour was segmented separately, so breakpoints are not expected to match exactly.

## 5. Output

Written to the `--out` folder:
- `comparison.json`: schema version, Onca version, labels, baseline, declared relationship, comparison parameters, the SHA-256 of each tumour's `results.json`, the standing caveats that apply, and every verdict with its clear/borderline label and reason.
- `tables/`: `arms.tsv`, `genes.tsv`, `regions.tsv`, `values.tsv` and `difference.tsv`, at full precision, with a manifest of column meanings.
- A terminal summary: the caveats, then counts of each verdict split into clear and borderline, then the tables at display precision.

The folder carries the same "made by Onca" marker as the figures folder. `onca compare` refuses to write into a folder it did not make.

## 6. Figures

Drawn by `onca plot cmp/comparison.json`, which detects a comparison file. They reuse the figure options, house-style file, offline HTML page, exports and `--zoom` of sub-project 2.

1. **Stacked copy number.** One row per tumour on a shared genome axis, with the same colours and cutoff lines as the single-tumour figure. Each row uses its own tumour's cutoffs.
2. **Arm comparison.** Arms across, tumours down, coloured by call. Borderline calls are hatched. Arms whose verdict is not "shared" are outlined.
3. **Regions and genes.** Each tumour's regions on the shared axis. Matched regions are linked. Amplified genes are marked shared or only-in.
4. **Difference track.** Described below.

**Difference track.** Both tumours are cut at every breakpoint either has, giving intervals with one copy number per tumour. Each value is taken relative to its own tumour's baseline copy number (the baseline the arm calls use), and the two are subtracted. With a baseline tumour there is one track per other tumour. Without a baseline the track is drawn only when the set has exactly two tumours. The title states that the track is a visual aid, is not a finding and has not been validated. Intervals where either tumour has no data are left blank.

**Cap.** Stacked figures draw at most 6 tumours (figure option `fig.max_tumours`). A larger set is refused for plotting with a message that says so; `onca compare` still writes its tables.

## 7. Architecture

- **`onca.compare`** (new package):
  - `tumourset.py`: read the command line or the file, load each `results.json` and bundle, and run the checks of §8.
  - `match.py`: pair findings across tumours and assign verdicts and clear/borderline labels.
  - `regions.py`: reciprocal overlap, partial overlap and split detection.
  - `difference.py`: the common intervals and the baseline-relative difference.
  - `output.py`: `comparison.json`, the tables and the terminal summary.
  - `cli.py`: the `onca compare` command.
- **`onca.figures`**: a comparison data step that stacks the existing per-tumour tables, and four chart functions. The single-tumour data step is reused unchanged.
- **Dependencies:** `onca.compare` imports `onca.evidence` and core modules only. `onca.figures` may import `onca.compare`'s models to read `comparison.json`. `onca.agent` imports neither `onca.compare` nor `onca.figures`, and neither imports `onca.agent`. Tests check these walls.
- **Parameters:** `compare.region_overlap` joins the parameter registry in its own `compare` group, which is excluded from the single-tumour "custom parameters" label and from sensitivity.

## 8. Errors

All are reported in plain words, without a traceback, and name the tumour concerned.

| Situation | Behaviour |
|---|---|
| Fewer than two tumours | refuse |
| Duplicate labels | refuse; say which |
| `--baseline` names no tumour | refuse; list the labels |
| Different genome builds | refuse; Onca does not convert coordinates |
| Missing or damaged evidence bundle | refuse; give the `onca evidence build` command for that tumour |
| Different parameters or versions between tumours | continue; affected findings get "not comparable" |
| A tumour's `results.json` changed after `onca compare` ran | `onca plot` refuses; says to re-run `onca compare` |
| Output folder exists and was not made by Onca | refuse |
| Output folder holds anything besides `comparison.json`, `tables/` and `figures/` | refuse; list what (added 2026-10-14, final review) |
| A tumour's folder or the tumour-set file lies inside the output folder, or the output folder lies inside a tumour's folder | refuse (added 2026-10-14, final review) |
| More tumours than `fig.max_tumours` | `onca plot` refuses; tables are unaffected |

Onca does not repair these on the user's behalf. Rebuilding evidence needs the original input file, and converting between builds would move breakpoints without validation.

## 9. Real-data check

- **Terms first.** Before any fetch code is written, the GDC data-use terms are read and recorded in the methods log. If they forbid the planned use, work stops and the owner is told.
- **Selection rule, committed before any pair is analysed.** About 12 patients from the ASCAT2 listing with a primary and one other tumour sample of a different type, spread across recurrence and metastasis and across cancer types. Patients whose two samples are both labelled primary are excluded, because the listing does not say whether those are separate regions or repeat profiling. The rule is deterministic (sorted by patient identifier within each stratum), so it cannot be tuned to results.
- **Fetch.** `onca validation fetch-pairs` downloads the listed files into `~/onca-data`, outside the repository, and verifies checksums.
- **What the check asserts:** every pair compares without error; every finding has exactly one verdict; verdict counts add up; all four figures render to SVG. It asserts structure, not biology, because no truth set exists for these pairs.
- **Known limits, stated in the output of the check:** the copy numbers are whole numbers, so CIN signatures are withheld; reference percentiles for these samples come from a different caller run than the reference cohort and are not part of the comparison.

## 10. Testing

- **Planted changes.** A real tumour and an edited copy (an arm loss added, an amplification removed, a region shifted, a region split, a genome doubling). The comparison must report exactly the planted changes.
- **Self-comparison.** A tumour against itself: all shared, nothing only-in, an empty difference track.
- **Symmetry.** Swapping two tumours gives the mirror-image result.
- **Borderline.** A call placed just either side of a cutoff gives a borderline verdict, never a clear one.
- **Not comparable.** Tumours analysed with different parameters get that verdict on the affected findings only.
- **Regions.** Overlap exactly at, just above and just below the fraction; partial overlap; one-to-many splits.
- **Errors.** Each row of §8.
- **Figures.** Structural tests on the chart specifications; the cap; the difference-track title wording.
- **Guards.** Import walls; `check-files` refuses committed comparison output; the offline page makes no network request.
- **Defaults unchanged.** Single-tumour `results.json` stays byte-identical on the 12 evaluation tumours.

## 11. Open items

For the owner:
- ~~Confirm `compare.region_overlap = 0.5`.~~ **Confirmed by the owner (Harry) on 2026-10-14**, in conversation ("ok all looks good go ahead"). It is the controller's proposal, not a published value; it is a new Onca convention.
- ~~Confirm the cap of 6 tumours in stacked figures.~~ **Confirmed by the owner (Harry) on 2026-10-14**, in the same conversation.

For the plan:
- Read and record the GDC data-use terms (§9) as the first task.
- Decide the exact strata and counts of the selection rule from the listing, before analysing any pair.
- Establish whether the "primary + primary" patients are separate regions; until then they stay excluded.

## 12. Amendments made while planning (2026-10-14)

Found while reading the code for the plan. Each changes a detail of §2-§9, not the approach.

- **The GDC file layout is not yet readable (§1, §9).** Onca's loader does not recognise the GDC columns (`Chromosome, Start, End, Copy_Number, Major_Copy_Number, Minor_Copy_Number`). The statement that these files load as they are was wrong. The loader gains a `gdc_ascat` format; this is in scope.
- **A fifth verdict, "different" (§4).** Arm and gene calls have more than two states. When both tumours have an event but not the same one (gain in one and loss in the other; amplification in one and gain in the other), the verdict is **different**, with both calls shown. "Only in X" is kept for an event in one tumour and a neutral call in the other.
- **Genes (§4).** Every panel gene's call is compared and written to the table. The terminal summary lists only genes that are amplified or deep-deleted in at least one tumour.
- **"Shared" covers neutral calls too (§4).** Two neutral arms are "shared" but are not counted as shared events in the summary.
- **`compare.region_overlap` lives in its own small registry (§4, §7)**, shown by `onca params show` under a separate heading. It is not accepted by `onca analyse`, so it can never mark a result as custom.
- **Arm comparison figure (§6).** Vega-Lite cannot hatch a fill. Borderline calls use the thick outline already used in the single-tumour arm figure, and arms that differ carry a marker.
- **Regions and genes figure (§6).** Matched regions are not joined by lines. Each region is drawn in its tumour's row and styled by verdict (shared, partly overlapping, only in), with its match described in hover text and in `notes.txt`.
- **Zoom on a comparison (§6).** `--zoom chr11` redraws all four figures for that chromosome. `--zoom region:<id>` is refused for a comparison, because a region id belongs to one tumour.
- **Stacked rows do not pan or zoom with the mouse (§6).** Hover text works. This avoids a Vega-Lite limit on shared interactive axes across stacked charts.
- **Fetch checksums (§9).** GDC publishes an MD5 for each file. The fetch verifies that MD5, and the chosen pairs, file ids and MD5s are committed before any pair is analysed.
