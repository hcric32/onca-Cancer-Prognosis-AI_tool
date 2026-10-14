# Onca

Genome-instability and tumour-evolution analyst for cancer researchers. **Research use only.**

Design: `docs/superpowers/specs/2026-09-24-onca-design.md`. Developer setup: `docs/dev-setup.md`.

## Quick start (M1a CLI)

    pixi run onca reference fetch        # download + verify the TCGA reference release
    pixi run onca reference build        # compute reference distributions (slow, once)
    pixi run onca demo --out ~/onca-data/runs/demo
    pixi run onca analyse my_segments.tsv --build hg38 --cancer-type PRAD --out ~/onca-data/runs/mine
    pixi run onca validation fetch       # optional: TCGA PanCanAtlas files for the validation tests

Analyses: ploidy and fraction genome altered, whole-genome doubling, arm-level aneuploidy
(Taylor 2018), gene-level copy number for a 620-gene cancer panel, LOH fraction and homozygous
deletions, wGII (Burrell 2013) and CIN signatures (Drews 2022). Which methods have passed their
pre-registered validation, with any caveats, is in `src/onca/data/validation_status.json` and
`docs/validation/concordance-thresholds.md`.

Supported segment-file formats: `ascat`, `gdc_ascat` (the NCI GDC "Allele-specific Copy Number Segment" layout), `facets`, `purple`, `cnvkit` and `generic`.

Outputs are written to `results.json`, the contract used by the Onca agent and UI.

## Evidence behind each finding

Every finding comes with the evidence it was based on: the rule, how far the value is from the cutoff, whether the call changes under small changes to ploidy or thresholds, and the segments it came from.

    pixi run onca explain results.json --list          # every finding
    pixi run onca explain results.json wgd             # one finding: rule, margin, sensitivity, rows
    pixi run onca explain results.json arm 17p
    pixi run onca evidence build results.json --input my_segments.tsv   # rebuild the evidence bundle
    pixi run onca params show                          # every analysis parameter, default and range
    pixi run onca analyse my_segments.tsv --build hg38 --cancer-type PRAD --out out \
        --set wgd.counted_major_cn=1.5                 # change a parameter (or --params file.toml)

The evidence bundle (`evidence/` next to `results.json`) contains raw segments, so it stays on your machine. It is never sent to the model.

## Figures

Three figures from an analysis, drawn locally from `results.json` and its evidence bundle: genome-wide copy number, arm calls, and regions and genes. `--zoom` adds a fourth, a zoom view of one chromosome or region.

    pixi run onca plot results.json                       # writes figures/ next to results.json
    pixi run onca plot results.json --zoom chr11          # zoom on a chromosome
    pixi run onca plot results.json --zoom region:<id>    # zoom on a region (`onca explain results.json --list` shows the IDs)
    pixi run onca plot results.json --format svg,png      # exports: any of svg,png,pdf, or none
    pixi run onca plot results.json --set fig.cn_cap=6    # change a figure option
    pixi run onca plot results.json --style lab.toml      # house-style file
    pixi run onca figures options                         # every figure option, default and allowed values

The `figures/` folder holds an interactive page (`index.html`), the SVG/PNG/PDF exports, a chart specification for each figure drawn, `figures.json` (the options used) and `notes.txt`.

Running `onca plot` again replaces the `figures/` folder that Onca made last time. If a `figures/` folder exists that Onca did not make, nothing is written: move or rename it and run again.

- The page works offline: it loads nothing from the network, and its menu offers only local "Save as SVG/PNG" (no online editor, which would upload the chart and its data).
- Figures are local files. The agent package does not import the figures package, and the figures package does not import the agent package (checked by tests), so nothing here is passed to the model.
- The look (colours, sizes, layout) is a first-pass default that the owner will tune.

## Comparing tumours

`onca compare` sets two or more analysed tumours side by side, call by call, with the numbers behind each call.

    pixi run onca compare primary/results.json met/results.json --baseline primary --related --out cmp
    pixi run onca compare before=runs/a/results.json after=runs/b/results.json --out cmp   # give labels
    pixi run onca compare cmp.toml --out cmp                  # a saved setup (any number of tumours)
    pixi run onca compare ... --set compare.region_overlap=0.6
    pixi run onca plot cmp/comparison.json                    # four stacked figures in cmp/figures/
    pixi run onca plot cmp/comparison.json --zoom chr11

Each tumour must already be analysed: `onca compare` reads each tumour's `results.json` and its evidence bundle, and never re-analyses a tumour. A tumour is labelled by the name of the folder holding its `results.json`, or by `label=path`. `--baseline <label>` makes the comparison directional (each other tumour against the baseline); without it every pair is compared symmetrically.

Each finding in each pair gets exactly one verdict:

- **shared**: the same call in both tumours (two neutral calls are "shared" but are not counted as shared events).
- **only in X**: an event in tumour X and a neutral call in the other.
- **different**: both tumours have an event, but not the same one (for example a gain in one and a loss in the other).
- **partly overlapping**: two regions of the same type overlap, but by less than `compare.region_overlap` (default 0.5, reciprocal) of one or both.
- **shared, split differently**: one region in one tumour matches two or more regions in the other, which together meet the overlap rule.
- **not comparable**: the two findings were made under different analysis parameters, tool versions or Onca versions; the verdict says which.
- **not assessed**: at least one tumour has no result for the finding (a skipped tool, a withheld value, or chromosomes X and Y).

A verdict is **clear** when, in both tumours, the finding is not borderline and its sensitivity check holds. Otherwise it is **borderline**, and the output shows both values, both margins and which tumour is near its cutoff. A finding whose sensitivity was not checked also makes the verdict borderline. No new threshold is involved.

Measured values (ploidy, FGA, wGII, LOH fraction, homozygous-deletion fraction, aneuploidy score, CIN signature activities) are shown as both values and their difference, with no "same" or "different" label, because Onca has no measured figure for how much these vary between two samples of one tumour.

`--related` is your declaration that the tumours come from one patient. Onca reports it as "declared related by the user" and does not test it.

Two cautions apply to every "only in" verdict. A call missing from one tumour can reflect lower tumour purity or sampling in that sample, so Onca never writes "acquired" or "lost in". And each tumour was segmented separately, so breakpoints are not expected to match exactly. Arm calls are relative to each tumour's own baseline copy number; when the tumours' genome-doubling calls or baselines differ, the output says so first.

The four figures are the stacked copy number, the arm comparison, regions and genes, and a difference track. The difference track is a visual aid only: it is not a finding and has not been validated. Stacked figures draw at most 6 tumours by default (`fig.max_tumours`, up to 12); a larger set is refused for plotting, and `onca compare` still writes its tables. `--zoom chr11` redraws all four figures for that chromosome; `--zoom region:<id>` is refused for a comparison.

Re-running `onca compare` replaces the output folder that Onca made last time, including its `figures/`. If the folder exists and Onca did not make it, nothing is written. Tumours analysed on different genome builds are refused: Onca does not convert coordinates.
