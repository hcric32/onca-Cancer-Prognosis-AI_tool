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
