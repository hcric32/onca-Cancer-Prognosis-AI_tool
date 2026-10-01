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
