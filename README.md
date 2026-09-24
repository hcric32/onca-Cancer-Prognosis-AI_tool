# Onca

Genome-instability and tumour-evolution analyst for cancer researchers. **Research use only.**

Design: `docs/superpowers/specs/2026-09-24-onca-design.md`. Developer setup: `docs/dev-setup.md`.

## Quick start (M1a CLI)

    pixi run onca reference fetch        # download + verify the TCGA reference release
    pixi run onca reference build        # compute reference distributions (slow, once)
    pixi run onca demo --out ~/onca-data/runs/demo
    pixi run onca analyse my_segments.tsv --build hg38 --cancer-type PRAD --out ~/onca-data/runs/mine

Outputs are written to `results.json`, the contract used by the Onca agent and UI.
