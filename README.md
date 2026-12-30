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
deletions, wGII (Burrell 2013) and CIN signatures (Drews 2022). For a genome-doubled tumour, an
evolution path places arm changes before or after the doubling where the allele counts allow it. With
`--cancer-type`, the tumour is also set against TCGA tumours of that type. Which methods have passed their
pre-registered validation, with any caveats, is in `src/onca/data/validation_status.json` and
`docs/validation/concordance-thresholds.md`.

Supported segment-file formats: `ascat`, `gdc_ascat` (the NCI GDC "Allele-specific Copy Number Segment" layout), `facets`, `purple`, `cnvkit` and `generic`.

Tumour suppressor check: the same `--mutations` file, when it is a MAF with gene names and effects, also lets Onca say for each of 196 tumour suppressors whether both copies appear to be hit: "two hits", "two hits, likely", "possible", "uncertain", "one hit", "no hit found" or "can't tell", with the mutation, the segment and the source of each label. A missense change counts only with a clean ClinVar pathogenic label or a hotspot label in the file. Only one narrow case has support in different tumours: "two hits, likely" for a breaking TP53 mutation with one copy of TP53 left, in whole-genome data. It passed four registered checks on whole genomes outside TCGA. All 79 such tumours got this answer, but the mutated-copy test rarely says no with one copy left: about 89% of other mutations on the same segments passed it too. The checks used copy number agreed by several programs; copy number from a single program was not tested, and that support means that the answer fits known TP53 patterns, not that both copies are proven hit. Everything else is not validated: "two hits, likely" failed one of its five registered checks on 8,265 TCGA tumours (70.3% of tumours with a breaking TP53 mutation got it; the mark was 75%), and "two hits" rests on deep-deletion calls, which are not validated. See `docs/validation/two-hit-checks.md` and `docs/validation/two-hit-checks-pcawg.md`.

Outputs are written to `results.json`, the contract used by the Onca agent and UI.

Optional subclonal evidence: add `--mutations tumour.maf --assay wgs` (MAF or VCF with read counts; `--assay` is `wgs`, `exome` or `panel`; `--mutation-sample` picks a sample in a multi-sample file). Onca runs PyClone-VI (installed in the default environment) and reports yes, no or not enough data for a detectable subclonal population, plus an approximate clonal fraction. The presence answer agrees with simulated tumours, for whole-genome input only; the clonal fraction disagreed with them and tends to read high. Exome and panel input is shown with an outside-validation flag. Onca never reports a clone count.

## Evidence behind each finding

Every finding comes with the evidence it was based on: the rule, how far the value is from the cutoff, whether the call changes under small changes to ploidy or thresholds, and the segments it came from.

    pixi run onca explain results.json --list          # every finding
    pixi run onca explain results.json wgd             # one finding: rule, margin, sensitivity, rows
    pixi run onca explain results.json arm 17p
    pixi run onca evidence build results.json --input my_segments.tsv   # rebuild the evidence bundle
    pixi run onca params show                          # every analysis parameter, default and range
    pixi run onca analyse my_segments.tsv --build hg38 --cancer-type PRAD --out out \
        --set arm.altered_fraction=0.9                 # change a parameter (or --params file.toml)

The evidence bundle (`evidence/` next to `results.json`) contains raw segments, so it stays on your machine. It is never sent to the model.

## Figures

Figures from an analysis, drawn locally from `results.json` and its evidence bundle:

- **1** genome-wide copy number, **2** arm calls, **3** regions and genes;
- **4** a zoom view of one chromosome or region, only with `--zoom`;
- **5** the evolution path and **6** the evolution map;
- **7** arm gains and losses against the tumour's own baseline, and **8** where the tumour sits among TCGA tumours of its type;
- **9** the cancer-cell fraction of each SNV, only when a subclonal fit was made (`--mutations`).

A figure with nothing to draw (for example figure 8 without a cancer type) says why.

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
    pixi run onca plot cmp/comparison.json                    # stacked figures in cmp/figures/
    pixi run onca plot cmp/comparison.json --zoom chr11

Each tumour must already be analysed: `onca compare` reads each tumour's `results.json` and its evidence bundle, and never re-analyses a tumour. A tumour is labelled by the name of the folder holding its `results.json`, or by `label=path`. A saved setup (`.toml`) has a `[[tumour]]` entry with a `label` and a `results` path for each tumour, and optionally `baseline = "<label>"` and `related = true` above them. `--baseline <label>` makes the comparison directional (each other tumour against the baseline); without it every pair is compared symmetrically.

Each finding in each pair gets exactly one verdict:

- **shared**: the same call in both tumours (two neutral calls are "shared" but are not counted as shared events).
- **only in X**: an event in tumour X and a neutral call in the other. For a region: none of its type in the other tumour, which must have been measured over at least `compare.region_overlap` of it.
- **different**: both tumours have an event, but not the same one (for example a gain in one and a loss in the other).
- **partly overlapping**: two regions of the same type overlap, but by less than `compare.region_overlap` (default 0.5, reciprocal) of one or both.
- **shared, split differently**: one region in one tumour matches two or more regions in the other, which together meet the overlap rule.
- **not comparable**: the two findings were made under different analysis parameters, gene panel versions, tool versions or Onca versions; the verdict says which.
- **not assessed**: at least one tumour has no result for the finding (a skipped tool, a withheld value, an arm that was not called, chromosomes X and Y, or a region the other tumour's segments do not cover). When a whole tool (arm calls, or gene and region calls) did not run or failed in a tumour, that tool gets one "not assessed" verdict naming the tumour and the reason, and the summary heading starts "not assessed in <label>"; it never reads as "no events".

Regions are matched within one type. An amplification in one tumour and a deep deletion (or another type) over the same span in the other give two "only in" verdicts, one for each tumour, not one "different": "only in A" does not mean nothing is there in B.

Arms, genes and regions are compared on total copy number only. Copy-neutral LOH is not compared by arm or gene, and the output says so. Each verdict carries the validation status of the calls behind it.

A verdict is **clear** when, in both tumours, the finding is not borderline and its sensitivity check holds. Otherwise it is **borderline**, and the output shows both values, both margins and which tumour is near its cutoff. A finding whose sensitivity was not checked also makes the verdict borderline. No new threshold is involved.

Measured values (ploidy, FGA, wGII, LOH fraction, homozygous-deletion fraction, aneuploidy score, CIN signature activities) are shown as both values and their difference, with no "same" or "different" label, because Onca has no measured figure for how much these vary between two samples of one tumour.

`--related` is your declaration that the tumours come from one patient. Onca reports it as "declared related by the user" and does not test it.

Two cautions apply to every "only in" verdict. A call missing from one tumour can reflect lower tumour purity or sampling in that sample, so Onca never writes "acquired" or "lost in". And each tumour was segmented separately, so breakpoints are not expected to match exactly. Arm calls are relative to each tumour's own baseline copy number; when the tumours' genome-doubling calls or baselines differ, the output says so first.

The figures are (1) the stacked copy number, (2) the arm comparison, (3) regions and genes, (4) a difference track, (5) each tumour's evolution map and (6) each tumour's arm gains and losses against its own baseline. In the regions figure a region is filled when it is shared in every pair it takes part in, has a dashed outline when partly overlapping or split differently, and a solid outline when no tumour it was compared with has it (with `--baseline`, each tumour is compared with the baseline only). With three or more tumours a region can be shared with one tumour and only in its own against another; it then has a dotted outline, and the hover text gives every pair's verdict. Regions that are not assessed or not comparable are grey with no outline, and a tumour whose regions were not assessed is named with the reason. The difference track is a visual aid only: it is not a finding and no check covers it. Each tumour is taken relative to its own baseline, so a genome doubling alone shows little or no difference; when a tumour has no baseline recorded, the track is blank and the comparison says so. Stacked figures draw at most 6 tumours by default (`fig.max_tumours`, up to 12); a larger set is refused for plotting, and `onca compare` still writes its tables. `--zoom chr11` redraws all the figures for that chromosome; `--zoom region:<id>` is refused for a comparison.

Re-running `onca compare` replaces the output folder that Onca made last time as a whole, including its `figures/`. So `onca compare` refuses, and writes nothing, when:

- the folder exists and Onca did not make it;
- it holds anything besides `comparison.json`, `tables/` and `figures/` (the message lists what), so move your own files out first;
- a tumour's folder (its `results.json` and `evidence/`) or the tumour-set `.toml` lies inside it;
- it lies inside a tumour's folder (Onca never writes into a tumour's folder).

Keep the `.toml` next to, not inside, the output folder. Tumours analysed on different genome builds are refused: Onca does not convert coordinates.

## Report

    pixi run onca report results.json                       # writes report.md, report.html and report.json
    pixi run onca report results.json --out reports/mine    # default: next to results.json
    pixi run onca report results.json --preview             # show the request and confirm before sending
    pixi run onca report results.json --input my_segments.tsv   # rebuilds missing or stale evidence first

`onca report` needs a model API key. The model writes only the summary and direction sections; Onca checks each line, removes the ones that fail, and writes everything else itself from the results and the evidence bundle. It sends the same summaries and findings index as a chat about one tumour (see "What leaves the machine" below), and every request is recorded: `pixi run onca egress log` lists them.

## Chat

`onca chat` answers questions about an analysis or a comparison, in plain language, with every number inserted by Onca from the results. It needs a model API key and sends only what is listed below.

    pixi run onca chat results.json                       # one analysed tumour
    pixi run onca chat results.json --input my_segments.tsv   # also allows re-runs
    pixi run onca chat cmp/comparison.json                # a comparison made by `onca compare`
    pixi run onca chat results.json --preview             # show each request and confirm before sending

On a single tumour, the chat explains calls from the evidence layer: the rule, the margin from the cutoff, whether the call holds under small changes, and which chromosome or arm a finding sits on. Example questions: "why was whole-genome doubling called?", "where are the losses?", "which arms were borderline, and why?".

On a comparison, tumours are shown by your labels on screen, and the chat starts by listing which letter is which tumour ("Tumours: A = left, B = right"). In questions, call them tumour A, tumour B. A question that names a label which could identify someone (anything but a single letter or a plain-vocabulary word, matched as a whole name, in any case) is not sent, and the message lists the letters to use instead. Answers about a pair lead with Onca-written caveat lines (baseline or genome-doubling differences first; the purity caveat after any "only in" verdict). The comparison chat never describes how one tumour evolved from another: words such as "acquired", "clonal" or "evolved" are removed from claims. A comparison of more than 6 tumours is refused for chat.

What leaves the machine: summaries of the findings, a compact index of them, the results of evidence lookups, and the typed results of re-runs and draws. For the tumour suppressor check this means gene names, answers, copy-number state, kinds of mutation, label sources and which genes had a mutation left out by the file's FILTER column or that Onca could not place or judge, never a mutation's position, bases, protein change or read counts. The index holds each finding's ID and title, and for a region these include its chromosome, start and end position. Never the segments themselves, file paths, or your tumour labels: every tumour is sent as a letter key (A, B, ...), and a label from the plain vocabulary (primary, met, relapse, baseline, ...) is added as its role. Chat never changes `results.json`, the evidence folder or a comparison folder.

Each result carries two labels. "Calculated correctly" says whether Onca was checked to do what its method describes. "Independent evidence" says whether evidence that Onca did not start from agrees, disagrees or was not tested, and names that evidence. The labels describe checks of each method across many tumours, real or simulated, not a check of your tumour's results; neither is proof that a result is right. In the chat, Onca writes the statements about support, not the model: sentences in which the model does so are cut, though an unusual phrasing can get through. Where independent evidence disagrees with a result the answer uses, or has not tested it, a short note says so beside the value or in a closing line. If you ask how far a result can be trusted, Onca is designed to print its own record for that result: its labels in full, with any limit. The model is sent only which results are weakly supported, not the labels. Analyses saved before the two labels keep their old "validated" or "not validated" label, with a line saying so; two-hit answers and the list of checks that fell short always use the current records.

Re-runs and figures. With the segments file given by `--input`, you can ask for a re-run ("what if amplification needed three times ploidy?") with any analysis parameter (`onca params show` lists them with their ranges); a name or value outside the range is refused and nothing runs. Re-runs are exploratory, are labelled so, and come with a list of what changed. For a comparison, give `--input LABEL=PATH` once per tumour you want to re-run (`onca chat cmp/comparison.json --input left=left.tsv --input right=right.tsv`); re-running one tumour with new settings makes the affected verdicts "not comparable", and re-running all applies the 300 s limit to each tumour. You can also ask for figures ("show me chromosome 8", "make deletions red in the genome-wide figure"): they are written as SVG with an `index.html` and opened in your browser. Chat files go to `ONCA_DATA_DIR/chat/<session>/runs/` and `.../figures/`; the paths are printed on screen but never sent to the model, which is told only which figures were drawn and with which options.

## Browser interface

    pixi run onca ui                 # starts the server and opens your browser
    pixi run onca ui --no-browser    # only print the link
    pixi run onca ui --port 9000     # default 8765; the next free port is used if it is taken

Onca prints a start link such as `http://127.0.0.1:8765/?token=...`. Open it once: it sets a session cookie and moves to the home page. The server listens on `127.0.0.1` only (never the network); every page needs that cookie, so a link or tab from an earlier run says "Onca was restarted: open the new link from the terminal." and you open the new link. The link carries a secret, so do not share it.

From the browser you can analyse a segments file or import a `results.json`, look at each finding and its evidence, draw and export the figures with style options, compare saved analyses, chat about an analysis or comparison (with an optional preview of each model request before it is sent), write a report and see what was sent to the model (the audit page). It shows the same numbers and wording as the CLI and the files. Chat and reports need `ANTHROPIC_API_KEY` in the environment that runs `onca ui`; everything else works without it.

Under WSL2 run `onca ui` inside WSL and open the printed link in your Windows browser (WSL forwards `localhost`); Onca tries `wslview`, then `explorer.exe`, to open it for you.

Where files go (all under `ONCA_DATA_DIR`, default `~/onca-data`): analyses `analyses/<sample>-<timestamp>/`, comparisons `comparisons/<name>-<timestamp>/`, and everything else the interface writes under `ui/`: `ui/uploads/` (temporary uploads), `ui/inputs/<analysis>/` (the segments file kept so chat can re-run), `ui/figures/` (figure exports), `ui/reports/<analysis>/<timestamp>/`. Saved analysis and comparison folders are never changed by the interface.
