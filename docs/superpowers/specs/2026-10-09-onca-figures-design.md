# Onca M1c sub-project 2: Figures (design)

Status: design approved by the owner in conversation on 2026-10-09; awaiting review of this written spec.

## 1. Purpose and context

After the first live evaluation (2026-10-07) the owner asked to *see* the findings: where the gains and losses are, where the amplified genes sit, and the trends across the genome. The evidence layer (sub-project 1, merged 2026-10-09) now writes every call's data to a local evidence bundle. This sub-project draws figures from that bundle.

Later sub-projects build on these figures:
- multi-tumour comparison (3) stacks several tumours on the same genome axis;
- the wider chat (4) lets users restyle figures by asking;
- the browser interface (5) renders the same chart specifications with on-page controls.

### Owner decisions (2026-10-09)

- **Purpose: both.** Figures must read well on screen and also export cleanly for papers, theses and lab meetings. Neither purpose leads.
- **Priority order of all eight candidate figures:**
  1. genome-wide copy number
  2. arm map
  3. regions and genes
  4. zoom
  5. CIN signatures
  6. reference comparison
  7. sensitivity/margin view
  8. LOH track
- **This sub-project builds figures 1–4.** Figures 5–8 come in a later round.
- **Rendering approach:** Vega-Lite chart specifications built with Altair. One specification gives interactive HTML and static SVG/PNG/PDF (via vl-convert), and the browser UI can reuse it later.
- **Visual details are first-pass defaults.** "Get them all set up and in place first; tweak what it looks like later." All styling therefore lives in one theme and in user options (§5), so the look can change without touching the data plumbing.
- **Users can alter figures to their liking.** Every changeable visual property is a typed, validated figure option.
  - This sub-project: options settable on the command line and through house-style files.
  - Sub-project 4: chat editing, where the model turns a request into option changes.
  - Sub-project 5: browser controls.

## 2. Scope

**In scope:**
- figures 1–4;
- the figure-data layer;
- the chart layer and theme;
- typed figure options;
- rendering to HTML and SVG/PNG/PDF, plus the chart specifications as JSON;
- the `onca plot` command;
- errors, confidentiality guards and tests.

**Out of scope (later sub-projects):**
- figures 5–8;
- chat editing of figures (sub-project 4);
- multi-tumour figures (sub-project 3);
- browser controls (sub-project 5);
- automatic plotting at the end of `onca analyse`.

## 3. The four figures

Every figure is drawn only from the evidence bundle and `results.json`. Nothing is recomputed, so a figure always agrees with the calls, the report and `onca explain`. Coordinates are in the genome build of the analysis (hg19 or hg38). Every figure carries a header or footer with:
- the sample label;
- the genome build;
- the Onca version;
- "custom parameters" when any analysis parameter was non-default;
- validation wording that matches the report.

Visual specifics below are defaults (see §5).

### Figure 1: genome-wide copy number

- **Genome axis:** chromosomes 1–22 then X, laid end to end in proportion to their length. Lengths come from the existing table in `onca.genome`. Chromosomes alternate shading and are labelled.
- **Main track:** one horizontal line per segment at `total_cn`, coloured by segment state: gain, loss, neutral or deep deletion.
- **Allele track** (below, smaller): `major_cn` and `minor_cn` per segment. Segments with `loh` true are marked.
- **Reference lines** (dashed and labelled):
  - the baseline (rounded ploidy);
  - the gain and loss cutoffs;
  - 2 × ploidy, the amplification cutoff.
  - The values are the ones actually used by the analysis, so custom parameters show as custom.
- **Copy-number cap** (default 8): segments above it are drawn at the cap with an off-scale marker and their true value.
- **Header:** ploidy; the WGD call with its margin; fraction of the genome altered.

### Figure 2: chromosome-arm map

- One tile per arm (39 arms), in genome order, coloured gain, loss, neutral or not called.
- Each tile shows the measured gained or lost percentage.
- A borderline arm gets a distinct outline. An arm whose call changes under sensitivity gets a marker.
- **Header:** the aneuploidy score.

### Figure 3: regions and genes

- The same genome axis as figure 1.
- Amplified and deep-deleted regions are drawn as blocks, each labelled with its region id, which matches `onca explain region <id>`.
- Called panel genes are labelled. Labels thin out when crowded, and the full list appears in the hover text and in the export notes file.

### Figure 4: zoom on one chromosome or region

- Chosen with `--zoom chr11` or `--zoom region <id>`.
- Shows segments with their exact coordinates, region boundaries, every panel gene in view with its call, and the same reference lines as figure 1.
- Without `--zoom`, figure 4 is not drawn.

## 4. Architecture

New package `src/onca/figures/`, with one purpose per module:

- **`data.py`: the figure-data layer** (pure Python, no plotting library). It reads the bundle with `read_bundle`, so missing, stale or damaged evidence is refused exactly as in `onca explain`. It returns tidy tables:
  - genome-axis offsets per chromosome;
  - segments with genome-wide x positions, state class and capped/true values;
  - arms;
  - regions;
  - genes in view;
  - reference lines with their values and labels;
  - header facts.

  Bundle rows are strings and are converted here. All logic lives in this layer, and so do most of the tests. Sub-project 3 reuses it by stacking tables from several tumours.
- **`options.py`: figure options** (§5). Typed specifications, validation, house-style file loading, and precedence.
- **`theme.py`: default styling** (colours, fonts, sizes, label density). It is the single place to tweak the look. Options override theme values.
- **`charts.py`: one function per figure.** Each takes the data tables and the resolved options and returns an Altair chart. It contains no data logic.
- **`render.py`: writes the outputs** into `figures/` next to `results.json`:
  - `index.html`: all drawn figures, interactive (hover shows values, coordinates and genes; zoom and pan along the genome axis). The Vega, Vega-Lite and vega-embed JavaScript is embedded inline, so the file works offline and loads nothing from the internet.
  - `figN.svg`, `figN.png` and `figN.pdf` for each drawn figure, via vl-convert. The formats are chosen with `--format`; the default is all three.
  - `figN.vl.json`: the chart specification, for the browser UI later.
  - `figures.json`: a manifest recording:
    - the Onca version;
    - the `results.json` SHA-256 (the same link the evidence bundle uses);
    - the resolved figure options;
    - the files written.

    It allows a figure to be reproduced exactly.
  - `notes.txt`: plain-text notes per figure (full gene lists, capped segments).
- **CLI:** `onca plot RESULTS [--zoom chr<N> | --zoom region <id>] [--format svg,png,pdf] [--set fig.<key>=<value> ...] [--style FILE.toml]`. It is registered on the main app, and `onca figures options` lists every option with its default and allowed values. `onca analyse` and `onca demo` end by printing the `onca plot` command; they do not plot themselves.

**Dependencies:**
- `altair` from conda-forge;
- `vl-convert-python` from PyPI (pinned `==1.9.0.post1`; stable, abi3 wheels that work on Python 3.12). The conda-forge build is a 2.0 release candidate for Python 3.11 only.

Both are added to the main environment and pinned.

## 5. Figure options

Figure options are separate from analysis parameters. They change how a figure looks, never what was called, so they never mark a result as custom or outside validated settings.

- **Kinds:**
  - number, with a range;
  - colour, as `#rrggbb`;
  - choice, from a fixed list;
  - true/false;
  - short text, length-limited and plain ASCII;
  - chromosome selection, for example `1-12,X`.
- **Initial set** (the plan finalises names and ranges):
  - `fig.cn_cap`
  - `fig.colours.gain`, `fig.colours.loss`, `fig.colours.neutral`, `fig.colours.deep_deletion`, `fig.colours.amplification`
  - `fig.genes` (all called, amplified only, deleted only, none)
  - `fig.chromosomes`
  - `fig.show_allele_track`
  - `fig.show_reference_lines`
  - `fig.width`, `fig.height`
  - `fig.font_size`
  - `fig.title`
- **Precedence:** `--set` over `--style` file over theme defaults.
  - Unknown keys are refused, with the closest valid name suggested.
  - Out-of-range or wrongly typed values are refused before anything is drawn.
- **Reproducibility:** the resolved options are recorded in `figures.json`.
- **Chat editing later:** sub-project 4 will let the model propose option changes from a user's request. Onca validates and applies them. The model sees only option names, kinds and the request, never segment data, and it goes through the egress gate. The model never writes plotting code.

## 6. Errors

All messages are plain English with no traceback.

- **Evidence missing, mismatched or damaged:** the same messages as `onca explain`, ending with the `onca evidence build` command.
- **Invalid figure option:** names the option and its allowed values or range. Unknown keys get a suggested correct name.
- **Zoom target not found:** lists the valid chromosomes or region ids.
- **Export failure** (e.g. vl-convert cannot write one format):
  - files already written are kept;
  - the failed format is named;
  - the command exits non-zero;
  - `figures.json` lists only the files actually written.
- **A tool skipped or failed in the analysis:** the affected part of a figure shows a labelled gap, e.g. "arm calls not available: <reason>", never a blank area or a crash.
- **Re-running `onca plot` writes atomically:** a temp folder replaces `figures/`, as the evidence bundle does, so a failed run never leaves a half-mixed folder.

## 7. Honesty and labels

- Values come from full-precision evidence. Numbers displayed in titles, labels and hover text use the shared precision table.
- Validation wording matches the report:
  - gene calls and regions carry "(not validated)";
  - WGD carries its caveat;
  - arm calls are shown as validated.
- Custom analysis parameters are flagged in the header.
- A capped value always shows its true value. No value is silently clipped, hidden or rounded away.

## 8. Confidentiality

- Figures, chart specifications and notes contain raw segment coordinates. They are local data, like the evidence bundle.
- No code path that builds a model request may import `onca.figures` or read `figures/`. The structure tests in `tests/agent/test_structure.py` are extended to guard this.
- The HTML loads nothing from the network (no CDN, fonts or images). A test checks that no `http://` or `https://` resource reference appears in it.
- `scripts/check_forbidden_files.py` refuses committed `figures/` output: `index.html`, `fig*.svg/png/pdf/vl.json`, `figures.json` and `notes.txt` under a `figures` directory.

## 9. Testing

- **`data.py`:** unit tests on small synthetic tumours. They cover:
  - genome offsets and chromosome order for both builds;
  - state classes;
  - the cap rule (the true value is kept);
  - reference-line values, including custom parameters;
  - regions and genes matching the bundle;
  - zoom selection;
  - labelled gaps for skipped or failed tools.
- **`options.py`:** each option kind, ranges, unknown-key suggestions, `--style` file loading, and precedence.
- **`charts.py`:** structural tests on the chart specifications (layers, encodings, titles, header text, validation wording). No pixel-comparison tests.
- **`render.py`:**
  - the HTML is self-contained, with no network references;
  - each export format produces a valid, non-empty file of the right type;
  - `figures.json` links to `results.json` by SHA-256;
  - the atomic replace works, and a failed export is reported correctly.
- **CLI:** `onca plot` with defaults, with `--zoom` (chromosome and region), with `--set` and `--style`, with bad options, with missing evidence, and `onca figures options`.
- **Real data** (reference marker): all four figures are drawn without error for the 12 pre-registered eval tumours, and every called region and amplified gene appears in figure 3's data.
- **Confidentiality:** the structure tests and the forbidden-files guard (§8).
- **Gates:** `pixi run test`, `test-r`, `lint`, `typecheck` and `check-files` pass. The results schema is unchanged; `results.json` is not touched by this sub-project.

## 10. Open items for the plan

- Final option names, ranges and default colours. The colours must be colour-blind safe and readable in print; the plan picks a palette.
- PNG resolution (default scale suitable for slides) and PDF page sizing.
- Label-thinning rule for gene labels in figure 3.
- How the interactive zoom is offered in `index.html` (Vega interval selection on the genome axis), within the first-pass scope.
- How large the inline JavaScript is (about 1 MB) and whether vl-convert can supply the bundled Vega JavaScript itself, or whether pinned copies are vendored into the repo with their licences.
