# Onca: aggressiveness and heterogeneity evidence (stage design)

Status: APPROVED by Harry 2026-12-09 (Claude's calls reviewed; amendments to calls 2, 3, 5). Branch `m1c-aggressiveness`.
This is the stage after step 2 ("differs from its cancer type", merged 2026-12-05). Memory
`onca-aggressiveness-stage` holds Harry's 2026-12-03 framing.

## 1. Intent and why

Harry wants Onca to show **the evidence about how aggressive and how varied a tumour is** —
how much it has doubled, how large and how many its aberrations are, how many clones it holds
and how far apart they are, and which way it seems to be heading — so that **the person viewing
it can judge**. Onca never states a prognosis.

**Who it is for (agreed 2026-12-08):** a cancer researcher looking at one tumour or a couple
(for example a translational lab with a patient's exome or genome, or a postdoc comparing a
primary with its relapse). Today that person runs ASCAT, then PyClone/PhyloWGS, then
MutationTimeR, looks up their type in cBioPortal, and stitches the story together by hand.
Patient use may come later; this stage designs for it (research-use labels, no prognosis
wording) but does not build for clinicians.

**Harry's main concern:** that this is **original and actually useful**. The test for every
piece: it must either **save the researcher real work** or **tell them something new**. Pieces
that only duplicate an existing tool are dropped.

**Purpose link** (memory `onca-anchor-to-purpose`): copy-number events → the tumour's
trajectory → its potential for aggression and resistance. This stage is the most direct
forward-looking piece Onca has built.

**Where Onca already stands (agreed 2026-12-08):** the single parts exist elsewhere; what is
Onca's own is (1) copy-number-only timing checked against mutation timing (κ 0.93, PCAWG WGS),
(2) placing a tumour on its type's path and showing where it departs, (3) honesty built in
(validated badges, QC first, grounded chat). So far Onca mostly saves time. The likely gap for
this stage is the **combination**: CN events, timing, clonal diversity and type context in one
grounded, checked view. That is a hypothesis the research must test (§5.1).

## 2. Goals

1. **Research item (whole stage)** answering the questions in §5.1, including the originality
   survey.
2. **Data gate** on open subclonal reference data (§5.2), before any subclonal design.
3. **Throwaway test** of clone estimation from allele fractions on PCAWG tumours, including at
   exome-sized mutation counts (§5.3). Throwaway: no tests, not merged as product code; its
   findings feed the Part 2 spec.
4. **Part 1 — aggressiveness panel from measures Onca already has**, each shown against the
   tumour's TCGA cancer type (§5.4). Built while the research runs.
5. **Part 2 — subclonal diversity from allele fractions** (main input), Battenberg-style
   subclonal copy-number calls accepted as an optional input, checked against PCAWG. Designed in
   its own spec after goals 1-3 report.

## 3. Non-goals and anti-goals

- **No prognosis, survival, treatment or resistance statements.** The policy filter's ban stays.
  Outcome links are framed only as "associated with X in published cohorts (citation)".
- **No clinician-facing features** in this stage.
- **No composite "aggressiveness score".** A single number would read as a prognosis. Each
  measure stands on its own with its type context. (Claude's call — a score is the easiest way
  to break the no-prognosis rule.)
- **Anti-goal: a panel that looks like a finding when it is only a repackaging.** Part 1 must be
  framed as context for the researcher (where this tumour sits in its type), not as new biology.
- **Anti-goal: a clone count shown on too few mutations.** Below the minimum found in §5.3, Onca
  says "not enough mutations to judge", as the timing checks say "not enough data".
- **Anti-goal: building Part 2 on hope.** No Part 2 spec until the data gate and throwaway test
  report.

## 4. Approaches considered (Harry chose C, 2026-12-08)

- **A. Research the whole stage, then one spec.** Most grounded; nothing visible for a while,
  and the biggest unknown (subclonal) is not tested until late.
- **B. Two parts, cheap one first** (Part 1 panel, then Part 2 research + build). Something
  ships soon, but Part 1 alone is the least original part.
- **C. Like B, but de-risk the subclonal part early (chosen).** Research for the whole stage now;
  data gate and throwaway clone test first; Part 1 built in parallel. Chosen because the
  originality Harry cares about sits mostly in the subclonal piece, so whether it works on data
  researchers actually have should be known before designing around it.

**Input choice for Part 2 (Harry agreed Claude's proposal, 2026-12-08):** allele fractions from
mutation calls (VCF/MAF) are the main input, because nearly every lab has them (WGS, exome,
panels) whereas Battenberg needs WGS reads + matched normal + heavy compute. Onca already holds
purity and local copy number from the segments, which are exactly what converting an allele
fraction to a cancer-cell fraction needs — tools like PyClone make the user supply them. Known
weakness: exomes often carry only dozens of mutations (median 53 in the untimed TCGA tumours
checked 2026-12-02), so a minimum count must be found and enforced.

## 5. The how

### 5.1 Research item

Output: `reports/Aggressiveness and heterogeneity evidence.md` + `research_notes/` (as earlier
research items), with a must-verify list. Questions:

1. **Originality survey.** What do PyClone(-VI), PhyloWGS, DPClust, CNAqc, MutationTimeR,
   GRITIC, cBioPortal, and any integrated tools (e.g. PCAWG-style pipelines, commercial reports)
   already give a researcher looking at one tumour? For each candidate Onca piece: does it save
   real work or tell something new, or does it duplicate? Name the gap concretely.
2. **What copy number alone can measure** about aggressiveness: doubling, FGA/wGII, aneuploidy
   score, CIN signatures, LOH burden, focal amplification count/size, departures from type.
3. **Published outcome associations** for each measure (e.g. Bielski 2018 WGD, TRACERx SCNA
   heterogeneity, Taylor 2018 aneuploidy, Drews 2022 CIN signatures), with cohort, effect, and
   whether it holds within cancer type. Only these can back an "associated with" line.
4. **Clone estimation from allele fractions:** methods, minimum mutation counts, purity and
   ploidy dependence, how CN-aware CCF conversion is done, known failure modes on exomes.
5. **Open reference data:** PCAWG subclonal architecture consensus (Dentro 2021), PCAWG
   consensus subclonal CN/Battenberg calls, any TRACERx open data — access tier for each.
6. **Possible pre-registered check** against the TCGA clinical outcome table (Liu 2018): is a
   within-type association check feasible and honest, and what would it show? (Reported as
   "association in TCGA", never as prediction.)
7. **Patient-use notes** for later: research-use-only labelling, TGA/FDA/EU MDR triggers,
   privacy of chat egress.

### 5.2 Data gate

Confirm that the PCAWG subclonal architecture consensus and subclonal CN calls (and the matching
SNVs with allele fractions — MC3 / PCAWG open tier) can be downloaded openly. If the reference
is controlled-access, stop and bring Harry the options (as with PCAWG timing in 2026-11, when he
chose MC3 + MutationTimeR). Record the result in the methods log.

### 5.3 Throwaway clone test

On about 20 PCAWG WGS tumours spanning purity and cancer types:

- estimate clones from allele fractions using Onca's purity and local copy number (an existing
  clusterer such as PyClone-VI; Claude's call, revisit after the survey);
- compare clone count, clonal/subclonal assignment of mutations, and the clonal fraction with
  the Dentro consensus;
- downsample each tumour to exome-like counts (e.g. 25, 50, 100, 200, 500 mutations) and record
  where agreement collapses — this gives the minimum count for "not enough mutations to judge".

No pass mark: this is exploration. Results are reported plainly to Harry and drive the Part 2
spec, where any real check gets a pre-registered mark that Harry approves before it runs (as for
every earlier validation).

### 5.4 Part 1: aggressiveness panel (existing measures)

A **"How this tumour compares with TCGA <type>"** panel that places each existing measure
against the tumour's cancer type:

- measures: doubling (yes/no only — Onca has no doubling count and adding one would be a new,
  unvalidated measure; Claude's call), fraction genome altered, wGII, aneuploidy score, LOH
  burden, number of amplification regions (the evidence layer's merged amplification regions,
  no extra size cut; badge follows `gene_cn.regions.amplification`, currently not validated;
  Harry wants this row shown (2026-12-09): if the TCGA store cannot give a per-tumour count, add
  it to the store and rebuild), CIN signature activities (where computed), and the count of
  departures from the type's path (from step 2) **shown as a value only, without a
  percentile** — a fair TCGA distribution would need each tumour left out of the paths it is
  scored against, which is a separate item (Claude's call);
- for each: the tumour's value, its percentile among TCGA tumours of the same type **always
  shown with the number of tumours and an uncertainty range**, e.g. "82nd percentile (55th-96th)
  of 12 TCGA UVM tumours" (Harry, 2026-12-09: no minimum group size; the range shows the
  uncertainty, as step 2's tier frequencies do), a small distribution strip, and the measure's existing validated
  badge — a percentile of an unvalidated measure keeps that measure's "not validated";
- **gain/loss-by-arm bar graph (Harry, 2026-12-09):** one bar per chromosome arm showing copies
  above or below the tumour's own baseline (2 if not doubled, 4 if doubled), gains up, losses
  down, copy-neutral LOH marked; behind each bar, light shading for how often that arm is
  gained or lost in the tumour's TCGA type. Shown in the panel, the report and `onca plot`.
  because the baseline is 2/4 rather than the validated arm calls' round(ploidy), the bar
  states are a display, not the validated arm calls, and the figure says so (amended
  2026-12-09 while planning);
- an "associated with X in published cohorts (citation)" line **only** where the research
  item supplies an association that Harry approves; until then the line is absent;
- surfaces: browser analysis page, written report, chat (grounded like the rest), and the
  comparison page side by side for a couple of tumours;
- QC first: a failed QC verdict marks the panel unreliable, as elsewhere;
- the type distributions come from the existing rebuilt TCGA store, frozen and versioned in the
  package like the paths file, and saved with the result (computed at analysis time, like
  step 2's departures, so a saved analysis never changes behind the user's back).

- **input made differently from TCGA (Harry chose B, 2026-12-08):** a percentile follows its
  measure's existing validated-input rule — where the measure is marked "not validated: input
  outside what the method was validated on", the percentile carries the same mark and reason.
  Every percentile also carries a short line saying the TCGA group is ASCAT segments from SNP
  arrays. (Harry also wants Onca to learn how inputs from other callers and platforms differ;
  that is a separate project, §9.)
- **reference group (Claude's call):** follow the TCGA store's existing sample rule (one
  sample per patient as built); additionally exclude tumours whose QC verdict fails; a user's
  tumour that is itself in TCGA is not removed (its percentile includes itself, stated in the
  methods).

## 6. Constraints

- Every output keeps the validated / not validated system; no measure changes status here.
- Grounding and policy filter rules apply to all new chat text.
- Privacy: only derived summaries leave the machine (existing rule).
- Tests run in WSL (`~/.pixi/bin/pixi run test`); ruff format only with `--check` on touched
  files (memory `onca-ruff-format-gotcha`).
- Data downloads only from open tiers.

## 7. Left to the builder

- Exact figure design of the distribution strip (follow existing Altair style).
- Which TCGA store fields feed each measure's distribution, and the method for the percentile
  uncertainty range (e.g. a bootstrap or an order-statistic interval).
- File layout for the frozen type-distribution data.
- Order of work inside Part 1.

**Plan scope (Claude's call):** the implementation plan covers the Part 1 build only. The
research item, data gate and throwaway clone test run as separate research tasks, recorded in
the methods log, not as plan tasks.

## 8. Order of work

1. Research item (§5.1) and data gate (§5.2) — start now.
2. Part 1 spec details settled → plan → build (§5.4), in parallel with 3.
3. Throwaway clone test (§5.3) once the data gate passes.
4. Report research + test to Harry → Part 2 spec.

## 9. Follow-on project: inputs from other callers and platforms (agreed in outline 2026-12-08)

Not part of this stage's build; recorded here because Harry raised it while choosing B, and it
upgrades Part 1's percentiles and feeds Part 2's mutation inputs. It gets its own brainstorm and
spec, ordered right after Part 1.

Harry's aim: data will arrive from different people, made with different methods and in
different formats, but there are only so many systems whose outputs become Onca's inputs. Onca
should adapt to them.

Outline:

1. **More readers.** Today Onca auto-detects ASCAT, GDC ASCAT, FACETS, PURPLE, CNVkit and a
   generic format (`src/onca/ingest/formats.py`) and records `source_format`. Add the missing
   common callers (e.g. Battenberg, Sequenza, GATK) and, for Part 2, mutation formats (Mutect2,
   Strelka VCF, MAF). Each is a small tested adapter.
2. **Learn each caller's biases from public paired data.** Where the same tumours were run through
   several callers (PCAWG's six callers on the same genomes; TCGA ASCAT and ABSOLUTE), measure how
   each caller shifts each measure. Checked against pre-registered marks Harry approves, like
   every earlier check. A caller whose shift is measured and passes gets "calibrated" percentiles
   instead of "input outside validated range".
3. **Learn the structure of unknown formats (Harry, 2026-12-08: adapt to the structure, remember
   nothing personal).** On an unknown file Onca reads only column names and simple value facts
   (type, range), proposes a column mapping (the chat model may help, sent column names only,
   never rows), the researcher confirms or corrects it, and the confirmed mapping is saved as a
   reusable adapter holding names and rules only, no data. A file read through a learned adapter
   stays "input outside validated range" until step 2 covers its caller, because a user file has
   no truth to learn biases from.
