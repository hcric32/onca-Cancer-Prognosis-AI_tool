# Onca evolution path (cancer-type path) — design

Date: 2026-11-20. Status: **APPROVED by Harry 2026-11-20** ("ok sound lets proceed"). Builder check done; Harry's
answers folded in (§9).
Research: `reports/Tumour evolution inference from copy number.md` (notes in
`research_notes/Tumour evolution inference from copy number/`). Its "must verify before use" list
applies: no number from it becomes a pass mark or a user-facing statement until checked against the
paper.

## 1. Intent and why

Onca exists to use **micro events** (focal, gene-level) and **macro events** (arm-level, genome
doubling, genome-wide instability) to infer how a tumour arose and **where the disease is heading**:
its potential to resist treatment and its potential for aggression. Every design choice in this
stage is judged against that purpose (Harry, 2026-11-20: "refer back to the overarching reason").
History is evidence for the forward-looking reading, not the goal; researchers can read history
themselves.

**The gap this fills.** The pieces of tumour-evolution analysis exist separately (callers, timing
tools that need whole-genome mutations, phylogeny tools, outcome papers), mostly as expert research
packages that do not talk to each other. No tool takes a tumour's copy-number profile and (1) works
out what the data can honestly support, (2) reads the evolutionary order from micro and macro events,
(3) turns that into a forward-looking reading tied to the cohort where it was shown, and (4) proves
each statement against independent truth. Onca already has (1) and (4) — the QC verdict, validation
registries and validated/not-validated labels. This stage adds (2) and (3).

**The bonus result.** No published figure exists for how often copy-number-only timing (before or
after genome doubling) agrees with mutation-based timing. Validating this stage against
mutation-based timing (run on open TCGA mutations, §4.6 — amended 2026-11-20) produces that
figure — a genuine scientific contribution as well as Onca's validation.

**Trust standard.** Harry: researchers "would need to see truth — true results that if checked would
relay the same information"; "it's all about validation and certainty". Anything not shown to agree
with independent truth is labelled, never presented as established.

**Order of stages agreed with Harry:** this stage (cancer-type path) first; **subclones** (clonal
information, optionally from mutations or subclonal calls) next; primary-vs-relapse trees
(MEDICC2) and mutation-based timing after.

## 2. Goals

1. **Per-tumour timing labels.** For each tumour with genome doubling, label each arm-level loss,
   gain and LOH as **before doubling**, **after doubling** or **ambiguous**, from allele states.
2. **Cancer-type paths (three tiers).** From the TCGA reference cohort, build each cancer type's
   typical path as **before doubling → doubling → after doubling**, with each event's frequency in
   its tier (arm events and a fixed list of recurrent driver amplifications). No finer order is
   claimed (§4.3).
3. **Placing a tumour.** For a new tumour: which path events it has and in which tier, and which
   events most often come next in its cancer type, with how often (from the cohort).
4. **Forward-looking context.** Where published outcome evidence exists for a step (for example
   doubling and survival), attach it as a "research inference" statement with cancer type, cohort
   and effect size — only from verified sources.
5. **Validation built in** (§4.6), with pass marks registered and approved by Harry before any run,
   failures shown.
6. Shown everywhere results appear: analysis page, written report, figures, chat (§4.5).

## 3. Non-goals and anti-goals

Non-goals (this stage):
- **Subclones / clonal vs subclonal** — next stage.
- **Timing in years or molecular time**, gain timing from mutations (MutationTimeR/GRITIC) — later.
- **Primary-vs-relapse trees** (MEDICC2) — later. (The relapse pairs are used here only as a check.)
- **Deep-deletion events on the path.** Onca's gene deep-deletion calls are not validated; they stay
  off the path until they pass validation (Harry, 2026-11-20). Same for gain/loss gene calls and
  focal region calls (regions failed validation, F1 0.57).
- **Chromothripsis** (needs structural-variant data).
- Any change to existing calls, defaults, validation status or frozen checks.

Anti-goals (failure even if it works):
- **Treatment advice**, or anything readable as "this tumour will resist drug X".
- **Unvalidated statements presented as established.** Every statement carries its trust badge.
- **Forcing a placement** where the evidence cannot support one (no doubling, too-small cohort).
- **Hiding results.** QC-failed tumours still show their path, marked unreliable (consistent with the
  QC ruling of 2026-11-11).
- Silent thresholds or pass marks chosen after seeing results.

## 4. The how — decided

### 4.1 Per-tumour before/after-doubling labels

- Applies only to tumours Onca calls as doubled (existing, validated `wgd` call).
- Uses allele-specific states per arm (major/minor copy number relative to the doubled baseline).
  Parsimony reading, e.g. 2:0 → LOH before doubling; 4:2 → gain before doubling; odd states such as
  3:2, 2:1, 1:0 → at least one event after doubling.
- Where more than one route explains a state, or copy-neutral LOH cannot be placed, the label is
  **ambiguous** — never forced.
- Report both quantities the literature disagrees on (all events vs recurrent events; Bielski 2018
  vs Watkins 2020) and say which is which.
- Total-copy-number-only input: labels "not available (needs allele-specific input)".
- **Tumours without doubling: "Evolution path not available: no doubling detected."** No placement
  (Harry, 2026-11-20).

### 4.2 Events on the path

*Claude's call:* an arm **gain or loss** event is Onca's existing, validated arm call (gain /
neutral / loss relative to ploidy; agreement 0.926, κ 0.845 vs Taylor 2018). Allele states are used
only to time it. Per-arm **LOH** is a new call with its own validation (§4.6 check 0).

| Event type | Source in Onca | Timing | Trust status | Counts towards placement? |
|---|---|---|---|---|
| Genome doubling | existing `wgd` call | the anchor | validated (with its caveats) | yes |
| Arm gains | validated arm calls | before / after / ambiguous | timing validated only if §4.6 check 1 passes | yes, if check 1 passes |
| Arm losses | validated arm calls | before / after / ambiguous | timing **not validated** — mutation timing cannot time plain losses (no duplicated allele) | **no** — shown in the table marked "not validated" |
| Per-arm LOH | new per-arm call | before / after / ambiguous | call validated only if check 0 passes; copy-neutral LOH timing via check 1, LOH-from-loss timing not validated | copy-neutral LOH yes if checks 0 and 1 pass; otherwise shown "not validated" |
| Recurrent driver amplifications | gene amplification calls | presence; before/after only when the allele state is clear | validated | yes |
| Overall instability (wGII) | existing | context, not a path step | validated | no (context) |

**Rule (Harry, 2026-11-20):** events whose timing is not validated **appear in the evidence table
marked "not validated"** but do not count towards placement or "what comes next"; Onca keeps
striving to validate them (§7). Deep deletions, gain/loss gene calls and focal regions stay off
entirely (§3).

Driver list per cancer type: taken from published TCGA recurrence analyses (GISTIC peaks, e.g.
Zack 2013 / Taylor 2018), **fixed and registered before any run**.

### 4.3 Cancer-type paths

- Built from the TCGA reference cohort (~10,000 ASCAT profiles, same caller), using doubled
  tumours' labels per cancer type. The current store holds derived features, not segments, so the
  cohort is rebuilt from the open ASCAT segments (builder's call how; QC-failed and twice-doubled
  tumours excluded and counted).
- **Three tiers, agreed with Harry (2026-11-20):** before doubling → doubling → after doubling.
  A single sample shows only which side of doubling an event fell on, not the order of two events
  on the same side, so **no finer order is claimed**. Within a tier, events are listed by how often
  they fall in that tier (e.g. "17p loss: before doubling in 78% of doubled TCGA LUAD"), shown as a
  frequency with its uncertainty, never as an order.
- *Claude's call:* a **minimum cohort size** per cancer type; below it, no path is built for that
  cancer type ("path not available: too few doubled tumours in TCGA <type>") rather than showing a
  shaky one. The exact minimum is drafted with reasoning and approved by Harry before freezing.
- Paths are built once, versioned and packaged with Onca (like the validation registries); not
  rebuilt per analysis.

### 4.4 Placing a tumour

- Which path events the tumour has (counting only events that count towards placement, §4.2), in
  which tier; position expressed by tier and by which of its cancer type's common before-doubling
  and after-doubling events it already has.
- **"What comes next":** the after-doubling events common in its cancer type that this tumour does
  not yet have, with how often they occur among comparable TCGA tumours. Labelled **exploratory**
  until §4.6 check 3 passes.
- Forward-looking context statements (goal 4) attached to steps where verified evidence exists, with
  cancer type, cohort and effect size, as "research inference". *Claude's call:* the builder
  retrieves and checks each statement's figures against the full paper; the statement list and the
  steps they attach to are part of the registry Harry approves before any run. Nothing unchecked
  reaches the user; if a figure can't be verified, the statement is dropped.

### 4.5 Where it appears (layout chosen by Harry: option B from the mockups)

- **Analysis page (browser):** a new **Evolution path** section — evidence table (each event, its
  before/after/ambiguous label, trust badge) beside a **"what comes next"** chart (next events with
  percentages and the exploratory badge). Cohort and n shown.
- **Figures:** the same table/chart exportable via `onca plot`, like existing figures.
- **Written report:** an evolution paragraph; every sentence carries its badge; "research inference,
  not treatment advice" stated once.
- **Chat:** tools to read the path ("why is 3p ambiguous?", "how many tumours is that 46% based
  on?"), grounded in the result file like existing chat tools.
- **Comparison page:** two tumours' positions on the same path side by side (display only; the
  relapse check is §4.6).
- QC verdict carried through: QC-failed tumours show the path marked unreliable.
- Analyses saved before this stage show "evolution path not run" and are otherwise unchanged.

### 4.6 Validation (registry approved by Harry before any run)

**First step — data gate.** Confirm the PCAWG timing/WGD files exist in the open bucket, list what
they contain (which events are timed), and record it. If they are missing or controlled, the stage
**pauses** and Claude returns to Harry with alternatives before building further.

0. **Per-arm LOH call vs an independent reference** (ABSOLUTE and/or ASCAT per-arm recount, as in
   the independent-reference stage). Added at Harry's request (2026-11-20), also because per-arm LOH
   underpins later heterogeneity and subclone work. Pass → LOH joins the path; fail → shown "not
   validated".
**Data gate result (2026-11-20, Task 1):** PCAWG per-segment timing (allSegmentsTime, driversTiming)
is **controlled access** (DACO/dbGaP). Open: per-tumour WGD status and WGD timing (2,778 tumours,
818 doubled) and allele-specific consensus copy number. **Amendment approved by Harry (2026-11-20,
"lets do option 1"):** checks 1–2 use mutation-based timing run by Onca's validation scripts on
**open TCGA mutations** instead of PCAWG's controlled timing. Controlled PCAWG access may be
applied for in parallel and added later as a further check.

1. **Labels vs mutation-based timing on TCGA.** Run the published mutation-timing method
   (MutationTimeR, Gerstung et al. 2020) on TCGA tumours using the open MC3 public mutation file
   (variant read counts) with the same ASCAT allele-specific copy number and purity Onca uses.
   Compare its before/after-doubling timing of each gained arm and copy-neutral LOH arm against
   Onca's copy-number-only label for the same arm. Independent because the truth comes from
   mutation allele fractions, which Onca's labels never use. Covers only events mutation timing can
   time (gains, copy-neutral LOH). Exome data has fewer mutations than whole genomes, so only arms
   with enough clonal mutations qualify; the minimum count is registered before the run (with its
   source), and the number of qualifying tumours and arms is always reported. This is the bonus
   result. If it fails, those labels are shown "not validated" and the failure is visible.
2. **Tier assignments vs mutation-based timing** for cancer types with enough qualifying tumours:
   do events Onca's TCGA path places mostly before doubling also fall mostly before doubling by
   mutation timing?
- *Reported only:* Onca's doubling call on PCAWG's open consensus copy number vs PCAWG's open
  per-tumour WGD status (an extra independent look at the doubling call; does not change status).
3. **"What comes next" vs TCGA primary–relapse pairs** (58 open pairs; plus metastasis samples where
   usable). Did the relapse gain the events Onca expected? Few pairs per cancer type → may stay
   exploratory; Onca says so.
4. Pass marks from published figures where they exist; where none exists (checks 1 and 3), Claude
   drafts a reasoned mark before results, Harry approves (as for the focal-region stage).
5. Results recorded in `docs/validation/` with the approval commit, like previous registries.

## 5. Constraints

- Deterministic code; no language model decides a label, path or placement.
- Inputs: existing Onca inputs (segments with allele-specific CN, purity/ploidy, doubling call).
- No change to existing calls, defaults, validation status or frozen checks.
- Open data preferred (PCAWG open bucket, GDC open files); controlled data out of scope.
- Every user-facing number traced to a verified source (research report's must-verify list).
- Local-first, research-use-only wording; professional standard: tests first, ruff, mypy, full suite
  green, methods log entry.

## 6. Left to the builder

Code layout and names; the exact allele-state → label rule table (written up for review in the plan);
arm-level summarisation of segment states; the "comparable position" definition for "what comes
next"; PCAWG file discovery and event matching; chart styling within Onca's theme; result-schema
change and old-analysis detection; exact wording (plain English).

## 7. Known follow-up after this stage

- **Subclones** (next stage): subclonal CN calls when supplied, mutation-based clonality, Funnell
  2022 single-cell truth. Per-arm LOH (check 0) feeds heterogeneity work.
- **Strive to validate loss timing** (Harry, 2026-11-20): find a truth source for plain losses and
  LOH-from-loss (candidates: multi-sample shared-vs-private events, TRACERx Zenodo figure data,
  simulation); losses join placement only once validated.
- Deep-deletion gene calls re-judged vs ABSOLUTE; join the path if they pass.
- MEDICC2 primary-vs-relapse trees; mutation-based timing where ≥20 SNVs per segment.
- TCGA-frequency context (deferred roadmap item) overlaps with path frequencies — reuse.

## 8. Decisions Harry makes at the approval step

1. Approve this design.
2. Before any run: approve the validation registry (pass marks, driver lists, minimum cohort size,
   outcome-statement list with verified figures).

## 9. Decisions recorded (2026-11-20)

Harry: forward-looking purpose; deep deletions off the path until validated; layout option B;
no doubling → "path not available"; loss/unvalidated-timing events appear "not validated" and we
strive to validate them; three-tier path; per-arm LOH validation added (useful for heterogeneity
later).
Claude's calls (for Harry to check): arm events = existing validated arm calls, allele states only
time them; minimum cohort size per cancer type; builder verifies outcome figures from full text,
list approved in the registry; data gate pauses the stage if PCAWG timing isn't openly available.
Amendment (2026-11-20): gate found PCAWG per-segment timing controlled; Harry chose option 1 —
mutation-based timing (MutationTimeR) run on open TCGA MC3 mutations replaces PCAWG for checks 1–2.

## 10. Amendment 2026-11-28 — after the final review

**Label rule (Harry's decision, 2026-11-28).** Arm gain/loss calls are made against round(ploidy),
so in a doubled tumour with ploidy 2.5-3.5 an arm at 2:2 (the doubled genome itself, 1:1 -> 2:2)
was called a gain and labelled "before". Gains and losses are now timed against the doubled
genome: a gain-called arm whose major copy number is 2 or less (2:2, 2:1) is ambiguous with the
reason "gain relative to ploidy only; no allele is above the doubled genome's 2 copies" and never
counts; a gain-called arm at an even major >= 4 with no minor allele (4:0) is copy-neutral LOH
before doubling (an LOH event, not a gain); a loss-called arm with total copy number >= 4 is
ambiguous ("loss relative to ploidy only; the arm keeps at least the doubled genome's 4 copies").
The "validated" badge on a gain is shown only for the allele states check 1 tested (major 3-4);
gains above that still label and count but show "untested allele state". Tier ties (as many
before as after votes) give the event no tier. No registry mark changed.

**Deferred after final review (owner decision 2026-11-28: defer).** Not built in this stage;
follow-up after merge:

- §4.3: tier frequencies with their Wilson uncertainty displayed (the paths file carries them;
  no display shows them yet).
- §4.4: placing a tumour by which common before/after events it already has (the placed line now
  counts only the tumour's own counted labels).
- §4.1: both quantities (all events versus recurrent events).
- §4.5: evolution lines on the comparison browser page.
- LOH tiers are 100% "before" by rule construction (`label_loh` never returns "after"); when tiers
  are displayed, an LOH tier must never be presented as a frequency.
