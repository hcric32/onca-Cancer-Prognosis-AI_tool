# Onca: order of gains in tumours without genome doubling (design)

Status: **draft, not approved.** Harry chose two things on 2026-12-27: an order is shown only when
the user supplies whole-genome mutations, and it is shown as pairwise comparisons that say when two
gains can't be separated (approach A, §4). Items marked *(call)* are Claude's proposals. Items
marked **[Harry]** need Harry's decision.

## 1. Intent and why

Onca orders arm changes against genome doubling. A tumour without doubling gets only "Evolution
path not available: no doubling detected." That is 1,328 of 1,830 PCAWG tumours and 5,435 of 9,966
TCGA tumours on disk.

**Purpose link:** Onca relates copy-number events to how a tumour developed, as evidence about its
direction. A gain placed early arose before the other gains that could be timed, which makes it worth
following up, not proof that it drove the tumour. Later gains show that chromosomes were still
changing after that. Neither predicts resistance or aggression.

**Reader:** the scientist who supplied the data, who must be able to trace every statement.

## 2. Goals, non-goals, and what would make it a failure

Goals:
1. With whole-genome mutations: place each timeable gain on an earlier-to-later line with its
   range, and say which pairs are in a clear order.
2. Without them: say plainly that order can't be known, and show how common the tumour's arm
   changes are among non-doubled TCGA tumours of its type.
3. Name every arm change that can't be timed, with the reason.
4. Test it with pass marks Harry approves before any run.

Non-goals: dates or ages; timing losses; states above 2 copies of one allele; ordering mutations
against gains; focal events; a typical order for a cancer type; exomes and panels; doubled tumours,
whose output does not change.

It fails, even if it runs, if it:
- states an order the evidence doesn't separate;
- reads "can't be separated" as "happened together";
- lets a frequency be read as an order;
- says or hints at prognosis, diagnosis or treatment.

## 3. What exists today

- `src/onca/evolution/reading.py` returns status `no_doubling` and stops.
- `src/onca/evolution/labels.py` `arm_states` gives each arm's dominant allele state (80% of the
  covered arm; registry value).
- `src/onca/subclonal/convert.py` joins SNVs to segments and computes reads per chromosome copy
  (nrpcc).
- `--mutations` and `--assay` already exist on the command line and upload page.
- The TCGA panel has arm gain and loss counts per type, but doubled and non-doubled together.
- Gain timing in doubled tumours is **not validated**. One reason is that it assumes the simplest
  of several possible routes. Timing only single duplications avoids choosing between routes, provided
  the no-doubling call is right.

Input counts (PCAWG, non-doubled, input quality not failing: 1,310 tumours; no timing was run):

| | Count |
|---|---|
| Arms with 2+ copies of one allele, 20+ SNVs and nrpcc 5+ | 2,191 arms, 681 tumours |
| of those, state 2:1 or 2:0 (what this design times) | 1,916 arms |
| Tumours with two or more timeable 2:1 or 2:0 gains, whole chromosomes merged | 360 |
| Tumours with both a 2:1 and a 2:0 arm | 150 |
| Tumours with whole-arm losses only | 229 |
| Tumours with no whole-arm change | 344 |

So about 27% of non-doubled PCAWG tumours could show a comparison at all, and fewer a clear order.
Liver cancer supplies 157 of the 681 tumours, so results must also be shown by cancer type.

## 4. Approaches

**A. Pairwise comparisons, with "can't be separated" as an answer (picked by Harry).** Uncertainty
is visible. Cost: some tumours will show no clear pair.

**B. Early, middle or late labels.** Quick to read, but the cut-offs are arbitrary.

**C. One full ordered list.** Forces an order where there is none. Ruled out.

## 5. Method *(call)*

**Which arms.** Autosomal arms, at least half covered, whose dominant state is 2:1 (one copy gained)
or 2:0 (copy-neutral LOH, where one copy was duplicated and the other lost). A change is judged
against the normal 1:1 state, not Onca's ploidy-based arm call. For 2:0 the position is
that of the duplication; when the loss happened stays unknown.

**What is measured.** For SNVs in the arm's dominant-state segments, the share on both duplicated
copies, `f`, estimated from read counts, purity and copy number. With equal mutation rates per copy,
the position `t` (0 earliest, 1 latest) is `3f / (1 + f)` for 2:1 and `2f / (1 + f)` for 2:0.

**What it assumes.** Order needs less than position does. If the mutation rate changes over time in
the same way across the genome, and is equal on each copy, every arm's position shifts but the order
holds, for 2:1 against 2:0 too. Arms may differ in overall rate. It can still go
wrong where a mutation process hits regions differently over time. So the line is labelled only
"earlier" and "later", never with a fraction or a date.

**What the model must handle:**
- SNVs missed because few reads carry them, corrected separately for 2:1 and 2:0 (one-copy SNVs are
  missed more often in 2:1, which could create a false order);
- purity error, which all arms of a tumour share;
- SNVs present in only some cells, which make a gain look earlier than it was;
- mutation clusters, which must not count as many independent SNVs;
- a gain present in only some cells: if the read counts don't fit a gain in every cell, the arm is
  "can't be timed";
- an arm built from separate gains: where SNVs allow, its parts must agree, or it "can't be timed".
  The share of the arm that was timed is shown.

**Two arms of one chromosome** (Harry, 2026-12-27). If both have the same state, can each be timed, and
aren't clearly different, time them together and say so: "Chromosome 7 (7p and 7q timed together,
assuming one event)". If either has too few SNVs, they are not merged.

**Clear order.** The difference between two gains is tested directly, not by whether their ranges
overlap. The chance of any false order is limited to 5% **per tumour**, whatever the number of pairs.
Minimum SNVs and nrpcc are tuned on simulated tumours set aside for tuning, starting from 20 and 5.

**Refusals, each with its own sentence:** no mutation file; assay not stated as whole genome; input
quality fails; no purity; no major and minor copy number; borderline doubling call (`wgd_borderline`); no matched
normal, or not stated (Harry, 2026-12-27); too few SNVs; too little depth; more than
one possible route; mixed arm; loss.

**Code.** A small calculation in Python, not a wrapper around MutationTimeR or GRITIC, so that users
need no R and both stay available as outside checks.

## 6. What the user sees

Made-up example:

```
Order of gains (no genome doubling)                        not validated
earlier ├───────────────────────────┤ later
1q gain     ──●──            412 SNVs
8q gain                ───●───       188 SNVs
chr 7 gain           ────●────        96 SNVs (7p, 7q timed together, assuming one event)

The mutations place the 1q gain before the 8q and chromosome 7 gains.
8q and chromosome 7: can't be separated with this data.
Can't be timed: 17p (loss), 3q (more than one possible route).
Only gains that could be timed are shown, so the first may not be the tumour's first event.
The line is not a time scale.
```

A 2:0 arm reads "17q duplication (copy-neutral LOH; when the other copy was lost is unknown)", never
"17q LOH" on the line.

With copy number only:

```
Order can't be known from copy number alone. It needs whole-genome mutations.
In non-doubled TCGA LIHC tumours: 1q gain NN% (k of n), 17p loss NN% (k of n).
This is how common each change is, not when it happens.
```

- The TCGA table appears for the 27 types with at least 40 non-doubled tumours (the minimum already
  used for doubled paths). It is also shown to users who have an order, kept apart from it.
- Shown on the analysis page, report, figures, command line and chat. Chat inserts saved results
  and never works out an order itself. The model gets arm names, order answers and reasons, never
  positions or read counts.
- Saved as a new optional block in `results.json`. Older analyses say "not run".

## 7. Validation

Marks below are proposals. **[Harry]** approves them, in a registered document, before any run. A
fail is recorded as a fail and nothing is retuned on the test set.

**No tumour here comes with a known order of gains**, so no check is proof on its own. Tumours sampled
more than once could help, but only 5 PCAWG donors have both a shared and a private gain.

- **T1. Simulated tumours with a planted order.** Built on real PCAWG purity, depth, arm states and
  SNV counts, with separate tuning and test sets. Proposed marks: at most 5% of stated orders wrong; a
  false order in at most 5% of tumours whose gains were planted together; true position inside the
  95% range at least 90% of the time; **and a minimum share of clearly separated pairs given the right
  order**, so a method that rarely answers fails. The spread of gaps and "clearly separated" are fixed
  first. Results are given for 2:1/2:1, 2:0/2:0 and 2:1/2:0 pairs.
- **T1 stress tests, each with its own result:** mutation rates that change differently between
  regions, gains in only some cells, arms built from separate gains, missed doublings, leftover
  inherited variants, wrong copy number, purity error, and noisier reads than the model assumes.
- **T2. Two arms of one chromosome, in real tumours** (440 chromosomes, 270 tumours): rarely called
  clearly different. The same rate for arms of different chromosomes is reported beside it.
- **T3. 2:1 against 2:0 in doubled tumours.** Most such arms were duplicated by the doubling itself, so
  they should rarely be called clearly different. 385 doubled PCAWG tumours have both. A test only;
  their output does not change.
- **T4. GRITIC.** 306 tumours have two or more gains here and GRITIC timings. How often do stated
  orders agree? Supporting evidence only: it uses the same mutations and nearly the same sum.

Every check has a minimum number of pairs and tumours, below which the result is "not enough data",
not a pass. Before the marks are registered, deliberately bad methods (answer nothing, random order,
reversed order, wrong formula for 2:0) must fail.

**Disclosed:** a reviewer looked at GRITIC's released totals while checking this draft: 273 of 536
tumours had a pair with non-overlapping ranges. No Onca order existed to compare with. T4's mark must
not be set from it.

**If a check fails** (Harry, 2026-12-27). Onca shows no order if T1, T2 or T3 fails or lacks data; it
says the check did not pass and keeps the "how common" table. The calculation is therefore built and
tested before any display.

**Label.** "Validated" needs all four to pass and Harry's confirmation, and covers only whole genomes,
matched-normal consensus SNVs, states 2:1 and 2:0, and consensus copy number. Onca can't tell
consensus from one program's copy number, so the display says one program was not tested, as for TP53.

## 8. Constraints

- Fixed code decides every order; no language model does.
- No existing call, cut-off, label or doubled-tumour result changes.
- Tests first; full offline suite passing before any merge; Harry approves merges and pushes.

## 9. Left to the builder

File layout and names; how the ranges are computed; how mutation clusters are found; result field
names; exact chart styling within Onca's theme.

## 10. Later

Primary against relapse (next on the roadmap); whether a suppressor mutation came before a gain;
higher copy numbers; single-program copy number outside PCAWG.
