# Onca: how common this tumour's arm changes are, without genome doubling (design)

Status: **approved by Harry 2026-12-31.** Part 1 of
`2026-12-27-onca-order-without-doubling-design.md`, split off by Harry on 2026-12-31 (approach A). Part 2
(order of gains) follows, with its own checks. Items marked *(call)* are Claude's proposals.

## Why

In place of an evolution path, a tumour without genome doubling gets only "Evolution path not available: no doubling
detected." That is 5,435 of 9,966 TCGA tumours on disk. Such a user should at least learn how many tumours of the same
type share each arm change.

**Purpose link:** a change common in a type is seen repeatedly in tumours of that type; an uncommon one is
seen in few of them. Neither says when it happened, whether it drove the tumour, or what will happen next.

## What the user sees

LIHC figures are real; the tumour is made up.

```
Arm changes compared with non-doubled TCGA liver tumours (LIHC)
Copy number alone can't show the order of these changes. The percentages say how many TCGA tumours
have each change. They do not say when it happened, whether it drove this tumour, or how the tumour
will behave.

                        Share of TCGA tumours with it
1q gain     3.0 copies  67%  (133 of 198; 60-73%)
8q gain     3.0 copies  52%  (102 of 198; 45-58%)
16q loss    1.0 copies  30%  (59 of 198; 24-37%)
17p loss    1.1 copies  47%  (93 of 198; 40-54%)

An arm counts as gained or lost here when its average copy number is at least 0.5 above or below 2.
Part of the arm may be unchanged. 5 of the 198 tumours have no arm change by this rule.
TCGA types can mix subtypes with different arm changes. The ranges reflect the number of tumours
only, not errors in copy number or doubling calls.
```

- Only the arm changes this tumour has. Common changes it lacks are not listed: that would read as a
  prediction. *(call)*
- Listed by chromosome, not by how common they are, so the list can't be taken for an order. *(call)*
- No "usual" or "rare" label: that would need a cut-off nobody has tested. *(call)*
- Each arm on its own; nothing on which changes occur together. A change no TCGA tumour of the group has reads "not
  seen in N tumours", not "0%".
- No arm change: "No arm's average copy number is 0.5 or more above or below 2. Smaller changes and
  copy-neutral LOH are not covered here."

## Method *(call)*

- **Compared with:** the TCGA tumours of the type that would themselves get this table: not doubled, doubling call not
  borderline, input quality not failing, and ploidy rounding to 2 (5,369 tumours). A type needs at least 40, the
  minimum already used for doubled paths. 27 of 33 types have that; TGCT, UCS, ACC, CHOL, DLBC and KICH do
  not, and the page says so.
- **Rule for a change:** the arm's mean copy number is at least 0.5 above or below 2, for this tumour and for TCGA.
  It is the rule behind the shipped counts. Onca's arm call asks instead whether 80% of the arm is altered, so
  the two can disagree. Where they do, the row says so, and an arm Onca calls changed that is
  missing from the table is named below it.
- **Why the shipped counts can't be used:** they mix doubled and non-doubled tumours. In BRCA, 17p loss
  is in 64% of all tumours, 48% of non-doubled and 78% of doubled ones. Over the 27 types, 29% of
  arm figures differ by more than 10 points.
- Tumours with no arm change stay in the group and their number is shown: 144 of 249 in THCA.
- The counts are added to the packaged table from the saved per-tumour rows, which match the shipped
  table exactly, joined to the saved doubling fraction and ploidy. Shipped figures do not change.

**When it is not shown, each with its own sentence:** doubled tumour (its path is shown instead);
doubling not called; borderline doubling call; custom doubling settings; ploidy that does not round to 2 (arm calls then
count from another number); no cancer type, or pan-cancer; type with too few tumours; input quality fails.

**How much doubtful doubling calls matter** (checked 2026-12-31, on the 27 types, 2,106 arm figures): 31 tumours are
borderline, and leaving them out moves no figure by more than 3.3 points. ABSOLUTE calls 377 of the 4,581 tumours it
covers doubled (8%); leaving those out moves 7 figures by 5 points or more, at most 8.9 (ESCA). They
stay in, and the page says: "Another method (ABSOLUTE) calls about 8% of these non-doubled TCGA tumours doubled."
(These counts are from before the borderline and ploidy exclusions; in the final group it is 357 of 4,533, also 8%.)

## Where

Analysis page, report and chat, in the place of "not available". The command line prints one line that points to
the report. No new figure: figure 7 already draws the arms. *(call)* Figure 7 keeps its share of **all** tumours of the
type, so its key and tooltip must say "all tumours, doubled or not"; otherwise one arm shows two unexplained
percentages. The chat inserts the saved values and follows the rule of answering only what was asked. Saved as a
new optional block in `results.json`; older analyses say "not run".

## Labels

"Calculated correctly": yes only once a test recounts the table with separate code, including some arms from their
segments. "Independent evidence": not tested; the check against Taylor's arm calls covers the 80% rule, not this one.
No pass mark is needed, because this is a count and not a call.

## Second opinion (2026-12-31)

A fresh reviewer read this against the TCGA rows. Taken: the wording above, figure 7 (the draft said 8), the
matched group, the no-change count, the subtype note, copy number per row. Not taken: showing the
table with a warning when ploidy rounds to 3, because refusing is simpler and affects 28 of 5,421 tumours.

## Approaches

- **A. Part 1 first, then the order (Harry's choice).** Useful sooner; stands if the order fails its checks.
- **B. Both together.** One finished feature, but this waits for the harder part.
- **C. Part 1 only.** Nothing on order, ever.

## It fails if it

- lets a frequency be read as an order or a prediction;
- compares with doubled tumours without saying so;
- changes any existing call, figure value or doubled-tumour result;
- hints at prognosis, diagnosis or treatment.

## Left to the builder

File layout, field names, exact placement. Tests first; full suite before any merge; Harry approves the merge.
