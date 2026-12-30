# Onca: how common this tumour's arm changes are, without genome doubling (design)

Status: **draft, waiting for Harry's approval.** Part 1 of
`2026-12-27-onca-order-without-doubling-design.md`, split off by Harry on 2026-12-31 (approach A). Part 2
(order of gains) follows, with its own checks. Items marked *(call)* are Claude's proposals.

## Why

A tumour without genome doubling gets only "Evolution path not available: no doubling detected."
That is 5,435 of 9,966 TCGA tumours on disk. Such a user should at least learn which of the tumour's
arm changes are usual for its type and which are not.

**Purpose link:** an arm change that is common in a type is a recurrent event in how that type
develops; an uncommon one sets this tumour apart. Neither says when it happened, that it drove the tumour, or
what will happen next.

## What the user sees

LIHC figures are real; the tumour is made up.

```
Arm changes compared with non-doubled TCGA LIHC tumours
Order can't be known from copy number alone. This is how common each change is, not when it happened.

1q gain     68%  (139 of 204; 95% range NN-NN%)
8q gain     52%  (107 of 204; ...)
16q loss    29%  (59 of 204; ...)
17p loss    47%  (95 of 204; ...)
```

- Only the arm changes this tumour has. Common changes it lacks are not listed: that would read as a
  prediction. *(call)*
- Listed by chromosome, not by how common they are, so the list can't be taken for an order. *(call)*
- No "usual" or "rare" label: that would need a cut-off nobody has tested. *(call)*
- Each arm on its own; nothing on which changes occur together.
- No arm change: "No whole-arm gain or loss found." The table is then left out.

## Method *(call)*

- **Compared with:** TCGA tumours of the type that Onca calls not doubled and whose input quality
  does not fail (5,421 tumours). A type needs at least 40, the minimum already used for doubled paths. 27 of
  33 types have that; TGCT, UCS, ACC, CHOL, DLBC and KICH do not, and the page says so.
- **Rule for a change:** the arm's mean copy number is at least 0.5 above or below 2. The same rule is
  used for this tumour and for TCGA; it is the one behind the shipped counts. It differs from Onca's arm call,
  which asks how much of the arm is altered, so the two can disagree on an arm. When they do, the
  row says so.
- **Why the shipped counts can't be used:** they mix doubled and non-doubled tumours. In BRCA, 17p loss
  is in 64% of all tumours, 48% of non-doubled and 78% of doubled ones. Over the 27 types, 28% of
  arm figures differ by more than 10 points.
- The counts are added to the packaged table from the saved per-tumour rows, which match the shipped
  table exactly. Shipped figures do not change.
- Copy-neutral LOH is not counted, because it does not change the arm's copy number. The page says so.

**When it is not shown, each with its own sentence:** doubled tumour (its path is shown instead);
doubling not called; borderline doubling call; custom doubling settings; no cancer type, or
pan-cancer; type with too few tumours; input quality fails.

## Where

Analysis page, report, command line and chat, in the place of "not available". No new figure: figure 8
already draws the arms. *(call)* Figure 8 keeps its share of **all** tumours of the type, so its key must
say "all tumours, doubled or not"; otherwise one arm shows two unexplained percentages.
The chat inserts the saved values and follows the rule of answering only what was asked. Saved as a
new optional block in `results.json`; older analyses say "not run".

## Labels

"Calculated correctly": yes only once a test recounts the table with separate code. "Independent
evidence": not tested. No pass mark is needed, because it is a count and not a call; it rests on Onca's doubling
call, which disagrees with ABSOLUTE, and the page says that.

## Approaches

- **A. Part 1 first, then the order (Harry's choice).** Useful sooner; stands if the order fails its checks.
- **B. Both together.** One finished feature, but this waits for the harder part.
- **C. Part 1 only.** Nothing on order, ever.

## It fails if it

- lets a frequency be read as an order or a prediction;
- compares with doubled tumours without saying so;
- changes any existing call, figure or doubled-tumour result;
- hints at prognosis, diagnosis or treatment.

## Left to the builder

File layout, field names, exact placement. Tests first; full suite before any merge; Harry approves the merge.
