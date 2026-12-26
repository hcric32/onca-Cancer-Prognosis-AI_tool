# Primary against relapse: scoping note

Status: **notes for a later brainstorm, not a design.** Nothing here is agreed. Figures come from
Onca's own records and earlier research report; items marked *check* were not verified for this note.

## Why it fits Onca

One sample shows what a tumour has collected. Two samples from one patient show what changed between
them, which is the closest Onca can get to direction. It is still not a prediction, and a change seen
after treatment is not proof that treatment caused it.

## What Onca does already

`onca compare` sets tumours side by side and gives each finding a verdict: shared, only in one,
different, or not comparable. It deliberately never says "acquired" or "lost", because a call missing
from one sample may only reflect lower purity or sampling. It takes the user's word that two tumours
are related.

## What could honestly be added

| Statement | Honest with two samples? |
|---|---|
| These tumours probably share an origin | Yes, if enough breakpoints or mutations match |
| This change was probably there before they split | Yes, if in both with the same breakpoints; the same arm change can also happen twice |
| This change is new in the relapse | Only if Onca could have seen it in the primary |
| The relapse came from a small part of the primary | Needs mutations and enough depth |
| Treatment caused this change | No |

The most useful first piece may be **"could Onca have seen it?"**: given the primary's purity, depth
and segments, would this change have been visible there? That is what separates new from missed.

## Data

- **TCGA:** 58 patients with a recurrent tumour (ovarian 19, lower-grade glioma 16, glioblastoma 13),
  with open copy number. An earlier Onca check found only 12 usable pairs for a different question
  (20 were needed). They have no known answer, so they test consistency only.
- **PCAWG:** 62 donors on disk with more than one sample. Which are primary and relapse was not checked.
- **GLASS (glioma, 222 patients with two or more time points):** *check* whether copy number is open.
- **Simulated pairs** with a known history would be needed for any "validated" label.
- MEDICC2 builds copy-number trees from several samples. *check* its licence and current state.

## Questions for Harry, when this stage starts

1. Who is it for first: a scientist with one pair, or a group with many?
2. Is "new, or could have been missed" the right first question?
3. Should Onca test whether two tumours are related, or keep taking the user's word?

## Suggested first steps

Count usable pairs by cancer type, purity and data type; check GLASS access; then brainstorm.
