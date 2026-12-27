# Onca: splitting the "validated" label (design)

Status: **approved by Harry on 2026-12-27, as drafted**, taking the proposed answer to every decision in
§6. No label has changed yet.

## 1. Why

"Validated" now covers two different claims: that Onca's sums are right, and that the answer agrees
with evidence Onca didn't start from. Ploidy and genome doubling carry the label because they match
ASCAT, whose copy number Onca was given. Both failed against ABSOLUTE, a separate program, and kept
the label by an owner decision (2026-10-01) with a caveat. A scientist could fairly call that misleading.

**Purpose link:** the reading of a tumour's history rests on these measures, so a reader must know
which ones have outside support.

## 2. The two labels

| Label | Question | Answers |
|---|---|---|
| **Calculated correctly** | Does Onca get the expected value from the same input? | yes / no / not tested |
| **Independent evidence** | Does it agree with a source that didn't use Onca's input copy number? | agrees / disagrees / not tested |

The second label always names its source, because sources differ in strength:
1. another program on the same tumours and the same arrays (ABSOLUTE, GISTIC, Taylor). This tests
   the calling, not the measurement. Several of these sources share ABSOLUTE, so they are not separate
   lines of evidence;
2. simulated tumours with a known answer;
3. different tumours (PCAWG).

None of these is proof about a patient's tumour, and the help text says so.

## 3. What each current label would become (draft, to be checked against each record)

| Result | Calculated correctly | Independent evidence |
|---|---|---|
| Ploidy | yes (ASCAT, r 0.999) | **disagrees** (ABSOLUTE, r 0.50) |
| Genome doubling | yes (ASCAT, 99.6%) | **disagrees** (ABSOLUTE, 82.6%; below its mark) |
| CIN signatures, unrounded input | yes (authors' own values, rho 1.00) | **not tested** |
| CIN signatures, whole-number input (already not validated) | no (rho 0.76; CX7 and CX14 withheld) | not tested |
| LOH fraction | yes (ASCAT, r 1.00) | **not tested** genome-wide |
| Whole-arm LOH | not recorded | agrees (ABSOLUTE, kappa 0.95) |
| Aneuploidy score and arm calls | not recorded | agrees (Taylor, kappa 0.85 for arms) |
| Gene amplification | not recorded | agrees, narrowly (GISTIC, kappa 0.529; mark 0.50) |
| wGII | recount made from ASCAT segments; direct match to be recorded | agrees (ABSOLUTE), in tumours where both agree on doubling |
| Fraction of genome altered | not recorded | agrees on ranking (two published sets; one came from ABSOLUTE) |
| Share of genome with 2+ copies of one allele | not recorded | agrees (ABSOLUTE), same limit as wGII |
| Subclones present | not recorded | agrees (simulated tumours only) |
| TP53 two hits, one copy left | yes (V1 recount) | supported in different tumours (PCAWG, V2-V4); no separate answer to compare with |

Results now "not validated" stay so. Where a check exists and failed, the label says "disagrees".

So **four results lose their plain "validated" label**: ploidy, genome doubling, CIN signatures and LOH
fraction. "Not recorded" may only mean the recount was not written into the status file.
`independent_recount.py` can't fill these gaps, since it reads ABSOLUTE only. New recounts from ASCAT
segments would need their own registered check.

## 4. Approaches

**A. Two labels side by side (agreed by Harry).** Clear; every display needs both.
**B. One graded label.** Shorter, but hides which part is missing.
**C. Keep "validated" with longer caveats.** Least work, and what readers already miss.

## 5. How it would work *(Claude's proposals)*

- Each recorded check gets a `tests` field: `calculation` or `independent`. The existing `kind` field
  can't be used: `caller` covers both ASCAT and ABSOLUTE.
- Both labels are worked out from the checks, once missing check records are added (the two-hit and
  subclonal results have none, so they would wrongly read "not tested"). A recorded owner decision can
  lower a label, never raise it: gain timing passed two checks and must stay not validated. A
  comparison that used Onca's own copy number is not independent. Ploidy and doubling then need no
  owner exception, because the disagreement is shown.
- Some code uses `validated` to decide what counts. **That behaviour stays the same in this change**;
  only what users read changes. Deciding what should count is a separate question.
- Report, analysis page, figures, chat and command line share one wording. Saved analyses keep the
  old label, with a line saying it predates the split.
- No check is re-run, and no mark or result changes.

## 6. Decisions **[Harry]**

1. Is the wording right: "calculated correctly" and "independent evidence: agrees / disagrees / not
   tested"?
2. Do you accept that ploidy and genome doubling will say "disagrees"? They stay usable: much of the
   gap is ASCAT and ABSOLUTE choosing different doubling solutions, and the text would say that.
3. Should simulated tumours count as independent evidence if clearly named? Proposed: yes.
4. TP53 two hits has support in different tumours but no separate answer to compare with. Is
   "supported in different tumours" acceptable as its own wording? Proposed: yes.

Checked by the science adviser on 2026-12-27; its findings are included.

**Added 2026-12-27, while building:**
- Taylor's arm calls were built from ABSOLUTE (Taylor et al. 2018, doi 10.1016/j.ccell.2018.03.007, STAR
  Methods, "Calculating Arm-Level Events and Aneuploidy Score"), so the source reads "Taylor 2018 (from
  ABSOLUTE)". It is not separate evidence from ABSOLUTE.
- Checks that look for a pattern known biology predicts, with no separate answer for each result (two-hit
  H2, H4 and H5; next events against relapse), have their own tag. A failure reads "disagrees"; a pass
  never reads "agrees". Claude's choice, for Harry to confirm; it changes no label today.
