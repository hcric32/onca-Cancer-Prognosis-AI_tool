# Order of gains without doubling: checks T1-T4

**DRAFT. Not approved, not registered, nothing run.** Harry approves the marks before any code
computes an order. Design: `docs/superpowers/specs/2026-12-27-onca-order-without-doubling-design.md`.

## What was looked at before writing this

- Input counts for PCAWG (arms, SNVs, depth). No timing was computed.
- A reviewer saw GRITIC's released totals: 273 of 536 tumours had a pair with non-overlapping ranges.
  T4's mark was not set from it.
- A best-case planning sum from read counts, with no tumour data: the smallest gap (as a share of the
  whole line) that one pair needs to be told apart 80% of the time, at purity 0.6 and mid-line.

| Reads per copy | State | 20 SNVs | 50 | 100 | 200 | 400 |
|---|---|---|---|---|---|---|
| 5 | 2:1 | 0.95 | 0.60 | 0.43 | 0.30 | 0.21 |
| 5 | 2:0 | 0.56 | 0.36 | 0.25 | 0.18 | 0.13 |
| 10 | 2:1 | 0.81 | 0.52 | 0.36 | 0.26 | 0.18 |
| 10 | 2:0 | 0.50 | 0.32 | 0.22 | 0.16 | 0.11 |

Real data will do worse. **20 SNVs is too few to order most 2:1 gains, and many tumours will only
show "can't be separated".** In the best case, 302 of the 360 tumours with two or more gains have a pair
that could show a gap of 0.4, and 148 one of 0.2. The median timeable arm has about 165 SNVs.

## Proposed marks **[Harry]**

| Check | Mark | Minimum data |
|---|---|---|
| T1a stated orders that are wrong (simulated) | at most 5%, upper 95% limit at most 8% | 400 stated pairs, 100 tumours |
| T1b tumours with a false order, all gains planted together | at most 5%, upper limit at most 8% | 400 tumours |
| T1c true position inside the 95% range | at least 90% | 400 gains |
| T1d correct order given when gap is 0.4+, both arms 100+ SNVs, nrpcc 10+ | at least 50% | 200 pairs |
| T2 two arms of one chromosome called clearly different (real) | at most 10% | 200 chromosomes able to show a gap of 0.4 |
| T3 2:1 and 2:0 arms called clearly different in doubled tumours (real) | at most 10% of tumours; one counts if any eligible pair is called different | 100 tumours with a 2:1/2:0 pair able to show a gap of 0.4 |
| T4 same order as GRITIC, where both state one | at least 90% | 50 pairs, 30 tumours |

"Able to show a gap of 0.4" means 80% power for one pair, worked out from SNV count, depth, purity and
state only. In the best case, 303 of 440 chromosomes (T2) and 371 of 385 tumours (T3) qualify. Real
numbers will be lower.

T1a and T1c must be met separately for 2:1/2:1, 2:0/2:0 and 2:1/2:0 pairs (T1c: for 2:1 and 2:0
gains), each with its own minimum. Limits are found by resampling whole tumours, because pairs from one
tumour are not independent. T1c, T2 and T3 also report a 95% limit.

Below the minimum the result is "not enough data", never a pass. T1a-T1d are also shown by SNV count; T2-T4 by cancer type.

**Why these numbers.** 5% is the error the method claims to hold. T1d is set below the best case above
because it must also allow for several pairs per tumour. T2 and T3 allow for arms that really were
gained separately; how many is unknown, so 10% is a judgement, not a published figure.

## Rules fixed before the run

- Simulated tumours are split into tuning and test sets by the real tumour they copy. The test set is
  opened once, after cut-offs are committed.
- Planted gaps are spread evenly from 0 to 1, with a separate tied set for T1b.
- Rates that change over time: "true position" is the share of the arm's per-copy mutations that came
  before the gain, so T1c has a clear target.
- Stress tests (design, section 7) are reported one by one. **[Harry]** Proposed: they carry no mark,
  but one with over 10% wrong orders is named as a limit wherever an order is shown.
- GRITIC states an order when at least 95% of its posterior samples agree on it.
- Bad methods that must fail first: answer nothing, random order, reversed order, and the 2:1 sum used
  on 2:0 arms.

## Outcomes

T1, T2 or T3 fails or lacks data: no order is shown. T4 alone fails: orders are shown as not
validated. All pass: Harry decides on the label.
