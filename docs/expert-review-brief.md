# Brief for an outside expert (draft)

For a cancer genomics researcher with copy-number experience. Not sent to anyone.

**What Onca is.** A research tool that reads a tumour's allele-specific copy number, and optionally its
mutations, and reports genome instability, arm and gene changes, evidence of subclones, tumour
suppressors with both copies hit, and order of events around genome doubling. Fixed code makes every
call; a language model only writes summaries, which are checked against the results. Research use only.
It was built with heavy use of AI, and no independent expert has reviewed it.

**What we most need checked**
1. Are ploidy and genome doubling usable, given 83% agreement with ABSOLUTE on doubling?
2. Is it sound to order single-copy gains in non-doubled tumours from mutation counts, and are the
   proposed checks and marks fair? (`docs/validation/order-of-gains-checks.md`)
3. Is anything shown likely to mislead a scientist, even with its caveat?
4. Gene amplification passed narrowly (kappa 0.529, mark 0.50). Is it good enough to show?
5. What would you need to see before using a result in a paper?

**What to read, about an hour:** this page; one example report; `docs/validation/`;
`src/onca/data/validation_status.json`.

**Known weaknesses:** deep-deletion, focal-region and general two-hit checks failed; gain timing in
doubled tumours lost its label; most checks use the same TCGA tumours; one operator; no outside users.

**Before sending [Harry]:** choose who; decide how to share a private repository; choose an example
report made only from open data.
