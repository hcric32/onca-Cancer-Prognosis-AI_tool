# What Onca needs before others can rely on it (draft)

Facts gathered 2026-12-27. **Not legal advice.** Nothing here has been decided.

## Licence

The repository is private and has no licence, so by default nobody else has permission to reuse it.

| Part | Terms found | Why it matters |
|---|---|---|
| PyClone-VI (subclones; in the default environment) | GPL-3.0-or-later | May limit which licence Onca can use if shipped together |
| R, VGAM, limSolve | GPL | Same question for the R parts |
| CINSignatureQuantification | academic, non-commercial | Not bundled; users accept it themselves. Rules out commercial use of that part |
| OncoKB cancer gene list (source of the gene panel) | commercial redistribution terms not confirmed | The panel ships inside Onca |
| CIViC, GENCODE, TCGA and PCAWG-derived tables | not checked here | Need crediting; terms to confirm |
| Other Python packages checked | MIT, BSD, Apache-2.0, MPL-2.0 (R data.table), Artistic-2.0 (VariantAnnotation) | Usually simple to combine |

**[Harry]** The first choice is academic and open, or keeping a commercial route. The second needs
advice from a university technology-transfer office or a lawyer.

## Frozen version

Tag a version; archive it with a DOI; add `LICENSE`, `CITATION.cff` and a change list; confirm that a
clean machine reproduces the example and the validation tables; provide an installer that needs no coding.

## Test by another lab

1. They choose tumours Onca has never used, with allele-specific copy number and an outside answer.
2. Questions and pass marks are fixed and dated before they run anything.
3. They run the frozen version from the instructions, without our help. Needing help is a finding.
4. They hold the answers and do the scoring. All results are reported, including fails.

Copy number from a single program would also settle the open TP53 question.

## Methods paper outline

1. Problem: copy-number tools rarely say which conclusions their data can support.
2. Method: fixed calls, traceable evidence, refusal when data are too weak, checked summaries.
3. Validation: every registered check, passes and fails together.
4. Findings that may interest others: how far copy-number-only timing agrees with mutation-based
   timing, and why agreement between methods sharing assumptions is weak evidence.
5. Limits, AI use in the build, data and code access.

A search for closely related tools is needed before claiming anything is new.
