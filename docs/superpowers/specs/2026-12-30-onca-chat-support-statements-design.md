# Onca writes every statement about support (short design)

Status: **approved by Harry on 2026-12-30**, including the short note beside weakly supported results. Built the same day; see the methods log.

## Why

The chat is there so that a scientist can ask what a section of the data might mean, find data, or compare.
It should answer what was asked and nothing else (Harry, 2026-12-30).

Today the model may write that a result is supported, and Onca tries to catch it when it says too much.
Run on real values, that check kept 14 of 14 false example sentences and removed 3 of 4 true ones.

## What the scientist sees

**A question about meaning, a value or a comparison.** The answer, with no talk of support from the model.
Onca keeps its present short note for a result the answer rests on when independent evidence disagrees or
has not tested it. Nothing is added for other results, or when the evidence agrees.

> What might the high wGII mean here?
> wGII is 0.83, so much of the genome is gained or lost relative to the tumour's own ploidy ...

**A question about trust.** Onca prints the full label, with its limit, for the results asked about only.

> How far can I trust the ploidy?
> Ploidy is 2.67.
> *Onca's record.* Ploidy: calculated correctly: yes; independent evidence: disagrees (ABSOLUTE).
> *These labels describe checks across many tumours, not a check of this tumour.*

**A question about the words** ("what does independent evidence mean?"). Onca prints its own glossary entry.

## How it works

1. The answer format gains one list, `support_of`: the IDs of the results, or the glossary entry, whose
   support the question asks about. It is empty for every other question. Onca ignores unknown IDs.
2. Onca prints those labels from `validation_wording.py`, each once. A result printed this way does not
   also get the short note.
3. Any sentence in which the model describes support is cut, whether it affirms, denies or hedges. The rest of
   the claim stays, so that data beside it is not lost (added after a trial on 1,839 saved answers):
   "validated", "confirmed", "proven", "verified", "independent evidence", "calculated correctly", "reliable",
   "trustworthy", or a named source (ABSOLUTE, GISTIC, GRITIC and so on) agreeing or disagreeing.
   Ordinary uses stay: "supported by the segment on 8q", "this cannot be confirmed from these inputs". So does
   Onca's own caveat that ASCAT and ABSOLUTE disagree on doubling in some tumours.
4. The prompt loses the rules on how to word labels. It gains: answer only the question; do not add findings
   that were not asked about; leave support to Onca.
5. The full labels are no longer sent to the model. It gets one short list of the results that independent
   evidence disagrees with or has not tested, so that it does not build an explanation on them unawares.
6. The comparison chat works the same way. The report writer gets rule 3 but no `support_of`, because nobody
   asked it a question; the report's Methods section already gives the labels.

`label_conflict` and its phrase lists for denials, definitions and reach are deleted.

**Not changed:** the labels, their wording and limits, what counts, the two-hit block's own checks, the quality
and known-biology lines, and the old words in old analyses.

## Limits

- An unusual phrasing can still slip past rule 3. It matters less, because the model no longer sees the labels
  and Onca's own note or record still appears for a result the answer cites.
- Some harmless sentences will be removed. This is measured before the change is accepted.
- Whether the model fills `support_of` correctly, and stays on the question, can only be seen in a live run.

## Approaches considered

- **A. Onca writes it (chosen).** Exact wording; answers about trust read less naturally.
- **B. Keep extending the phrase lists.** Smaller change; there is always another phrasing.

## How it will be checked

- Tests first, on real `build_summary` values and not invented names. The 14 false sentences must all be
  removed. For the 4 true ones, the record Onca prints must carry the same facts, limits included.
- The new rule is run over the real answers saved from earlier paid runs, at no cost. Every sentence it would
  newly remove is read, and the count goes to Harry.
- The text sent to the model is measured before and after.
- Then one code reviewer, one science adviser and the full suite. A small paid run only if Harry agrees.
