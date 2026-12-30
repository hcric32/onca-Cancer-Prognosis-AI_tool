# Support Statements Implementation Plan

> **For agentic workers:** implement task by task, test first. Steps use checkbox syntax for tracking.

**Goal:** In the chat, Onca and not the model writes every statement about how well a result is supported, and only
when the question asks about it.

**Architecture:** A new module cuts sentences about support from the model's claims before they are rendered. The
answer format gains `support_of`; Onca prints the saved labels of those items. The model is sent only which
results are weakly supported, not the labels.

**Tech Stack:** Python 3.12, pydantic, pytest; run in WSL through pixi.

**Spec:** `docs/superpowers/specs/2026-12-30-onca-chat-support-statements-design.md`

## Global Constraints

- The chat answers only what was asked. Onca adds nothing about support unless `support_of` names it, except the
  present short note (`Labelled.remark`) on a result the answer rests on.
- Label wording comes only from `src/onca/validation_wording.py`. No label, limit, cutoff or status changes.
- Analyses saved before the labels keep their old words.
- Tests on support use real `build_summary` values, never invented names.
- No paid model call. Format with `ruff format <files>`, never `pixi run ruff format`.
- mypy, ruff and the existing two-hit, quality and known-biology checks must still pass.

## Review Focus

1. A claim with data and a support sentence: the data stays (Task 1).
2. A sentence leaning on a cut one ("So is ploidy."): it goes too (Task 1).
3. `support_of` naming an unknown, descriptive or figure ID: ignored, no crash (Task 2).
4. Every claim cut but `support_of` filled: Onca's record still appears, not an empty answer (Task 2).
5. An analysis saved before the labels: its record reads "not validated", without `LABELS_SCOPE` (Task 2).

### Task 1: Cut sentences about support

**Files:** create `src/onca/agent/support_talk.py`; modify `src/onca/agent/grounding.py` (`_check`, `ground`,
`OVERSTATED`), `src/onca/agent/consistency.py` (delete `label_conflict` and everything only it uses, from
`_has_new_support` to `_is_claim_denied`); test `tests/agent/test_support_talk.py`; replace
`tests/agent/test_label_claims.py` and the overclaim tests in `test_grounding_closing.py` and
`tests/test_label_review_gaps.py`.

**Produces:** `support_words(sentence: str) -> str | None`; `cut_support(text: str) -> tuple[str, list[str]]` (what
stays, what was cut). `OVERSTATED = "Onca states how well a result is supported, not the model"`.

- [ ] **Step 1: failing tests.** With real values: each of the 18 sentences in
  `memory/scripts/label_repro_real.py` gives `cut_support(text)[0] == ""`. These stay whole:
  "The gain is supported by the segment on 8q.", "This cannot be confirmed from these inputs.",
  "An only-in verdict does not prove the change is absent.", "ASCAT and ABSOLUTE disagree on doubling for a
  minority of tumours.", "A chromosome-only re-run is not supported." And:
  `cut_support("MDM2 has {a} copies. The method is not validated.")[0] == "MDM2 has {a} copies."`;
  `cut_support("The gene method is not validated. It labels PTEN as deeply deleted.")[0] == "It labels PTEN as deeply deleted."`
- [ ] **Step 2: run, see them fail.**
- [ ] **Step 3: implement** with these measured patterns (tidy the names and types; keep the patterns):

```python
import re
I=re.I
_AGREES=r"(?:(?:dis)?agree\w*|match\w*|support\w*|back(?:s|ed)|confirm\w*|consistent|contradict\w*|in\s+line)"
_SOURCE=r"\b(?:ABSOLUTE|GISTIC\w*|GRITIC|PCAWG|cBioPortal|Thorsson|Taylor)\b"
# Onca's own caveat about two callers, sent to the model
CALLERS=re.compile(r"\bASCAT(?:-style)?\s+and\s+ABSOLUTE\b")
TALK=(
 re.compile(r"\b(?:un|in)?validat\w*",I),
 re.compile(r"(?<!\bbe )(?<!\bto )\b(?:confirmed|confirms|verified|verifies|corroborated|substantiated)\b|\b(?:un)?proven\b|\bunverified\b|(?<!not )\bproves?\b",I),
 re.compile(r"\bindependent\s+(?:evidence|methods?|data|sources?|programs?|support|studies|study)\b|\bindependently\s+(?:confirmed|supported|verified|checked|tested|backed)\b",I),
 re.compile(r"\b(?:calculated|computed)\s+correctly\b|\bcorrectly\s+(?:calculated|computed)\b",I),
 re.compile(r"\b(?:un)?(?:reliab\w*|trustworth\w*|trusted)\b",I),
 re.compile(r"\b(?:well|best|strongly|poorly|weakly|fully|partly)[\s-]+supported\b|\b(?:supported|backed)\s+(?:by|in)\s+(?:\w+\s+){0,2}(?:evidence|methods?|data|checks?|programs?|tumou?rs)\b|\bevidence\s+(?:\w+\s+){0,2}"+_AGREES+r"\b",I),
 re.compile(rf"{_SOURCE}[^.;]*\b{_AGREES}\b|\b{_AGREES}\b[^.;]*{_SOURCE}"),
)
SPLIT=re.compile(r"(?<=[.!?])\s+")
# leans on the sentence before: no meaning of its own once that is cut
LEANS=re.compile(r"^(?:so|neither|nor|likewise|the\s+same|as)\b|^(?:this|that|these|those|it|they|both)\s+(?:is\s+|are\s+)?(?:also|too|holds?|appl(?:y|ies)|goes)\b|\b(?:is|are|was|were|does|do|has|have)(?:\s+(?:not|too|also))?[.!?]?$",I)
def talks(s):
    s=CALLERS.sub("two callers",s)
    return next((m[0] for p in TALK if (m:=p.search(s))),None)
def cut(text):
    kept=[];gone=[];after=False
    for s in SPLIT.split(text):
        if talks(s) or (after and LEANS.search(s)): gone.append(s); after=True
        else: kept.append(s); after=False
    return " ".join(kept),gone
```

  In `ground`: cut first. Nothing left: `RemovedClaim(claim, OVERSTATED, detail)`. Something left: check and render
  a claim holding only what stays, and record the cut sentences as a `RemovedClaim` too. Callers match kept claims
  by identity (`chat.py`, `dropped`), so `ground` must keep that working: check every caller of `ground`.
- [ ] **Step 4: run the tests in `tests/agent`;** expected: pass.
- [ ] **Step 5: commit.**

### Task 2: `support_of` and Onca's record

**Files:** modify `src/onca/agent/chat.py` (`ChatAnswer`, the answer branch of the turn loop),
`src/onca/agent/grounding.py` (`closing_line`), `src/onca/validation_wording.py` (the heading);
test `tests/agent/test_support_of.py`.

**Produces:** `ChatAnswer.support_of: list[str] = []`; `support_record(ids: Sequence[str], ctx: GroundingContext,
glossary: Sequence[GlossaryEntry]) -> list[str]`, closing lines in the order asked, each once.

- [ ] **Step 1: failing tests** (FakeModel):
  - `support_of=["ploidy.ploidy"]` closes with "Onca's record. Ploidy and genome alteration: ploidy: calculated
    correctly: yes; independent evidence: disagrees (ABSOLUTE)." then `LABELS_SCOPE`.
  - `["wgii.wgii"]` includes "only in tumours where ASCAT and ABSOLUTE agree on genome doubling".
  - `["g:validation"]` prints that glossary entry's text.
  - `[]` prints no record, and the closing is what it is today.
  - a result in the record is not also named by `closing_line` or a note inline.
  - the five Review Focus cases 3 to 5.
- [ ] **Step 2: run, see them fail. Step 3: implement. Step 4: run `tests/agent`. Step 5: commit.**

### Task 3: What the model is told

**Files:** modify `src/onca/agent/summaries.py` (`LABEL_PROMPT`, `TWO_HIT_PROMPT`, `build_summary`), `index.py`,
`lookups.py` (label fields and badge text), `chat.py`, `compare_chat.py`, `report.py`, `validation_wording.py`
(`labels_for_model`); test `tests/agent/test_support_prompt.py`.

**Produces:** `weak_for_model(pairs: Iterable[tuple[str, str]]) -> dict[str, list[str]]`: keys "disagrees" and
"not tested", each with its IDs; agreeing, mixed and not-applicable results are left out; an old "not validated"
counts as "not tested". It replaces `labels_for_model` everywhere, in a field named `weak`.

- [ ] **Step 1: failing tests:** no request (chat, comparison, report, every lookup) contains "calculated correctly:"
  or "independent evidence:"; ploidy is under "disagrees"; the chat and comparison prompts hold "Answer only the
  question that was asked" and `support_of`; the report prompt does not hold `support_of`.
- [ ] **Step 2: run, see them fail.**
- [ ] **Step 3: implement.** The new `LABEL_PROMPT` says: Onca writes every statement about how well a result is
  supported, and removes any sentence of yours that does; `weak` lists results that independent evidence
  disagrees with or has not tested, so do not build an explanation on one alone, and do not mention the list.
  Chat and comparison only: if the question asks how far a result can be trusted, or what the two labels mean, put
  its IDs (or g:validation) in `support_of`, otherwise leave it empty; answer only the question that was asked,
  and do not add findings it did not ask about. Remove the two-hit prompt's sentences on its label.
- [ ] **Step 4: run `tests/agent`; print characters sent before and after. Step 5: commit.**

### Task 4: Check and record

- [ ] Run the rule over the saved real answers (`memory/scripts/replay_support.py`); read every newly cut sentence
  without "validat"; record both counts.
- [ ] Update `docs/methods-and-changes-log.md`, `docs/agent-notes.md` and `README.md`.
- [ ] Full suite; one onca-code-reviewer and one onca-science-adviser; fix; commit. No merge or push without Harry.
