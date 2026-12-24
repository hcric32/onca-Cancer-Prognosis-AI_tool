# Onca Agent Tree Implementation Plan

> **For agentic workers:** the main agent runs this plan with Harry, one task at a time, stopping
> after each for Harry. Tasks 5 and 6 are carried out by the agents made in Tasks 1 to 4.
> Steps use checkbox (`- [ ]`) syntax for tracking.

> **Outcome:** only the refusal fix was built; the number-word fix was dropped (see Task 6).

**Goal:** Four reusable Claude agents for building and checking Onca, proved by using them to fix the two chat faults from the live check.

**Architecture:** Each agent is a Markdown file in `.claude/agents/`; the chat session is the main agent. The two fixes sit in `ChatSession._ask` (`src/onca/agent/chat.py`), so the browser and the command line both get them through the existing `TurnResult.closing` and `claims`.

**Tech Stack:** Claude Code agent files; bash and pixi in WSL2; Python 3.12, pytest, ruff, mypy.

**Spec:** `docs/superpowers/specs/2026-12-24-onca-agent-tree-design.md`

## Global Constraints

- No paid model calls, no `llm`-marked tests, no reading of API keys, no writes to `~/onca-data`.
- The scope filter (`POLICY`) and every other grounding check keep their current strictness.
- Refusal line, exactly: "Onca only describes copy-number findings. It can't assess prognosis or diagnosis, or advise on treatment."
- At most one rewrite request per question; at most two rounds of review fixes, then Harry.
- Never run `pixi run ruff format`; format named files only.
- Harry decides merges, pushes, paid runs, and changes to methods or "validated" labels.
- Branch `agent-tree`; commits end `Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>`.

## Review Focus

1. A sentence with both a number word and a scope word ("Three drugs ..."): never sent for a rewrite, and the refusal line shows. (Task 5, Task 6)
2. The rewrite fails (declined, cut off, wrong number of claims, tool call, model error, blocked by the egress gate): the first answer still shows and the chat still works. (Task 6)
3. A rewrite that breaks another rule: it stays removed, with the original reason. (Task 6)
4. The token budget is used up by the first answer: no rewrite is asked for. (Task 6)
5. Comparison chats: both fixes work there too, and tumour lead lines still match the final claims. (Task 5, Task 6)

---

### Task 1: The tester, and a safe way to run checks

**Files:**
- Create: `scripts/agent_check.sh`, `.claude/agents/onca-tester.md`

**Interfaces:**
- Produces: `bash scripts/agent_check.sh tests <paths...>`, `... lint`, `... full`; exit 0 only when all pass. Agent `onca-tester`.

- [x] **Step 1:** Write `scripts/agent_check.sh`. It always sets a dummy `ANTHROPIC_API_KEY`, `ANTHROPIC_BASE_URL=http://127.0.0.1:9`, a throwaway `ONCA_DATA_DIR` and an on-disk `TMPDIR` under `/var/tmp/onca-agents`, and excludes `r`, `reference` and `llm` tests. `lint` runs ruff check, ruff format --check and mypy. `full` runs the suite as six independent groups of whole files side by side, then lint.
- [x] **Step 2:** Run `lint` and `tests tests/agent/test_chat.py`. Expected: exit 0. Run `tests` on a scratch test that fails. Expected: non-zero exit and the failing test named.
- [x] **Step 3:** Write the agent file. `tools: Read, Grep, Glob, Bash`; `model: sonnet`. It runs only `agent_check.sh` and read-only git commands, never edits, and reports the command, the counts, each failure with its message, and what it did not run.
- [x] **Step 4: Trial.** The main agent plants a one-word fault in `chat.py`, uncommitted, and asks the tester to check the chat tests. Expected: it names the failing test, fixes nothing, and `git status` shows only the plant. Remove the plant.
- [x] **Step 5:** Show Harry the file and the report; commit.

> **Changed 2026-12-25:** this session only sees a new agent file after Claude Code restarts, so
> the files for Tasks 2, 3 and 4 were written together. Their trials still run one at a time.

### Task 2: The code reviewer

**Files:** Create `.claude/agents/onca-code-reviewer.md`

**Interfaces:**
- Consumes: a request, and the path of a saved diff.
- Produces: findings, each `severity (important/minor) | file:line | what goes wrong, with an example input | suggested change`; or "No findings" plus what was read.

- [x] **Step 1:** Write the file. `tools: Read, Grep, Glob`; `model: inherit`. It reviews only the change, reads the surrounding code before claiming a fault, and says which findings it could not confirm.
- [x] **Step 2: Trial.** Give it a scratch diff with two planted bugs and one harmless oddity. Expected: both bugs found with correct lines; the oddity not marked important.
- [x] **Step 3:** Show Harry; commit.

### Task 3: The science and safety adviser

**Files:** Create `.claude/agents/onca-science-adviser.md`

**Interfaces:** Same input and finding format as Task 2.

- [x] **Step 1:** Write the file. `tools: Read, Grep, Glob`; `model: inherit`. It checks: no stated or implied prognosis or treatment advice; claims no stronger than the evidence; gain timing described as not validated; exploratory and "not validated" labels kept; numbers, cutoffs and denominators that match `docs/methods-and-changes-log.md`; plain wording for a scientist.
- [x] **Step 2: Trial.** Give it a scratch paragraph with three planted faults (an implied prognosis, gain timing called validated, a wrong CIN minimum) and one correct sentence. Expected: the three found, the correct one left alone.
- [x] **Step 3:** Show Harry; commit.

### Task 4: The fixer

**Files:** Create `.claude/agents/onca-fixer.md`

**Interfaces:**
- Consumes: one task's text from this plan, plus Global Constraints.
- Produces: an uncommitted change, and a report of files changed, the test seen failing first, the test passing, and any doubt.

- [x] **Step 1:** Write the file. `tools: Read, Grep, Glob, Edit, Write, Bash`; `model: inherit`. Failing test first, smallest change, only the files named, no commits, stop and ask when the task is unclear.
- [x] **Step 2:** Show Harry; commit. Its trial is Task 5.

### Task 5: A clear refusal (run by the tree)

**Files:**
- Modify: `src/onca/agent/grounding.py`, `src/onca/agent/chat.py` (`_ask`)
- Test: `tests/agent/test_chat_removed_claims.py` (new), `tests/agent/test_compare_chat.py`

**Interfaces:**
- Produces in `grounding.py`: `REFUSAL: str` (the exact line above); `mentions_scope(text: str) -> bool`, the existing two-variant `POLICY` search, now also used by `_check`.

- [x] **Step 1: Fixer writes failing tests.** With the `session` pattern from `test_chat.py`:
  - `test_out_of_scope_removal_shows_the_refusal_once`: two claims, "The outlook cannot be assessed." and "No drug can be named.", both citing `r1`; `turn.closing.count(REFUSAL) == 1` and `turn.claims == []`.
  - `test_number_word_claim_about_drugs_shows_the_refusal`: "Three drugs are listed."; `REFUSAL in turn.closing`.
  - `test_other_removals_show_no_refusal`: a claim with an unknown value slot; `REFUSAL not in turn.closing`.
  - `test_comparison_chat_shows_the_refusal`, in `test_compare_chat.py`.
- [x] **Step 2:** Run them. Expected: FAIL, `REFUSAL` not defined.
- [x] **Step 3: Implement.** In `_ask`, when `mentions_scope` is true of any removed claim's text, put `REFUSAL` first in `closing`.
- [x] **Step 4: Tester** runs `tests tests/agent tests/ui tests/agent_eval`, then lint. Expected: exit 0.
- [x] **Step 5: Both advisers** read the saved diff side by side. The main agent accepts or rejects each finding with a reason; accepted ones go back to the fixer (two rounds at most).
- [x] **Step 6:** Show Harry the reports and decisions; commit.

### Task 6: One rewrite for number words (run by the tree)

> **Not built (Harry, 2026-12-25).** It affected 2 of 47 chat statements in the live check, both in
> one answer; nothing false gets through without it, and it would add paid calls and complexity to
> the safety path. Pick it up if useful answers are often lost.

**Files:**
- Modify: `src/onca/agent/chat.py`
- Test: `tests/agent/test_chat_removed_claims.py`, `tests/agent/test_chat_history.py`

**Interfaces:**
- Consumes: `mentions_scope` and `NUMBER_WORDS` from `grounding.py`.
- Produces: `ChatSession._rewrite(self, claims: list[Claim], removed: list[RemovedClaim], audit_ids: list[str]) -> list[Claim]`, giving the full claim list in its original order with accepted rewrites swapped in.

Rules: ask only about claims removed as `NUMBER_WORDS` for which `mentions_scope` is false. Send one user message listing them, asking for the same number of claims in the same order, with no number words, no new facts and the same citations. Use the same system prompt, tools and output schema, so the history stays valid. Accept a reply only if it is a finished answer with no tool calls and the right number of claims; swap in a rewrite only if `check_claim` returns None. Then `_ask` grounds the whole list once more, so signature names, lead and closing lines follow the final claims. On any failure (`Exception`, not `BaseException`) return the original claims and take the rewrite messages out of the history. Count its tokens and audit id with the turn's.

- [ ] **Step 1: Fixer writes failing tests:**
  - `test_number_word_claim_is_rewritten_in_place`: first reply has "Ploidy is {ploidy.ploidy}.", "Three arms were lost.", "Fine."; second has "Several arms were lost."; the claims show in that order, `removed == []`, two requests, two audit ids, tokens of both counted.
  - `test_failed_rewrite_keeps_the_first_answer`, parametrised over: a declined reply, a cut-off reply, a tool call, two claims instead of one, "Four arms were lost.", "The outlook is unclear.", `ModelError`, `EgressBlocked`; the good claims still show, the removed reason is `NUMBER_WORDS`, exactly two requests, and a second question works.
  - `test_scope_claims_are_never_sent_for_a_rewrite`: "Three drugs are listed."; one request.
  - `test_no_rewrite_when_the_budget_is_used_up`: one request.
  - `test_other_removal_reasons_ask_for_no_rewrite`: unknown value; one request.
  - In `test_chat_history.py`: after a good rewrite the next request holds question, answer, rewrite request, rewrite, next question; after a failed one it holds question, answer, next question.
- [ ] **Step 2:** Run them. Expected: FAIL.
- [ ] **Step 3: Implement** `_rewrite` and call it from `_ask`.
- [ ] **Step 4: Tester**, then **both advisers**, as in Task 5 steps 4 and 5.
- [ ] **Step 5:** Show Harry; commit.

### Task 7: Finish and look back

**Files:** Modify `docs/methods-and-changes-log.md`; create `docs/how-the-agents-work.md` (one page: the tree, what each agent is for, how to call it, the rules).

- [x] **Step 1:** Tester runs `full`. Expected: exit 0. Main agent runs `python scripts/check_forbidden_files.py` from Windows. Expected: 0 problems.
- [x] **Step 2:** Code reviewer reads the whole branch diff once; resolve findings as before.
- [x] **Step 3:** Write the log entry and `docs/how-the-agents-work.md`, including which findings were real and which agents earned their place; commit.
- [ ] **Step 4:** Ask Harry whether to merge and push, and separately whether to pay for a live re-check of the two questions.
