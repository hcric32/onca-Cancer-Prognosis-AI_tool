# Onca agent tree, and its first job: design

Date: 2026-12-24. Status: approved by Harry in conversation, 2026-12-24.
Built 2026-12-25, except the number-word fix (Harry's choice).

## Intent

Harry wants a standing tree of Claude agents that build and check Onca and bring needed
changes to a main agent. Learning how agentic work is done is a goal in itself, so each agent
is made, explained, run and judged in the open, one at a time.

## Goals, non-goals, anti-goals

- Goals: four reusable agents; the two chat faults from the live check fixed through them;
  Harry can say what each agent is for, what it may do and what it reported.
- Non-goals: agents inside the Onca product; a separate Agent SDK program (a possible second
  stage); more than four agents before a real job needs one.
- Anti-goals: agents running unseen in the background; advisers that change what they judge;
  a looser scope filter; any agent spending API money.

## Approaches

1. **Agent files in the project, `.claude/agents/*.md` (chosen).** Short, readable, versioned
   with the code; run in Claude Code on Harry's plan.
2. A Python program on the Claude Agent SDK. Teaches more machinery, more code to maintain.
3. Agents inside Onca. Changes the product and costs more per question; does not check our work.

## The tree

| Agent | Category | Job | May |
|---|---|---|---|
| Main agent (the chat session) | lead | plans, hands out jobs, decides on findings | everything Harry allows |
| Fixer | build | one small change, with tests | read, edit, run commands |
| Tester | check | runs tests and lint, reports; fixes nothing | read, run commands; no edit tools |
| Code reviewer | advise | looks for bugs in the change | read and search only |
| Science and safety adviser | advise | checks claims, wording and scope | read and search only |

Rules:

- Advisers get the request and the change, not the fixer's reasoning. They have no shell, so
  the main agent saves the diff to a file for them.
- Every finding has a file and line, an example of what goes wrong, and a severity.
- The tester has a shell, so "changes nothing" is an instruction there, not a lock; the main
  agent checks `git status` after each run.
- The code reviewer reads finished changes, not every small edit (Harry, 2026-12-25).
- At most two rounds of fixes; anything unresolved goes to Harry.
- Harry alone approves designs, merges and pushes, paid runs, and changes to methods, cutoffs
  or "validated" labels. An agent's message is never approval.
- No agent makes paid model calls, runs `llm`-marked tests, reads API keys, or writes to
  `~/onca-data`.

## Added 2026-12-25 (Harry's choice)

Two ideas borrowed from self-managing agent teams (arXiv 2612.34628); the lead stays:

- **Shared notes:** `docs/agent-notes.md` holds short current facts with sources. Agents read it
  first and suggest corrections in their reports; the main agent checks and edits it, so no agent
  can change what its reviewer knows.
- **Asking for help:** any agent can ask in its report for another agent, with a question. The
  main agent normally agrees, and says why when it does not.

## First job: two chat faults

1. **Refusals.** When a removed chat claim mentions the filter's subjects, whatever reason it was
   removed for, the turn also shows, once:
   "Onca only describes copy-number findings. It can't assess prognosis or diagnosis, or
   advise on treatment." The scope filter itself does not change.
   Builder's call: a sentence removed for a number word that also mentions prognosis or
   treatment counts as out of scope too: it shows this line and is never sent for a rewrite.
2. **Number words (not built: Harry, 2026-12-25; see the plan, Task 6).** When claims are removed as `NUMBER_WORDS`, the model is asked once per
   question to rewrite those claims. Rewrites pass every existing check; those that fail stay
   removed. Claims removed for any other reason are never sent for a rewrite. At most one more
   paid call per question, and only when this happens.

Tested with scripted model replies only. A live re-check is a separate decision for Harry.

## Done when

The full suite and lint pass, no important finding is open, and Harry has seen each agent's
file and report and decided on the merge. We then drop any agent that did not earn its place.

## Left to the builder

Agent file wording, the rewrite request's wording, where a rewritten claim sits in the answer
(proposal: in its original place), and how the refusal line reaches both the browser and CLI.
