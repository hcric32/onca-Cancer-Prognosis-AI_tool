# Onca's agents

Four Claude Code agents help build and check Onca. Each is a text file in `.claude/agents/`:
settings at the top, instructions underneath. The main agent is the ordinary Claude Code chat.
They run on the Claude plan, not on the API balance that Onca's own chat uses.

```
Harry: approves designs, merges and pushes, paid runs, and changes to methods or labels
└─ Main agent: plans, hands out jobs, decides on findings, commits
   ├─ BUILD   onca-fixer            one small change, with a test first
   ├─ CHECK   onca-tester           runs tests and lint, reports, fixes nothing
   └─ ADVISE  onca-code-reviewer    looks for bugs the tests miss
              onca-science-adviser  checks claims, wording and scope
```

## When to use which

| Agent | Use it for | Can change files? |
|---|---|---|
| Fixer | one clearly described change to named files | yes; told never to commit |
| Tester | after any change | has a shell, so it is told not to; check `git status` after |
| Code reviewer | a finished change, not every small edit | only its own report, in a scratch folder |
| Science adviser | changes to wording a user reads, or to methods | only its own report, in a scratch folder |

For a very small change, the main agent and the tests are enough.

## How a job runs

1. Harry approves what is to be built.
2. The fixer gets the problem, the exact result wanted, what not to change, which files it may
   touch, and the tests to write first. It cannot see the chat, so the hand-off must be complete.
3. The main agent checks which files changed and saves the diff.
4. The tester and the advisers check it at the same time. Advisers get the request and the diff,
   not the fixer's own account.
5. The main agent accepts or rejects each finding, with a reason. After two rounds of fixes,
   anything unresolved goes to Harry.

An agent's message is never approval for anything.

## Shared notes and asking for help

`docs/agent-notes.md` holds short current facts with their sources. Agents read it first and
suggest corrections; only the main agent edits it. Any agent can ask, in its report, for another
agent and give the question.

## Running checks

`scripts/agent_check.sh` runs tests and lint with a fake API key and a dead address, so no paid
call is possible. Run it inside WSL2: `tests <paths>`, `lint` or `full`.

## Good to know

- Claude Code has needed a restart before it could use a new agent file.
- Do not name a guide `agents.md`: Windows ignores capitals, so Claude Code can take it for an
  AGENTS.md instruction file and load it into agents.
- Try a new agent on faults you planted before trusting it, including faults that no test
  catches and something odd but harmless.

## How they did (2026-12-25)

| Agent | Trial | Result |
|---|---|---|
| Tester | one changed word in the chat code | found it; changed nothing |
| Code reviewer | two bugs that passed every test, one harmless oddity | found both; rated the oddity minor; also found a test that could not fail |
| Science adviser | a help page with three planted faults | found all three, and one mistake made by accident |
| Fixer | the chat refusal fix, a real job | right first time; also read other tasks' output files, now forbidden in its instructions |

These were single trials, so they show the agents can work, not how often they do.

The last check of the whole branch was the most useful. The tester found that `agent_check.sh full`
failed because of the order it ran files in, and the reviewer found that a pytest option could make
it report PASSED without running a test. Both were the main agent's mistakes, and both are fixed.
