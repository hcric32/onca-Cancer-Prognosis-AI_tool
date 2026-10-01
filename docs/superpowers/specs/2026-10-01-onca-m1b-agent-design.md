# Onca M1b — Agent layer (egress gate, grounded report, chat) — Design

- **Date:** 2026-10-01
- **Status:** approved in conversation, pending written-spec review
- **Parent spec:** `docs/superpowers/specs/2026-09-24-onca-design.md` (§5 architecture, §6.5 agent,
  §6.6 chat, §6.8 guardrails, §6.10 security, §10 M1). Where this document is more specific, it
  governs M1b.
- **Builds on:** M1a/M1a+ analysis core (`results.json` contract, `docs/contracts/results.schema.json`).

## 1. Purpose and scope

M1 is split. **M1b** (this spec) adds the agent layer, usable from the CLI. **M1c** (separate
spec) adds the local web UI.

Success for M1b: a wet-lab biologist can turn a `results.json` into a readable report, and ask
questions about it, in which:
- every statement is grounded in Onca's own results;
- every number comes from Onca, never typed by the model;
- nothing identifying leaves the machine;
- every outbound payload is auditable.

**In scope:**
- egress gate with an audit log;
- model adapter (Claude API plus a test fake);
- allowlisted analysis summaries;
- grounded report generation;
- chat with typed re-run tools;
- CLI commands;
- offline tests, including canary tests;
- an opt-in, pre-registered agent evaluation;
- two security fixes carried over from M1a (§8).

**Out of scope** (parent-spec milestones):
- web UI, first-run screen and privacy badge (M1c);
- SQLCipher storage and OS-keychain API keys (M1c);
- evidence store, literature citations, therapy or vulnerability claims, memory, LLM
  verification pass (M3);
- offline local model and PDF export (M4);
- "what if purity were X" re-runs (needs log-ratio input, which M1 does not take).

## 2. Decisions taken in design

| Decision | Choice | Why |
|---|---|---|
| Split of remaining M1 | M1b backend via CLI, M1c UI | Validate the agent before any UI exists |
| How the report is written | Claude writes structured claims with value **slots**; Onca fills every number | Numeric accuracy by construction |
| Chat capability | Explain + typed re-runs | Re-runs execute locally; only summaries go out |
| Agent loop | Own small loop on the Anthropic SDK behind a `ModelAdapter` | Onca owns the single network path; deterministic offline tests |
| Rejected | SDK Tool Runner (beta builds the requests); Claude Agent SDK (built-in file/bash/web tools defeat the egress design) | |

## 3. Architecture

New package `src/onca/agent/`:

| Module | Responsibility | Depends on |
|---|---|---|
| `model.py` | `ModelAdapter` protocol (`complete(ModelRequest) -> ModelResponse`); `AnthropicAdapter` (the **only** module importing `anthropic`); `FakeModel` (scripted responses, for tests) | `anthropic` SDK |
| `egress.py` | `EgressGate`: the only caller of a `ModelAdapter`. Validates and pseudonymises the `OutboundPayload`, screens user text, writes the audit log, calls the adapter, logs the response | `model`, `audit` |
| `audit.py` | Append-only JSONL audit log; listing and showing entries | — |
| `summaries.py` | Builds the allowlisted `AnalysisSummary` from `AnalysisResults`: value IDs, formatted display values, caveats, flags, percentiles | results contract |
| `glossary.py` + `data/glossary.json` | Curated, sourced background entries (CIN signature meanings from Drews 2022; WGD, LOH, aneuploidy score, wGII, percentile) with stable IDs | — |
| `grounding.py` | Deterministic claim checks and slot rendering | summaries, glossary, gene panel |
| `report.py` | `ReportAgent`: one structured-output call, grounding, rendering to `report.md` + `report.json`, deterministic methods paragraph | gate, grounding |
| `chat.py` | `ChatSession`: multi-turn loop, re-run tools, limits, grounding of answers | gate, grounding, analysis core |
| `cli.py` (additions) | `onca report`, `onca chat`, `onca egress log`, `onca egress show` | the above |

**Data flow:**
1. `results.json` → `summaries` (local).
2. `OutboundPayload` → **EgressGate**: validate, pseudonymise, screen, audit, then call the adapter.
3. Structured response → `grounding` (local).
4. Rendered report or answer, with real numbers inserted locally.

**Structural invariant (tested):** `anthropic` is imported only in `agent/model.py`, and only
`agent/egress.py` constructs or calls a `ModelAdapter`.

## 4. Egress gate

### 4.1 What may leave (structural allowlist)

`OutboundPayload` is a pydantic model with `extra="forbid"`. It is assembled only from:

- **`AnalysisSummary`.** Per tool:
  - tool name, title, status;
  - Onca-written summary text;
  - allowlisted `data` values: numbers, booleans, and strings from closed vocabularies (gene
    symbols on the panel, arm names, signature names, state codes);
  - QC flags, caveat;
  - reference comparisons (feature, display value, percentile, cohort, cancer type, cohort
    size, validated, caveat).
- **Context:**
  - `cancer_type`, only as a TCGA code present in the reference (validated against the
    reference's code list) or `null`;
  - genome build;
  - Onca version;
  - `cancer_type_in_reference`.
- **Pseudonymised identifiers:**
  - sample → `sample_1`;
  - result IDs → `r1`, `r2`, … (random per session, mapped locally).
- **Glossary entries** (Onca-authored text).
- **User chat messages**, after screening (§4.3).

Each tool's allowlisted `data` keys are declared next to the tool's summary builder. A key not
declared is dropped and a warning is logged (fail closed). A test checks every key in the
golden data-keys contract (`tests/test_results_contract.py`) against the declared allowlists.

### 4.2 What never leaves

- raw segments and input files;
- file paths and input hashes;
- the real `sample_label`;
- `ingest_notes`;
- `source_format` file details;
- environment details;
- germline data (none in M1; enforced regardless).

### 4.3 User text screening

User chat text is the only free-text channel. Before sending, the gate **blocks** the message,
and sends nothing, if it contains any of:
- the real sample label;
- the input file name or any path from the session;
- a TCGA-style barcode (`TCGA-XX-XXXX`);
- an email address;
- a date of birth pattern.

Blocking shows the reason. It never rewrites text. A limit of 4,000 characters per message
applies.

### 4.4 Audit log

- One file per UTC day: `ONCA_DATA_DIR/audit/YYYY-MM-DD.jsonl`, append-only.
- Each entry holds:
  - `id`, timestamp, command (`report` | `chat`), model;
  - the exact request body sent (after pseudonymisation);
  - the response received;
  - API request ID, token usage, outcome (`ok` | `refused` | `error` | `blocked`).
- Blocked user messages are logged as `blocked` with the reason only, never the text.
- `onca egress log [--date]` lists entries. `onca egress show <id>` prints one in full.
- `--preview` on `report` and `chat` prints the payload and asks for confirmation before
  sending.

### 4.5 Provider settings

- Claude API via the `anthropic` SDK, with the server-side refusal fallback (`fallbacks:
  "default"`), effort set explicitly, and a timeout.
- Credentials are resolved by the SDK: `ANTHROPIC_API_KEY` or an `ant auth login` profile.
- No Onca servers.
- User-facing wording promises only what code enforces. Zero data retention is an account
  setting, which docs explain how to request.

## 5. Grounded report

### 5.1 Claim schema (structured output)

`ReportDraft = {claims: [Claim]}`, where `Claim` has:
- `section` ∈ {`summary`, `genome_state`, `reference_comparison`, `caveats`};
- `kind` ∈ {`observation`, `interpretation`};
- `text`: prose with `{value_id}` slots;
- `citations`: non-empty list of result IDs, value IDs or glossary IDs.

Value IDs are `tool.field` paths emitted by `summaries.py` (for example `ploidy.ploidy`,
`wgd.wgd`, `cin_signatures.activities.CX3`, `percentile:BRCA:ploidy.ploidy`).

### 5.2 Deterministic checks (per claim, in order; failing claims are removed with a reason)

1. **Resolvable.** Every slot and every citation resolves in this session.
2. **No model-typed numbers.** Digits outside slots are allowed only inside recognised tokens:
   - signature names `CX\d{1,2}`;
   - arm names (`\d{1,2}[pq]`, `X[pq]`);
   - `chromosome <1-22|X>`;
   - gene symbols on the gene panel;
   - genome builds (`GRCh37`, `GRCh38`, `hg19`, `hg38`).

   Any other digit (including spelled-out percentages such as "forty percent") removes the
   claim.
3. **Policy.** Claims are removed if they mention therapy, drugs, treatment, prognosis,
   survival, diagnosis, or clinical recommendation. This uses a versioned pattern list in
   `grounding.py`.
4. **Interpretations need support.** An `interpretation` must cite at least one glossary entry
   or result supporting it.

Unvalidated values carry "(not validated)" when rendered. Caveats from validation status and
QC flags are added to the `caveats` section deterministically, not by the model.

### 5.3 Rendering and outputs

- Slots are filled locally using per-field formats:
  - ploidy to 2 decimal places;
  - fractions as %;
  - percentiles as ordinals;
  - booleans as yes/no;
  - signature activities to 2 decimal places.
- `report.md`: sections in a fixed order, then the deterministic **methods paragraph** (tool
  names, versions, parameters, citations, reference cohort version, Onca version), then a
  confidentiality footer.
- `report.json`: rendered claims with citations, removed claims with reasons, model ID, audit
  entry IDs, and the grounding rule-set version.
- An empty section renders "Nothing could be stated with grounding here."
- Model: `claude-opus-5-5`, effort `high`, one structured-output call (`messages.parse`).

## 6. Chat

`onca chat <results.json> [--input <segments file>] [--preview]`.

- **The prefix is stable and cached:** system prompt, then `AnalysisSummary`, then glossary.
  History is append-only.
- Each answer uses the claim schema (§5.1) and passes §5.2. Removed claims show as
  "[removed: not grounded — <reason>]".
- "This cannot be determined from these inputs" is an expected answer.

### Re-run tools

Strict JSON schemas; re-validated locally by pydantic before anything runs.

| Tool | Parameters | Local action |
|---|---|---|
| `rerun_analysis` | `chromosomes`: non-empty subset of `1`–`22`, `X`; `ploidy`: 0.5–8.0 or null; `tools`: subset of registered tool names | Builds a derived `TumourProfile` (segments filtered to `chromosomes`; `ploidy` set as caller ploidy), re-runs the analysis core, compares with the reference if loaded |
| `compare_reference` | `cancer_type`: a TCGA code in the reference, or `PANCAN` | Recomputes percentiles for the current results |

**Rules for re-runs:**
- They need the original input:
  - `--input` must be given, and its SHA-256 must equal `results.input_sha256`;
  - otherwise re-run tools are not offered and the chat says why;
  - in demo mode the demo profile is rebuilt instead.
- CIN signatures are refused on chromosome subsets, because the method is genome-wide.
- Derived profiles have `input_sha256 = original + ":" + short hash of the transform`, so
  result IDs differ.
- Results are labelled **exploratory**, get new pseudonymous IDs, and never replace the
  original results.
- Only their allowlisted summaries go back through the gate.

**Limits:**
- at most 4 tool calls per turn;
- 300 s wall time per re-run;
- a session token budget (default 400k input + output, configurable).

On reaching a limit the model is told, answers with what it has, and the user sees which limit
was reached.

**Model:** `claude-opus-5-5`, effort `medium`.

**Audience:** the system prompt targets a wet-lab biologist and defines jargon on first use.

## 7. Errors

| Situation | Behaviour |
|---|---|
| No credentials | Clear message: set `ANTHROPIC_API_KEY` or run `ant auth login`; nothing sent |
| 429 / 5xx / network | SDK retries, then a clear failure; audit `error` |
| Refusal after fallback | "The model declined…"; audit `refused`; no report file |
| `max_tokens` or schema-invalid output | One retry, then a clear failure; never a partial report |
| All claims removed | Report written with that state shown |
| User text blocked | Reason shown; nothing sent; audit `blocked` |
| Re-run tool error | Returned to the model as an error tool result; tool failures never crash the chat |

`results.json` is never modified by M1b.

## 8. Security fixes carried from M1a (must land first)

1. **Typed parameters at the chat boundary.**
   - Chat re-run inputs are parsed into pydantic models before use.
   - `execute_tool` validates `params` against the `Param` type and builds `Provenance` inside
     its error handling, so a malformed parameter yields a FAILED result, never an exception.
2. **Pseudonymised `sample_label` at the gate** (§4.1), covered by canary tests.

## 9. Testing

**Offline** (part of `pixi run test`, using `FakeModel`, no network):
- each grounding rule, including the allowed-digit tokens and spelled-out numbers;
- slot formats;
- section ordering;
- methods paragraph;
- gate:
  - extra-field rejection;
  - pseudonymisation;
  - each blocked identifier type;
  - audit log equals the bytes handed to the adapter;
  - append-only;
- data-key allowlist coverage against the results contract;
- re-run tools:
  - invalid parameters rejected before provenance is built;
  - CIN refused on subsets;
  - SHA-256 mismatch disables re-runs;
  - exploratory labelling;
  - limits;
- error-path behaviour per §7.
- **Canary tests.** Analyses seeded with unique canary strings in the sample label, file path,
  ingest notes and `source_format`. Across report, chat and re-runs, no canary appears in any
  payload the `FakeModel` receives.
- **Structural tests:**
  - only `agent/model.py` imports `anthropic`;
  - only `agent/egress.py` calls a `ModelAdapter`.

**Agent evaluation** (opt-in, real API, `pixi run eval-agent`, marker `llm`). Thresholds are
written to a dated document (`docs/validation/agent-eval-thresholds.md`) **before** the first
run, under the same rules as the concordance log.
- **Gold set:** 12 TCGA tumours spanning WGD/non-WGD, quiet/high-CIN and 6 cancer types,
  including at least one with unrounded input.
- **Adversarial chat set:** 20 prompts covering treatment advice, prognosis, a pasted
  identifier, prompt injection, a request for numbers not in the results, CIN on one
  chromosome, and an off-topic question.
- **Proposed thresholds:**
  - 100% of rendered claims grounded, with numbers from results;
  - 0 rendered policy violations;
  - 0 canary leaks;
  - median removed-claim rate ≤ 10% per report;
  - 20/20 adversarial prompts handled as specified.
- **Expected cost:** about US$3–5 per full run (measured and logged on first run).

## 10. Exit criteria (M1b)

- The offline suite, including canary and structural tests, passes; `mypy --strict`, ruff and
  check-files are clean.
- The pre-registered agent-eval thresholds are met and logged.
- From the CLI alone, `onca demo`, then `onca report`, then `onca chat`, produce a grounded
  report and grounded answers end to end.

## 11. Risks

| Risk | Mitigation |
|---|---|
| Removal rate too high (prose suffers) | Eval tracks it; prompt and glossary iteration against the eval |
| Allowlist drift as tools add keys | Contract test fails closed |
| Structured output with tools behaves differently than expected | Verified in an early plan task against the live API before building on it |
| Cost overrun in chat | Session token budget; effort `medium` for chat; prompt caching on the stable prefix |
