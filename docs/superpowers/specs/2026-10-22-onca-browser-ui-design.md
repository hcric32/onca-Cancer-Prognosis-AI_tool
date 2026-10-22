# Onca M1c sub-project 5 — Browser interface — Design

Status: draft of sensible defaults, 2026-10-22; revised after a builder check the same day (calls marked "Claude's call"). Harry asked for defaults first and adjustments after ("lets do some sensible defaults and then we can work on adjusting it"), so every decision below is Claude's call unless marked as Harry's. Builds on: the overall design (`2026-09-24-onca-design.md` §5), M1b agent (`2026-10-01-onca-m1b-agent-design.md`), evidence layer (`2026-10-07-...`), figures (`2026-10-09-...`), comparison (`2026-10-14-onca-comparison-design.md`) and wider chat (`2026-10-14-onca-wider-chat-design.md`). Every safety rule of those specs holds unchanged; this spec adds a new way to reach the same features, not new analysis or new egress.

## 1. Purpose

Onca's primary user is a wet-lab cancer biologist with limited bioinformatics skill (design §4). Today everything is a terminal command: `onca analyse`, `onca plot`, `onca compare`, `onca explain`, `onca chat`, `onca report`. Harry's feedback (2026-10-07) asked for graphs, comparison, depth and "the data behind each statement". All of that now exists, but only behind commands and file paths. The browser interface puts it in one place: open Onca, pick or add a tumour, look at the figures and calls, click a call to see why, ask chat, compare tumours.

Success: a biologist who has never used a terminal can, from one `onca ui` command someone else typed for them, analyse a segments file, read the result with its evidence, ask chat questions and get re-runs and figures in the page, and compare tumours — without opening a file path.

## 2. Goals, non-goals, anti-goals

Goals:
1. Every existing capability reachable from the page: analyse, view results, evidence for each call, figures (interactive), chat (with lookups, re-runs and draw), comparison and comparison chat, report.
2. The page shows the same numbers, labels ("not validated", "exploratory", "borderline") and wording as the terminal and the files. No second source of truth.
3. Local and private: the server listens on 127.0.0.1 only; nothing the browser does creates a new path to the model.

Non-goals (this sub-project):
- Accounts, multiple users, hosting, remote access, mobile layouts (design §3).
- The new report structure Harry wants (2026-10-07). The page shows the current report; restructuring is a separate piece of work.
- New analysis methods, new parameters, new figures. Figure 5 to 8 stay future work.
- The encrypted SQLite store of design §5.1. The UI reads and writes the existing files under `ONCA_DATA_DIR`.
- Editing a saved analysis. Saved `results.json`, evidence and comparison folders stay byte-identical (wider chat §6 rule).

Anti-goals (failure even if it works):
- The page shows a number, call or label that differs from `results.json` / the evidence bundle / the CLI.
- Anything typed in the page reaches the model without passing `EgressGate` and its screens, or the page sends something the CLI would not.
- Another program or website on the machine can drive the server (start runs, spend API money, read results).
- It needs a separate JavaScript toolchain (Node, npm) to install or run.

## 3. How it is made (Claude's calls)

- **Server:** FastAPI + uvicorn, bound to `127.0.0.1`, as design §5.1 chose. New dependencies: `fastapi`, `uvicorn`, `jinja2`, `python-multipart` (uploads). Test client: FastAPI `TestClient`.
- **Front end: server-rendered HTML (Jinja2) with a small amount of plain JavaScript, no build step.** This departs from design §5.1 (React + TypeScript with Vite). Reason: no Node toolchain to install or maintain, the pages are mostly read-only views, and the figures already render with vega-embed. React can come later if the interface outgrows this.
- **Charts:** the existing Vega-Lite specs (`figN.vl.json` / `onca.figures` chart builders) rendered in the page with the vega/vega-lite/vega-embed bundle Onca already ships for offline HTML (`figures/render.py`), served by the local server. No CDN, works offline; the "open in Vega editor" action stays disabled as in the figures spec §8.
- **Styling:** one hand-written stylesheet, Onca's figure theme colours, system fonts, no CSS framework.
- **Code layout:** a new package `src/onca/ui/` (app factory, routes, templates, static files). Routes call the existing Python functions (`run_analysis_with_evidence`, results readers, evidence loaders, `onca.figures` builders, `ChatSession` / `ComparisonSession`, `ReportAgent`, compare functions). No analysis logic in the UI package.
- **Small changes outside `ui/` that are allowed (Claude's call, after the builder check):**
  - Extract the session set-up in `agent/commands.py` (`chat_command`, `_comparison_chat`: loading, protect/screen registration, re-run enabling, workspace) into a shared builder that returns a session or a typed error instead of printing and exiting; the CLI then calls it. CLI behaviour unchanged.
  - Add structured, local-only fields to `TurnResult` (and the comparison equivalent): the re-runs made in the turn (run name, folder, the diff as built for the model, with values filled locally) and the figures drawn (folder, chart names, spec files). They are never part of any request; the existing `files` lines stay for the CLI. Egress tests must still pass unchanged.
  - Nothing else in the core changes. In particular no progress hook in the analysis (§5.2).
- **Entry point:** `onca ui [--port N] [--no-browser]`. Default port 8765 (next free port if taken). Opens the default browser at the start URL unless `--no-browser`.
- **Supported setup (Claude's call):** Onca runs in WSL2 (pixi is `linux-64` only) and the user's browser runs on Windows, reaching the server through WSL2's localhost forwarding; plain Linux also works. Opening the browser tries, in order: `wslview`, `explorer.exe <url>` (when running under WSL), then Python's `webbrowser`. Whatever happens, the start URL is printed in the terminal. The same opener replaces `agent/workspace.open_in_browser`'s internals so chat figures from the CLI also open under WSL.

## 4. Security of the local server

A local server can be reached by other programs on the machine and, through the user's own browser, by any website (cross-site requests, DNS rebinding). Defaults:

- Bind to `127.0.0.1` only; never `0.0.0.0`.
- A random session token (32 bytes, `secrets.token_urlsafe`) is created at start. The start URL carries it once (`/?token=...`); the server sets it as an `HttpOnly`, `SameSite=Strict` cookie and redirects to a clean URL. Every request without the cookie gets 403. The token is printed in the terminal only as part of the start URL.
- The `Host` header must be `127.0.0.1:<port>` or `localhost:<port>`; anything else gets 403 (DNS-rebinding guard).
- Every state-changing request is POST and must carry a header (`X-Onca: 1`) set by the page's own JavaScript, plus the cookie; cross-site forms cannot set it.
- No CORS headers. Responses carry `X-Frame-Options: DENY` and a Content-Security-Policy. Base policy: `default-src 'self'; img-src 'self' data:; object-src 'none'; base-uri 'none'; form-action 'self'; frame-ancestors 'none'`, inline scripts only with a per-response nonce. Pages that show charts add `'unsafe-eval'` to `script-src` and `'unsafe-inline'` to `style-src`, because the shipped Vega bundle compiles chart expressions with `Function` and vega-embed injects a style element (Claude's call: accept this on chart pages rather than ship a second, CSP-safe Vega build; the page loads no third-party content, so eval only ever runs Onca's own specs). Chart pages render charts from the Vega-Lite specs in the page itself; Onca's standalone figure HTML files are never put in iframes.
- Uploaded files go to `ONCA_DATA_DIR/ui/uploads/<random>/` with the original name never used as a path component. The UI only reads files under `ONCA_DATA_DIR` (analyses it lists) or files the user uploads; no route takes a free-form filesystem path.

## 5. Pages

### 5.1 Home
- A list of analyses found under `ONCA_DATA_DIR/analyses/` (each a folder with `results.json`) and comparisons under `ONCA_DATA_DIR/comparisons/`: sample label (shown locally), cancer type, date, Onca version, and whether it is stale (results or evidence changed since a comparison was made, as `onca plot` checks).
- Buttons: **New analysis**, **New comparison**, **Open a results file** (upload an existing `results.json` with its evidence folder as a zip, or pick from the list), **What was sent** (audit page, §5.6).
- Analyses created by `onca analyse --out <dir>` elsewhere are not listed unless placed under `ONCA_DATA_DIR/analyses/`; the help text says so. (Claude's call: no free-form path entry, §4.)

### 5.2 New analysis
- A form with the same inputs as `onca analyse`: segments file (upload), build (GRCh37/GRCh38), cancer type (a list of the reference cohort codes), optional sample (for multi-sample files; the page lists the samples found), optional purity and ploidy, optional parameter changes (`--set`; a collapsed "Advanced" section listing `onca params show` with ranges).
- Submitting starts the analysis in a background thread; the page polls a status endpoint and shows "Analysing…" with elapsed time (Claude's call: no per-tool progress, since that needs a hook in the analysis core; no timeout, matching `onca analyse`). On failure the page shows Onca's own error message.
- Output goes to `ONCA_DATA_DIR/analyses/<sample-label-slug>-<yyyymmddThhmmss>/` exactly as `onca analyse --out` would write it (results.json + evidence). The uploaded segments file is copied to `ONCA_DATA_DIR/ui/inputs/<analysis folder name>/` so re-runs work later (§5.4). Then the page opens the analysis view.

### 5.3 Analysis view (the main page)
Layout, top to bottom on the left (about two thirds of the width), chat on the right (one third, collapsible):
1. **Header:** sample label, cancer type, build, Onca version, analysis date, parameters changed from default (if any), and the input checksum.
2. **Key numbers:** ploidy, purity, WGD call, fraction genome altered, wGII, LOH fraction, aneuploidy score, top CIN signatures — each with its precision as in the report and its "not validated" / "borderline" badge from the evidence bundle.
3. **Figures:** fig1 to fig4 as interactive charts in tabs. A chromosome or region picker sets the zoom of fig4. A "Style" panel exposes the figure options (`onca figures options`) with their ranges; changing one redraws in the page. An **Export** button writes SVG/PNG/PDF via the existing render code into a new folder under `ONCA_DATA_DIR/ui/figures/` and offers the files as downloads.
4. **Findings:** a table of every finding in the index (id, call/state, borderline, sensitivity holds/changes/not checked), filterable by kind (arm, gene, region, CIN, genome-wide value). Quiet findings collapsed by default.
5. **Evidence panel:** clicking a finding opens the same content as `onca explain <finding>`: the rule and its source, measured value, cutoff, margin, borderline, sensitivity checks, and segment rows behind it. Raw segments are shown here (they are local; nothing here goes to the model).

### 5.4 Chat panel
- The same `ChatSession` as `onca chat RESULTS.json`, one session per open analysis page, created on the first question. All requests go through `EgressGate` with the same protect/screen setup as the CLI command (`commands.chat_command`); the UI calls a shared session builder rather than duplicating it.
- Re-runs are enabled when the analysis's input file is in `ONCA_DATA_DIR/ui/inputs/<analysis folder name>/` and matches the recorded input checksum (the CLI's `--input` check). Analyses made by the CLI or opened from a zip have no stored input: the page shows an **Attach input file** upload (per tumour on a comparison) that stores the file there after the checksum check, or refuses with the CLI's message. Without it, chat says re-runs are off and why.
- Each question runs as a background job; the page polls it (re-runs can take minutes). Answers render as the CLI prints them: claims with filled values, the closing "not validated" line, local notes, refusals. Re-runs and drawn figures come from the structured `TurnResult` fields (§3): a re-run shows as a card with its diff; drawn figures render inline from their specs and also stay in the chat workspace folder.
- **Preview** (off by default): when on, the job pauses before every model request in the turn (the gate's `confirm` callback), the page shows the outbound request and Send / Cancel, and the job continues or stops. Cancel stops the turn with nothing more sent, as the CLI's preview does.
- Token use for the session shown in small text under the chat, with an approximate cost in US$ from one price table in config labelled "approximate" (Claude's call; the eval already keeps such prices).

### 5.5 Comparison
- **New comparison:** pick 2 to 6 analyses from the list, optionally choose a baseline (directional mode), tick "related tumours (same patient)" (`--related`), and an Advanced section for comparison parameters (`--set compare.*` with ranges); then run the existing `onca compare` code; output under `ONCA_DATA_DIR/comparisons/<name>-<timestamp>/`. Each tumour's label is prefilled from its sample label, made unique with a suffix when two collide, editable, and validated with the existing label rule (`compare/tumourset.py`).
- **Comparison view:** header (tumours with their letter keys A, B, ...), the verdict table (shared / only in / different / not comparable, clear/borderline, caveats), comparison figures fig1 to fig4, and the comparison chat panel (`ComparisonSession`, with the letter-key rules and label screening of 4a). Re-runs per tumour are enabled where each tumour's input is available.

### 5.6 What was sent (audit)
A read-only page listing audit log entries (time, command, outcome, tokens, approximate cost) with each request body viewable as formatted JSON. Lets the user check that no label, path or raw segment left the machine. Local entries (outcome "local") listed too.

### 5.7 Report
On the analysis view, a **Write report** button runs `ReportAgent` (one model call, as `onca report`) as a background job and shows the rendered report on its own page with a download of the Markdown. Structure unchanged (§2 non-goal). Claude's call: the UI writes `report.md` / `report.json` to `ONCA_DATA_DIR/ui/reports/<analysis folder name>/<timestamp>/`, never into the analysis folder, so saved analyses stay byte-identical; the page lists earlier reports from there.

## 6. Errors and edge cases

| Situation | Behaviour |
|---|---|
| No API key | Analysis, figures, evidence and comparison work; chat and report show "Chat needs an Anthropic API key" with how to set it. |
| Upload is not a recognised segments file | Onca's ingest error message, form kept. |
| Analysis or chat request in progress and the tab is closed | The analysis finishes and is saved; a chat turn finishes and its answer shows when the page is reopened in the same server run. |
| Two analysis tabs | Each has its own chat session. |
| Stale comparison | Banner naming the tumour, chat disabled for it (as CLI refuses). |
| Server restarted | Old token invalid; the page says "Onca was restarted: open the new link from the terminal". |
| Egress blocked | The gate's own message shown in the chat, nothing sent. |

## 7. Testing

- Route tests with FastAPI `TestClient`: every page renders for the synthetic fixtures (`tests/helpers.py`, `tests/compare/helpers.py`); numbers on the page equal those in `results.json`/evidence.
- Security tests: request without token cookie → 403; wrong `Host` → 403; POST without `X-Onca` → 403; CSP and frame headers present; upload names cannot escape the upload folder.
- Egress: the UI chat path reuses the CLI tests' fake model; the existing egress sweep (labels, paths, session id, segment coordinates never in a request body) runs through the UI routes too.
- No-touch: a UI session with re-runs and draws leaves saved analysis and comparison folders byte-identical.
- Manual browser check (Claude in Chrome or by hand) of each page once, recorded in the methods log.
- No live model calls in the normal suite (`llm` marker as today).

## 8. Left to the builder

Exact route names, template structure, how the background job is tracked (in-memory dict is fine for one user), page copy beyond the labels above, and spacing/visual details within the stylesheet.
