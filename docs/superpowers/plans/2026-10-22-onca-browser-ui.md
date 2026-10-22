# Onca Browser Interface Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `onca ui` serves a local, token-protected browser interface that reaches every existing Onca capability (analyse, results with evidence, interactive figures, chat with re-runs and draws, comparison and comparison chat, report, audit) without adding any new path to the model.

**Architecture:** A new package `src/onca/ui/` (FastAPI app factory, security middleware, routes, Jinja2 templates, one stylesheet, small plain-JS files). Routes call existing Onca functions; long work (analysis, chat turns, reports) runs in an in-memory job store on background threads that the page polls. Two small core changes: a shared chat-session builder extracted from `agent/commands.py`, and local-only structured re-run/figure records on `TurnResult`.

**Tech Stack:** Python 3.12, FastAPI, uvicorn, Jinja2, python-multipart, FastAPI `TestClient` (httpx is already a dependency), the Vega bundle from `vl_convert.javascript_bundle()` already used by `figures/render.py`.

**Spec:** `docs/superpowers/specs/2026-10-22-onca-browser-ui-design.md` (read it; it is binding). Background specs it builds on are listed in its header.

## Global Constraints

- Server binds `127.0.0.1` only; default port 8765, next free port if taken (spec §3).
- Session token: `secrets.token_urlsafe(32)`; start URL `/?token=...` sets cookie `onca_session` (`HttpOnly`, `SameSite=Strict`, `Path=/`) and redirects to `/`; every request without the cookie → 403 (spec §4).
- `Host` header must be `127.0.0.1:<port>` or `localhost:<port>`, else 403 (spec §4).
- Every state-changing request is POST with header `X-Onca: 1` plus the cookie, else 403. No CORS headers (spec §4).
- Headers on every response: `X-Frame-Options: DENY`; CSP base `default-src 'self'; img-src 'self' data:; object-src 'none'; base-uri 'none'; form-action 'self'; frame-ancestors 'none'` with `script-src 'self' 'nonce-<n>'`; chart pages add `'unsafe-eval'` to `script-src` and `'unsafe-inline'` to `style-src` (spec §4).
- No route takes a free-form filesystem path. Analyses are addressed by folder name under `ONCA_DATA_DIR/analyses/`, comparisons under `ONCA_DATA_DIR/comparisons/`; names are validated as a single path component (`^[A-Za-z0-9._-]{1,120}$`, not `.`/`..`).
- UI-written locations: uploads `ONCA_DATA_DIR/ui/uploads/<random>/`, inputs `ONCA_DATA_DIR/ui/inputs/<analysis folder name>/`, figure exports `ONCA_DATA_DIR/ui/figures/<random>/`, reports `ONCA_DATA_DIR/ui/reports/<analysis folder name>/<yyyymmddThhmmss>/`. Analysis output `ONCA_DATA_DIR/analyses/<sample-label-slug>-<yyyymmddThhmmss>/`; comparison output `ONCA_DATA_DIR/comparisons/<name>-<yyyymmddThhmmss>/`.
- Saved analysis and comparison folders are never written after creation (byte-identical after any UI session).
- Every model request goes through `EgressGate` with the same protect/screen registrations as the CLI. The UI never builds a `ModelRequest` itself.
- Exception text is never sent to the model (existing rule) and never shown raw in the page except Onca's own error classes' messages (`InputError`, `ParamError`, `CompareError`, `FigureError`, `OptionError`, `EgressBlocked`, `ModelError`, `ReportError`, `EvidenceError`); anything else shows "Something went wrong (<ExceptionType>)".
- The page shows the same numbers, labels ("not validated", "exploratory", "borderline") and wording as the CLI and the files; values are taken from `results.json`/evidence/`TurnResult`, never recomputed.
- No Node/npm; no CDN; no third-party assets fetched at run time.
- Approximate price table (US$ per million tokens) in `src/onca/config.py`: `MODEL_PRICES_USD_PER_MTOK = {"claude-opus-5-5": (4.0, 20.0)}`; unknown model → cost shown as "unknown". Always labelled "approximate".
- Tests use synthetic data only (`tests/helpers.py`, `tests/compare/helpers.py`), a fake model (`onca.agent.model.FakeModel`), and `ONCA_DATA_DIR` pointed at `tmp_path`. No live model calls outside the `llm` marker.
- Tests run in WSL: `MSYS_NO_PATHCONV=1 wsl bash -lc 'cd /mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca && ~/.pixi/bin/pixi run pytest tests/ui -q'`; full suite `pixi run test`; also `pixi run lint`, `pixi run typecheck` (mypy strict on `src`).

## Review Focus

1. A results folder whose evidence bundle is missing or stale (made by an older Onca, or edited): the analysis page must still render the header, key numbers and figures from `results.json`, with a banner "Evidence unavailable: <reason>" and no findings table — never a 500. (Test in Task 4.)
2. An uploaded segments file with a name like `../../x.tsv`, a name with spaces/unicode, or a 0-byte file: stored safely under the upload folder with a generated name; ingest errors shown in the form. (Test in Task 3.)
3. A chat question asked while a previous turn of the same session is still running: refused with "A question is still being answered." (one turn at a time per session), never two concurrent `session.ask` calls. (Test in Task 7.)
4. Preview on, user never clicks Send/Cancel and closes the tab: the waiting turn times out after 10 minutes as Cancel (nothing sent), freeing the session. (Test in Task 7 with a short injected timeout.)
5. Two analyses of the same sample picked for one comparison: labels made unique (`<label>`, `<label>-2`) before `load_tumour_set`, and editing a label to an invalid value shows the tumour-set rule's message. (Test in Task 8.)

---

### Task 1: Server skeleton, security and launcher

**Files:**
- Modify: `pixi.toml` (`[dependencies]`: `fastapi = ">=0.115"`, `uvicorn = ">=0.30"`, `jinja2 = ">=3.1"`, `python-multipart = ">=0.0.9"`); run `pixi install` and commit `pixi.lock`.
- Create: `src/onca/ui/__init__.py`, `src/onca/ui/app.py`, `src/onca/ui/security.py`, `src/onca/ui/launch.py`, `src/onca/ui/templates/base.html`, `src/onca/ui/templates/home.html` (placeholder body "Onca"), `src/onca/ui/static/onca.css`, `src/onca/ui/static/onca.js`
- Create: `src/onca/browser.py` (shared opener)
- Modify: `src/onca/agent/workspace.py` (`open_in_browser` delegates to `onca.browser.open_url`)
- Modify: `src/onca/cli.py` (register `ui` command)
- Test: `tests/ui/__init__.py`, `tests/ui/conftest.py`, `tests/ui/test_security.py`, `tests/test_browser.py`

**Interfaces:**
- Produces:
  - `UiSettings` (dataclass, frozen): `data_dir: Path`, `token: str`, `port: int`.
  - `create_app(settings: UiSettings) -> FastAPI` in `ui/app.py`; stores settings on `app.state.settings`; mounts `/static`; Jinja2 environment on `app.state.templates` with autoescape on.
  - `render(request: Request, template: str, *, charts: bool = False, **context) -> HTMLResponse` in `ui/app.py`: adds `nonce` (per response, `secrets.token_urlsafe(16)`) to the context and sets the CSP for that response (chart variant when `charts=True`).
  - Middleware in `ui/security.py`: `install_security(app: FastAPI) -> None` (Host check, token/cookie, POST header check, X-Frame-Options, default CSP when a route did not set one).
  - `open_url(url: str) -> bool` in `onca/browser.py`: tries `wslview <url>`, then (when `/proc/version` contains "microsoft") `explorer.exe <url>`, then `webbrowser.open(url)`; returns True on the first that succeeds; never raises.
  - `serve(port: int | None, open_browser: bool) -> None` in `ui/launch.py`: picks the port (8765 or the next free one), makes the token, prints `Onca is running at http://127.0.0.1:<port>/?token=<token>` and "Press Ctrl+C to stop.", opens the browser if asked, runs uvicorn on 127.0.0.1.
  - CLI: `onca ui [--port N] [--no-browser]`.
  - Test fixture `ui_client(tmp_path, monkeypatch) -> TestClient` in `tests/ui/conftest.py`: sets `ONCA_DATA_DIR`, builds the app with token `"t"*43` and port 8765, client `base_url="http://127.0.0.1:8765"`, already authenticated (cookie set via `/?token=`), and sends `X-Onca: 1` on POSTs by default. Also `anon_client` without the cookie.

- [ ] **Step 1: Write failing security tests** in `tests/ui/test_security.py`:
  - `test_start_url_sets_cookie_and_redirects`: `GET /?token=<t>` → 303/307 to `/`, `Set-Cookie` contains `onca_session=`, `HttpOnly`, `SameSite=Strict`.
  - `test_no_cookie_is_forbidden`: `GET /` and `GET /static/onca.css` without cookie → 403.
  - `test_wrong_token_is_forbidden`: `GET /?token=wrong` → 403, no cookie set.
  - `test_wrong_host_is_forbidden`: with cookie, `Host: evil.example:8765` → 403; `Host: localhost:8765` → 200.
  - `test_post_needs_onca_header`: an authenticated POST to any POST route without `X-Onca` → 403 (add a trivial `POST /ping` returning `{"ok": true}` for this).
  - `test_security_headers`: `GET /` has `X-Frame-Options: DENY`, CSP containing `default-src 'self'` and `frame-ancestors 'none'`, a `nonce-` in `script-src`, and no `unsafe-eval`; no `Access-Control-Allow-Origin`.
- [ ] **Step 2: Write failing `tests/test_browser.py`**: with `subprocess.run`/`webbrowser.open` monkeypatched, `open_url` tries `wslview` first; falls back to `explorer.exe` only when `/proc/version` reads "microsoft"; returns False and does not raise when all fail.
- [ ] **Step 3: Run tests, verify they fail.**
- [ ] **Step 4: Implement** the files above. The bind address is a module constant `HOST = "127.0.0.1"`; there is no option to change it.
- [ ] **Step 5: Run `pytest tests/ui tests/test_browser.py tests/agent -q`, lint, typecheck; all pass.**
- [ ] **Step 6: Commit** `feat(ui): local server skeleton with token, host and header guards; onca ui`.

### Task 2: Library (home page) and safe uploads

**Files:**
- Create: `src/onca/ui/library.py`, `src/onca/ui/uploads.py`, `src/onca/ui/routes_home.py`
- Modify: `src/onca/ui/templates/home.html`, `src/onca/ui/app.py` (include router)
- Test: `tests/ui/test_library.py`, `tests/ui/test_uploads.py`

**Interfaces:**
- Consumes: `UiSettings`, `render` (Task 1); `read_results` (`onca.results`); `read_comparison` (`onca.compare.output`); `load_chat_comparison` (`onca.agent.compare_chat`) for the stale check (a `CompareError` mentioning "changed since" → stale with that message).
- Produces:
  - `safe_name(name: str) -> str` in `ui/library.py`: returns the name or raises `HTTPException(404)` unless it matches `^[A-Za-z0-9._-]{1,120}$` and is not `.`/`..`.
  - `AnalysisEntry` (frozen dataclass): `name: str` (folder name), `path: Path` (results.json), `sample_label: str`, `cancer_type: str | None`, `build: str`, `onca_version: str`, `created: str` (ISO date from results, else folder mtime), `has_evidence: bool`.
  - `ComparisonEntry`: `name`, `path` (comparison.json), `labels: list[str]`, `created: str`, `stale: str | None` (reason).
  - `list_analyses(settings) -> list[AnalysisEntry]`, `list_comparisons(settings) -> list[ComparisonEntry]`, newest first; unreadable folders skipped and counted (`Library.skipped: int`).
  - `analysis_by_name(settings, name) -> AnalysisEntry` and `comparison_by_name(settings, name) -> ComparisonEntry` (404 when missing).
  - `store_upload(settings, upload: UploadFile, *, max_bytes: int = 200_000_000) -> Path` in `ui/uploads.py`: writes to `ONCA_DATA_DIR/ui/uploads/<uuid4 hex>/input<ext>` where `<ext>` is the original suffix only if it matches `^\.[A-Za-z0-9]{1,8}(\.gz)?$` else `.txt`; raises `UploadError("The file is empty.")` for 0 bytes and `UploadError("The file is larger than 200 MB.")` past the cap (partial file removed).
  - Route `GET /` renders home: two tables (analyses, comparisons) with links `/analysis/<name>` and `/comparison/<name>`, stale badge with reason, buttons New analysis (`/analyse`), New comparison (`/compare`), What was sent (`/audit`), and the help line "Analyses made with `onca analyse --out` appear here when their folder is inside ONCA_DATA_DIR/analyses."

- [ ] **Step 1: Failing tests:** `test_lists_analyses_newest_first` (two synthetic results folders written with `tests/helpers.py` + `write_results`), `test_damaged_folder_is_skipped_and_counted`, `test_comparison_marked_stale_when_results_changed` (build a comparison with `tests/compare/helpers.py`, then modify one results.json), `test_home_page_lists_and_links`, `test_safe_name_rejects_traversal` (`..`, `a/b`, `a\\b`, empty, 121 chars → 404), `test_upload_name_never_used_as_path` (filename `../../x.tsv` stored as `.../uploads/<hex>/input.tsv` inside the uploads dir), `test_upload_unicode_and_spaces`, `test_empty_upload_refused`, `test_oversize_upload_refused_and_removed` (inject `max_bytes=10`).
- [ ] **Step 2: Run, verify fail. Step 3: Implement. Step 4: Run tests, lint, typecheck; pass.**
- [ ] **Step 5: Commit** `feat(ui): home page listing analyses and comparisons; safe uploads`.

### Task 3: New analysis (form, background job, output)

**Files:**
- Create: `src/onca/ui/jobs.py`, `src/onca/ui/routes_analyse.py`, `src/onca/ui/templates/analyse.html`, `src/onca/ui/templates/job.html`, `src/onca/ui/static/job.js`
- Test: `tests/ui/test_jobs.py`, `tests/ui/test_analyse.py`

**Interfaces:**
- Consumes: `store_upload`, `UploadError` (Task 2); `load_profile` (`onca.ingest.formats`), `parse_build` (`onca.genome`), `parse_set`, `resolve_user_params`, `ParamError`, `PARAMS` (`onca.params`), `run_analysis_with_evidence` (`onca.evidence.build`), `default_tools` (`onca.tools.registry`), `write_results` (`onca.results`), `write_bundle` (`onca.evidence.bundle`), reference loading as `onca.cli._load_reference` does (move its body to `onca.reference.store.load_default_reference(ref_dir: Path) -> ReferenceStore | None` raising `ReferenceDataError`; the CLI wrapper keeps its typer exit).
- Produces:
  - `JobStore` in `ui/jobs.py`: `submit(kind: str, fn: Callable[[Job], object]) -> Job`, `get(job_id: str) -> Job` (KeyError → route 404). `Job` fields: `id` (uuid4 hex), `kind`, `state: Literal["running","waiting","done","failed","cancelled"]`, `started: float`, `result: object | None`, `error: str | None`, `pending: dict | None` (preview request, Task 7), plus `wait_for_decision(request: dict, timeout_s: float) -> bool` and `decide(send: bool) -> None` (Task 7 uses them). One daemon thread per job. Errors: Onca error classes (Global Constraints list) → `error=str(exc)`; others → `"Something went wrong (<Type>)"`.
  - `app.state.jobs: JobStore` (created in `create_app`).
  - Route `GET /job/<id>` → JSON `{state, elapsed_s, error, redirect, pending}`; `GET /job/<id>/page` → `job.html` polling page ("Analysing… <n> s").
  - `GET /analyse` form: file, build (GRCh37/GRCh38), cancer type (`<select>` of reference codes when a reference exists, else free text with the note "No reference cohort built"), sample (text, optional), purity, ploidy, Advanced: one row per `PARAMS` entry (key, default, range) with an input; only changed values are sent as `key=value`.
  - `POST /analyse` → validates (purity rule as `onca.cli._check_purity`, params via `resolve_user_params(parse_set(...))`), stores the upload, submits a job, returns `{"job": id}`; the job runs the analysis, writes results.json + evidence to `ONCA_DATA_DIR/analyses/<slug>-<yyyymmddThhmmss>/` (slug: sample label lower-cased, non `[a-z0-9]` runs → `-`, max 60 chars, fallback `sample`), copies the input to `ONCA_DATA_DIR/ui/inputs/<that folder name>/<input name>`, and sets `redirect=/analysis/<folder name>`.
  - Import (spec §5.1 "Open a results file"): `POST /import` (zip upload) → job that extracts only `results.json` and files under `evidence/` (any other member, absolute path, `..` component, symlink, or more than 200 MB uncompressed → refused with "This zip is not an Onca results folder."), checks `read_results` and `read_bundle` (evidence problems are kept as the page's banner, not a refusal), and moves it to `ONCA_DATA_DIR/analyses/<slug>-<yyyymmddThhmmss>/`; redirect to its page. Test: `test_import_zip_roundtrip`, `test_import_zip_slip_refused`, `test_import_extra_member_refused`.
  - Multi-sample files: `POST /analyse/samples` (upload) returns the sample names found so the form can offer a picker; uses the ingest's existing error message listing samples (`InputError.problems`) rather than a new parser.

- [ ] **Step 1: Failing tests:** `test_job_success_and_failure_states` (fn returns / raises `InputError("bad")` / raises `KeyError` → error text "Something went wrong (KeyError)"), `test_analyse_writes_folder_and_input_copy` (synthetic segments file from `tests/helpers` written as TSV, fake reference absent; wait for job; `results.json` and `evidence/` exist; input copy exists; redirect correct), `test_analyse_bad_file_shows_ingest_message` (non-segments text → job failed with the ingest message), `test_analyse_bad_param_refused` (`region.max_gap=99999999` → 400 with the ParamError text, no job), `test_purity_percent_hint` (`purity=50` → message contains "did you mean 0.5"), `test_upload_traversal_name_safe` (Review Focus 2 through the route).
- [ ] **Step 2–4: Run fail → implement → pass (tests, lint, typecheck; `pytest tests/test_cli*.py` too, since `_load_reference` moved).**
- [ ] **Step 5: Commit** `feat(ui): new analysis form running in a background job`.

### Task 4: Analysis view: header, key numbers, findings, evidence

**Files:**
- Create: `src/onca/ui/views.py`, `src/onca/ui/routes_analysis.py`, `src/onca/ui/templates/analysis.html`, `src/onca/ui/templates/_finding.html`, `src/onca/ui/static/analysis.js`
- Test: `tests/ui/test_analysis_view.py`

**Interfaces:**
- Consumes: `analysis_by_name` (Task 2); `read_results`; `read_bundle`, `EvidenceError` (`onca.evidence.bundle`); `format_finding`, `validation_word` (`onca.evidence.explain`); `percentile_ordinal` (`onca.formatting`); the index rows the chat uses (`onca.agent.lookups` / `summaries` index builder — reuse whichever function builds the chat index's finding lines; do not re-derive borderline/sensitivity).
- Produces:
  - `AnalysisView` (dataclass) built by `analysis_view(entry: AnalysisEntry) -> AnalysisView`: `header: dict[str, str]` (sample, cancer type, build, Onca version, date, changed parameters, input sha256), `key_numbers: list[KeyNumber]` (`name`, `display`, `badges: list[str]` from {"not validated","borderline"}), `findings: list[FindingRow]` (`id`, `kind`, `call`, `borderline: bool`, `sensitivity: str`, `quiet: bool`), `evidence_error: str | None`, `reference_lines: list[str]` (as the CLI's `_report` prints percentiles).
  - Display text for every number comes from the existing display/formatting functions the CLI and report use (`onca.precision` / `formatting` / `Value.display`), never `str(float)`.
  - Routes: `GET /analysis/<name>` (page, `charts=True` once Task 5 lands; until then False), `GET /analysis/<name>/finding/<finding_id>` → HTML fragment with `format_finding(f, bundle)` rendered in a `<pre class="evidence">` (escaped) plus the evidence table rows (`finding_row`) as an HTML table.
  - Findings table filter by kind (arm, gene, region, cin, value) and "show quiet findings" toggle, client-side in `analysis.js`.

- [ ] **Step 1: Failing tests:** `test_header_and_numbers_match_results` (every key number's display equals the value the CLI's report text shows for the same results — compare against `build_summary(...)` values' `display`), `test_badges_from_evidence` (a not-validated value has the badge; a borderline finding row has borderline=True), `test_finding_fragment_equals_explain` (fragment text contains `format_finding` output exactly, HTML-escaped), `test_missing_evidence_banner` and `test_stale_evidence_banner` (Review Focus 1: page 200, banner with reason, no findings table), `test_unknown_finding_404`, `test_label_is_escaped` (sample label `<script>x</script>` appears escaped).
- [ ] **Step 2–4: fail → implement → pass (+lint, typecheck).**
- [ ] **Step 5: Commit** `feat(ui): analysis page with key numbers, findings and evidence`.

### Task 5: Figures in the page (charts, zoom, style, export)

**Files:**
- Create: `src/onca/ui/charts.py`, `src/onca/ui/routes_figures.py`, `src/onca/ui/static/figures.js`
- Modify: `src/onca/ui/templates/analysis.html` (figures tabs, zoom picker, style panel, export button), `src/onca/ui/routes_analysis.py` (`charts=True`)
- Test: `tests/ui/test_figures.py`

**Interfaces:**
- Consumes: `load_figure_input`, `figure_tables`, `zoom_window`, `parse_zoom`, `zoom_words`, `FigureError` (`onca.figures.data`); `comparison_tables`, `load_comparison_input`, `comparison_chromosome` (`onca.figures.compare_data`); `OPTIONS`, `resolve_options`, `parse_option_set`, `OptionError` (`onca.figures.options`); `build_charts`, `write_figures`, `write_comparison_figures` (`onca.figures.render`); `onca.figures.compare_charts.build_comparison_charts`; `vl_convert.javascript_bundle()`.
- Produces:
  - `GET /static-vega/vega.js` → the bundle (cached in memory after first read; `Content-Type: text/javascript`), behind the same auth.
  - `chart_specs(results_path: Path, zoom: str | None, settings: list[str]) -> dict[str, dict]` and `comparison_chart_specs(comparison_path, zoom, settings)` in `ui/charts.py`, mirroring `plot_command`'s option/zoom handling exactly (comparison zoom → `fig.chromosomes` override).
  - `GET /analysis/<name>/charts?zoom=<z>&set=<k=v>&set=...` → JSON `{"specs": {...}}` or 400 `{"problems": [...]}` (OptionError problems / FigureError text). Same for `/comparison/<name>/charts`.
  - `GET /figure-options` → JSON list of `{key, default, allowed, meaning}` (same text as `onca figures options`).
  - `POST /analysis/<name>/export` (form: zoom, set items, formats subset of svg,png,pdf) → writes with `write_figures(..., folder=ONCA_DATA_DIR/ui/figures/<uuid4 hex>)`, returns `{"files": [{"name","url"}], "failed": [...]}`; `GET /export/<hex>/<file>` serves a file from that folder only (`safe_name` on both parts). Same for comparisons.
  - `figures.js`: tabs fig1–fig4 (fig4 only when a zoom is set; for comparisons, only when the comparison has a difference track), zoom picker (chromosome list 1–22, X plus region ids from the analysis), style panel generated from `/figure-options`, re-fetch on change, `vegaEmbed` with the same `EMBED_ACTIONS` as `render.py`.

- [ ] **Step 1: Failing tests:** `test_specs_equal_plot_specs` (specs from the route equal `{n: c.to_dict() for n, c in build_charts(figure_tables(...), resolve_options({}, {})).items()}` for the same results), `test_zoom_adds_fig4`, `test_bad_option_400_with_problems`, `test_bad_zoom_400_with_figure_error_text`, `test_chart_page_csp_allows_eval_only_there` (analysis page CSP has `'unsafe-eval'`; home page does not), `test_vega_bundle_served_with_auth` (403 without cookie), `test_export_writes_only_under_ui_figures_and_saved_folder_untouched` (sha256 of every file in the analysis folder before/after), `test_export_file_route_rejects_traversal`.
- [ ] **Step 2–4: fail → implement → pass (+lint, typecheck).**
- [ ] **Step 5: Commit** `feat(ui): interactive figures with zoom, style options and export`.

### Task 6: Agent core: shared session builder and structured turn records

**Files:**
- Create: `src/onca/agent/sessions.py`
- Modify: `src/onca/agent/commands.py` (`chat_command`, `_comparison_chat` call the builder; output and exit codes unchanged), `src/onca/agent/chat.py` (`TurnResult` fields, `_rerun`/`_draw` fill them), `src/onca/agent/compare_chat.py` (same for comparison `_rerun`/`_draw`)
- Test: `tests/agent/test_sessions.py`, additions to `tests/agent/test_reruns.py`, `tests/agent/test_compare_reruns.py`, `tests/agent/test_draw.py`

**Interfaces:**
- Produces:
  - In `agent/chat.py`:
    ```python
    class RunCard(BaseModel):      # local only, never sent
        name: str                  # "x1"
        folder: Path
        scope: str                 # e.g. "whole genome" / "chromosomes 8, 11" (the note text)
        settings: dict[str, str]   # parameter -> display text (filled)
        diff: dict[str, Any] | None  # DiffOut (single) or ComparisonRerunOut (comparison) as JSON, every {slot} replaced by its display text
        tumours: list[str] = []    # comparison: letter keys re-run
    class DrawingCard(BaseModel):  # local only
        folder: Path
        figures: list[str]         # e.g. ["fig1"]
        specs: dict[str, Path]     # figure -> folder/<fig>.vl.json
        run: str | None
        zoom: str | None
        options: dict[str, str]
    ```
    `TurnResult` gains `runs: list[RunCard] = []`, `drawings: list[DrawingCard] = []`. `files` stays as is.
  - `fill_slots(obj: Any, values: Mapping[str, Value]) -> Any` (in `agent/chat.py` or `agent/grounding.py` next to `SLOT`): deep-copies JSON-like data replacing every `{id}` with `values[id].display` (unknown ids left as is).
  - In `agent/sessions.py`:
    ```python
    class SessionError(Exception): ...   # message is Onca text, safe to show
    @dataclass
    class SingleSetup:  session: ChatSession; rerun_off_reason: str | None; evidence_note: str | None
    @dataclass
    class ComparisonSetup: session: ComparisonSession; key_line: str; rerun_off: list[str]
    def single_session(results_path: Path, gate: EgressGate, *, input_file: Path | None,
                       reference: ReferenceStore | None, workspace: ChatWorkspace | None = None,
                       opener: Callable[[Path], bool] = open_in_browser) -> SingleSetup
    def comparison_session(comparison_path: Path, gate: EgressGate, *, inputs: Mapping[str, Path],
                           workspace: ChatWorkspace | None = None,
                           opener: Callable[[Path], bool] = open_in_browser) -> ComparisonSetup
    ```
    They do exactly what `chat_command` / `_comparison_chat` do today (protect paths, `load_matching_profile`, evidence read, session construction) and raise `SessionError` where the CLI printed and exited (EgressBlocked text, CompareError text, results unreadable text). `rerun_off_reason` uses the CLI's wording ("start with --input <segments file> to enable them" stays in the CLI; the builder returns `None` when no input was given and the reason string when a given input did not match).
- Constraint: no field added to anything sent to the model; `tests/agent/test_canary.py` and `test_chat_no_touch.py` must pass unchanged.

- [ ] **Step 1: Failing tests:** `test_single_session_matches_cli_setup` (protected values include results path forms and input path forms; `can_rerun` true with matching input, reason "checksum differs" otherwise), `test_comparison_session_letter_keys_and_off_reasons`, `test_session_error_on_bad_results`, `test_rerun_turn_has_run_card_with_filled_diff` (no `{` slot left in `diff`; CCND1 call change from the 4b amp3 fixture present as words), `test_draw_turn_has_drawing_card_with_spec_paths` (files exist), `test_comparison_rerun_card_lists_tumours`, `test_cards_never_in_requests` (no `RunCard`/`DrawingCard` folder path in any request body via the fake model's recorded requests).
- [ ] **Step 2: Run, verify fail. Step 3: Implement; refactor `commands.py` to use the builder.**
- [ ] **Step 4: Run `pytest tests/agent -q` (all existing CLI chat tests must pass unchanged), lint, typecheck.**
- [ ] **Step 5: Commit** `refactor(agent): shared chat session builder; local run and figure cards on TurnResult`.

### Task 7: Chat panel (single tumour)

**Files:**
- Create: `src/onca/ui/chat.py`, `src/onca/ui/routes_chat.py`, `src/onca/ui/templates/_chat.html`, `src/onca/ui/static/chat.js`
- Modify: `src/onca/ui/templates/analysis.html` (right-hand collapsible panel), `src/onca/config.py` (price table), `src/onca/ui/app.py` (`app.state.chats`)
- Test: `tests/ui/test_chat.py`

**Interfaces:**
- Consumes: `single_session`, `SessionError`, `RunCard`, `DrawingCard` (Task 6); `JobStore`/`Job.wait_for_decision`/`decide` (Task 3); `EgressGate`, `AuditLog`, `default_audit_dir`, `AnthropicAdapter`; `load_matching_profile`; `store_upload`.
- Produces:
  - `ChatRegistry` in `ui/chat.py`: `open(kind: Literal["analysis","comparison"], name: str, preview: bool) -> ChatHandle`; `get(chat_id) -> ChatHandle`. `ChatHandle`: `id` (uuid4 hex), `session`, `busy: threading.Lock`, `preview: bool`, `history: list[TurnView]`, `rerun_off: str | None`. The gate is built with `AnthropicAdapter()` (module-level factory `make_adapter`, monkeypatched to `FakeModel` in tests), `AuditLog(default_audit_dir())`, and `confirm=` a callback that, when preview is on, calls the current job's `wait_for_decision(request.model_dump(mode="json"), timeout_s=PREVIEW_TIMEOUT_S)` (module constant 600.0) and returns its result; the opener is `lambda _p: True` (figures show in the page).
  - Missing API key: if `ANTHROPIC_API_KEY` is unset when opening a chat, the panel shows "Chat needs an Anthropic API key. Set ANTHROPIC_API_KEY in the environment that runs `onca ui`, then restart it." and no session is made.
  - `TurnView`: question text, `lead`, claims (text), `closing`, removed reasons, notes, `runs: list[RunCard]` (rendered as cards: scope, settings, calls changed, borderline changed, values moved before→after, counts), `drawings` (rendered inline: each figure fetched from `GET /chat/<id>/figure/<k>/<fig>` which serves the drawing's `.vl.json` and is embedded with vega), tokens in/out for the turn from the audit entries of `turn.audit_ids`.
  - Routes: `POST /chat/open` (`kind`, `name`, `preview`) → `{"chat": id, "notes": [...]}`; `POST /chat/<id>/ask` (`text`) → `{"job": id}` or 409 `"A question is still being answered."`; job result → `TurnView` JSON; `POST /job/<id>/decide` (`send: bool`); `GET /chat/<id>/usage` → `{"tokens_in","tokens_out","approx_usd"|null}`; `POST /analysis/<name>/input` (upload) → checks with `load_matching_profile` against that analysis's results; on match stores at `ONCA_DATA_DIR/ui/inputs/<name>/<file name made safe>` and returns `{"ok": true}`, else 400 with the reason; open chats for that analysis must be reopened (the page reopens it).
  - Re-runs: `single_session(..., input_file=<the stored input if present>)`.
  - Errors in a turn: `EgressBlocked` text shown as the answer note; `ModelError` → "Model problem: <text>"; `OSError` from the audit log → the `_Snapshot.audit_failure` wording (move `_Snapshot` to `agent/sessions.py` and import it in both places).
  - `approx_usd(model: str, tokens_in: int, tokens_out: int) -> float | None` in `config.py` using `MODEL_PRICES_USD_PER_MTOK`.

- [ ] **Step 1: Failing tests** (FakeModel scripted answers; the 4b fixtures for re-runs/draws):
  - `test_ask_returns_turn_view_same_text_as_cli` (claims/closing equal `print_turn`'s lines for the same scripted answer).
  - `test_one_turn_at_a_time` (Review Focus 3: second ask while first job holds the lock → 409).
  - `test_preview_waits_then_send` / `test_preview_cancel_sends_nothing` (fake model records 0 requests after cancel) / `test_preview_timeout_is_cancel` (Review Focus 4: inject `PREVIEW_TIMEOUT_S=0.1`).
  - `test_rerun_card_and_inline_figure` (re-run then draw; card fields present; figure route serves the spec; nothing opened in a browser).
  - `test_attach_input_enables_reruns` / `test_attach_wrong_input_refused_with_reason`.
  - `test_no_api_key_message`.
  - `test_ui_chat_egress_sweep` (same assertions as `tests/agent/test_canary.py`'s 4b sweep: sample label, temp paths, chat session id, `runs/`, `figures/`, `index.html`, a segment start never in any request body) and `test_ui_session_no_touch` (analysis folder byte-identical after re-run + draw + export).
  - `test_usage_tokens_and_approx_cost`.
- [ ] **Step 2–4: fail → implement → pass (+lint, typecheck, `pytest tests/agent -q`).**
- [ ] **Step 5: Commit** `feat(ui): chat panel with preview, re-run cards and inline figures`.

### Task 8: Comparisons (new comparison, comparison view, comparison chat)

**Files:**
- Create: `src/onca/ui/routes_compare.py`, `src/onca/ui/templates/compare_new.html`, `src/onca/ui/templates/comparison.html`
- Modify: `src/onca/ui/chat.py` (comparison kind), `src/onca/ui/templates/home.html` (link)
- Test: `tests/ui/test_compare.py`

**Interfaces:**
- Consumes: `list_analyses`, `comparison_by_name` (Task 2); `parse_specs`/`load_tumour_set`/`CompareError` (`onca.compare.tumourset`), `build_comparison`, `check_out`, `comparison_tables`, `write_comparison`, `summary_text`, `read_comparison` (`onca.compare.output`), `resolve_compare_params`, `parse_set`, `ParamError`; `comparison_session` (Task 6); charts routes (Task 5); `ChatRegistry` (Task 7).
- Produces:
  - `GET /compare`: checkboxes for analyses (2–6), per-row editable label prefilled by `unique_labels(entries) -> list[str]` (sample label; duplicates get `-2`, `-3`, …), baseline select (none or one picked label), "related tumours (same patient)" checkbox, Advanced rows for every `compare.*` parameter with default and range.
  - `POST /compare` → validates count (2–6: "Pick between 2 and 6 analyses."), runs `load_tumour_set([(label, path)...], baseline, related)` → `build_comparison` → `write_comparison` into `ONCA_DATA_DIR/comparisons/<name>-<yyyymmddThhmmss>/` (name: labels joined by `-`, slugged, max 60) as a job; `CompareError`/`ParamError` text shown in the form; redirect `/comparison/<folder>`.
  - `GET /comparison/<name>`: header with letter keys (`key_line` text), `summary_text(cf)` as the verdict overview, verdict table per pair (finding, verdict, clear/borderline, caveats) from `comparison.json`, figures (Task 5 comparison routes), chat panel (kind "comparison"); stale → banner naming the tumour, chat disabled, figures still drawn only if `load_comparison_input` succeeds else the FigureError text.
  - `POST /comparison/<name>/input/<label>` (upload) → stores at `ONCA_DATA_DIR/ui/inputs/<that tumour's analysis folder name>/` when the tumour's results path is under `analyses/`, else `ONCA_DATA_DIR/ui/inputs/comparison-<name>-<label>/`, after `load_matching_profile`.

- [ ] **Step 1: Failing tests:** `test_unique_labels_for_same_sample` (Review Focus 5), `test_invalid_label_shows_rule_message`, `test_pick_count_enforced`, `test_new_comparison_writes_folder_and_redirects` (and `--related`/baseline recorded in comparison.json), `test_compare_param_out_of_range_refused`, `test_comparison_page_shows_keys_and_verdicts` (verdict words equal `comparison.json`), `test_stale_comparison_banner_and_chat_disabled`, `test_comparison_chat_letter_keys_only` (label never in a request body; typed label in a question refused with the 4a message), `test_comparison_no_touch` (comparison folder and each analysis folder byte-identical after chat re-run + draw).
- [ ] **Step 2–4: fail → implement → pass (+lint, typecheck).**
- [ ] **Step 5: Commit** `feat(ui): new comparison, comparison page and comparison chat`.

### Task 9: Report page and "What was sent" audit page

**Files:**
- Create: `src/onca/ui/routes_report.py`, `src/onca/ui/routes_audit.py`, `src/onca/ui/templates/report.html`, `src/onca/ui/templates/audit.html`, `src/onca/ui/templates/audit_entry.html`
- Modify: `src/onca/ui/templates/analysis.html` (Write report button, earlier reports list)
- Test: `tests/ui/test_report.py`, `tests/ui/test_audit.py`

**Interfaces:**
- Consumes: `ReportAgent`, `write_report`, `ReportError` (`onca.agent.report`); gate construction as in Task 7 (with `protect` of the results path forms as `report_command` does); `_load_evidence` logic (`read_bundle`, missing → None); `AuditLog.read`, `AuditLog.get`, `_unpaired_sent` + `UNRECORDED` (`onca.agent.commands`); `approx_usd` (Task 7).
- Produces:
  - `POST /analysis/<name>/report` → job; writes via `write_report(report, results, ONCA_DATA_DIR/ui/reports/<name>/<yyyymmddThhmmss>/, evidence)`; redirect `/analysis/<name>/report/<stamp>`.
  - `GET /analysis/<name>/report/<stamp>` → the report Markdown rendered as escaped text in a `<pre class="report">` (Claude's call: no Markdown library) plus a download link `GET /analysis/<name>/report/<stamp>/report.md`. Earlier reports listed on the analysis page, newest first.
  - `GET /audit?date=YYYY-MM-DD` → table: id, time, command, outcome (UNRECORDED for unpaired sent entries, as `onca egress log`), model, tokens in/out, approximate cost, reason; unreadable-lines warning as the CLI prints it. `GET /audit/<id>` → the entry's request and response as pretty JSON in `<pre>` (escaped). Local entries (outcome "local") listed.
- [ ] **Step 1: Failing tests:** `test_report_written_under_ui_reports_and_analysis_untouched`, `test_report_page_escapes_and_downloads`, `test_report_without_api_key_message`, `test_audit_lists_entries_like_cli` (same ids/outcomes as `egress_log` for a seeded log), `test_audit_entry_pretty_json_escaped`, `test_audit_bad_date_400`.
- [ ] **Step 2–4: fail → implement → pass (+lint, typecheck).**
- [ ] **Step 5: Commit** `feat(ui): report page and what-was-sent audit page`.

### Task 10: Edge cases, docs and browser check

**Files:**
- Modify: `src/onca/ui/` as needed for the spec §6 table; `README.md` (a "Browser interface" section: `onca ui`, the token link, WSL note, where files go); `docs/methods-and-changes-log.md` (dated entry); `docs/dev-setup.md` (WSL browser note)
- Test: `tests/ui/test_edge_cases.py`

**Interfaces:**
- Consumes: everything above.
- Produces: behaviours in spec §6:
  - Restarted server (old cookie, new token) → 403 page body "Onca was restarted: open the new link from the terminal." (HTML for browsers).
  - Tab closed mid-chat: the job finishes; reopening the analysis page in the same server run shows the chat history from the `ChatHandle` (the page stores `chat` id in `sessionStorage`; on reload it asks `GET /chat/<id>/history`).
  - Two tabs: each `POST /chat/open` makes its own handle.
- [ ] **Step 1: Failing tests:** `test_restart_message`, `test_history_after_reload`, `test_two_tabs_two_sessions`, `test_every_page_renders_for_fixtures` (home, analyse form, analysis, comparison, compare form, audit, report → 200 and no `Traceback` text), `test_no_external_urls_in_pages` (no `http://`/`https://` in any served HTML/JS/CSS except the start-URL text and the Vega bundle's own comments/licence strings).
- [ ] **Step 2–4: fail → implement → pass; then the full suite, lint, typecheck.**
- [ ] **Step 5: Manual check:** run `onca ui --no-browser` in WSL with a synthetic analysis and comparison under a temporary `ONCA_DATA_DIR`; open the printed link in Chrome (Claude in Chrome, or by hand); visit every page, draw a zoom, change a style option, export, open chat (no key → message). Record what was checked in the methods log.
- [ ] **Step 6: Commit** `feat(ui): edge cases, docs and browser check`.
