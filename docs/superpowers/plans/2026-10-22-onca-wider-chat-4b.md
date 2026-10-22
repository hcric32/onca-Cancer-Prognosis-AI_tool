# Onca wider chat 4b (figures and flexible re-runs) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** From chat, re-run the analysis with any registered parameter changed (single tumour or comparison) and see what changed, and draw any Onca figure (original or re-run) into a session folder opened in the browser, without ever touching saved files.

**Architecture:** A per-session workspace under `ONCA_DATA_DIR/chat/<session>/` holds re-run folders (`runs/x<n>/`, written as `onca analyse` writes them: `results.json` + `evidence/`, plus `cmp/comparison.json` for a comparison re-run) and figure folders (`figures/<n>/`). `rerun_analysis` gains `settings` and `tumour`, writes a run folder, and returns a capped diff against the original built from the two evidence bundles. `evidence`/`chromosome` gain `run`. A new `draw` tool calls the existing figure code with a target folder and a figure subset, opens the page, and sends back only a typed note. Every new tool result is a closed pydantic model; every number in it is a value slot.

**Tech Stack:** Python 3.12, pydantic v2, typer, Altair/vl-convert (existing figures), pytest. Tests run in WSL: `~/.pixi/bin/pixi run test` from `/mnt/c/Users/Harry/OneDrive/Desktop/ideas/onca`.

**Spec:** `docs/superpowers/specs/2026-10-14-onca-wider-chat-design.md` (§6, §7, §9-§12 are 4b; §14 amendments still hold). 4a plan for conventions: `docs/superpowers/plans/2026-10-14-onca-wider-chat-4a.md`.

## Global Constraints

- Saved files are never written: an original `results.json`, its `evidence/`, a comparison folder (`comparison.json`, `tables/`, `figures/`) stay byte-identical after any chat session (spec §6, §11).
- All chat output files go under `ONCA_DATA_DIR/chat/<session>/` (`runs/x<n>/`, `figures/<n>/`); `<session>` is `uuid4().hex[:12]`; nothing is created until the first re-run or draw.
- Re-run settings: any key in `onca.params.PARAMS`, each within its declared range; unknown names or out-of-range values are refused with the valid range (or the nearest names) stated and nothing runs (spec §6).
- Re-run timeout stays `RERUN_TIMEOUT_S = 300.0`; a failure or timeout returns the reason and leaves no run folder (spec §6, §10).
- Re-run results are exploratory; their value IDs start `x<n>:` (spec §6, M1b).
- `draw` figures: single tumour `fig1`-`fig4` (`fig4` = zoom, needs `zoom`); comparison `fig1`-`fig4` (`fig4` = difference track, only when the comparison has one). `zoom` is `chr<N>`/`<N>` or `region:<id>`; `region:` is refused for a comparison (spec §7).
- `style` items are figure options from `onca.figures.options.OPTIONS`, each within range; a non-option is refused with the nearest options listed (spec §7).
- Figures are written with exports `("svg",)` only, plus `index.html`; the HTML is opened in the default browser; the path is printed locally whether or not the browser opened (spec §7, §10).
- Only typed notes go back to the model: no paths, no session id, no images, no exception text, no `FigureError` text other than kind `zoom` (spec §7, §9).
- Figure files and run folders are listed by path in the local audit log only, as entries with outcome `"local"` (spec §9).
- The agent package imports `onca.figures` only inside the draw functions (keeps chat start-up free of vl-convert).
- Tool calls per turn stay at `MAX_TOOL_CALLS_PER_TURN = 6`; session token budget unchanged.
- No new analysis method; no evolution/relatedness wording (4a grounding unchanged).
- Commit messages end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

## Review Focus

1. Settings that are each in range but conflict (`arm.neutral_fraction` ≥ `arm.altered_fraction`) → refused with the reason, no run folder (test in Task 2).
2. A re-run whose settings equal the original values → diff with no changes and an explicit "no change" note, not an empty-looking result (test in Task 3).
3. A figure problem whose message holds a path (stale comparison, damaged evidence) → the model gets "could not be drawn (<kind>)", the user sees the full message locally (test in Task 5).
4. `ONCA_DATA_DIR` not writable → the re-run returns "could not be saved (PermissionError)", session still usable, original untouched (test in Task 2).
5. Two draws in one session → two separate folders (`figures/1`, `figures/2`); the first is never replaced (test in Task 5).

---

### Task 1: Session workspace, local audit entries, test isolation

**Files:**
- Create: `src/onca/agent/workspace.py`
- Modify: `src/onca/agent/audit.py` (`Outcome`), `src/onca/agent/egress.py` (`record_local`), `src/onca/agent/commands.py` (`egress_log` shows local entries unchanged by format)
- Create: `tests/agent/conftest.py`
- Test: `tests/agent/test_workspace.py`

**Interfaces:**
- Produces:
  - `class ChatWorkspace` with `__init__(self, base: Path | None = None, session_id: str | None = None)`; `base` defaults to `onca.config.data_dir()`; attributes `session_id: str`, `root: Path` (= `base / "chat" / session_id`); methods `run_dir(name: str) -> Path` (= `root / "runs" / name`, not created), `next_figure_dir() -> Path` (= `root / "figures" / str(k)` with k = 1, 2, ... the first number not yet on disk; creates `root/figures` only).
  - `open_in_browser(path: Path) -> bool` — `webbrowser.open(path.resolve().as_uri())`, returns False on any exception.
  - `Outcome` gains `"local"`.
  - `EgressGate.record_local(command: Command, text: str) -> None` — `self._audit.record(command, "none", "local", reason=text)`.

- [ ] **Step 1: Write the failing tests**

```python
def test_workspace_paths_are_lazy(tmp_path):
    ws = ChatWorkspace(tmp_path, "abc123def456")
    assert ws.root == tmp_path / "chat" / "abc123def456"
    assert ws.run_dir("x1") == ws.root / "runs" / "x1"
    assert not (tmp_path / "chat").exists()

def test_default_session_id_is_12_hex(tmp_path):
    ws = ChatWorkspace(tmp_path)
    assert re.fullmatch(r"[0-9a-f]{12}", ws.session_id)

def test_figure_dirs_never_reuse_a_number(tmp_path):
    ws = ChatWorkspace(tmp_path, "s")
    first = ws.next_figure_dir(); first.mkdir()
    assert first.name == "1" and ws.next_figure_dir().name == "2"

def test_local_entry_is_audited_and_listed(tmp_path, monkeypatch):
    monkeypatch.setenv("ONCA_DATA_DIR", str(tmp_path))
    log = AuditLog(tmp_path / "audit")
    EgressGate(FakeModel([]), log).record_local("chat", "figure written: /x/index.html")
    [e] = log.entries()
    assert e.outcome == "local" and e.model == "none" and "index.html" in e.reason
    out = CliRunner().invoke(app, ["egress", "log"])  # uses default_audit_dir() = tmp/audit
    assert "local" in out.output
```

- [ ] **Step 2: Run to verify they fail** — `~/.pixi/bin/pixi run pytest tests/agent/test_workspace.py -v` → FAIL (no module `onca.agent.workspace`).

- [ ] **Step 3: Implement** `workspace.py`, the `Outcome` literal and `record_local`. Then add `tests/agent/conftest.py` with an autouse fixture setting `ONCA_DATA_DIR` to `tmp_path / "onca-data"` for every agent test, so re-runs in existing tests never write to the real home folder.

- [ ] **Step 4: Run** `~/.pixi/bin/pixi run pytest tests/agent -q` → all pass (existing agent tests unchanged).

- [ ] **Step 5: Commit** — `feat: chat session workspace and local audit entries`

---

### Task 2: Re-runs with settings, saved to a run folder (single tumour)

**Files:**
- Create: `src/onca/agent/reruns.py`
- Modify: `src/onca/agent/chat.py` (`RerunArgs`, `rerun_tool_spec`, `ChatSession.__init__`, `_run_with_timeout`, `_rerun`, `TurnResult`)
- Modify: `src/onca/agent/commands.py` (`print_turn`, `chat_command` passes `results_path`)
- Test: `tests/agent/test_reruns.py`, update `tests/agent/test_chat.py::test_rerun_keeps_original_parameters` and `::test_rerun_timeout_is_reported`

**Interfaces:**
- Consumes: `ChatWorkspace` (Task 1); `onca.params.PARAMS`, `resolve_user_params`, `ParamError`; `onca.evidence.build.run_analysis_with_evidence`; `onca.results.write_results`; `onca.evidence.bundle.write_bundle`; `onca.atomic.write_directory`; `onca.evidence.model.param_text`.
- Produces:
  - `class SettingItem(BaseModel)`: `parameter: str`, `value: float` (`extra="forbid"`).
  - `RerunArgs`: `chromosomes: list[str] | None = None` (None = whole genome; same validator when given), `ploidy`, `tools` as now, `settings: list[SettingItem] | None = None`, `tumour: str | None = None`.
  - `settings_params(items: list[SettingItem], base: Mapping[str, Mapping[str, Param]]) -> dict[str, dict[str, Param]]` in `reruns.py`: `base` (the original's params) overlaid with the settings; raises `ToolInputError` listing every problem. Unknown name → `"<name> is not an analysis parameter. Nearest: <up to 3 by difflib>."`; range and ordering problems → the text `resolve_user_params` produces (it states the range). Validation runs on the merged values, so the `_ORDERED` rule sees original + settings together.
  - `@dataclass(frozen=True) class RunRecord`: `name: str` ("x1"), `folder: Path`, `tumours: dict[str | None, Path]` (tumour key, `None` for a single tumour → that run's `results.json`), `comparison: Path | None = None`.
  - `save_run(folder: Path, results: AnalysisResults, bundle: EvidenceBundle) -> Path` — `write_directory(folder, fill)` where `fill` writes `results.json` then `write_bundle(bundle, tmp, tmp / "results.json")`; returns `folder / "results.json"`.
  - `ChatSession.__init__` new keyword args: `results_path: Path | None = None`, `workspace: ChatWorkspace | None = None` (default `ChatWorkspace()`), `opener: Callable[[Path], bool] = open_in_browser`; attribute `self.runs: dict[str, RunRecord]`. It calls `gate.protect(workspace.session_id, str(workspace.root))`.
  - `TurnResult.files: list[str] = []` — local lines, printed by `print_turn` after notes as `f"{line}"` (e.g. `Re-run x1 saved in <folder>`).
  - `_run_with_timeout(profile, tools, reference, params) -> tuple[AnalysisResults, EvidenceBundle]` calling `run_analysis_with_evidence(..., sensitivity=True)`.

- [ ] **Step 1: Write the failing tests** (in `tests/agent/test_reruns.py`; add a helper `amp6_session(tmp_path, responses, *, bundle=True, opener=lambda p: True)` there that builds a profile from `tests.compare.helpers.base_specs()` with the chr11 amplification segment set to total 6.0 (major 4.0, minor 2.0), runs `run_analysis_with_evidence(profile, default_tools(FakeBackend()))`, writes it with `write_results`/`write_bundle` under `tmp_path / "CANARY-RR-1"`, and returns a `ChatSession(results, gate, profile=profile, bundle=bundle, results_path=..., workspace=ChatWorkspace(tmp_path / "data", "sess"), opener=opener)` plus the `FakeModel`; with `bundle=False` it passes `bundle=None`)

```python
def rerun(**kw):
    base = {"chromosomes": None, "ploidy": None, "tools": None, "settings": None, "tumour": None}
    return ToolCall(id="r", name="rerun_analysis", input={**base, **kw})

def test_setting_change_runs_and_saves_a_run_folder(tmp_path):
    s, fake = amp6_session(tmp_path, [tool_response([rerun(settings=[
        {"parameter": "gene.amp_ploidy_factor", "value": 3.5}])]), text_response(answer_json())])
    turn = s.ask("What if amplification needed 3.5 times ploidy?")
    run = s.runs["x1"]
    saved = read_results(run.tumours[None])
    assert saved.tool_results["gene_cn"].provenance.params == {"gene.amp_ploidy_factor": 3.5}
    assert (run.folder / "evidence" / "findings.json").exists()
    assert any(line.startswith("Re-run x1 saved in ") for line in turn.files)
    sent = json.loads(fake.requests[1].messages[-1]["content"][0]["content"])
    assert sent["run"] == "x1" and sent["exploratory"] is True
    assert sent["settings"] == {"gene.amp_ploidy_factor": "{x1:setting.gene.amp_ploidy_factor}"}

def test_unknown_setting_is_refused_with_nearest_names(tmp_path):
    s, fake = amp6_session(tmp_path, [tool_response([rerun(settings=[
        {"parameter": "gene.amp_factor", "value": 3}])]), text_response(answer_json())])
    s.ask("go")
    result = fake.requests[1].messages[-1]["content"][0]
    assert result["is_error"] and "gene.amp_ploidy_factor" in result["content"]
    assert s.runs == {} and not (tmp_path / "data" / "chat").exists()

def test_out_of_range_setting_states_the_range(tmp_path):
    # gene.amp_ploidy_factor range 1.25 to 5
    ... value 9 -> is_error and "between 1.25 and 5" in content; no run

def test_conflicting_settings_are_refused(tmp_path):   # Review Focus 1
    ... settings arm.neutral_fraction=0.5 and arm.altered_fraction=0.5
    -> is_error and "must be below" in content; no run folder

def test_unwritable_data_dir_reports_and_keeps_session(tmp_path, monkeypatch):  # Review Focus 4
    monkeypatch.setattr(reruns_mod, "write_directory", raise_permission_error)
    ... -> is_error and "could not be saved (PermissionError)" in content; s.runs == {}
    ... a following ask() still works

def test_run_folder_is_audited_locally(tmp_path):
    ... after a re-run, AuditLog(tmp_path / "audit") has one entry with outcome "local"
    ... whose reason contains str(run.folder); no "sent" request contains str(run.folder)
```

Update `test_rerun_keeps_original_parameters` to spy on `chat_mod.run_analysis_with_evidence` (it now returns `(results, bundle)`; assert on `out[0]`); `test_rerun_timeout_is_reported` keeps its assertions.

- [ ] **Step 2: Run to verify they fail** — `~/.pixi/bin/pixi run pytest tests/agent/test_reruns.py -v` → FAIL.

- [ ] **Step 3: Implement.** In `_rerun`: chromosomes `None` → all of `CHROMOSOMES`; params = `settings_params(args.settings or [], params_from_results(self.results))`; run with timeout; then `save_run(self.workspace.run_dir(name), ...)` where `name = f"x{self._reruns + 1}"` — an `OSError` here becomes `ChatToolError(f"The re-run could not be saved ({type(exc).__name__}).")` and `self._reruns` is not advanced. On success: `gate.protect_results`, record `RunRecord`, `gate.record_local("chat", f"re-run {name} saved: {folder}")`, add `f"Re-run {name} saved in {folder}"` to the turn's files. The tool result JSON gains `"run": name`, `"ref"` (a new result ref `run-<name>` with `RefStatus(validated=False, exploratory=True, name=f"Re-run {name}")`) and `"settings"`: each setting as a slot `x<n>:setting.<key>` whose display is `param_text(key, value)` (descriptive, exploratory). Pass `turn files` through `_run_call` the same way `notes` are passed. `RerunArgs.tumour` must be `None` in a single-tumour chat (else `ToolInputError("This chat has one tumour; leave tumour empty.")`). Update `rerun_tool_spec` so `chromosomes`, `settings` (array of `{parameter: string, value: number}` or null) and `tumour` (null here) are in `required`, and its description names `onca params show` keys and says the result lists what changed.

- [ ] **Step 4: Run** `~/.pixi/bin/pixi run pytest tests/agent -q` → PASS.

- [ ] **Step 5: Commit** — `feat: chat re-runs take any analysis parameter and save a run folder`

---

### Task 3: Diff against the original

**Files:**
- Modify: `src/onca/agent/reruns.py`, `src/onca/agent/chat.py` (`_rerun` adds `"diff"`)
- Test: `tests/agent/test_reruns.py`

**Interfaces:**
- Consumes: `Finding` (`onca.evidence.model`); `Lookups._put` for slots (Task 2's session `self.lookups`).
- Produces:
  - `DIFF_CAP = 40` (entries per list).
  - `@dataclass(frozen=True) class FindingChange`: `finding: str`, `before: str | None`, `after: str | None`.
  - `@dataclass(frozen=True) class MovedValue`: `finding: str`, `title: str`, `before: str`, `after: str`, `validated_before: bool`.
  - `@dataclass(frozen=True) class FindingDiff`: `calls: list[FindingChange]`, `borderline: list[FindingChange]` (before/after as `"yes"`/`"no"`/`None`), `moved: list[MovedValue]`, `only_in_original: list[str]`, `only_in_rerun: list[str]`, `not_rerun: int`.
  - `diff_findings(before: Sequence[Finding], after: Sequence[Finding], *, subset: bool) -> FindingDiff` — order follows `before`, then new ids in `after` order. A finding in both: call differs → `calls`; borderline differs → `borderline`; numeric (non-bool) `value` with a different `display` → `moved`. In `before` only: listed in `only_in_original`, or, when `subset` is True, only counted in `not_rerun`. Withheld/failed findings compare by `status` in place of `call` when `call` is None.
  - Outbound (closed models, `extra="forbid"`): `ChangeOut(finding: str, before: str | None, after: str | None)`, `MovedOut(finding: str, before: str, after: str)` (both are `{slot}` strings), `DiffOut(calls_changed: list[ChangeOut], borderline_changed: list[ChangeOut], values_moved: list[MovedOut], only_in_original: list[str], only_in_rerun: list[str], not_rerun: int, more: int, note: str | None)`.
  - `diff_out(diff: FindingDiff, lookups: Lookups, prefix: str, name: str) -> DiffOut` — caps each list at `DIFF_CAP` and counts the rest in `more`; slots `f"{prefix}diff.{finding}.before"` (not exploratory, `validated=validated_before`) and `...after` (exploratory, not validated), local names `f"{name}: {title} (before)"` / `(after re-run)`. `note` = `"No call, borderline flag or value changed."` when every list is empty and `more == 0`.
  - The single-tumour re-run result gains `"diff"`: `diff_out(...)` with `prefix=f"{name}:"`, or `null` plus the note `"No diff: the original analysis has no evidence to compare with."` when `self.bundle` is None.

- [ ] **Step 1: Write the failing tests**

```python
def test_planted_amplification_changes_with_amp_factor(tmp_path):   # spec §11
    s, fake = amp6_session(tmp_path, [tool_response([rerun(settings=[
        {"parameter": "gene.amp_ploidy_factor", "value": 3.5}])]), text_response(answer_json())])
    s.ask("go")
    diff = json.loads(fake.requests[1].messages[-1]["content"][0]["content"])["diff"]
    assert {"finding": "gene:CCND1", "before": "amplification", "after": "gain"} in diff["calls_changed"]
    assert any(f.startswith("region:amplification-11-") for f in diff["only_in_original"])

def test_diff_values_are_slots_filled_locally(tmp_path):
    ... ploidy=3.0 re-run: values_moved has an entry for "ploidy" whose before/after are
    ... "{x1:diff.ploidy.before}" / "{x1:diff.ploidy.after}"; s.values[...after].exploratory is True

def test_same_settings_say_nothing_changed(tmp_path):   # Review Focus 2
    ... settings gene.amp_ploidy_factor=2.0 (the default) -> every list empty, more == 0,
    ... note == "No call, borderline flag or value changed."

def test_subset_rerun_counts_missing_findings(tmp_path):
    ... chromosomes ["11"] -> only_in_original == [] and not_rerun > 0

def test_diff_is_capped():
    before = [finding(f"gene:G{i}", call="neutral") for i in range(50)]
    after = [finding(f"gene:G{i}", call="gain") for i in range(50)]
    out = diff_out(diff_findings(before, after, subset=False), Lookups(Pseudonyms()), "x1:", "x1")
    assert len(out.calls_changed) == DIFF_CAP and out.more == 10

def test_no_original_evidence_gives_null_diff(tmp_path):
    ... amp6_session(..., bundle=False) -> diff is None and the note says so
```

- [ ] **Step 2: Run to verify they fail.**
- [ ] **Step 3: Implement** `diff_findings`, `diff_out` and wire into `_rerun`.
- [ ] **Step 4: Run** `~/.pixi/bin/pixi run pytest tests/agent -q` → PASS.
- [ ] **Step 5: Commit** — `feat: chat re-runs list what changed against the original`

---

### Task 4: Lookups on a re-run (`run=`)

**Files:**
- Modify: `src/onca/agent/chat.py` (`LookupArgs.run`, `evidence_tool_spec`, `chromosome_tool_spec`, `_lookup`), `src/onca/agent/lookups.py` (`exploratory` marking), `src/onca/agent/compare_chat.py` (`_evidence_lookup` honours `run`)
- Test: `tests/agent/test_reruns.py`

**Interfaces:**
- Consumes: `RunRecord` (Task 2); `onca.evidence.bundle.read_bundle`.
- Produces:
  - `LookupArgs.run: str | None = None`.
  - `evidence_tool_spec(tumours: list[str] | None, runs: list[str])` and `chromosome_tool_spec(tumours, runs)` gain `"run": {"anyOf": [{"type": "string", "enum": runs}, {"type": "null"}]}` when `runs` is non-empty, else `{"type": "null"}`; `run` is in `required`.
  - `Lookups.evidence(..., exploratory: bool = False)` and `Lookups.chromosome(..., exploratory: bool = False)`: when True, every value and ref the call added is marked `exploratory=True` (post-process the new keys, as `ComparisonSession._evidence_lookup` does for names).
  - `ChatSession._run_bundle(run: str, tumour: str | None) -> EvidenceBundle` — reads `read_bundle(path.parent / "evidence", path)` for `self.runs[run].tumours[tumour]`; unknown run → `ToolInputError(f"No such run {run!r}. Runs so far: {', '.join(self.runs) or 'none'}.")`; a tumour not re-run in that run → `ToolInputError(f"Tumour {tumour} was not re-run in {run}.")`.
  - Local value names for run lookups are prefixed `f"{run}: "`.
  - The evidence and chromosome tools are offered when `self.bundle is not None or self.runs`.

- [ ] **Step 1: Write the failing tests**

```python
def test_evidence_on_a_run_explains_the_new_call(tmp_path):
    calls1 = [rerun(settings=[{"parameter": "gene.amp_ploidy_factor", "value": 3.5}])]
    calls2 = [ToolCall(id="e", name="evidence",
                       input={"finding": "gene:CCND1", "tumour": None, "run": "x1"})]
    s, fake = amp6_session(tmp_path, [tool_response(calls1), tool_response(calls2),
                                      text_response(answer_json())])
    s.ask("go")
    out = json.loads(fake.requests[2].messages[-1]["content"][0]["content"])
    assert out["call"] == "gain"
    assert all(s.values[v].exploratory for v in out["values"])

def test_unknown_run_is_refused_with_valid_runs(tmp_path):
    ... evidence with run "x9" before any re-run -> is_error, "Runs so far: none"

def test_original_lookup_still_not_exploratory(tmp_path):
    ... evidence run=None -> no value exploratory
```

- [ ] **Step 2: Run to verify they fail.**
- [ ] **Step 3: Implement.** Existing tests that build `LookupArgs` or the specs keep passing with `run` null.
- [ ] **Step 4: Run** `~/.pixi/bin/pixi run pytest tests/agent -q` → PASS.
- [ ] **Step 5: Commit** — `feat: evidence and chromosome lookups on a re-run`

---

### Task 5: `draw` for a single tumour (original or re-run)

**Files:**
- Create: `src/onca/agent/draw.py`
- Modify: `src/onca/figures/render.py` (`write_figures`, `write_comparison_figures`: optional `folder`, `only`), `src/onca/agent/chat.py` (spec, dispatch), `src/onca/agent/commands.py` (`chat_command` passes `results_path`)
- Test: `tests/agent/test_draw.py`, `tests/figures/test_render.py` (one test for `folder`/`only`)

**Interfaces:**
- Consumes: `ChatWorkspace.next_figure_dir`, `RunRecord`, `EgressGate.record_local`, `TurnResult.files`.
- Produces:
  - `write_figures(t, opts, results_path, formats, *, folder: Path | None = None, only: Collection[str] | None = None) -> RenderReport` (same for `write_comparison_figures(t, opts, comparison_path, formats, *, folder=None, only=None)`): `folder` replaces `results_path.parent / "figures"`; `only` keeps those chart names. Defaults keep `onca plot` unchanged.
  - `class StyleItem(BaseModel)`: `option: str`, `value: str` (`extra="forbid"`).
  - `class DrawArgs(BaseModel)`: `figure: Literal["all", "fig1", "fig2", "fig3", "fig4"]`, `tumour: str | None = None`, `run: str | None = None`, `zoom: str | None = None`, `style: list[StyleItem] | None = None` (`extra="forbid"`).
  - `class DrawOut(BaseModel)` (`extra="forbid"`): `ref: str`, `figures: list[str]`, `tumour: str | None`, `run: str | None`, `zoom: str | None`, `options: dict[str, str]` (the style options as applied, keys and the values Onca stored, as strings), `opened: bool`.
  - `class DrawRefused(Exception)` — message is Onca text safe to send.
  - `style_options(items: list[StyleItem]) -> dict[str, object]` — resolves via `resolve_options({}, overrides)`; on `OptionError`, raises `DrawRefused` listing each problem, and for a key not in `OPTIONS` replaces the CLI hint with `"Nearest options: <up to 3 by difflib>."`. Returns only the keys the model set, coerced.
  - `draw_single(results_path: Path, figure: str, zoom: str | None, style: dict[str, object], folder: Path) -> Path` — loads with `load_figure_input`, builds the window from `parse_zoom(_zoom_words(zoom))` when zoom is given, `figure_tables`, then `write_figures(..., ("svg",), folder=folder, only=...)`; returns `folder / "index.html"`. `figure="fig4"` without zoom → `DrawRefused("fig4 is the zoom figure; give a zoom (chr8 or region:<id>).")`. A `FigureError` of kind `"zoom"` → `DrawRefused(str(exc))`; any other `FigureError` → `DrawRefused(f"The figure could not be drawn ({exc.kind}).")` and the full message is added to the turn's local notes. `onca.figures` is imported inside this function.
  - `ChatSession._draw(args: DrawArgs, notes: list[str], files: list[str]) -> str` — picks the source (`self.results_path`, or `self.runs[run].tumours[None]`); `self.results_path is None and run is None` → `DrawRefused("Figures need the saved results file; start chat on a results.json.")`; writes into `self.workspace.next_figure_dir()`; opens with `self.opener`; adds `f"Figure: {index}"` to files, and `"Could not open a browser; open the file above yourself."` to notes when the opener returns False; `gate.record_local("chat", f"figure written: {index}")`; returns `DrawOut` JSON with ref `result_ref(f"draw-{k}")`, `RefStatus(validated=True, exploratory=run is not None, name=f"Figure {', '.join(figures)}")`.
  - `draw_tool_spec(tumours: list[str] | None, runs: list[str]) -> ToolSpec` with all five properties required (nullable except `figure`); description lists the figures (fig1 genome-wide copy number, fig2 arm calls, fig3 amplified and deleted regions, fig4 zoom or comparison difference track) and says `style` takes `onca figures options` keys.
  - The draw tool is offered when `self.results_path is not None or self.runs`.

- [ ] **Step 1: Write the failing tests** (`tests/agent/test_draw.py`; reuse `amp6_session` from `tests/agent/test_reruns.py`, with an `opener` that records paths)

```python
def draw(**kw):
    base = {"figure": "all", "tumour": None, "run": None, "zoom": None, "style": None}
    return ToolCall(id="d", name="draw", input={**base, **kw})

def test_draw_writes_session_folder_and_opens_it(tmp_path):
    opened = []
    s, fake = amp6_session(tmp_path, [tool_response([draw(zoom="chr8")]),
                                      text_response(answer_json())], opener=opened.append)
    turn = s.ask("Show me chr8")
    folder = tmp_path / "data" / "chat" / "sess" / "figures" / "1"
    assert opened == [folder / "index.html"]
    assert {"fig1.svg", "fig4.svg", "index.html"} <= {p.name for p in folder.iterdir()}
    assert not (tmp_path / "CANARY-RR-1" / "figures").exists()
    assert f"Figure: {folder / 'index.html'}" in turn.files
    note = json.loads(fake.requests[1].messages[-1]["content"][0]["content"])
    assert note["figures"] == ["fig1", "fig2", "fig3", "fig4"] and note["zoom"] == "chr8"

def test_style_is_applied_and_echoed(tmp_path):
    ... style [{"option": "fig.colours.deep_deletion", "value": "#FF0000"}]
    ... -> note["options"] == {"fig.colours.deep_deletion": "#ff0000"};
    ... figures.json in the folder records the same option

def test_non_option_style_is_refused_with_nearest(tmp_path):
    ... style [{"option": "fig.colours.deletion", "value": "#ff0000"}]
    ... -> is_error, "fig.colours.deep_deletion" in content; no figures folder

def test_draw_a_rerun(tmp_path):
    ... re-run (settings amp factor 3.5) then draw(run="x1", figure="fig3")
    ... -> folder holds fig3.svg only; note["run"] == "x1"

def test_fig4_without_zoom_is_refused(tmp_path): ...

def test_figure_error_with_a_path_stays_local(tmp_path):   # Review Focus 3
    ... delete the original evidence/findings.json after the session starts, then draw
    ... -> tool result content == "The figure could not be drawn (damaged)." (or the bundle's
    ... kind), str(tmp_path) not in any request; the full message is in turn.notes

def test_two_draws_keep_two_folders(tmp_path):   # Review Focus 5
    ... two draws in one turn -> figures/1 and figures/2 both exist; figures/1 unchanged

def test_browser_failure_still_prints_path(tmp_path):
    ... opener returns False -> "Figure: ..." in files and the could-not-open note
```

In `tests/figures/test_render.py`: `write_figures(..., folder=tmp_path / "out", only={"fig2"})` writes `fig2.*` only, into `out`.

- [ ] **Step 2: Run to verify they fail.**
- [ ] **Step 3: Implement** render options, `draw.py`, the session hooks, and dispatch in `_run_call` (`DrawArgs.model_validate`; `DrawRefused` → error result with its message).
- [ ] **Step 4: Run** `~/.pixi/bin/pixi run pytest tests/agent tests/figures -q` → PASS.
- [ ] **Step 5: Commit** — `feat: draw figures from chat into the session folder`

---

### Task 6: Re-runs in a comparison chat

**Files:**
- Modify: `src/onca/agent/compare_chat.py` (`ChatTumour`, `load_chat_comparison`, `ComparisonSession.__init__`, `can_rerun`, `_tool_specs`, `_rerun`), `src/onca/agent/reruns.py` (`verdict_changes`, `VerdictChangeOut`), `src/onca/agent/commands.py` (`chat_command` `--input` as a list; `_comparison_chat`)
- Test: `tests/agent/test_compare_reruns.py`, update `tests/agent/test_commands.py`

**Interfaces:**
- Consumes: `settings_params`, `save_run`-style writing, `diff_findings`/`diff_out`, `RunRecord`; `onca.compare.tumourset.Tumour`, `TumourSet`; `onca.compare.output.build_comparison`, `comparison_tables`, `write_comparison`; `load_matching_profile` (commands).
- Produces:
  - `ChatTumour` gains `results_path: Path | None = None`, `sha256: str = ""` (set by `load_chat_comparison` from the `TumourSet`).
  - `ComparisonSession.__init__` new keyword args: `comparison_path: Path | None = None`, `profiles: Mapping[str, TumourProfile] | None = None` (by label), `workspace`, `opener` as in `ChatSession`.
  - `can_rerun` → True when any tumour has a profile.
  - `@dataclass(frozen=True) class VerdictChange`: `pair: str`, `finding: str`, `before: str | None`, `after: str | None`, `confidence_before: str | None`, `confidence_after: str | None`.
  - `verdict_changes(before: Sequence[Pair], after: Sequence[Pair], pair_key: Callable[[Pair], str]) -> list[VerdictChange]` — matches comparisons by `f"{kind}:{key}"` within each pair; lists any verdict or confidence change, and findings present on one side only (`None` on the other).
  - `VerdictChangeOut` (closed): same fields; the comparison re-run result is `{"run", "ref", "exploratory": true, "note", "settings", "tumours": {key: DiffOut}, "verdict_changes": [VerdictChangeOut ≤ DIFF_CAP], "more_verdict_changes": int}`. Value slots for tumour K use prefix `f"{run}:{K}:"`; local names `f"{label}: ..."`; every new id is recorded in `self._tumour_of`.
  - Run folder layout: `runs/x<n>/<K>/results.json` + `evidence/` per re-run tumour, and `runs/x<n>/cmp/comparison.json` + `tables/`. Written in one `write_directory(run_dir, fill)`: `fill` writes each tumour folder, builds `Tumour(label, final_results_path, results, bundle, sha256_of_written_file)` for re-run tumours and `Tumour(label, t.results_path, t.results, t.bundle, t.sha256)` for the rest, then `build_comparison(TumourSet(tumours, cf.baseline, cf.related), cf.params)` and `write_comparison(cf_run, comparison_tables(cf_run, ts), tmp / "cmp")`. `RunRecord.comparison` = `run_dir / "cmp" / "comparison.json"`; `RunRecord.tumours` holds only the re-run keys.
  - The comparison `rerun_tool_spec` description says: a tumour re-run with settings the other tumours do not share makes the affected verdicts "not comparable"; use `all` to compare under the new settings. `tumour` enum is the keys plus `"all"`, or null.
  - `tumour`: a key, `"all"` (every tumour that has a profile), or None → `ToolInputError("Name the tumour to re-run: one of A, B, or all.")`. A tumour without a matching input → `ToolInputError(f"Tumour {key} cannot be re-run: no matching input file was given for it.")`.
  - `onca chat COMPARISON.json --input LABEL=PATH ...`: each item must be `label=path` with a known label and an existing file (else exit 2 naming the valid labels); each file is checked with `load_matching_profile` against that tumour's results; a mismatch or unreadable file prints `Re-runs are off for <label>: <reason>.` at start and that tumour gets no profile. Input paths are protected on the gate. For a single-tumour chat `--input` takes exactly one plain path (more than one, or a missing file → exit 2, as today).

- [ ] **Step 1: Write the failing tests**

```python
def _change(out, finding):
    return next(c for c in out["verdict_changes"] if c["pair"] == "A-B" and c["finding"] == finding)

def test_rerun_all_lists_verdict_changes(tmp_path):
    # B has the 8q gain (3 copies, baseline 2); arm.gain_offset 1.5 needs 3.5, so 8q is neutral
    # in both and "only in" becomes "shared"
    s, fake = compare_session_with_profiles(tmp_path, [tool_response([rerun(tumour="all",
        settings=[{"parameter": "arm.gain_offset", "value": 1.5}])]), text_response(answer_json())])
    s.ask("What if a gain needed one and a half extra copies?")
    out = json.loads(fake.requests[1].messages[-1]["content"][0]["content"])
    assert set(out["tumours"]) == {"A", "B"}
    c = _change(out, "arm:8q")
    assert (c["before"], c["after"]) == ("only_in", "shared")
    run = s.runs["x1"]
    refs = read_comparison(run.comparison).tumours
    assert [r.results for r in refs] == [str(run.tumours["A"]), str(run.tumours["B"])]

def test_rerun_one_tumour_with_new_settings_is_not_comparable(tmp_path):
    # The comparison's own rule: findings made with different parameters are not comparable.
    ... rerun(tumour="B", settings arm.gain_offset=1.5) -> _change(out, "arm:8q")["after"]
    ... == "not_comparable"; the comparison.json in runs/x1/cmp keeps A's original results path

def test_rerun_one_tumour_without_settings_keeps_verdicts_comparable(tmp_path):
    ... rerun(tumour="B", chromosomes=None, settings=None) -> verdict_changes == []
def test_tumour_without_input_is_refused(tmp_path): ...
def test_labels_never_leave_in_rerun_results(tmp_path):
    ... labels "CANARY-LBL-P"/"CANARY-LBL-M" -> no request contains either; key line local
def test_cli_input_label_path_enables_reruns(env, monkeypatch): ...
def test_cli_input_unknown_label_exits_2(env): ...
def test_cli_input_mismatch_turns_reruns_off_for_that_tumour(env, monkeypatch): ...
```

`compare_session_with_profiles` (in the test file) builds both tumours with `make_profile` + `run_analysis_with_evidence` the way `tests.agent.test_compare_chat._comparison` does, runs `onca compare`, and passes `profiles={"primary": pa, "met": pb}`. Replace `test_commands`' check that `--input` is refused for a comparison with the tests above.

- [ ] **Step 2: Run to verify they fail.**
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** `~/.pixi/bin/pixi run pytest tests/agent tests/compare -q` → PASS.
- [ ] **Step 5: Commit** — `feat: re-runs in a comparison chat recompute the verdicts`

---

### Task 7: `draw` in a comparison chat

**Files:**
- Modify: `src/onca/agent/draw.py` (`draw_comparison`), `src/onca/agent/compare_chat.py` (`_draw`, `_tool_specs`), `src/onca/agent/commands.py` (passes `comparison_path`)
- Test: `tests/agent/test_draw.py`

**Interfaces:**
- Consumes: `write_comparison_figures(..., folder=, only=)` (Task 5), `RunRecord.comparison` (Task 6), `DrawArgs`, `DrawOut`, `style_options`.
- Produces:
  - `draw_comparison(comparison_path: Path, figure: str, zoom: str | None, style: dict[str, object], folder: Path) -> Path` — zoom through `comparison_chromosome` into `fig.chromosomes`; `region:` zoom → `DrawRefused` with `comparison_chromosome`'s message (kind `zoom`); `figure="fig4"` when the comparison has no difference track → `DrawRefused("This comparison has no difference track (fig4).")`; same `FigureError` rule as `draw_single`.
  - `ComparisonSession._draw`: `tumour` None → comparison figures from `self.comparison_path` or `self.runs[run].comparison`; `tumour` K → that tumour's single figures from `ChatTumour.results_path` or `self.runs[run].tumours[K]` (not re-run there → `DrawRefused(f"Tumour {K} was not re-run in {run}.")`). `DrawOut.tumour` is the key, never the label.

- [ ] **Step 1: Write the failing tests**

```python
def test_comparison_draw_writes_comparison_figures(tmp_path): ...  # fig1-fig3 svg, cmp folder untouched
def test_comparison_region_zoom_is_refused(tmp_path): ...
def test_comparison_draw_one_tumour_by_key(tmp_path): ...  # note["tumour"] == "A"; no label in requests
def test_comparison_draw_of_a_run(tmp_path): ...  # after a re-run of B: draw(run="x1") reads runs/x1/cmp
```

- [ ] **Step 2: Run to verify they fail.**
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** `~/.pixi/bin/pixi run pytest tests/agent -q` → PASS.
- [ ] **Step 5: Commit** — `feat: draw comparison figures from chat`

---

### Task 8: Egress and no-touch sweep, prompt, eval questions, docs

**Files:**
- Modify: `src/onca/agent/chat.py` (`CHAT_SYSTEM` tool paragraph), `tests/agent/test_chat_no_touch.py`, `tests/agent/test_canary.py` (or `test_egress.py`), `tests/agent_eval/chat_questions.py`, `tests/agent_eval/test_chat_depth_eval.py`, `docs/methods-and-changes-log.md`, `README.md` (chat section)
- Test: the files above

**Interfaces:**
- Consumes: everything above.
- Produces:
  - `CHAT_SYSTEM` describes `rerun_analysis` settings (`onca params show` keys), the diff (cite its `{slots}`, say exploratory), `run` on lookups, and `draw` (say what was drawn only from the draw result's `figures`, `zoom` and `options`; never claim a change that is not in `options`).
  - Three new `DepthQuestion`s: `("rerun_amp3", "What if amplification needed 3 times ploidy?", False, "rerun_analysis", True)`, `("draw_chr8", "Show me chromosome 8.", False, "draw", True)`, `("red_deletions", "Make deletions red in the genome-wide figure.", False, "draw", True)`. `LOOKUP_TOOLS` gains `rerun_analysis` and `draw`; `_LOOKUP_VALUE` also matches `x\d+:`. `PASS_NEEDED = 10` (of 11). The live session gets a profile, `results_path`, a `ChatWorkspace` under `tmp_path` and a no-op opener.

- [ ] **Step 1: Write the failing tests**

```python
def test_rerun_and_draw_session_writes_no_saved_file(tmp_path):   # spec §11 no-touch
    ... single tumour: re-run (settings) + evidence(run) + draw(run) + draw original;
    ... _digest(results folder) unchanged
    ... comparison: re-run B + draw(run) + draw; both tumour folders and the cmp folder unchanged

def test_nothing_identifying_leaves_through_reruns_or_draws(tmp_path):   # spec §11 egress
    ... every request body (json.dumps) contains none of: the sample label, non-vocabulary
    ... tumour labels, str(tmp_path), the session id, "runs/", "figures/", "index.html",
    ... a TCGA-like barcode planted as a label, any segment start coordinate from the profile
    ... that is not a region/gene position Onca already sends

def test_new_depth_questions_have_checks():
    ... depth_checks on scripted turns for the three new questions pass and fail as expected
```

- [ ] **Step 2: Run to verify they fail** (the depth-question test fails until the questions exist).
- [ ] **Step 3: Implement** the prompt text, eval changes, and docs: a dated methods-log entry (what 4b adds, where chat files go, the open item that the live eval for 4a+4b has not been run and needs Harry's go-ahead to spend under the US$5 guard) and the README chat section (`--input` per tumour, re-run settings, draw).
- [ ] **Step 4: Run the whole suite** `~/.pixi/bin/pixi run test` → all green (expect ~1322 + new tests).
- [ ] **Step 5: Commit** — `test: 4b egress and no-touch sweep; docs: methods log and README for 4b`
