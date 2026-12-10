"""Structural guarantees: one network path to the model (M1b §3), checked on the AST."""

import ast
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "src" / "onca"
SCRIPTS = ROOT / "scripts"

NETWORK_MODULES = {
    "anthropic",
    "httpx",
    "httpx2",
    "requests",
    "urllib",
    "urllib3",
    "http.client",
    "socket",
    "aiohttp",
}
MODEL = "src/onca/agent/model.py"
EGRESS = "src/onca/agent/egress.py"

# Existing non-model network users: plain data downloads (reference cohort / gene panel / arm
# tables). None of them can reach the language model. Any NEW network import must fail here.
ALLOWED_NETWORK_IMPORTS: dict[str, set[str]] = {
    MODEL: {"anthropic"},
    "src/onca/reference/fetch.py": {"httpx"},  # downloads public reference data
    "src/onca/reference/gdc_pairs.py": {"httpx"},  # downloads public GDC tumour pairs
    "scripts/build_arms.py": {"httpx"},  # downloads public cytoband data
    "scripts/build_gene_panel.py": {"httpx"},  # downloads public gene lists
    "scripts/validation/fetch_cbioportal_fga.py": {"httpx"},  # downloads public cBioPortal FGA
    "scripts/validation/fetch_mc3.py": {"httpx"},  # downloads the open TCGA MC3 MAF (GDC)
    "scripts/validation/relapse_next_events.py": {"httpx"},  # downloads open GDC relapse files
    "scripts/validation/source_concordance.py": {"httpx"},  # downloads open GDC hg38 segments
    "scripts/validation/gdc_snvs.py": {"httpx"},  # downloads open GDC MAFs (public SNVs)
    "scripts/validation/pcawg_gate.py": {"httpx"},  # downloads public PCAWG open-bucket files
    "src/onca/ui/launch.py": {"socket"},  # probes 127.0.0.1 for a free port; no outbound traffic
}


def _files() -> list[tuple[str, ast.Module]]:
    out = []
    for base in (SRC, SCRIPTS):
        for p in base.rglob("*.py"):
            if "__pycache__" in p.parts:
                continue
            rel = p.relative_to(ROOT).as_posix()
            out.append((rel, ast.parse(p.read_text("utf-8"), filename=rel)))
    return out


def _banned(name: str) -> str | None:
    for mod in NETWORK_MODULES:
        if name == mod or name.startswith(mod + "."):
            return mod
    return None


def _network_imports(tree: ast.Module) -> set[str]:
    found: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            names = [a.name for a in node.names]
        elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
            names = [node.module] + [f"{node.module}.{a.name}" for a in node.names]
        else:
            continue
        found.update(m for n in names if (m := _banned(n)) is not None)
    return found


def test_network_imports_are_confined_to_the_allowlist() -> None:
    files = _files()
    assert files, "no source files found"
    for rel, tree in files:
        extra = _network_imports(tree) - ALLOWED_NETWORK_IMPORTS.get(rel, set())
        assert not extra, f"{rel} imports network module(s) {sorted(extra)}"


def test_only_model_module_imports_anthropic() -> None:
    importers = {rel for rel, tree in _files() if "anthropic" in _network_imports(tree)}
    assert importers == {MODEL}


def test_only_egress_and_model_reference_complete() -> None:
    offenders = {
        rel
        for rel, tree in _files()
        for node in ast.walk(tree)
        if isinstance(node, ast.Attribute) and node.attr == "complete"
        if rel not in {EGRESS, MODEL}
    }
    assert offenders == set()
    egress = dict(_files())[EGRESS]
    assert any(isinstance(n, ast.Attribute) and n.attr == "complete" for n in ast.walk(egress))


def test_no_dynamic_access_to_anthropic_or_complete() -> None:
    dynamic = {"getattr", "setattr", "hasattr", "__import__", "import_module"}
    offenders = set()
    for rel, tree in _files():
        if rel == MODEL:
            continue
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            f = node.func
            name = (
                f.id if isinstance(f, ast.Name) else f.attr if isinstance(f, ast.Attribute) else ""
            )
            if name in dynamic and any(
                isinstance(a, ast.Constant)
                and isinstance(a.value, str)
                and a.value.split(".")[0] in {"anthropic", "complete"}
                for a in node.args
            ):
                offenders.add(rel)
    assert offenders == set()


# --- The evidence bundle stays out of model requests (M1c Task 12) -------------------------

AGENT = SRC / "agent"
EVIDENCE_READERS = {
    "src/onca/agent/report.py",
    "src/onca/agent/commands.py",
    "src/onca/agent/lookups.py",  # local lookups: closed typed outputs, every number a value slot
    "src/onca/agent/index.py",  # per-turn index: closed typed lines built from findings only
    "src/onca/agent/chat.py",  # holds the bundle only to call lookups/index; never serialises it
    # comparison chat: hands each tumour's bundle to lookups/index and reads margin_kind; sends
    # only closed typed outputs with letter keys, never the bundle
    "src/onca/agent/compare_chat.py",
    # chat re-runs: saves a re-run's own bundle to its run folder; never sent to the model
    "src/onca/agent/reruns.py",
    # chat set-up shared by the CLI and the browser UI: reads the bundle (read_bundle,
    # EvidenceError) only to hand it to ChatSession, as commands.py did; never serialises it
    "src/onca/agent/sessions.py",
}


def _evidence_imports(tree: ast.AST) -> dict[str, str]:
    """Local name -> imported onca.evidence module or name, for every import of onca.evidence."""
    names: dict[str, str] = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                if a.name == "onca.evidence" or a.name.startswith("onca.evidence."):
                    names[(a.asname or a.name).split(".")[0]] = a.name
        elif isinstance(node, ast.ImportFrom) and node.module:
            if node.module == "onca.evidence" or node.module.startswith("onca.evidence."):
                for a in node.names:
                    names[a.asname or a.name] = f"{node.module}.{a.name}"
            elif node.module == "onca" and any(a.name == "evidence" for a in node.names):
                names["evidence"] = "onca.evidence"
    return names


def test_only_report_and_commands_import_the_evidence_layer() -> None:
    importers = {
        p.relative_to(ROOT).as_posix()
        for p in AGENT.rglob("*.py")
        if _evidence_imports(ast.parse(p.read_text("utf-8")))
    }
    assert importers <= EVIDENCE_READERS
    assert "src/onca/agent/report.py" in importers  # the scan finds the real import


def test_report_agent_uses_the_bundle_only_for_the_finding_index() -> None:
    # Traceable report (spec 5.4): the model gets the finding index, as the chat does
    # (build_index); the bundle is otherwise used only for grounding (report_context) and
    # its hash. ReportAgent never reads the bundle's findings or tables itself.
    tree = ast.parse((AGENT / "report.py").read_text("utf-8"))
    agent = next(n for n in tree.body if isinstance(n, ast.ClassDef) and n.name == "ReportAgent")
    allowed = {"build_index", "report_context", "evidence_sha256"}
    uses = [n for n in ast.walk(agent) if isinstance(n, ast.Name) and n.id == "bundle"]
    passed = {
        id(a)
        for n in ast.walk(agent)
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id in allowed
        for a in n.args
    }
    assert uses and all(id(u) in passed for u in uses)
    assert not any(
        isinstance(n, ast.Attribute) and n.attr in ("findings", "tables") for n in ast.walk(agent)
    )
    assert "evidence" not in {n.id for n in ast.walk(agent) if isinstance(n, ast.Name)}


def _params(args: ast.arguments) -> list[ast.arg]:
    """Every parameter of a function: positional-only, ordinary, *args, keyword-only, **kwargs."""
    extra = [a for a in (args.vararg, args.kwarg) if a is not None]
    return [*args.posonlyargs, *args.args, *args.kwonlyargs, *extra]


def _names(node: ast.AST) -> set[str]:
    return {n.id for n in ast.walk(node) if isinstance(n, ast.Name)} | {
        n.attr for n in ast.walk(node) if isinstance(n, ast.Attribute)
    }


BUNDLE_LOADERS = {"read_bundle", "_load_evidence"}


def test_chat_session_never_loads_the_evidence_bundle() -> None:
    chat = ast.parse((AGENT / "chat.py").read_text("utf-8"))
    assert not _names(chat) & BUNDLE_LOADERS
    # chat may import the bundle type (for the typed local lookups), the analysis runner that
    # makes a re-run's own bundle (saved to its run folder, never sent) and param_text, which
    # writes a changed setting's display value.
    assert set(_evidence_imports(chat).values()) <= {
        "onca.evidence.model.EvidenceBundle",
        "onca.evidence.model.param_text",
        "onca.evidence.build.run_analysis_with_evidence",
    }
    commands = ast.parse((AGENT / "commands.py").read_text("utf-8"))
    chat_command = next(
        n for n in commands.body if isinstance(n, ast.FunctionDef) and n.name == "chat_command"
    )
    # chat_command reads the bundle itself (read_bundle) but never via the report helper.
    assert "_load_evidence" not in _names(chat_command)
    # Sanity: the report command gets its bundle from ensure_bundle (rebuild or refuse).
    report_command = next(
        n for n in commands.body if isinstance(n, ast.FunctionDef) and n.name == "report_command"
    )
    assert "ensure_bundle" in _names(report_command)


# --- Figures stay out of model requests (M1c sub-project 2) ------------------------------


def _imports_module(tree: ast.AST, prefix: str, package: str = "onca.x") -> bool:
    """True if the code imports `prefix` (absolute or relative); `package` is the importing
    file's own package, used to resolve relative imports."""
    last = prefix.split(".")[-1]
    parent = prefix.rsplit(".", 1)[0]

    def hits(name: str) -> bool:
        return name == prefix or name.startswith(prefix + ".")

    for node in ast.walk(tree):
        if isinstance(node, ast.Import) and any(hits(a.name) for a in node.names):
            return True
        if not isinstance(node, ast.ImportFrom):
            continue
        if node.level:
            base = package.split(".")
            base = base[: len(base) - (node.level - 1)]
            module = ".".join([*base, *([node.module] if node.module else [])])
        else:
            module = node.module or ""
        if hits(module) or (module == parent and any(a.name == last for a in node.names)):
            return True
    return False


def test_import_helper_catches_absolute_and_relative_imports() -> None:
    def hit(code: str, package: str = "onca.agent") -> bool:
        return _imports_module(ast.parse(code), "onca.figures", package)

    assert hit("import onca.figures.charts")
    assert hit("from onca.figures import charts")
    assert hit("from onca import figures")
    assert hit("from ..figures import charts")
    assert hit("from ..figures.charts import x")
    assert hit("from .. import figures")
    assert hit("from ...figures import x", "onca.agent.sub")
    assert not hit("from . import figures")  # onca.agent.figures, a different module
    assert not hit("from .model import x")
    assert not hit("from onca import precision")
    assert _imports_module(ast.parse("from ..agent import x"), "onca.agent", "onca.figures")


def test_agent_imports_figures_only_inside_draw_functions() -> None:
    """Only agent/draw.py may import onca.figures, and only inside function bodies (never at
    module level), so the agent package does not depend on figure code when it loads."""
    draw = AGENT / "draw.py"
    tree = ast.parse(draw.read_text("utf-8"))
    assert all(
        not _imports_module(ast.Module(body=[n], type_ignores=[]), "onca.figures")
        for n in tree.body
        if not isinstance(n, ast.FunctionDef)
    )
    offenders = [
        p.relative_to(ROOT).as_posix()
        for p in AGENT.rglob("*.py")
        if p != draw
        and _imports_module(
            ast.parse(p.read_text("utf-8")),
            "onca.figures",
            ".".join(["onca", *p.relative_to(SRC).parts[:-1]]),
        )
    ]
    assert not offenders


def test_figures_never_import_the_agent() -> None:
    figures = SRC / "figures"
    offenders = [
        p.relative_to(ROOT).as_posix()
        for p in figures.rglob("*.py")
        if _imports_module(
            ast.parse(p.read_text("utf-8")),
            "onca.agent",
            ".".join(["onca", *p.relative_to(SRC).parts[:-1]]),
        )
    ]
    assert figures.exists() and not offenders


# --- Comparison stays out of model requests (M1c sub-project 3) ---------------------------


def _offenders(folder: Path, forbidden: str) -> list[str]:
    return [
        p.relative_to(ROOT).as_posix()
        for p in folder.rglob("*.py")
        if _imports_module(
            ast.parse(p.read_text("utf-8")),
            forbidden,
            ".".join(["onca", *p.relative_to(SRC).parts[:-1]]),
        )
    ]


# The one agent module allowed to read a comparison: it sends only closed typed index lines and
# lookup outputs with tumours as letter keys and every label replaced (wider-chat spec §5).
COMPARE_READERS = {
    "src/onca/agent/compare_chat.py",
    # chat re-runs: reads two comparisons' verdicts (the Pair/Comparison types only) to list
    # what changed; its closed output names pairs by letter keys from compare_chat, never labels
    "src/onca/agent/reruns.py",
}


def test_agent_never_imports_compare() -> None:
    assert set(_offenders(AGENT, "onca.compare")) <= COMPARE_READERS


def test_compare_imports_neither_agent_nor_figures() -> None:
    compare = SRC / "compare"
    assert compare.exists()
    assert not _offenders(compare, "onca.agent")
    assert not _offenders(compare, "onca.figures")
