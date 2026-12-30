"""Chat over a comparison made by `onca compare` (wider-chat spec §2, §5).

Tumours leave the machine as letter keys (A, B, ...) with a role only when the label is a
plain word from ROLE; claims refer to them only through {t.A} slots, filled locally with the
user's labels. Onca-written comparison text is sent with every label replaced by "tumour A",
except role words and a single letter that is its own key. Labels that may identify someone
(not a role word, not a single letter) block a user question that names them."""

from __future__ import annotations

import difflib
import hashlib
import json
import re
import string
from collections.abc import Callable, Mapping
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

from pydantic import BaseModel, ConfigDict, ValidationError

from onca.agent.chat import (
    CHAT_MODEL,
    CHAT_SYSTEM,
    DEFAULT_TOKEN_BUDGET,
    EVOLUTION_PROMPT,
    PLOIDY_HELD,
    ChatSession,
    ChatToolError,
    LookupArgs,
    RerunArgs,
    RunCard,
    TurnLocal,
    chromosome_tool_spec,
    derive_profile,
    drawing_card,
    evidence_tool_spec,
    held_ploidy,
    rerun_tool_spec,
)
from onca.agent.consistency import source_calls
from onca.agent.draw import (
    DrawArgs,
    DrawOut,
    DrawRefused,
    draw_comparison,
    draw_single,
    draw_tool_spec,
    option_text,
    require_zoom_for_fig4,
    style_options,
)
from onca.agent.egress import ANALYSIS_MARK, EgressGate, OutboundPayload
from onca.agent.glossary import glossary_for_model, load_glossary
from onca.agent.grounding import SLOT, Claim, GroundingContext, RenderedClaim, fill_slots
from onca.agent.index import ComparisonIndex, PairIndex, VerdictLine, build_index
from onca.agent.lookups import ChromosomeOut, EvidenceOut, Lookups, ToolInputError
from onca.agent.model import ToolCall, ToolSpec
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.reruns import (
    DIFF_CAP,
    DiffOut,
    DiffScope,
    RunRecord,
    VerdictChangeOut,
    diff_findings,
    diff_out,
    settings_params,
    verdict_changes,
)
from onca.agent.summaries import (
    LABEL_PROMPT,
    AnalysisSummary,
    RefStatus,
    Value,
    build_summary,
    outbound_reading,
    ref_statuses,
    sendable_cancer_type,
)
from onca.agent.support_talk import model_lines, model_text
from onca.agent.workspace import ChatWorkspace, open_in_browser
from onca.analysis import params_from_results
from onca.atomic import write_directory
from onca.compare.match import (
    AMP_CUTOFF_CAVEAT,
    ARM_BASELINE_CAVEAT,
    LOH_CAVEAT,
    PURITY_CAVEAT,
    SAME_INPUT,
    SEGMENTED_CAVEAT,
    UNASSESSED,
)
from onca.compare.model import Comparison, ComparisonFile, Pair, Side, ValuePair
from onca.compare.output import (
    COUNTED,
    OLD_COUNTED,
    build_comparison,
    comparison_tables,
    evolution_lines,
    pair_quality_text,
    read_comparison,
    write_comparison,
)
from onca.compare.tumourset import CompareError, Tumour, TumourSet, load_tumour_set
from onca.evidence.bundle import write_bundle
from onca.evidence.explain import has_labels, margin_kind, saved_label
from onca.evidence.model import EvidenceBundle
from onca.evolution.reading import EvolutionReading
from onca.genome import AUTOSOMES
from onca.models import TumourProfile
from onca.precision import Kind, display, display_difference, kind_of_basis
from onca.results import AnalysisResults, write_results
from onca.tools.base import Tool
from onca.tools.registry import default_tools
from onca.validation_wording import (
    NO_CHECK,
    NO_FIGURE_LABEL,
    NO_RESULT,
    SUPPLIED,
    supported,
    varies,
)

__all__ = [
    "ChatTumour",
    "CompareError",
    "ComparisonFile",
    "ComparisonSession",
    "is_comparison",
    "key_line",
    "load_chat_comparison",
]

ROLE = re.compile(
    r"(?:primary|met|metastasis|recurrence|relapse|before|after|baseline|tumour)[0-9]?"
)
MAX_CHAT_TUMOURS = 6
STANDING = frozenset({SEGMENTED_CAVEAT, PURITY_CAVEAT, ARM_BASELINE_CAVEAT, LOH_CAVEAT})
NOT_ASSESSED_LOCAL = "the reason is in the local comparison only"
VALUE_NOTE = (
    "A value or the difference is missing or not comparable; the reason is in the local "
    "comparison only."
)
VALUE_UNALIKE = (
    "The two values were not measured alike, so the difference need not be a difference "
    "between the tumours; the details are in the local comparison only."
)
COMPARE_SYSTEM = """\
This chat is about a comparison of tumours. Tumours are A, B, ... in `comparison`; refer to
them only as {t.A}, {t.B} slots, never by name. Verdicts: shared, only in, different, partly
overlapping, shared but split differently, not comparable, not assessed; each is clear or
borderline. compare_finding(finding, pair) gives one finding's verdict and both tumours'
evidence; evidence() and chromosome() take a tumour key. Say what differs, never how or when
it arose: no evolution, clonality, acquisition or origin wording. Measured values have a
difference, never a verdict.
"""
COMPARE_EVOLUTION = """\
Each tumour's summary has an `evolution` list: timing labels against genome doubling
({...evolution.label.<event>}), and how the tumour differs from doubled TCGA tumours of its type:
timing unlike the type ({...evolution.departure.<event>}), events whose timing matches the type
({...evolution.tier.<event>}) and events uncommon in the type ({...evolution.prevalence.<event>}).
Insert each of these slots directly after its own arm or gene name, as in
"8q ({A:evolution.departure.8q_gain})", and never interpret what a difference means for the
tumour. Call them timing labels: a claim that uses the word evolution is removed in this chat.
Never give treatment advice.
"""


# A saved evolution line's brackets on support: which events are counted, and the labels of events
# that two tumours share.
_COUNTED = re.compile(rf" \((?:{re.escape(COUNTED)}|{re.escape(OLD_COUNTED)})\)")
_LABELS = re.compile(
    r" \((?=[^()]*(?:independent evidence: |\bvalidated\b|untested allele|label not recorded))"
    r"(?:[^()]|\((?:[^()]|\([^()]*\))*\))*\)"
)


def _without_support(line: str) -> str:
    """A saved evolution line without its brackets on support, which stay on this machine."""
    return _LABELS.sub("", _COUNTED.sub(" (only events that count)", line))


def is_comparison(path: Path) -> bool:
    """True when the file is a comparison.json rather than a tumour's results.json. (The same
    check as onca.figures.compare_data.is_comparison; the agent never imports figures.)"""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, ValueError):
        return False
    return isinstance(data, dict) and data.get("kind") == "onca-comparison"


@dataclass(frozen=True)
class ChatTumour:
    key: str
    label: str
    role: str | None
    results: AnalysisResults
    bundle: EvidenceBundle
    results_path: Path | None = None
    sha256: str = ""


def role_of(label: str) -> str | None:
    """The label as a role word when it is plain vocabulary (sent), else None (never sent)."""
    low = label.lower()
    return low if ROLE.fullmatch(low) else None


def identifying(t: ChatTumour) -> bool:
    """Whether a label may identify someone: not a role word and not a single letter."""
    return t.role is None and not (len(t.label) == 1 and t.label.isalpha())


def key_line(tumours: list[ChatTumour]) -> str:
    """The local line that tells the user which letter is which tumour."""
    pairs = ", ".join(f"{t.key} = {t.label}" for t in tumours)
    keys = ", ".join(f"tumour {t.key}" for t in tumours)
    return f"Tumours: {pairs}. In questions, call them {keys}."


def load_chat_comparison(path: Path) -> tuple[ComparisonFile, list[ChatTumour]]:
    cf = read_comparison(path)
    n = len(cf.tumours)
    if n > MAX_CHAT_TUMOURS:
        raise CompareError(
            f"This comparison has {n} tumours; chat covers at most {MAX_CHAT_TUMOURS}. "
            "Compare fewer tumours for chat."
        )
    for ref in cf.tumours:
        try:
            data = Path(ref.results).read_bytes()
        except OSError as exc:
            raise CompareError(
                f"{ref.label}: its results file is no longer at {ref.results}; re-run onca compare."
            ) from exc
        if hashlib.sha256(data).hexdigest() != ref.results_sha256:
            raise CompareError(
                f"{ref.label}: its results changed since the comparison was made; "
                "re-run onca compare."
            )
    ts = load_tumour_set([(r.label, Path(r.results)) for r in cf.tumours], cf.baseline, cf.related)
    tumours = [
        ChatTumour(
            key=string.ascii_uppercase[i],
            label=t.label,
            role=role_of(t.label),
            results=t.results,
            bundle=t.bundle,
            results_path=t.results_path,
            sha256=t.sha256,
        )
        for i, t in enumerate(ts.tumours)
    ]
    return cf, tumours


class _TumourRefs(Pseudonyms):
    """Result references scoped to one tumour, drawn from the session's shared numbering.
    Two tumours' results can share result IDs (the same input analysed twice), and each must
    still get its own r<n>."""

    def __init__(self, shared: Pseudonyms, key: str, owner: dict[str, str]) -> None:
        # No super(): holds no numbering of its own. `owner` records each ref's tumour.
        self._shared = shared
        self._key = key
        self._owner = owner

    def result_ref(self, result_id: str) -> str:
        ref = self._shared.result_ref(f"{self._key}:{result_id}")
        self._owner[ref] = self._key
        return ref


class _Closed(BaseModel):
    model_config = ConfigDict(extra="forbid")


class CompareFindingArgs(_Closed):
    finding: str
    pair: str | None = None


class CompareSideOut(_Closed):
    tumour: str
    call: str | None
    values: dict[str, str]


class CompareOut(_Closed):
    ref: str
    pair: str
    finding: str
    title: str
    verdict: str | None
    confidence: str | None
    only_in: str | None
    reason: str
    a: CompareSideOut
    b: CompareSideOut
    values: dict[str, str] = {}


def compare_rerun_tool_spec(keys: list[str], tool_names: list[str]) -> ToolSpec:
    """rerun_analysis for a comparison: `tumour` is a key or "all" (never a label)."""
    schema = json.loads(json.dumps(rerun_tool_spec(tool_names).input_schema))
    schema["properties"]["tumour"] = {
        "anyOf": [{"type": "string", "enum": [*keys, "all"]}, {"type": "null"}]
    }
    return ToolSpec(
        name="rerun_analysis",
        description=(
            "Re-run Onca's analysis locally for one tumour (its key) or all tumours (all), on a "
            "subset of chromosomes, with a different ploidy (0.5 to 8) and/or with changed "
            "analysis parameters, and recompute the comparison. settings is a list of "
            "{parameter, value} using the keys of `onca params show`, each within its range. "
            "The result lists what changed in each re-run tumour and every verdict that "
            "changed among the re-run findings (verdicts outside the re-run chromosomes or "
            "tools are only counted). A tumour re-run with settings the other tumours do not "
            'share makes the affected verdicts "not comparable" (findings made with different '
            "parameters are never compared); use all to compare under the new settings. Set "
            "chromosomes to null for the whole genome; set ploidy, tools and settings to null "
            "to keep the defaults."
        ),
        input_schema=schema,
    )


class ComparisonRerunOut(_Closed):
    run: str
    ref: str
    exploratory: bool
    note: str
    settings: dict[str, str]
    tumours: dict[str, DiffOut]
    verdict_changes: list[VerdictChangeOut]
    more_verdict_changes: int
    verdicts_not_rerun: int  # changed verdicts outside the re-run: counted, never listed


def compare_tool_spec(pairs: list[str]) -> ToolSpec:
    return ToolSpec(
        name="compare_finding",
        description=(
            "One finding compared between two tumours: the verdict, its confidence and why, "
            "and each tumour's call and values. finding is an id from the comparison index "
            "(wgd, arm:8q, gene:MYC, region:<key>) or a measured value (ploidy, fga, wgii, "
            "cin:CX3, ...). pair is A-B style, or null when there is one pair."
        ),
        input_schema={
            "type": "object",
            "properties": {
                "finding": {"type": "string"},
                "pair": {"anyOf": [{"type": "string", "enum": pairs}, {"type": "null"}]},
            },
            "required": ["finding", "pair"],
            "additionalProperties": False,
        },
    )


class ComparisonSession(ChatSession):
    """A chat over a comparison. Does not call ChatSession.__init__: it sets every attribute
    the base turn loop uses itself, with no reference tool. Re-runs are offered for tumours
    whose input profile was given (`profiles`, by label)."""

    def __init__(
        self,
        cf: ComparisonFile,
        tumours: list[ChatTumour],
        gate: EgressGate,
        *,
        model: str = CHAT_MODEL,
        token_budget: int = DEFAULT_TOKEN_BUDGET,
        comparison_path: Path | None = None,
        profiles: Mapping[str, TumourProfile] | None = None,
        tools_factory: Callable[[], list[Tool]] = default_tools,
        workspace: ChatWorkspace | None = None,
        opener: Callable[[Path], bool] = open_in_browser,
    ) -> None:
        self.cf = cf
        self.comparison_path = comparison_path
        self.results_path = None
        self.workspace = workspace if workspace is not None else ChatWorkspace()
        self.opener = opener
        self.tumours = list(tumours)
        self._by_key = {t.key: t for t in self.tumours}
        self._key_of = {t.label: t.key for t in self.tumours}
        base = next((t for t in self.tumours if t.label == cf.baseline), self.tumours[0])
        self.results = base.results
        self._base_label = base.label
        self.gate = gate
        self.profile = None
        # Profiles by tumour key; a label with no tumour is ignored.
        self._profiles: dict[str, TumourProfile] = {
            self._key_of[label]: p for label, p in (profiles or {}).items() if label in self._key_of
        }
        self.reference = None
        self.tools_factory = tools_factory
        self.model = model
        self.token_budget = token_budget
        self.bundle = None
        # The calls of each tumour (by key) and of each re-run tumour ("x1:A").
        self.calls = {t.key: source_calls(t.results) for t in self.tumours}
        self.runs: dict[str, RunRecord] = {}
        self.evidence_unavailable = None
        keys = [t.key for t in self.tumours]
        for t in self.tumours:
            gate.protect_results(t.results)
            if identifying(t):
                gate.protect_tumour_label(t.label, keys)
        for tref in cf.tumours:
            gate.protect(tref.results, str(Path(tref.results).parent))
            gate.withhold_imported(Path(tref.results))
        gate.protect(self.workspace.session_id, str(self.workspace.root))
        # Labels rewritten in Onca text: not role words (ordinary words there, and allowed to
        # leave) and not a single letter that is its own key. One alternation, longest label
        # first: a label inside a longer one never matches on its own, and replacement text
        # is never rescanned.
        labels = sorted(
            (t.label for t in self.tumours if t.role is None and t.label.upper() != t.key),
            key=len,
            reverse=True,
        )
        self._label_re = (
            re.compile(
                r"(?<![A-Za-z0-9])(?:"
                + "|".join(re.escape(x) for x in labels)
                + r")(?![A-Za-z0-9])"
            )
            if labels
            else None
        )
        self.pseudonyms = Pseudonyms()
        self.glossary = list(load_glossary())
        self.lookups = Lookups(self.pseudonyms)
        self.values: dict[str, Value] = {}
        self.ref_status: dict[str, RefStatus] = {}
        # Every citable id that belongs to one tumour (summary refs, A: values, {t.A} slots,
        # evidence and chromosome lookups and their values): what an answer bears on.
        # x<n>:setting.* slots and the run-<name> ref are left out on purpose: they belong to a
        # run, not to one tumour.
        self._tumour_of: dict[str, str] = {}
        analyses: dict[str, AnalysisSummary] = {}
        for t in self.tumours:
            refs = _TumourRefs(self.pseudonyms, t.key, self._tumour_of)
            summary, values = build_summary(t.results, refs, id_prefix=f"{t.key}:", subclonal=False)
            analyses[t.key] = summary
            # Names are local only (the closing line): say which tumour each belongs to.
            for vid, v in values.items():
                self.values[vid] = v.model_copy(update={"name": f"{t.label}: {v.name}"})
                self._tumour_of[vid] = t.key
            for ref, st in ref_statuses(t.results, refs).items():
                self.ref_status[ref] = st.model_copy(update={"name": f"{t.label}: {st.name}"})
        for t in self.tumours:
            self._tumour_of[f"t.{t.key}"] = t.key
            self.values[f"t.{t.key}"] = Value(
                id=f"t.{t.key}",
                display=t.label,
                validated=True,
                result_id="",
                descriptive=True,
                name=f"tumour {t.key}",
            )
        self._pairs = {self._pair_key(p): p for p in cf.pairs}
        payload = OutboundPayload(
            analysis=None,
            analyses=analyses,
            index=[build_index(t.bundle, tumour=t.key, role=t.role) for t in self.tumours],
            comparison=self._comparison_index(),
            glossary=glossary_for_model(self.glossary),
        )
        self.system = (
            CHAT_SYSTEM.replace(EVOLUTION_PROMPT, COMPARE_EVOLUTION)
            + LABEL_PROMPT
            + COMPARE_SYSTEM
            + ANALYSIS_MARK
            + payload.model_dump_json()
            + "\n</analysis>"
        )
        gate.refuse_colliding_labels(self.system)
        self.messages: list[dict[str, Any]] = []
        self.tokens_used = 0
        self._reruns = 0
        self._tool_names: list[str] = [t.name for t in tools_factory()] if self._profiles else []
        self._pair_refs: dict[str, set[str]] = {}  # compare_finding ref or value -> its pair
        # Ids whose own name says no tumour -> the labels of the tumours they are about.
        self._about: dict[str, tuple[str, ...]] = {}
        self._only_in_refs: set[str] = set()  # compare_finding refs and values of "only in"

    # --- text the model sees -------------------------------------------------------------

    def _neutral(self, text: str) -> str:
        """Onca-written text with every tumour label replaced by "tumour <key>", except role
        words and a single letter that is its own key, which may leave as they are."""
        if self._label_re is None:
            return text
        return self._label_re.sub(lambda m: f"tumour {self._key_of[m.group(0)]}", text)

    def _pair_key(self, p: Pair) -> str:
        return f"{self._key_of[p.a]}-{self._key_of[p.b]}"

    def _comparison_index(self) -> ComparisonIndex:
        pairs: list[PairIndex] = []
        for key, p in self._pairs.items():
            lines: list[VerdictLine] = []
            quiet = 0
            for c in p.comparisons:
                if c.verdict == "shared" and not c.event:
                    quiet += 1
                    continue
                lines.append(
                    VerdictLine(
                        finding=f"{c.kind}:{c.key}",
                        verdict=c.verdict,
                        confidence=c.confidence,
                        only_in=self._key_of.get(c.only_in) if c.only_in else None,
                    )
                )
            pairs.append(
                PairIndex(
                    pair=key,
                    # That two labels share one input is said to the user only (_frame).
                    caveats=[self._neutral(x) for x in p.caveats if SAME_INPUT not in x],
                    verdicts=lines,
                    quiet_shared=quiet,
                    quality=model_text(self._neutral(pair_quality_text(p))),
                )
            )
        baseline = self._key_of.get(self.cf.baseline) if self.cf.baseline else None
        return ComparisonIndex(
            related=self.cf.related,
            baseline=baseline,
            tumours={t.key: t.role for t in self.tumours},
            pairs=pairs,
            evolution=model_lines(
                self._neutral(_without_support(x)) for x in self._evolution_index_lines()
            ),
        )

    def _evolution_index_lines(self) -> list[str]:
        """The comparison's evolution lines, rebuilt from readings that may be sent: the saved
        lines can name a cancer type the user typed, which must not leave the machine."""
        if all(sendable_cancer_type(t.results.cancer_type) for t in self.tumours):
            return list(self.cf.evolution)
        tumours = tuple(
            Tumour(
                t.label,
                t.results_path or Path(),
                t.results.model_copy(update={"evolution": outbound_reading(t.results.evolution)}),
                t.bundle,
                t.sha256,
            )
            for t in self.tumours
        )
        return evolution_lines(TumourSet(tumours, self.cf.baseline, self.cf.related))

    # --- hooks ---------------------------------------------------------------------------

    @property
    def can_rerun(self) -> bool:
        return bool(self._profiles)

    def _tool_specs(self) -> list[ToolSpec]:
        keys = [t.key for t in self.tumours]
        specs = [
            evidence_tool_spec(keys, self.can_rerun),
            chromosome_tool_spec(keys, self.can_rerun),
            compare_tool_spec(list(self._pairs)),
        ]
        if self.can_rerun:
            specs.append(compare_rerun_tool_spec(keys, self._tool_names))
        if self.comparison_path is not None or self.can_rerun:
            specs.append(draw_tool_spec(keys, self.can_rerun))
        return specs

    def _draw(self, args: DrawArgs, notes: list[str], local: TurnLocal) -> str:
        record: RunRecord | None = None
        if args.run is not None:
            record = self.runs.get(args.run)
            if record is None:
                raise ToolInputError(
                    f"No such run {args.run!r}. Runs so far: {', '.join(self.runs) or 'none'}."
                )
        key = args.tumour
        source: Path | None
        if key is not None:
            t = self._by_key.get(key)
            if t is None:
                raise ToolInputError(f"Name the tumour: one of {', '.join(self._by_key)}.")
            if record is not None:
                source = record.tumours.get(key)
                if source is None:
                    raise DrawRefused(f"Tumour {key} was not re-run in {args.run}.")
            else:
                source = t.results_path
        elif record is not None:
            source = record.comparison
        else:
            source = self.comparison_path
        if source is None:
            raise DrawRefused("Figures need the saved comparison file.")
        style = style_options(args.style or [])
        if key is not None:
            require_zoom_for_fig4(args.figure, args.zoom)
        folder = self.workspace.next_figure_dir()
        figures: list[str] = []
        if key is None:
            index = draw_comparison(source, args.figure, args.zoom, style, folder, notes, figures)
        else:
            index = draw_single(source, args.figure, args.zoom, style, folder, notes, figures)
        opened = self.opener(index)
        local.files.append(f"Figure: {index}")
        if not opened:
            notes.append("Could not open a browser; open the file above yourself.")
        self.gate.record_local("chat", f"figure written: {index}")
        ref = self.pseudonyms.result_ref(f"draw-{folder.name}")
        self.ref_status[ref] = RefStatus(
            validated=True,
            labels=NO_FIGURE_LABEL,
            exploratory=args.run is not None,
            name=f"Figure {', '.join(figures)}",
        )
        options = {k: option_text(v) for k, v in style.items()}
        local.drawings.append(drawing_card(index, args, options))
        return DrawOut(
            ref=ref,
            figures=figures,
            tumour=key,
            run=args.run,
            zoom=args.zoom,
            options=options,
            opened=opened,
        ).model_dump_json()

    def _context(self) -> GroundingContext:
        builds = frozenset(str(t.results.build) for t in self.tumours)
        # The two-hit check is not part of a comparison, so its saved answers support nothing.
        calls = tuple(replace(c, two_hit=None) for c in self.calls.values())
        return replace(
            super()._context(), evolution_words=True, builds=builds, calls=calls, about=self._about
        )

    def _evolution_reading(self, vid: str) -> EvolutionReading | None:
        """The reading of the tumour a value id belongs to (`B:evolution.label.8q_gain` is
        tumour B's), so the gain-timing caveat follows the cited tumour, not the baseline."""
        t = self._by_key.get(self._tumour_of.get(vid, ""))
        return t.results.evolution if t is not None else None

    def _reading_name(self, vid: str | None) -> str | None:
        """The label of the tumour a value id belongs to, so each closing note says which
        tumour it is about (local only, never sent); the baseline's for the session reading."""
        if vid is None:
            return self._base_label
        t = self._by_key.get(self._tumour_of.get(vid, ""))
        return t.label if t is not None else None

    def _frame(
        self, rendered: list[RenderedClaim], claims: list[Claim]
    ) -> tuple[list[str], list[str]]:
        """Lead lines for every pair the answer bears on, and the purity close.

        An answer bears on a pair through a compare_finding result, or through ids of single
        tumours (citations and slots): with two or more tumours cited, each pair of them; with
        one, every pair holding it. The purity line closes an answer that cites an "only in"
        compare_finding result, or that cites the "only in" side of a verdict of a pair it
        bears on."""
        ids = {c for r in rendered for c in r.citations}
        ids |= {slot for c in claims for slot in SLOT.findall(c.text)}
        pairs = set().union(*(self._pair_refs.get(i, set()) for i in ids))
        tumours = {self._tumour_of[i] for i in ids if i in self._tumour_of}
        for key in self._pairs:
            ends = set(key.split("-"))
            if ends <= tumours or (len(tumours) == 1 and tumours <= ends):
                pairs.add(key)
        only_in = bool(ids & self._only_in_refs) or any(
            self._key_of.get(c.only_in or "") in tumours
            for key in pairs
            for c in self._pairs[key].comparisons
            if c.verdict == "only_in"
        )
        if not pairs and len(self._pairs) == 1:
            pairs = set(self._pairs)
        lead: list[str] = []
        for key, p in self._pairs.items():  # comparison order, not set order
            if key in pairs:
                lead += [
                    x
                    for x in p.caveats
                    if x not in STANDING and x not in lead and not x.startswith(AMP_CUTOFF_CAVEAT)
                ]
        return lead, [PURITY_CAVEAT] if only_in else []

    def _lookup(self, call: ToolCall) -> str | None:
        if call.name in ("evidence", "chromosome"):
            # Arguments are validated on their own: a ValidationError from them is the
            # model's mistake; one raised while building the output is not (see below).
            args = LookupArgs.model_validate(call.input)
            return self._evidence_lookup(call.name, args)
        if call.name == "compare_finding":
            cargs = CompareFindingArgs.model_validate(call.input)
            try:
                out = self._compare_finding(cargs)
            except ValidationError as exc:  # built from data: never "Invalid arguments"
                raise RuntimeError("compare_finding output") from exc
            self.values.update(self.lookups.values)
            self.ref_status.update(self.lookups.ref_status)
            return out.model_dump_json()
        return None

    def _tumour(self, key: str | None) -> ChatTumour:
        t = self._by_key.get(key or "")
        if t is None:
            raise ToolInputError(f"Name the tumour: one of {', '.join(self._by_key)}.")
        return t

    def _evidence_lookup(self, name: str, args: LookupArgs) -> str:
        t = self._tumour(args.tumour)
        before_v, before_r = set(self.lookups.values), set(self.lookups.ref_status)
        out: EvidenceOut | ChromosomeOut
        try:
            bundle = t.bundle if args.run is None else self._run_bundle(args.run, t.key)
            explore = args.run is not None
            # The outbound `tumour` field is the letter key, never the label.
            if name == "evidence":
                out = self.lookups.evidence(
                    bundle, args.finding or "", tumour=t.key, exploratory=explore
                )
            else:
                out = self.lookups.chromosome(
                    bundle, args.chromosome or "", tumour=t.key, exploratory=explore
                )
        except ToolInputError as exc:
            raise ToolInputError(self._neutral(str(exc))) from exc
        except ValidationError as exc:  # built from data: never "Invalid arguments"
            raise RuntimeError(f"{name} output") from exc
        # Closing-line names are local: say which tumour (and run) each new value or result is from.
        where = t.label if args.run is None else f"{args.run}: {t.label}"
        self.lookups.prefix_new_names(before_v, before_r, where)
        self.values.update(self.lookups.values)
        self.ref_status.update(self.lookups.ref_status)
        for i in (out.ref, *out.values):
            self._tumour_of[i] = t.key
        return out.model_dump_json()

    # --- compare_finding -----------------------------------------------------------------

    def _pick_pair(self, pair: str | None) -> tuple[str, Pair]:
        valid = ", ".join(self._pairs)
        if pair is None:
            if len(self._pairs) == 1:
                return next(iter(self._pairs.items()))
            raise ToolInputError(f"Name the pair: one of {valid}.")
        if pair not in self._pairs:
            raise ToolInputError(f"No such pair; use one of {valid}.")
        return pair, self._pairs[pair]

    def _validated(self, t: ChatTumour, finding_ids: list[str]) -> bool:
        found = {f.id: f for f in t.bundle.findings}
        hits = [found.get(i) for i in finding_ids]
        return bool(hits) and all(f is not None and f.validation.validated for f in hits)

    def _labels(self, *sides: tuple[ChatTumour, list[str]]) -> str:
        """The label the named findings share, or that they differ; "" when all were saved
        before the labels."""
        named = [f for t, ids in sides for f in t.bundle.findings if f.id in ids]
        found = {saved_label(f) for f in named if f.status == "ok"}
        is_new = any(has_labels(t.bundle) for t, _ in sides)
        if not found:
            if named:
                return NO_RESULT
            return NO_CHECK if is_new else ""
        if found == {"", SUPPLIED}:  # one side's value is Onca's own, so not "supplied by you"
            return varies("finding") if is_new else ""
        if len(found) == 1:
            return found.pop()
        # One tumour saved before the labels must not hide what the other's label says.
        new = found - {""}
        return new.pop() if len(new) == 1 and not supported(*new) else varies("finding")

    def _side_values(
        self, prefix: str, t: ChatTumour, finding: str, c: Comparison, side: Side
    ) -> dict[str, str]:
        out: dict[str, str] = {}
        validated = self._validated(t, side.finding_ids)
        labels = self._labels((t, side.finding_ids))
        p = f"{prefix}{t.key}.{finding}."
        if side.display:
            self.lookups.put(
                out,
                p + "value",
                side.display,
                name=f"{t.label}: {c.title}",
                validated=validated,
                labels=labels,
            )
        if side.margin is not None:
            self.lookups.put(
                out,
                p + "margin",
                display(margin_kind(side.margin_units), abs(side.margin)),
                name=f"{t.label}: {c.title}: margin",
                validated=validated,
                labels=labels,
            )
        return out

    def _reason(self, c: Comparison, ta: ChatTumour, tb: ChatTumour) -> str:
        if c.verdict == "not_assessed":
            # Local reasons can carry a tool's own message (paths, names): never sent.
            missing = [
                t.key for t, s in ((ta, c.a), (tb, c.b)) if s.call is None or s.call in UNASSESSED
            ]
            where = " and ".join(f"tumour {k}" for k in missing) or "one or both tumours"
            return f"Not assessed in {where}; {NOT_ASSESSED_LOCAL}."
        return self._neutral(c.reason)

    def _compare_finding(self, args: CompareFindingArgs) -> CompareOut:
        pair, p = self._pick_pair(args.pair)
        ta, tb = self._by_key[self._key_of[p.a]], self._by_key[self._key_of[p.b]]
        want = args.finding
        match = next(
            (
                c
                for c in p.comparisons
                if want in (f"{c.kind}:{c.key}", c.key, *c.a.finding_ids, *c.b.finding_ids)
            ),
            None,
        )
        if match is not None:
            return self._from_comparison(pair, match, ta, tb)
        vp = next((v for v in p.values if v.key == want), None)
        if vp is not None:
            return self._from_values(pair, vp, ta, tb)
        ids = [f"{c.kind}:{c.key}" for c in p.comparisons] + [v.key for v in p.values]
        near = difflib.get_close_matches(want, ids, n=5, cutoff=0.5)
        raise ToolInputError(
            "No such finding in this comparison."
            + (f" Nearest: {', '.join(near)}." if near else "")
        )

    def _tools_in(self, finding_ids: list[tuple[ChatTumour, list[str]]]) -> tuple[str, ...]:
        """The tools behind the named findings of each tumour (what a comparison rests on)."""
        tools: dict[str, None] = {}
        for t, ids in finding_ids:
            for f in t.bundle.findings:
                if f.id in ids:
                    tools[f.tool] = None
        return tuple(tools)

    def _from_comparison(
        self, pair: str, c: Comparison, ta: ChatTumour, tb: ChatTumour
    ) -> CompareOut:
        finding = f"{c.kind}:{c.key}"
        validated = self._validated(ta, c.a.finding_ids) and self._validated(tb, c.b.finding_ids)
        prefix, ref = self.lookups._open(
            c.title,
            validated,
            self._tools_in([(ta, c.a.finding_ids), (tb, c.b.finding_ids)]),
            labels=self._labels((ta, c.a.finding_ids), (tb, c.b.finding_ids)),
        )
        # Numbers in Onca's title and reason (positions, overlap shares) leave as slots.
        text: dict[str, str] = {}
        p = f"{prefix}{finding}."
        title = self.lookups.slot_text(text, p + "title.", c.title, name=c.title)
        reason = self.lookups.slot_text(
            text, p + "reason.", self._reason(c, ta, tb), name=f"{c.title}: reason"
        )
        out = CompareOut(
            ref=ref,
            pair=pair,
            finding=finding,
            title=title,
            verdict=c.verdict,
            confidence=c.confidence,
            only_in=self._key_of.get(c.only_in) if c.only_in else None,
            reason=reason,
            a=CompareSideOut(
                tumour=ta.key,
                call=c.a.call,
                values=self._side_values(prefix, ta, finding, c, c.a),
            ),
            b=CompareSideOut(
                tumour=tb.key,
                call=c.b.call,
                values=self._side_values(prefix, tb, finding, c, c.b),
            ),
            values=text,
        )
        ids = {ref, *out.values, *out.a.values, *out.b.values}
        for i in ids:
            self._pair_refs[i] = {pair}
        self._about[ref] = (ta.label, tb.label)
        if c.verdict == "only_in":
            self._only_in_refs |= ids
        return out

    def _value_kind(self, key: str, *tumours: ChatTumour) -> Kind | None:
        """The precision kind of a measured value, from the finding behind it."""
        for t in tumours:
            f = next((f for f in t.bundle.findings if f.id == key), None)
            if f is not None and (kind := kind_of_basis(f.precision_basis)) is not None:
                return kind
        return None

    def _from_values(self, pair: str, vp: ValuePair, ta: ChatTumour, tb: ChatTumour) -> CompareOut:
        validated = self._validated(ta, [vp.key]) and self._validated(tb, [vp.key])
        labels = self._labels((ta, [vp.key]), (tb, [vp.key]))
        prefix, ref = self.lookups._open(
            vp.title, validated, self._tools_in([(ta, [vp.key]), (tb, [vp.key])]), labels=labels
        )
        sides: list[CompareSideOut] = []
        for t, number, shown in ((ta, vp.a, vp.a_display), (tb, vp.b, vp.b_display)):
            values: dict[str, str] = {}
            if number is not None:
                self.lookups.put(
                    values,
                    f"{prefix}{t.key}.{vp.key}.value",
                    shown,
                    name=f"{t.label}: {vp.title}",
                    validated=self._validated(t, [vp.key]),
                    labels=self._labels((t, [vp.key])),
                )
            sides.append(CompareSideOut(tumour=t.key, call=None, values=values))
        diff: dict[str, str] = {}
        title = self.lookups.slot_text(diff, f"{prefix}{vp.key}.title.", vp.title, name=vp.title)
        kind = self._value_kind(vp.key, ta, tb)
        if vp.difference is not None and vp.a is not None and vp.b is not None and kind:
            self.lookups.put(
                diff,
                f"{prefix}{vp.key}.difference",
                display_difference(kind, vp.a, vp.b),
                name=f"{vp.title}: difference",
                validated=validated,
                labels=labels,
            )
        out = CompareOut(
            ref=ref,
            pair=pair,
            finding=vp.key,
            title=title,
            verdict=None,
            confidence=None,
            only_in=None,
            reason="" if not vp.note else VALUE_NOTE if vp.difference is None else VALUE_UNALIKE,
            a=sides[0],
            b=sides[1],
            values=diff,
        )
        for i in (ref, *out.values, *out.a.values, *out.b.values):
            self._pair_refs[i] = {pair}
        self._about |= dict.fromkeys((ref, *diff), (ta.label, tb.label))
        return out

    # --- re-runs -------------------------------------------------------------------------

    def _rerun_keys(self, tumour: str | None) -> list[str]:
        keys = list(self._by_key)
        if tumour == "all":
            if not self._profiles:
                raise ToolInputError("No tumour can be re-run: no matching input file was given.")
            return [k for k in keys if k in self._profiles]
        if tumour not in self._by_key:
            raise ToolInputError(f"Name the tumour to re-run: one of {', '.join(keys)}, or all.")
        if tumour not in self._profiles:
            raise ToolInputError(
                f"Tumour {tumour} cannot be re-run: no matching input file was given for it."
            )
        return [tumour]

    def _rerun(self, args: RerunArgs, notes: list[str], local: TurnLocal) -> str:
        """Re-run one tumour or all, recompute the comparison with the re-run results, and
        save both to runs/x<n>/ (<key>/ per re-run tumour, cmp/ for the comparison)."""
        keys = self._rerun_keys(args.tumour)
        # A tumour that is not re-run is carried into the new comparison from its saved file.
        kept: dict[str, Path] = {}
        for t in self.tumours:
            if t.key not in keys:
                if t.results_path is None:
                    raise ChatToolError(
                        "The re-run needs the saved results file of every tumour in the comparison."
                    )
                kept[t.key] = t.results_path
        params = {
            k: settings_params(args.settings or [], params_from_results(self._by_key[k].results))
            for k in keys
        }
        chromosomes, whole_genome, tools, notes_for_model = self._rerun_tools(args)
        held = {k: held_ploidy(self._profiles[k], chromosomes, args.ploidy) for k in keys}
        if any(p is not None for p in held.values()):
            notes_for_model.append(PLOIDY_HELD)
        made: dict[str, tuple[AnalysisResults, EvidenceBundle]] = {}
        for k in keys:
            t = self._by_key[k]
            derived = derive_profile(self._profiles[k], chromosomes, args.ploidy)
            made[k] = self._run_with_timeout(
                derived,
                tools,
                None,
                params[k],
                cancer_type=t.results.cancer_type,
                original=t.results,
                keep_quality=not set(AUTOSOMES) <= set(chromosomes),
            )
        name = f"x{self._reruns + 1}"
        run_dir = self.workspace.run_dir(name)
        saved: dict[str | None, Path] = {k: run_dir / k / "results.json" for k in keys}
        built: list[ComparisonFile] = []

        def fill(tmp: Path) -> None:
            ts_tumours: list[Tumour] = []
            for t in self.tumours:
                if t.key in made:
                    results, bundle = made[t.key]
                    folder = tmp / t.key
                    folder.mkdir()
                    write_results(results, folder / "results.json")
                    write_bundle(bundle, folder, folder / "results.json")
                    digest = hashlib.sha256((folder / "results.json").read_bytes()).hexdigest()
                    ts_tumours.append(Tumour(t.label, saved[t.key], results, bundle, digest))
                else:
                    ts_tumours.append(Tumour(t.label, kept[t.key], t.results, t.bundle, t.sha256))
            ts = TumourSet(tuple(ts_tumours), self.cf.baseline, self.cf.related)
            cf_run = build_comparison(ts, self.cf.params)
            write_comparison(cf_run, comparison_tables(cf_run, ts), tmp / "cmp")
            built.append(cf_run)

        try:
            write_directory(run_dir, fill)
        except (OSError, CompareError) as exc:  # their text can carry paths: never forwarded
            raise ChatToolError(f"The re-run could not be saved ({type(exc).__name__}).") from exc
        for k, (results, _) in made.items():
            self.gate.protect_results(results)
            self.calls[f"{name}:{k}"] = source_calls(results)
        self._reruns += 1
        self.runs[name] = RunRecord(
            name=name,
            folder=run_dir,
            tumours=saved,
            comparison=run_dir / "cmp" / "comparison.json",
        )
        self.gate.record_local("chat", f"re-run {name} saved: {run_dir}")
        local.files.append(f"Re-run {name} saved in {run_dir}")
        ref = self.pseudonyms.result_ref(f"run-{name}")
        self.ref_status[ref] = RefStatus(
            validated=False, labels=NO_CHECK, exploratory=True, name=f"Re-run {name}"
        )
        self._about[ref] = tuple(self._by_key[k].label for k in keys)
        shown = self._setting_slots(name, args.settings or [])
        tool_names = [t.name for t in tools]
        on = None if whole_genome else chromosomes
        diffs: dict[str, DiffOut] = {}
        for k in keys:
            t = self._by_key[k]
            before = set(self.lookups.values)
            run_scope = DiffScope.of(tool_names, on, [t.bundle, made[k][1]])
            diffs[k] = diff_out(
                diff_findings(t.bundle.findings, made[k][1].findings, scope=run_scope),
                self.lookups,
                f"{name}:{k}:",
                f"{t.label}: {name}",
            )
            for vid in set(self.lookups.values) - before:
                self._tumour_of[vid] = k
        self.values.update(self.lookups.values)
        bundles = [t.bundle for t in self.tumours] + [b for _, b in made.values()]
        changes, outside = verdict_changes(
            self.cf.pairs,
            built[0].pairs,
            self._pair_key,
            scope=DiffScope.of(tool_names, on, bundles),
        )
        missing = [k for k in self._by_key if k not in made]
        if args.settings and args.tumour == "all" and missing:
            notes_for_model.append(
                f"Tumour {', '.join(missing)} could not be re-run (no input file was given); "
                'its verdicts against re-run tumours may read "not comparable" when settings '
                "differ."
            )
        elif args.settings and missing:
            notes_for_model.append(
                'Tumours re-run with settings the others do not share give "not comparable" '
                "verdicts for the affected findings; re-run all to compare under the new "
                "settings."
            )
        if outside:
            notes_for_model.append(
                "Verdicts of findings outside the re-run (chromosomes or tools not re-run) "
                "changed for that reason alone; they are counted in verdicts_not_rerun, not "
                "listed."
            )
        scope = "whole genome" if whole_genome else "chromosomes " + ", ".join(chromosomes)
        ploidy = "" if args.ploidy is None else f", ploidy set to {args.ploidy:g}"
        at = [f"{k} {display('ploidy', p)}" for k, p in held.items() if p is not None]
        if at:
            ploidy = f", ploidy held at the original ({', '.join(at)})"
        changed = f", {len(shown)} setting(s) changed" if shown else ""
        notes.append(
            f"Ran an exploratory re-analysis of tumour {', '.join(keys)} "
            f"({scope}{ploidy}{changed}) and recomputed the comparison."
        )
        out = ComparisonRerunOut(
            run=name,
            ref=ref,
            exploratory=True,
            note=" ".join(notes_for_model),
            settings=shown,
            tumours=diffs,
            verdict_changes=[
                VerdictChangeOut(
                    pair=c.pair,
                    finding=c.finding,
                    before=c.before,
                    after=c.after,
                    confidence_before=c.confidence_before,
                    confidence_after=c.confidence_after,
                )
                for c in changes[:DIFF_CAP]
            ],
            more_verdict_changes=max(0, len(changes) - DIFF_CAP),
            verdicts_not_rerun=outside,
        )
        local.runs.append(
            RunCard(
                name=name,
                folder=run_dir,
                scope=scope,
                settings=fill_slots(shown, self.values),
                diff=fill_slots(out.model_dump(mode="json"), self.values),
                tumours=list(keys),
                note=out.note,
            )
        )
        return out.model_dump_json()
