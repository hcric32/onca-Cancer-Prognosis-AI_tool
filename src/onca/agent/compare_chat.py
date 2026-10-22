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
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

from pydantic import BaseModel, ConfigDict, ValidationError

from onca.agent.chat import (
    CHAT_MODEL,
    CHAT_SYSTEM,
    DEFAULT_TOKEN_BUDGET,
    ChatSession,
    LookupArgs,
    chromosome_tool_spec,
    evidence_tool_spec,
)
from onca.agent.egress import EgressGate, OutboundPayload
from onca.agent.glossary import load_glossary
from onca.agent.grounding import SLOT, Claim, GroundingContext, RenderedClaim
from onca.agent.index import ComparisonIndex, PairIndex, VerdictLine, build_index
from onca.agent.lookups import ChromosomeOut, EvidenceOut, Lookups, ToolInputError
from onca.agent.model import ToolCall, ToolSpec
from onca.agent.pseudonyms import Pseudonyms
from onca.agent.reruns import RunRecord
from onca.agent.summaries import AnalysisSummary, RefStatus, Value, build_summary, ref_statuses
from onca.compare.match import ARM_BASELINE_CAVEAT, PURITY_CAVEAT, SEGMENTED_CAVEAT, UNASSESSED
from onca.compare.model import Comparison, ComparisonFile, Pair, Side, ValuePair
from onca.compare.output import read_comparison
from onca.compare.tumourset import CompareError, load_tumour_set
from onca.evidence.explain import margin_kind
from onca.evidence.model import EvidenceBundle
from onca.precision import Kind, display, display_difference, kind_of_basis
from onca.results import AnalysisResults
from onca.tools.registry import default_tools

__all__ = [
    "CompareError",
    "ComparisonSession",
    "is_comparison",
    "key_line",
    "load_chat_comparison",
]

ROLE = re.compile(
    r"(?:primary|met|metastasis|recurrence|relapse|before|after|baseline|tumour)[0-9]?"
)
MAX_CHAT_TUMOURS = 6
STANDING = frozenset({SEGMENTED_CAVEAT, PURITY_CAVEAT, ARM_BASELINE_CAVEAT})
NOT_ASSESSED_LOCAL = "the reason is in the local comparison only"
VALUE_NOTE = (
    "A value or the difference is missing or not comparable; the reason is in the local "
    "comparison only."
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
    the base turn loop uses itself, with no re-run or reference tools."""

    def __init__(
        self,
        cf: ComparisonFile,
        tumours: list[ChatTumour],
        gate: EgressGate,
        *,
        model: str = CHAT_MODEL,
        token_budget: int = DEFAULT_TOKEN_BUDGET,
    ) -> None:
        self.cf = cf
        self.tumours = list(tumours)
        self._by_key = {t.key: t for t in self.tumours}
        self._key_of = {t.label: t.key for t in self.tumours}
        base = next((t for t in self.tumours if t.label == cf.baseline), self.tumours[0])
        self.results = base.results
        self.gate = gate
        self.profile = None
        self.reference = None
        self.tools_factory = default_tools
        self.model = model
        self.token_budget = token_budget
        self.bundle = None
        self.runs: dict[str, RunRecord] = {}
        self.evidence_unavailable = None
        keys = [t.key for t in self.tumours]
        for t in self.tumours:
            gate.protect_results(t.results)
            if identifying(t):
                gate.protect_tumour_label(t.label, keys)
        for tref in cf.tumours:
            gate.protect(tref.results, str(Path(tref.results).parent))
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
        self._tumour_of: dict[str, str] = {}
        analyses: dict[str, AnalysisSummary] = {}
        for t in self.tumours:
            refs = _TumourRefs(self.pseudonyms, t.key, self._tumour_of)
            summary, values = build_summary(t.results, refs, id_prefix=f"{t.key}:")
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
            glossary=self.glossary,
        )
        self.system = (
            CHAT_SYSTEM
            + COMPARE_SYSTEM
            + "\n<analysis>\n"
            + payload.model_dump_json()
            + "\n</analysis>"
        )
        self.messages: list[dict[str, Any]] = []
        self.tokens_used = 0
        self._reruns = 0
        self._tool_names: list[str] = []
        self._pair_refs: dict[str, set[str]] = {}  # compare_finding ref or value -> its pair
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
                    caveats=[self._neutral(x) for x in p.caveats],
                    verdicts=lines,
                    quiet_shared=quiet,
                )
            )
        baseline = self._key_of.get(self.cf.baseline) if self.cf.baseline else None
        return ComparisonIndex(
            related=self.cf.related,
            baseline=baseline,
            tumours={t.key: t.role for t in self.tumours},
            pairs=pairs,
        )

    # --- hooks ---------------------------------------------------------------------------

    def _tool_specs(self) -> list[ToolSpec]:
        keys = [t.key for t in self.tumours]
        return [
            evidence_tool_spec(keys, list(self.runs)),
            chromosome_tool_spec(keys, list(self.runs)),
            compare_tool_spec(list(self._pairs)),
        ]

    def _context(self) -> GroundingContext:
        return replace(super()._context(), evolution_words=True)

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
                lead += [x for x in p.caveats if x not in STANDING and x not in lead]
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
        for vid in set(self.lookups.values) - before_v:
            v = self.lookups.values[vid]
            self.lookups.values[vid] = v.model_copy(update={"name": f"{where}: {v.name}"})
        for ref in set(self.lookups.ref_status) - before_r:
            st = self.lookups.ref_status[ref]
            self.lookups.ref_status[ref] = st.model_copy(update={"name": f"{where}: {st.name}"})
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

    def _side_values(
        self, prefix: str, t: ChatTumour, finding: str, c: Comparison, side: Side
    ) -> dict[str, str]:
        out: dict[str, str] = {}
        validated = self._validated(t, side.finding_ids)
        p = f"{prefix}{t.key}.{finding}."
        if side.display:
            self.lookups._put(
                out, p + "value", side.display, name=f"{t.label}: {c.title}", validated=validated
            )
        if side.margin is not None:
            self.lookups._put(
                out,
                p + "margin",
                display(margin_kind(side.margin_units), abs(side.margin)),
                name=f"{t.label}: {c.title}: margin",
                validated=validated,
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

    def _from_comparison(
        self, pair: str, c: Comparison, ta: ChatTumour, tb: ChatTumour
    ) -> CompareOut:
        finding = f"{c.kind}:{c.key}"
        validated = self._validated(ta, c.a.finding_ids) and self._validated(tb, c.b.finding_ids)
        prefix, ref = self.lookups._open(c.title, validated)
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
        prefix, ref = self.lookups._open(vp.title, validated)
        sides: list[CompareSideOut] = []
        for t, number, shown in ((ta, vp.a, vp.a_display), (tb, vp.b, vp.b_display)):
            values: dict[str, str] = {}
            if number is not None:
                self.lookups._put(
                    values,
                    f"{prefix}{t.key}.{vp.key}.value",
                    shown,
                    name=f"{t.label}: {vp.title}",
                    validated=self._validated(t, [vp.key]),
                )
            sides.append(CompareSideOut(tumour=t.key, call=None, values=values))
        diff: dict[str, str] = {}
        title = self.lookups.slot_text(diff, f"{prefix}{vp.key}.title.", vp.title, name=vp.title)
        kind = self._value_kind(vp.key, ta, tb)
        if vp.difference is not None and vp.a is not None and vp.b is not None and kind:
            self.lookups._put(
                diff,
                f"{prefix}{vp.key}.difference",
                display_difference(kind, vp.a, vp.b),
                name=f"{vp.title}: difference",
                validated=validated,
            )
        out = CompareOut(
            ref=ref,
            pair=pair,
            finding=vp.key,
            title=title,
            verdict=None,
            confidence=None,
            only_in=None,
            reason=VALUE_NOTE if vp.note else "",
            a=sides[0],
            b=sides[1],
            values=diff,
        )
        for i in (ref, *out.values, *out.a.values, *out.b.values):
            self._pair_refs[i] = {pair}
        return out
