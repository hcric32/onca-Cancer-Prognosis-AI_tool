# Onca M1c sub-project 4 — Wider chat — Design

Status: approved section by section in conversation, 2026-10-14. Builds on M1b (`2026-10-01-onca-m1b-agent-design.md`), the evidence layer (`2026-10-07-onca-evidence-layer-design.md`), figures (`2026-10-09-onca-figures-design.md`) and comparison (`2026-10-14-onca-comparison-design.md`). Everything in M1b §4 (egress gate) and §5.2 (grounding) still holds unless this spec says otherwise.

## 1. Purpose and scope

Harry's feedback after the first live eval (2026-10-07): chat answers re-word the report summary. A scientist wants in-depth explanation: *why* WGD was called, *where* gains and losses are, *where* amplified genes sit, the data behind each statement, and numeric precision. Chat should also reach beyond one sample.

Owner decisions (2026-10-14):

1. All four capabilities are in scope: explain from evidence; chat over a comparison; figures from chat; flexible re-runs.
2. Figures from chat are written as files, as `onca plot` writes them, and opened in the browser; the terminal answer gives the path (option A).
3. Re-runs from chat may change any registered analysis parameter within its range; the result is exploratory and shows a diff against the original; saved files are never touched (option A).
4. Positions leave the machine only as derived findings (arm calls, regions with start/end, panel genes with band, per-chromosome measures, evidence); raw segments never leave (option A). M1b §4.2 is unchanged.
5. "Not validated" is stated once per answer, in a closing line naming the unvalidated values used; inline only when a claim rests on a single unvalidated value (option A).
6. Architecture: a compact index sent every turn plus typed local lookup tools for depth (approach 3).
7. Built in two plans: **4a** (evidence answers + comparison chat) then **4b** (figures + flexible re-runs), from this one spec.

Out of scope: the browser UI (sub-project 5); relatedness or evolutionary claims; chat changing a saved analysis; any new analysis method; changing the safety rules of M1b (no clinical content, every claim cited, the model never writes a number).

## 2. Entry points

- `onca chat RESULTS.json [--input SEGMENTS] [--preview]` — one tumour, as in M1b, with the index and lookup tools of §3.
- `onca chat COMPARISON.json [--input LABEL=SEGMENTS ...] [--preview]` — a comparison made by `onca compare`. Onca loads every tumour named in it. It refuses to start if any tumour's `results.json` or evidence changed since the comparison was made (the stale check of `onca plot`), naming the tumour.
- `--input` enables re-runs (§6). For a comparison it is given per tumour as `label=path`; each file is checked against that tumour's recorded input checksum, as M1b does. A tumour without a matching input cannot be re-run; chat says so and why.
- The kind of file is detected as `onca plot` detects it (`is_comparison`).

## 3. What each turn sends: the index

Built by Onca, part of `OutboundPayload`, every key allowlisted:

- the M1b tool summaries (unchanged);
- one line per finding: finding id (`wgd`, `arm:<arm>`, `gene:<SYMBOL>`, `region:<id>`, `cin:CX<n>`, value ids such as `ploidy`, `fga`, `wgii`, `loh_fraction`, `homdel_fraction`, `aneuploidy_score`, and tool-level ids), its call or state code, borderline yes/no, sensitivity status (`holds` / `changes` / `not_checked`);
- for a comparison: per pair, each comparison's verdict, clear/borderline, and the pair's caveats (baseline or WGD difference first, then the standing caveats);
- the ids of values not validated;
- glossary entries.

If the evidence bundle is missing or damaged, the index carries "evidence unavailable" with the reason and the findings list is built from `results.json` alone (calls, no margins).

## 4. Lookup tools (4a)

All run locally. Each result is an allowlisted type, pseudonymised, logged, and given a result reference (`r<n>`). Every number in a result gets a value ID (`e<n>:<key>`); the model cites the ID and Onca inserts the number at the precision set by the evidence layer's precision table. A claim may cite a lookup result only if that lookup was made in the same conversation.

- **`evidence(finding, tumour?, run?)`** — the rule in plain words and its source; the measured value, the cutoff, the margin and which side it fell; borderline and why; each sensitivity nudge (parameter, nudged value, outcome); the tool's parameter overrides; for an arm, the gained / lost / covered shares; for a gene, its minimum and maximum copy number against baseline and ploidy; for a region, start, end, length, peak copy number and genes inside it.
- **`chromosome(chr, tumour?, run?)`** — the arm calls; regions with start and end in Mb; the panel genes on it with band and state; the chromosome's share altered, LOH share and breakpoint count.
- **`compare_finding(finding, pair?)`** (comparison chat only) — the verdict, clear/borderline and the reason; both tumours' evidence side by side as `evidence` gives it; for regions, the overlap fractions against `compare.region_overlap`; for measured values, both values and their difference with no verdict.
- The M1b tools `rerun_analysis` and `compare_reference` keep their names; `compare_finding` is named to avoid a clash with `compare_reference`.
- An unknown finding id, chromosome, tumour label or pair returns "no such …" with the nearest valid ids. Nothing is invented.
- Tool calls per turn: raised from 4 to **6**, since evidence questions often need two or three lookups. The session token budget is unchanged.

## 5. Comparison chat rules

- **Labels.** Tumours are named by the labels given to `onca compare`. Labels in a closed vocabulary (`primary`, `met`, `metastasis`, `recurrence`, `relapse`, `before`, `after`, `baseline`, `tumour`, each optionally followed by a digit) leave as they are; any other label is pseudonymised to `tumour_1`, `tumour_2`, … and mapped back in the answer. Labels are also added to the gate's protected strings, so user text containing a non-vocabulary label is blocked as M1b blocks the sample label.
- **Words.** Allowed: shared, only in, different, partly overlapping, shared but split differently, not comparable, not assessed, and the clear/borderline label. Not allowed in any claim: acquired, gained during, lost during, progression-related, evolved, evolution, clonal, subclonal, ancestral, came from, derived from, seeded. Grounding removes such a claim with the reason. Relatedness testing is a later sub-project.
- **Caveats.** An answer citing any "only in" verdict ends with the purity / separate-segmentation caveat once. If the pair's baselines or WGD status differ, the first claim of every answer about that pair says so.

## 6. Flexible re-runs (4b)

- **`rerun_analysis(settings?, chromosomes?, ploidy?, tumour?)`** extends the M1b tool with `settings`: any parameter in `PARAMS` (the 15 analysis parameters shown by `onca params show`), each within its declared range. Unknown names or out-of-range values are refused with the valid range stated; nothing runs.
- Fully local; results are exploratory with value IDs `x<n>:…` as in M1b. The tool result includes a **diff against the original**: calls that changed (`gene:MYC amplified → gained`), borderline flags that changed, and values that moved (old, new). The evidence for the re-run is built so `evidence(finding, run="x1")` can explain it.
- In a comparison chat, `tumour` names one tumour or `all`; the comparison is recomputed with the re-run results and the verdict changes are listed the same way.
- Re-run outputs are kept for the session in `ONCA_DATA_DIR/chat/<session>/runs/x<n>/` so `draw` can plot them. The original `results.json`, its evidence and any `cmp/` folder are never written.
- Timeout 300 s, unchanged. A failure or timeout returns the reason; the original is untouched.
- **Single-chromosome questions.** CIN signatures are defined genome-wide, so a per-chromosome CIN score has no defined meaning. Chat says so plainly and offers `chromosome(chr)` measures (share altered, LOH share, breakpoints, arm calls). A re-run restricted to chromosomes still works as in M1b, with CIN withheld and the reason stated.

## 7. Figures from chat (4b)

- **`draw(figure, tumour?, run?, zoom?, style?)`** draws the figures `onca plot` draws: the four single-tumour figures or the four comparison figures; `run` selects a re-run from §6.
- `zoom` is a chromosome, or `region:<id>` for a single tumour (refused for a comparison, as `onca plot` refuses it).
- `style` is a set of `fig.*` options from the existing figure-options registry, each within range. A requested change that is not an option is refused with the nearest options listed; chat never claims a change it did not make.
- Files go to `ONCA_DATA_DIR/chat/<session>/figures/<n>/`, never into a results or comparison folder. Onca opens the HTML (or SVG) in the default browser and prints the path. If the browser cannot be opened the path is still printed.
- Only a note that the figure was drawn, with its figure id, zoom, run and options, goes back to the model. Images never leave the machine.

## 8. Answers

- Claims, cited as in M1b; numbers only through value IDs.
- **Unvalidated values:** one closing line per answer, "Not yet validated against a truth set: …", naming each unvalidated value or finding cited in the answer. A claim that rests on exactly one unvalidated value carries the label inline instead, and that value is then not repeated in the closing line. The closing line is built by Onca, not written by the model.
- Refusal sentences ("the analysis cannot answer this") carry no unvalidated label (closes evidence-layer spec §10.5).
- Exploratory values keep the "exploratory" label per claim, as in M1b.

## 9. Audit

Every tool call, its arguments, and its result as sent go into the existing audit log entry for the turn. `onca egress show <id>` shows them. Figure files and re-run folders are listed by path in the local log only; paths never go to the model.

## 10. Errors

Each is a plain message naming the cause; none fails silently.

| Condition | Response |
|---|---|
| Evidence bundle missing or damaged | Chat runs on summaries; index says "evidence unavailable" with reason; `evidence()` returns that reason; message suggests `onca evidence build` |
| Comparison stale | Refuse to start; name the tumour whose results changed |
| Unknown finding / chromosome / tumour / pair / run | "No such …" with nearest valid ids |
| Setting unknown or out of range; style not an option | Refused with range or options; nothing runs |
| `--input` checksum mismatch | Re-runs off for that tumour, reason stated at start |
| Re-run fails or times out | Failure returned to the model and shown; original untouched |
| Browser cannot open | Path printed |
| Tool-call cap or token budget reached | Said plainly, with a suggestion to narrow the question |

## 11. Testing

- **Egress:** every new result type has a declared allowlist; tests prove no segment rows, file paths, real sample labels, non-vocabulary tumour labels, barcodes or session paths can leave, including via comparison results, re-run diffs and draw notes.
- **Grounding:** numbers only via value IDs; a claim citing a lookup not made this conversation is removed; forbidden comparison words are removed; the closing line lists exactly the unvalidated values cited; inline-label rule.
- **Tools:** `evidence`, `chromosome`, `compare_finding`, `rerun_analysis` (with settings), `draw` tested against the planted and fixture tumours with exact expected values. Re-run diff on a planted change: raising `gene.amp_ploidy_factor` must change a planted amplification.
- **No-touch:** `results.json`, the evidence folder and a `cmp/` folder are byte-identical after a session that re-runs and draws.
- **Scripted model:** a fake model replays tool calls and claims so the full loop runs offline.
- **Live eval:** a fixed question set against Claude, graded by checks (right tool used, numbers cited, no claim removed for a rule breach, closing line correct), with a summary and a few transcripts for the owner. Questions include: why was WGD called; where are the losses; which arms were borderline and why; is the 8q gain shared; what is only in the metastasis; what if amplification needed 3× ploidy; show me chr8; make deletions red; CIN on chromosome 8.

## 12. Done when

- **4a:** chat answers evidence and comparison questions with cited numbers from lookups; all egress and grounding tests pass; the 4a live-eval questions pass their checks.
- **4b:** `draw` and `rerun_analysis` with settings work from chat with no change to saved files; the 4b live-eval questions pass their checks.

## 13. Risks

- **Payload size.** The index for a comparison of many tumours could be large; cap the index at the figure cap (`fig.max_tumours`, default 6) tumours and say so if more are present.
- **Model over-asking.** Six tool calls per turn may still be too few for broad questions; the cap message tells the user to narrow the question.
- **Label vocabulary.** A user label outside the vocabulary is pseudonymised; answers still show the user's label locally.
- **Arm borderline frequency.** About a quarter of arm comparisons were borderline on the real pairs; evidence answers will often say "borderline", which is honest but may read as noisy.

## 14. Amendments made while planning 4a (2026-10-14)

1. Tumour labels appear in claims only as slots `{t.A}`, filled locally with the user's label. The outbound side uses letter keys and a `role` only for labels matching the vocabulary (§5). Reason: `tumour_1` contains a digit, which grounding removes as a model-written number; a slot also keeps "metastasis" and "relapse" (blocked words in claim text) usable as labels.
2. The comparison caveats are Onca-written lines, not model claims: baseline or WGD differences lead every answer about that pair; the purity caveat closes any answer citing an "only in" verdict.
3. A comparison of more than 6 tumours is refused for chat (instead of a capped index), naming the limit.
4. The index lists findings that say something and counts the quiet ones (neutral arms and genes; "shared" comparisons with no event in either tumour). The model can still look any of them up by id.
5. In 4a a comparison chat has no re-runs: `--input` is refused for a comparison until 4b.
6. Genes are placed by arm, not cytoband: Onca has no cytoband data.
7. In the closing-line mode a bare result reference never carries an inline label; it is named in the closing line instead, which also leaves refusal sentences unlabelled (§8).
8. When a tumour's evidence is unavailable, the evidence tool is not offered; the system prompt states the reason instead.
