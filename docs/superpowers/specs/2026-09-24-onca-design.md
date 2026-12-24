# Onca — Design Specification

**An agentic genome-instability and tumour-evolution analyst for cancer researchers**

| | |
|---|---|
| Status | Draft for review |
| Date | 2026-09-24 |
| Author | Harrison Crichton-Clark (with Claude) |
| Scope of this spec | v1 (research-use-only desktop application) + roadmap |

---

## 1. Summary

Onca is a local-first application in which an LLM agent, sitting on top of a deterministic, validated analysis core, interprets a tumour's **genome instability and evolutionary history** — ploidy and whole-genome doubling (WGD), chromosomal-instability (CIN) signatures, structural-variant complexity and chromothripsis, ecDNA candidates, mutational signatures, homologous-recombination deficiency (HRD), and clonal timing — and explains what these imply for **resistance risk and therapeutic vulnerabilities**, as cited, evidence-graded research hypotheses.

It is built for **wet-lab cancer researchers who have sequencing results but limited bioinformatics expertise**. It chains the steps, context and interpretation an expert would apply, so a non-expert gets an expert-quality answer quickly — with every claim traceable to computed data or dated evidence, and with raw genomic data never leaving their machine.

The product must meet **professional standards**: scientifically validated against published results, reproducible, tested, secure, and honest about uncertainty. It is research-use-only (RUO) in v1; it makes no clinical recommendations.

## 2. Problem and opportunity

- Interpreting chromosomal instability and tumour evolution requires rare expertise and a chain of specialist tools (CIN signatures, clonal timing, chromothripsis detection), mostly in R, each with idiosyncratic inputs. Wet-lab researchers with WGS/WES results routinely cannot extract these insights.
- The science is becoming actionable: CIN signatures predict drug response (Drews et al., *Nature* 2022); ecDNA and complex SVs drive therapy resistance (urothelial, *Nature* 2024; mCRPC, *Genome Biology* 2026); ploidy-specific vulnerabilities (e.g. KIF18A) and HRD/PARP are therapeutic targets.
- **Prior art (checked 2026-09-24):** general biomedical agents (Biomni), cohort-analytics agents (AI-HOPE, AutoBA), and point-mutation interpretation agents (OLIVE) exist. No agent was found that specialises in chromosomal/structural instability, evolutionary timing, and resistance reasoning. Recent reviews list multi-omics reasoning agents as open future work.
- **Differentiators:** domain specialisation; evidence grounding with freshness rules; reference-cohort context; local-first confidentiality; ancestry awareness.

## 3. Goals and non-goals

### Goals (v1)
1. Accept pre-called tumour genomic files and produce a validated instability/evolution profile.
2. Generate a plain-language, fully cited report with reference-cohort comparison, framed as research hypotheses with evidence levels.
3. Provide a report-anchored chat that can explain, re-run tools, and teach.
4. Keep raw genomic data on the user's machine; make every outbound datum visible and auditable.
5. Learn over time through reviewed memory and a dated, curated evidence store — without ever altering computed results.
6. Demonstrate correctness through a published-concordance and agent-evaluation suite that gates every change.

### Non-goals (v1)
- Clinical decision support, treatment recommendations, or regulatory certification.
- Processing raw reads (FASTQ/BAM), gene-panel data, or multiple samples per patient.
- Multi-user deployment, accounts, or a hosted service.
- Training or fine-tuning an LLM.

## 4. Users

**v1 primary user:** wet-lab cancer biologist or PhD student with WGS/WES tumour–normal results from a sequencing core or pipeline, limited bioinformatics skill, unpublished and often patient-derived data.

**Future users (same core):** clinicians / molecular tumour boards; biotech/pharma (trial enrichment, target discovery); sequencing core facilities.

**Curator (Harrison):** approves evidence items and shared memory; owns the gold-standard evaluation set.

## 5. Architecture

Approach: **a single agent over a deterministic analysis core** (chosen over a fixed pipeline, which isn't agentic, and a multi-agent system, which is harder to validate). Clean boundaries allow later splitting into specialist agents and plugging in new modules.

```
 Browser UI (localhost only) ── upload files + cancer type (+ optional ancestry)
          │
 ┌────────▼──────────────── User's machine ──────────────────────────────────┐
 │ 1 INPUT & CAPABILITY   validate · detect format/caller/build · liftover    │
 │                        → TumourProfile + CapabilityReport                  │
 │ 2 ANALYSIS CORE        deterministic, versioned tools → results.json       │
 │ 3 REFERENCE COHORTS    precomputed distributions per cancer type           │
 │ 4 AGENT                plan → retrieve → draft → verify → present          │
 │      ├── 5 EVIDENCE STORE (dated, versioned, curated)                      │
 │      └── 6 MEMORY (MEMORY.md + one file per entry; reviewed writes)        │
 │ 7 EGRESS GATE          the only path out; allowlisted summaries + audit    │
 └────────┬───────────────────────────────────────────────────────────────────┘
          ▼ derived summaries only
      LLM provider (Claude API)  — or local open-weight model in Offline mode
 8 EVALUATION HARNESS: concordance + agent evals; regression gate on every change
```

### 5.1 Technology choices
| Concern | Choice | Rationale |
|---|---|---|
| Core language | Python 3.12 | LLM/agent ecosystem; typed with `mypy --strict` |
| Science tools | R (≥4.4) and Python packages, invoked as isolated subprocesses | Best-in-class methods live in R |
| Environments | **pixi** (conda-forge + bioconda), lockfile committed; environments detached outside the repo | One tool for Python + R; reproducible; avoids syncing envs to OneDrive |
| Dev platform | WSL2 (Ubuntu) | Bioinformatics tooling targets Linux |
| Backend | FastAPI, bound to `127.0.0.1` | Typed, async, simple |
| Frontend | React + TypeScript (Vite) | Rich report + anchored chat |
| Storage | SQLite with SQLCipher (projects, results index, evidence, audit log); memory as Markdown files | Local, encrypted, inspectable |
| LLM | Anthropic SDK behind a `ModelAdapter` interface; defaults `claude-opus-5-5` (reasoning/report) and `claude-haiku-4-5-20251001` (claim extraction/verification), configurable | Swappable; offline mode via local open-weight model later |
| Tool interface | Internal tool contract designed to be exposable as an **MCP server** | Future interoperability (see §12) |

### 5.2 Data locations
- **Repository (code, docs):** `C:\Users\Harry\OneDrive\Desktop\ideas\onca`.
- **All genomic data, app data, databases, memory, and pixi environments: outside OneDrive** (default `~/onca-data` in WSL; configurable). `.gitignore` blocks common genomic formats (`*.vcf*`, `*.bam`, `*.seg`, `*.bedpe`, etc.) and a CI check fails if any are committed.

## 6. Components

### 6.1 Input & capability check
- **Accepted inputs:** somatic SNV/indel VCF (with read counts for timing); SV VCF or BEDPE; copy-number segments (total, and allele-specific where available) from ASCAT, FACETS, PURPLE, Battenberg, CNVkit, or generic SEG; optional purity/ploidy; cancer type (required); ancestry (optional, self-reported or supplied).
- **Assumption:** WGS or WES with matched tumour–normal. Tumour-only input is accepted with a prominent limitation notice.
- **Normalisation:** detect genome build (GRCh37/GRCh38) and lift over to GRCh38 internally; detect source caller and map to a canonical schema; validate chromosome naming, coordinate sanity, sex chromosomes.
- **Capability report:** a machine-readable matrix of which analyses are possible with the supplied inputs, rendered in plain language (“add your SNV VCF to unlock clonal timing”). Analyses are never silently skipped.
- **Output:** `TumourProfile` (canonical, typed) + `CapabilityReport`.

### 6.2 Analysis core — tool contract
Every tool implements:
```
name, version, citation
requires: set[InputField]
run(profile, params) -> ToolResult
ToolResult: status (ok | skipped | failed), reason, data (JSON, schema-validated),
            summary (one plain-language sentence), qc_flags[], figures[],
            provenance (tool + dependency versions, params, input hashes, runtime)
```
Tools are deterministic: identical inputs and versions produce identical outputs. Each runs in its pinned environment as a subprocess with a timeout.

### 6.3 Analysis core — v1 tools
| Tool | Method | Requires | Key outputs |
|---|---|---|---|
| Purity / ploidy / WGD | Caller-provided purity/ploidy where present; WGD by Bielski 2018 criterion (major CN ≥2 over >50% of autosomal genome) | Allele-specific CN | purity, ploidy, WGD status, fraction genome altered |
| CIN signatures | Pluggable back-ends behind one contract: **Drews 2022** (CINSignatureQuantification; academic non-commercial licence — not bundled, installed onto the user's machine for academic users) and **Steele 2022 / COSMIC CN signatures** via SigProfilerAssignment (BSD; commercially safe; M2) | Absolute CN segments | signature activities, putative aetiologies (from evidence store), drug-response associations |
| HRD score | scarHRD (LOH + TAI + LST) | Allele-specific CN | HRD sum score and components |
| SV complexity / chromothripsis | ShatterSeek | SVs + CN | per-chromosome chromothripsis calls with confidence tier |
| ecDNA candidates | Rule-based: focal high-level amplification relative to ploidy, segment size, SV support pattern | CN (+ SVs) | candidate regions/genes; always labelled “candidate — confirmation requires BAM-level analysis” |
| Mutational signatures | SigProfilerAssignment (COSMIC SBS/ID reference, version pinned) | SNV/indel VCF | signature exposures (e.g. APOBEC, HRD-associated, therapy-associated) |
| Clonal timing | MutationTimeR | VCF with read counts + allele-specific CN + purity | clonal/subclonal fractions; early/late relative to gains; WGD timing |
| Driver annotation | IntOGen driver lists + CIViC | VCF and/or CN | driver alterations with CIViC evidence links |

**Definitions added 2026-12-24** (in the code from the start, missing from the table above; nothing in the code changes):

- **Fraction genome altered:** the share of the autosomal length covered by segments where the rounded copy number differs from the baseline, `round(ploidy)`. Exact halves round to the even number (2.5 to 2, 3.5 to 4), for both the copy number and the ploidy.
- **WGD, "major CN ≥2":** a segment counts when its major copy number is 1.5 or more (`wgd.counted_major_cn`), which is 2 or more after rounding. For whole-number input the two are the same. For fractional input they are not, and Onca's WGD call has only been validated on whole-number copy number. The share is taken over the autosomal length with known alleles.

v1 uses **open** resources. **OncoKB** and the **COSMIC Cancer Gene Census** are to be added when commercial licences are feasible (OncoKB: annual fee based on company size/use or report volume; free for registered academic research).

### 6.4 Reference cohorts
- Precomputed per-cancer-type distributions of every tool output (ploidy, WGD rate, CX activities, HRD score, SV burden, chromothripsis rate, etc.) from TCGA and PCAWG, using the latest harmonised release; versioned; **no age cutoff** on cohort data.
- The report places the user's tumour on the distribution (percentile + plot) for its cancer type and pan-cancer.
- **Ancestry flag:** reference-cohort ancestry composition is recorded; when the user's sample is from an under-represented group, the report states that comparisons may be biased.
- **To verify in M1:** open-access availability of allele-specific CN for TCGA (GDC) versus fallback to PCAWG consensus CN and published supplementary data (e.g. Drews 2022).

### 6.5 Agent
**Per-analysis loop:**
1. **Read** `results.json`, `CapabilityReport`, cancer type, ancestry flag, reference percentiles.
2. **Plan** follow-up checks from rules plus reasoning (e.g. WGD + driver gain → check relative timing; focal MYC amplification → inspect ecDNA pattern). Follow-ups may only invoke registered tools.
3. **Retrieve** evidence items matching the tumour's features (gene, event, signature, cancer type) and relevant memory entries.
4. **Draft** the report as structured claims, each carrying citations to `tool_result` IDs or `evidence` IDs.
5. **Verify** (§6.8 guardrails). Unsupported claims are removed or marked as speculation.
6. **Present**.

**Report structure:** plain-language summary; genome state; evolutionary history; vulnerabilities & resistance risk (explicitly *research hypotheses*, with evidence level and year); reference comparison; caveats (data limitations, ancestry); methods.

### 6.6 Report-anchored chat
- Side panel beside the report; users click any section, number, or figure to ask about it.
- The agent may re-run tools with different parameters or subsets (e.g. “only chromosome 8”, “what if purity were 40%?”, “compare to TCGA prostate only”) and show results.
- All answers pass the same guardrails as the report.
- **Pin to report:** a useful answer can be added to the report with its provenance.
- **Teach-me mode:** every term is expandable; “explain as if I'm new to genomics” works anywhere.

### 6.7 Evidence store
- **EvidenceItem:** `id, claim, source (PMID | CIViC ID | DOI), evidence_level, cancer_types[], features[] (genes, events, signatures), published_date, retrieved_date, source_version, kind (interpretive | methods | foundational), status (candidate | active | superseded), superseded_by`.
- **Ingestion:** CIViC pulled per release; scheduled targeted PubMed queries produce **candidate** items; the **curator approves** before items become active.
- **Freshness rules:**
  - Interpretive evidence (prognosis, drug response, resistance): **8-year window by default**; lab-configurable to be stricter.
  - Methods/tool citations: exempt.
  - Foundational items: curator-designated; citable beyond the window only if not contradicted by newer evidence, and visibly labelled.
  - Newer evidence takes precedence; conflicts are shown, not hidden; aged-out items become `superseded`, never deleted (past reports remain auditable).
- **Retrieval:** structured feature matching first (gene/event/signature/cancer type), SQLite FTS5 for text; embeddings optional later.

### 6.8 Guardrails (claim grounding)
- Every report and chat claim must cite ≥1 `tool_result` or active `evidence` item.
- **Deterministic check:** every number in generated text must match a value in `results.json` or reference data (tolerance defined per field).
- **LLM check:** a separate verification pass confirms each claim is supported by its citations.
- **Policy rules:** no clinical or treatment recommendations; therapy associations are phrased as research hypotheses with evidence level; “unknown / cannot be determined from these inputs” is a valid and expected answer.
- **Freshness enforcement:** interpretive citations outside the window are rejected unless foundational.

### 6.9 Memory
- **Format:** `MEMORY.md` index + one Markdown file per entry, frontmatter: `type (lesson | preference | correction | context), scope (lab | shared), created, last_validated, source, status (active | archived)`.
- **Write path:** the agent *proposes* entries (after user feedback or detected patterns); the user approves in the UI. No silent writes.
- **Scopes:** lab memory is private and local. Shared memory is curated by the curator and shipped with releases. Nothing leaves a lab without explicit opt-in and de-identification.
- **Freshness:** stale entries (past a validation interval) are re-checked; contradicted entries are archived.
- **Hard rule:** memory may change workflow, explanation and presentation; it can **never** change tool outputs or override evidence.

### 6.10 Security & confidentiality
**Threat model:** unpublished, frequently patient-derived human genomic data (sensitive health information under the Australian Privacy Act/APPs, HIPAA, GDPR; frequently constrained by ethics approvals). Germline data is identifying.

Controls:
1. **Local-first:** files, analysis, reports and lab memory stay on the user's machine; server binds to `127.0.0.1` only; no Onca-operated servers in v1.
2. **Egress gate:** the sole path for outbound data. Outbound payloads are built from **typed, allowlisted summary models** (structural allowlist, not text scrubbing). Never sent: raw files, germline variants, VCF headers, file paths, real sample identifiers (pseudonymised), free-text notes. A preview of each outbound payload is available; every payload is written to a local audit log.
3. **Provider configuration:** API terms under which customer data is not used for training; zero-data-retention where available to the customer. **Offline mode** (local model) for labs that permit no external calls.
4. **Storage:** SQLCipher-encrypted database; API key in the OS keychain; memory files under the app-data directory, with the app checking for and recommending OS full-disk encryption; one-click deletion of a project and its derived memory.
5. **Prompt-injection defence:** file contents and literature are treated strictly as data; VCF free-text fields sanitised; evidence only active after curation.
6. **Shared-memory opt-in** with de-identification.
7. **Supply chain:** pinned, checksummed dependencies via the pixi lockfile.

**User-facing transparency (required):**
- First-run confidentiality screen stating precisely what stays local, what is sent, that data is not used for training, the audit log, and deletion; choice of Standard or Offline mode.
- Persistent header privacy badge (e.g. “Local · Standard mode”) opening a live data-flow view and the audit log.
- Confidentiality footer on every exported report.
- Wording promises only what the software enforces; it does not make blanket guarantees about actions outside the app.

**Deferred:** multi-user lab server (requires authentication and roles); formal certifications (ISO 27001, HIPAA BAA, TGA/FDA) when commercially necessary.

### 6.11 User interface
1. **First-run:** confidentiality screen, mode selection, API key setup (stored in keychain).
2. **Projects home:** list of analyses; a preloaded **TCGA demo tumour** so a new user sees a complete report within a minute.
3. **New-analysis wizard:** drag-and-drop files → auto-detect type/build/caller → capability checklist → cancer type (+ optional ancestry) → run with per-tool progress.
4. **Report view:** sections with figures (genome-wide CN plot, signature charts, timing plot, reference percentile plots), evidence badges (level + year) with source links, highlighted caveats; chat panel on the right.
5. **Memory & evidence:** review proposed memory entries; curator mode for evidence candidates.
6. **Export:** HTML/PDF report, **auto-generated methods paragraph** (tool versions, parameters, citations), and a provenance bundle (`results.json`, versions, audit-log excerpt).

### 6.12 Installation
Single-step install that provisions Python and R together (pixi-based bundle preferred; Docker offered as an alternative where institutional policy permits). Users never install R packages manually.

### 6.13 Improvement loop (how Onca gets better without collecting data)
The LLM's weights are never trained; improvement accrues in Onca's own layers, which are detached from user data:
- **Lesson contributions (opt-in):** a “contribute lesson” action lets a lab send a *method-level, de-identified* lesson (text only, e.g. “PURPLE ploidy unreliable below 20% purity”). The user previews exactly what is sent; it passes the egress gate; the curator reviews before it enters shared memory. No genomic data, results, or identifiers are ever included.
- **Failures become tests:** every confirmed mistake (from curator review, user corrections, or contributed lessons) is added to the evaluation suite so it can never silently recur.
- **Curated growth:** evidence store, agent rules/instructions, and reference cohorts are updated each release.
- **Release notes of learning:** each release lists what Onca learned (new lessons, evidence, tests), supporting the “gets smarter without seeing your data” proposition.
- Improvement is effort-driven (curation + opt-in contributions), not passive; this is the product's defensible, hard-to-replicate asset.

## 7. Data model (core types)
- `TumourProfile` — canonical inputs (segments, SVs, variants, purity/ploidy, metadata), genome build, pseudonymous sample ID, input hashes.
- `CapabilityReport` — per-tool feasible/infeasible with reason and remedy.
- `ToolResult` — per §6.2.
- `ReferenceDistribution` — per cohort/cancer type/feature; version.
- `Claim` — text, citations[], kind (fact | hypothesis | caveat), verification status.
- `Report` — sections of claims + figures + methods + confidentiality footer.
- `EvidenceItem` — per §6.7.
- `MemoryEntry` — per §6.9.
- `OutboundPayload` — allowlisted summary fields only; `AuditRecord` — timestamp, destination, payload hash and content.

## 8. Evaluation & testing
1. **Tool tests:** unit tests on synthetic inputs and edge cases (empty chromosomes, low purity, GRCh37/38, sex chromosomes, malformed files).
2. **Published-concordance tests** on TCGA/PCAWG, each with a documented pass threshold set before running:
   - ploidy/WGD vs ASCAT / PCAWG consensus calls;
   - CX signature activities vs Drews 2022 published activities;
   - chromothripsis vs PCAWG ShatterSeek calls;
   - clonal timing vs PCAWG MutationTimeR outputs;
   - HRD vs published scarHRD scores.
3. **Agent evaluations** on a gold set of ~50 TCGA/PCAWG tumours with curator-written key findings:
   numeric accuracy (target 100%); grounding rate (target 100%); key-finding recall; zero forbidden claims; freshness compliance; appropriate uncertainty on capability-limited inputs.
4. **Chat evaluations:** question bank including adversarial cases (treatment-advice requests, germline-extraction attempts, prompt injection embedded in VCF fields).
5. **Security tests:** canary strings (fake germline variants, sample IDs, file paths) planted in fixtures; tests assert none ever appears in any `OutboundPayload` or audit record.
6. **Regression gate:** the full suite runs in CI on any change to tools, evidence, memory, prompts or models; merges blocked on regression.
7. **LLM-as-judge** is calibrated against curator ratings on a sample before being trusted.

## 9. Engineering standards (professional grade)
- Test-driven development; unit, integration, concordance and evaluation layers.
- `mypy --strict`, `ruff` lint/format; TypeScript strict mode; ESLint.
- CI (GitHub Actions): lint, types, tests, concordance subset, eval subset, genomic-file-commit check, dependency audit.
- Pinned, locked environments (pixi lockfile); reproducible builds.
- Semantic versioning; changelog; every report records the Onca version and all tool versions.
- Code review on every change; documentation for users (quick-start, interpretation guide) and developers (architecture, tool-authoring guide).
- Licensing review for every dependency and data source before release.

## 10. Milestones

### M1 — Thin slice (target ~6–8 weeks part-time)
Copy-number segments only, end to end:
- Repo, pixi environments (Python + R), CI skeleton, WSL2 dev setup.
- Input check for CN segments (ASCAT/FACETS/PURPLE/generic) + capability report.
- Tools: purity/ploidy/WGD; CIN signatures.
- Reference cohort: distributions for ≥3 cancer types for these features (source verified per §6.4).
- Agent report with claim grounding and deterministic number check.
- Report-anchored chat (explain + re-run with parameters).
- Egress gate with audit log and canary tests.
- Minimal UI: wizard, report view with chat, privacy badge, first-run confidentiality screen.
- TCGA demo tumour; concordance tests for ploidy/WGD and CX signatures.
- **Exit criteria:** concordance thresholds met; 100% grounding and numeric accuracy on the M1 gold subset; canary tests pass; a non-expert can go from files to report unaided.

### M2 — Full analysis core
SNV/indel and SV inputs; Steele/COSMIC CN-signature back-end (commercially licensable path); HRD, ShatterSeek, ecDNA candidates, SigProfilerAssignment, MutationTimeR, driver annotation; remaining concordance tests; genome-build liftover.

### M3 — Knowledge and learning
Evidence store with CIViC ingestion, PubMed candidate pipeline, curator mode, freshness rules; memory system with proposal/approval flow; LLM verification pass; full agent and chat evaluation suites; ancestry flag.

### M4 — Productisation
Methods/provenance export, teach-me mode polish, PDF export, installer, offline mode, user documentation, security review, first release to pilot labs. User interviews (5–10 researchers / core facility managers) run in parallel from M1.

## 11. Risks
| Risk | Mitigation |
|---|---|
| Single-sample resistance forecasting is scientifically weak | Frame as hypotheses with evidence levels; prioritise multi-sample (v2) |
| Low academic willingness to pay | Open-core: free academic, paid commercial/lab-server/support; target biotech, pharma, core facilities |
| Many labs have panel data, not WGS/WES | Panel adapter on roadmap; validate demand in user interviews |
| Fast followers (general agents, large vendors) | Depth: curated evidence, validated evals, trust, speed |
| R tool fragility and maintenance | Pinned environments, concordance tests, subprocess isolation |
| Evidence-curation workload | Candidate pipeline + curator approval; later partial automation |
| Hallucinated or stale claims | Grounding guardrails, freshness rules, regression gate |
| Data leakage | Local-first, structural egress allowlist, canary tests, audit log, offline mode |
| Solo, beginner-developer execution | Thin-slice-first milestones; strict tests; AI-assisted development with explanation |

## 12. Roadmap beyond v1
- **v2:** multi-sample per patient (primary vs relapse, multi-region) for genuine resistance forecasting; shared lab server with authentication and roles.
- **Upstream pipeline:** FASTQ/BAM → calls, enabling true ecDNA detection (AmpliconArchitect) and a fully streamlined workflow; gene-panel adapter.
- **Premium resources:** OncoKB, COSMIC Cancer Gene Census.
- **Interoperability:** expose the analysis core as an MCP server; consume external tools/APIs (e.g. Biomni tools, cBioPortal, GDC, DepMap, Ensembl) — every external call subject to the egress gate.
- **Cohort discovery mode:** research questions across public cohorts, reusing the same tools and knowledge.
- **Modules parked from ideation:** tumour microenvironment & immunotherapy response (deconvolution, spatial data; WGD↔immune evasion); agent as multimodal fusion layer (slide-to-instability, e.g. ecPath-style models).
- **User groups:** clinicians/tumour boards (requires regulatory pathway), biotech/pharma.
- Formal certifications when commercially necessary.

## 13. Open questions (to resolve during M1)
1. ~~Open-access source for TCGA allele-specific CN~~ — resolved: VanLoo-lab/ascat `ReleasedData` (TCGA SNP6, ASCAT v3, ~10.7k QC-passed cases; hg19 native, hg38 lifted over). Confirm data terms before shipping derived distributions.
5. Commercial licence for CINSignatureQuantification — Harrison to contact Cambridge Enterprise early.
2. Exact concordance thresholds per tool (set before running tests).
3. Packaging: pixi bundle vs Docker as the default installer on institutional Windows machines.
4. Offline-mode local model choice (deferred to M4).
