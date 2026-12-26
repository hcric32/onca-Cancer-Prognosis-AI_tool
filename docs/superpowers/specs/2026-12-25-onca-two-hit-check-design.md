# Onca: two-hit check for tumour suppressors (design)

Status: **approved by Harry on 2026-12-25**, taking the recommended answer to all six decisions in
§12, including the pass marks in §10. Written the same day, then revised after a builder check and a
science review (§13). Items marked **[Harry]** were those decisions; items marked *(call)* were
Claude's proposals, approved with the rest.

## 1. Intent and why

A tumour suppressor usually stops working only when both of its copies are hit. Onca sees copies
being lost, but not mutations in the copy that remains, so today it can only say "one copy lost".
This check joins the user's mutation file to the copy-number segments and says, gene by gene,
whether both copies appear to be hit.

**Purpose link:** Onca exists to relate copy-number changes to how a tumour arose and evolves. A
suppressor with both copies hit is stronger evidence that a loss mattered than the loss alone.

**Reader:** the scientist who supplied the data, who must be able to trace every answer.

## 2. Goals, non-goals, and what would make it a failure

Goals:
1. One answer per panel tumour suppressor, with the evidence behind it.
2. Show it in the report, analysis page, key findings and chat, and on the command line.
3. Use the mutation file already given with `--mutations` or the upload page.
4. Test it against open data with pass marks fixed beforehand (§10).

Non-goals: annotating raw calls; annotated VCF (later); inherited variants; promoter methylation;
structural variants; oncogenes; the comparison page; any change to subclonal evidence.

It fails, even if it runs, if it:
- shows "no hit found" where Onca could not have seen a hit;
- calls two mutations on the same copy "two hits";
- says or hints at prognosis, diagnosis or treatment.

## 3. What Onca does today

- `src/onca/ingest/mutations.py` keeps only autosomal single-base changes with read counts. It
  drops indels, chromosome X, and the gene and effect columns. Frameshifts, a main way to break a
  suppressor, are therefore lost. Its output must stay exactly as it is for subclonal evidence.
- `src/onca/tools/gene_cn.py` calls `deep_deletion` when any segment over the gene is below 0.5
  copies. **That call is not validated:** it failed its check against GISTIC (kappa 0.286, bar 0.40;
  `validation_status.json`). Its `loss` is relative to ploidy, so it does not mean an allele is gone.
- `src/onca/tools/loh.py` defines LOH as minor copy number below 0.5 with total at least 0.5. Whole-arm
  LOH agrees with ABSOLUTE (kappa 0.95); LOH at single genes has not been checked.
- `src/onca/data/gene_panel_v1.1.tsv` has 196 tumour suppressors: 185 autosomal, 11 on X. It lacks
  some known ones, including KEAP1, PALB2, PTCH1, TSC1 and TSC2. The page must say that the panel
  is not every tumour suppressor. Changing the panel is outside this work.

## 4. Approaches

**A. Its own step beside subclonal evidence (recommended; [Harry] to pick).** A second reader takes
the gene, effect and label columns from the same file. A new module gives the answers, which are
saved as a new optional block in `results.json`. Existing results do not change. Cost: the file is
read twice, and one more block has to be wired to each surface.

**B. A new tool in the tool registry.** It would appear everywhere tools do. But tools receive only
the copy-number profile, so every tool's interface would have to accept mutations, and chat
re-runs and evidence rebuilding, which have no mutation file, would break or need exceptions.

**C. Extend the gene copy-number tool.** Fewest new parts. But it would change saved gene results and
their validation labels, some of which have passed checks.

A is recommended because it leaves checked results alone and follows a pattern Onca already uses.

## 5. Reading the mutation file

MAF only. With a VCF, subclonal evidence works as now and this block says it needs a MAF.

**Columns.** Needed: `Hugo_Symbol`, `Variant_Classification`, and the position and allele columns
Onca already needs. Used if present: `CLIN_SIG`, `hotspot`, `HGVSp_Short`, `SIFT`, `PolyPhen`,
`FILTER`, read counts. Sample choice, genome build and damaged files follow the existing reader. A
file it refuses is still refused as a whole *(call)*. Read counts therefore stay required for the
file; a single row without them is still used here.

**Breaking mutations:** `Nonsense_Mutation`, `Frame_Shift_Del`, `Frame_Shift_Ins`, `Splice_Site`,
`Translation_Start_Site` *(call)*.

**Changes that need a trusted label:** `Missense_Mutation`; and `In_Frame_Del`, `In_Frame_Ins`,
`Nonstop_Mutation` *(call: treated like missense)*. Everything else, such as silent or intron
changes, is ignored.

**Trusted label:** ClinVar says pathogenic or likely pathogenic with no conflict, or `hotspot` is
`Y`. Split `CLIN_SIG` on `;`, `,`, `/` and `&`, and compare whole terms, so that
`conflicting_interpretations_of_pathogenicity` is never read as "pathogenic". A term containing
"conflicting" or "benign" is a conflict, and the change is then uncertain even at a hotspot.
- `uncertain_significance` beside `pathogenic`: draft rule is that ClinVar alone is then not enough,
  but a hotspot still counts. **[Harry]** This affects 7 of the 22 otherwise clean ClinVar labels on
  missense changes in the 60 local GDC files.
- The conflict rule is for changes that need a label. A breaking mutation counts whatever ClinVar
  says, unless its only ClinVar terms are benign or likely benign; then it is uncertain *(call)*.
- SIFT and PolyPhen are shown when present and never change an answer.

**Known weakness of the ClinVar column.** VEP options documentation: `--clin_sig_allele` defaults
to 1, "allele-specific"; 0 gives "all known clinical significance values at the given locus". An
Ensembl mailing-list post says the option arrived in release 97 (2019). Older files, probably
including MC3, may carry a label that belongs to a different change at the same position. A MAF
seldom says which applies. Draft rule: use the label, name its source, and show the caution in §8.
**[Harry]** (The science adviser prefers that such a label never decides an answer on its own.)

**Gene names.** Files use older names. In MC3, five panel suppressors never appear under the panel's
name: TENT5C, CCN6, PRKN, AFDN and MRE11. (Breaking rows for the last three were found under
PARK2, MLLT4 and MRE11A.) A plain name match would report "no hit found" for all five. So a small
table of previous symbols, built by a script from HGNC with its date and source recorded, maps old
names to panel names. A name shared with a gene outside the panel is kept, since the position settles
it, unless both genes share a chromosome band *(added while building)*. A mapped name is used only when the position also falls in that gene's span,
with 5 kb either side *(call)*. A row naming a panel gene but lying outside that span is not used
and is counted in a note.

**Filtered rows.** Rows whose FILTER is not PASS, `.`, empty or NA are not used, as now. If such a
row would have counted as a hit, the gene's evidence says a filtered mutation was left out *(call)*.

**Details made exact before the checks were run.** The author of the independent recount listed the
places where this section and the next can be read in two ways. These lines settle them:
- A mutation is in the span if any part of it is, from start to end. A missing or impossible end
  is worked out from the length of the reference allele.
- The panel's own gene names match in any letter case; older names must match exactly.
- A passing row under an older name, on the gene's chromosome but outside the span, gives "can't
  tell", as one under the gene's own name does. On another chromosome it is ignored.
- A passing row with no gene symbol (empty, a placeholder, or only an Ensembl id) that lies inside a
  gene, without the 5 kb, also gives "can't tell" for that gene.
- Ignored effects are Silent, Intron, 3'UTR, 5'UTR, 3'Flank, 5'Flank, IGR, RNA, lincRNA and
  Splice_Region. Any other word outside the two lists above, or none, is an unknown effect.
  An ignored effect never gives "can't tell".
- A row that Onca cannot place or judge gives "can't tell" whatever its read counts.

## 6. The state of each gene

**Copy number**, from every segment overlapping the gene. The first matching row wins:

| State | Rule |
|---|---|
| deleted | total copy number < 0.5 over the whole gene |
| partly deleted | total < 0.5 over part of the gene |
| copy lost | LOH (minor < 0.5, total ≥ 0.5) over all or part of the gene |
| no copy lost | alleles known over the whole gene, no LOH |
| unknown | no segment, a gap inside the gene, or alleles missing |

- The 0.5 is fixed here. It does not follow a changed deep-deletion setting *(call)*: at 0.1, a gene
  with 0.3 copies would count as intact; at 1.0, one with 0.8 copies as gone.
- Copy-neutral LOH counts as a copy lost.
- If less than 80% of the covered genome has known alleles, no gene gets a LOH state, matching the
  limit Onca's LOH tool already uses.
  "Covered genome" is the summed length of all segments on chromosomes 1-22.
  Such a gene is "unknown" where LOH would have been called; "no copy lost" is still allowed where
  alleles are known over the whole gene *(made exact before the checks)*.
- Segment positions are 1-based and include both ends. One uncovered base is a gap *(made exact
  before the checks)*.
- A total near 1 without alleles implies a lost copy, but stays "unknown", as agreed with Harry.

**Mutations.** Group rows within 10 bases of each other as one event, since callers can split one
event *(call)*. The group is *counted* if any row in it is a breaking change or has a trusted label;
otherwise it is *uncertain*. A mutation in the 5 kb flank takes the state of the nearest gene end.

**Is every remaining copy mutated?** *(proposal, [Harry])* LOH can leave two or more copies of the
same parental chromosome. If the mutation came after that copy was duplicated, normal copies remain.
With purity `p`, total copies `T` and alternate-read share `f`, the average number of mutated copies
per tumour cell is `m = f × (p × T + 2 × (1 - p)) / p`. If the upper end of the 95% Wilson range of
`m / T` is below 0.75, the mutation is probably not on every remaining copy in every cell. One rule
thus covers both a later mutation and one in few cells. 0.75 is halfway between "one of two copies"
and "both". Example: purity 80%, two copies left; about 80% of reads if both are mutated, 40% if one
is. Without purity or read counts this is not tested, and the line says so.

Details settled while building: rows join an event when they start within 10 bases of the furthest end
so far. The estimate uses one row per event: the counted row with most reads, taken from those in the
LOH when any is. An event lies in the LOH
if one of its counted rows does (any row, if none is counted), judged at the row's start. When known
alleles cover under 80%, no mutation counts as lying in LOH. Chromosome X gets no estimate. Read counts
of 0 and 0 mean the depth is unknown; 0 alternate reads with some reference reads mean no support, and
the row is not used.

## 7. The answers

Chromosome X is handled first: always "can't tell", with any mutation shown, and "no copy of the
gene detected" where it is deleted. For other genes the first matching row wins.

| # | Answer | When |
|---|---|---|
| 1 | Two hits | deleted |
| 2 | Two hits, likely | partly deleted *(call)*; or copy lost and a counted mutation inside the LOH, unless the test above says some remaining copies are normal |
| 3 | Possible | copy lost and a counted mutation, but not row 2 (outside the LOH, or some copies look normal); or two or more counted mutations without a known lost copy |
| 4 | Uncertain | would be answer 2 or 3 if every uncertain change in the gene were damaging |
| 5 | Can't tell | the inputs could not have shown a second hit (below) |
| 6 | One hit | copy lost, or one counted mutation |
| 7 | No hit found | none of the above; a lone uncertain change is shown beside it |

Answer 4 is narrower than "any missense is uncertain" *(call)*: a lone uncertain change cannot make
two hits, so it does not fill the main list.

**Can't tell** applies when answers 1-4 do not, and any of these holds:
- copy-number state unknown;
- no mutation file, a VCF, or a MAF without gene and effect columns;
- the assay is `panel` and the file has no row for the gene, because the panel may not cover it
  *(call)*. For `not_stated`, a caution says that uncovered genes cannot be recognised;
- no row for the sample passed the filters *(added while building)*;
- the gene has a passing mutation Onca could not place or judge, such as an unknown effect word or a
  position outside the gene *(added while building)*;
- the input-quality check fails, and the answer would have been "no hit found" *(call)*.

A "can't tell" gene still shows any single hit that was seen, for example "at least one hit".

**Why "likely".** One short-read sample rarely proves that both hits are in the same cells and that
no normal copy remains. Two mutations may be on one copy, hence "possible".

## 8. What the reader sees

Heading: **Tumour suppressors: are both copies hit?** Each answer carries its own status (§10).
Answers 1-4 are listed in full. "One hit" is one folded line. "No hit found" and "can't tell" are
counts that open to show genes, and "can't tell" is grouped by reason. Without a file, deleted and
partly deleted genes still show, with "add an annotated MAF to check the other genes".

Each listed gene shows the copy-number segment and its values, including how many copies remain;
mutation class, protein change and reads; the label's source; and, one level down, segment ids and
genomic positions. For LOH without a mutation: "One parental copy lost; {n} copies of the other
remain; no counted mutation found."

Fixed sentences, held in one wording module as `subclonal_display.py` does:
- "Inherited mutations are usually not in a tumour mutation file, and gene silencing is not
  checked, so 'one hit' does not mean the other copy works."
- "Small deletions, rearrangements and poorly covered regions can be missed."
- "Onca checks {n} tumour suppressors in its panel, not every known one."
- "'Likely' means that no copy of part of the gene was detected, or that a copy is lost and a mutation
  expected or labelled as damaging, or labelled as a hotspot, was found. It does not prove that no
  working copy remains." (Corrected twice while building: the first wording was false for partly
  deleted genes, the second for genes with only a hotspot label.)
- "'Two hits' rests on Onca's deep-deletion call, which did not pass its check against GISTIC. 'Two
  hits, likely' has not been tested yet. The other answers carry no label; that does not mean they are
  validated." *(added while building; since the checks of 2026-12-27 the middle sentence says that
  'two hits, likely' did not pass all of its checks, and
  a further sentence states the one validated case, TP53 with one copy left in whole genomes)*
- "A gene listed here is not shown to have driven this tumour. One large deletion can remove several
  neighbouring genes, and a tumour with many mutations can have hits by chance." *(added while
  building)*
- "For some tumour suppressors one altered copy can matter; Onca does not judge this."
- "Onca cannot assess diagnosis, prognosis or treatment from this."
- When a ClinVar label decided an answer: "ClinVar labels come from your file. In files made with
  older annotation software, a label can belong to a different change at the same position."

*(Settled while building.)* The key findings appear on the analysis page only: the report allows each
changed gene in one finding entry, and keeps its own two-hit section instead. A list of more than 25
genes starts closed, one click from being shown in full.

Key findings: separate entries for "two hits" and "two hits, likely", or none. The existing QC
warnings appear beside the block, including that deep deletions may be missed at low purity.

## 9. Saving, chat and privacy

- `results.json` gains optional `two_hit`; `None` means an older analysis. The block records its own
  state: computed with a file, computed without a usable file, or not recomputed. (Copying the
  subclonal test, `mutations_given is None`, would mislabel files saved this month.) The committed
  schema is regenerated, and old files must still load.
- Chat re-runs have no mutation file: the whole block says "not recomputed", including deletions.
- Sent to the AI model: gene names, answers, copy-number state, mutation class and label source, and
  which genes had a mutation left out by the file's FILTER, or one that Onca could not place or judge *(added 2026-12-27, agreed with Harry)*. Not
  sent: genomic positions, bases, protein change, read counts or file names. A test inspects the
  actual request for this.
- Chat needs three small changes in `src/onca/agent/grounding.py`: `twohit:` added to
  `LINK_VALUE_PREFIXES`; the answer always inserted as a value, because "Two hits" typed by the
  model is removed as a number word; and the model told to write "labelled as damaging by ClinVar",
  because "pathogenic" and "benign" are blocked words. **The filters are not loosened.**
- Exports and logs treat mutation details as private tumour data, as they do now for SNVs.

## 10. How it will be tested (pre-registered; marks are [Harry]'s to approve)

**Data on disk:** MC3 mutations and ABSOLUTE allele-specific copy number, and the ASCAT segments
behind Onca's reference. 8,789 tumours have PASS mutations and an ABSOLUTE purity. **No
gene-level comparison of mutations with copy loss has been made, so no two-hit result has been
seen.** (Corrected 2026-12-25: this said the two had never been joined. MC3 mutations were joined
with ASCAT copy number earlier, to time gains, without gene names or effects.) Tumours with no PASS mutation are
excluded, because many are amplified-DNA samples whose mutations were all filtered. The 479 with
over 1,000 mutations are left out of H2, H4 and H5, leaving 8,310.

**What each answer's status can rest on:**
- *Two hits* follows `gene_cn.deep_deletion`, so it stays **not validated** whatever happens here.
- *Two hits, likely* can become validated if H1-H5 all pass, but only for exome input with an
  allele-specific array. Other input shows the existing "outside validation" flag. Partly deleted
  genes stay not validated.
- An answer decided by a hotspot alone stays not validated: MC3 has no hotspot column.
- *(Added while building, each stricter.)* "Likely" also stays not validated when it rests on a ClinVar
  label alone, when the mutated-copy estimate could not be run, when the input-quality check fails, or
  when the copy number is not in an ASCAT format.
- The other answers describe what was found and carry no "validated" badge.

| Check | Question | Proposed mark |
|---|---|---|
| H1 recount | Does separate code, written from §5-7 without importing Onca's, give the same answer? | ≥ 99.9% of tumour-gene pairs, every difference explained |
| H2 TP53 | Of tumours with a breaking TP53 mutation (1,023) and known alleles, how many are "likely"? And is that well above 17p LOH in TP53-unmutated tumours of the same cancer type and purity? | ≥ 75% likely; and at least 30 points above the comparison group |
| H3 repeatability | With ASCAT and then ABSOLUTE copy number, do genes with a counted mutation get the same "likely or not" result? | Cohen's kappa ≥ 0.70 |
| H4 enrichment | In TP53, RB1, PTEN, APC, VHL, NF1, SMAD4 and BAP1, is LOH commoner with a breaking mutation than without? | Mantel-Haenszel odds ratio > 1, one-sided p < 0.001, in ≥ 6 of 8 |
| H5 control | Over all 185 autosomal suppressors, do silent mutations show no such link? Tumours with a counted mutation in the same gene are left out. | upper 95% limit of the pooled odds ratio ≤ 1.25, with ≥ 1,000 pairs |

- H4 and H5 are stratified by cancer type, purity third and mutation-count third, since low purity
  hides both mutations and LOH.
- H2's background: Donehower 2019 reports second-allele loss in more than 91% of TP53-mutant TCGA
  cancers. That includes a second mutation, which Onca calls "possible", and uses other callers.
- H3's kappa bar is the one already used for whole-arm LOH. Both callers may start from the same
  arrays, so H3 shows repeatability, not correctness.
- H4 allows two genes to fail because PTEN and APC are often hit by two mutations instead of LOH.
- Reported without a mark: every answer's count per gene; the 0.75 rule at 0.65 and 0.85; and results
  with and without ClinVar-only labels.
- Breaking mutations drive H2 and H4, so decision 4 in §12 does not change them.

All five use TCGA, where these patterns were first described. A pass means Onca reproduces known
biology repeatably. It does not measure accuracy in one new tumour. A failure is reported and the
status stays "not validated".

Unit tests cover each row of §7 and each reason for "can't tell", plus old gene names, conflicting
labels, split rows, partial LOH, mutated-copy estimates, genome doubling (4 to 3 copies with both
alleles present is not a copy lost), and unchanged subclonal output for the same file.

## 11. Build order and what is left to the builder

Order: reader and name table; answers; saving; command line and report; page and key findings;
chat; tests on real data. Built with Onca's agents, one task at a time. The label starts as "not
validated". Module names, layout details and test arrangement are the builder's choice.

## 12. Decisions for Harry (all settled 2026-12-25: the recommended answers)

1. **Approach** (§4). Recommended: A, its own step beside subclonal evidence.
2. **Mutated copies** (§6). Recommended: use the purity-based test, so "likely" becomes "possible"
   when normal copies seem to remain. Alternative: show the reads only.
3. **ClinVar "uncertain" beside "pathogenic"** (§5). Recommended: count it only at a
   hotspot. Stricter: treat it as a conflict, which overrides hotspots. Looser: count it.
4. **ClinVar labels in older files** (§5). Recommended: count them, with a caution. Stricter: a
   ClinVar-only label gives "uncertain" unless the hotspot column agrees.
5. **Part of a gene deleted** (§7). Recommended: "two hits, likely" instead of "two hits".
6. **Pass marks** (§10).

## 13. What the reviews changed

- Deep deletion was treated as the most certain answer although that call failed its own check. Each
  answer now has its own status.
- LOH plus a mutation can leave normal copies: §6 now estimates this.
- Chromosome X, two uncertain changes, split events, flanking mutations and a changed deletion
  setting gave wrong or unclear answers. Fixed in §6-7.
- H2 had no comparison group, H4 and H5 ignored purity and mutation burden, and H5 could pass with
  too little data. Fixed in §10.
- Chat would have removed correct sentences. Fixed in §9.
- Not adopted: scoring "one hit" and "no hit found". No open data gives the truth for those.

## Sources

- Donehower 2019, Cell Reports, [doi](https://doi.org/10.1016/j.celrep.2019.07.001) (abstract, via PubMed).
- Zucker 2025, Cell, [doi](https://doi.org/10.1016/j.cell.2024.11.010) (abstract, via PubMed): in
  48,179 patients, some suppressors are mostly hit in one copy only, so "one hit" can matter.
- [VEP options](https://jun2026.archive.ensembl.org/info/docs/tools/vep/script/vep_options.html);
  [Ensembl list, 2019](https://lists.ensembl.org/pipermail/dev_ensembl.org/2019-June/008362.html) (search summary only).
