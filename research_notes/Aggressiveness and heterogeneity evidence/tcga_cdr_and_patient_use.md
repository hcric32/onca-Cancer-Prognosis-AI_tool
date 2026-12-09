# Notes: TCGA-CDR check feasibility and patient-use rules (2026-12-09)

## TCGA-CDR (Liu et al. 2018 Cell; DOI 10.1016/j.cell.2018.02.052; PMID 29625055)

Full text read via PubMed Central (PMC6066282) [V]. Table 3 copied to `raw/liu2018_table3.tsv`.

- 11,160 patients, 33 types, four endpoints: OS, PFI, DFI, DSS (DSS approximated for most types) [V].
- Median follow-up 22.1 months overall; GBM and LAML ~12 months, KICH ~48 months [V].
- "we recommend use of all four endpoints without reservation for 13 of the 33 cancer types" (BLCA, CESC,
  COAD, ESCA, HNSC, KIRP, LUAD, LUSC, OV, PAAD, ... list truncated in extract) [V].
- "none of the four outcome endpoints can be recommended for use in the TCGA ... PCPG cases" [V].
- DLBC, LAML, THYM: only one endpoint recommended [V].
- "PFI ... could be recommended for use without reservation in all but 4 of the 33 cancer types" — exceptions
  LAML (no data), DLBC and KICH (caution), PCPG [V].
- PRAD: "only 10 OS events out 500 cases, OS is clearly not a suitable study endpoint" [V]. Table 3: PRAD OS ✓*
  10 events, PFI ✓ 93 events.
- OS not recommended (×) in Table 3: DLBC, PCPG, TGCT, THYM; caution (✓*): BRCA, KICH, LGG, PRAD, READ, THCA [V].
- Caveats, verbatim [V]: "our recommendations are based on baseline survival models. The inclusion of molecular
  subgroups as predictors begins to partition the sample sets, potentially compromising the statistical
  significance ... conclusions drawn from cross-correlating TCGA molecular data ... with TCGA-CDR outcome data
  should be further validated on independent tumor datasets." And "we recommend use of only molecular data
  from primary tumors"; SKCM: only 103 of 470 tumours are primaries.
- Download: GDC PanCanAtlas publications page lists `TCGA-CDR-SupplementalTableS1.xlsx`; file
  `https://api.gdc.cancer.gov/data/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81` answered a range request with
  HTTP 206 (open) [V].

## Open PCAWG outcome fields (incidental find)
- `icgc_sample_annotations_summary_table.txt` (open) includes `donor_survival_time`, `tumour_stage`,
  `tumour_grade`, `first_therapy_type` for PCAWG aliquots: survival non-missing for 1,651 preferred samples,
  stage for 1,532 [V]. Small per type; mixed curation; no event indicator column seen in the header (vital
  status would be needed — **not checked**; PCAWG clinical xlsx in `clinical_and_histology/` probably holds it).

## Regulatory

### TGA (Australia)
- Software exclusions: Therapeutic Goods (Excluded Goods) Determination 2018, software exclusions effective
  25 Feb 2021; 15 exclusions + 1 exemption; two-step test (device definition, then exclusion); every function
  must meet the exclusion for the product to be excluded (tga.gov.au "excluded software" guidance) [V via search
  summary]. Device definition is s41BD Therapeutic Goods Act 1989 — turns on intended purpose including
  diagnosis, prognosis, monitoring, prediction [K: "prognosis/prediction" wording to verify].
- Research-use-only wording in TGA text: **not found** [unverified].

### FDA (USA)
- CDS guidance revised January 2026 (supersedes 2022), four criteria of FD&C Act 520(o)(1)(E); still covers
  HCP-facing tools only; adds enforcement discretion for a single clinically appropriate output
  (fda.gov guidance page; Covington 2026-01 summary) [V via search summary; exact criterion text not read].
- Patient-facing software that gives prognosis is outside the CDS exclusion [K].

### EU MDR
- MDCG 2019-11: qualification first (does software act on data beyond storage/communication/search; intended
  purpose decides), then Rule 11; example "software used for cancer diagnosis" → class III [V via search
  summary]. Software providing information for diagnostic/therapeutic decisions is at least class IIa [K].
- Research-only exemption wording: not found [unverified].

## Privacy of chat egress
- Anthropic API docs (platform.claude.com, "API and data retention") [V via search summary]: API content not
  retained by default except "Covered Models" (30-day retention); retained data "never used for model training
  without your express permission"; Zero Data Retention by arrangement, per organisation, with exceptions (beta
  products, Files API).
- Australia: APP 8 / s16C govern cross-border disclosure of personal information; current OAIC Chapter 8 v1.3
  (Oct 2025) [V via search summary]. Pseudonymised data usually remain personal information; genuinely
  de-identified data fall outside — [K, verify against OAIC de-identification guidance]. Health information is
  "sensitive information" [K].
- EU GDPR Recital 26: pseudonymised data are personal data [K].
