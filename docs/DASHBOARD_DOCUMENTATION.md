# Wilson Disease VUS-Resolution Pipeline & WD-VPS Dashboard — Full Documentation

**Gene:** ATP7B · **Disease:** Wilson disease (MONDO:0010200, OMIM 277900, autosomal recessive)
**Protein:** UniProt P35670 (1465 aa) · **Locus:** chr13q14.3, chr13:51,930,436–52,012,198 (GRCh38, minus strand)
**Canonical transcript:** ENST00000242839.10 / RefSeq NM_000053.4
**Cohort scored:** 600 ATP7B variants (266 missense) · **Assembly:** GRCh38 throughout

This document describes everything the pipeline computes and everything the WD-VPS dashboard displays. It is written so a new team member (or the desktop app that calls this as an API) can understand each number and panel without reading the code.

---

## 1. What problem this solves

A clinical lab sequencing a Wilson disease patient often finds **variants of uncertain significance (VUS)** in ATP7B — variants that are neither confidently pathogenic nor benign. This pipeline takes a phenotype name + a patient VCF and produces, for every variant, a transparent, ranked assessment of **how much each VUS warrants functional follow-up**. It is a **research-triage tool, not a clinical diagnosis** — final classification requires a qualified professional with full patient context.

The pipeline is built as independent, chainable stages so any stage can be re-run alone, and the whole chain can be triggered from just **phenotype + VCF**.

---

## 2. Pipeline stages (data → evidence → score → dashboard)

### Stage 1 — Phenotype → gene panel
From the phenotype "Wilson disease", the panel resolves to **ATP7B** as the single ClinGen-Definitive gene, plus 6 unconfirmed candidate modifiers (ATOX1, COMMD1, XIAP, MTHFR, APOE, PRNP) held separately and not used for scoring. Gene identity is grounded against MyGene/Ensembl/ClinGen (Entrez 540, ENSG00000123191, HGNC:870).

### Stage 2 — Reference data pooling
A master reference of **4,184 ATP7B variants** was assembled from three sources and tri-indexed (by genomic position, protein residue/HGVSp, and functional domain):
- **ClinVar (GRCh38)** — 3,681 ATP7B rows; split into Pathogenic/Likely-pathogenic, Benign/Likely-benign, VUS, and Conflicting.
- **gnomAD v4.1.1** — population allele frequencies, filtered to the **South Asian (AF_sas)** subpopulation where available (1,908 variants with SAS data).
- **WilsonGen** (clingen.igib.res.in) — 3,662 curated records with ACMG calls and **geographic origin** (the source of all worldwide-map data). India 238, China 541, Italy 159 records.

Consensus classification across sources: **P/LP 1,089 · B/LB 1,213 · VUS 1,542 · Conflicting 259 · Unclassified 81**. Functional domains come from InterPro/UniProt — 12 annotated modules across the 1,465-aa protein, plus an "Outside/linker" bucket for residues in none of them (13 criticality buckets in total).

### Stage 3 — VCF annotation
The user VCF is restricted to the panel and each variant joined against the pooled reference by position+ref+alt (falling back to rsID / HGVSp).

### Stage 4 — ACMG classification
Standard ACMG criteria applied with Wilson-specific tuning: BA1 ≥ 0.05, BS1 ≥ 0.009, PM2 ≤ 0.0001 on the SAS-preferred allele frequency. **PP2 is deliberately excluded** — ATP7B is not missense-constrained (mis_z ≈ 0.04) and is recessive, so PP2 would be inappropriate.

### Stage 5 — Proximity scoring for VUS
For each VUS/novel/unclassified variant: all P/LP within ±1 Mb, nearest same-residue / same-domain P/LP, distance, ClinVar submission counts, and disease associations. Output as CSV/Excel.

### Stage 5d — WD-VPS (see §3)

### Stage 6 — Dashboard (see §4)

**AI / structural evidence layered in:**
- **ESM-2 650M** masked-marginal log-likelihood ratio (protein-language-model deleteriousness), run on a Modal A100 GPU.
- **Evo2-7B** zero-shot ΔLL = logP(alt) − logP(ref) (DNA-language-model), via the NVIDIA NIM API.
- **AlphaFold DB** structure (AF-P35670-F1-model_v6, per-residue pLDDT, mean 72.2).
- **dbNSFP predictors** (REVEL, AlphaMissense, CADD, SIFT, PolyPhen-2, PrimateAI, PROVEAN, ClinPred, BayesDel, MetaSVM, phyloP) via myvariant.info.

---

## 3. WD-VPS — the Wilson Disease VUS Priority Score

**WD-VPS = 100 × weighted mean of five evidence axes**, each scaled to [0,1]. Missing axes are renormalized (never imputed), so a variant is scored only on the evidence it actually has. Every axis is visible and explainable — there is no black box.

| Axis | Weight | What it measures |
|---|---|---|
| **Pathogenicity consensus** | 0.30 | REVEL, AlphaMissense, ESM-2, Evo2-7B, CADD blended 0.7/0.3 with categorical-tool concordance (SIFT, PolyPhen-2, PrimateAI, PROVEAN, ClinPred, BayesDel, MetaSVM). |
| **Population frequency** | 0.25 | Observed allele frequency vs the recessive **Max Credible Allele Frequency** (Whiffin/Ware): MCAF = √(prevalence/penetrance) × max-single-allele-fraction. **Population-specific** — the user supplies a population MAF and the axis (and whole score) recompute live. South-Asian default MCAF ≈ 9.1×10⁻⁴; a variant at AF ≤ PM2 (1×10⁻⁴) scores 1.0, decaying to 0 at MCAF. |
| **Module criticality** | 0.20 | Data-driven P/LP enrichment (0.6×) × mechanistic essentiality prior (0.4×) across ATP7B's 12 functional modules (plus an "Outside/linker" bucket; 13 in total). |
| **Regional density** | 0.15 | Net (P/LP − B/LB) within ±25 residues — is this a pathogenic hotspot or a tolerant stretch? |
| **Structural** | 0.10 | AlphaFold per-residue pLDDT confidence. |

**Module criticality ranking** (highest first): HAD catalytic / P-domain (phosphorylation) 0.768 · P-type ATPase transmembrane core 0.736 · Transmembrane/channel 0.715 · Nucleotide-binding N-domain 0.667 · A-domain (actuator) 0.645 · Cu-binding HMA domains 0.46–0.59 · C-terminal tail 0.426 · Outside/linker 0.374 (lowest).

### Validation (ClinVar labels were NOT used as WD-VPS input)
Grouping the 600 scored variants by their independent ClinVar class shows clean separation:

| ClinVar class | n | mean WD-VPS |
|---|---|---|
| **P/LP** | 44 | **66.2** |
| VUS | 88 | 51.9 |
| Conflicting | 40 | 50.3 |
| B/LB | 121 | 49.8 |
| unlabeled | 307 | 57.7 |

A **16-point separation** between known-pathogenic and known-benign, from evidence that never saw the ClinVar label — the score is discriminating in the right direction. **225 of 600 variants** score ≥65 (high-priority). Frequency bands: 575 rare (<0.5%), 5 low-freq, 20 common.

**Top-ranked variants:** p.Q1303X 80.8 · p.V976E 79.9 · p.Ala1230Glu 79.4 · p.G777D 79.2.

**Framing:** WD-VPS is a triage priority — *how much a VUS warrants functional follow-up* — not a pathogenicity verdict.

---

## 4. The dashboard, panel by panel

The dashboard (`wdvps_dashboard.html`) is a **single self-contained HTML file** (~4.6 MB) — all data, the 3D structure, the JS libraries, and the map geometry are embedded, so it opens offline with no server or internet.

### 4.1 Variant selector + live population re-scoring
A searchable dropdown of all 600 variants (sortable by WD-VPS / position / MAF, missense-only toggle). Below it, a **population re-scoring box**: enter your population's max-single-allele-fraction, prevalence, and penetrance, and the frequency axis (and every variant's WD-VPS) recompute in the browser. South-Asian defaults are pre-filled.

### 4.2 Single-variant evidence card
For the selected variant: the WD-VPS headline, the **five-axis decomposition** (bar per axis), model tiles (**ESM-2 LLR, Evo2-7B ΔLL, AlphaFold pLDDT, REVEL, AlphaMissense, CADD**), and a plain-language **reasoning string**. Alongside it:
- **Nearby P/LP table** — the pathogenic variants closest to this one, with distance (bp), same-residue/same-domain flags, and submission counts.
- **Neighboring-genes panel** — see §4.6.

### 4.3 All-variants priority table
The full **600-row table**: gene, ClinVar class, WD-VPS, the four axes, REVEL, AlphaMissense, ESM-2, Evo2-7B, nearest P/LP, MAF, and module. Sort by any column, filter by search box / ClinVar class / missense-only. **Clicking a row loads that variant into the explorer** and scrolls up; the selected row is highlighted. Table and explorer are linked both ways.

### 4.4 World map (its own controls, independent of the explorer)
The map has a **dedicated variant dropdown** (all 600 variants + an "ALL cohort" option) and **five class checkboxes** (P/LP, VUS, B/LB, Conflicting, no-label). It never moves when you use the explorer above — it is driven only by its own controls.

- **"ALL cohort variants" view** — every WilsonGen geographic report across the cohort as **one blue icon type**, bubble size ∝ per-country report count. The class checkboxes filter which classes contribute. Per-class totals: **P/LP 247 reports / 25 countries · B/LB 128 · Conflicting 51 · VUS 40 · no-label 44**.
- **Single-variant view** — pick a variant and the map shows where its **nearby P/LP** neighbors were reported, **split by class**: **red = Pathogenic, amber = Likely-pathogenic**. Hovering a country **lists the individual pathogenic variants reported there** — variant name, class, distance from your VUS (bp), and submission count — up to 8 per country with a "+N more" overflow.
- **Region-level tags** ("Mediterranean", "Northern Europe", "Middle East", etc.) that WilsonGen records instead of a country are drawn as **orange diamonds** at an approximate region centroid, explicitly *not* attributed to any single country. Country vs region is kept strictly separate so no specific-country claim is invented from a broad regional tag.

Geography derives from WilsonGen population / geographic-origin fields: 92/600 variants have a directly-reported country, and 402/600 have a drawable nearby-P/LP view.

### 4.5 Locus overview (interactive chromosome plot)
All 600 variants plotted along chr13 position vs WD-VPS, colored by ClinVar class, with a ≥65 high-priority line. **Hover any point** for its variant name, class, WD-VPS, position, and module; **click a point to load it** into the explorer. The selected variant is marked with a yellow ring.

### 4.6 Neighboring-gene proximity (the gene-boundary edge effect)
Wilson disease is ATP7B-only, but a variant near the gene's edge can sit close to — or inside — a **flanking gene** whose *own* pathogenic variants cause a *different* disease. Of the 20 genes within 1 Mb, three carry ClinVar P/LP: **ALG11 (18 P/LP — congenital disorder of glycosylation), THSD1 (6), INTS6 (6)**.

**Key finding:** ALG11 (52,011,712–52,079,232) **overlaps ATP7B's 5′ end** (ATP7B is on the minus strand, so its 5′/TSS is at the higher coordinate 52,012,198). ATP7B variants at position ≥ 52,011,712 therefore sit **inside ALG11**, among its 18 P/LP variants. The per-variant panel flags this ("⚠ inside gene X") so cross-gene proximity is never misread as ATP7B evidence.

### 4.7 Validation figure
A static 3-panel figure: (a) WD-VPS separation by ClinVar class, (b) top-15 decomposition, (c) the population-specific frequency-scoring curve.

### 4.8 3D structure viewer (its own display controls)
An embedded Mol*/3Dmol viewer of the AlphaFold ATP7B structure. Two dropdowns:
- **Show:** selected variant residue / top-15 WD-VPS residues / all cohort missense residues / structure only.
- **Color:** by pLDDT confidence / by chain (rainbow) / by functional module (12 domains colored).
Drag to rotate, scroll to zoom, spin toggle, focus-selected-residue button. The selected variant's residue is highlighted as orange sticks.

---

## 5. Data provenance (every number is traceable)

| Evidence | Source | Notes |
|---|---|---|
| Variant classifications | ClinVar (GRCh38) + WilsonGen ACMG | consensus across sources |
| Population frequency | gnomAD v4.1.1, AF_sas (South Asian) | user can override with any population MAF |
| Geographic origin | WilsonGen population/GeographicalOrigin | countries vs broad regions kept separate |
| Functional modules | InterPro / UniProt P35670 | 12 annotated modules + "Outside/linker" = 13 criticality buckets |
| Missense predictors | dbNSFP via myvariant.info | REVEL, AlphaMissense, CADD, SIFT, PolyPhen-2, PrimateAI, PROVEAN, ClinPred, BayesDel, MetaSVM, phyloP |
| Protein-LM score | ESM-2 650M (masked-marginal LLR) | Modal A100 GPU |
| DNA-LM score | Evo2-7B (zero-shot ΔLL) | NVIDIA NIM API |
| Structure / pLDDT | AlphaFold DB (AF-P35670-F1-model_v6) | mean pLDDT 72.2 |

---

## 6. Files

| File | What it is |
|---|---|
| `wdvps_dashboard.html` | The self-contained interactive dashboard (this document describes it). |
| `wdvps_dashboard_data.json` | The embedded data bundle: 600 variants, 5 axes, nearby-P/LP, per-variant & per-class geography, neighbor genes, domain segments, geojson. |
| `wdvps_scores.csv` | 600 variants × 5 axes + WD-VPS + reasoning. |
| `wdvps_domain_criticality.csv` | Per-module criticality (13 buckets: 12 modules + Outside/linker). |
| `wdvps_neighbor_genes.json` | Flanking-gene P/LP counts + per-variant distances. |
| `wdvps_figure.png` | 3-panel validation figure. |
| `wilson_pipeline.py` | The packaged, chainable pipeline (all stages incl. `build_wdvps`). |
| `WD_VPS_METHODS.md` | The formal WD-VPS methods write-up. |
| `run_summary.md` | Stage-by-stage summary of the whole pipeline. |

---

---

## 7. Glossary — full forms & terms

### Core acronyms
| Abbrev. | Full form / meaning |
|---|---|
| **WD-VPS** | Wilson Disease VUS Priority Score — the custom 5-axis triage score defined in §3 |
| **VUS** | Variant of Uncertain Significance |
| **P/LP** | Pathogenic / Likely-Pathogenic |
| **B/LB** | Benign / Likely-Benign |
| **ACMG** | American College of Medical Genetics and Genomics — the standard variant-classification criteria |
| **MCAF** | Maximum Credible Allele Frequency (Whiffin/Ware) — the highest population allele frequency a disease-causing allele could plausibly have |
| **MAF** | Minor Allele Frequency |
| **HGVSp / HGVSc** | Human Genome Variation Society protein / coding nomenclature (e.g. p.His1069Gln, c.3207C>A) |
| **VCF** | Variant Call Format — the file a sequencing pipeline emits |
| **AR** | Autosomal Recessive (Wilson disease inheritance) |

### Genes, proteins, identifiers
| Abbrev. | Full form / meaning |
|---|---|
| **ATP7B** | ATPase Copper Transporting Beta — the Wilson disease gene |
| **ALG11** | ALG11 alpha-1,2-mannosyltransferase — flanking gene overlapping ATP7B's 5′ end |
| **THSD1 / INTS6** | Thrombospondin Type-1 Domain-containing 1 / Integrator Complex Subunit 6 — flanking genes with P/LP |
| **UniProt P35670** | The UniProt accession for the ATP7B protein |
| **RefSeq NM_000053.4** | NCBI Reference Sequence — the canonical ATP7B transcript |
| **ENST00000242839.10** | Ensembl canonical transcript ID |
| **HGNC** | HUGO Gene Nomenclature Committee (HGNC:870 for ATP7B) |
| **OMIM** | Online Mendelian Inheritance in Man (277900 = Wilson disease) |
| **MONDO** | Monarch Disease Ontology (MONDO:0010200 = Wilson disease) |
| **HMA** | Heavy-Metal-Associated domain — the copper-binding domains of ATP7B |
| **HAD** | Haloacid Dehalogenase-like — the catalytic/phosphorylation fold of P-type ATPases |
| **GRCh38** | Genome Reference Consortium Human build 38 — the coordinate system used throughout |

### Data sources
| Abbrev. | Full form / meaning |
|---|---|
| **ClinVar** | NCBI's public archive of variant–phenotype clinical significance |
| **gnomAD** | Genome Aggregation Database — population allele frequencies; **AF_sas** = Allele Frequency, South Asian |
| **WilsonGen** | Curated Wilson disease variant database (clingen.igib.res.in) — source of geographic-origin data |
| **dbNSFP** | Database for Non-Synonymous SNPs' Functional Predictions — aggregates missense predictor scores |
| **InterPro** | Integrated protein-family/domain database (functional-module source) |
| **AlphaFold DB** | The public database of DeepMind AlphaFold protein-structure predictions |
| **NIM** | NVIDIA Inference Microservice — the API used to run Evo2 |

### Predictors & models
| Abbrev. | Full form / meaning |
|---|---|
| **ESM-2** | Evolutionary Scale Modeling 2 — Meta AI protein language model (650M-parameter variant used) |
| **LLR** | Log-Likelihood Ratio — ESM-2's masked-marginal deleteriousness score (more negative = more deleterious) |
| **Evo2** | Arc Institute DNA language model (7-billion-parameter variant used); **ΔLL** = delta log-likelihood, logP(alt) − logP(ref) |
| **pLDDT** | predicted Local Distance Difference Test — AlphaFold's per-residue confidence (0–100; higher = more confident) |
| **REVEL** | Rare Exome Variant Ensemble Learner — ensemble missense pathogenicity score (0–1) |
| **AlphaMissense** | DeepMind's missense-pathogenicity predictor (0–1) |
| **CADD** | Combined Annotation-Dependent Depletion — deleteriousness score (phred-scaled) |
| **SIFT** | Sorting Intolerant From Tolerant — missense-effect predictor |
| **PolyPhen-2** | Polymorphism Phenotyping v2 — missense-effect predictor |
| **PrimateAI** | Deep-learning pathogenicity predictor trained on primate variation |
| **PROVEAN** | Protein Variation Effect Analyzer |
| **ClinPred / BayesDel / MetaSVM** | Ensemble/meta missense classifiers |
| **phyloP** | Phylogenetic P-value — evolutionary conservation score |

### ACMG evidence codes used
| Code | Meaning |
|---|---|
| **PM2** | Absent/rare in population databases (moderate pathogenic) |
| **PM1** | Located in a mutational hotspot / critical functional domain (moderate) |
| **PS1** | Same amino-acid change as an established pathogenic variant (strong) |
| **PP5** | Reputable source reports pathogenic (supporting) |
| **BA1** | Allele frequency too high for the disorder (stand-alone benign) |
| **BS1** | Allele frequency greater than expected for the disorder (strong benign) |
| **BP6** | Reputable source reports benign (supporting) |
| **PP2** | Missense in a low-missense-variation gene — **deliberately NOT used here** (ATP7B is not missense-constrained and is recessive) |

---

*Research-triage tool for Wilson disease VUS prioritization. Not a clinical diagnostic. ATP7B / GRCh38. Built for the "Built with Claude: Life Sciences" hackathon.*
