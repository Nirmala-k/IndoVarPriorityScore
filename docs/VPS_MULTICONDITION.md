# VPS — Multi-Condition Expansion (5 clinical scenarios, 52 genes)

The Wilson-disease VUS pipeline generalizes to a **5-scenario, 52-gene program** using an
**inheritance-aware Variant Priority Score (VPS)**. This document describes the expansion:
the panels, the inheritance-aware scoring, the IndiGenomes novel-variant source, and the
validation that shows the metric generalizes across genes and inheritance modes.

**VPS is a research-triage score, not a clinical classification.** It ranks how much a
novel/uncertain variant warrants functional follow-up.

---

## 1. The five scenarios (6 sub-panels)

| Panel | Condition | Inheritance | Genes | Novel variants |
|---|---|---|---|---|
| `wilson_ar` | Wilson Disease | AR | 1 (ATP7B) | 34 |
| `scd_ar` | Sudden Cardiac Death (recessive) | AR | 6 | 232 |
| `pid_hlh` | Primary Immunodeficiency / HLH | AR + XL | 16 | 1,204 |
| `neurometabolic` | Treatable Neurometabolic disease | AR | 8 | 324 |
| `scd_ad` | Sudden Cardiac Death (dominant) | AD | 12 | 1,529 |
| `hboc` | Hereditary Breast/Ovarian Cancer | AD | 9 | 271 |
| **Total** | | | **52** | **3,594** |

Each gene carries its UniProt accession, GRCh38 coordinates, inheritance mode, condition
label, and treatment. The full config is `config/panels_config.json`.

## 2. Inheritance-aware scoring (the central code change)

VPS keeps the 5-axis model (pathogenicity 0.30, population frequency 0.25, module
criticality 0.20, regional density 0.15, structure 0.10; missing axes renormalised). The
generalization is the **frequency axis**, whose MCAF now depends on inheritance:

- **AR**: MCAF = √(prev/pen) × max_af
- **AD**: MCAF = (prev/pen) × max_af  (linear — dominant diseases tolerate far lower AF)
- **XL**: MCAF = prev/pen

Verified against the vision document: AR 9.13×10⁻⁴, AD 5.56×10⁻⁶, XL 3.70×10⁻⁵ (prev
1/30k, pen 0.9, max_af 0.15). See `WD_VPS_ALGORITHM.md §Axis 2` for the full mechanics.

## 3. Data sources

- **Novel variants**: `Novel_variants.csv` — 710,765 IndiGenomes (CSIR-IGIB, 1,029 Indian
  WGS) novel variants absent from gnomAD; 3,594 fall in the 52 panel genes.
- **Per-gene reference** (`per_gene_reference.tar.gz`): ClinVar GRCh38 P/LP + B/LB (38,470
  / 63,281 across the panel), InterPro domain maps (all 52 genes), AlphaFold v6 pLDDT
  tracks (46/52 — APOB, ATM, BRCA2, FBN1, LRBA, RYR2 are large multi-fragment proteins
  with no single-fragment model, so the structural axis renormalises for their variants).
- **Predictors** (`novel_variant_predictors.csv`): dbNSFP via myvariant.info (hg38
  g-notation) — REVEL, AlphaMissense, CADD, SIFT, PolyPhen-2, PrimateAI, PROVEAN,
  ClinPred, BayesDel, MetaSVM, phyloP. 754 of the 3,594 novel variants are missense with
  predictors + a residue mapping (the rest are non-coding / synonymous / indel).

## 4. Scored output

`vps_scores/vps_scores_<panel>.csv` (and `vps_scores_all.csv`): each of the 754 scorable
novel variants with its 5 axes, VPS, and a reasoning string. Because novel variants are
gnomAD-absent, the frequency axis is 1.0 for all — the ranking is driven by pathogenicity,
module criticality, regional density, and structure. Per-panel mean VPS ≈ 40–50; top hits
(GBA1 p.P465L, FLNC p.E2681X, LYST p.Gln1313Ter) are biologically sensible.

## 5. Validation — the metric generalizes

VPS separates known ClinVar P/LP from B/LB (ClinVar labels are NOT a scoring input),
across genes and both inheritance modes:

| Gene | Inheritance | P/LP mean | B/LB mean | Separation |
|---|---|---|---|---|
| ATP7B | AR | 66.2 | 49.8 | **+16.4** |
| GBA1 | AR | 85.2 | 44.0 | **+41.2** |
| SCN5A | AD | 66.7 | 43.7 | **+23.0** |
| BRCA1 | AD | 73.1 | 53.3 | **+19.8** |

See `vps_scores/vps_validation_figure.png`.

## 6. Reusable skill

The whole scoring chain is packaged as the **`vps-variant-priority`** skill — its
`kernel.py` auto-loads `mcaf`, `residue_from_hgvsp`, `freq_axis`, `module_criticality`,
and `score_variants` into the analysis kernel. A new condition runs from phenotype +
inheritance + variants: build the per-gene reference, fetch predictors, call
`score_variants(...)` with the gene's disease parameters and inheritance. See the skill's
SKILL.md for the end-to-end workflow.

## 7. Dashboard

`vps_dashboard.html` presents all 6 panels behind **condition-selector tabs** at the top.
Each tab shows the clinical question, inheritance mode + MCAF, a sortable/filterable
variant table, a per-variant 5-axis explorer with reasoning + treatment, a live-fetch
AlphaFold 3D structure viewer (variant residue highlighted), and a per-gene locus context
plot coloured by VPS.

## File manifest

| File | Description |
|---|---|
| `config/panels_config.json` | 6 panels, 52 genes, inheritance + disease params |
| `config/panel_summary.png` | Novel-variant counts per panel |
| `per_gene_reference.tar.gz` | ClinVar splits, InterPro domains, pLDDT tracks (52 genes) |
| `per_gene_reference/clinvar_panel_master.parquet` | ClinVar GRCh38 for all panel genes |
| `novel_variant_predictors.csv` | 3,594 novel variants + dbNSFP predictors |
| `vps_scores/vps_scores_all.csv` | 754 scored novel variants (5 axes + VPS + reasoning) |
| `vps_scores/vps_scores_<panel>.csv` | Per-panel scored tables |
| `vps_scores/vps_validation_figure.png` | P/LP-vs-B/LB separation + per-panel distributions |
| `vps_dashboard.html` | Multi-condition dashboard with condition tabs |
| `vps-variant-priority` (skill) | Reusable scoring functions |
