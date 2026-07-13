# VPS — Variant Priority Score
### A population-aware, phenotype-driven, inheritance-aware engine for scoring novel & uncertain-significance variants

**Built with Claude: Life Sciences Hackathon | July 2026**
Data: [IndiGenomes](https://clingen.igib.res.in/indigen/) (CSIR-IGIB, 1,029 Indian whole genomes, open-source)

> ⚕️ **Research-triage tool, not a clinical diagnostic.** VPS ranks how much a novel variant warrants functional follow-up. It does not make clinical calls.

---

## The problem
Current variant-interpretation tools (ClinVar, InterVar, Franklin) can only classify variants that **already exist** in reference databases — ~80% of which are European-ancestry. For the 2 billion people of South Asian descent, most clinically relevant variants are **novel**: never seen, never classified, never scored. A "negative" genetic report is often not truly negative — it is uninformative.

From IndiGenomes, **710,765** variants are absent from gnomAD and all global databases. **3,594** of them fall in genes across 6 inheritance panels where a missed variant can mean a preventable death — and VPS scores **every one** (100% coverage, all variant classes).

## What VPS does
1. **Phenotype → gene panel.** The physician picks a clinical question, not a gene list.
2. **Inheritance-aware frequency.** AR diseases use recessive Max Credible Allele Frequency (√); AD use the linear form; XL uses hemizygous. The *same* variant scores differently under different inheritance models — which is scientifically mandatory.
3. **Population-aware.** MCAF ceilings differ by population; the frequency axis recomputes live.
4. **Scores novel variants** using a transparent 5-axis model — no black box.

## The 5 axes (weighted mean → 0–100)
| Axis | Weight | What it measures |
|---|---|---|
| Pathogenicity | 0.30 | ESM-2 (protein LM) + Evo2-7B (DNA LM) + REVEL/AlphaMissense/CADD + predictor concordance |
| Population frequency | 0.25 | Whiffin–Ware Maximum Credible Allele Frequency, inheritance-specific |
| Module / domain criticality | 0.20 | Is the variant in a catalytic core or a tolerant linker? |
| Regional pathogenic density | 0.15 | Net (P/LP − B/LB) known variants in a tight window |
| Structural confidence | 0.10 | AlphaFold per-residue pLDDT |

Missing axes renormalize — the score is never penalized for absent data. Every number and weight is shown in the dashboard.

## The 6 panels (52 genes, 3,594 novel variants scored)
![panel summary](figures/panel_summary.png)

| Panel | Inheritance | Genes | Novel scored |
|---|---|---|---|
| Wilson Disease (proof of concept) | AR | 1 (ATP7B) | 34 |
| Sudden Cardiac Death | AR | 6 | 232 |
| Immunodeficiency / HLH | AR + XL | 16 | 1,204 |
| Treatable Neurometabolic | AR | 8 | 324 |
| Sudden Cardiac Death | AD | 12 | 1,529 |
| Hereditary Breast/Ovarian Cancer | AD | 9 | 271 |

**Validation** (Wilson, ATP7B): ClinVar labels were never used as scoring input, yet known P/LP variants score higher than known B/LB (64.3 vs 57.9). All 6 panels show the same positive separation.

By variant class: 810 missense (full 5-axis) · 119 truncating/LOF (PVS1-style) · 191 in-frame indels · 2,474 non-coding/synonymous (genomic axes via Evo2).

---

## Repository layout
```
pipeline/      vps_pipeline.py         — the scoring engine (inheritance-aware MCAF, 5-axis VPS, run_pipeline)
config/        panels_config.json      — 6 panels: genes, inheritance, prevalence/penetrance/max_af
               gene_meta.json          — per-gene UniProt, Ensembl, coordinates
scores/        vps_scores_complete_3594.csv   — every scored variant: VPS + 5 axes + all model scores + reasoning
               vps_scores_<panel>.csv         — per-panel scored tables
               all_scored_final.parquet       — same data, parquet
dashboard/     vps_dashboard.html      — self-contained interactive dashboard (open in any browser)
               vps_dashboard_template.html, vps_app.js  — source
docs/          VPS_ALGORITHM.md        — the scoring math, step by step
               VPS_MULTICONDITION.md   — how the 5 scenarios were built
               DASHBOARD_DOCUMENTATION.md, VPS_Video_ShootingScript.md
skill/         SKILL.md, kernel.py     — reusable Claude Science skill: phenotype + VCF → scored variants
figures/       panel_summary.png
```

## Quick start
**Just want to see it?** Open `dashboard/vps_dashboard.html` in any browser — it's fully self-contained (all 3,594 variants, plots, 3D structures embedded). Use the 6 tabs at the top to switch conditions.

**Run the scoring engine:**
```bash
pip install -r requirements.txt
python pipeline/vps_pipeline.py   # see docstring / run_pipeline() for phenotype + VCF inputs
```

## How Claude was used
- **Claude Science** synthesized disease-gene associations, inheritance classifications, module-criticality priors, and clinical-actionability annotations across all genes — and orchestrated the ClinVar/gnomAD/Ensembl/AlphaFold/ESM-2/Evo2 data pulls and scoring.
- Claude generates the **per-variant reasoning narrative** that makes every score explainable to a clinician.

## Data sources
IndiGenomes (CSIR-IGIB) · ClinVar (GRCh38) · gnomAD · Ensembl VEP · AlphaFold DB · ESM-2 650M · Evo2-7B (NVIDIA NIM) · REVEL / AlphaMissense / CADD (dbNSFP) · InterPro/Pfam domains.

## License
MIT — see LICENSE.
