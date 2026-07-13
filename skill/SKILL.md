---
name: vps-variant-priority
description: Inheritance-aware Variant Priority Score (VPS) for triaging novel or uncertain-significance variants in a Mendelian disease gene panel. Given a phenotype/condition, its inheritance mode (AR/AD/X-linked), a gene panel, and variants (from a VCF or novel-variant table), it scores each variant 0-100 on a 5-axis weighted model (pathogenicity, population frequency via the inheritance-aware Whiffin/Ware MCAF, functional-module criticality, regional pathogenic density, and AlphaFold structural confidence) so researchers can rank which VUS warrant functional follow-up. Use for phenotype-to-panel VUS resolution, population-specific allele-frequency triage, and multi-condition variant prioritisation.
---

# VPS — Variant Priority Score

VPS is a research-triage metric that ranks **how much a novel or uncertain variant
warrants functional follow-up** in a Mendelian disease gene. It is **not a clinical
classification** — it complements ACMG, it does not replace it.

**VPS = 100 × weighted mean of 5 axes in [0,1]** (missing axes renormalised, never imputed):

| Axis | Weight | What it measures |
|---|---|---|
| Pathogenicity | 0.30 | Blend of REVEL / AlphaMissense / ESM-2 / Evo2 / CADD probabilities + categorical-tool concordance |
| Population frequency | 0.25 | Inheritance-aware MCAF (see below); 1.0 if AF ≤ PM2 (gnomAD-absent), log-decay to 0 at MCAF |
| Module criticality | 0.20 | 0.6 × observed P/LP-fraction in the residue's functional domain + 0.4 × mechanistic prior |
| Regional density | 0.15 | Net (P/LP − B/LB) ClinVar variants within ±25 residues |
| Structure | 0.10 | AlphaFold per-residue pLDDT / 100 |

## Inheritance-aware frequency axis (the key idea)

The frequency axis uses the Whiffin/Ware **Maximum Credible Allele Frequency**, and
the formula depends on the disease inheritance mode:

- **AR** (recessive): `MCAF = sqrt(prevalence / penetrance) × max_allele_fraction`
- **AD** (dominant):  `MCAF = (prevalence / penetrance) × max_allele_fraction`  (linear, no square root)
- **XL** (X-linked hemizygous): `MCAF = prevalence / penetrance`

A dominant disease tolerates a *much* lower allele frequency before a variant is "too
common to be causal", so the same observed AF can support pathogenicity under AR but
exclude it under AD. Pass the disease's inheritance mode — the score changes accordingly.

## Kernel helpers (auto-loaded)

Loading this skill defines these in your `python` kernel:

- `mcaf(prevalence, penetrance, max_allele_fraction, inheritance="AR")` → the MCAF value
- `residue_from_hgvsp(hgvsp)` → 1-based residue number
- `freq_axis(maf, mcaf_value, inheritance)` → (score, reason)
- `module_criticality(master, domain_map, mech_prior=None)` → per-domain criticality table
- `score_variants(variants_df, master, domain_map, plddt_track=None, prevalence=, penetrance=, max_allele_fraction=, inheritance=, weights=None)` → scored DataFrame (5 axes + VPS + reasoning)

## End-to-end workflow (phenotype + VCF → scored variants)

1. **Phenotype → panel.** Identify the disease gene(s), inheritance mode, and disease
   parameters (prevalence, penetrance, and a plausible `max_allele_fraction` — 0.15 is a
   reasonable default when no single allele dominates). For a multi-gene panel, do this
   per gene. Resolve each gene's UniProt accession + GRCh38 coordinates (MyGene/UniProt).

2. **Per-gene reference.** For each gene build three reference objects:
   - **master**: ClinVar GRCh38 variants with `consensus_class` (P/LP, B/LB, VUS, …) and
     `residue` (1-based). Extract residue from the HGVSp in the ClinVar Name field.
   - **domain_map**: InterPro/UniProt domains as `functional_domain, aa_start, aa_end`
     (EBI InterPro API `entry/all/protein/uniprot/{accession}`).
   - **plddt_track** (optional): AlphaFold per-residue pLDDT as `residue, plddt`
     (fetch `AF-{uniprot}-F1-model_v6.cif` via the AlphaFold API `cifUrl`). Large
     multi-fragment proteins have no single model — omit it; the structural axis
     renormalises automatically.

3. **Variants → predictors.** For each variant, get `hgvsp`/`resnum`, a population
   `maf`, and predictor scores. dbNSFP via **myvariant.info** (hg38 g-notation
   `chrN:g.POSref>alt`, comma-joined batch POST to `/v1/query` with `scopes=_id`) gives
   REVEL/AlphaMissense/CADD + categorical tools. For **gnomAD-absent novel variants**,
   set `maf` to a tiny value (e.g. `1e-6`) so the frequency axis reads them as rare
   (ACMG PM2). Keep the discovery-cohort AF as separate displayed evidence — do NOT feed
   a small cohort's `count/N` as the population AF (it will exceed the MCAF and wrongly
   zero the axis).

4. **Score.** Call `score_variants(...)` per gene with that gene's `master`,
   `domain_map`, `plddt_track`, and the panel's `prevalence`/`penetrance`/
   `max_allele_fraction`/`inheritance`. Concatenate across genes.

5. **Validate (when labels exist).** Score the gene's known ClinVar P/LP and B/LB (NOT
   used as scoring input) and check the P/LP mean exceeds the B/LB mean — a positive
   separation confirms the metric orders variants correctly for that gene.

## Notes

- The mechanistic prior in `module_criticality` defaults to a flat 0.4 for unknown
  domains, so for an arbitrary gene criticality is essentially data-driven
  (0.6 × observed P/LP-fraction). Pass a `mech_prior={domain: weight}` dict to encode
  gene-specific biology when you have it (e.g. an enzyme's catalytic domain).
- Framing: report VPS as a **research prioritisation** ("this VUS warrants functional
  follow-up"), never as a diagnostic call.
