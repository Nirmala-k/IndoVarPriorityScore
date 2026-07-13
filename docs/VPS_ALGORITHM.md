# WD-VPS — How the Score Works (Algorithm & Workflow)

**WD-VPS = Wilson Disease VUS Priority Score.** A transparent, population-aware research-triage score that ranks how much each ATP7B variant of uncertain significance warrants functional follow-up. This document explains the exact mechanics — every formula, threshold, and step — matching the packaged `build_wdvps()` function in `wilson_pipeline.py`.

**Not a clinical diagnosis.** WD-VPS ranks *research priority*, not pathogenicity. Final classification requires a qualified professional.

---

## 1. One-line summary

```
WD-VPS = 100 × ( Σ wₖ·axisₖ ) / ( Σ wₖ )      for every axis k that is available
```

Five axes, each scaled to [0,1], combined by a fixed weighted mean. If an axis can't be computed for a variant (e.g. no predictor scores), it is **dropped and the remaining weights renormalize** — the score is never penalized for missing data and values are never imputed.

| Axis | Symbol | Weight wₖ |
|---|---|---|
| Pathogenicity consensus | `ax_pathogenicity` | 0.30 |
| Population frequency | `ax_frequency` | 0.25 |
| Module criticality | `ax_domain` | 0.20 |
| Regional pathogenic density | `ax_density` | 0.15 |
| Structural confidence | `ax_structure` | 0.10 |

---

## 2. Workflow — from inputs to score

```
                     ┌────────────────────────────────────────────┐
   INPUTS            │  per variant: hgvsp, pos, population MAF,   │
                     │  predictor scores, protein residue number  │
                     └────────────────────┬───────────────────────┘
                                          │
        ┌───────────────┬─────────────────┼─────────────────┬──────────────────┐
        ▼               ▼                 ▼                 ▼                  ▼
  ┌───────────┐  ┌────────────┐   ┌──────────────┐   ┌────────────┐   ┌────────────┐
  │ AXIS 1    │  │ AXIS 2     │   │ AXIS 3       │   │ AXIS 4     │   │ AXIS 5     │
  │ Pathogen. │  │ Frequency  │   │ Module       │   │ Regional   │   │ Structural │
  │ consensus │  │ (pop-spec) │   │ criticality  │   │ density    │   │ (pLDDT)    │
  └─────┬─────┘  └─────┬──────┘   └──────┬───────┘   └─────┬──────┘   └─────┬──────┘
        │  0.30        │  0.25           │  0.20           │  0.15          │  0.10
        └──────────────┴────────┬────────┴─────────────────┴────────────────┘
                                ▼
                   weighted mean over AVAILABLE axes
                        (renormalize missing)
                                ▼
                     WD-VPS = 100 × Σwₖaxisₖ / Σwₖ
                                ▼
              + human-readable reasoning string per variant
```

**Precomputed once (reference model), before scoring any variant:**
1. **Module criticality** for each of ATP7B's 13 functional buckets (see Axis 3).
2. **Population MCAF** from the disease prevalence, penetrance, and the population's max single-allele fraction (see Axis 2).
3. **P/LP and B/LB residue positions** from the 4,184-variant master reference, used by Axes 3 and 4.

Then each variant is scored independently through the five axes.

---

## 3. The five axes in exact detail

### Axis 1 — Pathogenicity consensus (weight 0.30)
Blends continuous predictor probabilities with categorical-tool agreement.

**Step 1 — continuous probabilities.** Collect whichever of these are available and map each to a [0,1] pathogenic probability:
- REVEL, AlphaMissense — already 0–1, used directly.
- ESM-2 LLR → `min(1, max(0, −LLR/8))` (an LLR of −8 or below saturates to 1).
- Evo2-7B ΔLL → same transform, `min(1, max(0, −ΔLL/8))`.
- CADD (phred) → `min(1, max(0, (CADD−10)/30))` (10→0, 40→1).

Let `mp` = mean of the available probabilities.

**Step 2 — categorical concordance.** Among SIFT, PolyPhen-2, PrimateAI, PROVEAN, ClinPred, BayesDel, MetaSVM, and AlphaMissense-class, count how many call the variant damaging; `conc` = fraction damaging (0–1).

**Step 3 — blend.** `ax_pathogenicity = 0.7·mp + 0.3·conc` (or just `mp` if no categorical calls exist). If no predictors at all, the axis is dropped.

### Axis 2 — Population frequency (weight 0.25) — the population-specific part
Uses the **recessive Maximum Credible Allele Frequency** (Whiffin/Ware): the highest allele frequency a penetrant Wilson-disease allele could plausibly reach in a given population.

```
MCAF = √(prevalence / penetrance) × max_single_allele_fraction
```

Defaults: prevalence 1/30,000, penetrance 0.9, and for South Asian max_allele_fraction = 0.15 (no single dominant allele in India) → **MCAF ≈ 9.13×10⁻⁴**. The user can supply their own population's parameters and the axis (and the whole score) recompute live.

Given the variant's observed allele frequency `AF`:
- `AF ≤ PM2` (1×10⁻⁴) → **1.0** (rare enough to be consistent with a pathogenic allele).
- `AF ≥ MCAF` → **0.0** (too common for a penetrant recessive allele).
- in between → log-linear decay: `1 − (log₁₀AF − log₁₀PM2) / (log₁₀MCAF − log₁₀PM2)`.
- `AF` unknown → **0.6** (neutral prior; not penalized).

This is what makes WD-VPS population-specific: the same variant scores differently in South Asian vs European populations because MCAF changes with the population's allele-fraction ceiling.

#### Inheritance-aware MCAF (generalized VPS)

The score generalizes beyond Wilson disease (autosomal recessive) to autosomal-dominant and X-linked conditions. The **only formula that changes is the MCAF**, because a dominant disease tolerates a far lower allele frequency before a variant is "too common to be causal":

| Inheritance | MCAF formula | Example (prev 1/30k, pen 0.9, max_af 0.15) |
|---|---|---|
| **AR** (recessive) | √(prevalence / penetrance) × max_allele_fraction | 9.13 × 10⁻⁴ |
| **AD** (dominant) | (prevalence / penetrance) × max_allele_fraction (linear) | 5.56 × 10⁻⁶ |
| **XL** (X-linked hemizygous) | prevalence / penetrance | 3.70 × 10⁻⁵ |

The consequence: a variant at AF = 3 × 10⁻⁴ scores **0.503** under AR (partial support) but **0.0** under AD/XL (excluded as too common).

> **Note on the design-doc example.** The vision document (`VPS_Final_AR_AD_Split.docx`) gives an illustrative worked value of **0.44** at AF = 5 × 10⁻⁴ (AR). This implementation computes **0.272** at that AF, because it uses the validated log-linear interpolation between the PM2 floor (10⁻⁴ → 1.0) and the MCAF ceiling (→ 0.0); the document's 0.44 assumes a different (steeper-start) interpolation curve. The three MCAF pivot values match the document exactly (AR 9.13 × 10⁻⁴, AD 5.56 × 10⁻⁶, XL 3.70 × 10⁻⁵) and the qualitative AR > 0 / AD = 0 behaviour is preserved; only the shape of the in-between decay differs, and we keep the validated formula. The scorer takes an `inheritance="AR"|"AD"|"XL"` argument (see `mcaf()` in `wilson_pipeline.py` and the `vps-variant-priority` skill). Everything else — the PM2 floor, the log-linear decay, the other four axes — is identical across inheritance modes.

**Novel (gnomAD-absent) variants.** For variants absent from gnomAD (e.g. IndiGenomes novel calls), the population reference AF is below the gnomAD detection floor, so the frequency axis is set to **1.0** (ACMG PM2 convention). A small discovery cohort's carrier-count fraction is NOT used as the population AF — its floor (e.g. 2/1029 ≈ 1.9 × 10⁻³) exceeds every MCAF and would wrongly zero the axis. The cohort AF is retained only as displayed evidence.

### Axis 3 — Module criticality (weight 0.20) — the pathway axis
Each residue maps to one of **13 buckets** (12 annotated InterPro/UniProt modules + an "Outside/linker" bucket). Each bucket's criticality is precomputed:

```
criticality = 0.6 × (observed P/LP fraction in that module)   [from the 4,184 master]
            + 0.4 × (mechanistic essentiality prior)
```

The data term rewards modules empirically enriched for pathogenic variants; the prior encodes ATP7B mechanism (the catalytic/transport machinery matters more than linkers). Ranking (highest→lowest): HAD catalytic/P-domain 0.768, transmembrane core 0.736, TM/channel 0.715, N-domain 0.667, A-domain 0.645, Cu-binding HMA domains 0.46–0.59, C-terminal tail 0.426, Outside/linker 0.374. `ax_domain` = the criticality of the variant's module.

### Axis 4 — Regional pathogenic density (weight 0.15)
Is the variant in a pathogenic hotspot or a benign-tolerant stretch? Count P/LP (`p`) and B/LB (`b`) master variants within **±25 residues**:

```
ax_density = min(1, max(0, (p − b) / (p + b + 5) × 1.5))
```

The `+5` damps small windows; a net-pathogenic neighborhood pushes toward 1, a net-benign one toward 0. Uses *net* pathogenic excess, not raw nearest-distance — a deliberate improvement over "just close to a pathogenic variant."

### Axis 5 — Structural confidence (weight 0.10)
`ax_structure = AlphaFold pLDDT / 100` for the variant's residue (0–1). A substitution in a confidently-folded region is weighted slightly more than one in a disordered, low-confidence stretch. Falls back to 0.5 if no pLDDT.

---

## 4. Combining the axes (with renormalization)

For each variant, collect the axes that are non-null:

```python
available = {k: axis_k for k in axes if axis_k is not None}
W_sum     = Σ weight_k            for k in available
WD_VPS    = 100 × ( Σ weight_k · axis_k ) / W_sum
```

If all five axes are present, `W_sum = 1.0` and WD-VPS is simply `100 × Σ wₖaxisₖ`. If, say, the pathogenicity axis is missing (non-missense variant with no predictors), its 0.30 weight is removed from the denominator and the other four axes carry the full score — so a truncating variant isn't unfairly deflated by a blank predictor slot.

Each variant also gets a **reasoning string** assembling the predictor consensus, the frequency verdict, the module and its P/LP-vs-B/LB context, a same-residue-as-P/LP flag (PS1/PM5), and the pLDDT.

---

## 5. Two worked examples (exact arithmetic)

**p.V976E** — transmembrane core, rare, predictors agree:
| axis | value | × weight |
|---|---|---|
| pathogenicity | 0.932 | 0.2796 |
| frequency (AF 8.1×10⁻⁵ ≤ PM2) | 1.000 | 0.2500 |
| module (P-type ATPase TM core) | 0.736 | 0.1472 |
| density (57 P/LP vs 40 B/LB ±25aa) | 0.250 | 0.0375 |
| structure (pLDDT 85) | 0.851 | 0.0851 |
| **Σ (all axes present, W_sum=1.0)** | | **0.7994** |
→ **WD-VPS = 79.9**

**p.Q1303X** — catalytic P-domain, predictors max out:
0.30·1.000 + 0.25·1.000 + 0.20·0.768 + 0.15·0.127 + 0.10·0.853 = **0.808 → WD-VPS = 80.8**.

---

## 6. Why these numbers are trustworthy — validation

The five axes never use the ClinVar label. Grouping the 600 scored variants by their *independent* ClinVar class afterward:

| ClinVar class | n | mean WD-VPS |
|---|---|---|
| **P/LP** | 44 | **66.2** |
| VUS | 88 | 51.9 |
| Conflicting | 40 | 50.3 |
| B/LB | 121 | 49.8 |
| unlabeled | 307 | 57.7 |

A **16-point gap** between known-pathogenic and known-benign, from evidence blind to the label — the score orders variants the right way. **225 of 600** score ≥65 (high-priority triage threshold).

---

## 7. Packaged interface

```python
build_wdvps(variants_df, master, domain_map, outdir,
            plddt_track=None,
            prevalence=1/30000, penetrance=0.9, max_allele_fraction=0.15,
            weights=None)   # -> DataFrame: 5 axes + WD_VPS + reasoning
```

`variants_df` needs: `hgvsp`, `pos`, optional `resnum`, `maf` (the population allele frequency the caller wants scored), and any of `revel / alphamissense / esm2_llr / evo2_delta_ll / cadd` plus categorical calls. To score a different population, pass its `max_allele_fraction` (and prevalence/penetrance) — the frequency axis and every WD-VPS recompute accordingly. Helper `wdvps_domain_criticality(master, domain_map)` produces the per-module table. Wired into `run_pipeline` as stage 5d.

---

*Research-triage tool for Wilson disease VUS prioritization. Not a clinical diagnostic. ATP7B / GRCh38.*
