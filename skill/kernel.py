"""Reusable helpers for the VPS (Variant Priority Score) pipeline.

VPS is an inheritance-aware research-triage score for novel/uncertain variants:
100 x weighted mean of 5 axes in [0,1] (pathogenicity 0.30, population frequency
0.25, module criticality 0.20, regional density 0.15, structure 0.10; missing
axes renormalised). Frequency axis uses the Whiffin/Ware Max Credible Allele
Frequency, chosen by inheritance mode. See SKILL.md for the end-to-end workflow.
"""
import math

VPS_WEIGHTS = {"pathogenicity": 0.30, "frequency": 0.25, "domain": 0.20,
               "density": 0.15, "structure": 0.10}
PM2 = 1e-4


def mcaf(prevalence, penetrance, max_allele_fraction, inheritance="AR"):
    """Inheritance-aware Maximum Credible Allele Frequency (Whiffin/Ware, 2017).

    AR (recessive): sqrt(prevalence/penetrance) * max_allele_fraction
    AD (dominant) : (prevalence/penetrance)     * max_allele_fraction   (linear)
    XL (X-linked hemizygous): prevalence/penetrance
    """
    inh = str(inheritance).upper()
    ratio = prevalence / penetrance
    if inh in ("AR", "RECESSIVE"):
        return math.sqrt(ratio) * max_allele_fraction
    if inh in ("AD", "DOMINANT"):
        return ratio * max_allele_fraction
    if inh in ("XL", "X-LINKED", "XLR", "XLD", "X"):
        return ratio
    return math.sqrt(ratio) * max_allele_fraction


def residue_from_hgvsp(h):
    """Extract the 1-based residue number from an HGVS protein string."""
    import re
    if not isinstance(h, str):
        return None
    m = re.search(r"p\.[A-Za-z]{3}(\d+)", h) or re.search(r"p\.[A-Z](\d+)", h)
    return int(m.group(1)) if m else None


def freq_axis(maf, mcaf_value, inheritance="AR"):
    """Population-frequency axis. Returns (score in [0,1], reason)."""
    import pandas as pd
    if maf is None or (isinstance(maf, float) and pd.isna(maf)):
        return 0.6, "AF unknown -> neutral prior"
    maf = float(maf)
    if maf <= PM2:
        return 1.0, f"AF {maf:.1e} <= PM2 -- rarity consistent with pathogenic"
    if maf >= mcaf_value:
        return 0.0, (f"AF {maf:.1e} >= {str(inheritance).upper()} MCAF "
                     f"({mcaf_value:.1e}) -- too common for a penetrant allele")
    frac = (math.log10(maf) - math.log10(PM2)) / (math.log10(mcaf_value) - math.log10(PM2))
    return round(1 - frac, 3), f"AF {maf:.1e} between PM2 and MCAF -- partial support"


def module_criticality(master, domain_map, mech_prior=None):
    """Per-domain criticality = 0.6*observed P/LP-fraction + 0.4*mechanistic prior.

    master: DataFrame with columns consensus_class (P/LP|B/LB|VUS|...) and residue.
    domain_map: DataFrame with functional_domain, aa_start, aa_end.
    Returns a DataFrame indexed by domain with a `criticality` column.
    """
    import pandas as pd
    m = master.dropna(subset=["residue"]).copy()
    m["residue"] = m["residue"].astype(int)
    dm = domain_map.copy()
    dm["span"] = dm.aa_end - dm.aa_start

    def dom_of(res):
        h = dm[(dm.aa_start <= res) & (dm.aa_end >= res)]
        return h.sort_values("span").iloc[0].functional_domain if len(h) else "Outside/linker"
    m["dom"] = m.residue.apply(dom_of)

    def bk(c):
        c = str(c)
        return "plp" if c in ("P", "LP", "P/LP") else ("blb" if c in ("B", "LB", "B/LB") else "other")
    m["bk"] = m.consensus_class.apply(bk)
    e = m[m.bk.isin(["plp", "blb"])].groupby("dom").bk.value_counts().unstack(fill_value=0)
    if not len(e):
        return pd.DataFrame(columns=["criticality"])
    e["total"] = e.sum(axis=1)
    e["plp_frac"] = e.get("plp", 0) / e.total
    prior = mech_prior or {}
    e["mech"] = [prior.get(d, 0.4) for d in e.index]
    e["criticality"] = (0.6 * e.plp_frac + 0.4 * e.mech).round(3)
    return e


def score_variants(variants_df, master, domain_map, plddt_track=None,
                   prevalence=None, penetrance=0.9, max_allele_fraction=0.15,
                   inheritance="AR", weights=None):
    """Score variants with the 5-axis inheritance-aware VPS.

    variants_df needs: hgvsp, resnum (or derivable from hgvsp), maf (population
    allele freq; use a tiny value like 1e-6 for gnomAD-absent novel variants),
    and any of revel/alphamissense/esm2_llr/evo2_delta_ll/cadd plus categorical
    calls (sift/polyphen2/primateai/provean/clinpred/bayesdel/metasvm/am_pred).
    Returns a DataFrame with the 5 axes, VPS, and a reasoning string.
    """
    import pandas as pd, numpy as np
    if prevalence is None: prevalence = 1/30000
    W = weights or dict(VPS_WEIGHTS)
    MC = mcaf(prevalence, penetrance, max_allele_fraction, inheritance)
    crit = module_criticality(master, domain_map)
    DOMCRIT = dict(zip(crit.index, crit.criticality)) if len(crit) else {}
    dm = domain_map.copy(); dm["span"] = dm.aa_end - dm.aa_start

    def dom_of(res):
        if res is None or pd.isna(res): return "Outside/linker"
        h = dm[(dm.aa_start <= res) & (dm.aa_end >= res)]
        return h.sort_values("span").iloc[0].functional_domain if len(h) else "Outside/linker"

    mm = master.dropna(subset=["residue"]).copy(); mm["residue"] = mm["residue"].astype(int)
    plp_res = mm[mm.consensus_class.apply(lambda c: str(c) in ("P","LP","P/LP"))].residue.values
    blb_res = mm[mm.consensus_class.apply(lambda c: str(c) in ("B","LB","B/LB"))].residue.values
    plddt_map = {}
    if plddt_track is not None and "residue" in getattr(plddt_track, "columns", []):
        plddt_map = dict(zip(plddt_track.residue.astype(int), plddt_track.plddt))

    def pn_esm(x): return min(1, max(0, -x/8)) if pd.notna(x) else None
    def pn_cadd(x): return min(1, max(0, (x-10)/30)) if pd.notna(x) else None

    def path_axis(r):
        probs = [p for p in [r.get("revel"), r.get("alphamissense"), pn_esm(r.get("esm2_llr")),
                 pn_esm(r.get("evo2_delta_ll")), pn_cadd(r.get("cadd"))]
                 if p is not None and pd.notna(p)]
        calls = []
        for col, dam in [("sift", {"D"}), ("polyphen2", {"D","P"}), ("primateai", {"D"}),
                         ("provean", {"D"}), ("clinpred", {"D"}), ("bayesdel", {"D"}),
                         ("metasvm", {"D"}), ("am_pred", {"P","A"})]:
            v = r.get(col)
            if pd.notna(v) and str(v) != "": calls.append(1 if str(v) in dam else 0)
        conc = round(sum(calls)/len(calls), 3) if calls else None
        if not probs: return None, conc
        mp = float(np.mean(probs)); sc = 0.7*mp + 0.3*conc if conc is not None else mp
        return round(sc, 3), conc

    def density(res, win=25):
        if res is None or pd.isna(res): return None
        p = int(((plp_res >= res-win) & (plp_res <= res+win)).sum())
        b = int(((blb_res >= res-win) & (blb_res <= res+win)).sum())
        if p + b == 0: return 0.0
        return round(min(1, max(0, (p-b)/(p+b+5) * 1.5)), 3)

    rows = []
    for _, r in variants_df.iterrows():
        res = r.get("resnum")
        if res is None or (isinstance(res, float) and pd.isna(res)):
            res = residue_from_hgvsp(r.get("hgvsp"))
        pa, conc = path_axis(r)
        fa, freason = freq_axis(r.get("maf"), MC, inheritance)
        dom = dom_of(res)
        da = DOMCRIT.get(dom)
        de = density(res)
        st = (plddt_map.get(int(res))/100.0) if (res is not None and not pd.isna(res)
              and int(res) in plddt_map) else None
        axes = {"pathogenicity": pa, "frequency": fa, "domain": da, "density": de, "structure": st}
        avail = {k: v for k, v in axes.items() if v is not None}
        wsum = sum(W[k] for k in avail)
        vps = round(100 * sum(W[k]*avail[k] for k in avail)/wsum, 1) if wsum else None
        rows.append({"hgvsp": r.get("hgvsp"), "resnum": res, "domain": dom,
                     "ax_pathogenicity": pa, "ax_frequency": fa, "ax_domain": da,
                     "ax_density": de, "ax_structure": st, "VPS": vps,
                     "reasoning": f"{freason}; module '{dom}' criticality "
                                  f"{da if da is not None else 'n/a'}; "
                                  f"{len(avail)}/5 axes available."})
    return pd.DataFrame(rows)
