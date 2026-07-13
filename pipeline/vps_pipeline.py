"""
Wilson Disease VUS-Resolution Pipeline — reusable, chainable stages.

Design: a desktop app calls Claude Science as an API. Each stage is a pure
function reading/writing files under a run directory, so stages can run
independently or chained. Entry point: run_pipeline(phenotype, vcf_path).

Stages
  1  phenotype -> tiered gene panel        (build_panel)
  2  reference index (ClinVar+gnomAD-SAS+WilsonGen, tri-indexed)  (build_reference)
  3  VCF -> annotate against reference      (annotate_vcf)
  4  ACMG classification + triage           (classify_acmg)
  5  proximity + population evidence         (proximity_scan)
  5b model & structural scoring:
       build_esm2_scores      ESM-2 650M masked-marginal LLR (remote GPU, e.g. Modal A100)
       build_evo2_scores      Evo2-40B zero-shot dLL           (NVIDIA NIM health API)
       build_alphafold_context per-residue pLDDT               (AlphaFold DB / EBI)
  5c visualization:
       build_chromosome_plot  variants along the locus, colored by class
       build_maps             worldwide variant-origin choropleths (WilsonGen geography)
  6  interactive dashboard HTML              (build_dashboard)

Analysis locations: panel/reference/annotate/ACMG/proximity/maps/chromosome run
locally; ESM-2 runs on a remote GPU (Modal); Evo2 calls the NVIDIA NIM cloud
API; AlphaFold structure is fetched precomputed from AlphaFold DB (EBI).

Connectors used (via Claude Science host.mcp): variants (gnomAD/ClinVar/dbSNP),
clinical-genomics (ClinGen), genes-ontologies (MyGene/UniProt), genomes
(Ensembl), protein-annotation (InterPro/Pfam). Local DBs: ClinVar
variant_summary.txt, gnomAD v4.1.1 per-chrom VCFs (AF_sas), dbSNP GCF.
Curated source: WilsonGen (clingen.igib.res.in) for ATP7B.

NOT clinical-grade. A variant-prioritization aid; every VUS needs
confirmatory review.
"""
import os, json, re, math
import pandas as pd, numpy as np

# ---------------------------------------------------------------- config
def load_phenotype_config(path):
    """Stage 1 input: a phenotype JSON (see config/phenotype_wilson.json)."""
    return json.load(open(path))

# ---------------------------------------------------------------- stage 1
def build_panel(config, outdir):
    """phenotype config -> panel_genes.csv (Core + candidate-modifier tiers)."""
    os.makedirs(outdir, exist_ok=True)
    rows=[]
    for tier, spec in config["tiers"].items():
        for g in spec["genes"]:
            rows.append(dict(gene=g, tier=tier, rationale=spec["rationale"]))
    df=pd.DataFrame(rows)
    df.to_csv(f"{outdir}/panel_genes.csv", index=False)
    return df

# ---------------------------------------------------------------- stage 2
STAR_MAP={"practice guideline":4,"reviewed by expert panel":3,
 "criteria provided, multiple submitters, no conflicts":2,
 "criteria provided, conflicting classifications":1,"criteria provided, single submitter":1,
 "no assertion criteria provided":0,"no classification provided":0,
 "no classification for the single variant":0}

def _sig_bucket(s):
    s=str(s).lower()
    if "conflicting" in s: return "Conflicting"
    if "pathogenic/likely pathogenic" in s: return "P/LP"
    if "benign/likely benign" in s: return "B/LB"
    if s.startswith("pathogenic"): return "Pathogenic"
    if "likely pathogenic" in s: return "Likely pathogenic"
    if "uncertain" in s: return "VUS"
    if s.startswith("benign"): return "Benign"
    if "likely benign" in s: return "Likely benign"
    return "Other"

def _residue(hgvsp):
    if not isinstance(hgvsp,str): return np.nan
    m=re.search(r"p\.[A-Za-z]{3}(\d+)", hgvsp)
    return int(m.group(1)) if m else np.nan

def _domain_of(res, domain_map):
    if pd.isna(res): return ""
    for _,r in domain_map.iterrows():
        if r.aa_start <= res <= r.aa_end: return r.functional_domain
    return "Outside annotated domains"

def _norm_c(x):
    if not isinstance(x,str): return ""
    m=re.search(r"c\\.[0-9_\\-\\+\\*]+[ACGT]*>?[ACGT]*|c\\.[0-9_\\-\\+\\*]+(?:del|dup|ins)[ACGT]*", x)
    return m.group(0) if m else ""

def build_reference(clinvar_parsed_csv, gnomad_parsed_csv, wilsongen_parsed_csv,
                    domain_map_csv, outdir, gene="ATP7B"):
    """Pool ClinVar (GRCh38 backbone) + gnomAD (SAS freq) + WilsonGen (curated
    ACMG) into a tri-indexed master (rsID / genomic pos / HGVSp-residue /
    functional domain). Inputs are the per-source parsed CSVs (see raw_pulls/).
    Writes <gene>_master_reference.csv/parquet + P/LP, B/LB, VUS splits.
    Returns the master DataFrame."""
    os.makedirs(outdir, exist_ok=True)
    cv=pd.read_csv(clinvar_parsed_csv, dtype=str, low_memory=False)
    gn=pd.read_csv(gnomad_parsed_csv, low_memory=False)
    wg=pd.read_csv(wilsongen_parsed_csv, dtype=str, low_memory=False)
    fd=pd.read_csv(domain_map_csv)
    cv["pos"]=pd.to_numeric(cv["pos"],errors="coerce"); gn["pos"]=pd.to_numeric(gn["pos"],errors="coerce")
    cv["residue"]=cv["hgvsp"].apply(_residue); cv["hgvsc_n"]=cv["hgvsc"].apply(_norm_c)
    wg["hgvsc_n"]=wg["hgvsc_wg"].apply(_norm_c)
    # gnomAD SAS lookup by pos-ref-alt
    gn["key"]=gn.pos.astype("Int64").astype(str)+"-"+gn.ref.astype(str)+"-"+gn.alt.astype(str)
    gcols=[c for c in ["AF","AF_sas","AC_sas","AN_sas","nhomalt_sas","AF_grpmax","filt"] if c in gn]
    gnsub=gn[["key"]+gcols].drop_duplicates("key")
    # WilsonGen indexed three ways
    def wg_index(df,k):
        d=df[df[k].astype(str).str.len()>0]
        return d.groupby(k).agg(wg_acmg=("acmg_wg",lambda s:s.mode().iat[0] if len(s.mode()) else s.iloc[0]),
            wg_clnsig=("clnsig_wg",lambda s:s.mode().iat[0] if len(s.mode()) else s.iloc[0]),
            wg_india=("population",lambda s:(s=="India").any())).reset_index()
    wr,wc,wp=wg_index(wg,"rsid"),wg_index(wg,"hgvsc_n"),wg_index(wg,"hgvsp_wg")
    # ClinVar backbone + gnomAD + WilsonGen (priority rsid>hgvsc>hgvsp)
    m=cv.copy(); m["chrom"]="chr13"; m["assembly"]="GRCh38"
    m["gnkey"]=m.pos.astype("Int64").astype(str)+"-"+m.ref.astype(str)+"-"+m.alt.astype(str)
    m=m.merge(gnsub,left_on="gnkey",right_on="key",how="left")
    for c in ["wg_acmg","wg_clnsig","wg_match_by"]: m[c]=pd.Series([pd.NA]*len(m),dtype="object")
    m["wg_india"]=pd.Series([pd.NA]*len(m),dtype="object")
    for wtab,lk,rk,tag in [(wr,"rsid","rsid","rsid"),(wc,"hgvsc_n","hgvsc_n","hgvsc"),(wp,"hgvsp","hgvsp_wg","hgvsp")]:
        need=m["wg_acmg"].isna().values
        j=m.merge(wtab,left_on=lk,right_on=rk,how="left",suffixes=("","_w"))
        take=need & j["wg_acmg_w"].notna().values
        for col in ["wg_acmg","wg_clnsig","wg_india"]: m.loc[take,col]=j.loc[take,col+"_w"].values
        m.loc[take,"wg_match_by"]=tag
    m["residue"]=cv["residue"]; m["functional_domain"]=m["residue"].apply(lambda r:_domain_of(r,fd))
    m["source"]="ClinVar backbone"
    # consensus classification (ClinVar primary, WilsonGen corroborating)
    def _norm(x):
        x=str(x).lower()
        if "likely pathogenic" in x: return "LP"
        if "pathogenic" in x and "/" in x: return "P/LP"
        if x.startswith("pathogenic"): return "P"
        if "uncertain" in x or x.startswith("vus"): return "VUS"
        if "likely benign" in x: return "LB"
        if "benign" in x and "/" in x: return "B/LB"
        if x.startswith("benign"): return "B"
        if "conflicting" in x: return "Conflicting"
        return ""
    def _safe(x):
        return "" if (x is None or x is pd.NA or (isinstance(x,float) and pd.isna(x))) else str(x)
    def _consensus(row):
        c=_norm(_safe(row.get("sig_bucket"))); w=_norm(_safe(row.get("wg_acmg")))
        if c and w:
            rank={"P":5,"P/LP":4,"LP":4,"VUS":3,"Conflicting":3,"LB":2,"B/LB":1,"B":1}
            agree=({c,w}<={"P","P/LP","LP"}) or ({c,w}<={"B","B/LB","LB"}) or (c==w)
            return (c if rank.get(c,0)>=rank.get(w,0) else w),("concordant" if agree else "discordant")
        return (c or w or "Unclassified"),("clinvar_only" if c else ("wilsongen_only" if w else "none"))
    cons=m.apply(lambda r: pd.Series(_consensus(r)),axis=1)
    m["consensus_class"]=cons[0]; m["source_concordance"]=cons[1]
    out=f"{outdir}/{gene.lower()}_master_reference"
    m.to_csv(out+".csv",index=False); m.to_parquet(out+".parquet",index=False)
    m[m.consensus_class.isin(["P","P/LP","LP"])].to_csv(f"{outdir}/{gene.lower()}_plp.csv",index=False)
    m[m.consensus_class.isin(["B","B/LB","LB"])].to_csv(f"{outdir}/{gene.lower()}_blb.csv",index=False)
    m[m.consensus_class.isin(["VUS","Conflicting","Unclassified"])].to_csv(f"{outdir}/{gene.lower()}_vus.csv",index=False)
    return m

def load_reference(master_csv):
    m=pd.read_csv(master_csv, low_memory=False)
    m["pos"]=pd.to_numeric(m["pos"],errors="coerce")
    m["residue"]=pd.to_numeric(m["residue"],errors="coerce")
    return m

# ---------------------------------------------------------------- stage 3
def parse_vcf(path):
    recs=[]
    for line in open(path):
        if line.startswith("#"): continue
        f=line.rstrip("\n").split("\t")
        info=dict(kv.split("=") for kv in f[7].split(";") if "=" in kv)
        recs.append(dict(chrom=f[0], pos=int(f[1]), vcf_id=f[2], ref=f[3], alt=f[4],
                         filter=f[6], gene=info.get("GENE",""),
                         genotype=f[9] if len(f)>9 else ""))
    return pd.DataFrame(recs)

def annotate_vcf(vcf_path, master, panel_genes, outdir):
    """Restrict VCF to panel, match each variant to the reference by
    pos+ref+alt then rsID. Writes annotated_variants.csv."""
    os.makedirs(outdir, exist_ok=True)
    vcf=parse_vcf(vcf_path)
    if panel_genes:
        vcf=vcf[vcf.gene.isin(set(panel_genes)) | (vcf.gene=="")].copy()
    by_key=master.set_index(master.pos.astype("Int64").astype(str)+"-"+master.ref.astype(str)+"-"+master.alt.astype(str))
    by_rs=master[master.rsid.notna()].drop_duplicates("rsid").set_index("rsid")
    cols=["consensus_class","source_concordance","hgvsc","hgvsp","residue","functional_domain",
          "clinsig","review_status","review_stars","n_submitters","VariationID","PhenotypeList",
          "AF","AF_sas","AC_sas","AN_sas","AF_grpmax","wg_acmg","wg_clnsig","wg_india","wg_match_by"]
    def match(r):
        k=f"{r.pos}-{r.ref}-{r.alt}"
        if k in by_key.index:
            row=by_key.loc[k]; row=row.iloc[0] if hasattr(row,"iloc") and row.ndim>1 else row
            return {c:row.get(c) for c in cols}|{"match_method":"pos+ref+alt"}
        if r.vcf_id in by_rs.index:
            row=by_rs.loc[r.vcf_id]
            return {c:row.get(c) for c in cols}|{"match_method":"rsid"}
        return {c:None for c in cols}|{"match_method":"no_match"}
    matched=vcf.apply(lambda r: pd.Series(match(r)), axis=1)
    ann=pd.concat([vcf.reset_index(drop=True), matched.reset_index(drop=True)], axis=1)
    ann.to_csv(f"{outdir}/annotated_variants.csv", index=False)
    return ann

# ---------------------------------------------------------------- stage 4
def classify_acmg(ann, plp_ref, outdir, recessive=True, missense_constrained=False,
                  ba1=0.05, bs1=0.009, pm2=0.0001):
    """Apply transparent ACMG criteria. recessive/missense_constrained tune
    PP2 applicability (ATP7B: recessive, not constrained -> no PP2)."""
    os.makedirs(outdir, exist_ok=True)
    plp_ref=plp_ref.copy(); plp_ref["residue"]=pd.to_numeric(plp_ref["residue"],errors="coerce")
    plp_res=set(plp_ref.residue.dropna().astype(int))
    by_res=plp_ref.dropna(subset=["residue"]).groupby(plp_ref.residue.dropna().astype(int))
    def one(r):
        crit=[]
        af=r.get("AF_sas"); af=af if pd.notna(af) else r.get("AF")
        stars=r.get("review_stars"); res=r.get("residue")
        dom=str(r.get("functional_domain")); hgvsp=str(r.get("hgvsp")); cvsig=str(r.get("clinsig"))
        if pd.notna(af) and af>=ba1: crit.append(("BA1","stand-alone benign",f"AF={af:.3g}>=5%"))
        elif pd.notna(af) and af>=bs1: crit.append(("BS1","strong benign",f"AF={af:.3g}>=0.9%"))
        if pd.isna(af) or af<=pm2: crit.append(("PM2","moderate path",f"absent/ultra-rare"))
        if pd.notna(res) and int(res) in plp_res:
            same=by_res.get_group(int(res))
            if (same.hgvsp==hgvsp).any(): crit.append(("PS1","strong path","same aa change as known pathogenic"))
            else: crit.append(("PM5","moderate path",f"different change at pathogenic residue {int(res)}"))
        if any(k in dom for k in ["Copper","catalytic","ATPase","phosphorylation"]):
            crit.append(("PM1","moderate path",f"critical domain: {dom}"))
        if stars and stars>=2 and "athogenic" in cvsig: crit.append(("PP5","supporting path",f"ClinVar {int(stars)}* {cvsig}"))
        if stars and stars>=2 and "enign" in cvsig: crit.append(("BP6","supporting benign",f"ClinVar {int(stars)}* {cvsig}"))
        if missense_constrained and "missense" in str(r.get("consequence","")): crit.append(("PP2","supporting path","missense-constrained gene"))
        def has(p): return [c for c in crit if c[0].startswith(p)]
        pvs,ps,pm,pp=has("PVS"),has("PS"),has("PM"),has("PP")
        ba,bs,bp=has("BA"),has("BS"),has("BP")
        path=None
        if (len(pvs)>=1 and (len(ps)>=1 or len(pm)>=2 or (len(pm)==1 and len(pp)==1) or len(pp)>=2)) or len(ps)>=2 \
           or (len(ps)==1 and (len(pm)>=3 or (len(pm)>=2 and len(pp)>=2))): path="Pathogenic"
        elif (len(pvs)==1 and len(pm)==1) or (len(ps)==1 and 1<=len(pm)<=2) or (len(ps)==1 and len(pp)>=2) \
           or len(pm)>=3 or (len(pm)==2 and len(pp)>=2): path="Likely pathogenic"
        ben=None
        if len(ba)>=1 or len(bs)>=2: ben="Benign"
        elif (len(bs)==1 and len(bp)==1) or len(bp)>=2: ben="Likely benign"
        cls="VUS (conflicting)" if (path and ben) else (path or ben or "VUS")
        return pd.Series({"acmg_class":cls,
                          "acmg_criteria":"; ".join(f"{c[0]}({c[2]})" for c in crit) or "none met"})
    out=pd.concat([ann, ann.apply(one,axis=1)], axis=1)
    out["triage_group"]=np.where(out.acmg_class.str.contains("Pathogenic",case=False,na=False)&~out.acmg_class.str.contains("VUS"),
        "Confirmed pathogenic (reportable)",
        np.where(out.acmg_class.str.contains("VUS",na=False),"VUS - needs resolution",
        np.where(out.acmg_class.str.contains("Benign",na=False),"Benign - deprioritized","No ClinVar record")))
    out.to_csv(f"{outdir}/classified_variants.csv", index=False)
    # brief Step 2 ambiguous set = VUS + Benign + no-record
    amb=out[out.triage_group!="Confirmed pathogenic (reportable)"].copy()
    amb.to_csv(f"{outdir}/ambiguous_working_set.csv", index=False)
    return out, amb

# ---------------------------------------------------------------- stage 5
def proximity_scan(working, master, outdir, window=1_000_000):
    """For each working-set variant: P/LP within +/-window, nearest same-
    domain/same-residue P/LP, distances, ClinVar submission counts."""
    os.makedirs(outdir, exist_ok=True)
    plp=master[master.consensus_class.isin(["P","P/LP","LP"])].dropna(subset=["pos"]).copy()
    rows=[]
    for _,v in working.iterrows():
        vpos=v.get("pos"); hg=str(v.get("hgvsp") or "")
        m=re.search(r"p\.[A-Za-z]{3}(\d+)",hg); vres=int(m.group(1)) if m else np.nan
        vdom=str(v.get("functional_domain"))
        if pd.isna(vpos): continue
        win=plp[(plp.pos>=vpos-window)&(plp.pos<=vpos+window)].copy()
        win["d"]=(win.pos-vpos).abs().astype(int)
        sd=win[win.functional_domain==vdom].sort_values("d")
        nr=win.sort_values("d").iloc[0] if len(win) else None
        rows.append(dict(variant_pos=int(vpos), rsid=v.get("vcf_id"), hgvsp=hg or "-",
            functional_domain=vdom, acmg_class=v.get("acmg_class"),
            n_plp_within_1mb=len(win),
            nearest_plp_hgvsp=(nr.hgvsp if nr is not None else None),
            nearest_plp_class=(nr.consensus_class if nr is not None else None),
            nearest_plp_distance_bp=(int(nr.d) if nr is not None else None),
            nearest_plp_disease=(str(nr.PhenotypeList)[:60] if nr is not None else None),
            nearest_plp_submissions=(nr.n_submitters if nr is not None else None),
            same_domain_plp_count=len(sd),
            same_residue_plp_flag=bool(pd.notna(vres) and (plp.residue==vres).any()),
            same_change_plp_flag=bool((plp.hgvsp==hg).any())))
    df=pd.DataFrame(rows)
    df.to_csv(f"{outdir}/proximity_evidence.csv", index=False)
    return df

# ------------------------------------------------- stage 5b: model scores
def build_alphafold_context(uniprot, variants_df, outdir, af_dir=None):
    """Fetch (or read) the AlphaFold model for `uniprot`, extract per-residue
    pLDDT, and annotate each variant residue with pLDDT + confidence band.
    af_dir: directory holding AF-<uniprot>-F1-model_v*.pdb (else fetched from
    AlphaFold DB). Returns a DataFrame keyed by residue. Runs where AlphaFold
    DB (EBI) is reachable; the .cif is used by the dashboard Mol* viewer."""
    import urllib.request, glob
    os.makedirs(outdir, exist_ok=True)
    pdb=None
    if af_dir:
        hits=sorted(glob.glob(f"{af_dir}/AF-{uniprot}-F1-model_v*.pdb"))
        pdb=hits[-1] if hits else None
    if pdb is None:
        meta=json.loads(urllib.request.urlopen(
            f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot}", timeout=60).read())[0]
        pdb=f"{outdir}/AF-{uniprot}.pdb"
        urllib.request.urlretrieve(meta["pdbUrl"], pdb)
    plddt={}
    for line in open(pdb):
        if line.startswith("ATOM") and line[12:16].strip()=="CA":
            plddt[int(line[22:26])]=float(line[60:66])
    def band(p):
        if p is None or pd.isna(p): return "no model"
        return ("very high (pLDDT>=90)" if p>=90 else "confident (70-90)" if p>=70
                else "low (50-70)" if p>=50 else "very low / disordered (<50)")
    df=variants_df.copy()
    df["residue"]=pd.to_numeric(df.get("residue"), errors="coerce")
    df["af_plddt"]=df["residue"].map(plddt)
    df["af_confidence"]=df["af_plddt"].apply(band)
    out=df.dropna(subset=["residue"]).drop_duplicates("residue")[
        ["residue","functional_domain","af_plddt","af_confidence"]].sort_values("residue")
    out.to_csv(f"{outdir}/alphafold_context.csv", index=False)
    return out

def build_esm2_scores(sequence, variants_df, outdir, compute=None,
                      image=None, gpu="A100"):
    """Score missense variants with ESM-2 650M masked-marginal LLR on a remote
    GPU. `compute` is a host.compute target; if None, returns the prepared
    job script + inputs without dispatching (caller runs it). variants_df needs
    columns wt,resnum,mt. Returns path spec; the harvested esm2_scores.csv has
    columns hgvsp,esm2_llr (negative => deleterious)."""
    os.makedirs(outdir, exist_ok=True)
    json.dump({"sequence":sequence}, open(f"{outdir}/atp7b_sequence.json","w"))
    variants_df.to_csv(f"{outdir}/esm_variants_to_score.csv", index=False)
    # the scoring script ships in the skill; see stage_esm/run_esm2.py
    return {"script":"run_esm2.py","inputs":["run_esm2.py","atp7b_sequence.json",
            "esm_variants_to_score.csv"],"output":"out/esm2_scores.csv",
            "note":"dispatch via host.compute.create(...).submit_job on a GPU image with esm+transformers+torch"}

def build_evo2_scores(variants, outdir, api_key, species="human", L=1024):
    """Evo2-40B zero-shot delta-log-likelihood (logP(alt)-logP(ref)) via NVIDIA
    NIM for each variant (list of dicts: name,pos,ref,alt on GRCh38 chr13).
    Genomic windows from Ensembl REST. Returns DataFrame; more negative
    evo2_delta_ll => alt more strongly disfavored. Requires network access to
    health.api.nvidia.com and Ensembl."""
    import urllib.request, numpy as np, time
    os.makedirs(outdir, exist_ok=True)
    GEN="https://health.api.nvidia.com/v1/biology/arc/evo2-40b/generate"
    BID={b:ord(b) for b in "ACGT"}
    def logits(prefix):
        body=json.dumps({"sequence":prefix,"num_tokens":1,"top_k":1,"enable_logits":True}).encode()
        req=urllib.request.Request(GEN,data=body,method="POST",headers={
            "Authorization":f"Bearer {api_key}","Content-Type":"application/json","Accept":"application/json"})
        return np.array(json.loads(urllib.request.urlopen(req,timeout=120).read())["logits"])[0]
    rows=[]
    for v in variants:
        s=v["pos"]-L
        url=(f"https://rest.ensembl.org/sequence/region/{species}/13:{s}..{v['pos']+4}"
             "?content-type=text/plain;coord_system_version=GRCh38")
        seq=urllib.request.urlopen(url,timeout=30).read().decode().strip().upper()
        center=v["pos"]-s
        if seq[center]!=v["ref"]:
            rows.append(dict(variant=v["name"],evo2_delta_ll=None,note="ref mismatch")); continue
        lg=logits(seq[:center]); lp=lg-np.log(np.sum(np.exp(lg-lg.max())))-lg.max()
        rows.append(dict(variant=v["name"],pos=v["pos"],ref=v["ref"],alt=v["alt"],
            evo2_logp_ref=round(float(lp[BID[v["ref"]]]),3),
            evo2_logp_alt=round(float(lp[BID[v["alt"]]]),3),
            evo2_delta_ll=round(float(lp[BID[v["alt"]]]-lp[BID[v["ref"]]]),3)))
        time.sleep(1)
    df=pd.DataFrame(rows); df.to_csv(f"{outdir}/evo2_scores.csv", index=False)
    return df

def build_chromosome_plot(master, outdir, examples=None, chrom="13",
                          lo=51_925_000, hi=52_013_000):
    """Lollipop of all variants along the genomic locus, colored by
    consensus_class. Writes chromosome_variant_plot.png (matplotlib) and
    .html (plotly, for the dashboard)."""
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt, numpy as np
    os.makedirs(outdir, exist_ok=True)
    m=master.copy(); m["pos"]=pd.to_numeric(m["pos"],errors="coerce")
    loc=m[(m.pos>=lo)&(m.pos<=hi)].copy()
    def g(c): c=str(c); return ("P/LP" if c in ("P","LP","P/LP") else "B/LB" if c in ("B","LB","B/LB")
        else c if c in ("VUS","Conflicting") else "Unclassified")
    loc["grp"]=loc.consensus_class.apply(g)
    col={"P/LP":"#c0392b","VUS":"#8e44ad","B/LB":"#27ae60","Conflicting":"#e67e22","Unclassified":"#95a5a6"}
    rng=np.random.default_rng(7); fig,ax=plt.subplots(figsize=(9,3.6))
    for k in ["B/LB","Unclassified","Conflicting","VUS","P/LP"]:
        d=loc[loc.grp==k]; y=rng.uniform(0,1,len(d))
        ax.scatter(d.pos/1e6,y,s=14 if k=="P/LP" else 8,c=col[k],
                   alpha=0.8 if k=="P/LP" else 0.5,label=f"{k} (n={len(d)})")
    for nm,p in (examples or {}).items():
        ax.axvline(p/1e6,color="#111",lw=0.8,ls="--",alpha=0.7)
    ax.set_yticks([]); ax.set_xlabel(f"chr{chrom} genomic position (Mb)")
    ax.legend(loc="upper center",bbox_to_anchor=(0.5,-0.18),ncol=5,frameon=False,fontsize=7)
    fig.tight_layout(); fig.savefig(f"{outdir}/chromosome_variant_plot.png",dpi=200,bbox_inches="tight")
    return f"{outdir}/chromosome_variant_plot.png"

def build_maps(wilsongen_df, outdir, name2iso=None):
    """Aggregate WilsonGen variant reports by country of origin -> per-country
    CSV + interactive plotly choropleths (total + P/LP burden). Requires a
    country->ISO3 map (a default covering the WilsonGen countries is used)."""
    os.makedirs(outdir, exist_ok=True)
    N2I=name2iso or _DEFAULT_ISO3
    w=wilsongen_df[wilsongen_df.population.notna() & (wilsongen_df.population!="NA")].copy()
    w["is_plp"]=w.get("acmg_wg","").astype(str).str.lower().str.startswith("pathogenic") | \
                w.get("acmg_wg","").astype(str).str.lower().str.contains("likely pathogenic")
    w["iso3"]=w.population.map(N2I)
    bc=w.dropna(subset=["iso3"]).groupby(["population","iso3"]).agg(
        total_variants=("population","count"), plp_variants=("is_plp","sum")).reset_index()
    bc["plp_variants"]=bc.plp_variants.astype(int)
    bc.to_csv(f"{outdir}/variant_origin_by_country.csv", index=False)
    try:
        import plotly.graph_objects as go
        agg=bc.groupby("iso3").agg(total_variants=("total_variants","sum"),
            plp_variants=("plp_variants","sum")).reset_index()
        for z,fn,sc in [("total_variants","world_variant_map","YlOrRd"),
                        ("plp_variants","world_plp_map","Reds")]:
            f=go.Figure(go.Choropleth(locations=agg.iso3,z=agg[z],locationmode="ISO-3",colorscale=sc))
            f.update_layout(geo=dict(projection_type="natural earth"),margin=dict(l=0,r=0,t=0,b=0),height=400)
            f.write_html(f"{outdir}/{fn}.html", include_plotlyjs="cdn")
    except ImportError:
        pass
    return bc

_DEFAULT_ISO3={'China':'CHN','India':'IND','Italy':'ITA','United Kingdom':'GBR','Germany':'DEU',
 'Japan':'JPN','Korea':'KOR','Egypt':'EGY','Turkey':'TUR','Spain':'ESP','Taiwan':'TWN','France':'FRA',
 'USA':'USA','United States':'USA','Poland':'POL','Brazil':'BRA','Netherlands':'NLD','Sweden':'SWE',
 'Greece':'GRC','Austria':'AUT','Hungary':'HUN','Russia':'RUS','Iran':'IRN','Saudi Arabia':'SAU',
 'Israel':'ISR','Canada':'CAN','Australia':'AUS','Belgium':'BEL','Switzerland':'CHE','Czech Republic':'CZE',
 'Czechoslovakia':'CZE','Portugal':'PRT','Denmark':'DNK','Norway':'NOR','Finland':'FIN','Ireland':'IRL',
 'Romania':'ROU','Bulgaria':'BGR','Serbia':'SRB','Croatia':'HRV','Thailand':'THA','Vietnam':'VNM',
 'Indonesia':'IDN','Malaysia':'MYS','Philippines':'PHL','Pakistan':'PAK','Bangladesh':'BGD',
 'Sri Lanka':'LKA','Mexico':'MEX','Argentina':'ARG','Chile':'CHL','Tunisia':'TUN','Morocco':'MAR',
 'Algeria':'DZA','Lebanon':'LBN','Jordan':'JOR','Sardinia':'ITA','Sicily':'ITA'}

# ---------------------------------------------------------------- stage 6
def build_dashboard(classified, proximity, master, outdir, template_html=None,
                    patient="PATIENT", phenotype="Wilson disease", gene="ATP7B"):
    """Compute the composite priority score (all factors visible, no black-box)
    and emit a self-contained interactive HTML dashboard. If template_html is
    given, its __DATA__ token is replaced with the JSON bundle; otherwise only
    the bundle JSON is written (dashboard_data.json)."""
    os.makedirs(outdir, exist_ok=True)
    def score(r):
        stars=r.get("review_stars"); stars=0 if pd.isna(stars) else stars
        af=r.get("AF_sas"); af=r.get("AF") if pd.isna(af) else af
        dom=str(r.get("functional_domain"))
        f={"clinvar_uncertainty":round(1-(stars/4),2),
           "population_rarity":round(0.0 if (pd.notna(af) and af>=0.01) else (0.5 if (pd.notna(af) and af>0) else 1.0),2),
           "domain_criticality":1.0 if any(k in dom for k in ["Copper","catalytic","phosphorylation","ATPase"]) else (0.4 if "Transmembrane" in dom else 0.1)}
        pr=proximity[proximity.rsid==r.get("vcf_id")]
        d=pr.iloc[0].nearest_plp_distance_bp if len(pr) else None
        f["proximity_to_plp"]=round(1.0 if (d is not None and d<=100) else (0.7 if (d is not None and d<=10000) else (0.4 if (d is not None and d<=1_000_000) else 0.0)),2)
        return f
    recs=[]
    for _,r in classified.iterrows():
        f=score(r); comp=round(float(np.mean(list(f.values()))),3)
        recs.append(dict(rsid=r.get("vcf_id"), hgvsp=(r.get("hgvsp") if pd.notna(r.get("hgvsp")) else "-"),
            pos=int(r.get("pos")) if pd.notna(r.get("pos")) else None, ref=r.get("ref"), alt=r.get("alt"),
            genotype=r.get("genotype"), acmg_class=r.get("acmg_class"), triage=r.get("triage_group"),
            composite=comp, factors=f, domain=str(r.get("functional_domain")),
            acmg_criteria=r.get("acmg_criteria"),
            clinvar=dict(sig=(r.get("clinsig") if pd.notna(r.get("clinsig")) else "no record"),
                stars=int(r.get("review_stars")) if pd.notna(r.get("review_stars")) else 0,
                submissions=int(r.get("n_submitters")) if pd.notna(r.get("n_submitters")) else 0),
            wilsongen=dict(acmg=(r.get("wg_acmg") if pd.notna(r.get("wg_acmg")) else "no record"),
                india=bool(r.get("wg_india")) if pd.notna(r.get("wg_india")) else False),
            population=dict(af_global=(None if pd.isna(r.get("AF")) else float(r.get("AF"))),
                af_sas=(None if pd.isna(r.get("AF_sas")) else float(r.get("AF_sas"))))))
    recs.sort(key=lambda x:-x["composite"])
    vc=master.consensus_class.value_counts()
    bundle=dict(patient=patient, phenotype=phenotype, gene=gene, assembly="GRCh38",
        protein_length=1465, variants=recs,
        reference_counts=dict(total=len(master),
            plp=int(vc.get("P",0)+vc.get("P/LP",0)+vc.get("LP",0)),
            blb=int(vc.get("B",0)+vc.get("B/LB",0)+vc.get("LB",0)),
            vus=int(vc.get("VUS",0)), conflicting=int(vc.get("Conflicting",0)),
            unclassified=int(vc.get("Unclassified",0))))
    json.dump(bundle, open(f"{outdir}/dashboard_data.json","w"), indent=2)
    if template_html and os.path.exists(template_html):
        html=open(template_html).read().replace("__DATA__", json.dumps(bundle))
        open(f"{outdir}/vus_dashboard.html","w").write(html)
    return bundle

# ---------------------------------------------------------------- orchestrator
def wdvps_domain_criticality(master, domain_map, mech_prior=None):
    """Data-driven module criticality = 0.6*observed P/LP-fraction + 0.4*mechanistic prior."""
    m=master.dropna(subset=["residue"]).copy(); m["residue"]=m["residue"].astype(int)
    dm=domain_map.copy(); dm["span"]=dm.aa_end-dm.aa_start
    def dom_of(res):
        h=dm[(dm.aa_start<=res)&(dm.aa_end>=res)]
        return h.sort_values("span").iloc[0].functional_domain if len(h) else "Outside/linker"
    m["dom"]=m.residue.apply(dom_of)
    def bk(c): c=str(c); return "plp" if c in ("P","LP","P/LP") else ("blb" if c in ("B","LB","B/LB") else "other")
    m["bk"]=m.consensus_class.apply(bk)
    e=m[m.bk.isin(["plp","blb"])].groupby("dom").bk.value_counts().unstack(fill_value=0)
    e["total"]=e.sum(axis=1); e["plp_frac"]=e.get("plp",0)/e.total
    mech=mech_prior or {"HAD catalytic / P-domain (phosphorylation)":1.0,"P-type ATPase transmembrane core":0.95,
        "Transmembrane / channel region":0.9,"P-type ATPase A-domain (actuator)":0.8,"Nucleotide-binding N-domain":0.75,
        "Copper-binding domain 6 (HMA)":0.7,"Copper-binding domain 5 (HMA)":0.65,"Copper-binding domain 4 (HMA)":0.6,
        "Copper-binding domain 1 (HMA)":0.55,"Copper-binding domain 2 (HMA)":0.55,"Copper-binding domain 3 (HMA)":0.55,
        "C-terminal cytoplasmic tail":0.4,"Outside/linker":0.3}
    e["mech"]=[mech.get(d,0.4) for d in e.index]
    e["criticality"]=(0.6*e.plp_frac+0.4*e.mech).round(3)
    return e

def mcaf(prevalence, penetrance, max_allele_fraction, inheritance="AR"):
    """Inheritance-aware Maximum Credible Allele Frequency (Whiffin/Ware).
    AR (recessive): sqrt(prevalence/penetrance) * max_allele_fraction
    AD (dominant) : (prevalence/penetrance)     * max_allele_fraction   (linear, no sqrt)
    XL (X-linked hemizygous): prevalence/penetrance                     (male allele freq)
    """
    inh=str(inheritance).upper()
    ratio=prevalence/penetrance
    if inh in ("AR","RECESSIVE"):
        return math.sqrt(ratio)*max_allele_fraction
    if inh in ("AD","DOMINANT"):
        return ratio*max_allele_fraction
    if inh in ("XL","X-LINKED","XLR","XLD","X"):
        return ratio
    # default to the most permissive (recessive) if unknown
    return math.sqrt(ratio)*max_allele_fraction


def build_wdvps(variants_df, master, domain_map, outdir, plddt_track=None,
                prevalence=1/30000, penetrance=0.9, max_allele_fraction=0.15,
                inheritance="AR", weights=None):
    """Variant Priority Score (VPS). variants_df needs columns:
    hgvsp, pos, resnum(optional), maf (population allele freq), and any of
    revel/alphamissense/esm2_llr/evo2_delta_ll/cadd for the pathogenicity axis
    plus categorical calls (sift/polyphen2/primateai/provean/clinpred/bayesdel/metasvm/am_pred).
    Returns df with 5 axes, WD_VPS, and a reasoning string. Frequency axis is
    population- AND inheritance-specific via the Max Credible Allele Frequency
    (Whiffin/Ware): AR = sqrt(prev/pen)*max_af, AD = (prev/pen)*max_af,
    XL = prev/pen. Pass inheritance='AR'|'AD'|'XL' per gene panel."""
    os.makedirs(outdir, exist_ok=True)
    W=weights or {"pathogenicity":0.30,"frequency":0.25,"domain":0.20,"density":0.15,"structure":0.10}
    PM2=1e-4; MCAF=mcaf(prevalence, penetrance, max_allele_fraction, inheritance)
    crit=wdvps_domain_criticality(master, domain_map); DOMCRIT=dict(zip(crit.index, crit.criticality))
    dm=domain_map.copy(); dm["span"]=dm.aa_end-dm.aa_start
    def dom_of(res):
        if pd.isna(res): return "Outside/linker"
        h=dm[(dm.aa_start<=res)&(dm.aa_end>=res)]
        return h.sort_values("span").iloc[0].functional_domain if len(h) else "Outside/linker"
    mm=master.dropna(subset=["residue"]).copy(); mm["residue"]=mm["residue"].astype(int)
    def bk(c): c=str(c); return c in ("P","LP","P/LP")
    plp_res=mm[mm.consensus_class.apply(bk)].residue.values
    blb_res=mm[mm.consensus_class.apply(lambda c:str(c) in ("B","LB","B/LB"))].residue.values
    plp_res_set=set(plp_res.tolist())
    plddt_map={}
    if plddt_track is not None and "residue" in getattr(plddt_track,"columns",[]):
        plddt_map=dict(zip(plddt_track.residue.astype(int), plddt_track.plddt))
    def freq_axis(maf):
        if maf is None or (isinstance(maf,float) and pd.isna(maf)): return 0.6,"AF unknown \u2192 neutral prior"
        maf=float(maf)
        if maf<=PM2: return 1.0,f"AF {maf:.1e} \u2264 PM2 \u2014 rarity consistent with pathogenic"
        if maf>=MCAF: return 0.0,f"AF {maf:.1e} \u2265 {str(inheritance).upper()} MCAF ({MCAF:.1e}) \u2014 too common for a penetrant {str(inheritance).upper()} allele"
        frac=(math.log10(maf)-math.log10(PM2))/(math.log10(MCAF)-math.log10(PM2))
        return round(1-frac,3),f"AF {maf:.1e} between PM2 and MCAF \u2014 partial support"
    def pn_esm(x): return min(1,max(0,-x/8)) if pd.notna(x) else None
    def pn_cadd(x): return min(1,max(0,(x-10)/30)) if pd.notna(x) else None
    def path_axis(r):
        probs=[p for p in [r.get("revel"),r.get("alphamissense"),pn_esm(r.get("esm2_llr")),
               pn_esm(r.get("evo2_delta_ll")),pn_cadd(r.get("cadd"))] if p is not None and pd.notna(p)]
        calls=[]
        for col,dam in [("sift",{"D"}),("polyphen2",{"D","P"}),("primateai",{"D"}),("provean",{"D"}),
                        ("clinpred",{"D"}),("bayesdel",{"D"}),("metasvm",{"D"}),("am_pred",{"P","A"})]:
            v=r.get(col)
            if pd.notna(v) and str(v)!="": calls.append(1 if str(v) in dam else 0)
        conc=round(sum(calls)/len(calls),3) if calls else None
        if not probs: return None,None,conc
        mp=float(np.mean(probs)); sc=0.7*mp+0.3*conc if conc is not None else mp
        return round(sc,3),round(mp,3),conc
    def density(res,win=25):
        if pd.isna(res): return None,0,0
        res=int(res); p=int(np.sum(np.abs(plp_res-res)<=win)); b=int(np.sum(np.abs(blb_res-res)<=win))
        return round(min(1.0,max(0.0,(p-b))/(p+b+5)*1.5),3),p,b
    rows=[]
    for _,r in variants_df.iterrows():
        res=r.get("resnum") if pd.notna(r.get("resnum")) else _residue(r.get("hgvsp"))
        pc,mp,conc=path_axis(r); fa,fr=freq_axis(r.get("maf"))
        dom=dom_of(res); dc=DOMCRIT.get(dom,0.4); dens,pn,bn=density(res)
        pl=plddt_map.get(int(res)) if pd.notna(res) else None; sa=(pl/100.0) if pl is not None else 0.5
        same=int(res) in plp_res_set if pd.notna(res) else False
        axes={"pathogenicity":pc,"frequency":fa,"domain":dc,"density":dens,"structure":round(sa,3)}
        av={k:v for k,v in axes.items() if v is not None}; ws=sum(W[k] for k in av)
        vps=round(100*sum(W[k]*av[k] for k in av)/ws,1) if ws>0 else None
        reason=(f"predictor consensus {mp:.2f} (concordance {conc}); " if pc is not None else "")+fr+ \
               f"; module '{dom}' criticality {dc:.2f} ({pn} P/LP vs {bn} B/LB within \u00b125aa); "+ \
               ("SAME-RESIDUE as a known P/LP (PS1/PM5); " if same else "")+ \
               (f"AlphaFold pLDDT {pl:.0f}." if pl is not None else "")
        rows.append(dict(hgvsp=r.get("hgvsp"),pos=r.get("pos"),domain=dom,
            ax_pathogenicity=pc,ax_frequency=fa,ax_domain=dc,ax_density=dens,ax_structure=round(sa,3),
            pred_meanprob=mp,pred_concordance=conc,same_residue_plp=same,WD_VPS=vps,reasoning=reason))
    res_df=pd.DataFrame(rows)
    res_df.to_csv(f"{outdir}/wdvps_scores.csv", index=False)
    crit.to_csv(f"{outdir}/wdvps_domain_criticality.csv")
    return res_df

def run_pipeline(phenotype_config_path, vcf_path, reference_csv, plp_csv, run_dir,
                 dashboard_template=None, patient="PATIENT",
                 uniprot=None, af_dir=None, wilsongen_csv=None,
                 esm2_scores_csv=None, evo2_scores_csv=None,
                 evo2_api_key=None, esm2_compute=None,
                 domain_map_csv=None, predictor_scores_csv=None, plddt_track_csv=None,
                 wdvps_max_allele_fraction=0.15, wdvps_prevalence=1/30000, wdvps_penetrance=0.9):
    """Full chain: panel -> annotate -> ACMG -> proximity -> model/structural
    scoring -> maps/chromosome -> dashboard. Reference must be prebuilt
    (build_reference / stage 2). Returns dict of stage outputs.

    Optional stage-5b/5c wiring (each runs only when its inputs are provided,
    since they touch remote GPU / cloud API / external DBs):
      uniprot, af_dir        -> build_alphafold_context (AlphaFold DB / local .pdb)
      wilsongen_csv          -> build_maps + build_chromosome_plot
      evo2_scores_csv OR
        evo2_api_key         -> Evo2 scores (reuse precomputed csv, or call NIM)
      esm2_scores_csv OR
        esm2_compute         -> ESM-2 scores (reuse precomputed csv, or dispatch GPU)
    dashboard_template: HTML template with a __DATA__ token."""
    cfg=load_phenotype_config(phenotype_config_path)
    panel=build_panel(cfg, f"{run_dir}/stage1")
    master=load_reference(reference_csv)
    ann=annotate_vcf(vcf_path, master, list(panel.gene), f"{run_dir}/stage3")
    plp=pd.read_csv(plp_csv, low_memory=False)
    clf, amb=classify_acmg(ann, plp, f"{run_dir}/stage4",
                           recessive=(cfg.get("inheritance")=="AR"))
    prox=proximity_scan(amb, master, f"{run_dir}/stage5")

    out=dict(panel=panel, annotated=ann, classified=clf, ambiguous=amb, proximity=prox)

    # --- stage 5b: model & structural scoring (only when inputs supplied) ---
    if uniprot or af_dir:
        out["alphafold"]=build_alphafold_context(uniprot or "P35670", master,
                                                  f"{run_dir}/stage5b_af", af_dir=af_dir)
    if esm2_scores_csv and os.path.exists(esm2_scores_csv):
        out["esm2"]=pd.read_csv(esm2_scores_csv)
    elif esm2_compute is not None:
        seq=json.load(open(f"{af_dir}/atp7b_sequence.json"))["sequence"] if af_dir and \
            os.path.exists(f"{af_dir}/atp7b_sequence.json") else None
        if seq is not None:
            out["esm2_job"]=build_esm2_scores(seq, master, f"{run_dir}/stage5b_esm",
                                              compute=esm2_compute)
    if evo2_scores_csv and os.path.exists(evo2_scores_csv):
        out["evo2"]=pd.read_csv(evo2_scores_csv)
    elif evo2_api_key:
        vlist=[dict(name=r.hgvsp, pos=int(r.pos), ref=r.ref, alt=r.alt)
               for _,r in clf.iterrows() if pd.notna(r.get("pos"))]
        out["evo2"]=build_evo2_scores(vlist, f"{run_dir}/stage5b_evo2", evo2_api_key)

    # --- stage 5c: visualization ---
    gene=cfg["tiers"].get("Core",{}).get("genes",["ATP7B"])[0]
    examples={(r.hgvsp.replace("p.","") if pd.notna(r.hgvsp) else r.vcf_id): int(r.pos)
              for _,r in clf.iterrows() if pd.notna(r.get("pos"))}
    out["chromosome_plot"]=build_chromosome_plot(master, f"{run_dir}/stage5c",
                                                 examples=examples)
    if wilsongen_csv and os.path.exists(wilsongen_csv):
        out["maps"]=build_maps(pd.read_csv(wilsongen_csv, dtype=str, low_memory=False),
                               f"{run_dir}/stage5c")

    # --- stage 5d: WD-VPS priority score (population-specific) ---
    if domain_map_csv and os.path.exists(domain_map_csv):
        dmap=pd.read_csv(domain_map_csv)
        # build scoring input: classified variants + optional predictor merge
        vdf=clf.copy()
        vdf["resnum"]=vdf["hgvsp"].apply(_residue) if "hgvsp" in vdf.columns else np.nan
        # population MAF: prefer AF_sas / gnomad col, else af
        for cand in ["af_sas","AF_sas","maf","af","KH_MAF"]:
            if cand in vdf.columns: vdf["maf"]=pd.to_numeric(vdf[cand], errors="coerce"); break
        if predictor_scores_csv and os.path.exists(predictor_scores_csv):
            pred=pd.read_csv(predictor_scores_csv)
            keycol="hgvsp" if "hgvsp" in pred.columns else None
            if keycol: vdf=vdf.merge(pred.drop(columns=[c for c in ["pos","gene"] if c in pred.columns]),
                                     on="hgvsp", how="left", suffixes=("","_pred"))
        plt_track=pd.read_csv(plddt_track_csv) if (plddt_track_csv and os.path.exists(plddt_track_csv)) else None
        out["wdvps"]=build_wdvps(vdf, master, dmap, f"{run_dir}/stage5d_wdvps",
                                 plddt_track=plt_track,
                                 max_allele_fraction=wdvps_max_allele_fraction,
                                 prevalence=wdvps_prevalence, penetrance=wdvps_penetrance)

    # --- stage 6: dashboard ---
    out["dashboard"]=build_dashboard(clf, prox, master, f"{run_dir}/stage6",
                         template_html=dashboard_template, patient=patient,
                         phenotype=cfg.get("name","Wilson disease"), gene=gene)
    return out
