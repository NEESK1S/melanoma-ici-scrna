"""Map expression and clinical records for all five cohorts; no performance scoring."""
from __future__ import annotations
import gzip
import json
import re
import zipfile
from collections import defaultdict
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from common import ROOT, get_logger, load_config
from transfer_common import load_plan, rank_features, file_hash

log = get_logger("prepare_transfer")


def symbol_maps(raw):
    info = pd.read_csv(raw / "reference/Homo_sapiens.gene_info.gz", sep="\t", dtype=str)
    info = info.loc[info["#tax_id"].eq("9606")]
    canonical = set(info.Symbol)
    possibilities = defaultdict(set)
    for row in info.itertuples(index=False):
        for alias in row.Synonyms.split("|"):
            if alias != "-":
                possibilities[alias].add(row.Symbol)
    aliases = {a:next(iter(v)) for a,v in possibilities.items() if len(v)==1 and a not in canonical}
    mapping = {s:s for s in canonical}
    mapping.update(aliases)
    entrez = dict(zip(info.GeneID, info.Symbol))
    return mapping, entrez


def canonicalize(expr, mapping, entrez=None):
    """Input genes x samples; mean duplicate gene-level mappings, never invent zeros."""
    ids = expr.index.astype(str)
    names = pd.Series(ids, index=expr.index).map(entrez if entrez is not None else mapping)
    keep = names.notna()
    out = expr.loc[keep].copy()
    out.index = names.loc[keep].to_numpy()
    out = out.groupby(level=0, sort=True).mean()
    if not np.isfinite(out.to_numpy()).all() or (out.to_numpy() < 0).any():
        raise ValueError("Invalid expression after symbol mapping")
    return out, {"input_gene_rows":len(expr),"mapped_rows":int(keep.sum()),"unique_symbols":len(out),"duplicate_mapping_rule":"arithmetic mean of gene-level rows"}


def normalize_biopsies(expr):
    total = expr.sum(axis=0)
    if (total <= 0).any():
        raise ValueError("Empty expression profile")
    return expr.div(total, axis=1) * 1e6


def discovery(cfg, mapping):
    proc = cfg["paths"]["processed"]
    a = ad.read_h5ad(proc / "sc_annotated_recovered.h5ad")
    meta = pd.read_csv(proc / "discovery_patients.tsv", sep="\t", index_col=0)
    keep = a.obs.timepoint.eq("pre") & a.obs["sort"].eq("CD45+")
    x = a.X[keep.to_numpy()].copy().astype(np.float64)
    x.data = np.expm1(x.data * np.log(2))
    obs = a.obs.loc[keep]
    means = [np.asarray(x[obs["sample"].eq(s).to_numpy()].mean(axis=0)).ravel() for s in meta.index]
    expression = pd.DataFrame(np.vstack(means).T, index=a.var_names, columns=meta.index)
    expression, audit = canonicalize(expression, mapping)
    meta = meta.rename(columns={"patient":"patient_id"})
    meta["y"] = meta.response.map({"R":1,"NR":0})
    meta["primary"] = True
    meta["endpoint"] = "Sade-Feldman deposited response label"
    meta.index = pd.Index(["sade_feldman::"+p for p in meta.patient_id], name="patient_key")
    expression.columns = meta.index
    return normalize_biopsies(expression).T, meta, audit


def aggregate_patients(expr, table, cohort):
    """table index: eligible biopsy IDs, with patient_id and consistent outcomes."""
    if not table.index.is_unique or set(table.index)-set(expr.columns):
        raise ValueError(f"{cohort}: expression/metadata mismatch")
    expr = normalize_biopsies(expr.loc[:,table.index])
    for col in ["y","primary","endpoint"]:
        if (table.groupby("patient_id")[col].nunique(dropna=False)>1).any():
            raise ValueError(f"{cohort}: inconsistent patient-level {col}")
    out = expr.T.groupby(table.patient_id).mean()
    meta = table.groupby("patient_id", sort=True).first()
    meta["sample_ids"] = table.groupby("patient_id").apply(lambda g:";".join(g.index.astype(str)),include_groups=False)
    meta["n_biopsies"] = table.groupby("patient_id").size()
    meta["patient_id"] = meta.index
    meta.index = pd.Index([cohort+"::"+str(i) for i in meta.index],name="patient_key")
    out.index = meta.index
    return out,meta


def hugo(cfg, mapping):
    raw,proc=cfg["paths"]["raw"],cfg["paths"]["processed"]
    expr=pd.read_excel(raw/"hugo/GSE78220_PatientFPKM.xlsx",sheet_name="FPKM",index_col=0)
    expr,audit=canonicalize(expr,mapping)
    table=pd.read_csv(proc/"external/hugo_sample_audit.tsv",sep="\t",index_col=0)
    table["y"]=table.response_raw.map({"Complete Response":1,"Partial Response":1,"Progressive Disease":0})
    table["included"]=table.is_pretreatment & table.y.notna()
    table["exclusion_reason"]=np.where(~table.is_pretreatment,"on-treatment",np.where(table.y.isna(),"unmapped outcome",""))
    table["primary"]=True; table["endpoint"]="Hugo deposited response grouping"
    expr,meta=aggregate_patients(expr,table.loc[table.included],"hugo")
    return expr,meta,audit,table


def riaz(cfg,mapping,entrez):
    raw,proc=cfg["paths"]["raw"],cfg["paths"]["processed"]
    expr=pd.read_csv(raw/"riaz/GSE91061_BMS038109Sample.hg19KnownGene.fpkm.csv.gz",sep=",",index_col=0)
    expr,audit=canonicalize(expr,mapping,entrez)
    table=pd.read_csv(proc/"external/riaz_sample_audit.tsv",sep="\t",index_col=0)
    table["y"]=table.response_raw.map({"PRCR":1,"SD":0,"PD":0})
    table["included"]=table.is_pretreatment & table.y.notna()
    table["exclusion_reason"]=np.where(~table.is_pretreatment,"on-treatment",np.where(table.y.isna(),"unknown outcome",""))
    table["primary"]=True;table["endpoint"]="Objective response: PRCR vs SD/PD"
    expr,meta=aggregate_patients(expr,table.loc[table.included],"riaz")
    return expr,meta,audit,table


def liu(cfg,mapping,entrez):
    raw=cfg["paths"]["raw"]
    original=pd.read_csv(raw/"liu/41591_2019_654_MOESM3_ESM.txt",sep="\t",index_col=0)
    original.index=original.index.str.replace(r"^Patient","Sample",regex=True)
    mirror=pd.read_csv(raw/"liu/data_mrna_seq_tpm.txt",sep="\t").drop(columns="Entrez_Gene_Id").set_index("Hugo_Symbol").T
    if set(original.index)!=set(mirror.index) or original.shape!=mirror.shape:
        raise ValueError("Liu original/mirror sample alignment differs")
    # The mirror preserves gene-row order but renames some symbols (including
    # date-like strings). Use original symbols and verify patient correspondence
    # through every abundance value, allowing the mirror's numeric rounding.
    np.testing.assert_allclose(original.loc[mirror.index].to_numpy(),mirror.to_numpy(),rtol=1e-6,atol=1e-12)
    if not np.array_equal(original.loc[mirror.index].to_numpy()==0,mirror.to_numpy()==0):
        raise ValueError("Liu original/mirror zero patterns disagree")
    expr,audit=canonicalize(original.T,mapping)
    audit["identifier_used"]="Original publisher gene symbols, canonicalized through NCBI gene info"
    audit["expression_source"]="Liu Supplementary Data 2; cBio clinical labels linked by verified Patient/Sample ID correspondence"
    audit["mirror_expression_concordance_rtol"]=1e-6
    audit["missing_Ayers_gene_in_both_sources"]="CCL5"
    clinical=pd.read_csv(raw/"liu/data_clinical_patient.txt",sep="\t",comment="#")
    samples=pd.read_csv(raw/"liu/data_clinical_sample.txt",sep="\t",comment="#")
    table=samples.merge(clinical,on="PATIENT_ID",validate="many_to_one").set_index("SAMPLE_ID").loc[expr.columns]
    table["patient_id"]=table.PATIENT_ID
    table["y"]=table.BR.map({"Complete Response":1,"Partial Response":1,"Stable Disease":0,"Progressive Disease":0})
    table["primary"]=table.BIOPSY_CONTEXT.eq("Pre-PD1")
    table["included"]=table.BIOPSY_CONTEXT.isin(["Pre-PD1","Pre-Ipi","On-Ipi"]) & table.y.notna()
    table["exclusion_reason"]=np.where(table.y.isna(),"mixed/unknown response",np.where(~table.included,"on target PD1 therapy",""))
    table["endpoint"]="Objective response: CR/PR vs SD/PD"
    expr,meta=aggregate_patients(expr,table.loc[table.included],"liu")
    return expr,meta,audit,table


def gide(cfg,mapping):
    raw=cfg["paths"]["raw"]
    t2g={}
    with gzip.open(raw/"reference/gencode.v40.annotation.gtf.gz","rt") as f:
        for line in f:
            if line.startswith("#"):continue
            parts=line.rstrip().split("\t")
            if parts[2]!="transcript":continue
            attrs=dict(re.findall(r'(\w+) "([^"]+)"',parts[8]))
            t,g=attrs["transcript_id"],attrs["gene_name"]
            if t in t2g and t2g[t]!=g:raise ValueError("Ambiguous GENCODE transcript mapping")
            t2g[t]=g
    series=[];coverage=[]
    for archive in sorted((raw/"gide").glob("Gide_kallisto*.zip")):
        with zipfile.ZipFile(archive) as z:
            for member in z.namelist():
                if not member.endswith("/abundance.tsv"):continue
                run=member.split("/")[0]
                with z.open(member) as f:t=pd.read_csv(f,sep="\t",usecols=["target_id","tpm"])
                symbols=t.target_id.map(t2g)
                fraction=float(symbols.notna().mean())
                if fraction != 1.0 or len(t) != len(t2g) or not t.target_id.is_unique:
                    raise ValueError(f"GENCODE v40 transcript set mismatch for {run}: {fraction}")
                valid=symbols.notna()
                s=t.loc[valid,"tpm"].groupby(symbols.loc[valid]).sum().rename(run)
                series.append(s);coverage.append({"run":run,"transcripts":len(t),"mapped_fraction":fraction})
        log.info("Read %s (%d total runs)",archive.name,len(series))
    expr=pd.concat(series,axis=1)
    if expr.isna().any().any() or not expr.columns.is_unique:raise ValueError("Inconsistent or duplicate Gide transcript profiles")
    ena=pd.read_csv(raw/"gide/ena_PRJEB23709_filereport.tsv",sep="\t").set_index("run_accession")
    if set(expr.columns)!=set(ena.index):raise ValueError("Not all ENA runs have quantification files")
    expr,audit=canonicalize(expr,mapping)
    audit["transcript_mapping_min_fraction"]=min(x["mapped_fraction"] for x in coverage)
    audit["transcript_reference"]="GENCODE v40: exact versioned transcript-ID set match in every run; pipeline README default v38 was not the actual target set"
    audit["transcript_reference_sha256"]=file_hash(raw/"reference/gencode.v40.annotation.gtf.gz")
    c=pd.read_csv(raw/"gide/pass_on_clinical_export.tsv",sep="\t",index_col=0).set_index("Sample")
    table=ena.loc[expr.columns].join(c,on="sample_alias",validate="one_to_one")
    table["patient_id"]=table.sample_alias.str.replace(r"_(PRE|EDT)$","",regex=True)
    table["y"]=table.Resp_NoResp.map({"Response":1,"No_Response":0})
    table["y_objective"]=table["Best.RECIST.response"].map({"CR":1,"PR":1,"SD":0,"PD":0})
    table["primary"]=True
    table["included"]=table.sample_alias.str.endswith("_PRE") & table.y.notna()
    table["exclusion_reason"]=np.where(~table.sample_alias.str.endswith("_PRE"),"on-treatment",np.where(table.y.isna(),"no linked clinical label",""))
    table["endpoint"]="Published clinical benefit (includes durable SD)"
    # Independently cross-check all overlapping curated labels without using model scores.
    other=pd.DataFrame(json.loads((raw/"gide/predictio_dataset20.json").read_text())["dataset_patient"]).set_index("patient")
    cross=table.loc[table.index.intersection(other.index)]
    if not cross["Best.RECIST.response"].eq(other.loc[cross.index,"recist"]).all():raise ValueError("Gide RECIST sources disagree")
    check=other.loc[cross.index,"response"].isin(["R","NR"])
    if not cross.loc[check,"y"].eq(other.loc[cross.index[check],"response"].map({"R":1,"NR":0})).all():raise ValueError("Gide benefit sources disagree")
    audit["clinical_crosscheck_recist_n"]=len(cross)
    audit["clinical_crosscheck_binary_n"]=int(check.sum())
    expr,meta=aggregate_patients(expr,table.loc[table.included],"gide")
    return expr,meta,audit,table


def main():
    cfg,plan=load_config(),load_plan()
    out=cfg["paths"]["processed"]/"transfer";out.mkdir(parents=True,exist_ok=True)
    mapping,entrez=symbol_maps(cfg["paths"]["raw"])
    expressions,metas,audits={},{},{}
    expressions["sade_feldman"],metas["sade_feldman"],audits["sade_feldman"]=discovery(cfg,mapping)
    for name,fn in [("hugo",lambda:hugo(cfg,mapping)),("riaz",lambda:riaz(cfg,mapping,entrez)),("gide",lambda:gide(cfg,mapping)),("liu",lambda:liu(cfg,mapping,entrez))]:
        e,m,a,t=fn();expressions[name],metas[name],audits[name]=e,m,a
        t.to_csv(out/f"{name}_biopsy_eligibility.tsv",sep="\t")
        log.info("%s: %d candidate patients, %d primary",name,len(m),m.primary.sum())
    universe=sorted(set.intersection(*(set(e.columns) for e in expressions.values())))
    (out/"gene_universe.txt").write_text("\n".join(universe)+"\n")
    flow=[]
    for name,e in expressions.items():
        meta=metas[name].loc[e.index]
        if meta.patient_id.duplicated().any() or meta.y.isna().any():raise ValueError(f"{name}: invalid patient unit/outcome")
        features=rank_features(e,universe,plan)
        features.to_csv(out/f"{name}_features.tsv",sep="\t",float_format="%.12g")
        meta.to_csv(out/f"{name}_patients.tsv",sep="\t")
        # Keep ranked profiles for a label-free cross-cohort duplicate-similarity screen.
        ((e[universe].rank(axis=1,method="average")-1)/(len(universe)-1)).to_csv(out/f"{name}_rank_profiles.tsv.gz",sep="\t",float_format="%.8g")
        primary=meta.loc[meta.primary]
        flow.append({"cohort":name,"available_candidate_patients":len(meta),"primary_patients":len(primary),"primary_R":int(primary.y.sum()),"primary_NR":int((1-primary.y).sum()),"endpoint":primary.endpoint.iloc[0]})
    pd.DataFrame(flow).to_csv(cfg["paths"]["tables"]/"transfer_cohort_flow.tsv",sep="\t",index=False)
    audits["shared_gene_universe_n"]=len(universe)
    audits["gene_universe_sha256"]=file_hash(out/"gene_universe.txt")
    audits["plan_sha256"]=file_hash(ROOT/"config/analysis_v1.json")
    audits["external_performance_computed"]=False
    (out/"preparation_audit.json").write_text(json.dumps(audits,indent=2)+"\n")
    print(pd.DataFrame(flow).to_string(index=False));print("Shared genes:",len(universe))


if __name__=="__main__":main()
