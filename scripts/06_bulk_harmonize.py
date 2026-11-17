"""Step 6 - load each bulk validation cohort into one common shape.

For every cohort that has both expression and response labels on disk, write
  data/processed/bulk/<cohort>_expr.tsv.gz   genes (HGNC symbols) x patients, log2(value + 1)
and append its patients to
  data/processed/bulk/bulk_labels.tsv        one row per pretreatment patient
Cohorts whose files are missing are skipped with a clear message, so the step can be
rerun as downloads arrive. Response labels are mapped with the rule in config.yaml
(`validation:`), fixed before any cohort was scored.

Pretreatment samples only. Replicate pretreatment biopsies of one patient are averaged
so every statistic is per patient.
"""
from __future__ import annotations

import gzip
import io
import re
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

from common import get_logger, load_config

log = get_logger("06_bulk_harmonize")

RESPONSE_MAP = {  # free-text RECIST best response -> CR / PR / SD / PD
    "complete response": "CR", "partial response": "PR", "progressive disease": "PD", "stable disease": "SD",
    "cr": "CR", "pr": "PR", "sd": "SD", "pd": "PD", "prcr": "PR",  # Riaz pools CR+PR as PRCR
}


def to_recist(x) -> str | None:
    if pd.isna(x):
        return None
    return RESPONSE_MAP.get(str(x).strip().lower())


def collapse_genes(df: pd.DataFrame) -> pd.DataFrame:
    """Several rows per gene symbol -> keep the most highly expressed row (common convention)."""
    df = df[df.index.notna() & (df.index.astype(str) != "")]
    order = df.mean(axis=1).sort_values(ascending=False).index
    return df.loc[order][~df.loc[order].index.duplicated(keep="first")]


def average_replicates(expr: pd.DataFrame, sample_to_patient: dict) -> pd.DataFrame:
    return expr.T.groupby(pd.Series(sample_to_patient)).mean().T


# ---------------------------------------------------------------------------- loaders
def load_hugo(raw: Path):
    xl, sm = sorted(raw.glob("*.xlsx")), sorted(raw.glob("*series_matrix*"))
    if not xl or not sm:
        return None, "needs GSE78220_PatientFPKM.xlsx and GSE78220_series_matrix.txt.gz"
    fpkm = pd.read_excel(xl[0]).set_index("Gene")
    fpkm.columns = [c.replace(".baseline", "") for c in fpkm.columns]
    with gzip.open(sm[0], "rt") as fh:
        rows = [l.rstrip("\n").split("\t") for l in fh if l.startswith("!Sample_")]
    titles = next([v.strip('"') for v in r[1:]] for r in rows if r[0] == "!Sample_title")
    # Each characteristics row can mix keys across samples (e.g. "nras: ..." vs "braf: ..."),
    # so parse every cell as "key: value" and build one dictionary per sample.
    per_sample = [{} for _ in titles]
    for r in rows:
        if r[0] != "!Sample_characteristics_ch1":
            continue
        for i, cell in enumerate(r[1:]):
            cell = cell.strip('"')
            if ":" in cell:
                k, val = cell.split(":", 1)
                per_sample[i][k.strip()] = val.strip()
    m = pd.DataFrame(per_sample)
    m["sample"] = titles
    if "biopsy time" in m:
        dropped = m.loc[m["biopsy time"] != "pre-treatment", "sample"].tolist()
        if dropped:
            log.info("hugo: dropping non-pretreatment biopsies %s", dropped)
        m = m[m["biopsy time"] == "pre-treatment"]
    m["patient"] = m["sample"].str.replace(r"[AB]$", "", regex=True)
    lab = pd.DataFrame({
        "sample": m["sample"], "patient": m["patient"], "recist": m["anti-pd-1 response"].map(to_recist),
        "treatment": m.get("treatment", "anti-PD-1"), "sex": m.get("gender"), "age": pd.to_numeric(m.get("age (yrs)"), errors="coerce"),
        "os_days": pd.to_numeric(m.get("overall survival (days)"), errors="coerce"),
        "os_event": m.get("vital status").map({"Dead": 1, "Alive": 0})})
    missing = set(lab["sample"]) - set(fpkm.columns)
    if missing:
        log.warning("hugo: samples in labels but not in expression: %s", sorted(missing))
    expr = np.log2(collapse_genes(fpkm[[s for s in lab["sample"] if s in fpkm.columns]]) + 1)
    return (expr, lab), None


def load_riaz(raw: Path, entrez_map: dict | None = None):
    fpkm_f = sorted(raw.glob("*hg19KnownGene.fpkm.csv.gz"))
    clin_f = raw / "bms038_clinical_data.csv"
    annot = sorted(raw.glob("Human.GRCh38*annot*.tsv*"))
    if not fpkm_f or not clin_f.exists():
        return None, "needs GSE91061_*fpkm.csv.gz and bms038_clinical_data.csv"
    fpkm = pd.read_csv(fpkm_f[0], index_col=0)
    ids = fpkm.index.astype(str)
    if annot:
        ann = pd.read_csv(annot[0], sep="\t", usecols=["GeneID", "Symbol"], dtype={"GeneID": str})
        sym = dict(zip(ann["GeneID"], ann["Symbol"]))
        mapped = ids.map(sym)
        log.info("riaz: %d of %d Entrez IDs mapped to symbols (NCBI table)", pd.notna(mapped).sum(), len(mapped))
    elif sorted(raw.glob("hgnc_complete_set*.txt")) or entrez_map:
        # HGNC complete set (Jan 2017 snapshot, same era as the cohorts) maps Entrez -> symbol; the
        # HGNC-verified config table is applied on top for the scored genes (they agree). Unmapped
        # genes keep their Entrez ID so the within-sample rank background stays the whole
        # transcriptome, exactly as in PREREG amendment 1.
        sym = {}
        hg = sorted(raw.glob("hgnc_complete_set*.txt"))
        if hg:
            h = pd.read_csv(hg[0], sep="\t", dtype=str, usecols=["symbol", "entrez_id"]).dropna()
            sym.update(dict(zip(h["entrez_id"], h["symbol"])))
        sym.update({str(k): v for k, v in (entrez_map or {}).items()})
        mapped = pd.Index([sym.get(i, f"ENTREZ_{i}") for i in ids])
        log.info("riaz: %d of %d Entrez IDs mapped to symbols (%s); rest kept as Entrez IDs",
                 sum(i in sym for i in ids), len(ids), hg[0].name if hg else "config table only")
    else:
        return None, "needs Human.GRCh38.p13.annot.tsv.gz or validation riaz_entrez_map in config"
    fpkm.index = mapped
    pre_cols = [c for c in fpkm.columns if re.match(r"^Pt\d+_Pre", c)]
    s2p = {c: c.split("_")[0] for c in pre_cols}
    expr = np.log2(collapse_genes(fpkm[pre_cols]) + 1)
    expr = average_replicates(expr, s2p)
    clin = pd.read_csv(clin_f)
    clin = clin[clin["PatientID"].isin(expr.columns)]
    lab = pd.DataFrame({
        "sample": clin["PatientID"], "patient": clin["PatientID"], "recist": clin["myBOR"].map(to_recist),
        "treatment": clin["Cohort"].map({"NIV3-NAIVE": "nivolumab, ipilimumab-naive",
                                         "NIV3-PROG": "nivolumab, after ipilimumab progression"}),
        "sex": np.nan, "age": np.nan,
        "os_days": pd.to_numeric(clin["OS"], errors="coerce"),
        # OS_SOR = 1 means censored (authors' code uses !OS_SOR as the death event)
        "os_event": 1 - pd.to_numeric(clin["OS_SOR"], errors="coerce")})
    return (expr[lab["patient"]], lab), None


def load_gide(raw: Path):
    """Anti-PD-1 monotherapy arm (Table S1 = mmc2.xlsx). The combination arm (ipiPD1_*)
    needs Table S2, which is not used here."""
    z = sorted(raw.glob("Gide_Quek*.zip"))
    t1 = raw / "mmc2.xlsx"
    if not z:
        return None, "needs Gide_Quek_CancerCell2019-master.zip"
    if not t1.exists():
        return None, "needs mmc2.xlsx (Table S1 of Gide et al. 2019)"
    zf = zipfile.ZipFile(z[0])
    name = [n for n in zf.namelist() if n.endswith("normalized_counts_genenames.txt")][0]
    counts = pd.read_csv(zf.open(name), sep="\t").drop(columns=["ID", "Description"], errors="ignore").set_index("Gene")
    pre = [c for c in counts.columns if re.match(r"^PD1_\d+_PRE$", c)]
    expr = np.log2(collapse_genes(counts[pre]) + 1)
    expr.columns = [f"PD1_{c.split('_')[1]}" for c in pre]
    t = pd.read_excel(t1, header=2).dropna(subset=["Patient no."])
    t = t[pd.to_numeric(t["Patient no."], errors="coerce").notna()]
    pid = "PD1_" + t["Patient no."].astype(int).astype(str)
    lab = pd.DataFrame({
        "sample": pid, "patient": pid, "recist": t["Best RECIST response"].map(to_recist),
        "treatment": "anti-PD-1 monotherapy (" + t["Treatment"].astype(str).str.strip() + ")",
        "sex": t["Sex"].astype(str).str.strip(), "age": pd.to_numeric(t["Age (Years)"], errors="coerce"),
        "os_days": pd.to_numeric(t["Overall Survival (Days)"], errors="coerce"),
        "os_event": t["Last Followup Status"].astype(str).str.startswith("Dead").astype(int)})
    lab = lab[lab["patient"].isin(expr.columns)]
    return (expr[lab["patient"]], lab), None


def load_liu(raw: Path):
    tpm_f, tab_f = sorted(raw.glob("*MOESM3*")), sorted(raw.glob("*MOESM4*"))
    if not tpm_f or not tab_f:
        return None, "needs 41591_2019_654_MOESM3_ESM.txt (TPM) and 41591_2019_654_MOESM4_ESM.xlsx (clinical)"
    tpm = pd.read_csv(tpm_f[0], sep="\t", index_col=0).T  # file is patients x genes
    t = pd.read_excel(tab_f[0], sheet_name=0, header=2)
    t = t.rename(columns={t.columns[0]: "patient"}).dropna(subset=["patient"])
    ctx = [c for c in t.columns if str(c).startswith("biopsyContext")][0]
    t = t[t[ctx].isin([1, 2, 3])]  # biopsy taken before PD-1 therapy (pre-/on-ipilimumab or pre-PD-1)
    lab = pd.DataFrame({
        "sample": t["patient"], "patient": t["patient"], "recist": t["BR"].map(to_recist),  # MR (mixed) -> unmapped, dropped
        "treatment": np.where(t["priorCTLA4"] == 1, "anti-PD-1, prior ipilimumab", "anti-PD-1, ipilimumab-naive"),
        "sex": t["gender (Male=1, Female=0)"].map({1: "M", 0: "F"}), "age": np.nan,
        "os_days": pd.to_numeric(t["OS"], errors="coerce"), "os_event": pd.to_numeric(t["dead"], errors="coerce")})
    lab = lab[lab["patient"].isin(tpm.columns)]
    expr = np.log2(collapse_genes(tpm[lab["patient"]]) + 1)
    return (expr, lab), None


LOADERS = {"hugo": load_hugo, "riaz": load_riaz, "gide": load_gide, "liu": load_liu}


def main() -> int:
    cfg = load_config()
    v = cfg["validation"]
    raw, out = cfg["paths"]["raw"], cfg["paths"]["processed"] / "bulk"
    out.mkdir(parents=True, exist_ok=True)
    all_labels, status = [], []
    for name, loader in LOADERS.items():
        res, why = (loader(raw / name, cfg["cohorts"]["riaz"].get("riaz_entrez_map")) if name == "riaz"
                    else loader(raw / name))
        if res is None:
            log.warning("%s: skipped - %s", name, why)
            status.append({"cohort": name, "status": "skipped", "reason": why})
            continue
        expr, lab = res
        lab = lab.copy()
        lab["cohort"] = name
        lab["response"] = np.where(lab["recist"].isin(v["responders"]), "R",
                          np.where(lab["recist"].isin(v["non_responders"]), "NR", None))
        lab = lab.dropna(subset=["response"])
        lab = lab.groupby("patient", as_index=False).first()  # one row per patient
        if v["one_row_per_patient"] and expr.columns.duplicated().any():
            expr = expr.T.groupby(level=0).mean().T
        if name == "hugo":  # replicate biopsies (e.g. Pt27A/B) -> average per patient
            s2p = dict(zip(lab["sample"], lab["patient"]))
            s2p.update({s: re.sub(r"[AB]$", "", s) for s in expr.columns})
            expr = average_replicates(expr, s2p)
        expr = expr[[p for p in lab["patient"] if p in expr.columns]]
        lab = lab[lab["patient"].isin(expr.columns)]
        expr.to_csv(out / f"{name}_expr.tsv.gz", sep="\t", float_format="%.4f")
        all_labels.append(lab)
        counts = lab["recist"].value_counts().to_dict()
        log.info("%s: %d patients x %d genes; R=%d NR=%d; RECIST %s", name, expr.shape[1], expr.shape[0],
                 (lab.response == "R").sum(), (lab.response == "NR").sum(), counts)
        status.append({"cohort": name, "status": "ready", "patients": expr.shape[1], "genes": expr.shape[0],
                       "R": int((lab.response == "R").sum()), "NR": int((lab.response == "NR").sum()),
                       "SD_in_NR": int((lab.recist == "SD").sum())})
    if all_labels:
        pd.concat(all_labels, ignore_index=True).to_csv(out / "bulk_labels.tsv", sep="\t", index=False)
    pd.DataFrame(status).to_csv(cfg["paths"]["tables"] / "bulk_cohort_status.tsv", sep="\t", index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
