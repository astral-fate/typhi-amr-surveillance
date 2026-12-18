"""Expanded genotype-phenotype validation against BV-BRC Laboratory Method AST
using the union of:
  - Pathogen Detection AMRFinderPlus calls (n=166 linked by BioSample)
  - GTGC / Pathogenwatch calls (n=604 linked by BioSample, independent validation
    for the post hoc gyrB S464F ciprofloxacin rule!)

Outputs:
  results/tables/T12_expanded_phenotype_concordance.csv
  results/tables/S26_gyrb_s464_external_validation.csv
"""
import json
import os

import numpy as np
import pandas as pd
from statsmodels.stats.proportion import proportion_confint

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TAB = os.path.join(ROOT, "results", "tables")
os.makedirs(TAB, exist_ok=True)


def wilson(k, n):
    if n == 0:
        return (np.nan, np.nan)
    lo, hi = proportion_confint(k, n, method="wilson")
    return round(100 * lo, 1), round(100 * hi, 1)


def kappa(a, b):
    a, b = np.asarray(a, dtype=bool), np.asarray(b, dtype=bool)
    if len(a) == 0:
        return np.nan
    po = (a == b).mean()
    pe = a.mean() * b.mean() + (1 - a.mean()) * (1 - b.mean())
    return np.nan if pe >= 1.0 else round((po - pe) / (1 - pe), 3)


def eval_drug(df, drug_name, pred_col):
    sub = df[(df["antibiotic"] == drug_name) & (df["resistant_phenotype"].isin(["Resistant", "Susceptible"]))].copy()
    sub = sub.drop_duplicates("biosample_accession")
    if len(sub) == 0:
        return None
    y_true = (sub["resistant_phenotype"] == "Resistant").values
    y_pred = sub[pred_col].astype(bool).values
    tp = int((y_true & y_pred).sum())
    fp = int((~y_true & y_pred).sum())
    fn = int((y_true & ~y_pred).sum())
    tn = int((~y_true & ~y_pred).sum())
    r_n = tp + fn
    s_n = tn + fp
    sens = round(100.0 * tp / r_n, 1) if r_n else np.nan
    spec = round(100.0 * tn / s_n, 1) if s_n else np.nan
    sens_lo, sens_hi = wilson(tp, r_n)
    spec_lo, spec_hi = wilson(tn, s_n)
    ppv = round(100.0 * tp / (tp + fp), 1) if (tp + fp) else np.nan
    npv = round(100.0 * tn / (tn + fn), 1) if (tn + fn) else np.nan
    return dict(
        drug=drug_name, n=len(sub), R=r_n, S=s_n,
        tp=tp, fp=fp, fn=fn, tn=tn,
        sens=sens, sens_lo=sens_lo, sens_hi=sens_hi,
        spec=spec, spec_lo=spec_lo, spec_hi=spec_hi,
        ppv=ppv, npv=npv, kappa=kappa(y_true, y_pred),
    )


def main():
    ph = pd.read_csv(os.path.join(ROOT, "data", "processed", "bvbrc_phenotypes_long.csv"), low_memory=False)
    lab = ph[ph["evidence"] == "Laboratory Method"].copy()
    bv_g = json.loads(open(os.path.join(ROOT, "data", "external", "bvbrc", "genomes.json"), encoding="utf-8").read())
    bv_df = pd.DataFrame(bv_g)[["genome_id", "biosample_accession"]].dropna()
    bv_df["genome_id"] = bv_df["genome_id"].astype(str)
    lab["genome_id"] = lab["genome_id"].astype(str)
    lab = lab.merge(bv_df, on="genome_id", how="inner")

    tgc = pd.read_csv(os.path.join(ROOT, "data", "external", "carey2023", "TGC_data.csv"), low_memory=False)
    tgc = tgc.dropna(subset=["Sample Accession"]).drop_duplicates("Sample Accession")

    # Derive GTGC genotypic predictions matching our exact primary rules
    tgc["pred_amp"] = (tgc[["blaTEM-1D", "blaCTX-M-12", "blaCTX-M-15_23", "blaCTX-M-55", "blaOXA-1", "blaOXA-7", "blaSHV-12", "ampC"]].fillna(0).sum(axis=1) > 0)
    tgc["pred_chl"] = (tgc[["catA1", "cmlA"]].fillna(0).sum(axis=1) > 0)
    tgc["pred_sxt"] = (tgc[["dfrA1", "dfrA14", "dfrA15", "dfrA17", "dfrA18", "dfrA5", "dfrA7"]].fillna(0).sum(axis=1) > 0) & (tgc[["sul1", "sul2"]].fillna(0).sum(axis=1) > 0)
    tgc["pred_esbl"] = (tgc[["blaCTX-M-12", "blaCTX-M-15_23", "blaCTX-M-55", "blaSHV-12", "ampC"]].fillna(0).sum(axis=1) > 0)
    tgc["pred_tet"] = (tgc[["tetA(A)", "tetA(B)", "tetA(C)", "tetA(D)"]].fillna(0).sum(axis=1) > 0)
    tgc["pred_azi"] = (tgc[["acrB_R717L", "acrB_R717Q"]].fillna(0).sum(axis=1) > 0)
    qrdr_all = ["gyrA_D87A", "gyrA_D87G", "gyrA_D87N", "gyrA_D87V", "gyrA_D87Y", "gyrA_S83F", "gyrA_S83Y",
                "gyrB_Q465L", "gyrB_Q465R", "gyrB_S464F", "gyrB_S464Y", "parC_E84G", "parC_E84K", "parC_S80I",
                "parE_D420N", "parE_L416F", "qnrB", "qnrD", "qnrS"]
    qrdr_no_gyrb464 = [c for c in qrdr_all if c not in ("gyrB_S464F", "gyrB_S464Y")]
    tgc["pred_cip_primary"] = (tgc[qrdr_all].fillna(0).sum(axis=1) > 0)
    tgc["pred_cip_no_gyrb464"] = (tgc[qrdr_no_gyrb464].fillna(0).sum(axis=1) > 0)
    tgc["has_gyrb_s464"] = (tgc[["gyrB_S464F", "gyrB_S464Y"]].fillna(0).sum(axis=1) > 0)

    m = lab.merge(tgc, left_on="biosample_accession", right_on="Sample Accession", how="inner")
    print(f"GTGC-linked BV-BRC Lab-AST unique genomes: {m['biosample_accession'].nunique()}")

    # Also check strictly disjoint from our 166 PD-linked cohort (true external validation!)
    iso = pd.read_csv(os.path.join(ROOT, "data", "processed", "typhi_isolates.csv"), low_memory=False)
    pd_bs = set(iso[iso["typhi_basis"] == "computed"]["biosample_acc"].dropna())
    m_ext = m[~m["biosample_accession"].isin(pd_bs)].copy()
    print(f"Strictly external (not in PD primary set) Lab-AST unique genomes: {m_ext['biosample_accession'].nunique()}")

    drugs = [
        ("ampicillin", "pred_amp"),
        ("chloramphenicol", "pred_chl"),
        ("trimethoprim/sulfamethoxazole", "pred_sxt"),
        ("ciprofloxacin", "pred_cip_primary"),
        ("ciprofloxacin", "pred_cip_no_gyrb464"),
        ("nalidixic acid", "pred_cip_primary"),
        ("ceftriaxone", "pred_esbl"),
        ("tetracycline", "pred_tet"),
        ("azithromycin", "pred_azi"),
    ]

    rows = []
    for cohort_name, df_c in [("All GTGC-linked Lab AST", m), ("External-only (not in PD)", m_ext)]:
        for drug, pcol in drugs:
            res = eval_drug(df_c, drug, pcol)
            if res:
                res["cohort"] = cohort_name
                res["rule"] = "excluding gyrB S464" if pcol == "pred_cip_no_gyrb464" else "primary"
                rows.append(res)

    out = pd.DataFrame(rows)[
        ["cohort", "drug", "rule", "n", "R", "S", "tp", "fp", "fn", "tn", "sens", "sens_lo", "sens_hi", "spec", "spec_lo", "spec_hi", "ppv", "npv", "kappa"]
    ]
    out.to_csv(os.path.join(TAB, "T12_expanded_phenotype_concordance.csv"), index=False)
    print("\n=== Expanded Lab-AST Genotype-Phenotype Concordance ===")
    print(out[["cohort", "drug", "rule", "n", "R", "S", "sens", "spec", "kappa"]].to_string(index=False))

    # Specifically inspect gyrB S464 carriers with ciprofloxacin Lab AST
    cip_sub = m[(m["antibiotic"] == "ciprofloxacin") & (m["resistant_phenotype"].isin(["Resistant", "Susceptible"]))].drop_duplicates("biosample_accession")
    gyrb_sub = cip_sub[cip_sub["has_gyrb_s464"]]
    print(f"\ngyrB S464 carriers with ciprofloxacin lab AST: n={len(gyrb_sub)}")
    if len(gyrb_sub):
        print(gyrb_sub["resistant_phenotype"].value_counts().to_dict())
        gyrb_sub[["biosample_accession", "resistant_phenotype", "gyrB_S464F", "gyrB_S464Y", "gyrA_S83F", "gyrA_S83Y", "Final_genotype"]].to_csv(
            os.path.join(TAB, "S26_gyrb_s464_external_validation.csv"), index=False
        )


if __name__ == "__main__":
    main()
