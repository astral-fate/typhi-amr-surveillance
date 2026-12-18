"""Reviewer #2 targeted audits & methodological fixes:
  1. Assembly QC & contamination audit of primary dataset (n=21,163), all 36 bla_NDM
     isolates (plus Indian 2022-2025 denominator & BioProject concentration), and
     the 2 pilot bla_NDM assemblies (Iraq 2019 & UK 2022).
  2. Phenotype validation fixes:
     - Add Trimethoprim/sulfamethoxazole (n=163) to Table 6.
     - Audit Intermediate ciprofloxacin calls and extract MIC / testing_standard /
       laboratory_typing_method for the gyrB S464F carriers from BV-BRC amr_pages.jsonl.
  3. Trend model fixes:
     - Post-emergence trend models (2016-2026 for XDR & ESBL; descriptive annual
       share for carbapenemase 2022-2025 instead of 2010-2026 log-linear slope).
     - AMRFinderPlus version-locked sensitivity (v4.2.5 / DB 2025-12-03.1 only).
     - QC-filtered primary trend sensitivity (4.4-5.3 Mb & <=500 contigs).

Outputs:
  results/tables/S28_ndm_assembly_qc.csv
  results/tables/S29_post_emergence_and_db_sensitivity.csv
  results/tables/S30_gyrb_ast_metadata.csv
  results/tables/T6_sxt_addition.csv
"""
import json
import os
import re

import numpy as np
import pandas as pd
import statsmodels.api as sm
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


def fit_logit(df, col, y0=2010, y1=2026):
    sub = df.dropna(subset=["year", "bioproject_acc"]).copy()
    sub = sub[(sub["year"] >= y0) & (sub["year"] <= y1)]
    y = sub[col].astype(int).values
    if y.sum() < 10 or (len(y) - y.sum()) < 10 or sub["year"].nunique() < 5:
        return dict(n=len(sub), events=int(y.sum()), clusters=sub["bioproject_acc"].nunique(),
                    or_yr=np.nan, ci_lo=np.nan, ci_hi=np.nan, p=np.nan)
    X = sm.add_constant((sub["year"] - float(y0)).values)
    groups = sub["bioproject_acc"].astype(str).values
    res = sm.GLM(y, X, family=sm.families.Binomial()).fit(
        cov_type="cluster", cov_kwds={"groups": groups}
    )
    b, se = res.params[1], res.bse[1]
    return dict(
        n=len(sub), events=int(y.sum()), clusters=int(sub["bioproject_acc"].nunique()),
        or_yr=round(float(np.exp(b)), 3),
        ci_lo=round(float(np.exp(b - 1.96 * se)), 3),
        ci_hi=round(float(np.exp(b + 1.96 * se)), 3),
        p=float(res.pvalues[1]),
    )


def audit_assembly_qc(prim):
    print("=== 1. Assembly QC Audit ===")
    has_stats = prim["asm_stats_length_bp"].notna() & prim["asm_stats_n_contig"].notna()
    qc_pass = has_stats & (prim["asm_stats_length_bp"].between(4_400_000, 5_300_000)) & (prim["asm_stats_n_contig"] <= 500)
    print(f"Primary set with assembly stats: {int(has_stats.sum())}/{len(prim)} ({100*has_stats.mean():.1f}%)")
    print(f"Pass Typhi QC (4.4-5.3 Mb & <=500 contigs): {int(qc_pass.sum())}/{int(has_stats.sum())} ({100*qc_pass.sum()/has_stats.sum():.2f}%)")
    print(f"Median length: {prim['asm_stats_length_bp'].median()/1e6:.3f} Mb, median contigs: {prim['asm_stats_n_contig'].median():.0f}, median N50: {prim['asm_stats_contig_n50'].median()/1e3:.1f} kb")

    # 36 bla_NDM isolates
    ndm = prim[prim["carbapenemase"] == True].copy()
    ndm["qc_pass"] = ndm["asm_stats_length_bp"].between(4_400_000, 5_300_000) & (ndm["asm_stats_n_contig"] <= 500)
    ndm_cols = ["biosample_acc", "bioproject_acc", "asm_acc", "country", "year",
                "asm_stats_length_bp", "asm_stats_n_contig", "asm_stats_contig_n50", "qc_pass", "AMR_genotypes"]
    ndm[ndm_cols].to_csv(os.path.join(TAB, "S28_ndm_assembly_qc.csv"), index=False)
    print(f"\n36 bla_NDM isolates: {int(ndm['qc_pass'].sum())}/36 pass Typhi QC (4.4-5.3 Mb & <=500 contigs)")
    print(f"  Length range: {ndm['asm_stats_length_bp'].min()/1e6:.2f}-{ndm['asm_stats_length_bp'].max()/1e6:.2f} Mb")
    print(f"  Contigs range: {ndm['asm_stats_n_contig'].min():.0f}-{ndm['asm_stats_n_contig'].max():.0f} (median {ndm['asm_stats_n_contig'].median():.0f})")
    print(f"  BioProjects (all 36): {ndm['bioproject_acc'].value_counts().to_dict()}")

    # Indian 2022-2025 denominator
    ind = prim[(prim["country"] == "India") & (prim["year"].between(2022, 2025))]
    print("\nIndia 2022-2025 carbapenemase denominator:")
    for yr, grp in ind.groupby("year"):
        k = int(grp["carbapenemase"].sum())
        bp = grp[grp["carbapenemase"] == True]["bioproject_acc"].nunique()
        print(f"  {int(yr)}: {k}/{len(grp)} ({100*k/len(grp):.1f}%), from {bp} BioProject(s) out of {grp['bioproject_acc'].nunique()} Indian BioProjects")
    print(f"  Total India 2022-2025: {int(ind['carbapenemase'].sum())}/{len(ind)} ({100*ind['carbapenemase'].mean():.1f}%), from {ind[ind['carbapenemase']==True]['bioproject_acc'].nunique()} BioProjects")

    # Check the 2 pilot bla_NDM assemblies
    pilot_work = os.path.join(ROOT, "pilot", "work")
    print("\nPilot bla_NDM assemblies check:")
    for fn in os.listdir(pilot_work):
        if fn.endswith("_amrfinder.tsv"):
            txt = open(os.path.join(pilot_work, fn), encoding="utf-8", errors="ignore").read()
            if "blaNDM" in txt:
                run = fn.replace("_amrfinder.tsv", "")
                fa = os.path.join(pilot_work, f"{run}_spades", "contigs.fasta")
                n_ctg, tot_bp = 0, 0
                if os.path.exists(fa):
                    for line in open(fa, encoding="utf-8", errors="ignore"):
                        if line.startswith(">"):
                            n_ctg += 1
                        else:
                            tot_bp += len(line.strip())
                ndm_lines = [l for l in txt.splitlines() if "blaNDM" in l]
                print(f"  Pilot run {run}: contigs={n_ctg}, length={tot_bp/1e6:.2f} Mb -> {ndm_lines[0][:120]}")


def audit_phenotypes(prim):
    print("\n=== 2. Phenotype Validation Fixes (SXT + gyrB S464F MIC/Breakpoint Audit) ===")
    ph = pd.read_csv(os.path.join(ROOT, "data", "processed", "bvbrc_phenotypes_long.csv"), low_memory=False)
    lab = ph[ph["evidence"] == "Laboratory Method"].copy()
    bv_g = json.loads(open(os.path.join(ROOT, "data", "external", "bvbrc", "genomes.json"), encoding="utf-8").read())
    bv_df = pd.DataFrame(bv_g)[["genome_id", "biosample_accession"]].dropna()
    bv_df["genome_id"] = bv_df["genome_id"].astype(str)
    lab["genome_id"] = lab["genome_id"].astype(str)
    lab = lab.merge(bv_df, on="genome_id", how="inner")
    m = lab.merge(prim, left_on="biosample_accession", right_on="biosample_acc", how="inner")

    # 2a. Trimethoprim/sulfamethoxazole (n=163)
    def has_re(g, pat):
        if not isinstance(g, str):
            return False
        return any(re.match(pat, t.strip().strip('"').split("=")[0]) for t in g.split(","))

    sxt = m[(m["antibiotic"] == "trimethoprim/sulfamethoxazole") & (m["resistant_phenotype"].isin(["Resistant", "Susceptible"]))].drop_duplicates("biosample_acc").copy()
    sxt["has_dfrA"] = sxt["AMR_genotypes"].apply(lambda g: has_re(g, r"^dfrA"))
    sxt["has_sul"] = sxt["AMR_genotypes"].apply(lambda g: has_re(g, r"^sul"))
    sxt["pred_both"] = sxt["has_dfrA"] & sxt["has_sul"]
    sxt["pred_either"] = sxt["has_dfrA"] | sxt["has_sul"]

    sxt_rows = []
    for rname, col in [("dfrA AND sul (primary MDR rule)", "pred_both"), ("dfrA OR sul", "pred_either")]:
        yt = (sxt["resistant_phenotype"] == "Resistant").values
        yp = sxt[col].values
        tp, fp, fn, tn = int((yt & yp).sum()), int((~yt & yp).sum()), int((yt & ~yp).sum()), int((~yt & ~yp).sum())
        slo, shi = wilson(tp, tp + fn)
        splo, sphi = wilson(tn, tn + fp)
        sxt_rows.append(dict(
            drug="Trimethoprim/sulfamethoxazole", rule=rname, n=len(sxt), R=tp + fn, S=tn + fp,
            tp=tp, fp=fp, fn=fn, tn=tn,
            sens=round(100 * tp / (tp + fn), 1), sens_lo=slo, sens_hi=shi,
            spec=round(100 * tn / (tn + fp), 1), spec_lo=splo, spec_hi=sphi,
            ppv=round(100 * tp / (tp + fp), 1), npv=round(100 * tn / (tn + fn), 1),
            kappa=kappa(yt, yp),
        ))
    t6_sxt = pd.DataFrame(sxt_rows)
    t6_sxt.to_csv(os.path.join(TAB, "T6_sxt_addition.csv"), index=False)
    print(t6_sxt[["rule", "n", "R", "S", "sens", "spec", "ppv", "npv", "kappa"]].to_string(index=False))

    # 2b. Check Intermediate ciprofloxacin calls and raw MIC / testing_standard in amr_pages.jsonl
    cip_all = m[m["antibiotic"] == "ciprofloxacin"].drop_duplicates("biosample_acc")
    print("\nCiprofloxacin linked Lab-AST phenotypes (including Intermediate):")
    print(cip_all["resistant_phenotype"].value_counts(dropna=False).to_dict())

    # Parse raw amr_pages.jsonl for ciprofloxacin Laboratory Method records of our linked genomes
    linked_gids = set(cip_all["genome_id"].astype(str))
    raw_txt = open(os.path.join(ROOT, "data", "external", "bvbrc", "amr_pages.jsonl"), encoding="utf-8").read()
    dec = json.JSONDecoder()
    pos, n_len = 0, len(raw_txt)
    cip_meta = []
    while pos < n_len:
        while pos < n_len and raw_txt[pos].isspace():
            pos += 1
        if pos >= n_len:
            break
        obj, pos = dec.raw_decode(raw_txt, pos)
        recs = obj if isinstance(obj, list) else [obj]
        for r in recs:
            if str(r.get("genome_id")) in linked_gids and r.get("evidence") == "Laboratory Method" and r.get("antibiotic") == "ciprofloxacin":
                cip_meta.append({
                    k: r.get(k) for k in (
                        "genome_id", "resistant_phenotype", "measurement", "measurement_sign",
                        "measurement_value", "measurement_unit", "laboratory_typing_method",
                        "testing_standard", "testing_standard_year", "pmid"
                    )
                })
    cm = pd.DataFrame(cip_meta).merge(cip_all[["genome_id", "biosample_acc", "year", "country", "AMR_genotypes"]], on="genome_id", how="left")
    cm["has_gyrb_s464"] = cm["AMR_genotypes"].fillna("").str.contains("gyrB_S464")
    cm.to_csv(os.path.join(TAB, "S30_gyrb_ast_metadata.csv"), index=False)
    print("\nCiprofloxacin Lab-AST testing_standard / method breakdown:")
    print(cm.groupby(["testing_standard", "testing_standard_year", "laboratory_typing_method"], dropna=False).size().reset_index(name="n").to_string(index=False))
    print("\ngyrB S464 carriers in 144 linked ciprofloxacin Lab-AST genomes:")
    gyrb_cm = cm[cm["has_gyrb_s464"]]
    print(gyrb_cm[["biosample_acc", "resistant_phenotype", "measurement_sign", "measurement_value", "measurement_unit", "testing_standard", "testing_standard_year", "laboratory_typing_method", "year"]].to_string(index=False))


def audit_trends(prim):
    print("\n=== 3. Trend Model Fixes (Post-Emergence + AMRFinderPlus Version + Assembly QC) ===")
    base = prim[prim["region"].notna() & (prim["region"] != "Unknown")].copy()
    v425 = base[base["amrfinder_version"] == "4.2.5"].copy()
    qc_ok = base[base["asm_stats_length_bp"].between(4_400_000, 5_300_000) & (base["asm_stats_n_contig"] <= 500)].copy()

    rows = []
    # Post-emergence 2016-2026 for XDR, ESBL, CipR
    for marker, col in [("ESBL", "esbl"), ("XDR", "xdr"), ("CipR", "cip_r")]:
        r = fit_logit(base, col, 2016, 2026)
        r.update(analysis="Post-emergence (2016-2026)", marker=marker)
        rows.append(r)

    # AMRFinderPlus v4.2.5 / DB 2025-12-03.1 locked (2010-2026)
    for marker, col in [("MDR", "mdr"), ("CipNS", "cip_ns"), ("CipR", "cip_r"), ("ESBL", "esbl"), ("XDR", "xdr"), ("AziR", "azi_r")]:
        r = fit_logit(v425, col, 2010, 2026)
        r.update(analysis="AMRFinderPlus 4.2.5 only (2010-2026)", marker=marker)
        rows.append(r)

    # Assembly QC-filtered (4.4-5.3 Mb, <=500 contigs)
    for marker, col in [("MDR", "mdr"), ("CipNS", "cip_ns"), ("CipR", "cip_r"), ("ESBL", "esbl"), ("XDR", "xdr"), ("AziR", "azi_r")]:
        r = fit_logit(qc_ok, col, 2010, 2026)
        r.update(analysis="Assembly QC-filtered (2010-2026)", marker=marker)
        rows.append(r)

    out = pd.DataFrame(rows)[["analysis", "marker", "n", "events", "clusters", "or_yr", "ci_lo", "ci_hi", "p"]]
    out.to_csv(os.path.join(TAB, "S29_post_emergence_and_db_sensitivity.csv"), index=False)
    print(out.to_string(index=False))


def main():
    iso = pd.read_csv(os.path.join(ROOT, "data", "processed", "typhi_isolates.csv"), low_memory=False)
    prim = iso[iso["typhi_basis"] == "computed"].copy()
    audit_assembly_qc(prim)
    audit_phenotypes(prim)
    audit_trends(prim)


if __name__ == "__main__":
    main()
