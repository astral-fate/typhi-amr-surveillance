"""Expanded multi-platform AMR concordance:
  1. BV-BRC (sp_gene API, cached) vs NCBI AMRFinderPlus on all overlapping primary
     Pathogen Detection S. Typhi genomes (n ~ 1,136, up from n = 33).
  2. GTGC / Pathogenwatch (Carey et al. 2023) vs NCBI AMRFinderPlus on all overlapping
     primary genomes (n = 4,164), at both marker and gene/mutation levels.

Outputs:
  data/external/bvbrc/sp_gene_overlap.jsonl
  results/tables/T9_bvbrc_concordance_expanded.csv
  results/tables/S21_bvbrc_source_expanded.csv
  results/tables/T10_gtgc_concordance.csv
  results/tables/S22_gtgc_gene_concordance.csv
"""
import json
import os
import re
import time
from collections import defaultdict

import numpy as np
import pandas as pd
import requests
from statsmodels.stats.proportion import proportion_confint

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TAB = os.path.join(ROOT, "results", "tables")
BV_DIR = os.path.join(ROOT, "data", "external", "bvbrc")
CACHE = os.path.join(BV_DIR, "sp_gene_overlap.jsonl")
os.makedirs(TAB, exist_ok=True)

# Exact same family rules as 04_concordance.py
FAMILIES = [
    ("blaTEM", r"\bTEM\b|TEM-1|TEM family", r"^blaTEM"),
    ("blaCTX-M", r"CTX-M", r"^blaCTX-M"),
    ("blaSHV", r"\bSHV", r"^blaSHV"),
    ("catA1", r"catI\b|CatA1", r"^catA1"),
    ("sul1", r"^sul1$", r"^sul1"),
    ("sul2", r"^sul2$", r"^sul2"),
    ("sul (any)", r"^sul[12]$|Sulfonamide resistance protein", r"^sul"),
    ("dfrA (any)", r"^dfrA\d", r"^dfrA"),
    ("aph(3'')-Ib", r"APH\(3''\)-I", r"^aph\(3''\)-Ib"),
    ("aph(6)-Id", r"APH\(6\)-I[cd]", r"^aph\(6\)-Id"),
    ("qnrS", r"QnrS", r"^qnrS"),
    ("qnrB", r"QnrB", r"^qnrB"),
    ("tet(A)", r"Tet\(A\)|^tet\(A\)", r"^tet\(A\)"),
    ("tet(B)", r"Tet\(B\)|^tet\(B\)", r"^tet\(B\)"),
    ("QRDR mutation (gyrA/gyrB/parC/parE)", r"^(gyrA|gyrB|parC|parE)$", r"^(gyrA|gyrB|parC|parE)_"),
]
MUT_CLASS = "antibiotic resistant gene variant or mutant"


def kappa(a, b):
    a, b = np.asarray(a, dtype=bool), np.asarray(b, dtype=bool)
    n = len(a)
    if n == 0:
        return np.nan
    po = (a == b).mean()
    pe = (a.mean() * b.mean()) + ((1 - a.mean()) * (1 - b.mean()))
    return np.nan if pe >= 1.0 else (po - pe) / (1 - pe)


def wilson(k, n):
    if n == 0:
        return (np.nan, np.nan)
    lo, hi = proportion_confint(k, n, method="wilson")
    return 100 * lo, 100 * hi


def amrf_has(genotypes, fam_re):
    if not isinstance(genotypes, str):
        return False
    return any(re.match(fam_re, t.strip().strip('"').split("=")[0]) for t in genotypes.split(","))


def fetch_bvbrc_sp_genes(genome_ids):
    """Fetch Antibiotic Resistance sp_gene records for genome_ids with local JSONL cache."""
    if os.path.exists(CACHE) and os.path.getsize(CACHE) > 0:
        print(f"Loading cached BV-BRC sp_gene records from {CACHE}")
        recs = []
        with open(CACHE, encoding="utf-8") as f:
            for line in f:
                if line.strip():
                    recs.append(json.loads(line))
        return recs

    print(f"Fetching BV-BRC sp_gene records for {len(genome_ids)} genomes...")
    all_recs = []
    batch_size = 40
    session = requests.Session()
    headers = {"Accept": "application/json", "User-Agent": "python-requests/2.31"}

    for i in range(0, len(genome_ids), batch_size):
        batch = genome_ids[i : i + batch_size]
        in_clause = ",".join(batch)
        url = (
            f"https://www.bv-brc.org/api/sp_gene/"
            f"?in(genome_id,({in_clause}))"
            f"&eq(property,%22Antibiotic%20Resistance%22)"
            f"&select(genome_id,source,gene,product,classification,evidence)"
            f"&limit(25000)"
        )
        for attempt in range(3):
            try:
                r = session.get(url, headers=headers, timeout=45)
                r.raise_for_status()
                rows = r.json()
                all_recs.extend(rows)
                break
            except Exception as exc:
                if attempt == 2:
                    raise
                print(f"  retry {attempt+1} for batch {i}: {exc}")
                time.sleep(2 * (attempt + 1))
        if (i // batch_size) % 5 == 0 or i + batch_size >= len(genome_ids):
            print(f"  fetched {min(i + batch_size, len(genome_ids))}/{len(genome_ids)} genomes ({len(all_recs)} hits)")

    with open(CACHE, "w", encoding="utf-8") as f:
        for rec in all_recs:
            f.write(json.dumps(rec) + "\n")
    return all_recs


def run_bvbrc_concordance(prim):
    bv_g = json.loads(open(os.path.join(BV_DIR, "genomes.json"), encoding="utf-8").read())
    bv_df = pd.DataFrame(bv_g)
    bv_df = bv_df[bv_df["biosample_accession"].notna()].drop_duplicates("biosample_accession")
    m = prim.merge(
        bv_df[["genome_id", "biosample_accession"]],
        left_on="biosample_acc",
        right_on="biosample_accession",
        how="inner",
    )
    print(f"\n=== 1. BV-BRC vs AMRFinderPlus (n={len(m)} overlapping genomes) ===")
    gids = m["genome_id"].astype(str).tolist()
    recs = fetch_bvbrc_sp_genes(gids)

    by_gid = defaultdict(list)
    for rec in recs:
        gid = str(rec.get("genome_id"))
        gene = rec.get("gene") or ""
        prod = rec.get("product") or ""
        cls = " ".join(rec.get("classification") or []) if isinstance(rec.get("classification"), list) else str(rec.get("classification") or "")
        src = rec.get("source") or ""
        by_gid[gid].append((src, gene, prod, f"{gene} | {prod}", cls))

    # Restrict to genomes that actually have sp_gene annotations in BV-BRC
    annotated_gids = set(by_gid.keys())
    m_ann = m[m["genome_id"].astype(str).isin(annotated_gids)].copy()
    print(f"Genomes with BV-BRC sp_gene AR annotations: {len(m_ann)} / {len(m)}")

    def bv_has(gid, fam_re, fam, source=None):
        rows = by_gid.get(str(gid), [])
        if source:
            rows = [x for x in rows if x[0] == source]
        if fam.startswith("QRDR"):
            return any(MUT_CLASS in x[4] and re.match(fam_re, x[1]) for x in rows)
        if fam == "dfrA (any)":
            return any(
                re.match(fam_re, x[1]) or (x[0] == "NDARO" and "Dihydrofolate reductase" in x[2])
                for x in rows
            )
        return any(re.search(fam_re, x[3]) or re.match(fam_re, x[1]) for x in rows)

    # Evaluate per family
    fam_rows = []
    src_rows = []
    acq_pairs_a, acq_pairs_b = [], []
    identical_profiles = 0

    per_genome_match = defaultdict(lambda: True)

    for fam, bre, are in FAMILIES:
        a = np.array([amrf_has(g, are) for g in m_ann["AMR_genotypes"]], dtype=bool)
        b = np.array([bv_has(gid, bre, fam) for gid in m_ann["genome_id"]], dtype=bool)
        tp = int((a & b).sum())
        fp = int((~a & b).sum())
        fn = int((a & ~b).sum())
        tn = int((~a & ~b).sum())
        n = len(a)
        agree = 100.0 * (tp + tn) / n
        sens = 100.0 * tp / (tp + fn) if (tp + fn) else np.nan
        spec = 100.0 * tn / (tn + fp) if (tn + fp) else np.nan
        k = kappa(a, b)
        fam_rows.append(dict(
            family=fam, n=n, amrf_pos=int(a.sum()), bvbrc_pos=int(b.sum()),
            tp=tp, fp=fp, fn=fn, tn=tn,
            agreement_pct=round(agree, 2),
            sensitivity_pct=round(sens, 2) if not np.isnan(sens) else np.nan,
            specificity_pct=round(spec, 2) if not np.isnan(spec) else np.nan,
            kappa=round(k, 3) if not np.isnan(k) else np.nan,
        ))
        if not fam.startswith("QRDR") and fam != "sul (any)":
            acq_pairs_a.append(a)
            acq_pairs_b.append(b)
            for idx, same in enumerate(a == b):
                if not same:
                    per_genome_match[idx] = False

        # By BV-BRC source
        srow = dict(family=fam, amrf_pos=int(a.sum()))
        for src in ("CARD", "NDARO", "PATRIC"):
            bs = np.array([bv_has(gid, bre, fam, src) for gid in m_ann["genome_id"]], dtype=bool)
            s_tp = int((a & bs).sum())
            srow[f"{src}_tp"] = s_tp
            srow[f"{src}_sens_pct"] = round(100.0 * s_tp / a.sum(), 1) if a.sum() else np.nan
        src_rows.append(srow)

    all_a = np.concatenate(acq_pairs_a)
    all_b = np.concatenate(acq_pairs_b)
    overall_agree = 100.0 * (all_a == all_b).mean()
    overall_k = kappa(all_a, all_b)
    identical_profiles = sum(1 for idx in range(len(m_ann)) if per_genome_match[idx])

    fam_rows.append(dict(
        family="OVERALL (acquired genes)",
        n=len(all_a),
        amrf_pos=int(all_a.sum()),
        bvbrc_pos=int(all_b.sum()),
        tp=int((all_a & all_b).sum()),
        fp=int((~all_a & all_b).sum()),
        fn=int((all_a & ~all_b).sum()),
        tn=int((~all_a & ~all_b).sum()),
        agreement_pct=round(overall_agree, 2),
        sensitivity_pct=round(100.0 * (all_a & all_b).sum() / all_a.sum(), 2),
        specificity_pct=round(100.0 * (~all_a & ~all_b).sum() / (~all_a).sum(), 2),
        kappa=round(overall_k, 3),
    ))

    t9 = pd.DataFrame(fam_rows)
    s21 = pd.DataFrame(src_rows)
    t9.to_csv(os.path.join(TAB, "T9_bvbrc_concordance_expanded.csv"), index=False)
    s21.to_csv(os.path.join(TAB, "S21_bvbrc_source_expanded.csv"), index=False)
    print(f"Overall acquired-gene agreement: {overall_agree:.2f}%, kappa={overall_k:.3f}, identical profiles={identical_profiles}/{len(m_ann)} ({100*identical_profiles/len(m_ann):.1f}%)")
    print(t9[["family", "amrf_pos", "bvbrc_pos", "tp", "fp", "fn", "agreement_pct", "kappa"]].to_string(index=False))


def run_gtgc_concordance(prim):
    tgc = pd.read_csv(os.path.join(ROOT, "data", "external", "carey2023", "TGC_data.csv"), low_memory=False)
    tgc = tgc.dropna(subset=["Sample Accession"]).drop_duplicates("Sample Accession")
    m = prim.merge(tgc, left_on="biosample_acc", right_on="Sample Accession", how="inner")
    print(f"\n=== 2. AMRFinderPlus vs GTGC/Pathogenwatch (n={len(m)} overlapping genomes) ===")

    # Marker-level comparison
    marker_map = [
        ("MDR", "mdr", "MDR"),
        ("CipNS", "cip_ns", "cipNS"),
        ("CipR", "cip_r", "cipR"),
        ("XDR", "xdr", "XDR"),
        ("AziR", "azi_r", "aziR"),
    ]
    m_rows = []
    for label, pd_col, tgc_col in marker_map:
        a = m[pd_col].astype(bool).values
        b = (m[tgc_col].fillna(0).astype(float) > 0).values
        tp = int((a & b).sum())
        fp = int((~a & b).sum())
        fn = int((a & ~b).sum())
        tn = int((~a & ~b).sum())
        agree = 100.0 * (tp + tn) / len(a)
        k = kappa(a, b)
        m_rows.append(dict(
            marker=label, n=len(a), amrf_pos=int(a.sum()), gtgc_pos=int(b.sum()),
            tp=tp, fp=fp, fn=fn, tn=tn,
            agreement_pct=round(agree, 2),
            kappa=round(k, 3) if not np.isnan(k) else np.nan,
        ))
    t10 = pd.DataFrame(m_rows)
    t10.to_csv(os.path.join(TAB, "T10_gtgc_concordance.csv"), index=False)
    print(t10.to_string(index=False))

    # Gene/mutation-level comparison
    gene_map = [
        ("blaTEM", r"^blaTEM", ["blaTEM-1D"]),
        ("blaCTX-M-15", r"^blaCTX-M-15", ["blaCTX-M-15_23"]),
        ("catA1", r"^catA1", ["catA1"]),
        ("sul1", r"^sul1", ["sul1"]),
        ("sul2", r"^sul2", ["sul2"]),
        ("dfrA7", r"^dfrA7", ["dfrA7"]),
        ("dfrA (any)", r"^dfrA", ["dfrA1", "dfrA14", "dfrA15", "dfrA17", "dfrA18", "dfrA5", "dfrA7"]),
        ("qnrS", r"^qnrS", ["qnrS"]),
        ("tet(A)/(B)", r"^tet\([AB]\)", ["tetA(A)", "tetA(B)"]),
        ("gyrA S83F", r"^gyrA_S83F", ["gyrA_S83F"]),
        ("gyrA S83Y", r"^gyrA_S83Y", ["gyrA_S83Y"]),
        ("gyrA D87N", r"^gyrA_D87N", ["gyrA_D87N"]),
        ("parC S80I", r"^parC_S80I", ["parC_S80I"]),
        ("gyrB S464F", r"^gyrB_S464F", ["gyrB_S464F"]),
        ("acrB R717Q/L", r"^acrB_R717[QL]", ["acrB_R717L", "acrB_R717Q"]),
    ]
    g_rows = []
    for label, are, tgc_cols in gene_map:
        a = np.array([amrf_has(g, are) for g in m["AMR_genotypes"]], dtype=bool)
        b = (m[tgc_cols].fillna(0).astype(float).sum(axis=1) > 0).values
        tp = int((a & b).sum())
        fp = int((~a & b).sum())
        fn = int((a & ~b).sum())
        tn = int((~a & ~b).sum())
        agree = 100.0 * (tp + tn) / len(a)
        k = kappa(a, b)
        g_rows.append(dict(
            determinant=label, n=len(a), amrf_pos=int(a.sum()), gtgc_pos=int(b.sum()),
            tp=tp, fp=fp, fn=fn, tn=tn,
            agreement_pct=round(agree, 2),
            kappa=round(k, 3) if not np.isnan(k) else np.nan,
        ))
    s22 = pd.DataFrame(g_rows)
    s22.to_csv(os.path.join(TAB, "S22_gtgc_gene_concordance.csv"), index=False)
    print("\nGene/mutation concordance vs GTGC:")
    print(s22[["determinant", "amrf_pos", "gtgc_pos", "tp", "fp", "fn", "agreement_pct", "kappa"]].to_string(index=False))


def main():
    iso = pd.read_csv(os.path.join(ROOT, "data", "processed", "typhi_isolates.csv"), low_memory=False)
    prim = iso[iso["typhi_basis"] == "computed"].copy()
    run_bvbrc_concordance(prim)
    run_gtgc_concordance(prim)


if __name__ == "__main__":
    main()
