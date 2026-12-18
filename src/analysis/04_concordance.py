"""Concordance between BV-BRC AMR annotation of the 33 in-house assemblies and
NCBI AMRFinderPlus calls (Pathogen Detection) for the same BioSamples.

Genome label STn corresponds to row n of the in-house sample sheet.
Input : data/processed/bvbrc_amr_hits.csv, data/processed/typhi_isolates.csv,
        the in-house sample sheet (argv[1])
Output: results/tables/T4_concordance_*.csv, results/figures/Fig6_concordance.*
"""
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from statsmodels.stats.proportion import proportion_confint

from style import CAT, INK, MUTED, apply_style, savefig

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TAB = os.path.join(ROOT, "results", "tables")
FIG = os.path.join(ROOT, "results", "figures")
SHEET = sys.argv[1] if len(sys.argv) > 1 else \
    r"D:\bio\Fatimah Emad Eldin -20261025T051502Z-1-001\Project\35 sample data.xlsx"
apply_style()

# ---- sample mapping ----------------------------------------------------------
s = pd.read_excel(SHEET)
s["sample_no"] = np.arange(1, len(s) + 1)  # S/N column has a typo (row 16 reads '165')
s["genome_label"] = "ST" + s.sample_no.astype(str)
s = s.rename(columns={"Biosample": "biosample_acc", "SRA": "run_acc", "Region": "sheet_country",
                      "Year": "sheet_year"})

hits = pd.read_csv(os.path.join(ROOT, "data", "processed", "bvbrc_amr_hits.csv"))
pd_all = pd.read_csv(os.path.join(ROOT, "data", "processed", "typhi_isolates.csv"), low_memory=False)
labels = sorted(hits.genome_label.unique(), key=lambda x: int(x[2:]))
# Join on the sequencing run that was assembled; the sheet BioSample is wrong for ST24
# (ERR11414250 belongs to SAMEA112364899, not SAMN37985111).
# PD lists one run per isolate (sometimes none), so unmatched runs fall back to the sheet BioSample.
base = s[s.genome_label.isin(labels)].rename(columns={"biosample_acc": "sheet_biosample"})
by_run = base.merge(pd_all, left_on="run_acc", right_on="Run", how="inner")
rest = base[~base.genome_label.isin(by_run.genome_label)]
by_bs = rest.merge(pd_all, left_on="sheet_biosample", right_on="biosample_acc", how="left")
by_run["join_key"], by_bs["join_key"] = "run", "biosample"
m = pd.concat([by_run, by_bs], ignore_index=True)
m = m.sort_values("genome_label", key=lambda x: x.str[2:].astype(int)).reset_index(drop=True)
m["biosample_mismatch"] = m.biosample_acc.notna() & (m.biosample_acc != m.sheet_biosample)
print("Sheet BioSample disagrees with run's BioSample:",
      m.loc[m.biosample_mismatch, ["genome_label", "sheet_biosample", "biosample_acc"]].values.tolist())
missing = m[m.target_acc.isna()].genome_label.tolist()
print("Genomes without a Pathogen Detection record:", missing)
m[["genome_label", "sheet_biosample", "biosample_acc", "biosample_mismatch", "typhi_basis", "run_acc", "sheet_country", "sheet_year", "Sequencing Platform",
   "target_acc", "asm_acc", "country", "year", "asm_stats_n_contig", "AMR_genotypes"]].to_csv(
    os.path.join(TAB, "S10_inhouse_sample_map.csv"), index=False)
m = m[m.target_acc.notna()]

# ---- gene-family harmonisation ------------------------------------------------
# (family, BV-BRC regex on Gene/Product text, AMRFinderPlus symbol regex)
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


def bv_text(row):
    return " | ".join(str(row[c]) for c in ("Gene", "Product") if pd.notna(row[c]))


hits["text"] = hits.apply(bv_text, axis=1)


def bv_has(label, fam_re, fam, source=None):
    h = hits[hits.genome_label == label]
    if source:
        h = h[h.Source == source]
    if fam.startswith("QRDR"):
        h = h[h.Classification.fillna("").str.contains(MUT_CLASS)]
        return h.Gene.fillna("").str.match(fam_re).any()
    if fam == "dfrA (any)":
        # PATRIC 'folA, Dfr' is the chromosomal gene; acquired dfrA = CARD dfrA* symbol or NDARO DHFR hit
        return h.Gene.fillna("").str.match(fam_re).any() or \
            ((h.Source == "NDARO") & h.Product.fillna("").str.contains("Dihydrofolate reductase")).any()
    return any(re.search(fam_re, t) for t in h.text) or h.Gene.fillna("").str.match(fam_re).any()


def amrf_has(genotypes, fam_re):
    if not isinstance(genotypes, str):
        return False
    return any(re.match(fam_re, t.strip().strip('"').split("=")[0]) for t in genotypes.split(","))


rows = []
for _, r in m.iterrows():
    for fam, bre, are in FAMILIES:
        row = dict(genome_label=r.genome_label, family=fam, amrfinder=amrf_has(r.AMR_genotypes, are),
                   bvbrc_any=bv_has(r.genome_label, bre, fam))
        for src in ("CARD", "NDARO", "PATRIC"):
            row[f"bvbrc_{src}"] = bv_has(r.genome_label, bre, fam, src)
        rows.append(row)
calls = pd.DataFrame(rows)
calls.to_csv(os.path.join(TAB, "S11_concordance_calls.csv"), index=False)


def kappa(a, b):
    a, b = np.asarray(a, int), np.asarray(b, int)
    po = (a == b).mean()
    pe = a.mean() * b.mean() + (1 - a.mean()) * (1 - b.mean())
    return np.nan if pe == 1 else (po - pe) / (1 - pe)


def summarise(col):
    out = []
    for fam, g in calls.groupby("family", sort=False):
        a, b = g.amrfinder, g[col]
        tp, fp = int((a & b).sum()), int((~a & b).sum())
        fn, tn = int((a & ~b).sum()), int((~a & ~b).sum())
        sens = tp / (tp + fn) if tp + fn else np.nan
        ppv = tp / (tp + fp) if tp + fp else np.nan
        slo, shi = proportion_confint(tp, tp + fn, method="wilson") if tp + fn else (np.nan, np.nan)
        out.append(dict(family=fam, comparator=col, amrfinder_pos=tp + fn, bvbrc_pos=tp + fp, TP=tp, FP=fp,
                        FN=fn, TN=tn, sensitivity=sens, sens_lo=slo, sens_hi=shi, ppv=ppv,
                        agreement=(tp + tn) / len(g), kappa=kappa(a, b)))
    return pd.DataFrame(out)


conc = pd.concat([summarise(c) for c in ["bvbrc_any", "bvbrc_CARD", "bvbrc_NDARO", "bvbrc_PATRIC"]])
conc.round(3).to_csv(os.path.join(TAB, "T4_concordance.csv"), index=False)
print(conc[conc.comparator == "bvbrc_any"].round(2).to_string(index=False))

# overall acquired-gene concordance (excluding QRDR) and profile-level agreement
acq = calls[~calls.family.str.startswith("QRDR") & ~calls.family.isin(["sul (any)", "dfrA (any)"])]
tot = dict(
    n_genomes=int(m.genome_label.nunique()),
    gene_level_agreement=round((acq.amrfinder == acq.bvbrc_any).mean(), 4),
    gene_level_kappa=round(kappa(acq.amrfinder, acq.bvbrc_any), 4),
    genomes_identical_acquired_profile=int(acq.groupby("genome_label").apply(
        lambda g: (g.amrfinder == g.bvbrc_any).all()).sum()),
    qrdr_amrfinder_pos=int(calls[calls.family.str.startswith("QRDR")].amrfinder.sum()),
    qrdr_bvbrc_pos=int(calls[calls.family.str.startswith("QRDR")].bvbrc_any.sum()),
)
# which acquired dfrA alleles BV-BRC missed
fn = calls[(calls.family == "dfrA (any)") & calls.amrfinder & ~calls.bvbrc_any].genome_label
tot["dfrA_missed_alleles"] = m[m.genome_label.isin(fn)].AMR_genotypes.str.findall(r"dfrA\d+").explode().value_counts().to_dict()

# composition of the BV-BRC output: hits to acquired-gene families vs everything else
acq_re = "|".join(f"(?:{b})" for f, b, _ in FAMILIES if not f.startswith("QRDR"))
is_acq = hits.text.str.contains(acq_re, regex=True) | hits.Gene.fillna("").str.match(r"^dfrA\d")
is_acq &= ~((hits.Source == "PATRIC") & hits.Gene.fillna("").str.startswith("folA"))
tot["bvbrc_hits_total"] = int(len(hits))
tot["bvbrc_hits_acquired_family"] = int(is_acq.sum())
tot["bvbrc_hits_pct_acquired"] = round(100 * is_acq.mean(), 1)
tot["bvbrc_hits_per_genome_median"] = float(hits.groupby("genome_label").size().median())
core = hits.groupby("gene_raw").genome_label.nunique()
tot["bvbrc_elements_in_all_genomes"] = int((core == hits.genome_label.nunique()).sum())
comp = hits.assign(acquired=is_acq).groupby(["Classification", "acquired"]).size().unstack(fill_value=0)
comp.to_csv(os.path.join(TAB, "S13_bvbrc_hit_composition.csv"))
pd.Series(tot).to_csv(os.path.join(TAB, "T4b_concordance_overall.csv"))
print(tot)

# Typhi-relevant AMRFinderPlus calls absent from the BV-BRC family list
extra = m.AMR_genotypes.fillna("").str.split(",").explode().str.strip('"').str.split("=").str[0]
print("AMRFinderPlus elements in in-house set:", extra.value_counts().to_dict())

# genotype markers of the in-house genomes (from AMRFinderPlus) for the description table
cols = ["genome_label", "sheet_country", "sheet_year", "mdr", "cip_ns", "cip_r", "esbl", "xdr", "azi_r", "qrdr_set", "acquired_genes"]
m[cols].to_csv(os.path.join(TAB, "S12_inhouse_genotypes.csv"), index=False)

# ---- Figure 6 ------------------------------------------------------------------
fams = [f for f, _, _ in FAMILIES if f != "sul (any)"]
G = calls[calls.family.isin(fams)]
order = sorted(m.genome_label, key=lambda x: int(x[2:]))
state = np.select([G.amrfinder & G.bvbrc_any, G.amrfinder & ~G.bvbrc_any, ~G.amrfinder & G.bvbrc_any],
                  [3, 2, 1], 0)
G = G.assign(state=state)
M = G.pivot(index="family", columns="genome_label", values="state").loc[fams, order]
from matplotlib.colors import ListedColormap
cmap = ListedColormap(["#f4f4f1", CAT[1], CAT[3], CAT[0]])
fig, ax = plt.subplots(figsize=(13, 5.4))
ax.imshow(M.values, cmap=cmap, vmin=-0.5, vmax=3.5, aspect="auto")
ax.set_xticks(range(len(order)), order, rotation=90, fontsize=8)
ax.set_yticks(range(len(fams)), fams, fontsize=8.5)
ax.set_xticks(np.arange(-.5, len(order)), minor=True)
ax.set_yticks(np.arange(-.5, len(fams)), minor=True)
ax.grid(which="minor", color="white", lw=1.5)
ax.grid(which="major", visible=False)
ax.tick_params(which="minor", length=0)
for sp in ax.spines.values():
    sp.set_visible(False)
import matplotlib.patches as mp
ax.legend(handles=[mp.Patch(color=CAT[0], label="Both tools"), mp.Patch(color=CAT[3], label="AMRFinderPlus only"),
                   mp.Patch(color=CAT[1], label="BV-BRC only"), mp.Patch(color="#f4f4f1", label="Neither")],
          frameon=False, ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.16), fontsize=9)
ax.set_title("Per-genome concordance of AMR determinant calls: BV-BRC vs AMRFinderPlus", loc="left")
savefig(fig, FIG, "Fig6_concordance")
