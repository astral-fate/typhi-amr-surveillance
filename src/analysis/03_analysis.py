"""Descriptive epidemiology, temporal trend models and figures for the Typhi
Pathogen Detection dataset.

Input : data/processed/typhi_isolates.csv
Output: results/tables/*.csv, results/figures/*.png|pdf, results/key_numbers.json
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.proportion import proportion_confint

from regions import NON_ENDEMIC
from style import CAT, GRID, INK, MUTED, apply_style, savefig

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TAB = os.path.join(ROOT, "results", "tables")
FIG = os.path.join(ROOT, "results", "figures")
apply_style()

d_all = pd.read_csv(os.path.join(ROOT, "data", "processed", "typhi_isolates.csv"), low_memory=False)
d_all["endemic"] = np.where(d_all["country"].isna(), np.nan, ~d_all["country"].isin(NON_ENDEMIC))
d_all["region"] = d_all["region"].fillna("Unknown")
d = d_all[d_all.typhi_basis == "computed"].copy()

MARKERS = [("mdr", "MDR"), ("cip_ns", "CipNS"), ("cip_r", "CipR"), ("esbl", "ESBL"),
           ("xdr", "XDR"), ("azi_r", "AziR"), ("carbapenemase", "Carbapenemase")]
REGION_ORDER = ["South Asia", "Southeast Asia", "East Asia", "Sub-Saharan Africa",
                "North Africa & Middle East", "Latin America & Caribbean", "Oceania",
                "Europe", "North America", "Unknown"]
key = {}


def wilson(k, n):
    lo, hi = proportion_confint(k, n, method="wilson")
    return lo, hi


# ---- Table 1: dataset characteristics ---------------------------------------
t1 = []
for r in REGION_ORDER:
    s = d[d.region == r]
    yrs = s.year.dropna()
    t1.append(dict(region=r, n=len(s), pct_of_total=round(100 * len(s) / len(d), 1),
                   n_countries=s.country.nunique(),
                   year_range=f"{int(yrs.min())}-{int(yrs.max())}" if len(yrs) else "-",
                   median_year=int(yrs.median()) if len(yrs) else None,
                   pct_with_year=round(100 * s.year.notna().mean(), 1),
                   n_bioprojects=s.bioproject_acc.nunique(),
                   median_contigs=int(s.asm_stats_n_contig.median()) if s.asm_stats_n_contig.notna().any() else None))
t1.append(dict(region="All", n=len(d), pct_of_total=100.0, n_countries=d.country.nunique(),
               year_range=f"{int(d.year.min())}-{int(d.year.max())}", median_year=int(d.year.median()),
               pct_with_year=round(100 * d.year.notna().mean(), 1), n_bioprojects=d.bioproject_acc.nunique(),
               median_contigs=int(d.asm_stats_n_contig.median())))
pd.DataFrame(t1).to_csv(os.path.join(TAB, "T1_dataset_by_region.csv"), index=False)

# ---- Table 2: prevalence by region with Wilson CIs --------------------------
rows = []
for r in REGION_ORDER + ["All"]:
    s = d if r == "All" else d[d.region == r]
    for col, lab in MARKERS + [("no_determinant", "No determinant")]:
        k, n = int(s[col].sum()), len(s)
        lo, hi = wilson(k, n)
        rows.append(dict(region=r, marker=lab, k=k, n=n, pct=100 * k / n, lo=100 * lo, hi=100 * hi))
prev = pd.DataFrame(rows)
prev.round(2).to_csv(os.path.join(TAB, "T2_prevalence_by_region.csv"), index=False)
for _, x in prev[prev.region == "All"].iterrows():
    key[f"overall_{x.marker}"] = f"{x.pct:.1f}% ({x.lo:.1f}-{x.hi:.1f}; {x.k}/{x.n})"

# endemic vs non-endemic setting
rows = []
for lab_e, mask in [("Endemic setting", d.endemic == 1), ("Non-endemic setting", d.endemic == 0)]:
    s = d[mask]
    for col, lab in MARKERS:
        k, n = int(s[col].sum()), len(s)
        lo, hi = wilson(k, n)
        rows.append(dict(setting=lab_e, marker=lab, k=k, n=n, pct=100 * k / n, lo=100 * lo, hi=100 * hi))
pd.DataFrame(rows).round(2).to_csv(os.path.join(TAB, "S2_prevalence_by_setting.csv"), index=False)

# ---- Gene-level frequencies -------------------------------------------------
genes = d.acquired_genes.dropna().str.split(";").explode()
gene_freq = genes.value_counts().rename_axis("gene").reset_index(name="n_isolates")
gene_freq["pct"] = 100 * gene_freq.n_isolates / len(d)
gene_freq.round(2).to_csv(os.path.join(TAB, "S3_acquired_gene_frequency.csv"), index=False)
qr = d.qrdr_set.dropna().str.split(";").explode().value_counts().rename_axis("mutation").reset_index(name="n")
qr["pct"] = 100 * qr.n / len(d)
qr.round(2).to_csv(os.path.join(TAB, "S4_qrdr_mutation_frequency.csv"), index=False)

# ---- Trend models: logit(marker) ~ year, cluster-robust by BioProject -------
TREND_YEARS = (2010, 2026)  # 2026 is a partial year (collection to the Oct 2026 release); flagged in the paper
tm = d[d.year.between(*TREND_YEARS) & (d.region != "Unknown")].copy()
tm["year_c"] = tm.year - TREND_YEARS[0]


def fit_trend(s, col):
    y = s[col].astype(int)
    if y.sum() < 10 or (len(y) - y.sum()) < 10 or s.year.nunique() < 5:
        return None
    X = sm.add_constant(s[["year_c"]])
    groups = pd.factorize(s.bioproject_acc.fillna("NA"))[0]
    res = sm.GLM(y, X, family=sm.families.Binomial()).fit(cov_type="cluster", cov_kwds={"groups": groups})
    b, se = res.params["year_c"], res.bse["year_c"]
    return dict(or_per_year=np.exp(b), lo=np.exp(b - 1.96 * se), hi=np.exp(b + 1.96 * se),
                p=res.pvalues["year_c"], n=len(s), events=int(y.sum()), n_clusters=len(set(groups)))


def trend_table(data, label):
    out = []
    for r in REGION_ORDER[:-1] + ["All regions"]:
        s = data if r == "All regions" else data[data.region == r]
        for col, lab in MARKERS:
            res = fit_trend(s, col)
            out.append(dict(analysis=label, region=r, marker=lab, **(res or dict(n=len(s), events=int(s[col].sum())))))
    t = pd.DataFrame(out)
    # cluster-robust SEs are unreliable with few clusters; flag rather than suppress
    t["exploratory_lt20_clusters"] = t.n_clusters < 20
    ok = t.p.notna()
    t.loc[ok, "q_bh"] = multipletests(t.loc[ok, "p"], method="fdr_bh")[1]
    return t


trends = trend_table(tm, "primary")
trends.to_csv(os.path.join(TAB, "T3_trend_models.csv"), index=False)

# sensitivity analyses
sens = pd.concat([
    trend_table(tm[tm.endemic == 1], "endemic countries only"),
    trend_table(tm[tm.n_partial_hits == 0], "exclude isolates with partial/HMM hits"),
    trend_table(tm[tm.year.between(2015, 2025)], "2015-2025 only"),
    trend_table(d_all[d_all.year.between(*TREND_YEARS) & (d_all.region != "Unknown")]
                .assign(year_c=lambda x: x.year - TREND_YEARS[0]),
                "include submitter-labelled Typhi with incomplete in silico serotype"),
])
sens.to_csv(os.path.join(TAB, "S5_trend_sensitivity.csv"), index=False)

# concordance of trend direction between primary and sensitivity analyses
m = trends[trends.p.notna()][["region", "marker", "or_per_year", "q_bh"]]
cmp = []
for lab, g in sens.groupby("analysis"):
    j = m.merge(g[g.p.notna()][["region", "marker", "or_per_year", "q_bh"]], on=["region", "marker"],
                suffixes=("", "_s"))
    sig = j[j.q_bh < 0.05]
    agree = (np.sign(np.log(sig.or_per_year)) == np.sign(np.log(sig.or_per_year_s))).mean()
    cmp.append(dict(analysis=lab, n_sig_primary_compared=len(sig), direction_agreement=round(agree, 3)))
pd.DataFrame(cmp).to_csv(os.path.join(TAB, "S6_sensitivity_direction_agreement.csv"), index=False)

# ---- Annual prevalence (for figure + supplement) -----------------------------
ann = []
for (r, y), s in tm.groupby(["region", "year"]):
    for col, lab in MARKERS:
        k, n = int(s[col].sum()), len(s)
        lo, hi = wilson(k, n)
        ann.append(dict(region=r, year=int(y), marker=lab, k=k, n=n, pct=100 * k / n, lo=100 * lo, hi=100 * hi))
ann = pd.DataFrame(ann)
ann.round(2).to_csv(os.path.join(TAB, "S7_annual_prevalence.csv"), index=False)

# ---- Figure 1: sampling structure -------------------------------------------
GROUPS = {"South Asia": "South Asia", "Sub-Saharan Africa": "Sub-Saharan Africa",
          "Southeast Asia": "East & Southeast Asia", "East Asia": "East & Southeast Asia",
          "Oceania": "Oceania", "Europe": "Europe", "North America": "North America",
          "North Africa & Middle East": "Other", "Latin America & Caribbean": "Other", "Unknown": "Unknown"}
GORDER = ["South Asia", "Sub-Saharan Africa", "East & Southeast Asia", "Oceania", "Europe",
          "North America", "Other", "Unknown"]
GCOL = dict(zip(GORDER[:-2], CAT[:6]))
GCOL["Other"] = "#898781"
GCOL["Unknown"] = "#d6d5ce"
d["rgroup"] = d.region.map(GROUPS)

fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.6), gridspec_kw=dict(width_ratios=[1.6, 1]))
yy = d[d.year.between(1980, 2026)]
ct = pd.crosstab(yy.year.astype(int), yy.rgroup).reindex(columns=GORDER, fill_value=0)
bottom = np.zeros(len(ct))
for g in GORDER:
    a.bar(ct.index, ct[g], bottom=bottom, color=GCOL[g], width=0.85, edgecolor="white", linewidth=0.6, label=g)
    bottom += ct[g].values
a.set_xlabel("Collection year")
a.set_ylabel("Genomes")
a.set_title("a  Genomes per collection year", loc="left")
a.legend(frameon=False, fontsize=8, ncol=2, loc="upper left")
n_noyear = int(d.year.isna().sum())
a.text(0.99, 0.97, f"{n_noyear:,} genomes without year not shown", transform=a.transAxes, ha="right",
       va="top", fontsize=8, color=MUTED)

top = d.country.value_counts().head(20)[::-1]
cols = [GCOL[GROUPS[d.loc[d.country == c, "region"].iloc[0]]] for c in top.index]
b.barh(top.index, top.values, color=cols, height=0.7, edgecolor="white")
for c, v in zip(top.index, top.values):
    b.text(v + 40, c, f"{v:,}" + ("" if c not in NON_ENDEMIC else "  *"), va="center", fontsize=7.5, color=INK)
b.set_xlabel("Genomes")
b.set_title("b  Top 20 countries of isolation", loc="left")
b.text(0.99, 0.02, "* non-endemic setting", transform=b.transAxes, ha="right", fontsize=8, color=MUTED)
b.set_xlim(0, top.max() * 1.18)
savefig(fig, FIG, "Fig1_sampling")

# ---- Figure 2: prevalence heatmap by region ---------------------------------
hm_regions = [r for r in REGION_ORDER if r != "Unknown"]
hm_markers = ["MDR", "CipNS", "CipR", "ESBL", "XDR", "AziR", "Carbapenemase", "No determinant"]
P = prev.pivot(index="region", columns="marker", values="pct").loc[hm_regions + ["All"], hm_markers]
N = prev.pivot(index="region", columns="marker", values="n").loc[hm_regions + ["All"], "MDR"]
from matplotlib.colors import LinearSegmentedColormap
blues = LinearSegmentedColormap.from_list("b", ["#f4f8fd", "#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])
fig, ax = plt.subplots(figsize=(9.5, 5.2))
ax.imshow(P.values, cmap=blues, vmin=0, vmax=100, aspect="auto")
for i in range(P.shape[0]):
    for j in range(P.shape[1]):
        v = P.values[i, j]
        ax.text(j, i, f"{v:.1f}" if v < 10 else f"{v:.0f}", ha="center", va="center", fontsize=8.5,
                color="white" if v > 55 else INK)
ax.set_xticks(range(len(hm_markers)), hm_markers, rotation=30, ha="right")
ax.set_yticks(range(P.shape[0]), [f"{r}  (n={N[r]:,})" for r in P.index])
ax.axhline(len(hm_regions) - 0.5, color="white", lw=3)
ax.set_xticks(np.arange(-.5, len(hm_markers)), minor=True)
ax.set_yticks(np.arange(-.5, P.shape[0]), minor=True)
ax.grid(which="minor", color="white", lw=1.5)
ax.tick_params(which="minor", length=0)
ax.grid(which="major", visible=False)
ax.set_title("Genotypic resistance prevalence (%) by region of isolation", loc="left")
for s in ax.spines.values():
    s.set_visible(False)
savefig(fig, FIG, "Fig2_prevalence_heatmap")

# ---- Figure 3: temporal trends (small multiples) ----------------------------
PANELS = ["South Asia", "Sub-Saharan Africa", "Southeast Asia", "East Asia", "Oceania",
          "Europe", "North America"]
SERIES = [("MDR", CAT[0], "o"), ("CipNS", CAT[1], "s"), ("CipR", CAT[2], "^"),
          ("ESBL", CAT[3], "D"), ("XDR", CAT[4], "v"), ("AziR", CAT[5], "P")]
MIN_N = 10
fig, axes = plt.subplots(2, 4, figsize=(14, 6.6), sharex=True, sharey=True)
for ax, r in zip(axes.flat, PANELS):
    s = ann[(ann.region == r) & (ann.n >= MIN_N)]
    all_years = np.arange(TREND_YEARS[0], TREND_YEARS[1] + 1)
    for lab, c, mk in SERIES:
        # reindex onto every year so gaps (years with < MIN_N genomes) break the line
        z = s[s.marker == lab].set_index("year").reindex(all_years)
        ax.plot(all_years, z.pct, color=c, lw=2, marker=mk, ms=4.5, label=lab)
    nreg = int(tm[tm.region == r].shape[0])
    ncl = int(tm[tm.region == r].bioproject_acc.nunique())
    ax.set_title(f"{r}\nn={nreg:,} genomes, {ncl} BioProjects", loc="left", fontsize=9.5)
    ax.set_ylim(-3, 103)
    ax.set_xlim(2009.5, 2026.5)
    ax.set_xticks([2010, 2015, 2020, 2025])
ax = axes.flat[-1]
ax.axis("off")
for lab, c, mk in SERIES:
    ax.plot([], [], color=c, lw=2, marker=mk, ms=5, label=lab)
ax.legend(frameon=False, loc="center", fontsize=10, title="Genotype", title_fontsize=10)
ax.text(0.5, 0.06, f"Years with <{MIN_N} genomes in a region\nare omitted (line breaks).\n"
        "Trend estimates: Table 3.", transform=ax.transAxes, ha="center", fontsize=8, color=MUTED)
for ax in axes[1]:
    ax.set_xlabel("Collection year")
for ax in axes[:, 0]:
    ax.set_ylabel("Prevalence (%)")
savefig(fig, FIG, "Fig3_trends")

# ---- Figure 4: fluoroquinolone genotype composition -------------------------
def fq_class(x):
    q, n = x.has_qnr, x.n_qrdr
    if not q and n == 0:
        return "None"
    if q and n == 0:
        return "qnr only"
    if q:
        return "qnr + QRDR"
    if n == 1:
        return "gyrA S83 single" if x.gyrA_S83 else "Other single QRDR"
    if n == 2:
        return "Double QRDR"
    return "Triple QRDR"


d["fq_class"] = d.apply(fq_class, axis=1)
FQ_ORDER = ["None", "gyrA S83 single", "Other single QRDR", "qnr only", "Double QRDR", "qnr + QRDR", "Triple QRDR"]
FQ_COL = dict(zip(FQ_ORDER, ["#e1e0d9", CAT[0], CAT[6], CAT[3], CAT[2], CAT[1], CAT[7]]))
ct = pd.crosstab(d.region, d.fq_class, normalize="index").reindex(index=hm_regions, columns=FQ_ORDER, fill_value=0) * 100
ct.round(2).to_csv(os.path.join(TAB, "S8_fq_genotype_by_region.csv"))
fig, ax = plt.subplots(figsize=(10, 4.8))
left = np.zeros(len(ct))
for c in FQ_ORDER:
    ax.barh(ct.index[::-1], ct[c].values[::-1], left=left[::-1], color=FQ_COL[c], edgecolor="white",
            linewidth=1, height=0.72, label=c)
    left += ct[c].values
ax.set_xlim(0, 100)
ax.set_xlabel("Genomes (%)")
ax.legend(frameon=False, ncol=4, fontsize=8.5, loc="upper center", bbox_to_anchor=(0.45, -0.14))
ax.set_title("Fluoroquinolone resistance genotype by region", loc="left")
ax.grid(axis="y", visible=False)
savefig(fig, FIG, "Fig4_fq_genotypes")

# ---- Figure 5: acquired gene co-occurrence ----------------------------------
gf = gene_freq[gene_freq.pct >= 0.5].gene.tolist()
B = pd.DataFrame({g: d.acquired_genes.fillna("").str.split(";").apply(lambda s, g=g: g in s) for g in gf}).astype(int)
phi = B.corr()
phi.round(3).to_csv(os.path.join(TAB, "S9_gene_cooccurrence_phi.csv"))
import scipy.cluster.hierarchy as h
order = h.leaves_list(h.linkage(1 - phi.values[np.triu_indices(len(gf), 1)], "average"))
phi = phi.iloc[order, order]
div = LinearSegmentedColormap.from_list("d", ["#1c5cab", "#86b6ef", "#f0efec", "#ec835a", "#b8341f"])
fig, ax = plt.subplots(figsize=(8.5, 7.5))
im = ax.imshow(phi.values, cmap=div, vmin=-1, vmax=1)
ax.set_xticks(range(len(phi)), phi.columns, rotation=90, fontsize=8, fontstyle="italic")
ax.set_yticks(range(len(phi)), [f"{g} ({gene_freq.set_index('gene').pct[g]:.1f}%)" for g in phi.index],
              fontsize=8)
ax.grid(False)
cb = fig.colorbar(im, ax=ax, shrink=0.7)
cb.set_label("Phi coefficient")
cb.outline.set_visible(False)
ax.set_title("Co-occurrence of acquired AMR genes (prevalence >= 0.5%)", loc="left")
savefig(fig, FIG, "Fig5_gene_cooccurrence")

# ---- key numbers -----------------------------------------------------------
flow = pd.read_csv(os.path.join(TAB, "S1_filtering_flow.csv"))
key.update(dict(
    n_total=int(len(d)), n_countries=int(d.country.nunique()), n_bioprojects=int(d.bioproject_acc.nunique()),
    pct_non_endemic=round(100 * (d.endemic == 0).sum() / d.endemic.notna().sum(), 1),
    n_trend=int(len(tm)), year_min=int(d.year.min()), year_max=int(d.year.max()),
    flow=flow.to_dict("records"),
    xdr_countries=d[d.xdr].country.value_counts().head(6).to_dict(),
    xdr_first_year=int(d[d.xdr].year.min()),
    carbapenemase_genes=genes[genes.str.startswith(("blaNDM", "blaKPC", "blaOXA-48", "blaVIM", "blaIMP"))].value_counts().to_dict(),
    carbapenemase_countries=d[d.carbapenemase].country.value_counts(dropna=False).to_dict(),
    carbapenemase_years=d[d.carbapenemase].year.value_counts().sort_index().to_dict(),
    amrfinder_versions=d.amrfinder_version.value_counts().to_dict(),
    refgene_versions=d.refgene_db_version.value_counts().head(8).to_dict(),
))
with open(os.path.join(ROOT, "results", "key_numbers.json"), "w") as f:
    json.dump(key, f, indent=2, default=str)
print(json.dumps({k: v for k, v in key.items() if k != "flow"}, indent=1, default=str))
sig = trends[trends.q_bh < 0.05].sort_values(["region", "marker"])
print(sig[["region", "marker", "or_per_year", "lo", "hi", "q_bh", "n", "events", "n_clusters"]].round(3).to_string(index=False))
print(pd.read_csv(os.path.join(TAB, "S6_sensitivity_direction_agreement.csv")).to_string(index=False))
