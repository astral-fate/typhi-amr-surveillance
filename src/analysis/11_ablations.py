"""Ablation analyses for the revised manuscript.

A. Genotype-definition ablations: each marker re-derived under alternative rules; overall prevalence,
   all-regions trend odds ratio (2010-2026, cluster-robust by BioProject) and, for ciprofloxacin,
   agreement with BV-BRC laboratory phenotypes.
B. Trend-model specification ablations: the all-regions trend for each marker under alternative
   standard errors, adjustment, time window, sample restriction and weighting.
C. Pilot geography check: main-dataset prevalence directly standardised to the pilot's
   region x period composition, to test whether geography explains pilot-main differences.

Inputs : data/processed/typhi_isolates.csv, data/processed/bvbrc_phenotypes_long.csv,
         pilot/results/pilot_genotypes.csv, data/external/ena_typhi_runs.tsv
Outputs: results/tables/T7_definition_ablation.csv, T8_model_ablation.csv, S19_pilot_geo_standardised.csv,
         results/figures/Fig7_forest_trends, Fig8_ablation, Fig9_pilot, Fig0_flow (png + pdf)
"""
import json
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.proportion import proportion_confint

from genotype_rules import QRDR
from regions import NON_ENDEMIC, country_to_region
from style import CAT, INK, INK2, MUTED, GRID, apply_style, savefig

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TAB = os.path.join(ROOT, "results", "tables")
FIG = os.path.join(ROOT, "results", "figures")
apply_style()

d = pd.read_csv(os.path.join(ROOT, "data", "processed", "typhi_isolates.csv"), low_memory=False)
d = d[d.typhi_basis == "computed"].copy()
d["region"] = d.region.fillna("Unknown")
d["raw"] = d.AMR_genotypes.fillna("").map(lambda s: [t.strip().strip('"') for t in s.split(",") if t.strip()])
d["tok"] = d.raw.map(lambda r: [t.split("=")[0] for t in r])
d["tok_full"] = d.raw.map(lambda r: [t.split("=")[0] for t in r if "PARTIAL" not in t and "=HMM" not in t])


def has(t, prefixes):
    return any(x.startswith(prefixes) for x in t)


def comp(t, qrdr_excl=()):
    qrdr = [x for x in t if QRDR.match(x) and not x.startswith(qrdr_excl)]
    qnr = [x for x in t if x.startswith("qnr")]
    return dict(qrdr=qrdr, qnr=qnr,
                chl=has(t, ("catA", "catB", "cmlA", "floR")),
                amp=has(t, ("blaTEM", "blaOXA", "blaSHV", "blaCTX-M", "blaCMY", "blaDHA")),
                tmp=has(t, ("dfrA",)), sul=has(t, ("sul",)),
                esbl=has(t, ("blaCTX-M", "blaCMY", "blaDHA")) or bool({"blaSHV-12", "blaOXA-10"} & set(t)),
                ctxm=has(t, ("blaCTX-M",)),
                azi=has(t, ("acrB_R717", "mph(A)", "erm(B)")), acrb=has(t, ("acrB_R717",)))


def mdr4(c):
    return c["chl"] and c["amp"] and c["tmp"] and c["sul"]


def cipr(c, k=3):
    return len(c["qrdr"]) >= k or (bool(c["qnr"]) and len(c["qrdr"]) >= 1)


# (marker, variant label, is_primary, token column, function of component dict)
VARIANTS = [
    ("MDR", "Primary: chloramphenicol + ampicillin + dfrA + sul", True, "tok", mdr4),
    ("MDR", "Trimethoprim OR sulphonamide determinant", False, "tok",
     lambda c: c["chl"] and c["amp"] and (c["tmp"] or c["sul"])),
    ("MDR", ">=3 of the 4 determinant classes", False, "tok",
     lambda c: sum([c["chl"], c["amp"], c["tmp"], c["sul"]]) >= 3),
    ("MDR", "Complete hits only (partial/HMM removed)", False, "tok_full", mdr4),
    ("CipNS", "Primary: >=1 QRDR mutation or qnr", True, "tok", lambda c: len(c["qrdr"]) + bool(c["qnr"]) >= 1),
    ("CipNS", "gyrB S464 excluded", False, "tok_gyrB", lambda c: len(c["qrdr"]) + bool(c["qnr"]) >= 1),
    ("CipNS", "QRDR mutations only (qnr ignored)", False, "tok", lambda c: len(c["qrdr"]) >= 1),
    ("CipNS", "Complete hits only (partial/HMM removed)", False, "tok_full",
     lambda c: len(c["qrdr"]) + bool(c["qnr"]) >= 1),
    ("CipR", "Primary: >=3 QRDR, or qnr + >=1 QRDR", True, "tok", lambda c: cipr(c, 3)),
    ("CipR", ">=2 QRDR, or qnr + >=1 QRDR", False, "tok", lambda c: cipr(c, 2)),
    ("CipR", ">=3 QRDR only (qnr ignored)", False, "tok", lambda c: len(c["qrdr"]) >= 3),
    ("CipR", "gyrB S464 excluded", False, "tok_gyrB", lambda c: cipr(c, 3)),
    ("ESBL", "Primary: CTX-M, SHV-12, OXA-10, CMY, DHA", True, "tok", lambda c: c["esbl"]),
    ("ESBL", "blaCTX-M only", False, "tok", lambda c: c["ctxm"]),
    ("ESBL", "Complete hits only (partial/HMM removed)", False, "tok_full", lambda c: c["esbl"]),
    ("XDR", "Primary: MDR + CipR + ESBL", True, "tok", lambda c: mdr4(c) and cipr(c, 3) and c["esbl"]),
    ("XDR", "CipR at >=2 QRDR", False, "tok", lambda c: mdr4(c) and cipr(c, 2) and c["esbl"]),
    ("XDR", "ESBL restricted to blaCTX-M", False, "tok", lambda c: mdr4(c) and cipr(c, 3) and c["ctxm"]),
    ("AziR", "Primary: acrB R717, mph(A), erm(B)", True, "tok", lambda c: c["azi"]),
    ("AziR", "acrB R717 only", False, "tok", lambda c: c["acrb"]),
]


def components(col):
    if col == "tok_gyrB":
        return d.tok.map(lambda t: comp(t, qrdr_excl=("gyrB_S464",)))
    return d[col].map(comp)


COMP = {c: components(c) for c in ["tok", "tok_full", "tok_gyrB"]}

TREND = (2010, 2026)
in_trend = d.year.between(*TREND) & (d.region != "Unknown")


def fit(y, s, cov="cluster", extra=None, weights=None):
    """Binomial GLM of y on centred year; returns OR per year with 95% CI."""
    X = pd.DataFrame({"year_c": s.year - TREND[0]}, index=s.index)
    if extra is not None:
        e = extra.loc[s.index]
        e = e.loc[:, e.std() > 0]
        X = pd.concat([X, e], axis=1)
    X = sm.add_constant(X.astype(float))
    y = y.loc[s.index].astype(int)
    if y.sum() < 10 or (len(y) - y.sum()) < 10:
        return dict(or_per_year=np.nan, lo=np.nan, hi=np.nan, p=np.nan, n=len(y), events=int(y.sum()))
    groups = pd.factorize(s.bioproject_acc.fillna("NA"))[0]
    kw = dict(var_weights=weights.loc[s.index].values) if weights is not None else {}
    m = sm.GLM(y, X, family=sm.families.Binomial(), **kw)
    try:
        r = m.fit(cov_type="cluster", cov_kwds={"groups": groups}) if cov == "cluster" else m.fit()
    except np.linalg.LinAlgError:
        # quasi-separation (e.g. a rare marker absent from most regions): report as not estimable
        return dict(or_per_year=np.nan, lo=np.nan, hi=np.nan, p=np.nan, n=len(y), events=int(y.sum()))
    b, se = r.params["year_c"], r.bse["year_c"]
    return dict(or_per_year=np.exp(b), lo=np.exp(b - 1.96 * se), hi=np.exp(b + 1.96 * se),
                p=r.pvalues["year_c"], n=len(y), events=int(y.sum()))


# ---------- A. definition ablation ----------
ph = pd.read_csv(os.path.join(ROOT, "data", "processed", "bvbrc_phenotypes_long.csv"))
lab = ph[(ph.evidence == "Laboratory Method") & (ph.antibiotic == "ciprofloxacin")]
lab = lab.merge(d[["biosample_acc"]].reset_index(), left_on="biosample", right_on="biosample_acc")
lab["R"] = (lab.resistant_phenotype == "Resistant").astype(int)

rowsA = []
for marker, label, primary, col, f in VARIANTS:
    y = COMP[col].map(f).astype(bool)
    k, n = int(y.sum()), len(y)
    lo, hi = proportion_confint(k, n, method="wilson")
    tr = fit(y, d[in_trend])
    row = dict(marker=marker, variant=label, primary=primary, k=k, n=n, pct=100 * k / n,
               pct_lo=100 * lo, pct_hi=100 * hi, **{f"trend_{a}": b for a, b in tr.items()})
    if marker == "CipNS":
        g = y.loc[lab["index"]].astype(int).values
        R = lab.R.values
        tp, fp = int(((g == 1) & (R == 1)).sum()), int(((g == 1) & (R == 0)).sum())
        fn, tn = int(((g == 0) & (R == 1)).sum()), int(((g == 0) & (R == 0)).sum())
        row.update(cip_lab_n=len(g), cip_sens=100 * tp / (tp + fn), cip_spec=100 * tn / (tn + fp))
    rowsA.append(row)
A = pd.DataFrame(rowsA)
A.round(4).to_csv(os.path.join(TAB, "T7_definition_ablation.csv"), index=False)
print(A[["marker", "variant", "pct", "trend_or_per_year", "trend_lo", "trend_hi"] +
        [c for c in A.columns if c.startswith("cip_")]].round(2).to_string(index=False))

# ---------- B. model-specification ablation ----------
MK = [("mdr", "MDR"), ("cip_ns", "CipNS"), ("cip_r", "CipR"), ("esbl", "ESBL"), ("xdr", "XDR"),
      ("azi_r", "AziR"), ("carbapenemase", "Carbapenemase")]
tm = d[in_trend].copy()
reg_fe = pd.get_dummies(d.region.where(in_trend), prefix="r", drop_first=True, dtype=float)
bp_n = tm.groupby("bioproject_acc", dropna=False).bioproject_acc.transform("size").fillna(1)
w_bp = (1.0 / bp_n) * len(tm) / (1.0 / bp_n).sum()
SPECS = [
    ("Primary (cluster-robust SE by BioProject)", tm, dict()),
    ("Model-based SE (no clustering)", tm, dict(cov="naive")),
    ("Adjusted for region (fixed effects)", tm, dict(extra=reg_fe)),
    ("Excluding partial year 2026", tm[tm.year <= 2025], dict()),
    ("Excluding USA and United Kingdom", tm[~tm.country.isin(["USA", "United Kingdom"])], dict()),
    ("Endemic-setting countries only", tm[~tm.country.isin(NON_ENDEMIC)], dict()),
    ("BioProjects weighted equally", tm, dict(weights=w_bp)),
]
rowsB = []
for spec, s, kw in SPECS:
    for col, lab_ in MK:
        r = fit(d[col].astype(bool), s, **kw)
        rowsB.append(dict(specification=spec, marker=lab_, **r))
B = pd.DataFrame(rowsB)
B.round(4).to_csv(os.path.join(TAB, "T8_model_ablation.csv"), index=False)
piv = B.assign(cell=B.apply(lambda x: f"{x.or_per_year:.2f} ({x.lo:.2f}-{x.hi:.2f})", axis=1)) \
    .pivot(index="specification", columns="marker", values="cell")
print(piv.to_string())

# ---------- C. pilot geography-standardised comparison ----------
EXTRA = {"Oman": "North Africa & Middle East", "Iraq": "North Africa & Middle East", "Laos": "Southeast Asia",
         "Indonesia": "Southeast Asia", "Viet Nam": "Southeast Asia", "Vietnam": "Southeast Asia",
         "Democratic Republic of the Congo": "Sub-Saharan Africa", "DR Congo": "Sub-Saharan Africa",
         "Thailand": "Southeast Asia", "Mozambique": "Sub-Saharan Africa", "Ethiopia": "Sub-Saharan Africa",
         "Cameroon": "Sub-Saharan Africa", "Mali": "Sub-Saharan Africa", "Madagascar": "Sub-Saharan Africa",
         "Egypt": "North Africa & Middle East", "Morocco": "North Africa & Middle East",
         "Saudi Arabia": "North Africa & Middle East", "Kuwait": "North Africa & Middle East",
         "Bolivia": "Latin America & Caribbean", "Guatemala": "Latin America & Caribbean",
         "Cote d'Ivoire": "Sub-Saharan Africa", "Sudan": "Sub-Saharan Africa", "Spain": "Europe",
         "Sweden": "Europe", "Norway": "Europe", "Austria": "Europe", "Hong Kong": "East Asia",
         "Vanuatu": "Oceania", "Tonga": "Oceania", "Solomon Islands": "Oceania"}
c2r = {**country_to_region, **EXTRA}
PER = [("2010-2014", 2010, 2014), ("2015-2019", 2015, 2019), ("2020-2026", 2020, 2026)]


def period(y):
    for n_, lo_, hi_ in PER:
        if lo_ <= y <= hi_:
            return n_
    return None


pil = pd.read_csv(os.path.join(ROOT, "pilot", "results", "pilot_genotypes.csv"))
pil = pil[pil.year.between(*TREND)].copy()
pil["country_n"] = pil.country.astype(str).str.split(":").str[0].str.strip()
pil["region"] = pil.country_n.map(c2r)
pil["period"] = pil.year.map(period)
unm = pil[pil.region.isna()].country_n.value_counts()
pil_m = pil[pil.region.notna()].copy()
md = d[in_trend].copy()
md["period"] = md.year.map(period)
G7 = ["MDR", "CipNS", "CipR", "ESBL", "XDR", "AziR", "Carbapenemase"]
COLMAP = dict(MDR="mdr", CipNS="cip_ns", CipR="cip_r", ESBL="esbl", XDR="xdr", AziR="azi_r",
              Carbapenemase="carbapenemase")
cell = md.groupby(["region", "period"])[[COLMAP[g] for g in G7]].mean()
cell_n = md.groupby(["region", "period"]).size()
pil_m = pil_m.join(cell, on=["region", "period"])
pil_m = pil_m[pil_m["mdr"].notna()]
rowsC = []
for g in G7:
    k, n = int(pil_m[g].sum()), len(pil_m)
    lo, hi = proportion_confint(k, n, method="wilson")
    rowsC.append(dict(genotype=g, pilot_n=n, pilot_pct=100 * k / n, pilot_lo=100 * lo, pilot_hi=100 * hi,
                      main_crude_pct=100 * md[COLMAP[g]].mean(),
                      main_std_to_pilot_mix_pct=100 * pil_m[COLMAP[g]].mean()))
C = pd.DataFrame(rowsC)
C.round(2).to_csv(os.path.join(TAB, "S19_pilot_geo_standardised.csv"), index=False)
print("pilot runs unmapped to region:", unm.to_dict())
print("pilot runs used for standardisation:", len(pil_m), "of", len(pil))
print(pil_m.region.value_counts().to_dict())
print(C.round(1).to_string(index=False))
json.dump(dict(pilot_in_window=int(len(pil)), pilot_std_n=int(len(pil_m)),
               pilot_region_mix=pil_m.region.value_counts().to_dict(),
               pilot_period_mix=pil.period.value_counts().to_dict(),
               main_region_mix_trend=md.region.value_counts(normalize=True).round(3).to_dict()),
          open(os.path.join(ROOT, "results", "key_pilot.json"), "w"), indent=1)

# ---------- Figures ----------
# Fig 7: forest plot of trend ORs (primary T3)
T3 = pd.read_csv(os.path.join(TAB, "T3_trend_models.csv"))
T3 = T3[T3.p.notna()]
ROWS = []
for mk in ["ESBL", "XDR", "CipR", "Carbapenemase", "CipNS", "MDR", "AziR"]:
    s = T3[(T3.marker == mk) & ((T3.region == "All regions") | (T3.q_bh < 0.05))].copy()
    s["o"] = (s.region != "All regions").astype(int)
    for _, x in s.sort_values(["o", "region"]).iterrows():
        ROWS.append(x)
F = pd.DataFrame(ROWS).reset_index(drop=True)
fig, ax = plt.subplots(figsize=(7.2, 0.24 * len(F) + 1.2))
yv = np.arange(len(F))[::-1]
mcol = dict(zip(["MDR", "CipNS", "CipR", "ESBL", "XDR", "AziR", "Carbapenemase"], CAT))
for yi, (_, x) in zip(yv, F.iterrows()):
    allr = x.region == "All regions"
    c = mcol[x.marker]
    ax.plot([x.lo, x.hi], [yi, yi], color=c, lw=1.6 if allr else 1.1)
    sig = x.q_bh < 0.05
    ax.plot(x.or_per_year, yi, marker="D" if allr else "o", ms=6 if allr else 4.5,
            mfc=c if sig else "white", mec=c, mew=1.3)
    ex = " †" if x.exploratory_lt20_clusters else ""
    ax.text(-0.02, yi, f"{x.marker} · {x.region}{ex}", transform=ax.get_yaxis_transform(), ha="right",
            va="center", fontsize=7.6, fontweight="bold" if allr else "normal", color=INK)
    ax.text(1.02, yi, f"{x.or_per_year:.2f} ({x.lo:.2f}–{x.hi:.2f})", transform=ax.get_yaxis_transform(),
            ha="left", va="center", fontsize=7.2, color=INK2)
ax.axvline(1, color=MUTED, lw=0.9, ls="--")
ax.set_xscale("log")
ax.set_xlim(0.4, 25)
ax.set_xticks([0.5, 1, 2, 5, 10, 20])
ax.set_xticklabels(["0.5", "1", "2", "5", "10", "20"])
ax.set_yticks([])
ax.set_ylim(-0.8, len(F) - 0.2)
ax.set_xlabel("Odds ratio per year (log scale), 95% CI")
ax.grid(axis="y", visible=False)
ax.text(0.0, -0.09 - 1.2 / (0.24 * len(F) + 1.2) * 0.2, "◆ all regions   ● region (q<0.05; filled = significant)   † <20 BioProject clusters",
        transform=ax.transAxes, fontsize=7, color=MUTED, va="top")
savefig(fig, FIG, "Fig7_forest_trends")

# Fig 8: model-specification ablation
specs = [s[0] for s in SPECS]
mk_show = ["MDR", "CipNS", "CipR", "ESBL", "XDR", "AziR", "Carbapenemase"]
fig, axes = plt.subplots(1, len(mk_show), figsize=(14, 3.9), sharey=True)
scol = ["#0b0b0b"] + CAT[:6]
for ax, mk in zip(axes, mk_show):
    s = B[B.marker == mk].set_index("specification").loc[specs]
    for i, (sp, x) in enumerate(s.iterrows()):
        yi = len(specs) - 1 - i
        ax.plot([x.lo, x.hi], [yi, yi], color=scol[i], lw=1.4)
        ax.plot(x.or_per_year, yi, "o" if i else "D", color=scol[i], ms=5 if i else 6)
    ax.axvline(1, color=MUTED, lw=0.8, ls="--")
    prim = s.iloc[0].or_per_year
    ax.axvline(prim, color=GRID, lw=3, zorder=0)
    ax.set_xscale("log")
    ax.set_title(mk, fontsize=10)
    ax.grid(axis="y", visible=False)
    lo_, hi_ = np.nanmin(s.lo), np.nanmax(s.hi)
    ax.set_xlim(min(lo_, 0.9) * 0.92, max(hi_, 1.1) * 1.08)
    xl = ax.get_xlim()
    cand = [0.5, 0.7, 0.8, 0.9, 1, 1.1, 1.25, 1.5, 2, 3, 5, 10, 20, 40]
    tk = [c for c in cand if xl[0] <= c <= xl[1]]
    if len(tk) > 4:
        tk = [c for c in tk if c in (0.5, 0.8, 1, 1.25, 1.5, 2, 5, 10, 20, 40)]
    ax.set_xticks(tk)
    ax.set_xticklabels([f"{c:g}" for c in tk], fontsize=8)
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
axes[0].set_yticks(range(len(specs))[::-1], specs, fontsize=8)
fig.supxlabel("All-regions odds ratio per year (log scale), 95% CI", fontsize=9.5)
savefig(fig, FIG, "Fig8_ablation")

# Fig 9: pilot vs main by period, with geography-standardised overall estimates
S17 = pd.read_csv(os.path.join(TAB, "S17_pilot_by_period.csv"))
gshow = ["MDR", "CipNS", "CipR", "ESBL", "AziR"]
fig, axes = plt.subplots(1, 2, figsize=(12, 4.3), gridspec_kw=dict(width_ratios=[1.6, 1]))
ax = axes[0]
xbase = np.arange(len(gshow))
for j, (pname, _, _) in enumerate(PER):
    s = S17[S17.period == pname].set_index("genotype").loc[gshow]
    lohi = s.pilot_ci.str.split("-", expand=True).astype(float)
    off = (j - 1) * 0.26
    ax.errorbar(xbase + off - 0.05, s.pilot_pct, yerr=[s.pilot_pct - lohi[0], lohi[1] - s.pilot_pct],
                fmt="o", color=CAT[j], ms=5, capsize=2, lw=1.2, label=f"Pilot {pname} (n={int(s.pilot_n.iloc[0])})")
    ax.plot(xbase + off + 0.05, s.main_pct, "_", color=CAT[j], ms=11, mew=2.2)
ax.plot([], [], "_", color=INK, ms=11, mew=2.2, label="Main dataset, same period")
ax.set_xticks(xbase, gshow)
ax.set_ylabel("Prevalence (%)")
ax.set_title("a  Pilot (ENA-only) vs main dataset, by period", loc="left")
ax.legend(frameon=False, fontsize=8)
ax.grid(axis="x", visible=False)
ax = axes[1]
Cs = C.set_index("genotype").loc[gshow]
yy = np.arange(len(gshow))[::-1]
ax.errorbar(Cs.pilot_pct, yy, xerr=[Cs.pilot_pct - Cs.pilot_lo, Cs.pilot_hi - Cs.pilot_pct], fmt="o",
            color=CAT[1], capsize=2, label=f"Pilot, crude (n={int(Cs.pilot_n.iloc[0])})")
ax.plot(Cs.main_crude_pct, yy, "s", color=MUTED, mfc="white", ms=6, label="Main, crude (2010–2026)")
ax.plot(Cs.main_std_to_pilot_mix_pct, yy, "D", color=CAT[0], ms=6, label="Main, standardised to pilot\nregion × period mix")
ax.set_yticks(yy, gshow)
ax.set_xlabel("Prevalence (%)")
ax.set_title("b  Effect of geographic standardisation", loc="left")
ax.legend(frameon=False, fontsize=7.6, loc="lower right")
ax.grid(axis="y", visible=False)
savefig(fig, FIG, "Fig9_pilot")

# Fig 0: study flow diagram
key = json.load(open(os.path.join(ROOT, "results", "key_numbers.json")))
flow = {x["step"]: x["n"] for x in key["flow"]}
kp = json.load(open(os.path.join(ROOT, "results", "key_pilot.json")))
fig, ax = plt.subplots(figsize=(11, 6.4))
ax.set_xlim(0, 110)
ax.set_ylim(0, 64)
ax.axis("off")


def box(x, y, w, h, text, fc="#f4f8fd", ec=CAT[0], bold=False):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2", fc=fc, ec=ec, lw=1.1))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=8.2, color=INK,
            fontweight="bold" if bold else "normal", linespacing=1.35)


def arrow(x0, y0, x1, y1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", color=INK2, lw=1))


box(2, 54, 32, 8, f"NCBI Pathogen Detection\nrelease PDG000000002.4271\n{flow['Salmonella isolates in Pathogen Detection release']:,} Salmonella isolates", bold=True)
box(2, 41, 32, 8, f"Computed serovar Typhi,\nAMRFinderPlus applied\nn = {flow['Computed serotype = Typhi (primary set)']:,}")
box(38, 41, 22, 8, f"Submitter-labelled Typhi,\nincomplete computed serovar\nn = 168 (sensitivity only)", fc="#faf9f6", ec=MUTED)
box(2, 28, 32, 8, f"Primary set (one per BioSample)\nn = {key['n_total']:,}; {key['n_countries']} countries;\n{key['n_bioprojects']} BioProjects", bold=True)
box(2, 15, 32, 8, f"Trend set: 2010–2026, known region\nn = {key['n_trend']:,}")
box(2, 2, 32, 8, "Prevalence, logistic trend models,\ndefinition & model ablations")
box(40, 15, 30, 8, "BV-BRC genome AMR records\n(taxon 90370); 5,062 genomes\nwith R/S phenotype", ec=CAT[2], fc="#f1faf5")
box(40, 2, 30, 8, "Linked by BioSample: 1,113\nLaboratory AST: 166 genomes\n→ genotype–phenotype concordance", ec=CAT[2], fc="#f1faf5")
box(76, 41, 32, 8, "33 in-house BV-BRC annotations\nmatched to Pathogen Detection\n→ BV-BRC vs AMRFinderPlus", ec=CAT[4], fc="#fdf3f7")
box(76, 28, 32, 8, "Global Typhoid Genomics\nConsortium (13,003 genomes)\n→ overlap by BioSample", ec=MUTED, fc="#faf9f6")
box(76, 15, 32, 8, "ENA-only Typhi runs with year\nand country: 3,425 candidates\n(stratified by period)", ec=CAT[1], fc="#fdf5f0")
box(76, 2, 32, 8, f"Pilot: SPAdes + AMRFinderPlus\n{kp['pilot_in_window']} runs in 2010–2026\n→ external check", ec=CAT[1], fc="#fdf5f0")
arrow(18, 54, 18, 49.6)
arrow(34, 45, 37.5, 45)
arrow(18, 41, 18, 36.6)
arrow(18, 28, 18, 23.6)
arrow(18, 15, 18, 10.6)
arrow(55, 15, 55, 10.6)
arrow(34, 32, 75.5, 32)
arrow(34, 31, 39.5, 8)
arrow(34, 33, 75.5, 45)
arrow(92, 15, 92, 10.6)
savefig(fig, FIG, "Fig0_flow")
print("figures written")

# ---------- D. pilot assembly-QC ablation ----------
summ = pd.read_csv(os.path.join(ROOT, "pilot", "summary.tsv"), sep="\t")
pq = pil.merge(summ[["run", "contigs"]], on="run", how="left")
rowsD = []
for lab_, s in [("All in-window runs", pq), ("<=500 contigs", pq[pq.contigs <= 500]),
                ("<=200 contigs", pq[pq.contigs <= 200])]:
    for g in G7:
        k, n = int(s[g].sum()), len(s)
        lo, hi = proportion_confint(k, n, method="wilson")
        rowsD.append(dict(subset=lab_, genotype=g, n=n, k=k, pct=100 * k / n, lo=100 * lo, hi=100 * hi))
D = pd.DataFrame(rowsD)
D.round(2).to_csv(os.path.join(TAB, "S20_pilot_assembly_qc.csv"), index=False)
print(D.pivot(index="genotype", columns="subset", values="pct").round(1).to_string())
print(D.groupby("subset").n.first().to_dict(), "median contigs:", pq.contigs.median())
