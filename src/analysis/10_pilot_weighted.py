"""Period-stratified pilot estimates, post-stratified to the main dataset, and comparison with it.

Inputs:
  pilot/results/pilot_genotypes.csv        AMRFinderPlus genotypes per completed pilot run (08_pilot_analysis.py)
  data/processed/typhi_isolates.csv        main Pathogen Detection Typhi isolates (computed set)
Outputs:
  results/tables/S17_pilot_by_period.csv   pilot prevalence per period with Wilson CIs, and main dataset alongside
  results/tables/S18_pilot_weighted.csv    post-stratified pilot estimate (weights = main dataset period shares)

Design: equal allocation over 2010-2014, 2015-2019, 2020-2026 (09_pilot_stratify.py). Runs before 2010 are
excluded from the estimates (outside the trend window). Achieved n is below quota in the later periods, so the
pilot is reported as a small supplementary check, not as a trend estimate.
"""
import os
import re

import numpy as np
import pandas as pd
from statsmodels.stats.proportion import proportion_confint

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TAB = os.path.join(ROOT, "results", "tables")
PERIODS = [("2010-2014", 2010, 2014), ("2015-2019", 2015, 2019), ("2020-2026", 2020, 2026)]
GENOS = ["MDR", "CipNS", "CipR", "ESBL", "XDR", "AziR", "Carbapenemase"]
from genotype_rules import markers


def period(y):
    for name, lo, hi in PERIODS:
        if lo <= y <= hi:
            return name
    return None


def genotype_from_tokens(toks):
    m = markers(toks)
    return {k: m[k] for k in GENOS}


def _old_genotype_from_tokens(toks):
    def has(pat):
        return any(re.match(pat, t) for t in toks)
    return dict(
        MDR=has(r"^(catA|cmlA|floR)") and has(r"^bla(TEM|SHV|CTX-M|OXA|CMY|DHA)") and has(r"^dfrA") and has(r"^sul"),
        CipNS=has(r"^(gyrA|gyrB|parC|parE)_") or has(r"^qnr"),
        ESBL=has(r"^(blaCTX-M|blaSHV-12|blaOXA-10|blaCMY|blaDHA)"),
        AziR=has(r"^(acrB_R717|mph\(A\)|erm\(B\))"),
        Carbapenemase=has(r"^(blaNDM|blaKPC|blaVIM|blaIMP|blaOXA-48)"),
    )


def wilson(k, n):
    if n == 0:
        return (np.nan, np.nan)
    lo, hi = proportion_confint(k, n, method="wilson")
    return 100 * lo, 100 * hi


# Pilot (completed runs, trend window only)
pil = pd.read_csv(os.path.join(ROOT, "pilot", "results", "pilot_genotypes.csv"))
pil = pil[pil.year.between(2010, 2026)].copy()
pil["period"] = pil.year.map(period)

# Main dataset (computed set, same window and same genotype rules applied to the PD token list)
main = pd.read_csv(os.path.join(ROOT, "data", "processed", "typhi_isolates.csv"),
                   usecols=["typhi_basis", "collection_date", "AMR_genotypes"], low_memory=False)
main = main[main.typhi_basis == "computed"].copy()
main["year"] = pd.to_numeric(main.collection_date.astype(str).str[:4], errors="coerce")
main = main[main.year.between(2010, 2026)].copy()
main["period"] = main.year.map(period)
main["toks"] = main.AMR_genotypes.fillna("").map(
    lambda s: [t.strip().strip('"').split("=")[0] for t in s.split(",") if t.strip()])
gm = pd.DataFrame([genotype_from_tokens(t) for t in main.toks], index=main.index)
main = pd.concat([main, gm], axis=1)

rows = []
for name, _, _ in PERIODS:
    p = pil[pil.period == name]
    m = main[main.period == name]
    for g in GENOS:
        k, n = int(p[g].sum()), len(p)
        lo, hi = wilson(k, n)
        mk, mn = int(m[g].sum()), len(m)
        mlo, mhi = wilson(mk, mn)
        rows.append(dict(period=name, genotype=g,
                         pilot_n=n, pilot_pos=k, pilot_pct=round(100 * k / n, 1) if n else np.nan,
                         pilot_ci=f"{lo:.1f}-{hi:.1f}" if n else "",
                         main_n=mn, main_pos=mk, main_pct=round(100 * mk / mn, 1),
                         main_ci=f"{mlo:.1f}-{mhi:.1f}"))
s17 = pd.DataFrame(rows)
s17.to_csv(os.path.join(TAB, "S17_pilot_by_period.csv"), index=False)

# Post-stratified pilot estimate: weight each period's pilot proportion by the main dataset's period share
share = main.period.value_counts(normalize=True)
rows = []
for g in GENOS:
    est, var = 0.0, 0.0
    for name, _, _ in PERIODS:
        p = pil[pil.period == name]
        n = len(p)
        if n == 0:
            continue
        pr = p[g].mean()
        est += share[name] * pr
        var += (share[name] ** 2) * pr * (1 - pr) / n
    se = np.sqrt(var)
    rows.append(dict(genotype=g, weighted_pct=round(100 * est, 1),
                     wald_lo=round(100 * max(0, est - 1.96 * se), 1),
                     wald_hi=round(100 * min(1, est + 1.96 * se), 1),
                     main_pct_2010_2026=round(100 * main[g].mean(), 1)))
s18 = pd.DataFrame(rows)
s18.to_csv(os.path.join(TAB, "S18_pilot_weighted.csv"), index=False)

print("pilot in-window runs:", len(pil), pil.period.value_counts().reindex([p[0] for p in PERIODS]).to_dict())
print("main shares:", {k: round(v, 3) for k, v in share.items()})
print(s17[["period", "genotype", "pilot_n", "pilot_pct", "pilot_ci", "main_pct", "main_ci"]].to_string(index=False))
print(s18.to_string(index=False))
