"""Genotype summary for the ENA pilot runs (AMRFinderPlus run locally, see 06_pilot_pipeline.py).

Inputs:
  pilot/work/<run>_amrfinder.tsv        AMRFinderPlus calls per run (kept locally)
  pilot/state/<run>.json                pipeline state; only runs with upload == done are used
  pilot/pilot_runs.txt                  the 300 selected runs
  data/external/ena_typhi_runs.tsv      ENA metadata: collection_date, country
Outputs:
  pilot/results/pilot_genotypes.csv     one row per completed run
  pilot/results/pilot_summary.csv       prevalence with Wilson 95% CIs

Genotype rules are imported from genotype_rules.py (identical to scripts/02_process_pd.py). Legacy summary:
  MDR            : catA/cmlA/floR + bla(TEM/SHV/CTX-M/OXA/CMY/DHA) + dfrA + sul
  CipNS          : >=1 gyrA/gyrB/parC/parE QRDR mutation or qnr
  ESBL           : blaCTX-M, blaSHV-12, blaOXA-10, AmpC (CMY/DHA)
  AziR           : acrB R717L/Q, mph(A), erm(B)
  carbapenemase  : blaNDM/KPC/VIM/IMP/OXA-48-like
Input rows are the AMRFinderPlus Element symbol, so point mutations look like gyrA_S83F.
"""
import csv
import glob
import json
import os
import re

import pandas as pd
from statsmodels.stats.proportion import proportion_confint

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PILOT = os.path.join(ROOT, "pilot")
OUT = os.path.join(PILOT, "results")
os.makedirs(OUT, exist_ok=True)

meta = pd.read_csv(os.path.join(ROOT, "data", "external", "ena_typhi_runs.tsv"), sep="\t")
meta = meta.set_index("run_accession")


def year_of(d):
    m = re.match(r"(\d{4})", str(d))
    return int(m.group(1)) if m else None


def genes(run):
    path = os.path.join(PILOT, "work", f"{run}_amrfinder.tsv")
    with open(path, encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    return [r["Element symbol"] for r in rows if r["Type"] == "AMR"]


def has(syms, pat):
    return any(re.match(pat, s) for s in syms)


from genotype_rules import markers


def genotype(syms):
    m = markers(syms)
    return {k: m[k] for k in ["MDR", "CipNS", "CipR", "ESBL", "XDR", "AziR", "Carbapenemase"]}


def _old_genotype(syms):
    g = {}
    g["MDR"] = (has(syms, r"^(catA|cmlA|floR)") and has(syms, r"^bla(TEM|SHV|CTX-M|OXA|CMY|DHA)")
                and has(syms, r"^dfrA") and has(syms, r"^sul"))
    g["CipNS"] = has(syms, r"^(gyrA|gyrB|parC|parE)_") or has(syms, r"^qnr")
    g["ESBL"] = has(syms, r"^(blaCTX-M|blaSHV-12|blaOXA-10|blaCMY|blaDHA)")
    g["AziR"] = has(syms, r"^(acrB_R717|mph\(A\)|erm\(B\))")
    g["Carbapenemase"] = has(syms, r"^(blaNDM|blaKPC|blaVIM|blaIMP|blaOXA-48)")
    return g


rows = []
for p in sorted(glob.glob(os.path.join(PILOT, "state", "*.json"))):
    st = json.load(open(p, encoding="utf-8"))
    if st["steps"].get("upload", {}).get("status") != "done":
        continue
    run = st["run"]
    syms = genes(run)
    m = meta.loc[run] if run in meta.index else None
    year = year_of(m["collection_date"]) if m is not None else None
    rows.append(dict(run=run, year=year, country=(m["country"] if m is not None else None),
                     n_acquired=len(syms), **genotype(syms),
                     genes=";".join(sorted(set(syms)))))

df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, "pilot_genotypes.csv"), index=False)

out = []
n = len(df)
for col in ["MDR", "CipNS", "CipR", "ESBL", "XDR", "AziR", "Carbapenemase"]:
    k = int(df[col].sum())
    lo, hi = proportion_confint(k, n, method="wilson")
    out.append(dict(genotype=col, n_runs=n, positive=k, pct=round(100 * k / n, 1),
                    ci_lo=round(100 * lo, 1), ci_hi=round(100 * hi, 1)))
summary = pd.DataFrame(out)
summary.to_csv(os.path.join(OUT, "pilot_summary.csv"), index=False)

print(f"completed runs: {n}  (with year: {df.year.notna().sum()}, with country: {df.country.notna().sum()})")
print(summary.to_string(index=False))
print()
print(df.groupby(df.year.fillna(0).astype(int).map(lambda y: "unknown" if y == 0 else
                 ("2010-2019" if 2010 <= y <= 2019 else "2020+" if y >= 2020 else "<2010")))
      [["MDR", "CipNS", "ESBL", "AziR", "Carbapenemase"]].agg(["sum", "count"]).to_string())
