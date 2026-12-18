"""Build a period-stratified pilot list (replaces the simple random list for the trend window).

Pool: ENA-only Typhi WGS runs with a collection year and a country (3,425 runs; see
      data/external/ena_typhi_runs_not_in_PD.tsv). Same pool as the original random list.
Design: equal allocation across three periods within the trend window 2010-2026:
      2010-2014, 2015-2019, 2020-2026 (QUOTA runs each). Runs before 2010 are excluded.
      Runs already completed in the pilot and inside the window are kept first, so no work is redone.
Output: pilot/pilot_runs_stratified.txt  (the original pilot/pilot_runs.txt is left untouched)
        pilot/results/pilot_stratified_design.csv  (quota, pool size, selected, already done)

Weights for any overall estimate: post-stratify to the main dataset's period shares
(computed in the analysis script), not to the pilot's own period counts.
"""
import glob
import json
import os
import random

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PILOT = os.path.join(ROOT, "pilot")
QUOTA = 100
SEED = 2
PERIODS = [("2010-2014", 2010, 2014), ("2015-2019", 2015, 2019), ("2020-2026", 2020, 2026)]

pool = pd.read_csv(os.path.join(ROOT, "data", "external", "ena_typhi_runs_not_in_PD.tsv"), sep="\t")
pool = pool.dropna(subset=["collection_date", "country"])
pool["year"] = pd.to_numeric(pool.collection_date.astype(str).str[:4], errors="coerce")
pool = pool[pool.year.between(2010, 2026)].drop_duplicates("run_accession")

done = set()
for p in glob.glob(os.path.join(PILOT, "state", "*.json")):
    st = json.load(open(p, encoding="utf-8"))
    if st["steps"].get("upload", {}).get("status") == "done":
        done.add(st["run"])

rng = random.Random(SEED)
chosen, design = [], []
for name, lo, hi in PERIODS:
    cand = pool[pool.year.between(lo, hi)]
    ids_done = [r for r in cand.run_accession if r in done]
    rest = sorted(set(cand.run_accession) - set(ids_done))
    rng.shuffle(rest)
    pick = (ids_done + rest)[:QUOTA]
    chosen += pick
    design.append(dict(period=name, pool=len(cand), quota=QUOTA, selected=len(pick),
                       already_done=len(ids_done), to_run=len(pick) - len(ids_done)))

with open(os.path.join(PILOT, "pilot_runs_stratified.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(chosen) + "\n")
os.makedirs(os.path.join(PILOT, "results"), exist_ok=True)
pd.DataFrame(design).to_csv(os.path.join(PILOT, "results", "pilot_stratified_design.csv"), index=False)
print(pd.DataFrame(design).to_string(index=False))
print("total selected:", len(chosen), " already done:", sum(d["already_done"] for d in design),
      " still to run:", sum(d["to_run"] for d in design))
