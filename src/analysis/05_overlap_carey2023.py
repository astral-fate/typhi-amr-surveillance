"""Overlap between our primary Typhi set and the Global Typhoid Genomics Consortium
genome set (Carey et al. 2023, eLife; Zenodo 10.5281/zenodo.7487862, TGC_data.csv).

Matching key: BioSample ('Sample Accession' in TGC_data.csv).
Output: results/tables/S14_overlap_carey2023.csv, results/key_overlap.json
"""
import json
import os

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TGC = os.path.join(ROOT, "data", "external", "carey2023", "TGC_data.csv")
ISO = os.path.join(ROOT, "data", "processed", "typhi_isolates.csv")
OUT = os.path.join(ROOT, "results", "tables", "S14_overlap_carey2023.csv")

t = pd.read_csv(TGC, low_memory=False)
carey_bs = set(t["Sample Accession"].dropna().astype(str).str.strip())
d = pd.read_csv(ISO, low_memory=False)
d = d[d.typhi_basis == "computed"].copy()
d["in_carey"] = d.biosample_acc.isin(carey_bs)

rows = []
for lab, lo, hi in [("<=2009", 1900, 2009), ("2010-2020", 2010, 2020), ("2021-2026", 2021, 2026)]:
    s = d[d.year.between(lo, hi)]
    rows.append(dict(period=lab, n=len(s), in_carey=int(s.in_carey.sum()),
                     pct_in_carey=round(100 * s.in_carey.mean(), 1), new=int((~s.in_carey).sum())))
rows.append(dict(period="no year", n=int(d.year.isna().sum()),
                 in_carey=int(d[d.year.isna()].in_carey.sum()), pct_in_carey=None,
                 new=int((d.year.isna() & ~d.in_carey).sum())))
rows.append(dict(period="all", n=len(d), in_carey=int(d.in_carey.sum()),
                 pct_in_carey=round(100 * d.in_carey.mean(), 1), new=int((~d.in_carey).sum())))
tab = pd.DataFrame(rows)
tab.to_csv(OUT, index=False)
print(tab.to_string(index=False))

new = d[(d.year >= 2021) & ~d.in_carey]
key = dict(
    carey_genomes=int(len(t)), carey_max_year_numeric=int(pd.to_numeric(t.Year, errors="coerce").max()),
    carey_genomes_2021_plus=int((pd.to_numeric(t.Year, errors="coerce") >= 2021).sum()),
    primary_n=int(len(d)), primary_in_carey=int(d.in_carey.sum()),
    new_2021_2026=int(len(new)),
    new_2021_2026_by_region=new.region.value_counts().to_dict(),
    new_2021_2026_mdr=int(new.mdr.sum()), new_2021_2026_xdr=int(new.xdr.sum()),
    new_2021_2026_esbl=int(new.esbl.sum()), new_2021_2026_ndm=int(new.carbapenemase.sum()),
)
with open(os.path.join(ROOT, "results", "key_overlap.json"), "w") as f:
    json.dump(key, f, indent=2, default=str)
print(json.dumps(key, indent=1, default=str))
