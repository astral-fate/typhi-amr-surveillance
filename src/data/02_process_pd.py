"""Extract all serovar Typhi isolates from the NCBI Pathogen Detection Salmonella AMR
metadata and derive per-isolate resistance markers from AMRFinderPlus genotypes.

Input : data/raw/PDG000000002.*.amr.metadata.tsv
Output: data/processed/typhi_isolates.csv, results/tables/S1_filtering_flow.csv
"""
import glob
import os
import re

import numpy as np
import pandas as pd

from regions import country_to_region

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = sorted(glob.glob(os.path.join(ROOT, "data", "raw", "PDG*.amr.metadata.tsv")))[-1]
OUT = os.path.join(ROOT, "data", "processed", "typhi_isolates.csv")
FLOW = os.path.join(ROOT, "results", "tables", "S1_filtering_flow.csv")

COLS = ["target_acc", "biosample_acc", "bioproject_acc", "asm_acc", "Run", "collection_date",
        "geo_loc_name", "isolation_source", "epi_type", "host", "serovar", "computed_types",
        "AMR_genotypes", "AMR_genotypes_core", "asm_stats_length_bp", "asm_stats_n_contig",
        "asm_stats_contig_n50", "amrfinder_version", "refgene_db_version", "amrfinder_applied",
        "target_creation_date", "Platform"]

flow = []
chunks = []
n_total = 0
for chunk in pd.read_csv(RAW, sep="\t", usecols=COLS + ["scientific_name"], dtype=str, chunksize=200_000,
                         na_values=["NULL"], keep_default_na=False):
    n_total += len(chunk)
    computed = chunk["computed_types"].str.contains(r"serotype=Typhi(?:\"|,|$)", na=False, regex=True)
    # Submitter-labelled Typhi whose in silico serotype is missing or incomplete (e.g. O antigen
    # undetected: "I -:d:-", "- 9:d:1,2"); retained for sensitivity analysis only.
    label = (chunk["serovar"].fillna("") + " " + chunk["scientific_name"].fillna("")).str.lower()
    submitter = label.str.contains(r"\btyphi\b") & ~label.str.contains("paratyphi|typhimurium")
    incomplete = chunk["computed_types"].isna() | chunk["computed_types"].str.contains(r"serotype=(?:I )?-", na=False)
    sel = chunk[computed | (submitter & incomplete)].copy()
    sel["typhi_basis"] = np.where(computed[computed | (submitter & incomplete)], "computed", "submitter_only")
    chunks.append(sel)
df = pd.concat(chunks, ignore_index=True)
flow.append(("Salmonella isolates in Pathogen Detection release", n_total))
flow.append(("Submitter-labelled Typhi with missing/incomplete computed serotype (sensitivity set)",
             int((df.typhi_basis == "submitter_only").sum())))
flow.append(("Computed serotype = Typhi (primary set; NCBI computed_types)", int((df.typhi_basis == "computed").sum())))

df = df[df["amrfinder_applied"] == "1"]
flow.append(("AMRFinderPlus applied (primary set)", int((df.typhi_basis == "computed").sum())))
df = df.sort_values("typhi_basis").drop_duplicates("biosample_acc")
flow.append(("Unique BioSample (primary set)", int((df.typhi_basis == "computed").sum())))

# ---- metadata harmonisation -------------------------------------------------
yr = df["collection_date"].str.extract(r"^(\d{4})")[0].astype(float)
df["year"] = yr.where((yr >= 1900) & (yr <= 2026))
country = df["geo_loc_name"].str.split(":").str[0].str.strip()
country = country.replace({"Viet Nam": "Vietnam", "South Korea": "Korea", "Republic of Korea": "Korea",
                           "Democratic Republic of the Congo": "DR Congo", "Cote d'Ivoire": "Cote d'Ivoire",
                           "missing": np.nan, "not collected": np.nan, "Not collected": np.nan,
                           "not provided": np.nan, "Not provided": np.nan, "Not Provided": np.nan,
                           "not applicable": np.nan, "unknown": np.nan, "Unknown": np.nan})
df["country"] = country
df["region"] = df["country"].map(country_to_region)
unmapped = sorted(df.loc[df["country"].notna() & df["region"].isna(), "country"].unique())
if unmapped:
    raise SystemExit(f"Unmapped countries: {unmapped}")

# ---- AMR markers -----------------------------------------------------------
def raw_toks(s):
    if not isinstance(s, str):
        return []
    return [t.strip().strip('"') for t in s.split(",") if t.strip()]


def toks(s):
    """Element symbols with AMRFinderPlus method suffixes (=POINT, =PARTIAL, ...) removed.
    Partial hits are retained as present; they are flagged separately for sensitivity analysis."""
    return [t.split("=")[0] for t in raw_toks(s)]

QRDR = re.compile(r"^(gyrA_(S83|D87)|parC_(S80|E84)|gyrB_S464)[A-Z]$")
ACQ_EXCLUDE = re.compile(r"^(gyrA|gyrB|parC|parE|acrB|ramR|pmrA|pmrB|soxR|marR)_")

rows = []
for g in df["AMR_genotypes"]:
    t = toks(g)
    n_partial = sum("PARTIAL" in x or "=HMM" in x for x in raw_toks(g))
    s = set(t)
    qrdr = sorted(x for x in t if QRDR.match(x))
    qnr = sorted(x for x in t if x.startswith("qnr"))
    chl = any(x.startswith(("catA", "catB", "cmlA", "floR")) for x in t)
    amp = any(x.startswith(("blaTEM", "blaOXA", "blaSHV", "blaCTX-M", "blaCMY", "blaDHA")) for x in t)
    tmp = any(x.startswith("dfrA") for x in t)
    sul = any(x.startswith("sul") for x in t)
    esbl = any(x.startswith("blaCTX-M") or x in {"blaSHV-12", "blaOXA-10"} for x in t) \
        or any(x.startswith(("blaCMY", "blaDHA")) for x in t)
    carb = any(x.startswith(("blaNDM", "blaKPC", "blaOXA-48", "blaOXA-181", "blaVIM", "blaIMP")) for x in t)
    azi = any(x.startswith(("acrB_R717", "mph(A)", "erm(B)")) for x in t)
    n_fq = len(qrdr) + (1 if qnr else 0)
    mdr = chl and amp and tmp and sul
    cip_r = len(qrdr) >= 3 or (bool(qnr) and len(qrdr) >= 1)
    rows.append(dict(
        n_qrdr=len(qrdr), qrdr_set=";".join(qrdr), qnr=";".join(qnr),
        gyrA_S83=any(x.startswith("gyrA_S83") for x in qrdr),
        gyrA_D87=any(x.startswith("gyrA_D87") for x in qrdr),
        parC_S80=any(x.startswith("parC_S80") for x in qrdr),
        parC_E84=any(x.startswith("parC_E84") for x in qrdr),
        has_qnr=bool(qnr),
        cip_ns=n_fq >= 1, cip_r=cip_r, mdr=mdr, esbl=esbl, carbapenemase=carb,
        azi_r=azi, tet=any(x.startswith("tet(") for x in t),
        xdr=mdr and cip_r and esbl,
        acquired_genes=";".join(sorted(x for x in s if not ACQ_EXCLUDE.match(x) and not QRDR.match(x)
                                        and x not in {"mdsA", "mdsB"})),
        no_determinant=(len(s - {"mdsA", "mdsB"}) == 0),
        n_partial_hits=n_partial,
    ))
df = pd.concat([df.reset_index(drop=True), pd.DataFrame(rows)], axis=1)

df.to_csv(OUT, index=False)
p = df[df.typhi_basis == "computed"]
flow.append(("With collection year (primary set)", int(p["year"].notna().sum())))
flow.append(("With country (primary set)", int(p["country"].notna().sum())))
flow.append(("With year and country (primary set)", int((p["year"].notna() & p["country"].notna()).sum())))
pd.DataFrame(flow, columns=["step", "n"]).to_csv(FLOW, index=False)
print(pd.DataFrame(flow, columns=["step", "n"]).to_string(index=False))
print("AMRFinderPlus versions:", df["amrfinder_version"].value_counts().head().to_dict())
print("RefGene DB:", df["refgene_db_version"].value_counts().head().to_dict())
