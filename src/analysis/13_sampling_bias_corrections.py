"""Sampling-bias corrections, metadata recovery, and GTGC lineage/plasmid summary:
  1. Missing-year recovery from GTGC (Carey et al. 2023) + trend sensitivity.
  2. Travel-origin reassignment using GTGC Country_Origin + prevalence & trend sensitivity.
  3. GBD 2017 typhoid-burden-weighted global prevalence & 2010-2026 trends
     (Stanaway et al. 2019, Lancet Infect Dis 19:369-381).
  4. GenoTyphi lineage (Final_genotype) and plasmid replicon (Inc Types) summary
     across the 4,164 primary genomes overlapping GTGC.

Outputs:
  results/tables/T11_sampling_bias_corrections.csv
  results/tables/S23_travel_origin_reassignment.csv
  results/tables/S24_gtgc_lineage_summary.csv
  results/tables/S25_burden_weighted_prevalence.csv
"""
import os
import sys

import numpy as np
import pandas as pd
import statsmodels.api as sm

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from regions import NON_ENDEMIC, country_to_region

TAB = os.path.join(ROOT, "results", "tables")
os.makedirs(TAB, exist_ok=True)

MARKERS = [
    ("MDR", "mdr"),
    ("CipNS", "cip_ns"),
    ("CipR", "cip_r"),
    ("ESBL", "esbl"),
    ("XDR", "xdr"),
    ("AziR", "azi_r"),
    ("Carbapenemase", "carbapenemase"),
]

# GBD 2017 regional shares of global typhoid incidence (Stanaway et al. 2019, Lancet Infect Dis)
# Normalised across the 7 regions with endemic typhoid transmission.
GBD_SHARES = {
    "South Asia": 0.718,
    "Sub-Saharan Africa": 0.121,
    "Southeast Asia": 0.118,
    "North Africa & Middle East": 0.018,
    "East Asia": 0.017,
    "Latin America & Caribbean": 0.007,
    "Oceania": 0.001,
}

EXTRA_COUNTRY_MAP = {
    "United States of America": "North America",
    "United States": "North America",
    "UK": "Europe",
    "Viet Nam": "Southeast Asia",
    "Vietnam": "Southeast Asia",
    "Indonesia": "Southeast Asia",
    "Thailand": "Southeast Asia",
    "Laos": "Southeast Asia",
    "Timor-Leste": "Southeast Asia",
    "Democratic Republic of the Congo": "Sub-Saharan Africa",
    "DRC": "Sub-Saharan Africa",
    "Cameroon": "Sub-Saharan Africa",
    "Benin": "Sub-Saharan Africa",
    "Togo": "Sub-Saharan Africa",
    "Central African Republic": "Sub-Saharan Africa",
    "Cote d'Ivoire": "Sub-Saharan Africa",
    "Ivory Coast": "Sub-Saharan Africa",
    "Ethiopia": "Sub-Saharan Africa",
    "Guinea": "Sub-Saharan Africa",
    "Madagascar": "Sub-Saharan Africa",
    "Mali": "Sub-Saharan Africa",
    "Mauritania": "Sub-Saharan Africa",
    "Mozambique": "Sub-Saharan Africa",
    "Senegal": "Sub-Saharan Africa",
    "Sierra Leone": "Sub-Saharan Africa",
    "Somalia": "Sub-Saharan Africa",
    "Sudan": "Sub-Saharan Africa",
    "Egypt": "North Africa & Middle East",
    "Morocco": "North Africa & Middle East",
    "Jordan": "North Africa & Middle East",
    "Saudi Arabia": "North Africa & Middle East",
    "United Arab Emirates": "North Africa & Middle East",
    "Yemen": "North Africa & Middle East",
    "Syria": "North Africa & Middle East",
    "Turkey": "North Africa & Middle East",
    "Iran": "North Africa & Middle East",
    "Afghanistan": "South Asia",
    "Bhutan": "South Asia",
    "Maldives": "South Asia",
    "Bolivia": "Latin America & Caribbean",
    "Dominican Republic": "Latin America & Caribbean",
    "Ecuador": "Latin America & Caribbean",
    "El Salvador": "Latin America & Caribbean",
    "Guatemala": "Latin America & Caribbean",
    "Honduras": "Latin America & Caribbean",
    "Jamaica": "Latin America & Caribbean",
    "Nicaragua": "Latin America & Caribbean",
    "Panama": "Latin America & Caribbean",
    "Venezuela": "Latin America & Caribbean",
    "American Samoa": "Oceania",
    "Tonga": "Oceania",
    "Vanuatu": "Oceania",
    "Solomon Islands": "Oceania",
}


def map_region(country):
    if not isinstance(country, str) or not country.strip() or country.strip().lower() in ("unknown", "not available", "na", "none"):
        return "Unknown"
    c = country.strip()
    if c in country_to_region:
        return country_to_region[c]
    if c in EXTRA_COUNTRY_MAP:
        return EXTRA_COUNTRY_MAP[c]
    return "Unknown"


def fit_clustered_logit(df, col, weights=None):
    sub = df.dropna(subset=["year_use", "bioproject_acc"]).copy()
    sub = sub[(sub["year_use"] >= 2010) & (sub["year_use"] <= 2026)]
    y = sub[col].astype(int).values
    if y.sum() < 10 or (len(y) - y.sum()) < 10 or sub["year_use"].nunique() < 5:
        return dict(n=len(sub), events=int(y.sum()), or_yr=np.nan, ci_lo=np.nan, ci_hi=np.nan, p=np.nan)
    X = sm.add_constant((sub["year_use"] - 2010.0).values)
    groups = sub["bioproject_acc"].astype(str).values
    if weights is not None:
        w = weights.loc[sub.index].values
        res = sm.GLM(y, X, family=sm.families.Binomial(), var_weights=w).fit(
            cov_type="cluster", cov_kwds={"groups": groups}
        )
    else:
        res = sm.GLM(y, X, family=sm.families.Binomial()).fit(
            cov_type="cluster", cov_kwds={"groups": groups}
        )
    b = res.params[1]
    se = res.bse[1]
    return dict(
        n=len(sub),
        events=int(y.sum()),
        or_yr=round(float(np.exp(b)), 3),
        ci_lo=round(float(np.exp(b - 1.96 * se)), 3),
        ci_hi=round(float(np.exp(b + 1.96 * se)), 3),
        p=float(res.pvalues[1]),
    )


def main():
    iso = pd.read_csv(os.path.join(ROOT, "data", "processed", "typhi_isolates.csv"), low_memory=False)
    prim = iso[iso["typhi_basis"] == "computed"].copy()
    tgc = pd.read_csv(os.path.join(ROOT, "data", "external", "carey2023", "TGC_data.csv"), low_memory=False)
    tgc = tgc.dropna(subset=["Sample Accession"]).drop_duplicates("Sample Accession")

    tgc_cols = [
        "Sample Accession", "Year", "Country", "Travel Associated",
        "Travel Country", "Country_Origin", "Final_genotype", "Inc Types",
    ]
    m = prim.merge(tgc[tgc_cols], left_on="biosample_acc", right_on="Sample Accession", how="left")
    m["region"] = m["region"].fillna("Unknown")

    # 1. Year recovery
    tgc_yr = pd.to_numeric(m["Year"], errors="coerce")
    m["year_recovered"] = m["year"].combine_first(tgc_yr)
    n_miss_before = int(m["year"].isna().sum())
    n_miss_after = int(m["year_recovered"].isna().sum())
    print(f"Missing year before GTGC recovery: {n_miss_before} ({100*n_miss_before/len(m):.1f}%)")
    print(f"Missing year after  GTGC recovery: {n_miss_after} ({100*n_miss_after/len(m):.1f}%), recovered={n_miss_before - n_miss_after}")

    # 2. Travel-origin region reassignment
    m["origin_region_gtgc"] = m["Country_Origin"].apply(map_region)
    m["region_reassigned"] = np.where(
        m["origin_region_gtgc"] != "Unknown", m["origin_region_gtgc"], m["region"]
    )
    reassigned_mask = (m["region"] != m["region_reassigned"]) & (m["region_reassigned"] != "Unknown")
    print(f"Genomes with region reassigned via GTGC Country_Origin: {int(reassigned_mask.sum())}")

    # Travel reassignment flow table (S23)
    flow = (
        m[m["Sample Accession"].notna()]
        .groupby(["region", "origin_region_gtgc"])
        .size()
        .reset_index(name="genomes")
        .sort_values("genomes", ascending=False)
    )
    flow.to_csv(os.path.join(TAB, "S23_travel_origin_reassignment.csv"), index=False)

    # 3. Burden-weighted global prevalence (S25)
    # Use endemic regions (excluding Europe, North America, Unknown; keeping only endemic countries in Oceania/East Asia/etc.)
    m["is_endemic_country"] = (~m["country"].isin(NON_ENDEMIC)) & (m["region"] != "Unknown")
    endemic = m[m["is_endemic_country"] & m["region"].isin(GBD_SHARES)].copy()
    reg_counts = endemic["region"].value_counts()

    prev_rows = []
    for label, col in MARKERS:
        crude_all = 100.0 * m[col].mean()
        crude_end = 100.0 * endemic[col].mean()
        w_est = 0.0
        w_var = 0.0
        for reg, share in GBD_SHARES.items():
            sub_r = endemic[endemic["region"] == reg]
            nr = len(sub_r)
            pr = sub_r[col].mean() if nr > 0 else 0.0
            w_est += share * pr
            if nr > 0:
                w_var += (share ** 2) * (pr * (1.0 - pr) / nr)
        se = np.sqrt(w_var)
        prev_rows.append(dict(
            marker=label,
            crude_all_pct=round(crude_all, 2),
            crude_endemic_pct=round(crude_end, 2),
            gbd_weighted_pct=round(100.0 * w_est, 2),
            gbd_ci_lo=round(max(0.0, 100.0 * (w_est - 1.96 * se)), 2),
            gbd_ci_hi=round(min(100.0, 100.0 * (w_est + 1.96 * se)), 2),
            n_endemic=len(endemic),
        ))
    s25 = pd.DataFrame(prev_rows)
    s25.to_csv(os.path.join(TAB, "S25_burden_weighted_prevalence.csv"), index=False)
    print("\n=== Burden-weighted vs crude global prevalence ===")
    print(s25.to_string(index=False))

    # 4. Trend sensitivity table (T11):
    #   (a) Primary (known PD year + known PD region)
    #   (b) With GTGC recovered years
    #   (c) With GTGC travel-origin reassigned regions (endemic-only)
    #   (d) GBD typhoid-burden-weighted (endemic regions weighted by GBD 2017 share / n_region)
    trend_rows = []

    # Primary
    df_prim = m[m["region"] != "Unknown"].copy()
    df_prim["year_use"] = df_prim["year"]

    # Recovered years
    df_rec = m[m["region"] != "Unknown"].copy()
    df_rec["year_use"] = df_rec["year_recovered"]

    # Travel-origin reassigned (endemic regions only, using recovered years or PD years)
    df_trav = m[m["region_reassigned"].isin(GBD_SHARES)].copy()
    df_trav["year_use"] = df_trav["year"]

    # GBD burden-weighted (endemic countries in the 7 GBD regions, 2010-2026)
    df_gbd = endemic[(endemic["year"] >= 2010) & (endemic["year"] <= 2026)].copy()
    df_gbd["year_use"] = df_gbd["year"]
    reg_n_2010 = df_gbd["region"].value_counts()
    w_raw = df_gbd["region"].map(lambda r: GBD_SHARES[r] / reg_n_2010[r])
    # Scale weights so mean weight = 1 (preserves nominal N for GLM)
    df_gbd_weights = w_raw * (len(df_gbd) / w_raw.sum())

    specs = [
        ("Primary (PD year & region)", df_prim, None),
        ("With 928 GTGC-recovered years", df_rec, None),
        ("Travel-origin reassigned (endemic regions)", df_trav, None),
        ("GBD 2017 burden-weighted (endemic countries)", df_gbd, df_gbd_weights),
    ]
    for spec_name, df_s, w_s in specs:
        for label, col in MARKERS:
            res = fit_clustered_logit(df_s, col, weights=w_s)
            res["specification"] = spec_name
            res["marker"] = label
            trend_rows.append(res)

    t11 = pd.DataFrame(trend_rows)[["specification", "marker", "n", "events", "or_yr", "ci_lo", "ci_hi", "p"]]
    t11.to_csv(os.path.join(TAB, "T11_sampling_bias_corrections.csv"), index=False)
    print("\n=== Sampling-bias-corrected 2010-2026 trend models ===")
    print(t11.to_string(index=False))

    # 5. GTGC GenoTyphi lineage & Inc-type summary (S24) on the 4,164 overlapping genomes
    ov = m[m["Sample Accession"].notna()].copy()
    ov["is_H58"] = ov["Final_genotype"].astype(str).str.startswith("4.3.1")
    lin_rows = []
    for label, col in [("All GTGC-linked", None)] + MARKERS:
        sub = ov if col is None else ov[ov[col] == True]
        n = len(sub)
        if n == 0:
            continue
        h58_n = int(sub["is_H58"].sum())
        top_g = sub["Final_genotype"].value_counts().head(3)
        top_g_str = "; ".join(f"{k} ({v}, {100*v/n:.1f}%)" for k, v in top_g.items())
        inc = sub["Inc Types"].dropna()
        inc = inc[inc.astype(str).str.strip() != ""]
        top_inc = inc.value_counts().head(3)
        top_inc_str = "; ".join(f"{k} ({v})" for k, v in top_inc.items())
        lin_rows.append(dict(
            group=label, n=n, h58_n=h58_n, h58_pct=round(100.0 * h58_n / n, 1),
            top_genotypes=top_g_str, top_inc_types=top_inc_str,
        ))
    s24 = pd.DataFrame(lin_rows)
    s24.to_csv(os.path.join(TAB, "S24_gtgc_lineage_summary.csv"), index=False)
    print("\n=== GTGC GenoTyphi lineage & Inc-type summary (n=4,164) ===")
    print(s24[["group", "n", "h58_pct", "top_genotypes"]].to_string(index=False))


if __name__ == "__main__":
    main()
