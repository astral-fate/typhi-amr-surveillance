"""Link BV-BRC laboratory AST phenotypes to our Typhi genomes (via BioSample) and score
genotype-based resistance calls (AMRFinderPlus, from Pathogen Detection) against phenotype.

Inputs:
  data/external/bvbrc/amr_pages.jsonl   BV-BRC genome_amr records (taxon 90370), raw API pages
  data/external/bvbrc/genomes_pages.txt BV-BRC genome table (genome_id -> BioSample, assembly)
  data/processed/typhi_isolates.csv     Pathogen Detection Typhi isolates + genotype markers
Outputs:
  data/processed/bvbrc_phenotypes_long.csv     parsed phenotype records (one row per genome x drug)
  results/tables/T5_phenotype_linkage.csv      linkage counts
  results/tables/T6_genotype_phenotype_concordance.csv  per-drug concordance with Wilson CIs

Genotype mapping rules (prespecified, applied to every isolate, not tuned to results):
  ciprofloxacin      : any QRDR mutation (gyrA/gyrB/parC) or qnr gene
  ampicillin         : any beta-lactamase of TEM/SHV/CTX-M/OXA/CMY/DHA family
  chloramphenicol    : catA*, cmlA*, floR
  trimethoprim-sulfamethoxazole : dfrA* or sul1/sul2
  ceftriaxone/cefotaxime        : ESBL (CTX-M, SHV-12, OXA-10, AmpC CMY/DHA)
  tetracycline       : tet(A)/tet(B)/tet(C)... family
  azithromycin       : acrB R717L/Q, mph(A), erm(B)
Phenotype: laboratory resistant = Resistant; susceptible = Susceptible. Intermediate and
no-result records are excluded from the concordance.
"""
import json
import math
import os
import re
import sys

import pandas as pd
from statsmodels.stats.proportion import proportion_confint

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BV = os.path.join(ROOT, "data", "external", "bvbrc")
TAB = os.path.join(ROOT, "results", "tables")


def read_pages(path):
    """BV-BRC API pages are concatenated JSON arrays with no separator."""
    raw = open(path, encoding="utf-8").read().strip()
    parts = re.split(r"\]\s*\[", raw)
    out = []
    for i, p in enumerate(parts):
        s = ("[" if i > 0 else "") + p + ("]" if i < len(parts) - 1 else "")
        out += json.loads(s)
    return out


AMR = read_pages(os.path.join(BV, "amr_pages.jsonl"))
GEN = read_pages(os.path.join(BV, "genomes_pages.txt"))
gmap = {}
for g in GEN:
    gmap.setdefault(g["genome_id"], g)

ph = pd.DataFrame(AMR)
ph = ph[ph.resistant_phenotype.isin(["Resistant", "Susceptible"])].copy()
ph["biosample"] = ph.genome_id.map(lambda x: (gmap.get(x) or {}).get("biosample_accession"))
ph["assembly"] = ph.genome_id.map(lambda x: (gmap.get(x) or {}).get("assembly_accession"))
ph["R"] = (ph.resistant_phenotype == "Resistant").astype(int)
ph[["genome_id", "biosample", "assembly", "antibiotic", "resistant_phenotype", "evidence"]].to_csv(
    os.path.join(ROOT, "data", "processed", "bvbrc_phenotypes_long.csv"), index=False)

pdi = pd.read_csv(os.path.join(ROOT, "data", "processed", "typhi_isolates.csv"), low_memory=False)
pdi = pdi[pdi.typhi_basis == "computed"].copy()
pdi["genotype_str"] = pdi.AMR_genotypes.fillna("")


def toks(s):
    return [t.strip().strip('"').split("=")[0] for t in s.split(",") if t.strip()]


def g(s, pat):
    return any(re.match(pat, t) for t in toks(s))


RULES = {
    "ciprofloxacin": lambda s: g(s, r"^(gyr[AB]|parC|parE)_") or g(s, r"^qnr"),
    "ampicillin": lambda s: g(s, r"^(blaTEM|blaSHV|blaCTX-M|blaOXA|blaCMY|blaDHA)"),
    "chloramphenicol": lambda s: g(s, r"^(catA|cmlA|floR)"),
    "trimethoprim-sulfamethoxazole": lambda s: g(s, r"^(dfrA|sul1|sul2)"),
    "ceftriaxone": lambda s: g(s, r"^(blaCTX-M|blaSHV-12|blaOXA-10|blaCMY|blaDHA)"),
    "cefotaxime": lambda s: g(s, r"^(blaCTX-M|blaSHV-12|blaOXA-10|blaCMY|blaDHA)"),
    "tetracycline": lambda s: g(s, r"^tet\("),
    "azithromycin": lambda s: g(s, r"^(acrB_R717|mph\(A\)|erm\(B\))"),
}

# Post-hoc ciprofloxacin rule (chosen after seeing the primary false positives): gyrB S464/E466 excluded.
POSTHOC = {
    "ciprofloxacin (post-hoc: gyrB S464/E466 excluded)":
        ("ciprofloxacin", lambda s: any(re.match(r"^(gyrA|parC|parE)_", t) or re.match(r"^gyrB_(?!S464|E466)", t)
                                        for t in toks(s)) or g(s, r"^qnr")),
}

# Primary analysis uses laboratory AST only. BV-BRC "Computational Method" phenotypes are
# predicted from genome AMR genes, so comparing them with genotype calls is circular.
JOIN = ph.merge(pdi[["biosample_acc", "genotype_str", "target_acc"]].drop_duplicates("biosample_acc"),
                left_on="biosample", right_on="biosample_acc", how="inner")
link = JOIN[JOIN.evidence == "Laboratory Method"].copy()
link_comp = JOIN[JOIN.evidence == "Computational Method"].copy()
n_bv = ph.genome_id.nunique()
n_pd = pdi.biosample_acc.nunique()
linked_genomes = link.genome_id.nunique()
ev = JOIN.groupby(["antibiotic", "evidence"]).size().unstack(fill_value=0)
ev.to_csv(os.path.join(TAB, "S16_linked_phenotype_evidence_by_drug.csv"))
tab5 = pd.DataFrame([dict(item="BV-BRC genomes with R/S phenotype", n=n_bv),
                     dict(item="Pathogen Detection Typhi isolates", n=n_pd),
                     dict(item="BV-BRC genomes linked to a PD isolate by BioSample (any evidence)", n=int(JOIN.genome_id.nunique())),
                     dict(item="  of which with laboratory-method phenotypes", n=linked_genomes)])
tab5.to_csv(os.path.join(TAB, "T5_phenotype_linkage.csv"), index=False)
print(tab5.to_string(index=False))


def kappa(a, b):
    po = (a == b).mean()
    pe = a.mean() * b.mean() + (1 - a.mean()) * (1 - b.mean())
    return float("nan") if pe == 1 else (po - pe) / (1 - pe)


def ci(k, n):
    if n == 0:
        return (float("nan"), float("nan"))
    lo, hi = proportion_confint(k, n, method="wilson")
    return (100 * lo, 100 * hi)


def score(drug, rule, label):
    s = link[link.antibiotic == drug].copy()
    if s.empty:
        return None
    s["geno"] = s.genotype_str.map(lambda x: int(rule(x)))
    tp = int(((s.geno == 1) & (s.R == 1)).sum())
    fp = int(((s.geno == 1) & (s.R == 0)).sum())
    fn = int(((s.geno == 0) & (s.R == 1)).sum())
    tn = int(((s.geno == 0) & (s.R == 0)).sum())
    sens = tp / (tp + fn) if tp + fn else float("nan")
    spec = tn / (tn + fp) if tn + fp else float("nan")
    ppv = tp / (tp + fp) if tp + fp else float("nan")
    npv = tn / (tn + fn) if tn + fn else float("nan")
    slo, shi = ci(tp, tp + fn)
    plo, phi = ci(tn, tn + fp)
    return (dict(drug=label, n=len(s), phenotype_R=int(s.R.sum()), geno_pos=int(s.geno.sum()),
                     TP=tp, FP=fp, FN=fn, TN=tn,
                     sensitivity=round(100 * sens, 1), sens_lo=round(slo, 1), sens_hi=round(shi, 1),
                     specificity=round(100 * spec, 1), spec_lo=round(plo, 1), spec_hi=round(phi, 1),
                     PPV=round(100 * ppv, 1), NPV=round(100 * npv, 1),
                     kappa=round(kappa(s.geno, s.R), 3)), s)


rows = []
for drug, rule in RULES.items():
    r = score(drug, rule, drug)
    if r:
        rows.append(r[0])
        if drug == "ciprofloxacin":
            fp = r[1][(r[1].geno == 1) & (r[1].R == 0)]
            fp_mut = fp.genotype_str.map(lambda x: ";".join(t for t in toks(x) if re.match(r"^(gyr|par|qnr)", t)))
            fp_mut.value_counts().rename_axis("determinants_in_false_positives").reset_index(name="n").to_csv(
                os.path.join(TAB, "S15b_ciprofloxacin_false_positive_determinants.csv"), index=False)
tab6 = pd.DataFrame(rows)
tab6.to_csv(os.path.join(TAB, "T6_genotype_phenotype_concordance.csv"), index=False)
print(tab6.to_string(index=False))

ph_rows = [score(d, rule, lab)[0] for lab, (d, rule) in POSTHOC.items()]
s15 = pd.DataFrame(ph_rows)
s15.to_csv(os.path.join(TAB, "S15_posthoc_ciprofloxacin_gyrB_excluded.csv"), index=False)
print(s15.to_string(index=False))
print(pd.read_csv(os.path.join(TAB, "S15b_ciprofloxacin_false_positive_determinants.csv")).to_string(index=False))
