"""Rebuild the in-house BV-BRC AMR annotation table from the raw per-genome exports.

Genome identity is taken from the 'Genome Name' field inside each export, not from
the filename (ST13_patric3_query.csv contains ST14's records). Duplicate genome
exports are dropped. Output: data/processed/bvbrc_amr_hits.csv
"""
import glob
import os
import re
import sys

import pandas as pd

SRC = sys.argv[1] if len(sys.argv) > 1 else r"D:\bio\Fatimah Emad Eldin -20261025T051502Z-1-001\Project\Gene analysis"
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "data", "processed", "bvbrc_amr_hits.csv")

files = sorted(glob.glob(os.path.join(SRC, "csv", "*.csv"))) + [os.path.join(SRC, "xl", "ST1.csv")]
frames = []
for f in files:
    d = pd.read_csv(f)
    names = d["Genome Name"].dropna().unique()
    assert len(names) == 1, (f, names)
    m = re.search(r"Typhi (S?T?)(\d+)$", names[0])
    d["sample_no"] = int(m.group(2))
    d["genome_label"] = f"ST{int(m.group(2))}"
    d["source_file"] = os.path.basename(f)
    d["bvbrc_genome_id"] = d["BRC ID"].str.extract(r"fig\|([\d.]+)\.peg")[0]
    frames.append(d)

allhits = pd.concat(frames, ignore_index=True)
# one export per genome: keep the first file seen for each label, report duplicates
per_file = allhits.groupby(["genome_label", "source_file"]).size().reset_index(name="n")
dups = per_file[per_file.duplicated("genome_label", keep=False)]
if len(dups):
    print("Duplicate exports for the same genome (keeping first):\n", dups.to_string(index=False))
keep = per_file.drop_duplicates("genome_label")["source_file"]
hits = allhits[allhits["source_file"].isin(keep)].copy()

# Gene symbol is missing for some k-mer hits; fall back to the product name
hits["gene_raw"] = hits["Gene"].fillna(hits["Product"])
hits.to_csv(OUT, index=False)
print(f"{hits.genome_label.nunique()} genomes, {len(hits)} hits -> {OUT}")
print(hits.groupby("genome_label").size().sort_index(key=lambda s: s.str[2:].astype(int)).to_string())
