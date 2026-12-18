"""Plasmid replicon typing, AMR-plasmid contig co-localization, GenoTyphi lineage typing,
and core-genome SNP phylogeny for the 98 downloaded S. Typhi assemblies
(32 bla_NDM + 50 stratified XDR + 15 non-XDR ESBL + CT18 reference).

Uses Docker containers:
  - staphb/abricate:latest   (plasmidfinder + ncbi databases)
  - staphb/mykrobe:latest    (GenoTyphi lineage typing: mykrobe predict --species typhi)
  - staphb/parsnp:latest     (core-genome SNP alignment & tree vs CT18)

Outputs:
  results/phylo/abricate_plasmidfinder.tsv
  results/phylo/abricate_ncbi.tsv
  results/phylo/mykrobe_lineages.csv
  results/phylo/parsnp/parsnp.tree
  results/tables/T13_ndm_xdr_plasmids_lineages.csv
  results/tables/S27_plasmid_colocalization.csv
"""
import glob
import json
import os
import subprocess
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ASM_DIR = os.path.join(ROOT, "data", "external", "assemblies_ndm_xdr")
MANIFEST = os.path.join(ROOT, "data", "processed", "ndm_xdr_manifest.csv")
OUT_DIR = os.path.join(ROOT, "results", "phylo")
TAB = os.path.join(ROOT, "results", "tables")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(TAB, exist_ok=True)

ENV = dict(os.environ, MSYS_NO_PATHCONV="1")


def run_cmd(cmd, desc):
    print(f"\n>>> {desc}", flush=True)
    p = subprocess.run(cmd, env=ENV, text=True)
    if p.returncode != 0:
        raise RuntimeError(f"{desc} failed with exit code {p.returncode}")


def run_abricate():
    pf_out = os.path.join(OUT_DIR, "abricate_plasmidfinder.tsv")
    nc_out = os.path.join(OUT_DIR, "abricate_ncbi.tsv")
    if not os.path.exists(pf_out):
        cmd = [
            "docker", "run", "--rm",
            "-v", f"{ASM_DIR}:/asm:ro",
            "-v", f"{OUT_DIR}:/out",
            "staphb/abricate:latest",
            "bash", "-c",
            "abricate --db plasmidfinder --minid 80 --mincov 60 /asm/*.fna > /out/abricate_plasmidfinder.tsv",
        ]
        run_cmd(cmd, "ABRicate PlasmidFinder on 98 assemblies")
    if not os.path.exists(nc_out):
        cmd = [
            "docker", "run", "--rm",
            "-v", f"{ASM_DIR}:/asm:ro",
            "-v", f"{OUT_DIR}:/out",
            "staphb/abricate:latest",
            "bash", "-c",
            "abricate --db ncbi --minid 90 --mincov 60 /asm/*.fna > /out/abricate_ncbi.tsv",
        ]
        run_cmd(cmd, "ABRicate NCBI AMR on 98 assemblies")
    return pf_out, nc_out


def run_mykrobe():
    out_csv = os.path.join(OUT_DIR, "mykrobe_lineages.csv")
    json_dir = os.path.join(OUT_DIR, "mykrobe_json")
    os.makedirs(json_dir, exist_ok=True)
    if os.path.exists(out_csv) and os.path.getsize(out_csv) > 100:
        print(f"Using cached Mykrobe lineages: {out_csv}")
        return out_csv

    # Run mykrobe inside one container loop over all .fna files (fast: ~2-3s per assembly)
    script = (
        "for f in /asm/*.fna; do "
        "  acc=$(basename \"$f\" .fna); "
        "  if [ ! -f \"/out/${acc}.json\" ]; then "
        "    mykrobe predict --sample \"$acc\" --species typhi --seq \"$f\" "
        "      --format json --output \"/out/${acc}.json\" --threads 4 >/dev/null 2>&1 || true; "
        "  fi; "
        "done"
    )
    cmd = [
        "docker", "run", "--rm",
        "-v", f"{ASM_DIR}:/asm:ro",
        "-v", f"{json_dir}:/out",
        "staphb/mykrobe:latest",
        "bash", "-c", script,
    ]
    run_cmd(cmd, "Mykrobe GenoTyphi lineage typing on 98 assemblies")

    rows = []
    for jf in sorted(glob.glob(os.path.join(json_dir, "*.json"))):
        acc = os.path.basename(jf).replace(".json", "")
        try:
            d = json.loads(open(jf, encoding="utf-8").read())
            sample_d = d.get(acc, next(iter(d.values()), {}))
            phylo = sample_d.get("phylogenetics", {})
            lin = phylo.get("lineage", {})
            lin_list = lin.get("lineage", [])
            genotype = lin_list[0] if isinstance(lin_list, list) and lin_list else str(lin_list or "Unknown")
            # Confidence from calls_summary if present
            conf = None
            calls_sum = lin.get("calls_summary", {})
            if genotype in calls_sum and isinstance(calls_sum[genotype], dict):
                conf = calls_sum[genotype].get("good_nodes")
            rows.append(dict(asm_acc=acc, genotyphi=genotype, is_h58=str(genotype).startswith("4.3.1"), mykrobe_good_nodes=conf))
        except Exception as exc:
            rows.append(dict(asm_acc=acc, genotyphi="Error", is_h58=False, mykrobe_good_nodes=str(exc)[:60]))
    df = pd.DataFrame(rows)
    df.to_csv(out_csv, index=False)
    print(f"Parsed Mykrobe GenoTyphi lineages for {len(df)} assemblies.")
    return out_csv


def run_parsnp():
    parsnp_dir = os.path.join(OUT_DIR, "parsnp")
    tree_path = os.path.join(parsnp_dir, "parsnp.tree")
    if os.path.exists(tree_path):
        print(f"Using cached Parsnp tree: {tree_path}")
        return tree_path
    os.makedirs(parsnp_dir, exist_ok=True)
    cmd = [
        "docker", "run", "--rm",
        "-v", f"{ASM_DIR}:/asm:ro",
        "-v", f"{OUT_DIR}:/out",
        "staphb/parsnp:latest",
        "parsnp", "-r", "/asm/GCA_000195995.1.fna", "-d", "/asm", "-o", "/out/parsnp", "-p", "4", "-c", "--fo",
    ]
    run_cmd(cmd, "Parsnp core-genome SNP alignment & phylogeny vs CT18")
    return tree_path


def summarize(pf_out, nc_out, myk_csv):
    man = pd.read_csv(MANIFEST)
    myk = pd.read_csv(myk_csv)
    pf = pd.read_csv(pf_out, sep="\t")
    nc = pd.read_csv(nc_out, sep="\t")

    for df in (pf, nc):
        df["asm_acc"] = df["#FILE"].apply(lambda x: os.path.basename(str(x)).replace(".fna", ""))

    # Plasmid replicons per genome
    pf_by_acc = pf.groupby("asm_acc")["GENE"].apply(lambda s: ";".join(sorted(set(s)))).reset_index(name="plasmid_replicons")

    # Contig co-localization of blaNDM and blaCTX-M with plasmid replicons
    coloc_rows = []
    target_amr = nc[nc["GENE"].str.contains("blaNDM|blaCTX-M", case=False, na=False)].copy()
    for _, r in target_amr.iterrows():
        acc = r["asm_acc"]
        contig = r["SEQUENCE"]
        gene = r["GENE"]
        same_contig_reps = pf[(pf["asm_acc"] == acc) & (pf["SEQUENCE"] == contig)]["GENE"].unique().tolist()
        all_reps = pf[pf["asm_acc"] == acc]["GENE"].unique().tolist()
        coloc_rows.append(dict(
            asm_acc=acc,
            amr_gene=gene,
            contig=contig,
            same_contig_replicons=";".join(sorted(same_contig_reps)) if same_contig_reps else "none_on_same_contig",
            genome_replicons=";".join(sorted(all_reps)) if all_reps else "none",
        ))
    coloc_df = pd.DataFrame(coloc_rows)
    coloc_df = coloc_df.merge(man[["asm_acc", "phylo_group", "country", "year"]], on="asm_acc", how="left")
    coloc_df = coloc_df.merge(myk[["asm_acc", "genotyphi"]], on="asm_acc", how="left")
    coloc_df.to_csv(os.path.join(TAB, "S27_plasmid_colocalization.csv"), index=False)

    merged = man.merge(myk, on="asm_acc", how="left").merge(pf_by_acc, on="asm_acc", how="left")
    merged["plasmid_replicons"] = merged["plasmid_replicons"].fillna("none")
    merged.to_csv(os.path.join(TAB, "T13_ndm_xdr_plasmids_lineages.csv"), index=False)

    print("\n=== Summary: GenoTyphi lineages by group ===")
    for grp, sub in merged.groupby("phylo_group"):
        print(f"\n[{grp}] (n={len(sub)}):")
        print("  GenoTyphi:", sub["genotyphi"].value_counts(dropna=False).head(8).to_dict())
        print("  Top plasmid replicon profiles:", sub["plasmid_replicons"].value_counts().head(6).to_dict())

    print("\n=== blaNDM & blaCTX-M contig co-localization ===")
    if len(coloc_df):
        print(coloc_df.groupby(["amr_gene", "same_contig_replicons"]).size().reset_index(name="n").to_string(index=False))


def main():
    pf_out, nc_out = run_abricate()
    myk_csv = run_mykrobe()
    run_parsnp()
    summarize(pf_out, nc_out, myk_csv)


if __name__ == "__main__":
    main()
