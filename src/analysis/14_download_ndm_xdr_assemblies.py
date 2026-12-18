"""Download NCBI GenBank FASTA assemblies for:
  - All primary bla_NDM (carbapenemase-positive) S. Typhi isolates with asm_acc (n=32)
  - Stratified sample of XDR isolates with asm_acc (n=50, across countries & years)
  - Stratified sample of non-XDR ESBL isolates with asm_acc (n=15)
  - Canonical S. Typhi reference genome CT18 (GCA_000195995.1)

Outputs:
  data/external/assemblies_ndm_xdr/<asm_acc>.fna
  data/processed/ndm_xdr_manifest.csv
"""
import io
import os
import time
import zipfile

import numpy as np
import pandas as pd
import requests

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = os.path.join(ROOT, "data", "external", "assemblies_ndm_xdr")
MANIFEST = os.path.join(ROOT, "data", "processed", "ndm_xdr_manifest.csv")
os.makedirs(OUT_DIR, exist_ok=True)


def build_selection():
    iso = pd.read_csv(os.path.join(ROOT, "data", "processed", "typhi_isolates.csv"), low_memory=False)
    prim = iso[iso["typhi_basis"] == "computed"].copy()
    prim = prim[prim["asm_acc"].notna()].copy()

    # 1. All carbapenemase (bla_NDM)
    carb = prim[prim["carbapenemase"] == True].copy()
    carb["phylo_group"] = "Carbapenemase"

    # 2. Stratified sample of 50 XDR (excluding any already in carb)
    xdr_pool = prim[(prim["xdr"] == True) & (~prim["asm_acc"].isin(carb["asm_acc"]))].copy()
    # Sample proportionally by country (at least 1 per country where available), seed=42
    rng = np.random.default_rng(42)
    xdr_picks = []
    for c, grp in xdr_pool.groupby(xdr_pool["country"].fillna("Unknown")):
        k = max(1, int(round(50 * len(grp) / len(xdr_pool))))
        k = min(k, len(grp))
        xdr_picks.append(grp.sample(n=k, random_state=42))
    xdr = pd.concat(xdr_picks, ignore_index=True)
    if len(xdr) > 50:
        xdr = xdr.sample(n=50, random_state=42)
    xdr["phylo_group"] = "XDR"

    # 3. Sample of 15 non-XDR ESBL
    esbl_pool = prim[
        (prim["esbl"] == True)
        & (prim["xdr"] == False)
        & (~prim["asm_acc"].isin(carb["asm_acc"]))
    ].copy()
    esbl = esbl_pool.sample(n=min(15, len(esbl_pool)), random_state=42).copy()
    esbl["phylo_group"] = "ESBL_nonXDR"

    sel = pd.concat([carb, xdr, esbl], ignore_index=True)
    cols = [
        "asm_acc", "biosample_acc", "bioproject_acc", "country", "region",
        "year", "phylo_group", "mdr", "cip_ns", "cip_r", "esbl", "xdr",
        "azi_r", "carbapenemase", "AMR_genotypes",
    ]
    sel = sel[cols].drop_duplicates("asm_acc").reset_index(drop=True)

    # Add CT18 reference
    ref = pd.DataFrame([dict(
        asm_acc="GCA_000195995.1", biosample_acc="SAMEA3138196", bioproject_acc="PRJNA236",
        country="Vietnam", region="Southeast Asia", year=1993, phylo_group="Reference_CT18",
        mdr=True, cip_ns=False, cip_r=False, esbl=False, xdr=False, azi_r=False,
        carbapenemase=False, AMR_genotypes="",
    )])
    sel = pd.concat([ref, sel], ignore_index=True)
    sel.to_csv(MANIFEST, index=False)
    print(f"Selected {len(sel)} assemblies: {sel['phylo_group'].value_counts().to_dict()}")
    return sel


def download_batch(accs):
    """Download a batch of accessions as a single NCBI Datasets zip and extract .fna files."""
    url = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/download"
    payload = {
        "accessions": accs,
        "include_annotation_type": ["GENOME_FASTA"],
    }
    headers = {"Accept": "application/zip", "Content-Type": "application/json"}
    r = requests.post(url, json=payload, headers=headers, timeout=180, stream=True)
    r.raise_for_status()
    buf = io.BytesIO(r.content)
    extracted = 0
    with zipfile.ZipFile(buf) as zf:
        for name in zf.namelist():
            if name.endswith(".fna"):
                # Path looks like ncbi_dataset/data/GCA_XXXXXX.1/GCA_XXXXXX.1_..._genomic.fna
                parts = name.split("/")
                acc = next((p for p in parts if p.startswith(("GCA_", "GCF_"))), None)
                if acc:
                    out_path = os.path.join(OUT_DIR, f"{acc}.fna")
                    with zf.open(name) as src, open(out_path, "wb") as dst:
                        dst.write(src.read())
                    extracted += 1
    return extracted


def main():
    sel = build_selection()
    todo = [a for a in sel["asm_acc"].tolist() if not os.path.exists(os.path.join(OUT_DIR, f"{a}.fna"))]
    print(f"Already downloaded: {len(sel) - len(todo)}, to download: {len(todo)}")
    batch_size = 20
    for i in range(0, len(todo), batch_size):
        batch = todo[i : i + batch_size]
        for attempt in range(3):
            try:
                n = download_batch(batch)
                print(f"  batch {i // batch_size + 1}: extracted {n}/{len(batch)} FASTAs")
                break
            except Exception as exc:
                if attempt == 2:
                    print(f"  FAILED batch {i // batch_size + 1}: {exc}")
                else:
                    time.sleep(3 * (attempt + 1))

    present = [a for a in sel["asm_acc"].tolist() if os.path.exists(os.path.join(OUT_DIR, f"{a}.fna"))]
    print(f"Total FASTA assemblies ready on disk: {len(present)} / {len(sel)}")


if __name__ == "__main__":
    main()
