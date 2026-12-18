# Core-Genome ML Phylogeny, GenoTyphi Lineages and Plasmid Replicons

## Objective
Infer CT18-rooted core-genome ML phylogeny (SKA2 + IQ-TREE 2 GTR+G, 1,000 UFBoot), Mykrobe GenoTyphi lineages, and ABRicate PlasmidFinder replicon co-localization across 98 assemblies (32 blaNDM, 50 XDR, 15 non-XDR ESBL, CT18).

## Inputs & Leakage / QC Guards
- Pinned NCBI Pathogen Detection release `PDG000000002.4271` (deduplicated by BioSample).
- Required output tables: `results/tables/T13_ndm_xdr_plasmids_lineages.csv`, `results/tables/S24_gtgc_lineage_summary.csv`, `results/tables/S27_plasmid_colocalization.csv`, `results/tables/S28_ndm_assembly_qc.csv`.

## Run
```bash
python experiments/exp_03_phylogeny_plasmids/run.py --dry-run
python experiments/exp_03_phylogeny_plasmids/run.py --live
```
