# Primary Prevalence and 2010-2026 BioProject-Clustered Trends

## Objective
Quantify crude regional/global AMR prevalence and 2010-2026 temporal trends across 21,163 public S. Typhi genomes using BioProject-clustered logistic regression with Benjamini-Hochberg FDR control.

## Inputs & Leakage / QC Guards
- Pinned NCBI Pathogen Detection release `PDG000000002.4271` (deduplicated by BioSample).
- Required output tables: `results/tables/T1_dataset_by_region.csv`, `results/tables/T2_prevalence_by_region.csv`, `results/tables/T3_trend_models.csv`, `results/tables/S1_filtering_flow.csv`.

## Run
```bash
python experiments/exp_01_prevalence_trends/run.py --dry-run
python experiments/exp_01_prevalence_trends/run.py --live
```
