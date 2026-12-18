# Model/Definition Ablations, GBD Burden Weighting and Travel-Origin Corrections

## Objective
Test stability of headline trends across 6 primary model specifications, 14 genotype definitions, post-emergence (2016-2026) windows, AMRFinderPlus v4.2.5-locked and assembly QC-filtered subsets, GTGC year/travel recovery, and GBD 2017 typhoid-burden weighting.

## Inputs & Leakage / QC Guards
- Pinned NCBI Pathogen Detection release `PDG000000002.4271` (deduplicated by BioSample).
- Required output tables: `results/tables/T7_definition_ablation.csv`, `results/tables/T8_model_ablation.csv`, `results/tables/T11_sampling_bias_corrections.csv`, `results/tables/S25_burden_weighted_prevalence.csv`, `results/tables/S29_post_emergence_and_db_sensitivity.csv`.

## Run
```bash
python experiments/exp_02_robustness_sampling/run.py --dry-run
python experiments/exp_02_robustness_sampling/run.py --live
```
