# Laboratory Phenotype Validation and Three-Platform Annotation Concordance

## Objective
Validate AMRFinderPlus genotypes strictly against BV-BRC Laboratory Method phenotypes (excluding circular Computational Method predictions), audit pre-2012 CLSI breakpoints for gyrB S464F, and benchmark AMRFinderPlus against BV-BRC (n=1,136) and GTGC/Pathogenwatch (n=4,164).

## Inputs & Leakage / QC Guards
- Pinned NCBI Pathogen Detection release `PDG000000002.4271` (deduplicated by BioSample).
- Required output tables: `results/tables/T6_genotype_phenotype_concordance.csv`, `results/tables/T6_sxt_addition.csv`, `results/tables/T9_bvbrc_concordance_expanded.csv`, `results/tables/T10_gtgc_concordance.csv`, `results/tables/T12_expanded_phenotype_concordance.csv`, `results/tables/S30_gyrb_ast_metadata.csv`.

## Run
```bash
python experiments/exp_04_concordance_validation/run.py --dry-run
python experiments/exp_04_concordance_validation/run.py --live
```
