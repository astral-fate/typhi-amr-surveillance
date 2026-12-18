# Independent ENA-Only Assembly Pilot and Geographic Standardisation

## Objective
Independently assemble (SPAdes 4.3.0) and annotate (AMRFinderPlus 4.2.7) 257 ENA-only S. Typhi genomes absent from Pathogen Detection, standardise by region x period, and audit assembly fragmentation.

## Inputs & Leakage / QC Guards
- Pinned NCBI Pathogen Detection release `PDG000000002.4271` (deduplicated by BioSample).
- Required output tables: `results/tables/S17_pilot_by_period.csv`, `results/tables/S18_pilot_weighted.csv`, `results/tables/S19_pilot_geo_standardised.csv`, `results/tables/S20_pilot_assembly_qc.csv`.

## Run
```bash
python experiments/exp_05_ena_pilot/run.py --dry-run
python experiments/exp_05_ena_pilot/run.py --live
```
