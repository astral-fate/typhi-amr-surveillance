# Experiments Suite

Every analytical stage lives in its own isolated Python folder with `EXPERIMENT.md`, `config.json`, `run.py` (`--dry-run` / `--live`), and `results/metrics.json`.

| Experiment | Description | Offline Verification |
|---|---|---|
| `exp_01_prevalence_trends` | Primary Prevalence and 2010-2026 BioProject-Clustered Trends | `python experiments/exp_01_prevalence_trends/run.py --dry-run` |
| `exp_02_robustness_sampling` | Model/Definition Ablations, GBD Burden Weighting and Travel-Origin Corrections | `python experiments/exp_02_robustness_sampling/run.py --dry-run` |
| `exp_03_phylogeny_plasmids` | Core-Genome ML Phylogeny, GenoTyphi Lineages and Plasmid Replicons | `python experiments/exp_03_phylogeny_plasmids/run.py --dry-run` |
| `exp_04_concordance_validation` | Laboratory Phenotype Validation and Three-Platform Annotation Concordance | `python experiments/exp_04_concordance_validation/run.py --dry-run` |
| `exp_05_ena_pilot` | Independent ENA-Only Assembly Pilot and Geographic Standardisation | `python experiments/exp_05_ena_pilot/run.py --dry-run` |

Run the full suite verification:
```bash
python experiments/run_all.py --dry-run
```
