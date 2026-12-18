<div align="center">

# Genotypic Antimicrobial Resistance in 21,163 Public *Salmonella* Typhi Genomes (2010–2026)

**ESBL/AmpC genotypes doubled in burden-weighted global prevalence (13.1% vs 6.5% crude) and rose 20%/year through 2026, while *bla*<sub>NDM-5</sub> emerged independently on H58 subclade 4.3.1.1 carrying IncX3 + IncFIB(K)—distinct from Pakistani XDR (4.3.1.1.P1 / IncY).**

<img src="figures/Fig10_phylo_ndm_xdr.png" width="820" alt="CT18-rooted core-genome maximum-likelihood phylogeny of 98 S. Typhi assemblies showing blaNDM-5 on H58 4.3.1.1 with IncX3 (30/32) and IncFIB(K), XDR on 4.3.1.1.P1 with IncY (37/50), and non-XDR ESBL on 4.3.1.2 with IncFIB(K) (10/15)." />

<p>
  <a href="report/typhi_amr_arxiv.pdf"><img src="https://img.shields.io/badge/Paper-PDF-1E3A5F?style=flat-square" alt="Paper PDF"></a>
  <a href="results/summary_master.json"><img src="https://img.shields.io/badge/Results-summary__master.json-0F766E?style=flat-square" alt="Results JSON"></a>
  <a href="results/tables/"><img src="https://img.shields.io/badge/Tables-37%20CSVs-0D9488?style=flat-square" alt="Result Tables"></a>
  <a href="experiments/README.md"><img src="https://img.shields.io/badge/Experiments-5%20Verified%20Stages-1D4ED8?style=flat-square" alt="Experiments"></a>
  <a href="https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Salmonella/"><img src="https://img.shields.io/badge/Data-PDG000000002.4271-C2410C?style=flat-square" alt="NCBI Pathogen Detection"></a>
  <img src="https://img.shields.io/badge/Python-3.11+-64748B?style=flat-square" alt="Python 3.11+">
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-0F766E?style=flat-square" alt="MIT License"></a>
</p>

</div>

---

## Overview

Public genomic repositories now contain more than 21,000 *Salmonella enterica* serovar Typhi assemblies, yet the largest consolidated global AMR analysis ([Carey et al., 2023](https://doi.org/10.7554/elife.85867)) ends around 2020. Using a pinned NCBI Pathogen Detection release (`PDG000000002.4271`; **21,163** primary genomes, **99.96%** passing *S.* Typhi assembly QC, **7,374** newly available 2021–2026 genomes absent from GTGC), this repository provides reproducible code, tables, and phylogenomic analyses for regional AMR trends, sampling-bias corrections, plasmid architecture, and cross-platform validation.

- **Burden-weighted resistance is substantially higher than crude public counts:** Crude prevalences were **66.1%** CipNS, **23.0%** MDR, **13.3%** CipR, **6.5%** ESBL/AmpC, **3.7%** XDR, **0.9%** AziR, and **0.2%** carbapenemase; weighting endemic regions ($n=6{,}290$) by GBD 2017 typhoid incidence ([Stanaway et al., 2019](https://doi.org/10.1016/s1473-3099(18)30685-6)) raised CipNS to **77.6%** (76.5–78.7), CipR to **21.2%** (19.8–22.6), and doubled ESBL to **13.1%** (12.0–14.3).
- **ESBL/AmpC is the most robust upward global trend:** Annual odds rose **20%/year** (OR **1.20**, 95% CI 1.13–1.27, $q<0.001$; $n=14{,}538$, 214 BioProject clusters) and held across all six model specifications, 14 genotype-definition ablations, post-emergence 2016–2026 models (**1.16**, 1.09–1.24), AMRFinderPlus v4.2.5-locked subsets (**1.23**, 1.14–1.33), travel-origin reassignment (**1.34**, 1.13–1.58), and GBD burden weighting (**1.48**, 1.16–1.89).
- **Independent emergence of *bla*<sub>NDM-5</sub> on 4.3.1.1 / IncX3:** All **36/36** primary carbapenemase-positive assemblies passed QC (4.89–5.19 Mb, 3–148 contigs; 31 from India in 2022–2025, 28 from `PRJEB88734`). Core-genome ML phylogeny (`SKA2` + `IQ-TREE 2`), `Mykrobe` GenoTyphi typing, and `ABRicate` PlasmidFinder ($n=98$) showed **31/32** *bla*<sub>NDM</sub> isolates belong to H58 **4.3.1.1** carrying **IncX3** (**30/32**) + **IncFIB(K)**—distinct from Pakistani XDR (**4.3.1.1.P1**, **50/50**; **IncY** in **37/50**) and non-XDR ESBL (**4.3.1.2**, **10/15**; **IncFIB(K)**).
- **Forensic breakpoint & platform pitfalls:** Against BV-BRC laboratory AST ($n=166	ext{--}172$), sensitivity was **94.9–100%** across ampicillin, chloramphenicol, trimethoprim–sulfamethoxazole, and ciprofloxacin; lower ciprofloxacin specificity (**79.5%**) reflected **5/6** susceptible *gyrB* S464F isolates collected in 2000–2009 prior to the 2012 CLSI breakpoint revision ([Balaji et al., 2014](https://doi.org/10.4103/0255-0857.129804)). AMRFinderPlus agreed closely with GTGC/Pathogenwatch ($n=4{,}164$; **$\kappa=0.975	ext{--}1.000$**) and BV-BRC acquired genes ($n=1{,}136$; **96.95%**, **$\kappa=0.920$**), whereas BV-BRC mislabelled *qnrS* under *qnrB* (**$\kappa=0.037$**) and failed on QRDR mutations (**$\kappa=-0.078$**).
- **Honest null & sampling caveats:** MDR was flat globally (OR **0.99**, 0.92–1.06); an apparent azithromycin trend appeared only without BioProject clustering; and carbapenemase carriage cannot be separated from Indian targeted surveillance.

## The problem

Typhoid fever treatment has been successively undermined by H58 MDR ([Wong et al., 2015](https://doi.org/10.1038/ng.3281)), fluoroquinolone-resistant subclades ([Pham Thanh et al., 2016](https://doi.org/10.7554/elife.14003)), Pakistani XDR *S.* Typhi ([Klemm et al., 2018](https://doi.org/10.1128/mbio.00105-18); [da Silva et al., 2022](https://doi.org/10.1016/s2666-5247(22)00093-3)), azithromycin-resistant *acrB* R717 mutants ([Ahsan & Rahman, 2019](https://doi.org/10.1089/mdr.2018.0109)), and now *bla*<sub>NDM-5</sub> carbapenemases ([Nizamuddin et al., 2023](https://doi.org/10.3201/eid2911.230499); [Thirumoorthy et al., 2025](https://doi.org/10.3389/fmicb.2025.1685068); [Simon et al., 2025](https://doi.org/10.3201/eid3112.251234); [Guo et al., 2026](https://doi.org/10.2147/IDR.S581658)). Secondary analyses of public genomes routinely suffer from unclustered standard errors, convenience-sampling bias (62.8% non-endemic travel isolates), circular computational phenotypes in BV-BRC, and discordant database annotations ([Doyle et al., 2020](https://doi.org/10.1099/mgen.0.000335); [Papp & Solymosi, 2022](https://doi.org/10.3390/antibiotics11030339)).

## Architecture

<div align="center">
  <img src="figures/Fig0_flow.png" width="880" alt="Study design linking the primary 21,163-genome NCBI Pathogen Detection release to prevalence/trend modeling, ablations, core-genome phylogeny/plasmid typing, BV-BRC laboratory phenotype validation, three-platform concordance, and the independent 257-genome ENA pilot." />
</div>

## Design

| Dimension | Specification |
|---|---|
| **Primary dataset** | NCBI Pathogen Detection `PDG000000002.4271` ($n=21{,}163$ deduplicated *S.* Typhi; 99.96% QC pass) |
| **Trend modeling** | Binomial GLM (2010–2026, $n=14{,}538$) with BioProject-clustered SEs (214 clusters) & BH FDR |
| **Robustness suite** | 6 model specs, 14 genotype definitions, post-emergence 2016–2026, AMRFinderPlus v4.2.5-locked, GBD 2017 weighting, travel-origin reassignment |
| **Phylogeny & plasmids** | 98 NCBI assemblies (`data/ndm_xdr_manifest.csv`): `SKA2` + `IQ-TREE 2` (`GTR+G`, 1,000 UFBoot), `Mykrobe` GenoTyphi, `ABRicate` PlasmidFinder |
| **Validation** | BV-BRC Laboratory Method AST ($n=166	ext{--}172$); BV-BRC `sp_gene` ($n=1{,}136$); GTGC/Pathogenwatch ($n=4{,}164$); ENA-only pilot ($n=257$, `data/pilot_runs_stratified.txt`) |

## Results

### Global prevalence (crude vs GBD 2017 burden-weighted) and 2010–2026 trends

| Marker | Crude % (95% CI) | GBD-Weighted % (95% CI) | Primary OR/yr (95% CI) | Post-Emergence 2016–2026 OR/yr | GBD-Weighted OR/yr |
|---|---:|---:|---:|---:|---:|
| **CipNS** | 66.1 (65.5–66.8) | **77.6 (76.5–78.7)** | 1.08 (0.97–1.20) | — | 0.95 (0.82–1.09) |
| **MDR** | 23.0 (22.4–23.6) | **27.6 (26.3–29.0)** | 0.99 (0.92–1.06) | — | 0.92 (0.80–1.06) |
| **CipR** | 13.3 (12.9–13.8) | **21.2 (19.8–22.6)** | **1.09 (1.04–1.14)** | **1.08 (1.02–1.15)** | **1.25 (1.07–1.44)** |
| **ESBL/AmpC** | 6.5 (6.2–6.9) | **13.1 (12.0–14.3)** | **1.20 (1.13–1.27)** | **1.16 (1.09–1.24)** | **1.48 (1.16–1.89)** |
| **XDR** | 3.7 (3.5–4.0) | 3.2 (2.5–3.8) | **1.12 (1.06–1.19)** | **1.07 (1.01–1.13)** | 1.11 (0.99–1.25) |
| **AziR** | 0.9 (0.8–1.0) | 1.5 (1.1–1.9) | 1.11 (0.96–1.29) | — | 0.97 (0.84–1.11) |
| **Carbapenemase** | 0.2 (0.1–0.2) | 1.0 (0.7–1.4) | 1.59 (1.24–2.04)* | Regional (India 2022–2025) | 3.19 (1.29–7.89)* |

### Lineage and plasmid architecture ($n=98$ assemblies)

| Resistance Group | $n$ | GenoTyphi Lineage | Dominant Plasmid Replicon(s) | Contig Co-Localization |
|---|---:|---|---|---|
| **Carbapenemase (*bla*<sub>NDM</sub>)** | 32 | **4.3.1.1 (31/32, 96.9%)**; 4.3.1.2 (1/32) | **IncX3\_1 (30/32, 93.8%)**; IncFIB(K)+IncX3 (29/32) | *bla*<sub>NDM-5</sub> on IncX3\_1 (3); *bla*<sub>CTX-M-15</sub> on IncFIB(K) (3) |
| **XDR (stratified 2016–2026)** | 50 | **4.3.1.1.P1 (50/50, 100%)** | **IncY\_1 (37/50, 74.0%)**; none (11/50) | *bla*<sub>CTX-M-15</sub> on IncY\_1 (1) |
| **Non-XDR ESBL** | 15 | **4.3.1.2 (10/15, 66.7%)**; 4.3.1.1.P1 (5/15) | **IncFIB(K)+IncFIB(pHCM2)+IncX10+IncX1** (8/15) | *bla*<sub>CTX-M-15</sub> on IncFIB(K) |

### Three-platform annotation concordance

| Comparison | Genomes | Agreement (%) | Cohen's $\kappa$ | Key Discrepancy |
|---|---:|---:|---:|---|
| **AMRFinderPlus vs GTGC/Pathogenwatch** | **4,164** | **99.40–100.0** | **0.975–1.000** | Newer `dfrA` alleles in AMRFinderPlus |
| **AMRFinderPlus vs BV-BRC (acquired genes)** | **1,136** | **96.95** | **0.920** | `qnrS` mislabelled as `qnrB` ($\kappa=0.037$); `sul1`/`dfrA` gaps |
| **AMRFinderPlus vs BV-BRC (QRDR mutations)** | **1,136** | 64.17 | **$-0.078$** | Generic `sp_gene` mutant calls unreliable at scale |

Every number above is read directly from [results/summary_master.json](results/summary_master.json) and [results/tables/](results/tables/).

## Reproduce

```bash
git clone https://github.com/astral-fate/typhi-amr-surveillance.git
cd typhi-amr-surveillance
python -m venv .venv && source .venv/bin/activate   # Windows: .venv\Scriptsctivate
pip install -r requirements.txt
python experiments/run_all.py --dry-run            # offline verification of all 5 stages & tables
```

### Environment variables

| Variable | Used for | Where to get it |
|---|---|---|
| `SEMANTIC_SCHOLAR_API_KEY` | Optional: DOI verification (`src/analysis/18_verify_references_s2.py`) | [Semantic Scholar API](https://www.semanticscholar.org/product/api) |

*(All core genomic, phylogenetic, concordance, and statistical analyses require **zero** paid API keys. Large raw NCBI Pathogen Detection dumps and FASTA assemblies are excluded from git and downloaded directly from public NCBI/BV-BRC/Zenodo endpoints.)*

### Pipeline stages

1. **Primary prevalence & trends:** `python experiments/exp_01_prevalence_trends/run.py --dry-run`
2. **Robustness & GBD weighting:** `python experiments/exp_02_robustness_sampling/run.py --dry-run`
3. **Phylogeny, GenoTyphi & plasmids (Docker):** `python experiments/exp_03_phylogeny_plasmids/run.py --dry-run`
4. **Phenotype & 3-platform concordance:** `python experiments/exp_04_concordance_validation/run.py --dry-run`
5. **Independent ENA-only pilot (Docker):** `python experiments/exp_05_ena_pilot/run.py --dry-run`

## Repository layout

```text
typhi-amr-surveillance/
├── README.md                  # Project overview, verified results & reproduction guide
├── LICENSE                    # MIT license
├── requirements.txt           # Python dependencies
├── .env.example               # Optional environment variable names only
├── data/                      # Versioned accession manifests (pilot_runs_stratified.txt, ndm_xdr_manifest.csv)
├── src/
│   ├── data/                  # Genotype rules, UN M49 regions, PD & BV-BRC loaders
│   ├── analysis/              # Prevalence, trends, ablations, GBD weighting, phylogeny, concordance, audits
│   ├── figures/               # Matplotlib style, Fig10 phylogeny plotter & SJMMS builder
│   └── pilot/                 # Resumable Docker ENA assembly + AMRFinderPlus pipeline
├── experiments/               # 5 isolated Python experiment stages + harness/eval_core.py + run_all.py
├── results/
│   ├── summary_master.json    # Single source of truth for headline numbers
│   ├── tables/                # All 37 verified CSV tables (T1–T13, S1–S32)
│   └── phylo/                 # IQ-TREE 2 ML Newick tree (typhi_ml.treefile)
├── figures/                   # Generated publication figures (Fig0–Fig10, PDF + PNG)
└── report/                    # LaTeX manuscript (main.tex, references.bib, PDF) & SJMMS submission docs
```

## Scope and limitations

Public genomes remain convenience samples skewed toward high-income travel surveillance; regional models with fewer than 20 BioProjects are exploratory; BV-BRC laboratory AST records lack MIC and breakpoint-standard metadata; phylogeny and plasmid replicon typing cover 98 targeted assemblies plus 4,164 GTGC-linked lineages; and the ENA-only pilot reported here uses 257 in-window genomes.

## Disclosure

An AI assistant was used to help write analysis scripts and edit prose. All statistical models, phylogenetic outputs, tables, and numbers were verified directly against the underlying files in `results/`.

## Citation

```bibtex
@misc{eldin2026typhiamr,
  title={Genotypic antimicrobial resistance in 21,163 public Salmonella Typhi genomes, 2010--2026: regional trends, robustness analyses and validation against laboratory phenotypes},
  author={Emad Eldin, Fatimah},
  year={2026},
  url={https://github.com/astral-fate/typhi-amr-surveillance}
}
```

## License

Code is released under the [MIT License](LICENSE). Primary genome assemblies and metadata remain under their respective public NCBI, BV-BRC, ENA, and Zenodo terms.
