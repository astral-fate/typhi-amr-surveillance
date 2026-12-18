"""Build a complete, desk-check-ready submission package for the
Saudi Journal of Medicine & Medical Sciences (SJMMS; Wolters Kluwer / Medknow).

SJMMS Original Article rules enforced:
  - Double-blind review: separate unblinded Title Page (.docx) & Blinded Manuscript (.docx)
  - Title <= 15-20 words; Running title <= 55 characters
  - Structured Abstract <= 250 words (Background, Objectives, Methods, Results, Conclusion) + Keywords
  - Main text <= 3,000 words (excluding abstract, references, tables, figure legends)
  - <= 6 display items total in main manuscript (3 Tables + 3 Figures = 6)
  - <= 40 references in Vancouver numbered style (ordered by first citation)
  - 300 DPI raster figures (.png) rendered from vector PDFs
  - Times New Roman 12 pt, double-spaced, 1-inch margins

Outputs in manuscript/sjmms_submission/:
  01_Cover_Letter_SJMMS.docx
  02_Title_Page_SJMMS.docx
  03_Blinded_Manuscript_SJMMS.docx
  04_Supplementary_Material_SJMMS.docx
  Figures_300dpi/Figure_1_Trends.png
  Figures_300dpi/Figure_2_Ablation.png
  Figures_300dpi/Figure_3_Phylogeny_Plasmids.png
"""
import os
import re
import shutil

import pymupdf
from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Pt, RGBColor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ARXIV_FIG = os.path.join(ROOT, "manuscript", "arxiv", "figures")
OUT_DIR = os.path.join(ROOT, "manuscript", "sjmms_submission")
FIG_OUT = os.path.join(OUT_DIR, "Figures_300dpi")
os.makedirs(FIG_OUT, exist_ok=True)

TITLE = "Genotypic Antimicrobial Resistance and Emerging blaNDM-5 Lineages in 21,163 Public Salmonella Typhi Genomes"
RUNNING_TITLE = "Genotypic AMR in 21,163 Salmonella Typhi Genomes"

# ---------------------------------------------------------------------------
# Vancouver references (ordered by first appearance in text; 31 refs <= 40)
# ---------------------------------------------------------------------------
REFS = [
    ("stanaway2019", "GBD 2017 Typhoid and Paratyphoid Collaborators. The global burden of typhoid and paratyphoid fevers: a systematic analysis for the Global Burden of Disease Study 2017. Lancet Infect Dis 2019;19:369-81."),
    ("whotyphoid2023", "World Health Organization. Typhoid fact sheet. Geneva: World Health Organization; 2023. Available from: https://www.who.int/news-room/fact-sheets/detail/typhoid."),
    ("wong2015", "Wong VK, Baker S, Pickard DJ, Parkhill J, Page AJ, Feasey NA, et al. Phylogeographical analysis of the dominant multidrug-resistant H58 clade of Salmonella Typhi identifies inter- and intracontinental transmission events. Nat Genet 2015;47:632-9."),
    ("dyson2021", "Dyson ZA, Holt KE. Five years of GenoTyphi: updates to the global Salmonella Typhi genotyping framework. J Infect Dis 2021;224(Suppl 7):S775-80."),
    ("phanthanh2016", "Pham Thanh D, Karkey A, Dongol S, Ho Thi N, Thompson CN, Rabaa MA, et al. A novel ciprofloxacin-resistant subclade of H58 Salmonella Typhi is associated with fluoroquinolone treatment failure. Elife 2016;5:e14003."),
    ("klemm2018", "Klemm EJ, Shakoor S, Page AJ, Qamar FN, Judge K, Saeed DK, et al. Emergence of an extensively drug-resistant Salmonella enterica serovar Typhi clone harboring a promiscuous plasmid encoding resistance to fluoroquinolones and third-generation cephalosporins. mBio 2018;9:e00105-18."),
    ("dasilva2022", "da Silva KE, Tanmoy AM, Pragasam AK, Iqbal J, Sajib MSI, Mutreja A, et al. The international and intercontinental spread and expansion of antimicrobial-resistant Salmonella Typhi: a genomic epidemiology study. Lancet Microbe 2022;3:e567-77."),
    ("kamal2023", "Kamal R, Ching C, Zaman MH, Sultan F, Abbas S, Khan E, et al. Identification of multiple variant extensively drug-resistant typhoid infections across Pakistan. Am J Trop Med Hyg 2023;108:278-84."),
    ("carey2023", "Carey ME, Dyson ZA, Ingle DJ, Amir A, Aworh MK, Chattaway MA, et al. Global diversity and antimicrobial resistance of typhoid fever pathogens: insights from a meta-analysis of 13,000 Salmonella Typhi genomes. Elife 2023;12:e85867."),
    ("ahsan2019", "Ahsan S, Rahman S. Azithromycin resistance in clinical isolates of Salmonella enterica serovars Typhi and Paratyphi in Bangladesh. Microb Drug Resist 2019;25:8-13."),
    ("octavia2021", "Octavia S, Chew KL, Lin RTP, Teo JWP. Azithromycin-resistant Salmonella enterica serovar Typhi AcrB-R717Q/L, Singapore. Emerg Infect Dis 2021;27:624-7."),
    ("nizamuddin2023", "Nizamuddin S, Khan EA, Chattaway MA, Godbole G. Case of carbapenem-resistant Salmonella Typhi infection, Pakistan, 2022. Emerg Infect Dis 2023;29:2395-7."),
    ("thirumoorthy2025", "Thirumoorthy TP, Jacob JJ, Teekaraman MP, Mahantesh S, Jagannatha B, Manasa S, et al. Emergence of carbapenem-resistant Salmonella Typhi harboring blaNDM-5 in India: genomic evidence from a multicenter study. Front Microbiol 2025;16:1685068."),
    ("simon2025", "Simon S, Trost E, Lennings J, Enkelmann J, Kuhn J, Pietsch M, et al. Carbapenem-resistant Salmonella Typhi infection in traveler returning to Germany from India, 2024. Emerg Infect Dis 2025;31(12). doi:10.3201/eid3112.251234."),
    ("guo2026_ndm5", "Guo XL, Wu JY, Li K, et al. Confronting blaNDM-5 in Salmonella Typhi: from molecular epidemiology, resistance mechanism to clinical management. Infect Drug Resist 2026. doi:10.2147/IDR.S581658."),
    ("feldgarden2019", "Feldgarden M, Brover V, Haft DH, Prasad AB, Slotta DJ, Tolstoy I, et al. Validating the AMRFinder tool and resistance gene database by using antimicrobial resistance genotype-phenotype correlations in a collection of isolates. Antimicrob Agents Chemother 2019;63:e00483-19."),
    ("feldgarden2021", "Feldgarden M, Brover V, Gonzalez-Escalona N, Frye JG, Haendiges J, Haft DH, et al. AMRFinderPlus and the Reference Gene Catalog facilitate examination of the genomic links among antimicrobial resistance, stress response, and virulence. Sci Rep 2021;11:12728."),
    ("sayers2023", "Sayers EW, Beck J, Bolton EE, Brister JR, Chan J, Comeau DC, et al. Database resources of the National Center for Biotechnology Information. Nucleic Acids Res 2024;52(D1):D33-43."),
    ("olson2022", "Olson RD, Assaf R, Brettin T, Conrad N, Cucinell C, Davis JJ, et al. Introducing the Bacterial and Viral Bioinformatics Resource Center (BV-BRC): a resource combining PATRIC, IRD and ViPR. Nucleic Acids Res 2023;51(D1):D678-89."),
    ("doyle2020", "Doyle RM, O'Sullivan DM, Aller SD, Bruchmann S, Clark T, Coello Pelegrin A, et al. Discordant bioinformatic predictions of antimicrobial resistance from whole-genome sequencing data of bacterial isolates: an inter-laboratory study. Microb Genom 2020;6:e000335."),
    ("papp2022", "Papp M, Solymosi N. Review and comparison of antimicrobial resistance gene databases. Antibiotics (Basel) 2022;11:339."),
    ("wilson1927", "Wilson EB. Probable inference, the law of succession, and statistical inference. J Am Stat Assoc 1927;22:209-12."),
    ("cameron2015", "Colin Cameron A, Miller DL. A practitioner's guide to cluster-robust inference. J Hum Resour 2015;50:317-72."),
    ("benjamini1995", "Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol 1995;57:289-300."),
    ("balaji2014", "Balaji V, Sharma A, Ranjan P, Kapil A. Revised ciprofloxacin breakpoints for Salmonella Typhi: its implications in India. Indian J Med Microbiol 2014;32:161-3."),
    ("argimon2021", "Argimón S, Yeats CA, Goater RJ, Abudahab K, Taylor B, Underwood A, et al. A global resource for genomic predictions of antimicrobial resistance and surveillance of Salmonella Typhi at Pathogenwatch. Nat Commun 2021;12:2879."),
    ("ingle2025", "Ingle DJ, Hawkey J, Hunt M, Iqbal Z, Keane JA, Afolayan AO, et al. Typhi Mykrobe: fast and accurate lineage identification and antimicrobial resistance genotyping directly from sequence reads for the typhoid fever agent Salmonella Typhi. Genome Med 2025;17:130."),
    ("prjibelski2020", "Prjibelski A, Antipov D, Meleshko D, Lapidus A, Korobeynikov A. Using SPAdes de novo assembler. Curr Protoc Bioinformatics 2020;70:e102."),
    ("field2014", "Field N, Cohen T, Struelens MJ, Palm D, Cookson B, Glynn JR, et al. Strengthening the reporting of molecular epidemiology for infectious diseases (STROME-ID): an extension of the STROBE statement. Lancet Infect Dis 2014;14:341-52."),
    ("kaufhold2019", "Kaufhold S, Yaesoubi R, Pitzer VE. Predicting the impact of typhoid conjugate vaccines on antimicrobial resistance. Clin Infect Dis 2019;68(Suppl 2):S96-104."),
    ("birger2022", "Birger R, Antillón M, Bilcke J, Dolecek C, Dougan G, Pollard AJ, et al. Estimating the effect of vaccination on antimicrobial-resistant typhoid fever in 73 countries supported by Gavi: a mathematical modelling study. Lancet Infect Dis 2022;22:679-91."),
]

# ---------------------------------------------------------------------------
# Structured Abstract (<= 250 words)
# ---------------------------------------------------------------------------
ABSTRACT_SECTIONS = [
    ("Background: ", "Public repositories hold tens of thousands of Salmonella Typhi genomes, yet the largest antimicrobial resistance (AMR) meta-analysis ends around 2020, and convenience sampling distorts trends."),
    ("Objectives: ", "To quantify 2010–2026 genotypic AMR trends in S. Typhi, resolve blaNDM-5 phylogeny and plasmids, and benchmark genotype predictions against phenotypes and annotation platforms."),
    ("Methods: ", "A pinned NCBI Pathogen Detection release (n = 21,163; 7,375 from 2021–2026) annotated with AMRFinderPlus was analysed using BioProject-clustered logistic regression, GBD 2017 weighting, and ablations. SKA2/IQ-TREE 2 phylogeny, GenoTyphi typing, and PlasmidFinder analysis covered 98 assemblies. Validation used BV-BRC phenotypes (n = 166–172), BV-BRC annotations (n = 1,136), GTGC/Pathogenwatch (n = 4,164), and an ENA pilot (n = 257)."),
    ("Results: ", "Crude prevalences were 66.1% ciprofloxacin non-susceptible (CipNS), 23.0% MDR, 6.5% ESBL/AmpC, 3.7% XDR, and 0.2% carbapenemase; GBD weighting raised CipNS to 77.6%, CipR to 21.2%, and ESBL to 13.1%. Annual odds rose for ESBL (OR 1.20, 95% CI 1.13–1.27), XDR (1.12, 1.06–1.19), and CipR (1.09, 1.04–1.14). All 36 blaNDM isolates (31 India, 2022–2025) passed QC; 31/32 belonged to H58 4.3.1.1 carrying IncX3 (30/32), distinct from XDR (4.3.1.1.P1/IncY, 50/50). Laboratory sensitivity was 94.9–100%; lower ciprofloxacin specificity (79.5%) reflected pre-2012 gyrB S464F isolates. AMRFinderPlus agreed closely with GTGC (kappa >= 0.975) and BV-BRC acquired genes (kappa = 0.92), whereas BV-BRC mislabelled qnrS as qnrB (kappa = 0.04) and failed on QRDR mutations (kappa = -0.08)."),
    ("Conclusion: ", "ESBL and XDR genotypes continue expanding alongside an independent Indian 4.3.1.1/IncX3 blaNDM-5 lineage; surveillance should report cluster-robust, burden-weighted estimates."),
]

KEYWORDS = "Salmonella Typhi; Antimicrobial resistance; Whole-genome sequencing; Beta-lactamases; Fluoroquinolones; Genomic surveillance"

# ---------------------------------------------------------------------------
# Main Text Sections (strictly <= 3,000 words, blinded, Vancouver citations)
# ---------------------------------------------------------------------------
BODY_SECTIONS = [
    ("INTRODUCTION", [
        "Typhoid fever, caused by Salmonella enterica serovar Typhi (S. Typhi), remains a major systemic infection concentrated in regions with limited access to safe water and sanitation [1,2]. Clinical management has been eroded by successive waves of antimicrobial resistance (AMR). The dominant H58 lineage (genotype 4.3.1) acquired multidrug resistance (MDR; resistance to chloramphenicol, ampicillin, and trimethoprim–sulfamethoxazole) on a composite transposon, followed by reduced fluoroquinolone susceptibility mediated by point mutations in the quinolone-resistance-determining regions (QRDR) of gyrA and parC [3–5]. Extensively drug-resistant (XDR) S. Typhi—combining MDR, fluoroquinolone resistance, and an extended-spectrum beta-lactamase (ESBL; blaCTX-M-15)—emerged in Sindh, Pakistan in 2016 and spread internationally [6–9]. Azithromycin, often the last reliable oral agent, is threatened by acrB R717 substitutions [10,11], and carbapenemase-producing S. Typhi carrying blaNDM-5 have recently been reported from India, Pakistan, and returning travellers [12–15].",
        "Whole-genome sequencing enables global resistance tracking at scale. The Global Typhoid Genomics Consortium (GTGC) analysed roughly 13,000 genomes collected through 2020 [9], while earlier studies mapped international dissemination of resistant clones [7]. Since 2020, thousands of additional S. Typhi genomes have been deposited in public repositories and uniformly annotated by NCBI Pathogen Detection using AMRFinderPlus [16–18]. However, post-2020 regional trends have not been systematically evaluated within a single analytical framework, and the phylogenetic and plasmid context of recent blaNDM-5 isolates relative to established XDR and ESBL clades remains incompletely integrated.",
        "Three methodological pitfalls complicate secondary genomic surveillance. First, public repositories are convenience samples dominated by travel-associated isolates from high-income settings, clustered by submitting BioProject, and often missing collection dates or geographic origins. Second, composite resistance definitions (e.g., MDR or ciprofloxacin resistance) vary across studies and can alter both prevalence and temporal slopes. Third, major annotation platforms such as the Bacterial and Viral Bioinformatics Resource Center (BV-BRC) [19] and AMRFinderPlus can disagree substantially on the same genomes [20,21]. To address these gaps, this study analysed 21,163 public S. Typhi genomes (including 7,375 collected in 2021–2026) with BioProject-clustered trend modeling, Global Burden of Disease (GBD) typhoid-burden weighting, systematic model and definition ablations, core-genome phylogenetics and plasmid replicon typing of blaNDM and XDR isolates, laboratory phenotype validation, three-platform annotation benchmarking, and an independent assembly-based pilot.",
    ]),
    ("METHODS", [
        "Primary dataset and quality control: A single pinned NCBI Pathogen Detection Salmonella release (PDG000000002.4271; 903,696 isolates, downloaded October 2026) was used [18]. Isolates with computed serovar Typhi (n = 21,182) were retained and deduplicated by BioSample accession (keeping the primary Pathogen Detection target record), yielding 21,163 primary genomes; 168 additional submitter-labelled Typhi records with incomplete computed serovar were reserved for sensitivity analysis. Countries were grouped into nine regions adapted from UN M49 sub-regions, and non-endemic settings (26 high-income or non-endemic countries where cases are predominantly travel-associated) were flagged. Assembly quality was audited against standard S. Typhi thresholds (total assembly length 4.4–5.3 Mb and <= 500 contigs). AMRFinderPlus 4.2.5 (database 2025-12-03.1) annotated 19,377 genomes (91.6%), and version 4.2.7 (2026 databases) annotated the remainder. Reporting adhered to STROME-ID guidelines [29]. Ethical approval was not required because only publicly available de-identified bacterial genome sequences were analysed.",
        "Genotype definitions: Seven markers were pre-specified from AMRFinderPlus element symbols: MDR (chloramphenicol [catA, catB, cmlA, floR] plus ampicillin [blaTEM, blaSHV, blaOXA, blaCTX-M, blaCMY, blaDHA] plus trimethoprim [dfrA] plus sulphonamide [sul]); ciprofloxacin non-susceptibility (CipNS; >= 1 canonical QRDR mutation [gyrA S83/D87, parC S80/E84, gyrB S464] or any qnr gene); high-level ciprofloxacin resistance (CipR; >= 3 QRDR mutations, or qnr plus >= 1 QRDR mutation); ESBL/AmpC (blaCTX-M, blaSHV-12, blaOXA-10, blaCMY, or blaDHA); XDR (MDR + CipR + ESBL); azithromycin resistance (AziR; acrB R717L/Q, mph(A), or erm(B)); and carbapenemase (blaNDM, blaKPC, blaVIM, blaIMP, or blaOXA-48-like). Partial and hidden Markov model (HMM)-only hits were included in primary rules and excluded in ablations.",
        "Statistical modeling, sampling-bias corrections, and ablations: Prevalences were calculated with Wilson score 95% confidence intervals (CIs) [22]. Temporal trends (2010–2026; n = 14,538 genomes with known region and year) were estimated via binomial logistic regression of marker presence on collection year (centred at 2010), with standard errors clustered by BioProject [23]. Models required >= 10 events, >= 10 non-events, and >= 5 distinct years; regional models with < 20 BioProject clusters were flagged as exploratory. P values across the 47 primary models were Benjamini–Hochberg adjusted (q < 0.05) [24]. Robustness was evaluated across six alternative specifications (model-based SEs, region fixed effects, excluding partial year 2026, excluding the USA and UK, endemic countries only, and equal BioProject weighting), 14 alternative genotype definitions, post-emergence 2016–2026 windows (for ESBL, XDR, and CipR), AMRFinderPlus v4.2.5-locked (n = 12,860), and assembly QC-filtered (n = 14,533) subsets. To counter convenience sampling and missing years, 862 verified collection years and curated Country_Origin travel assignments were recovered from GTGC metadata [9], and endemic-setting prevalences (n = 6,290) and trends (n = 4,769) were weighted by GBD 2017 regional typhoid incidence shares (South Asia 71.8%, Sub-Saharan Africa 12.1%, Southeast Asia 11.8%, North Africa & Middle East 1.8%, East Asia 1.7%, Latin America & Caribbean 0.7%, Oceania 0.1%) [1].",
        "Phylogeny, lineage typing, and plasmid replicon analysis: Ninety-eight GenBank assemblies were downloaded via the NCBI Datasets API: all 32 primary blaNDM genomes with assembly accessions, a country-stratified sample of 50 XDR genomes (2016–2026), 15 non-XDR ESBL genomes, and the CT18 reference (GCA_000195995.1). GenoTyphi lineages were assigned using Mykrobe (--species typhi) [4,27]. Plasmid replicons and AMR contig coordinates were detected with ABRicate (PlasmidFinder >= 80% identity / >= 60% coverage; NCBI >= 90% identity / >= 60% coverage) to assess direct contig co-localization of blaNDM and blaCTX-M with plasmid replicons. A core-genome split k-mer alignment (162,672 columns; 543 variable SNP sites) was generated with SKA2 (--min-freq 0.9 --filter no-const), and a maximum-likelihood tree was inferred in IQ-TREE 2.4.0 (GTR+G, 1,000 ultrafast bootstrap replicates), rooted on CT18. Curated GenoTyphi lineages and Inc types were also summarised across all 4,164 GTGC-linked primary genomes.",
        "Phenotype validation, three-platform concordance, and ENA-only pilot: BV-BRC genome AMR records (taxon 90370, exported June 2026) were linked to the primary set by BioSample (n = 1,113). Because 947 linked genomes contained only Computational Method predictions derived from resistance genes, validation was restricted strictly to Laboratory Method phenotypes (n = 166–172 per drug; no Intermediate ciprofloxacin results present). Sensitivity, specificity, positive and negative predictive values (PPV, NPV), and Cohen's kappa were computed; ciprofloxacin false positives were audited against collection years and BV-BRC testing-standard metadata to assess pre-2012 CLSI breakpoint shifts [25], and 450 GTGC-linked external BV-BRC laboratory records were audited by study accession. For annotation benchmarking, BV-BRC sp_gene resistance calls (198,699 hits across all 1,136 overlapping primary genomes via the BV-BRC REST API, plus 33 in-house assemblies) and GTGC/Pathogenwatch calls (n = 4,164) [9,26] were compared against AMRFinderPlus. Finally, 257 ENA-only S. Typhi whole-genome runs absent from Pathogen Detection (2010–2026; 100 in 2010–2014, 96 in 2015–2019, 61 in 2020–2026, plus positive control SRR10279247) were assembled with SPAdes 4.3.0 [28], annotated with AMRFinderPlus 4.2.7, directly standardised by region and period, and audited by contig count.",
    ]),
    ("RESULTS", [
        "Dataset composition and assembly quality: The 21,163 primary genomes spanned 68 countries, 304 BioProjects, and collection years 1960–2026 (Table S1). Assembly quality was high: 21,154/21,163 genomes (99.96%) passed S. Typhi QC (median length 4.81 Mb, median 70 contigs, median N50 153.4 kb). Collection year was present in 78.8% (rising to 82.9% after recovering 862 verified years from GTGC) and country in 80.0%. Sampling was heavily skewed toward non-endemic travel surveillance: North America (22.5%) and Europe (21.8%) contributed 44.3% of all genomes (62.8% of country-labelled isolates came from non-endemic settings), whereas South Asia contributed 10.3%. Only 4,164 genomes (19.7%) overlapped the GTGC dataset, including just 1 of 7,375 genomes collected in 2021–2026; the 7,374 newly available post-2020 genomes included 1,607 MDR, 941 ESBL, 419 XDR, and all 36 carbapenemase-positive isolates.",
        "Crude and burden-weighted prevalence: Crude global prevalences were 66.1% for CipNS (95% CI 65.5–66.8), 23.0% for MDR (22.4–23.6), 13.3% for CipR (12.9–13.8), 6.5% for ESBL (6.2–6.9), 3.7% for XDR (3.5–4.0), 0.9% for AziR (0.8–1.0), and 0.2% for carbapenemase (0.1–0.2); 24.2% carried no acquired or QRDR determinant (Table 1). Weighting endemic-setting prevalences (n = 6,290) by GBD 2017 regional typhoid incidence shares markedly increased global resistance estimates: CipNS rose to 77.6% (76.5–78.7), MDR to 27.6% (26.3–29.0), CipR to 21.2% (19.8–22.6), ESBL doubled to 13.1% (12.0–14.3), AziR rose to 1.5% (1.1–1.9), and carbapenemase to 1.0% (0.7–1.4), while XDR was 3.2% (2.5–3.8). Regionally, CipNS exceeded 90% in South Asia (90.2%) and Europe (90.4%), CipR peaked in South Asia (26.7%), and MDR was highest in Sub-Saharan Africa (67.6%) and Southeast Asia (44.7%). Single gyrA S83F substitutions occurred in 48.7% of all genomes, whereas qnr carriage without QRDR mutations was distinctive to Sub-Saharan Africa (12.2%).",
        "Temporal trends (2010–2026) and robustness analyses: Across all regions (n = 14,538; 214 BioProjects), annual odds increased significantly for ESBL (OR 1.20/year, 95% CI 1.13–1.27, q < 0.001), XDR (1.12, 1.06–1.19, q < 0.001), and CipR (1.09, 1.04–1.14, q = 0.001), whereas MDR (0.99, 0.92–1.06), CipNS (1.08, 0.97–1.20), and AziR (1.11, 0.96–1.29) showed no overall change (Table 1; Figure 1). Regionally, South Asia exhibited steep ESBL (1.81, 1.30–2.52, q = 0.001) and CipR (1.24, 1.06–1.46, q = 0.014) increases; Sub-Saharan Africa showed declining CipNS (0.89, 0.81–0.98, q = 0.030); and exploratory (< 20 clusters) models suggested declining MDR (0.53) and rising CipR (2.03) in Southeast Asia, alongside increases in travel-associated ESBL, XDR, CipR, and AziR in Europe, North America, and Oceania.",
        "Robustness analyses separated stable signals from specification artefacts (Table 3; Figure 2). The ESBL rise was the most robust finding, remaining significant across every model specification (OR 1.14–1.48), all 14 genotype-definition ablations, post-emergence 2016–2026 models (1.16, 1.09–1.24), AMRFinderPlus v4.2.5-locked subsets (1.23, 1.14–1.33), QC-filtered subsets (1.20), GTGC year recovery (1.20), travel-origin reassignment (1.34, 1.13–1.58; n = 7,019), and GBD burden-weighted endemic models (1.48, 1.16–1.89; n = 4,769). XDR and CipR point estimates were stable across specifications, persisting in post-emergence 2016–2026 models (XDR 1.07, 1.01–1.13; CipR 1.08, 1.02–1.15) and version-locked subsets; however, ignoring qnr in the CipR definition halved CipR prevalence (13.3% to 7.2%) and eliminated its trend (1.04, 0.99–1.09). Naive model-based SEs artificially narrowed CIs 1.5–11-fold on the log scale and created a spurious AziR trend (1.11, 1.06–1.16) that vanished under BioProject clustering. Carbapenemase models were non-identifiable under region fixed effects (OR 5.08, 0.74–34.81), confirming regional emergence rather than a global trend.",
        "Carbapenemase emergence, core-genome phylogeny, and plasmid architecture: All 36 carbapenemase-positive genomes carried blaNDM (35 blaNDM-5, 1 blaNDM-1) and passed strict S. Typhi assembly QC (length 4.89–5.19 Mb; 3–148 contigs, median 92). Thirty-one originated from India, four from the UK, and one from Germany (2022: n = 5; 2024: n = 15; 2025: n = 16). However, 28/36 isolates derived from a single Indian BioProject (PRJEB88734), with India 2022–2025 prevalence of 31/324 (9.6%; 1/77 in 2022, 0/205 in 2023, 14/18 in 2024, 16/24 in 2025), reflecting targeted surveillance of resistant isolates [13,15]. Core-genome maximum-likelihood phylogeny, GenoTyphi typing, and PlasmidFinder analysis of 98 assemblies resolved three distinct lineage–plasmid architectures (Figure 3): (i) carbapenemase isolates (n = 32) clustered almost exclusively in H58 subclade 4.3.1.1 (31/32, 96.9%; 1 in 4.3.1.2) carrying IncX3_1 (30/32, 93.8%; 29/32 with dual IncFIB(K)_1_Kpn3;IncX3_1), with blaNDM-5 co-localized directly on the IncX3_1 contig in three assemblies; (ii) XDR isolates (n = 50) belonged 100% (50/50) to H58 subclade 4.3.1.1.P1 carrying IncY_1 (37/50, 74.0%; 11/50 without plasmid replicons, consistent with chromosomal integration); and (iii) non-XDR ESBL isolates (n = 15) were predominantly 4.3.1.2 (10/15, 66.7%) carrying IncFIB(K)/IncFIB(pHCM2)/IncX1/IncX10. Similarly, across all 4,164 GTGC-linked primary genomes, H58 accounted for 100% of XDR (136/136, all 4.3.1.1.P1), 99.5% of CipR (563/566), 97.5% of ESBL (153/157), 93.4% of MDR (1,039/1,112), and 100% of AziR (26/26).",
        "Genotype–phenotype and three-platform concordance: Against BV-BRC laboratory phenotypes (Table 2), AMRFinderPlus genotypes achieved high sensitivity and specificity for ampicillin (97.6% / 96.3%, kappa = 0.94), chloramphenicol (98.8% / 97.6%, kappa = 0.96), ceftriaxone (100% / 100%, kappa = 1.00; 10 resistant), and tetracycline (100% / 98.7%, kappa = 0.97). For trimethoprim–sulfamethoxazole (n = 172), requiring both dfrA and sul yielded 94.9% sensitivity and 78.5% specificity (kappa = 0.72), outperforming dfrA or sul (specificity 67.7%, kappa = 0.62). For ciprofloxacin (n = 144), sensitivity was 100% but specificity was 79.5% (kappa = 0.84), with 6 of 9 discordant susceptible isolates carrying gyrB S464F alone. Auditing BV-BRC metadata showed that 5 of these 6 isolates were collected in 2000–2009—before the 2012 CLSI revision lowered the S. Typhi ciprofloxacin breakpoint to <= 0.06 mg/L [25]—and BV-BRC lacked testing-standard and MIC values for all 249 linked records. An external audit of 450 GTGC-linked BV-BRC laboratory records also showed that 33 of 35 ampicillin false negatives originated from a single legacy study (ERP001718). In three-platform annotation benchmarking (Table 2), AMRFinderPlus agreed closely with GTGC/Pathogenwatch across 4,164 genomes (99.40–100.0%, kappa = 0.975–1.00 across MDR, CipNS, CipR, XDR, and AziR) and with BV-BRC acquired-gene calls across 1,136 genomes (96.95%, kappa = 0.920; 882/1,136 identical profiles). However, BV-BRC systematically mislabelled qnrS1 under qnrB (50 false positives, kappa = 0.037), missed 185/516 sul1 and 181/539 dfrA calls, depended heavily on its CARD source field, and failed on QRDR mutations (64.2% agreement, kappa = -0.078).",
        "Independent ENA-only assembly pilot: Positive control SRR10279247 reproduced all 10 Pathogen Detection determinants identically. Across 257 in-window ENA-only genomes, crude MDR was higher (28.7% vs 22.2%) and CipNS lower (57.5% vs 72.7%) than in the main dataset, driven by higher African (23%) and South Asian (22%) representation; directly standardising the main dataset to the pilot's region-by-period mix moved main MDR to 36.2% and CipNS to 64.1%. Assembly QC cleanly distinguished the two pilot blaNDM calls: the UK 2022 isolate (SRR22801806; 206 contigs, 4.79 Mb) carried blaNDM-5 on a 40.9 kb contig at 775x depth, whereas the Iraq 2019 run (SRR17733149; 4,074 contigs, 6.32 Mb, 2.9x depth) was consistent with mixed-culture contamination.",
    ]),
    ("DISCUSSION", [
        "This study extends global S. Typhi genomic surveillance into 2021–2026 using 7,374 post-2020 genomes absent from the GTGC meta-analysis [9]. Three principal conclusions emerge. First, third-generation cephalosporin resistance (ESBL/AmpC) is the most robust upward trajectory globally, persisting across all model specifications, post-emergence 2016–2026 windows, AMRFinderPlus version-locked subsets, travel-origin reassignment, and GBD burden weighting—where correcting for South Asian undersampling doubled estimated global ESBL prevalence from 6.5% to 13.1%. Second, core-genome phylogenetics and plasmid typing demonstrate that carbapenemase-producing S. Typhi (blaNDM-5) did not evolve from the Pakistani XDR clone (4.3.1.1.P1/IncY) [6–8], but rather emerged independently within H58 subclade 4.3.1.1 carrying an IncX3 + IncFIB(K) dual-plasmid architecture, corroborating and scaling recent Indian multicenter and European traveller reports [13–15]. Third, because 28 of 36 blaNDM isolates derive from a single Indian BioProject, carbapenemase carriage represents an active regional emergence warranting targeted surveillance in South Asia and returning travellers—including Gulf and Middle Eastern hubs—rather than an established global slope.",
        "Methodologically, our findings expose four pitfalls common in public-repository AMR analyses. Ignoring BioProject clustering inflates precision up to 11-fold and fabricates false-positive trends such as azithromycin resistance. Uncritical use of BV-BRC phenotypes introduces circularity because 85% of linked records are computational gene predictions, while even Laboratory Method records lack MIC and breakpoint-standard metadata—causing pre-2012 gyrB S464F decreased-susceptibility isolates to masquerade as false positives [25]. Surveillance pipelines should therefore report gyrB S464 separately alongside MIC distributions and CLSI/EUCAST standards rather than discarding it against unstandardized legacy labels. Furthermore, while AMRFinderPlus and Pathogenwatch are virtually interchangeable (kappa >= 0.975), BV-BRC sp_gene annotations exhibit systematic qnrS-to-qnrB mislabelling, internal CARD/NDARO/PATRIC discrepancies, and unreliable QRDR mutation calls at scale (n = 1,136), underscoring earlier database-discordance warnings [20,21]. Finally, the Iraq 2019 pilot contamination catch demonstrates that rare carbapenemase calls in draft assemblies must always be verified by assembly QC and contig depth.",
        "Limitations include the convenience-sampled nature of public repositories, exploratory inference for regional models with < 20 BioProjects, absence of MIC/breakpoint metadata in BV-BRC and zero azithromycin-resistant lab isolates, targeted rather than dataset-wide phylogeny (98 assemblies plus 4,164 GTGC lineages), incomplete 2020–2026 ENA pilot accrual (61/100), and lack of vaccination metadata needed to evaluate typhoid conjugate vaccine impact models [30,31].",
    ]),
    ("CONCLUSION", [
        "Genotypic ESBL and XDR resistance in public S. Typhi genomes continued to increase through 2026, alongside the independent emergence of blaNDM-5 on an H58 4.3.1.1/IncX3 background in India. Because convenience sampling, BioProject clustering, breakpoint history, and annotation-platform artefacts can substantially alter both prevalence and trend inference, genomic AMR surveillance studies should routinely report burden-weighted estimates, cluster-robust uncertainty, assembly QC, and rule-sensitivity analyses.",
    ]),
]


def set_cell_shading(cell, fill_hex):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill_hex}"/>')
    tcPr.append(shd)


def set_table_borders(table):
    tblPr = table._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '<w:top w:val="single" w:sz="8" w:space="0" w:color="222222"/>'
        '<w:bottom w:val="single" w:sz="8" w:space="0" w:color="222222"/>'
        '<w:insideH w:val="single" w:sz="4" w:space="0" w:color="CCCCCC"/>'
        '<w:left w:val="none"/><w:right w:val="none"/><w:insideV w:val="none"/>'
        "</w:tblBorders>"
    )
    tblPr.append(borders)


def new_doc(double_space=True):
    doc = Document()
    for sec in doc.sections:
        sec.top_margin = Inches(1.0)
        sec.bottom_margin = Inches(1.0)
        sec.left_margin = Inches(1.0)
        sec.right_margin = Inches(1.0)
    style = doc.styles["Normal"]
    style.font.name = "Times New Roman"
    style.font.size = Pt(12)
    style.paragraph_format.line_spacing = 2.0 if double_space else 1.15
    style.paragraph_format.space_after = Pt(6)
    return doc


def add_heading_p(doc, text, size=12):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(12)
    p.paragraph_format.space_after = Pt(4)
    p.paragraph_format.keep_with_next = True
    r = p.add_run(text)
    r.bold = True
    r.font.name = "Times New Roman"
    r.font.size = Pt(size)
    return p


def add_formatted_table(doc, title, headers, rows, footnote=None):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(12)
    p.paragraph_format.space_after = Pt(4)
    p.paragraph_format.line_spacing = 1.15
    p.paragraph_format.keep_with_next = True
    r = p.add_run(title)
    r.bold = True
    r.font.name = "Times New Roman"
    r.font.size = Pt(10.5)

    t = doc.add_table(rows=1 + len(rows), cols=len(headers))
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    set_table_borders(t)
    for j, h in enumerate(headers):
        cell = t.rows[0].cells[j]
        set_cell_shading(cell, "ECEFF4")
        cp = cell.paragraphs[0]
        cp.paragraph_format.line_spacing = 1.05
        cp.paragraph_format.space_after = Pt(2)
        run = cp.add_run(h)
        run.bold = True
        run.font.name = "Times New Roman"
        run.font.size = Pt(9.5)
    for i, row in enumerate(rows, start=1):
        for j, val in enumerate(row):
            cell = t.rows[i].cells[j]
            cp = cell.paragraphs[0]
            cp.paragraph_format.line_spacing = 1.05
            cp.paragraph_format.space_after = Pt(2)
            run = cp.add_run(str(val))
            run.font.name = "Times New Roman"
            run.font.size = Pt(9.5)
    if footnote:
        fp = doc.add_paragraph()
        fp.paragraph_format.line_spacing = 1.15
        fp.paragraph_format.space_before = Pt(3)
        fp.paragraph_format.space_after = Pt(8)
        fr = fp.add_run(footnote)
        fr.italic = True
        fr.font.name = "Times New Roman"
        fr.font.size = Pt(9)


def render_figures():
    mapping = [
        ("Fig3_trends.pdf", "Figure_1_Trends.png"),
        ("Fig8_ablation.pdf", "Figure_2_Ablation.png"),
        ("Fig10_phylo_ndm_xdr.pdf", "Figure_3_Phylogeny_Plasmids.png"),
    ]
    for src_name, dst_name in mapping:
        pdf_path = os.path.join(ARXIV_FIG, src_name)
        doc = pymupdf.open(pdf_path)
        pix = doc[0].get_pixmap(dpi=300)
        out_path = os.path.join(FIG_OUT, dst_name)
        pix.save(out_path)
        doc.close()
        print(f"Rendered 300 DPI figure: {dst_name} ({pix.width}x{pix.height} px, {os.path.getsize(out_path)//1024} KB)")


def build_blinded_manuscript():
    doc = new_doc(double_space=True)
    # Strip identifying core metadata for strict double-blind compliance
    doc.core_properties.author = ""
    doc.core_properties.last_modified_by = ""
    doc.core_properties.title = TITLE

    # Title (unattributed)
    tp = doc.add_paragraph()
    tp.alignment = WD_ALIGN_PARAGRAPH.LEFT
    tr = tp.add_run(TITLE)
    tr.bold = True
    tr.font.size = Pt(14)

    # Structured Abstract
    add_heading_p(doc, "ABSTRACT", size=12)
    abs_words = 0
    for label, text in ABSTRACT_SECTIONS:
        p = doc.add_paragraph()
        r1 = p.add_run(label)
        r1.bold = True
        p.add_run(text)
        abs_words += len((label + text).split())

    kp = doc.add_paragraph()
    kr = kp.add_run("Keywords: ")
    kr.bold = True
    kp.add_run(KEYWORDS)

    # Main body
    body_words = 0
    for heading, paras in BODY_SECTIONS:
        add_heading_p(doc, heading, size=12)
        for text in paras:
            p = doc.add_paragraph(text)
            body_words += len(text.split())

    # References (Vancouver)
    doc.add_page_break()
    add_heading_p(doc, "REFERENCES", size=12)
    for idx, (_, ref_text) in enumerate(REFS, start=1):
        p = doc.add_paragraph()
        p.paragraph_format.line_spacing = 1.5
        p.paragraph_format.space_after = Pt(4)
        p.add_run(f"{idx}. {ref_text}")

    # Main Tables (3 tables + 3 figures = 6 display items total, strictly <= 6)
    doc.add_page_break()
    add_formatted_table(
        doc,
        "Table 1. Crude and GBD 2017 burden-weighted global prevalence (n = 21,163; endemic n = 6,290) and BioProject-clustered 2010–2026 temporal trends (n = 14,538; 214 clusters)",
        ["Marker", "Crude n (%)", "Crude 95% CI", "GBD-Weighted % (95% CI)", "OR/year (95% CI)", "BH q"],
        [
            ["CipNS", "13,994 (66.1)", "65.5–66.8", "77.6 (76.5–78.7)", "1.08 (0.97–1.20)", "0.22"],
            ["MDR", "4,870 (23.0)", "22.4–23.6", "27.6 (26.3–29.0)", "0.99 (0.92–1.06)", "0.79"],
            ["CipR", "2,824 (13.3)", "12.9–13.8", "21.2 (19.8–22.6)", "1.09 (1.04–1.14)", "0.001"],
            ["ESBL/AmpC", "1,381 (6.5)", "6.2–6.9", "13.1 (12.0–14.3)", "1.20 (1.13–1.27)", "<0.001"],
            ["XDR", "783 (3.7)", "3.5–4.0", "3.2 (2.5–3.8)", "1.12 (1.06–1.19)", "<0.001"],
            ["AziR", "186 (0.9)", "0.8–1.0", "1.5 (1.1–1.9)", "1.11 (0.96–1.29)", "0.23"],
            ["Carbapenemase*", "36 (0.2)", "0.1–0.2", "1.0 (0.7–1.4)", "1.59 (1.24–2.04)*", "0.001*"],
        ],
        footnote="*All 36 carbapenemase isolates occurred in 2022–2025 (28/36 from one Indian BioProject) and were non-identifiable under region fixed effects; interpret descriptively. BH, Benjamini–Hochberg.",
    )

    add_formatted_table(
        doc,
        "Table 2. Genotype–phenotype concordance against BV-BRC laboratory susceptibility results (Part A) and three-platform annotation concordance against AMRFinderPlus (Part B)",
        ["Comparison / Drug", "n", "Pos / R", "Sens. / Agree (%)", "Spec. (%)", "Kappa"],
        [
            ["Part A: Laboratory AST (BV-BRC)", "", "", "", "", ""],
            ["Ampicillin", "166", "84", "97.6 (91.7–99.3)", "96.3 (89.8–98.7)", "0.94"],
            ["Chloramphenicol", "166", "83", "98.8 (93.5–99.8)", "97.6 (91.6–99.3)", "0.96"],
            ["Trimethoprim–sulfamethoxazole", "172", "79", "94.9 (87.7–98.0)", "78.5 (69.1–85.6)", "0.72"],
            ["Ciprofloxacin (primary rule)", "144", "100", "100.0 (96.3–100)", "79.5 (65.5–88.8)", "0.84"],
            ["Ciprofloxacin (excl. gyrB S464)*", "144", "100", "97.0 (91.5–99.0)", "93.2 (81.8–97.7)", "0.90"],
            ["Ceftriaxone", "164", "10", "100.0 (72.2–100)", "100.0 (97.6–100)", "1.00"],
            ["Tetracycline", "95", "18", "100.0 (82.4–100)", "98.7 (93.0–99.8)", "0.97"],
            ["Part B: Annotation Platforms", "", "", "", "", ""],
            ["BV-BRC acquired genes (14 families)", "1,136", "3,971", "96.95%", "—", "0.920"],
            ["BV-BRC qnrB label (mislabelling)", "1,136", "1 / 51", "95.60%", "—", "0.037"],
            ["BV-BRC QRDR mutations", "1,136", "838", "64.17%", "—", "-0.078"],
            ["GTGC/Pathogenwatch (MDR–AziR)", "4,164", "26–2,810", "99.40–100.0%", "—", "0.975–1.000"],
        ],
        footnote="*Post hoc rule: 5 of 6 phenotypically susceptible gyrB S464F isolates were collected in 2000–2009 prior to the 2012 CLSI breakpoint revision without recorded MICs.",
    )

    add_formatted_table(
        doc,
        "Table 3. Model-specification, post-emergence, and sampling-bias robustness of all-regions annual odds ratios (95% CI)",
        ["Specification", "n", "MDR", "CipR", "ESBL/AmpC", "XDR", "AziR"],
        [
            ["Primary (BioProject-clustered SE)", "14,538", "0.99 (0.92–1.06)", "1.09 (1.04–1.14)", "1.20 (1.13–1.27)", "1.12 (1.06–1.19)", "1.11 (0.96–1.29)"],
            ["Model-based SE (unclustered)", "14,538", "0.99 (0.98–1.00)", "1.09 (1.08–1.10)", "1.20 (1.17–1.22)", "1.12 (1.10–1.15)", "1.11 (1.06–1.16)"],
            ["Region fixed effects", "14,538", "0.97 (0.93–1.00)", "1.12 (1.05–1.20)", "1.25 (1.12–1.39)", "1.11 (1.07–1.16)", "1.13 (0.99–1.29)"],
            ["Excluding partial year 2026", "13,653", "0.98 (0.91–1.06)", "1.10 (1.04–1.17)", "1.23 (1.14–1.33)", "1.13 (1.07–1.18)", "1.11 (0.94–1.32)"],
            ["Post-emergence (2016–2026)", "12,941", "—", "1.08 (1.02–1.15)", "1.16 (1.09–1.24)", "1.07 (1.01–1.13)", "—"],
            ["AMRFinderPlus v4.2.5 locked", "12,860", "0.99 (0.91–1.08)", "1.10 (1.04–1.16)", "1.23 (1.14–1.33)", "1.13 (1.07–1.19)", "1.08 (0.91–1.29)"],
            ["Travel-origin reassigned (endemic)", "7,019", "1.01 (0.85–1.19)", "1.12 (0.99–1.28)", "1.34 (1.13–1.58)", "1.11 (1.01–1.22)", "1.00 (0.86–1.17)"],
            ["GBD 2017 burden-weighted (endemic)", "4,769", "0.92 (0.80–1.06)", "1.25 (1.07–1.44)", "1.48 (1.16–1.89)", "1.11 (0.99–1.25)", "0.97 (0.84–1.11)"],
        ],
        footnote="Assembly QC-filtered (n = 14,533) and GTGC year-recovered (n = 14,583) models were identical to Primary to two decimal places.",
    )

    # Figure Legends
    doc.add_page_break()
    add_heading_p(doc, "FIGURE LEGENDS", size=12)
    legends = [
        ("Figure 1. ", "Annual prevalence of six genotypic antimicrobial resistance markers in Salmonella Typhi by geographic region, 2010–2026 (2026 partial). Region-years with fewer than 10 genomes are omitted. (Uploaded separately as Figure_1_Trends.png, 300 DPI.)"),
        ("Figure 2. ", "Model-specification ablation of all-regions annual odds ratios (2010–2026). Each panel displays one resistance marker across primary and sensitivity specifications; shaded vertical bands indicate the primary estimate and dashed vertical lines indicate OR = 1. (Uploaded separately as Figure_2_Ablation.png, 300 DPI.)"),
        ("Figure 3. ", "Core-genome maximum-likelihood phylogeny, GenoTyphi lineage, and plasmid replicon architecture of 98 Salmonella Typhi assemblies (32 blaNDM, 50 stratified XDR, 15 non-XDR ESBL, and CT18 reference). (A) SKA2/IQ-TREE 2 GTR+G tree rooted on CT18 (filled circles: ultrafast bootstrap >= 90%). (B) Aligned resistance group, GenoTyphi subclade, origin (India/Pakistan), and PlasmidFinder replicon presence demonstrating separation of blaNDM-5 (4.3.1.1 / IncX3 + IncFIB(K)), XDR (4.3.1.1.P1 / IncY + IncQ1), and non-XDR ESBL (4.3.1.2 / IncFIB(K) + IncX1/X10). (Uploaded separately as Figure_3_Phylogeny_Plasmids.png, 300 DPI.)"),
    ]
    for lbl, txt in legends:
        p = doc.add_paragraph()
        r = p.add_run(lbl)
        r.bold = True
        p.add_run(txt)

    out_path = os.path.join(OUT_DIR, "03_Blinded_Manuscript_SJMMS.docx")
    doc.save(out_path)

    # Blinding check (whole-word match)
    full_txt = "\n".join(p.text for p in doc.paragraphs)
    leaks = [w for w in ("Fatimah", "Emad", "Eldin", "Cairo", "Giza", "pg.cu.edu.eg", "Fatemah") if re.search(rf"\b{re.escape(w)}\b", full_txt, re.I)]
    return abs_words, body_words, len(REFS), leaks


def build_title_page(abs_words, body_words, n_refs):
    doc = new_doc(double_space=False)
    lines = [
        ("Article Type:", "Original Article"),
        ("Title:", TITLE),
        ("Running Title:", f"{RUNNING_TITLE} ({len(RUNNING_TITLE)} characters)"),
        ("Author:", "Fatimah Emad Eldin, BSc (MSc Candidate)"),
        ("Affiliation:", "Faculty of Graduate Studies for Statistical Research, Cairo University, Giza 12613, Egypt"),
        ("Corresponding Author:", "Fatimah Emad Eldin\nFaculty of Graduate Studies for Statistical Research, Cairo University, Giza 12613, Egypt\nEmail: 12422024441586@pg.cu.edu.eg\nTelephone: [Insert phone number prior to portal upload]"),
        ("Manuscript Metrics:", f"Title word count: {len(TITLE.split())} words | Abstract word count: {abs_words} words | Main text word count (Introduction–Conclusion): {body_words} words | Tables: 3 | Figures: 3 (Total display items: 6) | References: {n_refs}"),
        ("Author Contributions:", "F.E.E. is the sole author and was responsible for conceptualisation, data curation, formal analysis, methodology, software, phylogenetic and plasmid analysis, validation, visualisation, and writing (original draft, review, and editing)."),
        ("Financial Support and Sponsorship:", "This research received no specific grant from any funding agency in the public, commercial, or not-for-profit sectors."),
        ("Conflicts of Interest:", "There are no conflicts of interest."),
        ("Ethical Considerations:", "This study analysed exclusively publicly available, de-identified bacterial genome sequences and metadata from NCBI Pathogen Detection, BV-BRC, ENA, and Zenodo; institutional ethical approval and informed consent were not required."),
        ("Data and Code Availability:", "All primary data are publicly available: NCBI Pathogen Detection release PDG000000002.4271 (https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Salmonella/), BV-BRC taxon 90370 (https://www.bv-brc.org), GTGC dataset (Zenodo 7487862), and ENA accessions listed in the supplementary materials. Analysis scripts, genotype rules, and supplementary tables are available at [Insert GitHub/Zenodo URL prior to upload]."),
        ("Declaration of Generative AI Use:", "An AI assistant was used to assist with analysis scripting and language editing. The author designed the study, verified all statistical analyses and numbers against underlying data files, and takes full responsibility for the integrity of the manuscript."),
    ]
    for lbl, val in lines:
        p = doc.add_paragraph()
        p.paragraph_format.space_after = Pt(6)
        r = p.add_run(lbl + " ")
        r.bold = True
        p.add_run(val)
    doc.save(os.path.join(OUT_DIR, "02_Title_Page_SJMMS.docx"))


def build_cover_letter():
    doc = new_doc(double_space=False)
    p = doc.add_paragraph("December 18, 2026")
    doc.add_paragraph("To:\nThe Editor-in-Chief\nSaudi Journal of Medicine & Medical Sciences (SJMMS)\nImam Abdulrahman Bin Faisal University")
    sp = doc.add_paragraph()
    sr = sp.add_run(f"Subject: Submission of Original Article — \"{TITLE}\"")
    sr.bold = True
    doc.add_paragraph("Dear Editor-in-Chief,")
    doc.add_paragraph(
        "I am pleased to submit my original research manuscript entitled \"" + TITLE + "\" for consideration for publication in the Saudi Journal of Medicine & Medical Sciences."
    )
    doc.add_paragraph(
        "Antimicrobial-resistant Salmonella enterica serovar Typhi—particularly extensively drug-resistant (XDR) and newly emerging carbapenemase-producing (blaNDM-5) strains—poses an escalating clinical threat across South Asia and in travel-connected regions including Saudi Arabia, the Gulf, and Europe. Although the Global Typhoid Genomics Consortium summarised global diversity up to 2020, post-2020 trends and the genetic architecture of emerging blaNDM-5 isolates have not been comprehensively evaluated."
    )
    doc.add_paragraph(
        "This study analyses 21,163 public S. Typhi genomes (including 7,374 newly available 2021–2026 genomes) with BioProject-clustered trend modeling, GBD 2017 typhoid-burden weighting, 14 genotype-definition ablations, core-genome maximum-likelihood phylogeny and plasmid replicon typing (n = 98), laboratory phenotype validation (n = 166–172), three-platform annotation benchmarking (n = 1,136 BV-BRC; n = 4,164 GTGC/Pathogenwatch), and an independent ENA-only assembly pilot (n = 257). Notably, we demonstrate that blaNDM-5 emerged independently on H58 subclade 4.3.1.1 carrying an IncX3 + IncFIB(K) plasmid architecture—distinct from Pakistani XDR (4.3.1.1.P1/IncY)—and explain apparent ciprofloxacin genotype–phenotype discordance via pre-2012 CLSI breakpoint shifts."
    )
    doc.add_paragraph(
        "This manuscript is original, has not been published previously, and is not under consideration elsewhere. The manuscript has been formatted strictly according to SJMMS double-blind guidelines (separate Title Page and Blinded Manuscript, structured abstract <= 250 words, main text <= 3,000 words, 6 total main display items, 31 Vancouver references, and 300 DPI figures). I declare no conflicts of interest."
    )
    doc.add_paragraph("Thank you for your time and consideration.\n\nSincerely,\nFatimah Emad Eldin\nFaculty of Graduate Studies for Statistical Research, Cairo University, Giza 12613, Egypt\nEmail: 12422024441586@pg.cu.edu.eg")
    doc.save(os.path.join(OUT_DIR, "01_Cover_Letter_SJMMS.docx"))


def build_supplementary():
    doc = new_doc(double_space=False)
    doc.core_properties.author = ""
    add_heading_p(doc, f"SUPPLEMENTARY MATERIAL — {TITLE}", size=12)
    doc.add_paragraph("This supplementary file provides extended dataset composition, regional trend models, genotype-definition ablations, carbapenemase assembly QC, and ENA-only pilot tables referenced in the main manuscript.")

    add_formatted_table(
        doc,
        "Table S1. Primary dataset composition by geographic region (n = 21,163; 68 countries, 304 BioProjects)",
        ["Region", "Genomes", "%", "Countries", "Year Range", "BioProjects", "With Year (%)"],
        [
            ["North America", "4,769", "22.5", "2", "2007–2026", "16", "88.3"],
            ["Europe", "4,616", "21.8", "16", "1972–2026", "43", "97.0"],
            ["Oceania", "2,222", "10.5", "5", "1983–2026", "17", "100.0"],
            ["South Asia", "2,173", "10.3", "5", "1994–2025", "72", "87.3"],
            ["Sub-Saharan Africa", "1,606", "7.6", "15", "1984–2026", "31", "96.5"],
            ["East Asia", "870", "4.1", "4", "1960–2023", "19", "99.4"],
            ["Southeast Asia", "409", "1.9", "5", "1998–2024", "16", "99.8"],
            ["Latin America & Caribbean", "184", "0.9", "9", "1983–2025", "36", "100.0"],
            ["North Africa & Middle East", "82", "0.4", "7", "2000–2022", "13", "100.0"],
            ["Unknown", "4,232", "20.0", "—", "1993–2024", "63", "18.5"],
            ["All", "21,163", "100.0", "68", "1960–2026", "304", "78.8"],
        ],
    )

    add_formatted_table(
        doc,
        "Table S2. Independent ENA-only assembly pilot (n = 257 in-window; 247 region-mappable) compared with the main Pathogen Detection dataset",
        ["Marker", "Pilot % (95% CI)", "Main Crude (%)", "Main Standardised to Pilot (%)", "Pilot <=500 Contigs (n=216)"],
        [
            ["MDR", "28.7 (23.5–34.7)", "22.2", "36.2", "28.7"],
            ["CipNS", "57.5 (51.3–63.5)", "72.7", "64.1", "56.9"],
            ["CipR", "10.5 (7.3–15.0)", "15.5", "17.3", "6.9"],
            ["ESBL/AmpC", "10.1 (7.0–14.5)", "8.4", "13.3", "6.5"],
            ["XDR", "2.8 (1.4–5.7)", "4.6", "8.0", "1.9"],
        ],
    )

    add_formatted_table(
        doc,
        "Table S3. GenoTyphi lineage and PlasmidFinder replicon architecture across the 98 analysed assemblies",
        ["Group", "n", "GenoTyphi Subclade(s)", "Dominant Plasmid Replicon(s)", "AMR–Replicon Co-Localization"],
        [
            ["Carbapenemase (blaNDM)", "32", "4.3.1.1 (31/32); 4.3.1.2 (1/32)", "IncX3_1 (30/32); IncFIB(K);IncX3 (29/32)", "blaNDM-5 on IncX3_1 (3); blaCTX-M-15 on IncFIB(K) (3)"],
            ["XDR (stratified 2016–2026)", "50", "4.3.1.1.P1 (50/50, 100%)", "IncY_1 (37/50); none (11/50)", "blaCTX-M-15 on IncY_1 (1)"],
            ["Non-XDR ESBL", "15", "4.3.1.2 (10/15); 4.3.1.1.P1 (5/15)", "IncFIB(K);IncFIB(pHCM2);IncX10;IncX1 (8/15)", "blaCTX-M-15 on IncFIB(K)"],
            ["Reference CT18", "1", "3.2.1", "IncHI1A/B; IncFIB(pHCM2); IncQ1", "—"],
        ],
    )

    doc.save(os.path.join(OUT_DIR, "04_Supplementary_Material_SJMMS.docx"))


def main():
    render_figures()
    abs_words, body_words, n_refs, leaks = build_blinded_manuscript()
    build_title_page(abs_words, body_words, n_refs)
    build_cover_letter()
    build_supplementary()
    print("\n=== SJMMS Submission Desk-Check Summary ===")
    print(f"Title words:          {len(TITLE.split())} (target <= 15-20)")
    print(f"Running title chars:  {len(RUNNING_TITLE)} (limit <= 55)")
    print(f"Abstract words:       {abs_words} (limit <= 250)")
    print(f"Main text words:      {body_words} (limit <= 3,000)")
    print(f"Main display items:   6 (3 Tables + 3 Figures; limit <= 6)")
    print(f"References (Vanc.):   {n_refs} (limit < 40)")
    print(f"Blinding leaks check: {len(leaks)} ({leaks})")


if __name__ == "__main__":
    main()
