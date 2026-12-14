# APOE genotypes reshape gene co-expression networks within Alzheimer's disease brains

Analysis code and derived results for:

Eyüboğlu S., Lüleci H. B., Çakır T. *APOE Genotypes Reshape Gene Co-Expression Networks within Alzheimer's Disease Brains.* (submitted to Scientific Reports)

The study computes gene–gene Pearson correlations separately in ε2/ε3, ε3/ε3 and ε3/ε4 AD brains and identifies pairs whose correlation decreases (anchor ε2/ε3, |r| > 0.95) or increases (anchor ε3/ε4, |r| > 0.80) across the genotypes, with a step of at least 0.25 between consecutive genotypes, the same sign, and BH-adjusted p < 0.05 in the anchor genotype. ROSMAP DLPFC (ceradsc = 1; ε2/ε3 n = 11, ε3/ε3 n = 93, ε3/ε4 n = 70) is the discovery cohort; MSBB frontal pole (BM10; Braak stage ≥ 4 and CERAD ≥ 2; n = 10 / 62 / 50) is the comparison cohort.

## Data availability

**This archive contains no individual-level data.** The ROSMAP and MSBB RNA-seq data and metadata are controlled-access data on the AD Knowledge Portal (Synapse) and cannot be redistributed. Users must request access on Synapse and download the files themselves:

| Cohort | File | Synapse ID |
|---|---|---|
| ROSMAP | RNA-seq raw reads (DLPFC) | see the AD Knowledge Portal, ROSMAP study (syn3219045) |
| ROSMAP | ROSMAP_clinical.csv | syn3191087 |
| ROSMAP | ROSMAP_biospecimen_metadata.csv | syn21323366 |
| MSBB | RNA-seq reads (BM10) | syn7416949, syn8612191 |
| MSBB | MSBB_individual_metadata.csv (version 10) | syn6101474 |
| MSBB | MSBB_biospecimen_metadata.csv | syn21893059 |
| MSBB | MSBB_assay_rnaSeq_metadata.csv | syn22447899 |

Gene-level read counts were generated from the raw reads as described in Lüleci et al. 2024 (npj Syst. Biol. Appl. 10, 124) and Düz et al. 2024 (Eur. J. Neurosci. 60, 6891–6908). See `data/README.md` for where the files go.

## Contents

| Path | Content |
|---|---|
| `data_preparation/` | `prepare_rosmap.R` and `prepare_msbb.R`: sample selection and edgeR `filterByExpr`; they write the two input files of the pipeline into `data/` |
| `data/` | empty; place the prepared input files here (see `data/README.md`) |
| `main_analysis/` | steps that produce the main results (tables and figures of the article) |
| `controls/` | control and sensitivity analyses (Supplementary Files 1, 2 and 8) |
| `R/` | our own functions used by the steps (correlation, pattern definition, overlap, network, lncRNA, enrichment and permutation code); `R/config.R` holds paths, genotypes and pattern thresholds |
| `run_all.R`, `load_modules.R` | run the steps in order; load the functions and packages |
| `tests/run_tests.R` | unit tests on simulated data (no controlled data needed) |
| `reference/` | public reference lists (HGNC protein-coding and lncRNA lists, AD-related gene list of Hu et al. 2017) and the gene-pair tables / APOE network of the first submission, used only for comparison checks |
| `supplementary_files/` | Supplementary Files 1–8 and Supplementary Figures 1–3 of the article |

## Main analysis (`main_analysis/`)

| Step | Purpose | Article item |
|---|---|---|
| 01_prepare_cohorts | DESeq2 VST (design ~1), genotype and biotype counts | Fig. 2a, Fig. 5a |
| 02_correlations | Pearson correlations per genotype, BH adjustment | – |
| 03_patterns | decreasing and increasing pattern pairs | Tables 2–3, Supplementary Files 4–5 |
| 04_overlap | ROSMAP–MSBB gene-level overlap, MSBB pairs of APOE | Fig. 5b, Supplementary File 8 |
| 05_apoe_network | APOE-centred subnetwork, partner correlations, MSBB membership | Fig. 3, Fig. 5d, Supplementary File 8 |
| 06_enrichment, 06b_enrichment_figures | GO/KEGG enrichment (clusterProfiler, default background) and figure tables | Fig. 2b, Fig. 3c, Fig. 5c, Supplementary Fig. 3 |
| 07_lncrna | lncRNA proportions, lncRNA–AD gene links, shared lncRNAs | Fig. 4, Supplementary File 7 |
| 09_gene_index | gene-level searchable lists | Supplementary File 6 |
| 12_fisher_test | hypergeometric test of the gene overlap | Supplementary File 3 |
| 16_gene_counts | gene counts and network components | Tables 2–3 |
| 18_table1_msbb | MSBB covariates by genotype | Table 1 |

## Controls (`controls/`)

| Script | Purpose | Article item |
|---|---|---|
| 10_direction_test | Fisher z tests between the anchor and the other genotypes | Supplementary File 8 |
| 11_label_permutation, 11b | genotype label permutation (100 shuffles) | Supplementary File 8 |
| 14_downsample, 14b | equal-size downsampling (100 draws) | Supplementary File 8 |
| 15_spearman_check | Spearman correlations of the pattern pairs | Supplementary File 8 |
| 20_covariate_sensitivity_msbb | covariate-adjusted correlations in MSBB | Supplementary File 1 |
| covariate_sensitivity_rosmap | covariate-adjusted correlations in ROSMAP | Supplementary File 1 |
| covariate_tables_table1 | ROSMAP covariates by genotype | Table 1 |
| detectable_effect_size | detectable correlation per genotype group | Supplementary File 2 |

`covariate_sensitivity_rosmap.R` and `covariate_tables_table1.R` are run from the repository root with `ROSMAP_clinical.csv` and the reference pattern tables in `data/`; their MSBB sections use the MSBB sample set of the first submission and are superseded by `18_table1_msbb.R` and `20_covariate_sensitivity_msbb.R`.

## How to run

1. Download the controlled-access files listed above and prepare the inputs:

   ```
   Rscript data_preparation/prepare_rosmap.R
   Rscript data_preparation/prepare_msbb.R
   ```

   Input locations can be set with environment variables (`ROSMAP_COUNTS`, `ROSMAP_BIOSPECIMEN`, `ROSMAP_CLINICAL`, `MSBB_COUNTS_DIR`, `MSBB_BIOSPECIMEN`, `MSBB_INDIVIDUAL`). The scripts print the selected sample numbers: ROSMAP 174 samples (11 / 93 / 70) and 25,874 genes, MSBB 122 samples (10 / 62 / 50) and 20,803 genes. Step 01 stops if these numbers differ.

2. Run the pipeline from the repository root:

   ```
   Rscript tests/run_tests.R
   Rscript run_all.R
   ```

   All scripts are run from the repository root (for example `Rscript main_analysis/03_patterns.R`). `run_all.R` runs the main analysis and the controls except step 20, which also needs `data/MSBB_individual_metadata_v10.csv`. Outputs are written to `output/` (`APOE_OUTPUT_DIR` to change). The correlation, permutation and downsampling steps need a large-memory machine (the analyses were run on a server; a single permutation run used about 30–40 GB RAM). Steps 06 and 06b need clusterProfiler and org.Hs.eg.db and can be run in a separate R installation with `Rscript main_analysis/06_enrichment.R` and `Rscript main_analysis/06b_enrichment_figures.R`.

## Software

The analyses were run with R 4.5.3 (DESeq2 1.50.2, data.table, igraph, ggraph, ggplot2, openxlsx) and, for enrichment, R 4.4 (clusterProfiler 4.14.0, org.Hs.eg.db 3.20.0). Data preparation uses edgeR, dplyr and readr.

## Citation

If you use this code, please cite the article above and this archive (DOI on the Zenodo record).
