# A Disulfidptosis-Associated Transcriptomic Signature Reflects Tumor Microenvironment Composition and Prognosis in Uveal Melanoma

This repository contains the reproducible R analysis pipeline and complete supplementary material supporting the study:

> **A Disulfidptosis-Associated Transcriptomic Signature Reflects Tumor Microenvironment Composition and Prognosis in Uveal Melanoma**  
> Jiaxing Liu<sup>1,*</sup> and Mingke Ren<sup>2</sup>  
> <sup>1</sup> Department of Pediatric Surgery, The First Affiliated Hospital of Zhengzhou University, Zhengzhou, Henan 450052, China  
> <sup>2</sup> School of Rehabilitation, Henan University of Chinese Medicine, Zhengzhou, Henan 450046, China  
> <sup>*</sup> Correspondence: liujiaxingmail@126.com (ORCID: [0009-0000-9278-3206](https://orcid.org/0009-0000-9278-3206))

---

## Overview

Bulk-transcriptome prognostic models in solid tumors are vulnerable to cell-identity confounding driven by macroscopic shifts in tumor microenvironment (TME) cellularity. This pipeline integrates single-cell RNA sequencing (**GSE139829**: 11 human uveal melanoma tumors, 40,882 quality-controlled cells) with multi-omics data from **The Cancer Genome Atlas Uveal Melanoma (TCGA-UVM)** cohort (*n* = 80; 23 overall survival [OS] events) to:

1. **Decouple cell-identity confounding** using intra-lineage patient-paired pseudo-bulk differential expression (`DESeq2`), systematic 11-patient leave-one-patient-out (LOPO) sensitivity analysis, KEGG Gene Set Enrichment Analysis (`clusterProfiler`), and cross-patient directional consistency auditing of independent stress-response modules (unfolded protein response [UPR], autophagy, and oxidative stress).
2. **Audit intercellular communication** (`CellChat`, Secreted Signaling database) under globally balanced 1:1 tumor-cell downsampling (*n* = 12,738/state), corroborated by dual five-seed sensitivity audits: unstratified 80% subsampling (*n* = 10,190/state) and strict patient-stratified 1:1 matching (*n* = 11,389/state; patient composition Fisher's exact *P* = 1.000).
3. **Derive and internally validate a 4-gene prognostic signature** (`BRK1`, `RPN2`, `STT3A`, `WASF2`) using dynamically verified Ensembl gene identifiers (`org.Hs.eg.db`), leakage-free event-stratified nested 5-fold cross-validation (primary split + 10 repeats = 50 outer folds), full-pipeline bootstrap optimism auditing (*B* = 500), fixed-model validation (*B* = 1,000), and 3-year Kaplan–Meier calibration.
4. **Evaluate clinical independence and multi-omics ecology** via univariate/multivariate Cox regression (adjusting for age, *BAP1* mutation, AJCC stage, and chromosome 8q gain), chromosome 3 monosomy-stratified and high-EPV parsimonious sensitivity models, Schoenfeld proportional-hazards and variance inflation factor (VIF) diagnostics, a clinical nomogram, 3-year Decision Curve Analysis (DCA), somatic mutation profiling (`maftools`), canonical bulk `ssGSEA` immune infiltration, immune checkpoint and HLA profiling, modified *in silico* Immunophenoscore (IPS), and single-cell `AUCell` activity profiling.

---

## Repository Structure

```text
UVM-Disulfidptosis-TME-Prognosis/
├── README.md
├── Supplementary_Material.pdf                          # Complete Supplementary Tables S1–S13 and Figures S1–S5
├── LICENSE
├── .gitignore
├── data/                                               # Download public datasets here (ignored by Git)
│   ├── GSE139829/
│   │   ├── BM1/                                        # 10x Genomics matrix.mtx.gz, features.tsv.gz, barcodes.tsv.gz
│   │   ├── ...
│   │   └── BM11/
│   └── TCGA-UVM/
│       ├── TCGA-UVM.star_fpkm.tsv
│       ├── TCGA-UVM.survival.tsv
│       ├── TCGA-UVM.clinical.tsv
│       ├── TCGA-UVM.somaticmutation_wxs.tsv
│       └── TCGA_UVM_chromosome_arm_status.csv          # Optional; auto-generated via TCGAbiolinks if absent
├── results/                                            # Intermediate .RData objects and summary .csv tables
├── figures/                                            # Publication-ready PDF figures
└── scripts/
    ├── 00_install_packages.R                           # Check and install CRAN, Bioconductor, and GitHub packages
    ├── 01_scRNA_QC_annotation_and_Harmony_audit.R      # Fig. 1A–C, Fig. S1A–B
    ├── 02_intralineage_pseudobulk_and_stress_audit.R   # Fig. 1D, Fig. 2A–C, Fig. S2A–C, Tables S1–S4
    ├── 03_cellchat_primary_and_sensitivity.R           # Fig. 3A–D, Fig. S3A–D, Tables S5–S6
    ├── 04_TCGA_prognostic_model_nestedCV_bootstrap.R   # Fig. 4A–E, Fig. S4, Tables S7–S10
    ├── 05_multivariate_cox_nomogram_DCA.R              # Fig. 5A–D, Tables S11–S12
    └── 06_multiomics_mutation_immune_AUCell.R          # Fig. 6A–F, Fig. S5A–C, Table S13
