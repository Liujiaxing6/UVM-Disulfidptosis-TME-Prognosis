# A Disulfidptosis-Associated Transcriptomic Signature Reflects Tumor Microenvironment Composition and Prognosis in Uveal Melanoma

This repository contains the reproducible R analysis pipeline supporting the study:

> **A Disulfidptosis-Associated Transcriptomic Signature Reflects Tumor Microenvironment Composition and Prognosis in Uveal Melanoma**  
> Jiaxing Liu<sup>1,*</sup> and Mingke Ren<sup>2</sup>  
> <sup>1</sup> Department of Pediatric Surgery, The First Affiliated Hospital of Zhengzhou University, Zhengzhou, Henan 450052, China  
> <sup>2</sup> School of Rehabilitation, Henan University of Chinese Medicine, Zhengzhou, Henan 450046, China  
> <sup>*</sup> Correspondence: liujiaxingmail@gs.zzu.edu.cn (ORCID: [0009-0000-9278-3206](https://orcid.org/0009-0000-9278-3206))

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
```

---

## Data Availability

All datasets analyzed in this study are publicly available and de-identified. Raw data files are not redistributed in this repository; please download them directly from the official portals:

1. **Single-Cell RNA-seq (`GSE139829`)**: Download the 11 human uveal melanoma tumor samples (`BM1`–`BM11`) from the NCBI Gene Expression Omnibus ([GSE139829](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE139829)) and place each sample's 10x Genomics files in `data/GSE139829/BM1/` through `data/GSE139829/BM11/`.
2. **Bulk Multi-Omics (`TCGA-UVM`)**: Download STAR-FPKM expression (`TCGA-UVM.star_fpkm.tsv`), overall survival (`TCGA-UVM.survival.tsv`), clinical metadata (`TCGA-UVM.clinical.tsv`), and WXS somatic mutation calls (`TCGA-UVM.somaticmutation_wxs.tsv`) from the [GDC Data Portal](https://portal.gdc.cancer.gov/) / [UCSC Xena](https://xenabrowser.net/) into `data/TCGA-UVM/`. Segmented copy-number variation (CNV) profiles used to define chromosome 3 monosomy (mean segment < −0.2) and chromosome 8q gain (mean segment > 0.2) are automatically retrieved via `TCGAbiolinks` if `TCGA_UVM_chromosome_arm_status.csv` is not already present locally.

> **Endpoint Alignment Note:** Microarray cohorts reporting metastasis-free survival rather than overall survival (e.g., GSE22138) were excluded from OS validation to prevent cross-endpoint mismatch.

---

## Software Environment

All analyses were performed in **R 4.4.2 (2024-10-31 ucrt)** on x86_64. Core package versions used to generate the published results:

| Package | Version | Primary Role |
| :--- | :--- | :--- |
| `Seurat` | 4.4.0 | Single-cell preprocessing, module scoring, and visualization |
| `scDblFinder` | 1.20.2 | Doublet identification and removal |
| `celda` (`decontX`) | 1.22.1 | Ambient RNA decontamination |
| `harmony` | 1.2.4 | Diagnostic inter-patient batch-effect audit |
| `DESeq2` | 1.46.0 | Intra-lineage patient-paired pseudo-bulk differential expression |
| `clusterProfiler` | 4.14.6 | KEGG Gene Set Enrichment Analysis (GSEA) |
| `CellChat` | 2.1.2 | Intercellular communication inference (Secreted Signaling DB) |
| `org.Hs.eg.db` | 3.20.0 | Dynamic HGNC symbol to verified Ensembl gene ID mapping |
| `survival` / `survminer` | 3.8.6 / 0.5.2 | Cox regression, KM curves, C-index, and Schoenfeld PH diagnostics |
| `glmnet` | 4.1.10 | Penalized 5-fold cross-validated LASSO-Cox regression |
| `timeROC` | 0.4.1 | Time-dependent 1-, 3-, and 5-year ROC/AUC estimation |
| `rms` | 8.1.1 | Bootstrap validation, 3-year calibration, VIF, and nomogram |
| `dcurves` | 0.5.1.9000 | 3-year Decision Curve Analysis (DCA) |
| `TCGAbiolinks` | 2.34.1 | TCGA-UVM segmented CNV retrieval (chr3 / chr8q arm status) |
| `maftools` | 2.22.0 | Somatic mutation profiling and TMB calculation (30 Mb capture) |
| `GSVA` | 2.0.7 | Bulk `ssGSEA` immune-cell infiltration estimation |
| `AUCell` | 1.28.0 | Single-cell gene-set activity validation |

---

## Quick Start

Execute the scripts sequentially from the repository root directory:

```bash
# 0. Verify and install required R/Bioconductor/GitHub packages
Rscript scripts/00_install_packages.R

# 1. Single-cell QC, doublet removal, DecontX, 7-lineage annotation, and Harmony audit
Rscript scripts/01_scRNA_QC_annotation_and_Harmony_audit.R

# 2. Intra-lineage DESeq2 confounding audit, 11-patient LOPO, KEGG GSEA, and stress consistency
Rscript scripts/02_intralineage_pseudobulk_and_stress_audit.R

# 3. Primary 1:1 CellChat inference and dual five-seed sensitivity audits
Rscript scripts/03_cellchat_primary_and_sensitivity.R

# 4. Verified Ensembl mapping, 4-gene LASSO-Cox model, 10x5 nested CV, and bootstrap auditing
Rscript scripts/04_TCGA_prognostic_model_nestedCV_bootstrap.R

# 5. Primary/stratified/high-EPV multivariate Cox, PH/VIF diagnostics, nomogram, and 3-year DCA
Rscript scripts/05_multivariate_cox_nomogram_DCA.R

# 6. Somatic mutations, TMB, canonical ssGSEA, checkpoints, HLA, modified IPS, and scRNA AUCell
Rscript scripts/06_multiomics_mutation_immune_AUCell.R
```

---

## Key Reproducibility Specifications

- **Random Seeds**
  - Primary preprocessing, CellChat global 1:1 downsampling, LASSO-Cox fitting, and bootstrap resampling: `set.seed(2026)`
  - Dual five-seed CellChat sensitivity analyses (unstratified 80% and patient-stratified 1:1 matching): seeds `101, 202, 303, 404, 505`
  - Repeated event-stratified nested 5-fold cross-validation (50 outer folds): 10 seeds (`2026` to `2926` in steps of `100`)
- **Final 4-Gene Prognostic Formula** (`TCGA-UVM` STAR-FPKM `log2[FPKM + 1]` mapped via `org.Hs.eg.db`):
  ```text
  Risk Score = (-1.62860 * BRK1) + (0.42487 * RPN2) + (0.01945 * STT3A) - (0.54259 * WASF2)
  ```
  - Verified Ensembl IDs: `BRK1` (`ENSG00000254999`), `RPN2` (`ENSG00000118705`), `STT3A` (`ENSG00000134910`), `WASF2` (`ENSG00000158195`)
  - Full-cohort median cutoff: `-10.9513` (Low-risk *n* = 40; High-risk *n* = 40)
- **Canonical Gene Sets**: All Core12-DRS, Ext11, Full23-DRS, independent stress-response modules (UPR, autophagy, oxidative stress), bulk `ssGSEA` immune markers, modified IPS modules, and single-cell `AUCell` panels exactly match **Supplementary Tables S1 and S13** of the manuscript.

---

## Disclaimer

This is a retrospective computational study based on publicly accessible cohorts without direct *in vitro* or *in vivo* experimental validation. Predicted intercellular signaling axes (e.g., `MDK–NCL`) and modified *in silico* Immunophenoscore (IPS) surrogates are strictly hypothesis-generating and do not represent experimentally confirmed causal mechanisms or clinical immunotherapy outcomes.

---

## License

This project is licensed under the [MIT License](LICENSE).

## Citation

If you use this code in your research, please cite the accompanying manuscript (full bibliographic citation and DOI will be updated upon publication).