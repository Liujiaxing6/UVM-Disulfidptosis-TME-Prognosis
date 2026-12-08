# ==============================================================================
# Script 01: Environment Setup, Single-Cell RNA-seq Quality Control, Doublet
#            Removal, Ambient RNA Decontamination, Canonical Lineage Annotation,
#            and Diagnostic Harmony Integration Audit (GSE139829; BM1-BM11)
#
# Project:   A Disulfidptosis-Associated Transcriptomic Signature Reflects Tumor
#            Microenvironment Composition and Prognosis in Uveal Melanoma
# License:   MIT License (Copyright (c) 2026 Jiaxing Liu)
#            Permission is hereby granted, free of charge, to any person
#            obtaining a copy of this software to use, copy, modify, merge,
#            publish, distribute, sublicense, and/or sell copies of the software
#            subject to inclusion of this copyright notice. THE SOFTWARE IS
#            PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND.
#
# Tested Environment: R 4.4.2 (2024-10-31 ucrt)
# Manuscript Outputs:
#   - figures/Figure_1A_UMAP.pdf
#   - figures/Figure_1B_Cell_Composition.pdf
#   - figures/Figure_1C_Marker_DotPlot.pdf
#   - figures/Figure_S1A_PreQC_Violin.pdf
#   - figures/Figure_S1B_Harmony_Before_After.pdf
#   - results/Table_QC_Audit_Doublet_Ambient.csv
#   - results/Table_Cluster_Annotation_Mapping.csv
#   - results/Stage1_Audited_Objects.RData
# ==============================================================================

rm(list = ls())
while (!is.null(dev.list())) dev.off()
set.seed(2026)

# ------------------------------------------------------------------------------
# 0. Dependency Audit & Optional Package Installation (Full Pipeline)
# ------------------------------------------------------------------------------
auto_install_missing <- FALSE  # Set to TRUE on a fresh environment to install missing packages

cran_pkgs <- c(
  "Seurat", "ggplot2", "dplyr", "tidyr", "stringr", "Matrix", "patchwork",
  "RColorBrewer", "corrplot", "ggrepel", "pheatmap", "circlize", "ggalluvial",
  "survival", "survminer", "glmnet", "timeROC", "rms", "dcurves", "ggpubr",
  "harmony", "scales", "remotes", "BiocManager"
)

bioc_pkgs <- c(
  "SingleCellExperiment", "scDblFinder", "celda", "DESeq2", "clusterProfiler",
  "org.Hs.eg.db", "AnnotationDbi", "EnhancedVolcano", "ComplexHeatmap",
  "TCGAbiolinks", "maftools", "GSVA", "AUCell"
)

if (auto_install_missing) {
  miss_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss_cran) > 0) install.packages(miss_cran, dependencies = TRUE)
  
  miss_bioc <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss_bioc) > 0) BiocManager::install(miss_bioc, ask = FALSE, update = FALSE)
  
  if (!requireNamespace("CellChat", quietly = TRUE)) {
    remotes::install_github("jinworks/CellChat", upgrade = "never")
  }
}

cat("=== Core Pipeline Package Version Audit ===\n")
audit_pkgs <- c(
  "Seurat", "scDblFinder", "celda", "harmony", "DESeq2", "clusterProfiler",
  "CellChat", "org.Hs.eg.db", "survival", "survminer", "glmnet", "timeROC",
  "rms", "dcurves", "TCGAbiolinks", "maftools", "GSVA", "AUCell"
)
for (p in audit_pkgs) {
  ver <- if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "NOT INSTALLED"
  cat(sprintf("  %-18s : %s\n", p, ver))
}
cat("\n")

suppressPackageStartupMessages({
  library(Seurat)
  library(SingleCellExperiment)
  library(scDblFinder)
  library(celda)
  library(harmony)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(scales)
})

# Directory setup (execute from repository root)
data_dir <- file.path("data", "GSE139829")
res_dir  <- "results"
fig_dir  <- "figures"
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

theme_sci <- function(base_size = 14) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = base_size + 1),
      axis.text  = element_text(color = "black"),
      axis.title = element_text(color = "black")
    )
}

samples <- paste0("BM", 1:11)

# ------------------------------------------------------------------------------
# 1. Pre-QC Diagnostic Violin Plot for Representative Samples (BM1-BM3; Fig. S1A)
# ------------------------------------------------------------------------------
cat("[1/5] Generating pre-QC diagnostic plot for BM1-BM3...\n")
rep_samples <- c("BM1", "BM2", "BM3")
raw_list <- lapply(rep_samples, function(s) {
  mtx <- Read10X(file.path(data_dir, s))
  colnames(mtx) <- paste(colnames(mtx), s, sep = "_")
  seu <- CreateSeuratObject(counts = mtx, project = s)
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
  seu
})
seu_raw_rep <- merge(raw_list[[1]], y = raw_list[-1])

pdf(file.path(fig_dir, "Figure_S1A_PreQC_Violin.pdf"), width = 10, height = 5)
print(
  VlnPlot(
    seu_raw_rep,
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
    ncol = 3, pt.size = 0.1, group.by = "orig.ident"
  ) & theme(axis.title.x = element_blank())
)
dev.off()
rm(raw_list, seu_raw_rep); gc()

# ------------------------------------------------------------------------------
# 2. Sample-Wise QC Filtering, scDblFinder Doublet Removal, and DecontX
# ------------------------------------------------------------------------------
cat("[2/5] Running QC, scDblFinder, and DecontX across BM1-BM11...\n")
obj_list_rna <- list()
obj_list_raw <- list()
qc_audit     <- list()

for (s in samples) {
  cat(sprintf("  Processing sample: %s\n", s))
  tmp <- Read10X(file.path(data_dir, s))
  colnames(tmp) <- paste(colnames(tmp), s, sep = "_")
  seu <- CreateSeuratObject(counts = tmp, project = s)
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
  
  # Quality-control thresholds
  seu <- subset(
    seu,
    subset = nFeature_RNA > 200 & nFeature_RNA < 5000 &
      nCount_RNA > 400 & percent.mt < 10
  )
  cells_pre_dbl <- ncol(seu)
  
  if (cells_pre_dbl > 100) {
    # Doublet removal
    sce <- as.SingleCellExperiment(seu)
    sce <- scDblFinder(sce)
    seu$scDblFinder.class <- sce$scDblFinder.class[match(colnames(seu), colnames(sce))]
    cells_post_dbl <- sum(seu$scDblFinder.class == "singlet", na.rm = TRUE)
    seu <- subset(seu, scDblFinder.class == "singlet")
    
    # Ambient RNA decontamination
    counts_raw <- GetAssayData(seu, assay = "RNA", slot = "counts")
    decont_res <- tryCatch(
      decontX(counts_raw),
      error = function(e) {
        cat(sprintf("    Warning: DecontX failed for %s (%s); retaining raw counts.\n", s, conditionMessage(e)))
        NULL
      }
    )
    
    if (!is.null(decont_res)) {
      seu[["RAW"]] <- CreateAssayObject(counts = counts_raw)
      seu[["RNA"]] <- CreateAssayObject(counts = round(decont_res$decontXcounts))
      ambient_rate <- mean(decont_res$contamination, na.rm = TRUE)
    } else {
      seu[["RAW"]] <- CreateAssayObject(counts = counts_raw)
      seu[["RNA"]] <- CreateAssayObject(counts = counts_raw)
      ambient_rate <- NA_real_
    }
    
    qc_audit[[s]] <- data.frame(
      Sample               = s,
      Cells_Pre_Doublet    = cells_pre_dbl,
      Cells_Post_Doublet   = cells_post_dbl,
      Final_QC_Cells       = ncol(seu),
      Doublet_Rate_Pct     = round((cells_pre_dbl - cells_post_dbl) / cells_pre_dbl * 100, 2),
      Ambient_RNA_Rate_Pct = ifelse(is.na(ambient_rate), NA_real_, round(ambient_rate * 100, 2)),
      stringsAsFactors     = FALSE
    )
    
    obj_list_rna[[s]] <- GetAssayData(seu, assay = "RNA", slot = "counts")
    obj_list_raw[[s]] <- GetAssayData(seu, assay = "RAW", slot = "counts")
  }
  rm(list = intersect(c("tmp", "seu", "sce", "counts_raw", "decont_res"), ls()))
  gc()
}

qc_df <- do.call(rbind, qc_audit)
rownames(qc_df) <- NULL
write.csv(qc_df, file.path(res_dir, "Table_QC_Audit_Doublet_Ambient.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 3. Merge, Log-Normalize, PCA, UMAP, and Louvain Clustering (Unintegrated)
# ------------------------------------------------------------------------------
cat("[3/5] Merging samples and running PCA, UMAP, and Louvain clustering...\n")
seurat_clean <- CreateSeuratObject(counts = do.call(cbind, obj_list_rna), project = "UVM")
seurat_clean[["RAW"]] <- CreateAssayObject(counts = do.call(cbind, obj_list_raw))
seurat_clean$Patient_ID <- factor(gsub(".*_", "", colnames(seurat_clean)), levels = samples)
seurat_clean[["percent.mt"]] <- PercentageFeatureSet(seurat_clean, pattern = "^MT-")
seurat_clean <- subset(seurat_clean, subset = nFeature_RNA > 200)
rm(obj_list_rna, obj_list_raw); gc()

seurat_clean <- NormalizeData(seurat_clean, verbose = FALSE) %>%
  FindVariableFeatures(verbose = FALSE) %>%
  ScaleData(verbose = FALSE) %>%
  RunPCA(verbose = FALSE) %>%
  RunUMAP(dims = 1:20, verbose = FALSE) %>%
  FindNeighbors(dims = 1:20, verbose = FALSE) %>%
  FindClusters(resolution = 0.5, verbose = FALSE)

# ------------------------------------------------------------------------------
# 4. Canonical Lineage Annotation & Exclusion of Retinal Photoreceptors
# ------------------------------------------------------------------------------
cat("[4/5] Annotating seven TME/malignant lineages...\n")
marker_list <- list(
  Tumor_Cells         = c("PMEL", "MLANA", "MITF"),
  Monocyte_Macrophage = c("CD68", "C1QA", "CD14", "S100A8"),
  CD8_T_Cells         = c("CD8A", "GZMK"),
  CD4_T_Cells         = c("CD4", "IL7R"),
  B_Cells             = c("MS4A1", "CD79A"),
  Endothelial         = c("PECAM1", "VWF"),
  Fibroblasts         = c("DCN", "COL1A1"),
  Photoreceptor       = c("RHO", "SAG", "RCVRN")
)

for (ct in names(marker_list)) {
  genes_use <- intersect(marker_list[[ct]], rownames(seurat_clean))
  if (length(genes_use) > 0) {
    seurat_clean <- AddModuleScore(seurat_clean, features = list(genes_use), name = paste0(ct, "_score"))
  } else {
    seurat_clean[[paste0(ct, "_score1")]] <- 0
  }
}

score_cols <- paste0(names(marker_list), "_score1")
cluster_scores <- seurat_clean@meta.data %>%
  group_by(seurat_clusters) %>%
  summarise(across(all_of(score_cols), mean), .groups = "drop")

cluster_ann <- apply(
  cluster_scores[, -1], 1,
  function(x) if (max(x) > 0) names(marker_list)[which.max(x)] else "Unknown"
)
names(cluster_ann) <- cluster_scores$seurat_clusters

cluster_mapping_df <- data.frame(
  Cluster           = names(cluster_ann),
  Assigned_CellType = unname(cluster_ann),
  Cell_Count        = as.numeric(table(seurat_clean$seurat_clusters)[names(cluster_ann)]),
  stringsAsFactors  = FALSE
)
write.csv(
  cbind(cluster_mapping_df, as.data.frame(cluster_scores[, -1])),
  file.path(res_dir, "Table_Cluster_Annotation_Mapping.csv"),
  row.names = FALSE
)

seurat_clean$cell_type <- unname(cluster_ann[as.character(seurat_clean$seurat_clusters)])
seurat_clean <- subset(seurat_clean, cell_type != "Photoreceptor" & cell_type != "Unknown")
Idents(seurat_clean) <- "cell_type"

seurat_tumor <- subset(seurat_clean, cell_type == "Tumor_Cells")

cat(sprintf(
  "Retained %d quality-controlled cells (%d malignant cells) across %d patients.\n",
  ncol(seurat_clean), ncol(seurat_tumor), length(unique(seurat_clean$Patient_ID))
))
cat(sprintf(
  "Median nFeature_RNA = %.0f | Median nCount_RNA = %.0f | Median percent.mt = %.2f%%\n",
  median(seurat_clean$nFeature_RNA, na.rm = TRUE),
  median(seurat_clean$nCount_RNA, na.rm = TRUE),
  median(seurat_clean$percent.mt, na.rm = TRUE)
))

# ------------------------------------------------------------------------------
# 5. Export Figure 1A-C, Diagnostic Harmony Audit (Fig. S1B), and RData
# ------------------------------------------------------------------------------
cat("[5/5] Generating figures and saving Stage1_Audited_Objects.RData...\n")

# Figure 1A: UMAP across seven lineages
p_umap <- DimPlot(seurat_clean, group.by = "cell_type", label = TRUE, repel = TRUE, label.size = 5) +
  theme_sci() + labs(title = "UMAP of UVM Microenvironment")
ggsave(file.path(fig_dir, "Figure_1A_UMAP.pdf"), p_umap, width = 9, height = 7)

# Figure 1B: Lineage proportions across 11 patients
pt_ct_df <- as.data.frame(table(seurat_clean$Patient_ID, seurat_clean$cell_type))
colnames(pt_ct_df) <- c("Patient", "CellType", "Count")
p_comp <- ggplot(pt_ct_df, aes(x = Patient, y = Count, fill = CellType)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  theme_sci() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "TME Cell Composition", x = "Patient", y = "Proportion")
ggsave(file.path(fig_dir, "Figure_1B_Cell_Composition.pdf"), p_comp, width = 8, height = 5)

# Figure 1C: Canonical marker dot plot
canonical_genes <- intersect(
  unique(unlist(marker_list[names(marker_list) != "Photoreceptor"])),
  rownames(seurat_clean)
)
p_dot <- DotPlot(seurat_clean, features = canonical_genes, group.by = "cell_type") +
  theme_sci() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.text.y = element_text(size = 11)) +
  labs(title = "Canonical Marker Expression", x = "Genes", y = "Cell Types")
ggsave(file.path(fig_dir, "Figure_1C_Marker_DotPlot.pdf"), p_dot, width = 12, height = 6)

# Figure S1B: Diagnostic Harmony integration audit (batch-effect check only)
p_before <- DimPlot(seurat_clean, reduction = "umap", group.by = "Patient_ID", pt.size = 0.1) +
  ggtitle("Before Harmony (Unintegrated)") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "none")

seurat_harmony <- RunHarmony(seurat_clean, group.by.vars = "Patient_ID", plot_convergence = FALSE)
seurat_harmony <- RunUMAP(seurat_harmony, reduction = "harmony", dims = 1:20, verbose = FALSE)

p_after <- DimPlot(seurat_harmony, reduction = "umap", group.by = "Patient_ID", pt.size = 0.1) +
  ggtitle("After Harmony Integration") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))

pdf(file.path(fig_dir, "Figure_S1B_Harmony_Before_After.pdf"), width = 14, height = 6)
print(p_before | p_after)
dev.off()

save(
  seurat_clean, seurat_tumor, qc_df, cluster_mapping_df,
  file = file.path(res_dir, "Stage1_Audited_Objects.RData")
)
writeLines(capture.output(sessionInfo()), file.path(res_dir, "sessionInfo_01_scRNA.txt"))
cat("Completed: Script 01 finished successfully.\n")