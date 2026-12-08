# ==============================================================================
# Script 02: Intra-Lineage Cell-Identity Confounding Audit (DESeq2), Tumor-Only
#            Core12-DRS Profiling, 11-Patient LOPO Sensitivity, KEGG GSEA, and
#            Independent Stress-Module Directional Consistency (GSE139829)
#
# Project:   A Disulfidptosis-Associated Transcriptomic Signature Reflects Tumor
#            Microenvironment Composition and Prognosis in Uveal Melanoma
# License:   MIT License (Copyright (c) 2026 Jiaxing Liu)
#
# Manuscript Outputs:
#   - figures/Figure_1D_Score_UMAPs.pdf
#   - figures/Figure_2A_Volcano_TumorCells.pdf
#   - figures/Figure_2B_Independent_Pathway_Genes.pdf
#   - figures/Figure_2C_Pathway_Consistency.pdf
#   - figures/Figure_S2A_Intralineage_DEG_Counts.pdf
#   - figures/Figure_S2B_Ext11_in_Core12.pdf
#   - figures/Figure_S2C_GSEA_Core12.pdf
#   - results/Table_S1_Gene_Sets.csv
#   - results/Table_S2_Patient_Malignant_Counts.csv
#   - results/Table_S3_Intralineage_DEGs.csv
#   - results/Table_S4_Pathway_Consistency.csv
#   - results/Table_LOPO_11Patients_Sensitivity.csv
#   - results/Table_GSEA_KEGG_Core12.csv
#   - results/Stage2_Core12_Audit.RData
# ==============================================================================

rm(list = ls())
while (!is.null(dev.list())) dev.off()
set.seed(2026)

suppressPackageStartupMessages({
  library(Seurat)
  library(DESeq2)
  library(Matrix)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(EnhancedVolcano)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tidyr)
})

options(stringsAsFactors = FALSE)

res_dir <- "results"
fig_dir <- "figures"
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

stage1_rdata <- file.path(res_dir, "Stage1_Audited_Objects.RData")
if (!file.exists(stage1_rdata)) {
  stop("Missing results/Stage1_Audited_Objects.RData. Please run Script 01 first.")
}
load(stage1_rdata)

theme_sci <- function(base_size = 14) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = base_size + 1),
      axis.text  = element_text(color = "black"),
      axis.title = element_text(color = "black")
    )
}

# ------------------------------------------------------------------------------
# 1. Canonical Disulfidptosis & Independent Stress-Response Modules (Table S1)
# ------------------------------------------------------------------------------
drs_core_12 <- c(
  "SLC7A11", "SLC3A2", "RPN1", "RPN2", "STT3A", "STT3B",
  "DDOST", "NCKAP1", "WASF2", "ABI1", "CYFIP1", "BRK1"
)
drs_ext_11 <- c(
  "GYS1", "PGM1", "G6PD", "PGD", "UGP2", "NDUFA11",
  "NDUFS1", "OXSM", "LIPA", "NUBPL", "INF2"
)
drs_full_23 <- c(drs_core_12, drs_ext_11)

upr_genes <- setdiff(c(
  "ATF4", "DDIT3", "XBP1", "ATF6", "ERN1", "EIF2AK3",
  "HERPUD1", "DNAJB9", "SEC61A1", "EDEM1", "HSPA5", "CALR",
  "PDIA3", "PDIA4", "PDIA6", "HYOU1", "MANF", "SDF2L1"
), drs_full_23)

autophagy_genes <- setdiff(c(
  "BECN1", "MAP1LC3B", "SQSTM1", "ATG5", "ATG7", "ATG12",
  "ULK1", "LAMP1", "CTSB", "CTSD", "TFEB", "TFE3"
), drs_full_23)

oxidative_genes <- setdiff(c(
  "NQO1", "HMOX1", "GCLM", "GCLC", "TXNRD1", "TXN", "PRDX1",
  "SRXN1", "NFE2L2", "SOD1", "CAT", "GPX1", "GPX4", "TXN2"
), drs_full_23)

table_s1 <- data.frame(
  Module      = c("Core12-DRS", "Ext11", "Full23-DRS", "UPR", "Autophagy", "Oxidative_Stress"),
  Gene_Symbol = c(
    paste(drs_core_12, collapse = ", "),
    paste(drs_ext_11, collapse = ", "),
    paste(drs_full_23, collapse = ", "),
    paste(upr_genes, collapse = ", "),
    paste(autophagy_genes, collapse = ", "),
    paste(oxidative_genes, collapse = ", ")
  ),
  Count = c(
    length(drs_core_12), length(drs_ext_11), length(drs_full_23),
    length(upr_genes), length(autophagy_genes), length(oxidative_genes)
  ),
  stringsAsFactors = FALSE
)
write.csv(table_s1, file.path(res_dir, "Table_S1_Gene_Sets.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 2. Cross-Lineage Confounding Audit (Pan-TME Scoring; Table S3, Fig. 2A & S2A)
# ------------------------------------------------------------------------------
cat("[1/5] Auditing cell-identity confounding across all seven lineages...\n")
core12_pan <- intersect(drs_core_12, rownames(seurat_clean))
seurat_clean <- AddModuleScore(seurat_clean, features = list(core12_pan), name = "DRS_Core12_Global")

counts_all <- GetAssayData(seurat_clean, assay = "RNA", slot = "counts")
meta_all   <- seurat_clean@meta.data
meta_all$DRS_Score <- meta_all$DRS_Core12_Global1

intralineage_degs <- list()
summary_table_s3  <- data.frame(
  Cell_Lineage          = character(),
  Total_Cells           = numeric(),
  Valid_Paired_Patients = numeric(),
  Significant_DEGs      = numeric(),
  Assigned_Compartment  = character(),
  stringsAsFactors      = FALSE
)

valid_lineages <- unique(as.character(meta_all$cell_type))
valid_lineages <- valid_lineages[!is.na(valid_lineages) & valid_lineages != "Unknown"]

for (ct in valid_lineages) {
  cells_ct <- rownames(meta_all)[meta_all$cell_type == ct]
  if (length(cells_ct) < 200) next
  
  sub_meta <- meta_all[cells_ct, , drop = FALSE]
  med_val  <- median(sub_meta$DRS_Score, na.rm = TRUE)
  sub_meta$DRS_Group <- ifelse(sub_meta$DRS_Score >= med_val, "High_Core12", "Low_Core12")
  sub_meta$pb_id     <- paste(sub_meta$Patient_ID, sub_meta$DRS_Group, sep = "_")
  
  tb_pt <- table(sub_meta$Patient_ID, sub_meta$DRS_Group)
  if (!all(c("High_Core12", "Low_Core12") %in% colnames(tb_pt))) next
  valid_pts <- rownames(tb_pt)[tb_pt[, "High_Core12"] >= 5 & tb_pt[, "Low_Core12"] >= 5]
  if (length(valid_pts) < 3) next
  
  sub_meta_v <- sub_meta[sub_meta$Patient_ID %in% valid_pts, , drop = FALSE]
  pb_ids     <- unique(sub_meta_v$pb_id)
  sub_counts <- counts_all[, rownames(sub_meta_v), drop = FALSE]
  
  # Sparse-matrix column aggregation to prevent memory expansion
  pb_mat <- sapply(pb_ids, function(id) {
    Matrix::rowSums(sub_counts[, sub_meta_v$pb_id == id, drop = FALSE])
  })
  
  col_meta <- data.frame(
    row.names = pb_ids,
    Patient   = factor(vapply(strsplit(pb_ids, "_"), `[`, character(1), 1)),
    Group     = factor(
      ifelse(grepl("High_Core12", pb_ids), "High_Core12", "Low_Core12"),
      levels = c("Low_Core12", "High_Core12")
    )
  )
  
  dds <- DESeqDataSetFromMatrix(countData = pb_mat, colData = col_meta, design = ~ Patient + Group)
  dds <- suppressMessages(DESeq(dds, quiet = TRUE))
  res <- as.data.frame(results(dds, name = "Group_High_Core12_vs_Low_Core12")) %>%
    dplyr::filter(!is.na(padj)) %>%
    dplyr::mutate(Gene = rownames(.), Cell_Lineage = ct) %>%
    dplyr::arrange(padj)
  
  sig_n <- sum(res$padj < 0.05 & abs(res$log2FoldChange) > 0.5, na.rm = TRUE)
  intralineage_degs[[ct]] <- res
  summary_table_s3 <- rbind(summary_table_s3, data.frame(
    Cell_Lineage          = ct,
    Total_Cells           = length(cells_ct),
    Valid_Paired_Patients = length(valid_pts),
    Significant_DEGs      = sig_n,
    Assigned_Compartment  = ifelse(ct == "Tumor_Cells", "Tumor", "TME"),
    stringsAsFactors      = FALSE
  ))
}

summary_table_s3 <- summary_table_s3[order(-summary_table_s3$Significant_DEGs), ]
write.csv(summary_table_s3, file.path(res_dir, "Table_S3_Intralineage_DEGs.csv"), row.names = FALSE)
print(summary_table_s3, row.names = FALSE)

# Figure S2A: Significant DEG counts across lineages
p_s2a <- ggplot(
  summary_table_s3,
  aes(x = reorder(Cell_Lineage, -Significant_DEGs), y = Significant_DEGs, fill = Assigned_Compartment)
) +
  geom_bar(stat = "identity", color = "black", width = 0.6) +
  scale_fill_manual(values = c("Tumor" = "#E41A1C", "TME" = "grey70")) +
  geom_text(aes(label = Significant_DEGs), vjust = -0.5, size = 4) +
  theme_sci() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") +
  labs(
    x = "Cell Lineage",
    y = "Number of Significant DEGs\n(High vs. Low Core12 intra-lineage)",
    title = "Intra-Lineage Transcriptomic Alterations"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15)))
ggsave(file.path(fig_dir, "Figure_S2A_Intralineage_DEG_Counts.pdf"), p_s2a, width = 7, height = 6)

# Figure 2A: Intra-lineage volcano plot within isolated tumor cells (77 DEGs)
res_tumor_pan <- intralineage_degs[["Tumor_Cells"]]
p_2a <- EnhancedVolcano(
  res_tumor_pan,
  lab             = res_tumor_pan$Gene,
  x               = "log2FoldChange",
  y               = "padj",
  pCutoff         = 0.05,
  FCcutoff        = 0.5,
  title           = "Tumor Cells Strictly Isolated: High vs. Low Core12",
  subtitle        = "Intra-lineage patient-paired DESeq2 (~ Patient + Group)",
  pointSize       = 1.5,
  labSize         = 3.5,
  col             = c("grey70", "grey70", "royalblue", "#E41A1C"),
  colAlpha        = 0.7,
  legendPosition  = "right",
  legendLabSize   = 10,
  legendIconSize  = 4.0,
  drawConnectors  = TRUE,
  widthConnectors = 0.5
) + theme_sci()
ggsave(file.path(fig_dir, "Figure_2A_Volcano_TumorCells.pdf"), p_2a, width = 9, height = 7)

# ------------------------------------------------------------------------------
# 3. Tumor-Only Scoring (Core12, Full23, Ext11), Fig. 1D, Table S2, & DESeq2
# ------------------------------------------------------------------------------
cat("[2/5] Scoring Core12, Full23, and Ext11 strictly within isolated tumor cells...\n")
drs_core_exists <- intersect(drs_core_12, rownames(seurat_tumor))
drs_ext_exists  <- intersect(drs_ext_11,  rownames(seurat_tumor))
drs_full_exists <- intersect(drs_full_23, rownames(seurat_tumor))

seurat_tumor <- AddModuleScore(seurat_tumor, features = list(drs_core_exists), name = "DRS_Core12")
seurat_tumor <- AddModuleScore(seurat_tumor, features = list(drs_full_exists), name = "DRS_Full23")
seurat_tumor <- AddModuleScore(seurat_tumor, features = list(drs_ext_exists),  name = "DRS_Ext11")

med_core12 <- median(seurat_tumor$DRS_Core121, na.rm = TRUE)
seurat_tumor$DRS_Core12_Group <- ifelse(
  seurat_tumor$DRS_Core121 >= med_core12, "High_Core12", "Low_Core12"
)
cat(sprintf("  Isolated tumor cells: n = %d | Core12-DRS median = %.4f\n",
            ncol(seurat_tumor), med_core12))

# Figure 1D: Three-panel score UMAPs with explicit subplot titles
make_score_umap <- function(feat, ttl) {
  FeaturePlot(seurat_tumor, features = feat, pt.size = 0.25) +
    scale_color_viridis_c(option = "plasma", name = "Score") +
    theme_classic(base_size = 12) +
    labs(title = ttl) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13, margin = margin(b = 6)),
      axis.text  = element_text(color = "black"),
      axis.title = element_text(color = "black")
    )
}
p_1d <- make_score_umap("DRS_Core121", "Core12-DRS") |
  make_score_umap("DRS_Full231", "Full23-DRS") |
  make_score_umap("DRS_Ext111",  "Ext11-DRS")
ggsave(file.path(fig_dir, "Figure_1D_Score_UMAPs.pdf"), p_1d, width = 15.6, height = 5.2)

# Table S2: Per-patient malignant cell counts & 10,000 Monte-Carlo Fisher test
audit_core12 <- table(seurat_tumor$Patient_ID, seurat_tumor$DRS_Core12_Group)
ft_core12    <- fisher.test(audit_core12, simulate.p.value = TRUE, B = 10000)
table_s2 <- data.frame(
  Patient_ID            = rownames(audit_core12),
  Total_Malignant_Cells = as.numeric(rowSums(audit_core12)),
  High_Core12           = as.numeric(audit_core12[, "High_Core12"]),
  Low_Core12            = as.numeric(audit_core12[, "Low_Core12"]),
  stringsAsFactors      = FALSE
)
write.csv(table_s2, file.path(res_dir, "Table_S2_Patient_Malignant_Counts.csv"), row.names = FALSE)
cat(sprintf("  Per-patient Core12 distribution Fisher exact P = %.4e\n", ft_core12$p.value))

# Dedicated tumor-intrinsic patient-paired DESeq2 (>= 10 cells/state/patient)
run_tumor_deseq2 <- function(seu, valid_pts) {
  sp <- subset(seu, Patient_ID %in% valid_pts)
  sp$pb_id <- paste(sp$Patient_ID, sp$DRS_Core12_Group, sep = "_")
  cnts <- suppressMessages(
    AggregateExpression(sp, group.by = "pb_id", assays = "RNA", slot = "counts")$RNA
  )
  pb_ids <- colnames(cnts)
  um <- unique(sp@meta.data[, c("Patient_ID", "DRS_Core12_Group", "pb_id")])
  rownames(um) <- um$pb_id
  meta <- data.frame(
    row.names = pb_ids,
    Patient   = factor(um[pb_ids, "Patient_ID"]),
    Group     = factor(um[pb_ids, "DRS_Core12_Group"], levels = c("Low_Core12", "High_Core12"))
  )
  dds <- suppressMessages(
    DESeq(DESeqDataSetFromMatrix(cnts, meta, design = ~ Patient + Group), quiet = TRUE)
  )
  as.data.frame(results(dds, name = "Group_High_Core12_vs_Low_Core12")) %>%
    dplyr::filter(!is.na(padj)) %>%
    dplyr::mutate(Gene = rownames(.)) %>%
    dplyr::arrange(padj)
}

valid_pts_tumor <- rownames(audit_core12)[
  audit_core12[, "High_Core12"] >= 10 & audit_core12[, "Low_Core12"] >= 10
]
res_core12 <- run_tumor_deseq2(seurat_tumor, valid_pts_tumor)
n_up_tum   <- sum(res_core12$padj < 0.05 & res_core12$log2FoldChange >  0.5, na.rm = TRUE)
n_dn_tum   <- sum(res_core12$padj < 0.05 & res_core12$log2FoldChange < -0.5, na.rm = TRUE)
cat(sprintf("  Tumor-only DESeq2 DEGs: Up = %d, Down = %d, Total = %d\n",
            n_up_tum, n_dn_tum, n_up_tum + n_dn_tum))

# ------------------------------------------------------------------------------
# 4. Systematic 11-Patient Leave-One-Patient-Out (LOPO) Sensitivity & KEGG GSEA
# ------------------------------------------------------------------------------
cat("[3/5] Running systematic 11-patient LOPO sensitivity analysis...\n")
pts_sorted <- sort(unique(as.character(valid_pts_tumor)))
lopo_df <- do.call(rbind, lapply(pts_sorted, function(pt_drop) {
  res_drop <- run_tumor_deseq2(seurat_tumor, setdiff(valid_pts_tumor, pt_drop))
  mg <- merge(res_core12[, c("Gene", "log2FoldChange")],
              res_drop[, c("Gene", "log2FoldChange")], by = "Gene")
  data.frame(
    Excluded_Patient     = pt_drop,
    Dropped_Tumor_Cells  = sum(seurat_tumor$Patient_ID == pt_drop),
    Spearman_Rho_vs_Full = round(cor(mg[, 2], mg[, 3], method = "spearman", use = "complete.obs"), 4),
    Sig_DEGs             = sum(res_drop$padj < 0.05 & abs(res_drop$log2FoldChange) > 0.5, na.rm = TRUE),
    stringsAsFactors     = FALSE
  )
}))
write.csv(lopo_df, file.path(res_dir, "Table_LOPO_11Patients_Sensitivity.csv"), row.names = FALSE)
cat(sprintf("  11-patient LOPO Spearman rho: median = %.4f (range: %.4f-%.4f)\n",
            median(lopo_df$Spearman_Rho_vs_Full),
            min(lopo_df$Spearman_Rho_vs_Full),
            max(lopo_df$Spearman_Rho_vs_Full)))

cat("[4/5] Running KEGG GSEA on DESeq2 Wald statistics (Fig. S2C)...\n")
res_g   <- res_core12 %>% dplyr::filter(!is.na(stat)) %>% dplyr::arrange(dplyr::desc(stat))
id_map  <- suppressMessages(bitr(res_g$Gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db))
mg_gsea <- merge(res_g, id_map, by.x = "Gene", by.y = "SYMBOL") %>% dplyr::arrange(dplyr::desc(stat))
ranked_stat <- mg_gsea$stat
names(ranked_stat) <- mg_gsea$ENTREZID

gsea_core12 <- tryCatch(
  gseKEGG(ranked_stat, organism = "hsa", pvalueCutoff = 0.05, pAdjustMethod = "BH", verbose = FALSE),
  error = function(e) NULL
)
if (!is.null(gsea_core12) && nrow(gsea_core12@result) > 0) {
  write.csv(as.data.frame(gsea_core12), file.path(res_dir, "Table_GSEA_KEGG_Core12.csv"), row.names = FALSE)
  p_s2c <- dotplot(gsea_core12, showCategory = 15, title = "GSEA KEGG - High Core12 DRS") +
    theme_sci() +
    theme(axis.text.y = element_text(size = 11), plot.margin = margin(10, 30, 10, 10))
  ggsave(file.path(fig_dir, "Figure_S2C_GSEA_Core12.pdf"), p_s2c, width = 10, height = 7)
}

# ------------------------------------------------------------------------------
# 5. Intra-Patient Directional Consistency Auditing (Fig. 2B-C, S2B, Table S4)
# ------------------------------------------------------------------------------
cat("[5/5] Auditing intra-patient directional consistency of independent stress modules...\n")
upr_exists <- intersect(upr_genes, rownames(seurat_tumor))
aut_exists <- intersect(autophagy_genes, rownames(seurat_tumor))
oxi_exists <- intersect(oxidative_genes, rownames(seurat_tumor))

sp_all <- subset(seurat_tumor, Patient_ID %in% valid_pts_tumor)
sp_all$pb_id <- paste(sp_all$Patient_ID, sp_all$DRS_Core12_Group, sep = "_")
pb_cnts_all  <- suppressMessages(
  AggregateExpression(sp_all, group.by = "pb_id", assays = "RNA", slot = "counts")$RNA
)
pb_cpm_all <- apply(pb_cnts_all, 2, function(x) x / sum(x) * 1e6)

calc_consistency_df <- function(genes, tag) {
  rows <- lapply(genes, function(g) {
    if (!g %in% rownames(pb_cpm_all)) return(NULL)
    dirs <- vapply(valid_pts_tumor, function(pt) {
      h <- pb_cpm_all[g, paste0(pt, "_High_Core12")]
      l <- pb_cpm_all[g, paste0(pt, "_Low_Core12")]
      if (is.na(h) || is.na(l)) return(NA_integer_)
      as.integer(h > l)
    }, integer(1))
    data.frame(
      Gene        = g,
      Pathway     = tag,
      Up          = sum(dirs == 1, na.rm = TRUE),
      Total       = sum(!is.na(dirs)),
      Consistency = mean(dirs == 1, na.rm = TRUE) * 100,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

gene_consist_df <- rbind(
  calc_consistency_df(upr_exists, "UPR"),
  calc_consistency_df(aut_exists, "Autophagy"),
  calc_consistency_df(oxi_exists, "Oxidative")
)
ext_consist_df <- calc_consistency_df(drs_ext_exists, "Ext11")

# Pathway-level exact two-sided binomial tests against 50% (Table S4)
table_s4 <- gene_consist_df %>%
  dplyr::group_by(Pathway) %>%
  dplyr::summarise(
    Up_Pairs        = sum(Up),
    Total_Pairs     = sum(Total),
    Consistency_Pct = round(sum(Up) / sum(Total) * 100, 1),
    .groups         = "drop"
  )
table_s4$P_value <- mapply(
  function(u, n) binom.test(u, n, p = 0.5)$p.value,
  table_s4$Up_Pairs, table_s4$Total_Pairs
)
write.csv(table_s4, file.path(res_dir, "Table_S4_Pathway_Consistency.csv"), row.names = FALSE)
print(as.data.frame(table_s4), row.names = FALSE)

# Figure 2B: Gene-level independent stress consistency
p_2b <- ggplot(gene_consist_df, aes(x = reorder(Gene, Consistency), y = Consistency, fill = Pathway)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  scale_fill_manual(values = c("UPR" = "#E64B35", "Oxidative" = "#4DBBD5", "Autophagy" = "#00A087")) +
  geom_hline(yintercept = 50, linetype = "dashed", color = "grey40") +
  theme_sci() +
  theme(axis.text.y = element_text(size = 8)) +
  ylim(0, 100) +
  labs(x = NULL, y = "Consistency (%)", title = "Independent Pathway Genes in Core12 Grouping")
ggsave(file.path(fig_dir, "Figure_2B_Independent_Pathway_Genes.pdf"), p_2b, width = 8, height = 12)

# Figure 2C: Pathway-level directional consistency
table_s4$Label <- ifelse(
  table_s4$P_value < 0.001,
  sprintf("%.1f%%\n(p < 0.001)", table_s4$Consistency_Pct),
  sprintf("%.1f%%\n(p = %.3f)", table_s4$Consistency_Pct, table_s4$P_value)
)
p_2c <- ggplot(table_s4, aes(x = Pathway, y = Consistency_Pct, fill = Pathway)) +
  geom_bar(stat = "identity", width = 0.6) +
  geom_text(aes(label = Label), vjust = -0.3, size = 4) +
  scale_fill_manual(values = c("UPR" = "#E64B35", "Oxidative" = "#4DBBD5", "Autophagy" = "#00A087")) +
  geom_hline(yintercept = 50, linetype = "dashed", color = "grey40", linewidth = 0.8) +
  theme_sci() +
  theme(legend.position = "none", plot.margin = margin(10, 30, 10, 10)) +
  ylim(0, 110) +
  labs(x = NULL, y = "Direction consistency (%)", title = "Pathway Gene Consistency in High-Core12 Tumors")
ggsave(file.path(fig_dir, "Figure_2C_Pathway_Consistency.pdf"), p_2c, width = 8, height = 6)

# Figure S2B: Ext11 consistency under Core12 stratification
p_s2b <- ggplot(ext_consist_df, aes(x = reorder(Gene, Consistency), y = Consistency)) +
  geom_bar(stat = "identity", fill = "#4DAF4A") +
  coord_flip() +
  geom_hline(yintercept = 50, linetype = "dashed", color = "grey40") +
  theme_sci() +
  ylim(0, 100) +
  labs(x = NULL, y = "Consistency (%)", title = "Ext11 Genes Direction in Core12 Grouping")
ggsave(file.path(fig_dir, "Figure_S2B_Ext11_in_Core12.pdf"), p_s2b, width = 8, height = 6)

save(
  seurat_tumor, res_core12, intralineage_degs, summary_table_s3,
  audit_core12, ft_core12, lopo_df, gsea_core12,
  gene_consist_df, ext_consist_df, table_s1, table_s2, table_s4,
  drs_core_12, drs_ext_11, drs_full_23, upr_genes, autophagy_genes, oxidative_genes,
  file = file.path(res_dir, "Stage2_Core12_Audit.RData")
)
writeLines(capture.output(sessionInfo()), file.path(res_dir, "sessionInfo_02_intralineage.txt"))
cat("Completed: Script 02 finished successfully.\n")