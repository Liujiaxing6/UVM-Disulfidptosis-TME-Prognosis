# ==============================================================================
# Script 06: Multi-Omics Somatic Mutation Landscape (maftools), Canonical Bulk
#            ssGSEA Immune Infiltration, Immune Checkpoints, HLA Expression,
#            Modified in silico Immunophenoscore (IPS), and Single-Cell AUCell
#            Validation (TCGA-UVM & GSE139829)
#
# Project:   A Disulfidptosis-Associated Transcriptomic Signature Reflects Tumor
#            Microenvironment Composition and Prognosis in Uveal Melanoma
# License:   MIT License (Copyright (c) 2026 Jiaxing Liu)
#
# Manuscript Outputs:
#   - figures/Figure_6A_coOncoplot.pdf
#   - figures/Figure_6B_ssGSEA_Immune.pdf
#   - figures/Figure_6C_Gene_Immune_Correlation.pdf
#   - figures/Figure_6D_Modified_IPS.pdf
#   - figures/Figure_6E_TMB_vs_RiskScore.pdf
#   - figures/Figure_6F_Immune_Checkpoints.pdf
#   - figures/Figure_S5A_SingleCell_AUCell.pdf
#   - figures/Figure_S5B_HLA_Expression.pdf
#   - figures/Figure_S5C_TMB_Comparison.pdf
#   - results/Table_Driver_Mutations_Fisher.csv
#   - results/Table_Gene_Immune_Spearman.csv
#   - results/Table_S13_PartA_Stats_FDR.csv
#   - results/Table_S13_PartB_GeneSets.csv
#   - results/Table_SingleCell_AUCell_Summary.csv
#   - results/Stage6_MultiOmics_Immune_AUCell.RData
# ==============================================================================

rm(list = ls())
while (!is.null(dev.list())) dev.off()
set.seed(2026)

suppressPackageStartupMessages({
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(maftools)
  library(GSVA)
  library(AUCell)
  library(Seurat)
  library(corrplot)
  library(ggplot2)
  library(ggpubr)
  library(dplyr)
  library(tidyr)
})

options(stringsAsFactors = FALSE)

data_dir <- file.path("data", "TCGA-UVM")
res_dir  <- "results"
fig_dir  <- "figures"
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

stage4_rdata <- file.path(res_dir, "Stage4_Prognostic_Model_PlanA.RData")
stage1_rdata <- file.path(res_dir, "Stage1_Audited_Objects.RData")
mut_file     <- file.path(data_dir, "TCGA-UVM.somaticmutation_wxs.tsv")

if (!file.exists(stage4_rdata)) stop("Missing results/Stage4_Prognostic_Model_PlanA.RData. Run Script 04 first.")
if (!file.exists(mut_file))     stop("Missing data/TCGA-UVM/TCGA-UVM.somaticmutation_wxs.tsv.")

load(stage4_rdata)

# Formatting & annotation helpers
fmt_p4 <- function(p) ifelse(is.na(p) | is.null(p), "NA", ifelse(p < 0.001, "< 0.001", sprintf("%.4f", p)))
fmt_med_iqr <- function(x, digits = 3) {
  x <- as.numeric(na.omit(x))
  if (length(x) == 0) return("NA")
  sprintf(paste0("%.", digits, "f [%.", digits, "f-%.", digits, "f]"),
          median(x), quantile(x, 0.25), quantile(x, 0.75))
}

fdr_to_stars <- function(q, show_ns = FALSE) {
  ifelse(is.na(q), "",
         ifelse(q < 0.001, "***",
                ifelse(q < 0.01, "**",
                       ifelse(q < 0.05, "*", ifelse(show_ns, "ns", "")))))
}

upper_whisker <- function(x) {
  x <- as.numeric(na.omit(x))
  if (length(x) == 0) return(0)
  q3  <- as.numeric(quantile(x, 0.75))
  iqr <- IQR(x)
  min(max(x), q3 + 1.5 * iqr)
}

map_symbols_to_expr <- function(symbols, expr_mat) {
  syms <- unique(symbols)
  mp <- suppressMessages(
    AnnotationDbi::select(org.Hs.eg.db, keys = syms, columns = "ENSEMBL", keytype = "SYMBOL")
  )
  mp <- mp[!is.na(mp$ENSEMBL) & mp$ENSEMBL %in% rownames(expr_mat), , drop = FALSE]
  res <- character(0)
  for (s in syms) {
    cand <- unique(mp$ENSEMBL[mp$SYMBOL == s])
    if (length(cand) == 0) next
    if (length(cand) > 1) {
      cand <- cand[which.max(rowMeans(expr_mat[cand, , drop = FALSE], na.rm = TRUE))]
    }
    res[s] <- cand
  }
  res
}

# Patient-level log2(FPKM + 1) expression matrix
expr_pat <- expr_mat_sample
colnames(expr_pat) <- substr(colnames(expr_pat), 1, 12)
expr_pat <- expr_pat[, !duplicated(colnames(expr_pat)), drop = FALSE]

# ------------------------------------------------------------------------------
# 1. Somatic Mutation Landscape & TMB Profiling (Fig. 6A, 6E, S5C)
# ------------------------------------------------------------------------------
cat("[1/6] Running maftools somatic mutation and TMB analysis...\n")
tcga_mut <- read.delim(mut_file, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
mut_df <- tcga_mut[, c("sample", "gene", "chrom", "start", "end", "ref", "alt", "effect", "Amino_Acid_Change")]
colnames(mut_df) <- c(
  "Tumor_Sample_Barcode", "Hugo_Symbol", "Chromosome", "Start_Position",
  "End_Position", "Reference_Allele", "Tumor_Seq_Allele2",
  "Variant_Classification", "Protein_Change"
)

mut_df$Variant_Classification[grepl("(?i)missense", mut_df$Variant_Classification)] <- "Missense_Mutation"
mut_df$Variant_Classification[grepl("(?i)frameshift.*ins|insertion", mut_df$Variant_Classification)] <- "Frame_Shift_Ins"
mut_df$Variant_Classification[grepl("(?i)frameshift", mut_df$Variant_Classification)] <- "Frame_Shift_Del"
mut_df$Variant_Classification[grepl("(?i)stop_gained", mut_df$Variant_Classification)] <- "Nonsense_Mutation"
mut_df$Variant_Classification[grepl("(?i)stop_lost", mut_df$Variant_Classification)] <- "Nonstop_Mutation"
mut_df$Variant_Classification[grepl("(?i)inframe_deletion", mut_df$Variant_Classification)] <- "In_Frame_Del"
mut_df$Variant_Classification[grepl("(?i)inframe_insertion", mut_df$Variant_Classification)] <- "In_Frame_Ins"
mut_df$Variant_Classification[grepl("(?i)splice", mut_df$Variant_Classification)] <- "Splice_Site"
mut_df$Variant_Classification[grepl("(?i)start_lost", mut_df$Variant_Classification)] <- "Translation_Start_Site"

valid_vc <- c(
  "Missense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
  "Nonsense_Mutation", "Nonstop_Mutation", "In_Frame_Del",
  "In_Frame_Ins", "Splice_Site", "Translation_Start_Site"
)
mut_df$Variant_Classification[!mut_df$Variant_Classification %in% valid_vc] <- "Silent"

rl <- nchar(as.character(mut_df$Reference_Allele))
al <- nchar(as.character(mut_df$Tumor_Seq_Allele2))
mut_df$Variant_Type <- "SNP"
mut_df$Variant_Type[!is.na(rl) & !is.na(al) & (rl > al | mut_df$Tumor_Seq_Allele2 == "-")] <- "DEL"
mut_df$Variant_Type[!is.na(rl) & !is.na(al) & (rl < al | mut_df$Reference_Allele == "-")] <- "INS"
mut_df$Tumor_Sample_Barcode <- substr(mut_df$Tumor_Sample_Barcode, 1, 12)

clin_maf <- tcga_full[, c("Patient_ID", "RiskGroup", "RiskScore", "OS.time", "OS", "Stage_raw", "BAP1_Mut", "Monosomy3")]
colnames(clin_maf)[1] <- "Tumor_Sample_Barcode"
clin_maf$Tumor_Sample_Barcode <- as.character(clin_maf$Tumor_Sample_Barcode)
clin_maf$RiskGroup_chr        <- as.character(clin_maf$RiskGroup)

mut_df   <- mut_df[mut_df$Tumor_Sample_Barcode %in% clin_maf$Tumor_Sample_Barcode, ]
uvm_maf  <- read.maf(maf = mut_df, clinicalData = clin_maf, isTCGA = TRUE, verbose = FALSE)
maf_high <- subsetMaf(maf = uvm_maf, clinQuery = "RiskGroup_chr == 'High'", isTCGA = TRUE, verbose = FALSE)
maf_low  <- subsetMaf(maf = uvm_maf, clinQuery = "RiskGroup_chr == 'Low'",  isTCGA = TRUE, verbose = FALSE)

n_hi <- sum(clin_maf$RiskGroup == "High")
n_lo <- sum(clin_maf$RiskGroup == "Low")

# Figure 6A: Co-oncoplot of top 15 mutated genes
pdf(file.path(fig_dir, "Figure_6A_coOncoplot.pdf"), width = 10, height = 6)
coOncoplot(
  m1 = maf_high, m2 = maf_low,
  m1Name = sprintf("High Risk (n = %d)", n_hi),
  m2Name = sprintf("Low Risk (n = %d)",  n_lo),
  genes  = uvm_maf@gene.summary$Hugo_Symbol[1:15],
  removeNonMutated = FALSE
)
dev.off()

# Driver mutation Fisher exact test table
classic_drivers <- c("GNAQ", "GNA11", "BAP1", "EIF1AX", "SF3B1", "CYSLTR2", "PLCB4")
driver_mut_tbl <- do.call(rbind, lapply(classic_drivers, function(g) {
  mut_pts <- unique(uvm_maf@data$Tumor_Sample_Barcode[uvm_maf@data$Hugo_Symbol == g])
  is_m    <- clin_maf$Tumor_Sample_Barcode %in% mut_pts
  hi_m    <- sum(is_m & clin_maf$RiskGroup == "High")
  lo_m    <- sum(is_m & clin_maf$RiskGroup == "Low")
  tb      <- table(factor(is_m, levels = c(FALSE, TRUE)), clin_maf$RiskGroup)
  fp      <- if (all(dim(tb) == c(2, 2))) fisher.test(tb)$p.value else NA_real_
  data.frame(
    Gene      = g,
    High_Mut  = sprintf("%d/%d (%.1f%%)", hi_m, n_hi, hi_m / n_hi * 100),
    Low_Mut   = sprintf("%d/%d (%.1f%%)", lo_m, n_lo, lo_m / n_lo * 100),
    Total_Mut = sum(is_m),
    Fisher_P  = fmt_p4(fp),
    stringsAsFactors = FALSE
  )
}))
write.csv(driver_mut_tbl, file.path(res_dir, "Table_Driver_Mutations_Fisher.csv"), row.names = FALSE)
print(driver_mut_tbl, row.names = FALSE)

# TMB calculation (30 Mb exome capture)
tmb_res <- tmb(maf = uvm_maf, logScale = FALSE, captureSize = 30)
tmb_res <- merge(tmb_res, clin_maf[, c("Tumor_Sample_Barcode", "RiskGroup", "RiskScore")],
                 by = "Tumor_Sample_Barcode")
tmb_wilcox_p <- suppressWarnings(wilcox.test(total_perMB ~ RiskGroup, data = tmb_res)$p.value)
cor_tmb      <- suppressWarnings(cor.test(tmb_res$total_perMB, tmb_res$RiskScore, method = "spearman", exact = FALSE))

cat(sprintf("  TMB: Low = %s vs. High = %s (Wilcoxon P = %s) | Spearman rho = %.3f (P = %s)\n",
            fmt_med_iqr(tmb_res$total_perMB[tmb_res$RiskGroup == "Low"], 3),
            fmt_med_iqr(tmb_res$total_perMB[tmb_res$RiskGroup == "High"], 3),
            fmt_p4(tmb_wilcox_p), as.numeric(cor_tmb$estimate), fmt_p4(cor_tmb$p.value)))

# Figure 6E: TMB (log10 scale) vs. continuous risk score
p_6e <- ggplot(tmb_res, aes(x = RiskScore, y = total_perMB)) +
  geom_point(alpha = 0.72, color = "#2B6CB0", size = 2.2) +
  geom_smooth(method = "lm", se = TRUE, color = "#E41A1C", fill = "#FCA5A5", alpha = 0.25, linewidth = 0.9) +
  scale_y_log10(breaks = c(0.1, 0.3, 1, 3, 10), labels = c("0.1", "0.3", "1", "3", "10")) +
  annotation_logticks(sides = "l", colour = "#475569") +
  theme_classic(base_size = 13) +
  labs(
    x     = "Risk Score",
    y     = "Tumor Mutational Burden (mut/Mb, log10 scale)",
    title = sprintf("TMB vs. Risk Score (Spearman rho = %.3f, P = %.3f)",
                    as.numeric(cor_tmb$estimate), cor_tmb$p.value)
  ) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
        axis.text  = element_text(color = "black"))
ggsave(file.path(fig_dir, "Figure_6E_TMB_vs_RiskScore.pdf"), p_6e, width = 6.4, height = 5.2)

# Figure S5C: TMB comparison across risk groups
p_s5c <- ggplot(tmb_res, aes(x = RiskGroup, y = total_perMB, fill = RiskGroup)) +
  geom_violin(trim = FALSE, alpha = 0.5) +
  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA) +
  geom_jitter(width = 0.1, size = 1.5, color = "grey30", alpha = 0.7) +
  scale_fill_manual(values = c("Low" = "#377EB8", "High" = "#E41A1C")) +
  theme_classic(base_size = 14) +
  labs(x = "Risk Group", y = "Tumor Mutational Burden (mut/Mb)", title = "TMB Comparison") +
  theme(legend.position = "none", plot.title = element_text(hjust = 0.5, face = "bold")) +
  stat_compare_means(method = "wilcox.test", label = "p.format", size = 5)
ggsave(file.path(fig_dir, "Figure_S5C_TMB_Comparison.pdf"), p_s5c, width = 5.5, height = 6)

# ------------------------------------------------------------------------------
# 2. Canonical Bulk ssGSEA Immune Infiltration & Correlation Matrix (Fig. 6B-C)
# ------------------------------------------------------------------------------
cat("\n[2/6] Running canonical bulk ssGSEA immune infiltration profiling...\n")
imm_symbols <- list(
  `CD8+ T cells`    = c("CD8A", "CD8B", "GZMA", "GZMB", "PRF1"),
  `CD4+ T cells`    = c("CD4", "IL7R", "CD3D", "CD3E"),
  `Tregs`           = c("FOXP3", "IL2RA", "CTLA4", "TIGIT"),
  `B cells`         = c("MS4A1", "CD79A", "CD79B", "CD19"),
  `NK cells`        = c("NCR1", "KLRD1", "GNLY", "NKG7"),
  `Macrophages M1`  = c("CD80", "CD86", "NOS2", "CXCL9", "CXCL10"),
  `Macrophages M2`  = c("CD163", "MRC1", "MSR1", "CSF1R"),
  `Dendritic cells` = c("ITGAX", "CD1C", "CLEC9A", "FCER1A", "LAMP3"),
  `MDSC`            = c("ITGAM", "CD33", "S100A8", "S100A9", "ARG1"),
  `Neutrophils`     = c("CSF3R", "FCGR3B", "CXCR2", "S100A8", "S100A9")
)
imm_ensg_sets <- lapply(imm_symbols, function(gs) unname(map_symbols_to_expr(gs, expr_pat)))

ssgsea_mat <- if (packageVersion("GSVA") >= "1.50.0") {
  suppressMessages(gsva(ssgseaParam(expr_pat, imm_ensg_sets)))
} else {
  suppressMessages(gsva(expr_pat, imm_ensg_sets, method = "ssgsea", verbose = FALSE))
}

ssgsea_df <- as.data.frame(t(ssgsea_mat))
ssgsea_df$Patient_ID <- rownames(ssgsea_df)
imm_data <- merge(tcga_full[, c("Patient_ID", "RiskGroup", "RiskScore")], ssgsea_df, by = "Patient_ID")
imm_long <- tidyr::pivot_longer(imm_data, cols = all_of(names(imm_ensg_sets)),
                                names_to = "Cell_Type", values_to = "Score")

imm_stats <- do.call(rbind, lapply(names(imm_ensg_sets), function(ct) {
  l  <- imm_data[[ct]][imm_data$RiskGroup == "Low"]
  h  <- imm_data[[ct]][imm_data$RiskGroup == "High"]
  pv <- suppressWarnings(wilcox.test(h, l)$p.value)
  data.frame(
    Panel        = "Immune Infiltration (ssGSEA)",
    Variable     = ct,
    Low_Med      = round(median(l), 3),
    High_Med     = round(median(h), 3),
    Low_Med_IQR  = fmt_med_iqr(l, 3),
    High_Med_IQR = fmt_med_iqr(h, 3),
    P_value      = pv,
    stringsAsFactors = FALSE
  )
}))
imm_stats$FDR <- p.adjust(imm_stats$P_value, method = "BH")
imm_stats <- imm_stats[order(imm_stats$P_value), ]

# Figure 6B: ssGSEA infiltration boxplot strictly annotated by BH-FDR
cell_ord <- imm_long %>%
  dplyr::group_by(Cell_Type) %>%
  dplyr::summarise(med = median(Score, na.rm = TRUE), .groups = "drop") %>%
  dplyr::arrange(med) %>%
  dplyr::pull(Cell_Type)
imm_long$Cell_Type <- factor(imm_long$Cell_Type, levels = cell_ord)

y_rng_imm <- diff(range(imm_long$Score, na.rm = TRUE))
ann_imm <- imm_long %>%
  dplyr::group_by(Cell_Type, RiskGroup) %>%
  dplyr::summarise(wh = upper_whisker(Score), .groups = "drop") %>%
  dplyr::group_by(Cell_Type) %>%
  dplyr::summarise(y_pos = max(wh) + 0.045 * y_rng_imm, .groups = "drop") %>%
  dplyr::left_join(imm_stats[, c("Variable", "P_value", "FDR")], by = c("Cell_Type" = "Variable")) %>%
  dplyr::mutate(
    Cell_Type = factor(Cell_Type, levels = cell_ord),
    sig_lbl   = fdr_to_stars(FDR, show_ns = FALSE)
  )

p_6b <- ggplot(imm_long, aes(x = Cell_Type, y = Score, fill = RiskGroup)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.85, width = 0.68, position = position_dodge(0.76)) +
  geom_text(
    data = subset(ann_imm, sig_lbl != ""),
    aes(x = Cell_Type, y = y_pos, label = sig_lbl),
    inherit.aes = FALSE, size = 5.2, fontface = "bold", color = "#0F172A"
  ) +
  scale_fill_manual(values = c("Low" = "#377EB8", "High" = "#E41A1C")) +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.14))) +
  theme_classic(base_size = 13) +
  theme(
    axis.text.x     = element_text(angle = 38, hjust = 1, face = "bold", color = "black"),
    axis.text.y     = element_text(color = "black"),
    legend.position = "top",
    plot.caption    = element_text(size = 9.5, color = "#475569", hjust = 1)
  ) +
  labs(
    x       = NULL,
    y       = "ssGSEA Enrichment Score",
    fill    = "Risk Group",
    caption = "Benjamini-Hochberg FDR: * q < 0.05, ** q < 0.01, *** q < 0.001 (unmarked: q >= 0.05)"
  )
ggsave(file.path(fig_dir, "Figure_6B_ssGSEA_Immune.pdf"), p_6b, width = 10.2, height = 5.4)

# Figure 6C: Spearman correlation matrix between risk score, 4 signature genes, & immune populations
model_ensg  <- core12_map[final_genes]
gene_expr_m <- t(expr_pat[unname(model_ensg), , drop = FALSE])
colnames(gene_expr_m) <- names(model_ensg)
gene_df_m <- as.data.frame(gene_expr_m)
gene_df_m$Patient_ID <- rownames(gene_df_m)
corr_data <- merge(imm_data, gene_df_m, by = "Patient_ID")

imm_cols      <- names(imm_ensg_sets)
feat_cols     <- c("RiskScore", names(model_ensg))
all_corr_vars <- c(imm_cols, feat_cols)

cor_full <- cor(corr_data[, all_corr_vars], method = "spearman", use = "complete.obs")
p_res_sp <- suppressWarnings(cor.mtest(corr_data[, all_corr_vars], method = "spearman", exact = FALSE, conf.level = 0.95))
p_full   <- if (!is.null(p_res_sp$p)) p_res_sp$p else p_res_sp$p.mat
dimnames(p_full) <- dimnames(cor_full)

cor_mat <- cor_full[imm_cols, feat_cols, drop = FALSE]
p_mat   <- p_full[imm_cols, feat_cols, drop = FALSE]

pdf(file.path(fig_dir, "Figure_6C_Gene_Immune_Correlation.pdf"),
    width = max(6.5, 2.5 + length(feat_cols) * 1.0), height = 6.2)
corrplot(
  cor_mat, p.mat = p_mat, sig.level = c(0.001, 0.01, 0.05),
  pch.cex = 0.95, insig = "label_sig", pch.col = "black", method = "color",
  col = colorRampPalette(c("#377EB8", "white", "#E41A1C"))(200),
  tl.col = "black", tl.srt = 45, mar = c(0, 0, 1.5, 0)
)
dev.off()

cor_long <- merge(as.data.frame(as.table(cor_mat)), as.data.frame(as.table(p_mat)), by = c("Var1", "Var2"))
colnames(cor_long) <- c("Cell_Type", "Feature", "Spearman_rho", "P_value")
cor_long$Spearman_rho <- round(cor_long$Spearman_rho, 3)
cor_long <- cor_long[order(cor_long$P_value), ]
write.csv(cor_long, file.path(res_dir, "Table_Gene_Immune_Spearman.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 3. Immune Checkpoints & HLA Class I/II Genes (Fig. 6F & Fig. S5B)
# ------------------------------------------------------------------------------
cat("\n[3/6] Profiling immune checkpoints and HLA class I/II genes...\n")
icp_syms <- c("LAG3", "IDO1", "PDCD1", "TIGIT", "SIGLEC15", "HAVCR2", "CTLA4", "CD274")
icp_lbls <- c(
  LAG3 = "LAG3", IDO1 = "IDO1", PDCD1 = "PD-1 (PDCD1)", TIGIT = "TIGIT",
  SIGLEC15 = "SIGLEC15", HAVCR2 = "TIM-3 (HAVCR2)", CTLA4 = "CTLA4", CD274 = "PD-L1 (CD274)"
)
icp_map <- map_symbols_to_expr(icp_syms, expr_pat)
icp_df  <- as.data.frame(t(expr_pat[unname(icp_map), , drop = FALSE]))
colnames(icp_df)  <- unname(icp_lbls[names(icp_map)])
icp_df$Patient_ID <- rownames(icp_df)
icp_data <- merge(tcga_full[, c("Patient_ID", "RiskGroup")], icp_df, by = "Patient_ID")
icp_ord  <- unname(icp_lbls[icp_syms])
icp_long <- tidyr::pivot_longer(icp_data, cols = all_of(icp_ord),
                                names_to = "Checkpoint", values_to = "Expression")
icp_long$Checkpoint <- factor(icp_long$Checkpoint, levels = icp_ord)

icp_stats <- do.call(rbind, lapply(icp_ord, function(ck) {
  l  <- icp_data[[ck]][icp_data$RiskGroup == "Low"]
  h  <- icp_data[[ck]][icp_data$RiskGroup == "High"]
  pv <- suppressWarnings(wilcox.test(h, l)$p.value)
  data.frame(
    Panel        = "Immune Checkpoints (log2 [FPKM + 1])",
    Variable     = ck,
    Low_Med      = round(median(l), 3),
    High_Med     = round(median(h), 3),
    Low_Med_IQR  = fmt_med_iqr(l, 3),
    High_Med_IQR = fmt_med_iqr(h, 3),
    P_value      = pv,
    stringsAsFactors = FALSE
  )
}))
icp_stats$FDR <- p.adjust(icp_stats$P_value, method = "BH")
icp_stats <- icp_stats[order(icp_stats$P_value), ]

# Figure 6F: Immune checkpoints boxplot strictly annotated by BH-FDR
y_rng_icp <- diff(range(icp_long$Expression, na.rm = TRUE))
ann_icp <- icp_long %>%
  dplyr::group_by(Checkpoint, RiskGroup) %>%
  dplyr::summarise(wh = upper_whisker(Expression), .groups = "drop") %>%
  dplyr::group_by(Checkpoint) %>%
  dplyr::summarise(y_pos = max(wh) + 0.055 * y_rng_icp, .groups = "drop") %>%
  dplyr::left_join(icp_stats[, c("Variable", "P_value", "FDR")], by = c("Checkpoint" = "Variable")) %>%
  dplyr::mutate(
    Checkpoint = factor(Checkpoint, levels = icp_ord),
    sig_lbl    = fdr_to_stars(FDR, show_ns = TRUE)
  )

p_6f <- ggplot(icp_long, aes(x = Checkpoint, y = Expression, fill = RiskGroup)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.88, width = 0.68, position = position_dodge(0.76)) +
  geom_text(
    data = subset(ann_icp, sig_lbl != "ns"),
    aes(x = Checkpoint, y = y_pos, label = sig_lbl),
    inherit.aes = FALSE, size = 5.0, fontface = "bold", color = "#0F172A"
  ) +
  geom_text(
    data = subset(ann_icp, sig_lbl == "ns"),
    aes(x = Checkpoint, y = y_pos, label = sig_lbl),
    inherit.aes = FALSE, size = 3.8, fontface = "plain", color = "#475569"
  ) +
  scale_fill_manual(values = c("Low" = "#377EB8", "High" = "#E41A1C")) +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.14))) +
  theme_classic(base_size = 13) +
  theme(
    legend.position = "top",
    axis.text.x     = element_text(angle = 35, hjust = 1, face = "bold", color = "black"),
    axis.text.y     = element_text(color = "black"),
    plot.caption    = element_text(size = 9.5, color = "#475569", hjust = 1)
  ) +
  labs(
    x       = NULL,
    y       = "Expression (log2 [FPKM + 1])",
    fill    = "Risk Group",
    caption = "Benjamini-Hochberg FDR: * q < 0.05, ** q < 0.01, *** q < 0.001, ns: q >= 0.05"
  )
ggsave(file.path(fig_dir, "Figure_6F_Immune_Checkpoints.pdf"), p_6f, width = 9.8, height = 5.4)

# Figure S5B: Five HLA class I & II genes
hla_syms <- c("HLA-A", "HLA-B", "HLA-C", "HLA-DRA", "HLA-DPB1")
hla_map  <- map_symbols_to_expr(hla_syms, expr_pat)
hla_df   <- as.data.frame(t(expr_pat[unname(hla_map), , drop = FALSE]))
colnames(hla_df)  <- names(hla_map)
hla_df$Patient_ID <- rownames(hla_df)
hla_data <- merge(tcga_full[, c("Patient_ID", "RiskGroup")], hla_df, by = "Patient_ID")
hla_long <- tidyr::pivot_longer(hla_data, cols = all_of(names(hla_map)),
                                names_to = "HLA_Gene", values_to = "Expression")

hla_stats <- do.call(rbind, lapply(names(hla_map), function(g) {
  l  <- hla_data[[g]][hla_data$RiskGroup == "Low"]
  h  <- hla_data[[g]][hla_data$RiskGroup == "High"]
  pv <- suppressWarnings(wilcox.test(h, l)$p.value)
  data.frame(
    Panel        = "HLA Genes (log2 [FPKM + 1])",
    Variable     = g,
    Low_Med      = round(median(l), 3),
    High_Med     = round(median(h), 3),
    Low_Med_IQR  = fmt_med_iqr(l, 3),
    High_Med_IQR = fmt_med_iqr(h, 3),
    P_value      = pv,
    stringsAsFactors = FALSE
  )
}))
hla_stats$FDR <- p.adjust(hla_stats$P_value, method = "BH")
hla_stats <- hla_stats[order(hla_stats$P_value), ]

p_s5b <- ggplot(hla_long, aes(x = HLA_Gene, y = Expression, fill = RiskGroup)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.85) +
  scale_fill_manual(values = c("Low" = "#377EB8", "High" = "#E41A1C")) +
  theme_classic(base_size = 13) +
  theme(legend.position = "top",
        axis.text.x = element_text(angle = 35, hjust = 1, face = "bold", color = "black")) +
  labs(x = NULL, y = "Expression (log2 [FPKM + 1])", fill = "Risk Group") +
  stat_compare_means(aes(group = RiskGroup), method = "wilcox.test", label = "p.signif", size = 4.5)
ggsave(file.path(fig_dir, "Figure_S5B_HLA_Expression.pdf"), p_s5b, width = 7.2, height = 5.2)

# ------------------------------------------------------------------------------
# 4. Modified in silico Immunophenoscore (IPS; Fig. 6D)
# ------------------------------------------------------------------------------
cat("\n[4/6] Computing modified in silico Immunophenoscore (IPS) across four scenarios...\n")
ips_modules <- list(
  `MHC module`                   = c("B2M", "HLA-A", "HLA-B", "HLA-C", "HLA-DRA", "HLA-DPB1"),
  `Effector cell (EC) module`    = c("CD8A", "CD8B", "GZMA", "GZMB", "PRF1", "CXCL9", "CXCL10", "IFNG"),
  `Suppressor cell (SC) module`  = c("FOXP3", "IL2RA", "TGFB1", "IL10", "VEGFA"),
  `Checkpoint (CP) module`       = c("PDCD1", "CD274", "CTLA4", "LAG3", "HAVCR2", "TIGIT")
)

ips_z <- t(scale(t(expr_pat)))
calc_ips_mod <- function(syms) {
  ids <- unname(map_symbols_to_expr(syms, ips_z))
  if (length(ids) == 0) return(rep(0, ncol(ips_z)))
  colMeans(ips_z[ids, , drop = FALSE], na.rm = TRUE)
}
scale_0_10 <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (diff(rng) == 0) return(rep(5, length(x)))
  (x - rng[1]) / diff(rng) * 10
}

s_MHC <- calc_ips_mod(ips_modules[[1]])
s_EC  <- calc_ips_mod(ips_modules[[2]])
s_SC  <- calc_ips_mod(ips_modules[[3]])
s_CP  <- calc_ips_mod(ips_modules[[4]])

ips_df <- data.frame(
  Patient_ID     = colnames(ips_z),
  IPS_None       = scale_0_10(s_MHC + s_EC - s_SC - s_CP),
  IPS_PD1_only   = scale_0_10(s_MHC + s_EC - s_SC),
  IPS_CTLA4_only = scale_0_10(s_MHC + s_EC - s_CP),
  IPS_PD1_CTLA4  = scale_0_10(s_MHC + s_EC),
  stringsAsFactors = FALSE
)
ips_data <- merge(tcga_full[, c("Patient_ID", "RiskGroup")], ips_df, by = "Patient_ID")
ips_long <- tidyr::pivot_longer(ips_data, cols = 3:6, names_to = "Therapy_Type", values_to = "IPS_Score")
ips_long$Therapy_Type <- factor(
  ips_long$Therapy_Type,
  levels = c("IPS_None", "IPS_PD1_only", "IPS_CTLA4_only", "IPS_PD1_CTLA4"),
  labels = c("IPS (Baseline)", "IPS (anti-PD-1)", "IPS (anti-CTLA-4)", "IPS (PD-1 + CTLA-4)")
)

ips_stats <- do.call(rbind, lapply(levels(ips_long$Therapy_Type), function(tp) {
  sub <- ips_long[ips_long$Therapy_Type == tp, ]
  l   <- sub$IPS_Score[sub$RiskGroup == "Low"]
  h   <- sub$IPS_Score[sub$RiskGroup == "High"]
  pv  <- suppressWarnings(wilcox.test(h, l)$p.value)
  data.frame(
    Panel        = "Modified IPS (in silico surrogate)",
    Variable     = tp,
    Low_Med      = round(median(l), 3),
    High_Med     = round(median(h), 3),
    Low_Med_IQR  = fmt_med_iqr(l, 3),
    High_Med_IQR = fmt_med_iqr(h, 3),
    P_value      = pv,
    stringsAsFactors = FALSE
  )
}))
ips_stats$FDR <- p.adjust(ips_stats$P_value, method = "BH")
ips_stats <- ips_stats[order(ips_stats$P_value), ]

p_6d <- ggplot(ips_long, aes(x = RiskGroup, y = IPS_Score, fill = RiskGroup)) +
  geom_violin(trim = FALSE, alpha = 0.7) +
  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA) +
  scale_fill_manual(values = c("Low" = "#377EB8", "High" = "#E41A1C")) +
  theme_bw(base_size = 13) +
  facet_wrap(~ Therapy_Type, scales = "free_y") +
  theme(
    legend.position  = "none",
    strip.background = element_rect(fill = "#EFEFEF"),
    strip.text       = element_text(face = "bold", size = 11.5),
    plot.title       = element_text(hjust = 0.5, face = "bold")
  ) +
  labs(
    x     = "Risk Group",
    y     = "Modified Immunophenoscore (IPS)",
    title = "Modified Immunophenoscore (In Silico Surrogate)"
  ) +
  stat_compare_means(method = "wilcox.test", label = "p.format", size = 4)
ggsave(file.path(fig_dir, "Figure_6D_Modified_IPS.pdf"), p_6d, width = 9, height = 7)

# Export combined Table S13 Part A
table_s13_partA <- rbind(imm_stats, icp_stats, hla_stats, ips_stats)
write.csv(table_s13_partA, file.path(res_dir, "Table_S13_PartA_Stats_FDR.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 5. Single-Cell AUCell Validation Across All 7 Lineages (GSE139829; Fig. S5A)
# ------------------------------------------------------------------------------
cat("\n[5/6] Running single-cell AUCell activity validation (GSE139829)...\n")
aucell_sets <- list(
  `4-Gene Prognostic Signature` = final_genes,
  `CD8+ T cells`                = c("CD8A", "CD8B", "GZMK", "GZMB", "PRF1"),
  `Tregs`                       = c("FOXP3", "IL2RA", "CTLA4"),
  `M1 Macrophages`              = c("CD80", "CD86", "NOS2", "CXCL9", "CXCL10"),
  `M2 Macrophages`              = c("CD163", "MRC1", "MSR1", "CSF1R")
)

sc_aucell_summary <- NULL
if (file.exists(stage1_rdata)) {
  load(stage1_rdata)
  gs_sc <- lapply(aucell_sets, function(gs) intersect(gs, rownames(seurat_clean)))
  gs_sc <- gs_sc[vapply(gs_sc, length, integer(1)) > 0]
  
  expr_sc    <- GetAssayData(seurat_clean, assay = "RNA", slot = "data")
  aucell_res <- tryCatch(
    AUCell_run(expr_sc, gs_sc),
    error = function(e) AUCell_run(as.matrix(expr_sc), gs_sc)
  )
  auc_df <- as.data.frame(t(getAUC(aucell_res)))
  auc_df$cell_type <- as.character(seurat_clean$cell_type[match(rownames(auc_df), colnames(seurat_clean))])
  
  sc_aucell_summary <- auc_df %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(dplyr::across(dplyr::all_of(names(gs_sc)), ~ round(mean(.x, na.rm = TRUE), 4)),
                     .groups = "drop")
  write.csv(sc_aucell_summary, file.path(res_dir, "Table_SingleCell_AUCell_Summary.csv"), row.names = FALSE)
  print(as.data.frame(sc_aucell_summary), row.names = FALSE)
  
  auc_long <- tidyr::pivot_longer(auc_df, cols = dplyr::all_of(names(gs_sc)),
                                  names_to = "GeneSet", values_to = "AUC")
  p_s5a <- ggplot(auc_long, aes(x = reorder(cell_type, AUC, median), y = AUC, fill = GeneSet)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.85, linewidth = 0.35) +
    scale_fill_brewer(palette = "Set1") +
    theme_classic(base_size = 13) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1, face = "bold", color = "black"),
      plot.title  = element_text(hjust = 0.5, face = "bold")
    ) +
    labs(
      x     = "Cell Lineage",
      y     = "Single-Cell AUCell Score",
      fill  = "Gene Set",
      title = "Single-Cell AUCell Activity of Risk Signature and Immune Markers"
    )
  ggsave(file.path(fig_dir, "Figure_S5A_SingleCell_AUCell.pdf"), p_s5a, width = 11, height = 5.5)
  rm(seurat_clean, seurat_tumor, expr_sc, aucell_res, auc_df, auc_long); gc()
} else {
  cat("  Warning: results/Stage1_Audited_Objects.RData not found; skipping Figure S5A.\n")
}

# ------------------------------------------------------------------------------
# 6. Export Canonical Gene-Set Reference Table (Table S13 Part B) & Save RData
# ------------------------------------------------------------------------------
cat("\n[6/6] Exporting Table S13 Part B gene sets and saving RData...\n")
pack_sets <- function(panel_lbl, set_list) {
  do.call(rbind, lapply(names(set_list), function(nm) {
    data.frame(
      Panel       = panel_lbl,
      Signature   = nm,
      Gene_Symbol = paste(set_list[[nm]], collapse = ", "),
      Count       = length(set_list[[nm]]),
      stringsAsFactors = FALSE
    )
  }))
}

table_s13_partB <- rbind(
  pack_sets("Bulk ssGSEA Immune Infiltration",          imm_symbols),
  pack_sets("Modified IPS Modules (in silico surrogate)", ips_modules),
  pack_sets("Single-Cell AUCell Validation (Figure S5A)", aucell_sets)
)
write.csv(table_s13_partB, file.path(res_dir, "Table_S13_PartB_GeneSets.csv"), row.names = FALSE)

save(
  driver_mut_tbl, tmb_res, tmb_wilcox_p, cor_tmb,
  imm_data, imm_stats, cor_mat, p_mat, cor_long,
  icp_stats, hla_stats, ips_stats,
  table_s13_partA, table_s13_partB, sc_aucell_summary,
  file = file.path(res_dir, "Stage6_MultiOmics_Immune_AUCell.RData")
)
writeLines(capture.output(sessionInfo()), file.path(res_dir, "sessionInfo_06_multiomics.txt"))
cat("Completed: Script 06 finished successfully.\n")