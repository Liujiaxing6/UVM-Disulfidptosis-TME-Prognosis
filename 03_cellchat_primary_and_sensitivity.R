# ==============================================================================
# Script 03: Controlled CellChat Intercellular Communication Analysis
#            (Primary 1:1 Downsampling + Dual Five-Seed Sensitivity Audits)
#
# Project:   A Disulfidptosis-Associated Transcriptomic Signature Reflects Tumor
#            Microenvironment Composition and Prognosis in Uveal Melanoma
# License:   MIT License (Copyright (c) 2026 Jiaxing Liu)
#
# Manuscript Outputs:
#   - figures/Figure_3A_Information_Flow_RankNet.pdf
#   - figures/Figure_3B_MK_Bubble.pdf
#   - figures/Figure_3C_MDK_Violin.pdf
#   - figures/Figure_3D_MDK_Paired.pdf
#   - figures/Figure_S3A_High_MK_Chord.pdf
#   - figures/Figure_S3B_Low_MK_Chord.pdf
#   - figures/Figure_S3C_MK_Centrality_Heatmap.pdf
#   - figures/Figure_S3D_MK_Expression_Violin.pdf
#   - results/Table_CellChat_All_Pathways_Primary.csv
#   - results/Table_MDK_Patient_Paired_Pval.csv
#   - results/Table_S5_Primary_MK_TumorLR.csv
#   - results/Table_S6A_CellChat_Sensitivity_Summary.csv
#   - results/Table_S6B_PatientStratified_MDK_NCL_Stability.csv
#   - results/Table_S6_PatientStratified_AllPathways.csv
#   - results/Stage3_CellChat_Audited.RData
# ==============================================================================

rm(list = ls())
while (!is.null(dev.list())) dev.off()
set.seed(2026)

suppressPackageStartupMessages({
  library(Seurat)
  library(CellChat)
  library(ggplot2)
  library(RColorBrewer)
  library(circlize)
  library(dplyr)
  library(tidyr)
})

options(stringsAsFactors = FALSE)

res_dir <- "results"
fig_dir <- "figures"
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

stage1_rdata <- file.path(res_dir, "Stage1_Audited_Objects.RData")
stage2_rdata <- file.path(res_dir, "Stage2_Core12_Audit.RData")
if (!file.exists(stage1_rdata) || !file.exists(stage2_rdata)) {
  stop("Missing Stage 1 or Stage 2 RData objects in results/. Please run Scripts 01-02 first.")
}
load(stage1_rdata)
load(stage2_rdata)

theme_sci <- function(base_size = 14) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = base_size + 1),
      axis.text  = element_text(color = "black"),
      axis.title = element_text(color = "black")
    )
}

# Use human Secreted Signaling subset
CellChatDB.use <- subsetDB(CellChatDB.human, search = "Secreted Signaling")

# Helper: run CellChat pipeline on a single condition
run_cellchat <- function(seu, seed_val = 2026, compute_centrality = FALSE) {
  seu$samples <- "sample1"
  chat <- createCellChat(object = seu, group.by = "ChatGroup")
  chat@DB <- CellChatDB.use
  chat <- subsetData(chat)
  chat <- identifyOverExpressedGenes(chat)
  chat <- identifyOverExpressedInteractions(chat)
  chat <- computeCommunProb(chat, raw.use = TRUE, population.size = FALSE, seed.use = seed_val)
  chat <- filterCommunication(chat, min.cells = 10)
  chat <- computeCommunProbPathway(chat)
  chat <- aggregateNet(chat)
  if (compute_centrality) {
    chat <- netAnalysis_computeCentrality(chat, slot.name = "netP")
  }
  chat
}

# Helper: deduplicate RankNet output and apply Benjamini-Hochberg FDR
extract_ranknet_fdr <- function(chat_merge) {
  rn <- rankNet(chat_merge, mode = "comparison", stacked = TRUE, do.stat = TRUE)
  pw_df <- rn$data[, c("name", "contribution", "contribution.scaled", "pvalues")]
  colnames(pw_df) <- c("Pathway", "Contrib_Low", "Contrib_High", "P_value")
  pw_df %>%
    dplyr::group_by(Pathway) %>%
    dplyr::slice_tail(n = 1) %>%
    dplyr::ungroup() %>%
    dplyr::filter(!(Contrib_Low == 0 & Contrib_High == 0)) %>%
    dplyr::mutate(
      FDR    = p.adjust(P_value, method = "BH"),
      Log2FC = log2((Contrib_High + 1e-6) / (Contrib_Low + 1e-6)),
      Higher_Group = ifelse(Contrib_High > Contrib_Low, "High", "Low")
    ) %>%
    dplyr::arrange(P_value)
}

# Helper: extract tumor-originating MK ligand-receptor pairs (pairing autocrine targets)
extract_tumor_mk_lr <- function(chat_high, chat_low) {
  lr_h <- tryCatch(subsetCommunication(chat_high, signaling = "MK"), error = function(e) NULL)
  lr_l <- tryCatch(subsetCommunication(chat_low,  signaling = "MK"), error = function(e) NULL)
  if (is.null(lr_h) || is.null(lr_l) || nrow(lr_h) == 0 || nrow(lr_l) == 0) return(NULL)
  
  lr_h$Group <- "High"
  lr_l$Group <- "Low"
  lr_comb <- rbind(lr_h, lr_l) %>%
    dplyr::filter(source %in% c("Tumor_High", "Tumor_Low")) %>%
    dplyr::mutate(
      Target_Clean = ifelse(target %in% c("Tumor_High", "Tumor_Low"),
                            "Tumor (Autocrine)", as.character(target))
    )
  
  lr_wide <- lr_comb %>%
    dplyr::select(interaction_name_2, ligand, receptor, Target_Clean, Group, prob) %>%
    tidyr::pivot_wider(names_from = Group, values_from = prob, values_fill = list(prob = 0))
  
  if (!"High" %in% colnames(lr_wide)) lr_wide$High <- 0
  if (!"Low"  %in% colnames(lr_wide)) lr_wide$Low  <- 0
  
  lr_wide %>%
    dplyr::mutate(
      Fold_Change  = (High + 1e-6) / (Low + 1e-6),
      Log2FC       = log2(Fold_Change),
      Higher_Group = ifelse(Fold_Change > 1, "High", "Low")
    ) %>%
    dplyr::arrange(dplyr::desc(Fold_Change))
}

# Ensure Core12 stratification exists on seurat_tumor
if (!"DRS_Core12_Group" %in% colnames(seurat_tumor@meta.data)) {
  med_drs <- median(seurat_tumor$DRS_Core121, na.rm = TRUE)
  seurat_tumor$DRS_Core12_Group <- ifelse(seurat_tumor$DRS_Core121 >= med_drs, "High_Core12", "Low_Core12")
}

cells_tumor_high <- colnames(seurat_tumor)[seurat_tumor$DRS_Core12_Group == "High_Core12"]
cells_tumor_low  <- colnames(seurat_tumor)[seurat_tumor$DRS_Core12_Group == "Low_Core12"]
cells_tme        <- setdiff(colnames(seurat_clean), colnames(seurat_tumor))
min_tumor_n      <- min(length(cells_tumor_high), length(cells_tumor_low))

cat(sprintf("Malignant cells: High = %d, Low = %d | Shared TME cells = %d\n",
            length(cells_tumor_high), length(cells_tumor_low), length(cells_tme)))

# ------------------------------------------------------------------------------
# 1. Primary Global 1:1 Downsampled CellChat Analysis (seed = 2026)
# ------------------------------------------------------------------------------
cat("\n[1/4] Running primary globally balanced 1:1 CellChat inference...\n")
set.seed(2026)
s_high_prim <- sample(cells_tumor_high, min_tumor_n, replace = FALSE)
s_low_prim  <- sample(cells_tumor_low,  min_tumor_n, replace = FALSE)

seu_high <- subset(seurat_clean, cells = c(s_high_prim, cells_tme))
seu_high$ChatGroup <- as.character(seu_high$cell_type)
seu_high@meta.data[s_high_prim, "ChatGroup"] <- "Tumor_High"

seu_low <- subset(seurat_clean, cells = c(s_low_prim, cells_tme))
seu_low$ChatGroup <- as.character(seu_low$cell_type)
seu_low@meta.data[s_low_prim, "ChatGroup"] <- "Tumor_Low"

chat_low   <- run_cellchat(seu_low,  seed_val = 2026, compute_centrality = TRUE)
chat_high  <- run_cellchat(seu_high, seed_val = 2026, compute_centrality = TRUE)
chat_merge <- mergeCellChat(list(Low = chat_low, High = chat_high),
                            add.names = c("Low", "High"), cell.prefix = TRUE)

cat(sprintf("  Global network: Low = %d interactions (weight %.3f) | High = %d interactions (weight %.3f)\n",
            sum(chat_low@net$count),  sum(chat_low@net$weight),
            sum(chat_high@net$count), sum(chat_high@net$weight)))

pathway_primary <- extract_ranknet_fdr(chat_merge)
table_s5        <- extract_tumor_mk_lr(chat_high, chat_low)

write.csv(pathway_primary, file.path(res_dir, "Table_CellChat_All_Pathways_Primary.csv"), row.names = FALSE)
write.csv(table_s5,        file.path(res_dir, "Table_S5_Primary_MK_TumorLR.csv"),        row.names = FALSE)

# Verify zero gene overlap between MK pathway and Core12-DRS
mk_inter <- subset(CellChatDB.use$interaction, pathway_name == "MK")
mk_genes <- unique(unlist(strsplit(unique(c(mk_inter$ligand, mk_inter$receptor)), "[+()_]")))
cat(sprintf("  Circularity check (MK vs Core12-DRS overlap): %d genes\n",
            length(intersect(mk_genes, drs_core_12))))

# Figure 3A: RankNet secreted pathway information flow
pdf(file.path(fig_dir, "Figure_3A_Information_Flow_RankNet.pdf"), width = 7, height = 6)
print(rankNet(chat_merge, mode = "comparison", stacked = TRUE, do.stat = TRUE) +
        theme(plot.title = element_blank()))
dev.off()

# Figure 3B: Paired Low vs. High tumor-originating MK bubble plot (zero NA columns)
lr_high_mk <- subsetCommunication(chat_high, signaling = "MK")
lr_low_mk  <- subsetCommunication(chat_low,  signaling = "MK")

target_map <- c(
  "Tumor_High"          = "Tumor\n(Autocrine)",
  "Tumor_Low"           = "Tumor\n(Autocrine)",
  "CD8_T_Cells"         = "CD8+\nT cells",
  "CD4_T_Cells"         = "CD4+\nT cells",
  "Monocyte_Macrophage" = "Monocyte/\nMacrophage",
  "Endothelial"         = "Endothelial\ncells",
  "Fibroblasts"         = "Fibroblasts",
  "B_Cells"             = "B cells"
)

lr_mk_tum <- rbind(
  lr_high_mk %>% dplyr::filter(source == "Tumor_High") %>% dplyr::mutate(Group = "High"),
  lr_low_mk  %>% dplyr::filter(source == "Tumor_Low")  %>% dplyr::mutate(Group = "Low")
) %>%
  dplyr::mutate(
    Target_Clean = factor(unname(target_map[as.character(target)]), levels = c(
      "Tumor\n(Autocrine)", "CD8+\nT cells", "CD4+\nT cells",
      "Monocyte/\nMacrophage", "Endothelial\ncells", "Fibroblasts", "B cells"
    )),
    Group   = factor(Group, levels = c("Low", "High")),
    LR_Pair = gsub(" - ", " \u2013 ", interaction_name_2)
  )

lr_ord <- lr_mk_tum %>%
  dplyr::group_by(LR_Pair) %>%
  dplyr::summarise(m = mean(prob, na.rm = TRUE), .groups = "drop") %>%
  dplyr::arrange(m) %>%
  dplyr::pull(LR_Pair)
lr_mk_tum$LR_Pair <- factor(lr_mk_tum$LR_Pair, levels = lr_ord)

p_3b <- ggplot(lr_mk_tum, aes(x = Group, y = LR_Pair)) +
  geom_point(aes(color = prob, size = prob), alpha = 0.95) +
  facet_grid(. ~ Target_Clean, scales = "fixed", switch = "x") +
  scale_x_discrete(drop = FALSE) +
  scale_color_gradientn(name = "Commun.\nProb.",
                        colours = rev(RColorBrewer::brewer.pal(11, "Spectral"))) +
  scale_size_continuous(range = c(2.8, 6.4), guide = "none") +
  labs(
    x     = "Target Cell Compartment (Low-Core12 vs. High-Core12 Tumor Sender)",
    y     = "Predicted MK Ligand-Receptor Pair",
    title = "Tumor-Originating MK Pathway Communication (All Displayed Pairs P < 0.01)"
  ) +
  theme_bw(base_size = 11.5) +
  theme(
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 12, margin = margin(b = 8)),
    strip.placement  = "outside",
    strip.background = element_rect(fill = "#F1F5F9", color = "#CBD5E1"),
    strip.text.x     = element_text(size = 9.0, face = "bold", color = "#0F172A", lineheight = 0.95),
    axis.text.x      = element_text(size = 9.5, face = "bold", color = "#1E293B"),
    axis.text.y      = element_text(size = 10.2, color = "#0F172A"),
    axis.title.x     = element_text(margin = margin(t = 8), size = 10.5),
    axis.title.y     = element_text(margin = margin(r = 8), size = 10.5),
    panel.grid.major = element_line(color = "#F1F5F9"),
    panel.grid.minor = element_blank(),
    panel.spacing    = unit(0.28, "lines"),
    plot.margin      = margin(10, 12, 10, 10)
  )
ggsave(file.path(fig_dir, "Figure_3B_MK_Bubble.pdf"), p_3b, width = 11.4, height = 4.9)

# Supplementary Figures S3A-D: Chord diagrams, centrality heatmap, and expression violins
try(circlize::circos.clear(), silent = TRUE)
pdf(file.path(fig_dir, "Figure_S3A_High_MK_Chord.pdf"), width = 8, height = 8)
netVisual_aggregate(chat_high, signaling = "MK", layout = "chord", title.name = "High-Core12: MK")
dev.off()

try(circlize::circos.clear(), silent = TRUE)
pdf(file.path(fig_dir, "Figure_S3B_Low_MK_Chord.pdf"), width = 8, height = 8)
netVisual_aggregate(chat_low, signaling = "MK", layout = "chord", title.name = "Low-Core12: MK")
dev.off()

pdf(file.path(fig_dir, "Figure_S3C_MK_Centrality_Heatmap.pdf"), width = 8, height = 4)
print(netAnalysis_signalingRole_network(chat_high, signaling = "MK", width = 8, height = 2.5, font.size = 10))
dev.off()

seu_plot <- merge(seu_low, y = seu_high)
seu_plot$ChatGroup <- factor(as.character(seu_plot$ChatGroup))
mk_violin_genes <- intersect(c("MDK", "SDC1", "SDC2", "SDC4"), rownames(seu_plot))
pdf(file.path(fig_dir, "Figure_S3D_MK_Expression_Violin.pdf"), width = 10, height = 6)
print(VlnPlot(seu_plot, features = mk_violin_genes, group.by = "ChatGroup", pt.size = 0, ncol = 2))
dev.off()

# ------------------------------------------------------------------------------
# 2. Cell-Level and Intra-Patient Paired MDK Expression Analysis (Fig. 3C-D)
# ------------------------------------------------------------------------------
cat("[2/4] Evaluating single-cell and intra-patient paired MDK expression...\n")
mdk_expr <- FetchData(seurat_tumor, vars = "MDK", layer = "data")[, 1]
mdk_df   <- data.frame(
  Patient = as.character(seurat_tumor$Patient_ID),
  Group   = as.character(seurat_tumor$DRS_Core12_Group),
  MDK     = mdk_expr,
  stringsAsFactors = FALSE
)

mdk_hi   <- mdk_df$MDK[mdk_df$Group == "High_Core12"]
mdk_lo   <- mdk_df$MDK[mdk_df$Group == "Low_Core12"]
wt_mdk   <- wilcox.test(mdk_hi, mdk_lo)
l2fc_mdk <- log2((mean(mdk_hi) + 1e-4) / (mean(mdk_lo) + 1e-4))

p_3c <- ggplot(mdk_df, aes(x = Group, y = MDK, fill = Group)) +
  geom_violin(alpha = 0.6, color = NA, trim = FALSE) +
  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA, alpha = 0.8) +
  scale_fill_manual(values = c("High_Core12" = "#E41A1C", "Low_Core12" = "#377EB8")) +
  theme_sci() +
  theme(legend.position = "none") +
  labs(
    x     = NULL,
    y     = "MDK Expression",
    title = sprintf("MDK Expression: High vs. Low Core12\n(P = %.2e, log2FC = %+.3f)",
                    wt_mdk$p.value, l2fc_mdk)
  )
ggsave(file.path(fig_dir, "Figure_3C_MDK_Violin.pdf"), p_3c, width = 6, height = 6)

pts_all <- sort(unique(mdk_df$Patient))
patient_mdk_stats <- do.call(rbind, lapply(pts_all, function(pt) {
  sub <- mdk_df[mdk_df$Patient == pt, ]
  h   <- sub$MDK[sub$Group == "High_Core12"]
  l   <- sub$MDK[sub$Group == "Low_Core12"]
  wt  <- wilcox.test(h, l)
  data.frame(
    Patient   = pt,
    High_n    = length(h),
    Low_n     = length(l),
    High_mean = round(mean(h), 4),
    Low_mean  = round(mean(l), 4),
    Delta     = round(mean(h) - mean(l), 4),
    log2FC    = round(log2((mean(h) + 1e-4) / (mean(l) + 1e-4)), 3),
    P_value   = wt$p.value,
    Direction = ifelse(mean(h) > mean(l), "High > Low", "High < Low"),
    stringsAsFactors = FALSE
  )
}))
patient_mdk_stats$BH_FDR <- p.adjust(patient_mdk_stats$P_value, method = "BH")
write.csv(patient_mdk_stats, file.path(res_dir, "Table_MDK_Patient_Paired_Pval.csv"), row.names = FALSE)

n_up_mdk  <- sum(patient_mdk_stats$Direction == "High > Low")
n_fdr_mdk <- sum(patient_mdk_stats$Direction == "High > Low" & patient_mdk_stats$BH_FDR < 0.05)
cat(sprintf("  Intra-patient MDK: High > Low in %d/%d patients (%d/%d BH-FDR < 0.05; median log2FC = %+.3f)\n",
            n_up_mdk, nrow(patient_mdk_stats), n_fdr_mdk, nrow(patient_mdk_stats),
            median(patient_mdk_stats$log2FC)))

p_3d <- ggplot(patient_mdk_stats) +
  geom_segment(aes(x = 1, xend = 2, y = Low_mean, yend = High_mean, color = Direction),
               linewidth = 0.6, alpha = 0.75) +
  geom_point(aes(x = 1, y = Low_mean),  color = "#377EB8", size = 3) +
  geom_point(aes(x = 2, y = High_mean), color = "#E41A1C", size = 3) +
  scale_color_manual(values = c("High > Low" = "#E41A1C", "High < Low" = "#377EB8"), name = NULL) +
  scale_x_continuous(limits = c(0.7, 2.3), breaks = c(1, 2), labels = c("Low-Core12", "High-Core12")) +
  theme_sci() +
  labs(
    x     = "Core12 Group",
    y     = "Mean MDK Expression (per patient)",
    title = sprintf("Patient-Level MDK: High > Low in %d / %d Patients", n_up_mdk, nrow(patient_mdk_stats))
  )
ggsave(file.path(fig_dir, "Figure_3D_MDK_Paired.pdf"), p_3d, width = 7, height = 6)

rm(seu_high, seu_low, seu_plot, chat_low, chat_high, chat_merge); gc()

# ------------------------------------------------------------------------------
# 3. Dual Five-Seed Sensitivity Audits (Seeds: 101, 202, 303, 404, 505)
#    (A) Unstratified 80% 1:1 subsampling (n = 10,190/state)
#    (B) Strict patient-stratified 1:1 matching (n = 11,389/state; Fisher P = 1.000)
# ------------------------------------------------------------------------------
seeds <- c(101, 202, 303, 404, 505)
sub_n <- floor(min_tumor_n * 0.80)

run_sensitivity_scheme <- function(scheme = c("Unstratified", "Patient-Stratified")) {
  scheme <- match.arg(scheme)
  cat(sprintf("\n[%s] Running five-seed CellChat sensitivity audit...\n", scheme))
  sum_list <- list()
  tgt_list <- list()
  pw_list  <- list()
  
  for (i in seq_along(seeds)) {
    sd_i <- seeds[i]
    cat(sprintf("  Iteration %d/%d (seed = %d)...\n", i, length(seeds), sd_i))
    set.seed(sd_i)
    
    if (scheme == "Unstratified") {
      s_h <- sample(cells_tumor_high, sub_n, replace = FALSE)
      s_l <- sample(cells_tumor_low,  sub_n, replace = FALSE)
    } else {
      s_h <- character(0)
      s_l <- character(0)
      for (pt in pts_all) {
        ch <- colnames(seurat_tumor)[seurat_tumor$Patient_ID == pt & seurat_tumor$DRS_Core12_Group == "High_Core12"]
        cl <- colnames(seurat_tumor)[seurat_tumor$Patient_ID == pt & seurat_tumor$DRS_Core12_Group == "Low_Core12"]
        k  <- min(length(ch), length(cl))
        if (k > 0) {
          s_h <- c(s_h, sample(ch, k, replace = FALSE))
          s_l <- c(s_l, sample(cl, k, replace = FALSE))
        }
      }
      # Verify identical patient composition (Fisher exact P = 1.000)
      stopifnot(identical(
        as.integer(table(factor(seurat_tumor$Patient_ID[s_h], levels = pts_all))),
        as.integer(table(factor(seurat_tumor$Patient_ID[s_l], levels = pts_all)))
      ))
    }
    
    sh_obj <- subset(seurat_clean, cells = c(s_h, cells_tme))
    sh_obj$ChatGroup <- as.character(sh_obj$cell_type)
    sh_obj@meta.data[s_h, "ChatGroup"] <- "Tumor_High"
    
    sl_obj <- subset(seurat_clean, cells = c(s_l, cells_tme))
    sl_obj$ChatGroup <- as.character(sl_obj$cell_type)
    sl_obj@meta.data[s_l, "ChatGroup"] <- "Tumor_Low"
    
    cl_chat <- run_cellchat(sl_obj, seed_val = sd_i)
    ch_chat <- run_cellchat(sh_obj, seed_val = sd_i)
    cm_chat <- mergeCellChat(list(Low = cl_chat, High = ch_chat),
                             add.names = c("Low", "High"), cell.prefix = TRUE)
    
    pw <- extract_ranknet_fdr(cm_chat) %>%
      dplyr::mutate(Scheme = scheme, Iteration = i, Seed = sd_i)
    pw_list[[i]] <- pw
    
    mk_r  <- pw[pw$Pathway == "MK",  ]
    mif_r <- pw[pw$Pathway == "MIF", ]
    
    lr_mk <- extract_tumor_mk_lr(ch_chat, cl_chat) %>%
      dplyr::filter(interaction_name_2 == "MDK - NCL") %>%
      dplyr::mutate(Scheme = scheme, Iteration = i, Seed = sd_i)
    
    tme_only <- lr_mk %>% dplyr::filter(Target_Clean != "Tumor (Autocrine)")
    wt_all   <- wilcox.test(lr_mk$Log2FC,    mu = 0)$p.value
    wt_tme   <- wilcox.test(tme_only$Log2FC, mu = 0)$p.value
    
    tgt_list[[i]] <- lr_mk
    sum_list[[i]] <- data.frame(
      Scheme                = scheme,
      Iteration             = i,
      Seed                  = sd_i,
      Tumor_Cells_Per_State = length(s_h),
      MK_Log2FC             = if (nrow(mk_r)  > 0) round(mk_r$Log2FC[1],  4) else NA_real_,
      MK_Nominal_P          = if (nrow(mk_r)  > 0) signif(mk_r$P_value[1], 4) else NA_real_,
      MK_BH_FDR             = if (nrow(mk_r)  > 0) signif(mk_r$FDR[1],    4) else NA_real_,
      MIF_Log2FC            = if (nrow(mif_r) > 0) round(mif_r$Log2FC[1], 4) else NA_real_,
      MIF_BH_FDR            = if (nrow(mif_r) > 0) signif(mif_r$FDR[1],   4) else NA_real_,
      MDK_NCL_All_MedFC     = round(median(lr_mk$Fold_Change,    na.rm = TRUE), 3),
      MDK_NCL_TME_MedFC     = round(median(tme_only$Fold_Change, na.rm = TRUE), 3),
      Targets_Upregulated   = sprintf("%d/%d", sum(lr_mk$Fold_Change > 1), nrow(lr_mk)),
      Paired_Wilcox_P_All   = signif(wt_all, 4),
      Paired_Wilcox_P_TME   = signif(wt_tme, 4),
      stringsAsFactors      = FALSE
    )
    
    rm(sh_obj, sl_obj, cl_chat, ch_chat, cm_chat); gc()
  }
  
  list(
    summary  = do.call(rbind, sum_list),
    targets  = do.call(rbind, tgt_list),
    pathways = do.call(rbind, pw_list)
  )
}

cat("\n[3/4] Running unstratified 80% subsampling sensitivity audit...\n")
sens_unstrat <- run_sensitivity_scheme("Unstratified")

cat("\n[4/4] Running strict patient-stratified 1:1 matching sensitivity audit...\n")
sens_strat <- run_sensitivity_scheme("Patient-Stratified")

# Table S6A: Per-iteration comparison across both sensitivity schemes
table_s6a <- rbind(sens_unstrat$summary, sens_strat$summary)
write.csv(table_s6a, file.path(res_dir, "Table_S6A_CellChat_Sensitivity_Summary.csv"), row.names = FALSE)

# Table S6B: Target-level MDK-NCL stability under strict patient-stratified 1:1 matching
table_s6b <- sens_strat$targets %>%
  dplyr::group_by(Target_Clean) %>%
  dplyr::summarise(
    Mean_Prob_High    = round(mean(High), 5),
    Mean_Prob_Low     = round(mean(Low),  5),
    Mean_FC           = round(mean(Fold_Change), 3),
    SD_FC             = round(sd(Fold_Change),   3),
    Median_FC         = round(median(Fold_Change), 3),
    Min_FC            = round(min(Fold_Change), 3),
    Max_FC            = round(max(Fold_Change), 3),
    Consistent_5Seeds = sprintf("%d/5", sum(Fold_Change > 1)),
    .groups           = "drop"
  ) %>%
  dplyr::arrange(dplyr::desc(Median_FC))
write.csv(table_s6b, file.path(res_dir, "Table_S6B_PatientStratified_MDK_NCL_Stability.csv"), row.names = FALSE)

# Aggregated pathway summary across the five patient-stratified iterations
strat_pathways_agg <- sens_strat$pathways %>%
  dplyr::group_by(Pathway) %>%
  dplyr::summarise(
    Seeds_Detected = dplyr::n(),
    Mean_Low       = round(mean(Contrib_Low),  4),
    Mean_High      = round(mean(Contrib_High), 4),
    Mean_Log2FC    = round(mean(Log2FC), 3),
    Median_P       = signif(median(P_value), 3),
    Median_FDR     = signif(median(FDR), 3),
    .groups        = "drop"
  ) %>%
  dplyr::arrange(Median_FDR, Median_P)
write.csv(strat_pathways_agg, file.path(res_dir, "Table_S6_PatientStratified_AllPathways.csv"), row.names = FALSE)

print(table_s6a, row.names = FALSE)
print(as.data.frame(table_s6b), row.names = FALSE)

save(
  pathway_primary, table_s5, patient_mdk_stats,
  sens_unstrat, sens_strat, table_s6a, table_s6b, strat_pathways_agg,
  file = file.path(res_dir, "Stage3_CellChat_Audited.RData")
)
writeLines(capture.output(sessionInfo()), file.path(res_dir, "sessionInfo_03_cellchat.txt"))
cat("Completed: Script 03 finished successfully.\n")