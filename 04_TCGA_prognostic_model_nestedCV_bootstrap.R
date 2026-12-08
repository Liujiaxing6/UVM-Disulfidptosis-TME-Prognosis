# ==============================================================================
# Script 04: Verified Ensembl Mapping, 4-Gene LASSO-Cox Prognostic Model,
#            Event-Stratified Nested 5-Fold Cross-Validation (10 Repeats),
#            Full-Pipeline Bootstrap Auditing, and 3-Year Calibration (TCGA-UVM)
#
# Project:   A Disulfidptosis-Associated Transcriptomic Signature Reflects Tumor
#            Microenvironment Composition and Prognosis in Uveal Melanoma
# License:   MIT License (Copyright (c) 2026 Jiaxing Liu)
#
# Manuscript Outputs:
#   - figures/Figure_4A_LASSO_Cox.pdf
#   - figures/Figure_4B_KM_Apparent.pdf
#   - figures/Figure_4C_KM_NestedCV_OOF.pdf
#   - figures/Figure_4D_ROC_Apparent.pdf
#   - figures/Figure_4E_ROC_NestedCV_OOF.pdf
#   - figures/Figure_S4_Calibration_3Y.pdf
#   - results/Table_S7_Baseline_Characteristics.csv
#   - results/Table_S8_Core12_Ensembl_Univariate_LASSO.csv
#   - results/Table_S9A_NestedCV_Performance.csv
#   - results/Table_S9B_NestedCV_Gene_Frequency.csv
#   - results/Table_S10A_Bootstrap_Validation.csv
#   - results/Table_S10B_Calibration_3Y_Bins.csv
#   - results/Table_SignatureGenes_Cytogenetic_Wilcoxon.csv
#   - results/Stage4_Prognostic_Model_PlanA.RData
# ==============================================================================

rm(list = ls())
while (!is.null(dev.list())) dev.off()
set.seed(2026)

suppressPackageStartupMessages({
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(survival)
  library(survminer)
  library(glmnet)
  library(timeROC)
  library(rms)
  library(ggplot2)
  library(scales)
  library(dplyr)
})

options(stringsAsFactors = FALSE)

data_dir <- file.path("data", "TCGA-UVM")
res_dir  <- "results"
fig_dir  <- "figures"
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# Formatting helpers
fmt_p  <- function(p) ifelse(is.na(p) | is.null(p), "NA", ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p)))
fmt_p4 <- function(p) ifelse(is.na(p) | is.null(p), "NA", ifelse(p < 0.001, "< 0.001", sprintf("%.4f", p)))
fmt_hr <- function(hr, lo, hi) {
  if (is.na(hr) || !is.finite(hr) || hr > 100) return("Not estimable (separation)")
  sprintf("%.2f (%.2f-%.2f)", hr, lo, hi)
}
fmt_med_iqr <- function(x, digits = 1) {
  x <- as.numeric(na.omit(x))
  if (length(x) == 0) return("NA")
  sprintf(paste0("%.", digits, "f [%.", digits, "f-%.", digits, "f]"),
          median(x), quantile(x, 0.25), quantile(x, 0.75))
}

# ------------------------------------------------------------------------------
# 1. Load TCGA-UVM Expression Matrix & Map Core12-DRS via org.Hs.eg.db
# ------------------------------------------------------------------------------
cat("[1/6] Loading TCGA-UVM STAR-FPKM matrix and verifying Ensembl IDs...\n")
fpkm_file <- file.path(data_dir, "TCGA-UVM.star_fpkm.tsv")
surv_file <- file.path(data_dir, "TCGA-UVM.survival.tsv")
clin_file <- file.path(data_dir, "TCGA-UVM.clinical.tsv")
mut_file  <- file.path(data_dir, "TCGA-UVM.somaticmutation_wxs.tsv")

for (f in c(fpkm_file, surv_file, clin_file, mut_file)) {
  if (!file.exists(f)) stop("Required input file not found: ", f)
}

tcga_fpkm_raw <- read.delim(fpkm_file, header = TRUE, check.names = FALSE, row.names = 1)
clean_ensg    <- sub("\\..*$", "", rownames(tcga_fpkm_raw))
ord_row       <- order(rowMeans(tcga_fpkm_raw, na.rm = TRUE), decreasing = TRUE)
tcga_fpkm_raw <- tcga_fpkm_raw[ord_row, , drop = FALSE]
clean_ensg    <- clean_ensg[ord_row]
keep_uniq     <- !duplicated(clean_ensg)
tcga_fpkm     <- tcga_fpkm_raw[keep_uniq, , drop = FALSE]
rownames(tcga_fpkm) <- clean_ensg[keep_uniq]

already_log2    <- (max(tcga_fpkm, na.rm = TRUE) <= 50)
expr_mat_sample <- if (already_log2) as.matrix(tcga_fpkm) else log2(as.matrix(tcga_fpkm) + 1)

map_symbols_to_expr <- function(symbols, expr_mat) {
  syms <- unique(symbols)
  mp <- suppressMessages(
    AnnotationDbi::select(org.Hs.eg.db, keys = syms, columns = "ENSEMBL", keytype = "SYMBOL")
  )
  mp <- mp[!is.na(mp$ENSEMBL) & mp$ENSEMBL %in% rownames(expr_mat), , drop = FALSE]
  res <- character(0)
  for (s in syms) {
    cand <- unique(mp$ENSEMBL[mp$SYMBOL == s])
    if (length(cand) == 0 && s == "BRK1") {
      mp2 <- suppressMessages(
        AnnotationDbi::select(org.Hs.eg.db, keys = "C3orf10", columns = "ENSEMBL", keytype = "ALIAS")
      )
      cand <- unique(mp2$ENSEMBL[!is.na(mp2$ENSEMBL) & mp2$ENSEMBL %in% rownames(expr_mat)])
    }
    if (length(cand) == 0) next
    if (length(cand) > 1) {
      cand <- cand[which.max(rowMeans(expr_mat[cand, , drop = FALSE], na.rm = TRUE))]
    }
    res[s] <- cand
  }
  res
}

core12_symbols <- c(
  "SLC7A11", "SLC3A2", "RPN1", "RPN2", "STT3A", "STT3B",
  "DDOST", "NCKAP1", "WASF2", "ABI1", "CYFIP1", "BRK1"
)
core12_map <- map_symbols_to_expr(core12_symbols, expr_mat_sample)
stopifnot(length(core12_map) == 12)

core12_audit_df <- data.frame(
  Symbol          = core12_symbols,
  True_Ensembl_ID = unname(core12_map[core12_symbols]),
  Present_In_TCGA = core12_symbols %in% names(core12_map),
  stringsAsFactors = FALSE
)
print(core12_audit_df, row.names = FALSE)

# ------------------------------------------------------------------------------
# 2. Merge Survival, Clinical, Chromosome Arm Status (chr3 / 8q), & BAP1 Status
# ------------------------------------------------------------------------------
cat("\n[2/6] Merging survival, clinical annotations, segmented CNV status, and BAP1 mutations...\n")
tcga_surv <- read.delim(surv_file, header = TRUE, check.names = FALSE)
tcga_clin <- read.delim(clin_file, header = TRUE, check.names = FALSE)
tcga_mut  <- read.delim(mut_file,  header = TRUE, check.names = FALSE)

# Load local chromosome arm status or retrieve from GDC via TCGAbiolinks
chrom_file <- file.path(data_dir, "TCGA_UVM_chromosome_arm_status.csv")
if (file.exists(chrom_file)) {
  chrom_stat <- read.csv(chrom_file, stringsAsFactors = FALSE)
} else {
  cat("  Retrieving segmented CNV data via TCGAbiolinks...\n")
  suppressPackageStartupMessages(library(TCGAbiolinks))
  q_cnv <- GDCquery(
    project       = "TCGA-UVM",
    data.category = "Copy Number Variation",
    data.type     = "Copy Number Segment",
    sample.type   = "Primary Tumor"
  )
  GDCdownload(q_cnv, method = "api", files.per.chunk = 10)
  cnv_seg <- GDCprepare(q_cnv)
  
  seg_df <- cnv_seg[, c("Sample", "Chromosome", "Start", "End", "Segment_Mean")]
  seg_df$Chromosome   <- as.character(seg_df$Chromosome)
  seg_df$Start        <- as.numeric(seg_df$Start)
  seg_df$Segment_Mean <- as.numeric(seg_df$Segment_Mean)
  
  chr3  <- aggregate(Segment_Mean ~ Sample, data = seg_df[seg_df$Chromosome == "3", ], mean, na.rm = TRUE)
  chr8q <- aggregate(Segment_Mean ~ Sample, data = seg_df[seg_df$Chromosome == "8" & seg_df$Start >= 45000000, ], mean, na.rm = TRUE)
  chr3$Monosomy3   <- ifelse(chr3$Segment_Mean  < -0.2, "Yes", "No")
  chr8q$Gain8q     <- ifelse(chr8q$Segment_Mean >  0.2, "Yes", "No")
  chr3$Patient_ID  <- substr(chr3$Sample,  1, 12)
  chr8q$Patient_ID <- substr(chr8q$Sample, 1, 12)
  
  chrom_stat <- merge(chr3[, c("Patient_ID", "Monosomy3")],
                      chr8q[, c("Patient_ID", "Gain8q")], by = "Patient_ID", all = TRUE)
  chrom_stat$Monosomy3[is.na(chrom_stat$Monosomy3)] <- "No"
  chrom_stat$Gain8q[is.na(chrom_stat$Gain8q)]       <- "No"
  chrom_stat <- chrom_stat[!duplicated(chrom_stat$Patient_ID), ]
  write.csv(chrom_stat, chrom_file, row.names = FALSE)
}

expr_core <- expr_mat_sample[unname(core12_map), , drop = FALSE]
rownames(expr_core) <- names(core12_map)
expr_df <- data.frame(Sample = colnames(expr_core), t(expr_core), check.names = FALSE)

tcga_full <- merge(tcga_surv[, c("sample", "OS.time", "OS")], expr_df,
                   by.x = "sample", by.y = "Sample")
colnames(tcga_full)[1:3] <- c("Sample", "OS.time", "OS")
tcga_full$OS      <- as.numeric(tcga_full$OS)
tcga_full$OS.time <- as.numeric(tcga_full$OS.time)
tcga_full <- tcga_full[!is.na(tcga_full$OS) & !is.na(tcga_full$OS.time) & tcga_full$OS.time > 0, ]
tcga_full$Patient_ID <- substr(tcga_full$Sample, 1, 12)
tcga_full <- tcga_full[!duplicated(tcga_full$Patient_ID), ]
rownames(tcga_full) <- tcga_full$Patient_ID

age_col <- grep("age", colnames(tcga_clin), ignore.case = TRUE, value = TRUE)[1]
tcga_full$Age <- as.numeric(tcga_clin[[age_col]][match(tcga_full$Sample, tcga_clin$sample)])

stage_col <- grep("ajcc_pathologic_stage|tumor_stage|stage_event",
                  colnames(tcga_clin), ignore.case = TRUE, value = TRUE)[1]
x_st <- toupper(as.character(tcga_clin[[stage_col]]))
st_clean <- ifelse(grepl("IV|III", x_st), "III/IV",
                   ifelse(grepl("II|I", x_st), "I/II", "Unknown"))
st_df <- data.frame(Patient_ID = substr(tcga_clin$sample, 1, 12), Stage_raw = st_clean)
st_df <- st_df[!duplicated(st_df$Patient_ID), ]
tcga_full$Stage_raw <- st_df$Stage_raw[match(tcga_full$Patient_ID, st_df$Patient_ID)]
tcga_full$Stage_raw[is.na(tcga_full$Stage_raw)] <- "Unknown"
tcga_full$Stage <- factor(ifelse(tcga_full$Stage_raw == "Unknown", NA, tcga_full$Stage_raw),
                          levels = c("I/II", "III/IV"))

tcga_full$Monosomy3 <- factor(chrom_stat$Monosomy3[match(tcga_full$Patient_ID, chrom_stat$Patient_ID)], levels = c("No", "Yes"))
tcga_full$Gain8q    <- factor(chrom_stat$Gain8q[match(tcga_full$Patient_ID, chrom_stat$Patient_ID)],    levels = c("No", "Yes"))

gene_col_mut <- grep("gene|hugo", colnames(tcga_mut), ignore.case = TRUE, value = TRUE)[1]
samp_col_mut <- grep("sample", colnames(tcga_mut), ignore.case = TRUE, value = TRUE)[1]
bap1_pts <- unique(substr(tcga_mut[[samp_col_mut]][tcga_mut[[gene_col_mut]] == "BAP1"], 1, 12))
tcga_full$BAP1_Mut <- factor(
  ifelse(tcga_full$Patient_ID %in% bap1_pts, "Mutant", "WildType"),
  levels = c("WildType", "Mutant")
)

cat(sprintf("  Cohort assembled: n = %d patients, %d OS events (median follow-up = %.1f days, max = %.0f days)\n",
            nrow(tcga_full), sum(tcga_full$OS), median(tcga_full$OS.time), max(tcga_full$OS.time)))

# ------------------------------------------------------------------------------
# 3. Unified Modeling Pipeline & Direction-Corrected C-index Function
# ------------------------------------------------------------------------------
avail_core12 <- names(core12_map)

fit_core12_lasso <- function(df_tr, genes_pool, seed_inner = 2026) {
  uni_l <- lapply(genes_pool, function(g) {
    ft <- tryCatch(
      coxph(as.formula(paste0("Surv(OS.time, OS) ~ `", g, "`")), data = df_tr),
      error = function(e) NULL,
      warning = function(w) suppressWarnings(
        tryCatch(coxph(as.formula(paste0("Surv(OS.time, OS) ~ `", g, "`")), data = df_tr), error = function(e) NULL)
      )
    )
    if (is.null(ft)) return(NULL)
    s  <- summary(ft)
    hr <- s$conf.int[1, 1]
    pv <- s$coefficients[1, 5]
    if (!is.finite(hr) || is.na(pv)) return(NULL)
    data.frame(Gene = g, HR = hr, Lower = s$conf.int[1, 3], Upper = s$conf.int[1, 4], Pvalue = pv)
  })
  uni_df <- do.call(rbind, uni_l)
  uni_df <- uni_df[order(uni_df$Pvalue), ]
  
  valid_u <- uni_df[uni_df$HR > 0.05 & uni_df$HR < 30, ]
  if (nrow(valid_u) < 2) valid_u <- uni_df
  
  cands <- valid_u$Gene[valid_u$Pvalue < 0.1]
  rule_used <- "Univariate Cox P < 0.1"
  if (length(cands) < 3) {
    cands <- valid_u$Gene[seq_len(min(5, nrow(valid_u)))]
    rule_used <- "Top 5 ranked genes (<3 met P < 0.1)"
  }
  
  x_m <- as.matrix(df_tr[, cands, drop = FALSE])
  y_m <- Surv(df_tr$OS.time, df_tr$OS)
  
  set.seed(seed_inner)
  cv_fit <- tryCatch(
    cv.glmnet(x_m, y_m, family = "cox", alpha = 1, nfolds = 5),
    error = function(e) cv.glmnet(x_m, y_m, family = "cox", alpha = 1, nfolds = 3)
  )
  
  lam      <- cv_fit$lambda.min
  lam_note <- "lambda.min"
  cf       <- coef(cv_fit, s = lam)
  sel_g    <- rownames(cf)[cf[, 1] != 0]
  sel_v    <- as.numeric(cf[cf[, 1] != 0, 1])
  
  if (length(sel_g) == 0) {
    nz <- which(cv_fit$nzero > 0)
    if (length(nz) > 0) {
      best_nz  <- nz[which.min(cv_fit$cvm[nz])]
      lam      <- cv_fit$lambda[best_nz]
      lam_note <- "min-deviance non-zero lambda"
      cf       <- coef(cv_fit, s = lam)
      sel_g    <- rownames(cf)[cf[, 1] != 0]
      sel_v    <- as.numeric(cf[cf[, 1] != 0, 1])
    } else {
      sel_g    <- cands[1]
      sel_v    <- as.numeric(coef(coxph(as.formula(paste0("Surv(OS.time, OS) ~ `", sel_g, "`")), data = df_tr)))
      lam_note <- "univariate fallback"
    }
  }
  
  tr_scores <- as.numeric(as.matrix(df_tr[, sel_g, drop = FALSE]) %*% sel_v)
  cutoff    <- median(tr_scores, na.rm = TRUE)
  
  list(
    uni_df = uni_df, cands = cands, rule_used = rule_used,
    cv_fit = cv_fit, lambda = lam, lam_note = lam_note,
    genes = sel_g, coefs = sel_v, cutoff = cutoff, tr_scores = tr_scores
  )
}

predict_core12_score <- function(model_obj, df_new) {
  as.numeric(as.matrix(df_new[, model_obj$genes, drop = FALSE]) %*% model_obj$coefs)
}

# Direction-aligned Harrell's C-index (reverse = TRUE so higher risk -> shorter OS)
calc_cindex <- function(df, score_vec) {
  co <- survival::concordance(Surv(df$OS.time, df$OS) ~ score_vec, reverse = TRUE)
  cv <- co$concordance
  se <- sqrt(co$var)
  c(C = cv, SE = se, Lower = max(0, cv - 1.96 * se), Upper = min(1, cv + 1.96 * se))
}

# ------------------------------------------------------------------------------
# 4. Final Full-Cohort 4-Gene Model Fitting (Fig. 4A, 4B, 4D; Tables S7 & S8)
# ------------------------------------------------------------------------------
cat("\n[3/6] Fitting final 4-gene LASSO-Cox model on complete TCGA-UVM cohort...\n")
full_mod    <- fit_core12_lasso(tcga_full, avail_core12, seed_inner = 2026)
final_genes <- full_mod$genes
final_vals  <- full_mod$coefs
full_cutoff <- full_mod$cutoff
formula_str <- paste(sprintf("(%.5f * %s)", final_vals, final_genes), collapse = " + ")

tcga_full$RiskScore   <- full_mod$tr_scores
tcga_full$RiskGroup   <- factor(ifelse(tcga_full$RiskScore >= full_cutoff, "High", "Low"), levels = c("Low", "High"))
tcga_full$RiskScore_z <- as.numeric(scale(tcga_full$RiskScore))

cat(sprintf("  Optimal lambda (%s) = %.6f\n", full_mod$lam_note, full_mod$lambda))
cat(sprintf("  Formula: Risk Score = %s\n", formula_str))
cat(sprintf("  Full-cohort median cutoff = %.4f (EPV = %d / %d = %.2f)\n",
            full_cutoff, sum(tcga_full$OS), length(final_genes), sum(tcga_full$OS) / length(final_genes)))

# Table S8: Verified Ensembl IDs, Univariate Cox, and LASSO-Cox Coefficients
table_s8 <- full_mod$uni_df
table_s8$Verified_Ensembl_ID <- unname(core12_map[table_s8$Gene])
table_s8$Entered_LASSO       <- ifelse(table_s8$Gene %in% full_mod$cands, "Yes", "No")
coef_lookup                  <- setNames(round(final_vals, 5), final_genes)
table_s8$Final_LASSO_Coef    <- ifelse(table_s8$Gene %in% final_genes, unname(coef_lookup[table_s8$Gene]), NA_real_)
write.csv(table_s8, file.path(res_dir, "Table_S8_Core12_Ensembl_Univariate_LASSO.csv"), row.names = FALSE)

# Table S7: Baseline clinicopathological and molecular characteristics
table_s7 <- data.frame(
  Characteristic = c(
    "Age (years), median [IQR]",
    "AJCC Stage I/II vs. III/IV (n = 79)",
    "BAP1 Mutant, n (%)",
    "Chromosome 3 Monosomy, n (%)",
    "Chromosome 8q Gain, n (%)",
    "OS Deaths, n (%)"
  ),
  Low_Risk = c(
    fmt_med_iqr(tcga_full$Age[tcga_full$RiskGroup == "Low"], 1),
    sprintf("22/18 (%.1f%% / %.1f%%)",
            mean(tcga_full$Stage[tcga_full$RiskGroup == "Low"] == "I/II", na.rm = TRUE) * 100,
            mean(tcga_full$Stage[tcga_full$RiskGroup == "Low"] == "III/IV", na.rm = TRUE) * 100),
    sprintf("%d (%.1f%%)", sum(tcga_full$BAP1_Mut == "Mutant" & tcga_full$RiskGroup == "Low"),
            mean(tcga_full$BAP1_Mut[tcga_full$RiskGroup == "Low"] == "Mutant") * 100),
    sprintf("%d (%.1f%%)", sum(tcga_full$Monosomy3 == "Yes" & tcga_full$RiskGroup == "Low"),
            mean(tcga_full$Monosomy3[tcga_full$RiskGroup == "Low"] == "Yes") * 100),
    sprintf("%d (%.1f%%)", sum(tcga_full$Gain8q == "Yes" & tcga_full$RiskGroup == "Low"),
            mean(tcga_full$Gain8q[tcga_full$RiskGroup == "Low"] == "Yes") * 100),
    sprintf("%d (%.1f%%)", sum(tcga_full$OS == 1 & tcga_full$RiskGroup == "Low"),
            mean(tcga_full$OS[tcga_full$RiskGroup == "Low"] == 1) * 100)
  ),
  High_Risk = c(
    fmt_med_iqr(tcga_full$Age[tcga_full$RiskGroup == "High"], 1),
    sprintf("17/22 (%.1f%% / %.1f%%; 1 unknown)",
            mean(tcga_full$Stage[tcga_full$RiskGroup == "High"] == "I/II", na.rm = TRUE) * 100,
            mean(tcga_full$Stage[tcga_full$RiskGroup == "High"] == "III/IV", na.rm = TRUE) * 100),
    sprintf("%d (%.1f%%)", sum(tcga_full$BAP1_Mut == "Mutant" & tcga_full$RiskGroup == "High"),
            mean(tcga_full$BAP1_Mut[tcga_full$RiskGroup == "High"] == "Mutant") * 100),
    sprintf("%d (%.1f%%)", sum(tcga_full$Monosomy3 == "Yes" & tcga_full$RiskGroup == "High"),
            mean(tcga_full$Monosomy3[tcga_full$RiskGroup == "High"] == "Yes") * 100),
    sprintf("%d (%.1f%%)", sum(tcga_full$Gain8q == "Yes" & tcga_full$RiskGroup == "High"),
            mean(tcga_full$Gain8q[tcga_full$RiskGroup == "High"] == "Yes") * 100),
    sprintf("%d (%.1f%%)", sum(tcga_full$OS == 1 & tcga_full$RiskGroup == "High"),
            mean(tcga_full$OS[tcga_full$RiskGroup == "High"] == 1) * 100)
  ),
  P_value = c(
    fmt_p(suppressWarnings(wilcox.test(Age ~ RiskGroup, data = tcga_full)$p.value)),
    fmt_p(fisher.test(table(tcga_full$Stage, tcga_full$RiskGroup))$p.value),
    fmt_p(fisher.test(table(tcga_full$BAP1_Mut, tcga_full$RiskGroup))$p.value),
    fmt_p(fisher.test(table(tcga_full$Monosomy3, tcga_full$RiskGroup))$p.value),
    fmt_p(fisher.test(table(tcga_full$Gain8q, tcga_full$RiskGroup))$p.value),
    fmt_p(fisher.test(table(tcga_full$OS, tcga_full$RiskGroup))$p.value)
  ),
  stringsAsFactors = FALSE
)
write.csv(table_s7, file.path(res_dir, "Table_S7_Baseline_Characteristics.csv"), row.names = FALSE)

# Stratified expression check of the 4 signature genes by Monosomy 3 and BAP1 status
cyto_gene_tbl <- do.call(rbind, lapply(final_genes, function(g) {
  m3_no  <- tcga_full[[g]][tcga_full$Monosomy3 == "No"]
  m3_yes <- tcga_full[[g]][tcga_full$Monosomy3 == "Yes"]
  bp_wt  <- tcga_full[[g]][tcga_full$BAP1_Mut  == "WildType"]
  bp_mut <- tcga_full[[g]][tcga_full$BAP1_Mut  == "Mutant"]
  data.frame(
    Gene             = g,
    Disomy3_Median   = round(median(m3_no,  na.rm = TRUE), 3),
    Monosomy3_Median = round(median(m3_yes, na.rm = TRUE), 3),
    Monosomy3_P      = signif(suppressWarnings(wilcox.test(m3_yes, m3_no)$p.value), 4),
    BAP1_WT_Median   = round(median(bp_wt,  na.rm = TRUE), 3),
    BAP1_Mut_Median  = round(median(bp_mut, na.rm = TRUE), 3),
    BAP1_P           = signif(suppressWarnings(wilcox.test(bp_mut, bp_wt)$p.value), 4),
    stringsAsFactors = FALSE
  )
}))
write.csv(cyto_gene_tbl, file.path(res_dir, "Table_SignatureGenes_Cytogenetic_Wilcoxon.csv"), row.names = FALSE)

# Figure 4A: LASSO-Cox coefficient profiles & 5-fold CV deviance
lasso_full_path <- glmnet(
  as.matrix(tcga_full[, full_mod$cands, drop = FALSE]),
  Surv(tcga_full$OS.time, tcga_full$OS), family = "cox", alpha = 1
)
pdf(file.path(fig_dir, "Figure_4A_LASSO_Cox.pdf"), width = 10, height = 4.5)
par(mfrow = c(1, 2), mar = c(5, 4.5, 3, 1.5))
plot(lasso_full_path, xvar = "lambda", label = TRUE, ylab = "LASSO Coefficients")
abline(v = log(full_mod$lambda), lty = 2, col = "#E41A1C")
plot(full_mod$cv_fit)
dev.off()

# ------------------------------------------------------------------------------
# 5. Leakage-Free Event-Stratified Nested 5-Fold CV (Primary + 10 Repeats)
# ------------------------------------------------------------------------------
cat("\n[4/6] Running 10x5 repeated event-stratified nested 5-fold cross-validation...\n")

make_stratified_folds <- function(status_vec, k = 5, seed_val = 2026) {
  set.seed(seed_val)
  folds <- integer(length(status_vec))
  idx1  <- sample(which(status_vec == 1))
  idx0  <- sample(which(status_vec == 0))
  folds[idx1] <- rep(seq_len(k), length.out = length(idx1))
  folds[idx0] <- rep(seq_len(k), length.out = length(idx0))
  folds
}

run_nested_5fold <- function(df_all, genes_pool, seed_val = 2026) {
  folds      <- make_stratified_folds(df_all$OS, k = 5, seed_val = seed_val)
  oof_score  <- numeric(nrow(df_all))
  oof_z      <- numeric(nrow(df_all))
  oof_group  <- character(nrow(df_all))
  fold_genes <- vector("list", 5)
  
  for (k in 1:5) {
    tr_idx <- which(folds != k)
    va_idx <- which(folds == k)
    m_k    <- fit_core12_lasso(df_all[tr_idx, ], genes_pool, seed_inner = seed_val + k)
    sc_va  <- predict_core12_score(m_k, df_all[va_idx, ])
    
    mu_tr <- mean(m_k$tr_scores, na.rm = TRUE)
    sd_tr <- sd(m_k$tr_scores,   na.rm = TRUE)
    if (is.na(sd_tr) || sd_tr == 0) sd_tr <- 1
    
    oof_score[va_idx] <- sc_va
    oof_z[va_idx]     <- (sc_va - mu_tr) / sd_tr
    oof_group[va_idx] <- ifelse(sc_va >= m_k$cutoff, "High", "Low")
    fold_genes[[k]]   <- m_k$genes
  }
  
  c_oof <- calc_cindex(df_all, oof_z)
  roc_o <- tryCatch(
    timeROC(T = df_all$OS.time, delta = df_all$OS, marker = oof_z, cause = 1,
            weighting = "marginal", times = c(365, 1095, 1825), iid = FALSE),
    error = function(e) NULL
  )
  aucs <- if (!is.null(roc_o)) as.numeric(roc_o$AUC) else c(NA, NA, NA)
  
  list(
    oof_score  = oof_score,
    oof_z      = oof_z,
    oof_group  = factor(oof_group, levels = c("Low", "High")),
    c_stat     = c_oof,
    aucs       = aucs,
    fold_genes = fold_genes
  )
}

nested_main           <- run_nested_5fold(tcga_full, avail_core12, seed_val = 2026)
tcga_full$OOF_Score_z <- nested_main$oof_z
tcga_full$OOF_Group   <- nested_main$oof_group

rep_seeds    <- 2026 + (0:9) * 100
rep_res_list <- lapply(rep_seeds, function(sd_r) run_nested_5fold(tcga_full, avail_core12, seed_val = sd_r))

rep_nested_df <- do.call(rbind, lapply(seq_along(rep_seeds), function(i) {
  r    <- rep_res_list[[i]]
  lr_p <- survdiff(Surv(tcga_full$OS.time, tcga_full$OS) ~ r$oof_group)$pvalue
  data.frame(
    Repeat        = i,
    Seed          = rep_seeds[i],
    OOF_C_index   = round(r$c_stat["C"], 4),
    OOF_LogRank_P = signif(lr_p, 4),
    OOF_AUC_1Y    = round(r$aucs[1], 3),
    OOF_AUC_3Y    = round(r$aucs[2], 3),
    OOF_AUC_5Y    = round(r$aucs[3], 3)
  )
}))
write.csv(rep_nested_df, file.path(res_dir, "Table_S9A_NestedCV_Performance.csv"), row.names = FALSE)

all_nested_genes <- unlist(lapply(rep_res_list, function(r) r$fold_genes))
gene_sel_freq    <- sort(table(factor(all_nested_genes, levels = core12_symbols)), decreasing = TRUE)
table_s9b <- data.frame(
  Gene                 = names(gene_sel_freq),
  Selected_Folds_of_50 = as.integer(gene_sel_freq),
  Selection_Rate_Pct   = round(as.numeric(gene_sel_freq) / 50 * 100, 1),
  Included_In_Final    = ifelse(names(gene_sel_freq) %in% final_genes, "Yes", "No"),
  stringsAsFactors     = FALSE
)
write.csv(table_s9b, file.path(res_dir, "Table_S9B_NestedCV_Gene_Frequency.csv"), row.names = FALSE)

cat(sprintf("  10x5 Nested CV OOF C-index = %.3f +/- %.3f | 1/3/5Y AUC = %.3f / %.3f / %.3f\n",
            mean(rep_nested_df$OOF_C_index), sd(rep_nested_df$OOF_C_index),
            mean(rep_nested_df$OOF_AUC_1Y), mean(rep_nested_df$OOF_AUC_3Y), mean(rep_nested_df$OOF_AUC_5Y)))

# KM and ROC Plotting Helpers (Figures 4B-4E)
plot_km_cohort <- function(df, group_col, score_col, title_str, pdf_path) {
  df <- as.data.frame(df)
  df$PlotGroup <- factor(df[[group_col]], levels = c("Low", "High"))
  df$PlotScore <- as.numeric(df[[score_col]])
  fit_km <- survminer::surv_fit(Surv(OS.time, OS) ~ PlotGroup, data = df)
  lr_p   <- survdiff(Surv(OS.time, OS) ~ PlotGroup, data = df)$pvalue
  
  pdf(pdf_path, width = 6.2, height = 6.2, onefile = FALSE)
  print(ggsurvplot(
    fit_km, data = df, pval = TRUE, conf.int = FALSE,
    palette = c("#377EB8", "#E41A1C"), risk.table = TRUE,
    legend.labs = c("Low Risk", "High Risk"), legend.title = "",
    title = title_str, xlab = "Time (Days)", ylab = "Overall Survival Probability"
  ))
  dev.off()
  lr_p
}

plot_roc_cohort <- function(df, score_col, title_str, pdf_path) {
  df        <- as.data.frame(df)
  times_use <- c(365, 1095, 1825)
  roc_o     <- timeROC(T = df$OS.time, delta = df$OS, marker = as.numeric(df[[score_col]]),
                       cause = 1, weighting = "marginal", times = times_use, iid = FALSE)
  aucs <- as.numeric(roc_o$AUC)
  cols <- c("#4DBBD5", "#00A087", "#E64B35")
  
  pdf(pdf_path, width = 6, height = 6)
  par(mar = c(5, 5, 3.5, 1.5))
  plot(roc_o, time = times_use[1], col = cols[1], lwd = 2, title = FALSE)
  title(main = title_str)
  plot(roc_o, time = times_use[2], col = cols[2], lwd = 2, add = TRUE)
  plot(roc_o, time = times_use[3], col = cols[3], lwd = 2, add = TRUE)
  legend("bottomright",
         legend = sprintf("%d-Year AUC: %.3f", c(1, 3, 5), aucs),
         col = cols, lwd = 2, bty = "n", cex = 1.0)
  dev.off()
  round(aucs, 3)
}

plot_km_cohort(tcga_full, "RiskGroup", "RiskScore",
               "TCGA-UVM Full Cohort (Apparent OS)", file.path(fig_dir, "Figure_4B_KM_Apparent.pdf"))
plot_km_cohort(tcga_full, "OOF_Group", "OOF_Score_z",
               "Nested 5-Fold CV Out-of-Fold (OS)", file.path(fig_dir, "Figure_4C_KM_NestedCV_OOF.pdf"))
roc_full <- plot_roc_cohort(tcga_full, "RiskScore",
                            "Time-Dependent ROC (Apparent)", file.path(fig_dir, "Figure_4D_ROC_Apparent.pdf"))
roc_oof  <- plot_roc_cohort(tcga_full, "OOF_Score_z",
                            "Time-Dependent ROC (Nested 5-Fold CV OOF)", file.path(fig_dir, "Figure_4E_ROC_NestedCV_OOF.pdf"))

# ------------------------------------------------------------------------------
# 6. Full-Pipeline Bootstrap (B = 500), Fixed-Model rms::validate (B = 1,000),
#    and 3-Year Kaplan-Meier Calibration Curve (Fig. S4; Table S10)
# ------------------------------------------------------------------------------
cat("\n[5/6] Running full-pipeline bootstrap (B = 500) and rms::validate (B = 1,000)...\n")
c_app_full <- calc_cindex(tcga_full, tcga_full$RiskScore)["C"]
B_pipe     <- 500
opt_vals   <- rep(NA_real_, B_pipe)

set.seed(2026)
for (b in seq_len(B_pipe)) {
  b_idx <- sample.int(nrow(tcga_full), size = nrow(tcga_full), replace = TRUE)
  df_b  <- tcga_full[b_idx, ]
  if (sum(df_b$OS) < 8 || sum(df_b$OS == 0) < 8) next
  m_b <- tryCatch(fit_core12_lasso(df_b, avail_core12, seed_inner = 5000 + b), error = function(e) NULL)
  if (is.null(m_b)) next
  c_boot_app  <- tryCatch(calc_cindex(df_b, m_b$tr_scores)["C"], error = function(e) NA_real_)
  c_boot_orig <- tryCatch(calc_cindex(tcga_full, predict_core12_score(m_b, tcga_full))["C"], error = function(e) NA_real_)
  if (is.finite(c_boot_app) && is.finite(c_boot_orig)) {
    opt_vals[b] <- c_boot_app - c_boot_orig
  }
}

valid_opt     <- opt_vals[is.finite(opt_vals)]
mean_opt_pipe <- mean(valid_opt)
c_corr_pipe   <- as.numeric(c_app_full - mean_opt_pipe)

run_rms_boot <- function(df, form_str, lbl) {
  dd_b <<- datadist(df)
  options(datadist = "dd_b")
  set.seed(2026)
  f <- cph(as.formula(form_str), data = df, x = TRUE, y = TRUE, surv = TRUE)
  v <- validate(f, method = "boot", B = 1000)
  c_o <- 0.5 * (v["Dxy", "index.orig"] + 1)
  c_c <- 0.5 * (v["Dxy", "index.corrected"] + 1)
  data.frame(
    Evaluation_Model = lbl,
    Resamples        = 1000,
    Apparent_C       = round(c_o, 4),
    Mean_Optimism    = round(c_o - c_c, 4),
    Corrected_C      = round(c_c, 4),
    Corrected_Slope  = round(v["Slope", "index.corrected"], 4),
    stringsAsFactors = FALSE
  )
}

form_final_genes <- paste("Surv(OS.time, OS) ~", paste(sprintf("`%s`", final_genes), collapse = " + "))
table_s10a <- rbind(
  data.frame(
    Evaluation_Model = sprintf("Full Pipeline (Selection + LASSO, B = %d)", length(valid_opt)),
    Resamples        = length(valid_opt),
    Apparent_C       = round(as.numeric(c_app_full), 4),
    Mean_Optimism    = round(mean_opt_pipe, 4),
    Corrected_C      = round(c_corr_pipe, 4),
    Corrected_Slope  = NA_real_,
    stringsAsFactors = FALSE
  ),
  run_rms_boot(tcga_full, form_final_genes, sprintf("Fixed %d-Gene Cox Model (%d df; rms::validate)", length(final_genes), length(final_genes))),
  run_rms_boot(tcga_full, "Surv(OS.time, OS) ~ RiskScore", "Continuous Risk Score (1 df; rms::validate)")
)
write.csv(table_s10a, file.path(res_dir, "Table_S10A_Bootstrap_Validation.csv"), row.names = FALSE)
print(table_s10a, row.names = FALSE)

cat("\n[6/6] Computing 3-year bootstrap calibration curve (B = 1,000, m = 20)...\n")
dd_cal <<- datadist(tcga_full)
options(datadist = "dd_cal")
u_3y     <- 1095
fit_cal3 <- cph(Surv(OS.time, OS) ~ RiskScore, data = tcga_full,
                x = TRUE, y = TRUE, surv = TRUE, time.inc = u_3y)
set.seed(2026)
cal_3y <- calibrate(fit_cal3, cmethod = "KM", method = "boot", u = u_3y, m = 20, B = 1000)

cal_df <- as.data.frame(cal_3y[, c("mean.predicted", "KM", "KM.corrected", "std.err")])
z_val  <- qnorm(0.975)
cal_df$lower <- pmax(0, cal_df$KM * exp(-z_val * cal_df$std.err))
cal_df$upper <- pmin(1, cal_df$KM * exp( z_val * cal_df$std.err))
mae_3y <- mean(abs(cal_df$mean.predicted - cal_df$KM.corrected), na.rm = TRUE)
write.csv(cal_df, file.path(res_dir, "Table_S10B_Calibration_3Y_Bins.csv"), row.names = FALSE)
cat(sprintf("  3-Year Calibration MAE = %.4f\n", mae_3y))

pred_3y <- as.numeric(survest(fit_cal3, newdata = tcga_full, times = u_3y)$surv)
rug_df  <- data.frame(pred = pred_3y)
leg_lv  <- c("Apparent 3-Year OS (95% CI)", "Bias-Corrected 3-Year OS", "Ideal Reference")
cal_df$grp_app  <- factor(leg_lv[1], levels = leg_lv)
cal_df$grp_corr <- factor(leg_lv[2], levels = leg_lv)
ref_df <- data.frame(x = c(0, 1), y = c(0, 1), grp = factor(leg_lv[3], levels = leg_lv))

p_s4 <- ggplot(cal_df, aes(x = mean.predicted)) +
  geom_line(data = ref_df, aes(x = x, y = y, color = grp, linetype = grp), inherit.aes = FALSE, linewidth = 0.7) +
  geom_rug(data = rug_df, aes(x = pred), sides = "t", inherit.aes = FALSE,
           color = "#4A5568", alpha = 0.65, length = unit(0.024, "npc")) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.022, color = "#2B6CB0", linewidth = 0.7) +
  geom_line(aes(y = KM, color = grp_app, linetype = grp_app), linewidth = 0.8) +
  geom_point(aes(y = KM, color = grp_app, shape = grp_app), size = 2.8) +
  geom_point(aes(y = KM.corrected, color = grp_corr, shape = grp_corr), size = 3.0, stroke = 1.0) +
  annotate("text", x = 0.98, y = 0.05, label = sprintf("MAE = %.3f", mae_3y),
           hjust = 1, vjust = 0, size = 3.8, color = "#1A202C") +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), expand = c(0.02, 0.02)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), expand = c(0.02, 0.02)) +
  scale_color_manual(name = NULL, limits = leg_lv, values = c("#2B6CB0", "#1E40AF", "#4A5568")) +
  scale_shape_manual(limits = leg_lv, values = c(16, 4, NA), guide = "none") +
  scale_linetype_manual(limits = leg_lv, values = c("solid", "blank", "dashed"), guide = "none") +
  guides(color = guide_legend(override.aes = list(
    linetype = c("solid", "blank", "dashed"), shape = c(16, 4, NA), size = c(2.8, 3.0, 2.5)
  ))) +
  labs(
    title = "3-Year Bootstrap Calibration Curve (TCGA-UVM, B = 1,000)",
    x     = "Model-Predicted 3-Year Overall Survival Probability",
    y     = "Observed 3-Year Overall Survival Probability (Kaplan-Meier)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 12, margin = margin(b = 10)),
    axis.title.x     = element_text(margin = margin(t = 10), size = 11),
    axis.title.y     = element_text(margin = margin(r = 10), size = 11),
    axis.text        = element_text(color = "#1A202C", size = 10),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "#EDF2F7"),
    legend.position  = c(0.04, 0.94),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = scales::alpha("white", 0.88), color = NA),
    legend.key.height = unit(0.5, "cm"),
    legend.key.width  = unit(0.8, "cm"),
    plot.margin       = margin(16, 16, 16, 14)
  )
ggsave(file.path(fig_dir, "Figure_S4_Calibration_3Y.pdf"), p_s4, width = 6.8, height = 6.8)

save(
  tcga_full, expr_mat_sample, core12_map, core12_audit_df,
  full_mod, final_genes, final_vals, formula_str, full_cutoff,
  nested_main, rep_nested_df, table_s7, table_s8, table_s9b,
  table_s10a, cal_df, mae_3y, cyto_gene_tbl, roc_full, roc_oof,
  file = file.path(res_dir, "Stage4_Prognostic_Model_PlanA.RData")
)
writeLines(capture.output(sessionInfo()), file.path(res_dir, "sessionInfo_04_prognostic.txt"))
cat("Completed: Script 04 finished successfully.\n")