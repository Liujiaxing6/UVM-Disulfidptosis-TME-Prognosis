# ==============================================================================
# Script 05: Univariate and Multivariate Cox Regression, Chromosome 3-Stratified
#            and Parsimonious High-EPV Sensitivity Models, Schoenfeld PH & VIF
#            Diagnostics, Clinical Nomogram, and 3-Year Decision Curve Analysis
#
# Project:   A Disulfidptosis-Associated Transcriptomic Signature Reflects Tumor
#            Microenvironment Composition and Prognosis in Uveal Melanoma
# License:   MIT License (Copyright (c) 2026 Jiaxing Liu)
#
# Manuscript Outputs:
#   - figures/Figure_5A_Multivariate_Cox_Forest.pdf
#   - figures/Figure_5B_BAP1_KM.pdf
#   - figures/Figure_5C_Nomogram.pdf
#   - figures/Figure_5D_DCA_3Y.pdf
#   - results/Table_S11_Univariate_Primary_Multivariate_Cox.csv
#   - results/Table_S12_Sensitivity_Multivariate_Cox.csv
#   - results/Table_Diagnostics_PH_VIF.csv
#   - results/Stage5_Multivariate_Clinical_Utility.RData
# ==============================================================================

rm(list = ls())
while (!is.null(dev.list())) dev.off()
set.seed(2026)

suppressPackageStartupMessages({
  library(survival)
  library(survminer)
  library(rms)
  library(dcurves)
  library(ggplot2)
  library(dplyr)
})

options(stringsAsFactors = FALSE)

res_dir <- "results"
fig_dir <- "figures"
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

stage4_rdata <- file.path(res_dir, "Stage4_Prognostic_Model_PlanA.RData")
if (!file.exists(stage4_rdata)) {
  stop("Missing results/Stage4_Prognostic_Model_PlanA.RData. Please run Script 04 first.")
}
load(stage4_rdata)

# Formatting helpers
fmt_p  <- function(p) ifelse(is.na(p) | is.null(p), "NA", ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p)))
fmt_hr <- function(hr, lo, hi) {
  if (is.na(hr) || !is.finite(hr) || hr > 100) return("Not estimable (separation)")
  sprintf("%.2f (%.2f-%.2f)", hr, lo, hi)
}

map_cox_label <- function(v) {
  dplyr::case_when(
    v == "RiskScore_z" ~ "Risk Score (per 1-SD increase)",
    v == "RiskScore"   ~ "Risk Score (per 1-unit increase)",
    v == "Age"         ~ "Age (years)",
    grepl("BAP1", v)   ~ "BAP1 Status (Mutant vs. Wild-type)",
    grepl("Stage", v)  ~ "AJCC Stage (III/IV vs. I/II)",
    grepl("Gain8q", v) ~ "Chromosome 8q Status (Gain vs. Normal)",
    TRUE               ~ v
  )
}

extract_cox_table <- function(fit_obj, model_name) {
  s <- summary(fit_obj)
  data.frame(
    Model      = model_name,
    Variable   = map_cox_label(rownames(s$coefficients)),
    HR         = round(s$conf.int[, 1], 3),
    Lower_95CI = round(s$conf.int[, 3], 3),
    Upper_95CI = round(s$conf.int[, 4], 3),
    HR_95CI    = mapply(fmt_hr, s$conf.int[, 1], s$conf.int[, 3], s$conf.int[, 4]),
    P_value    = signif(s$coefficients[, 5], 4),
    P_fmt      = vapply(s$coefficients[, 5], fmt_p, character(1)),
    stringsAsFactors = FALSE
  )
}

# Explicit reference levels (BAP1 WildType, Stage I/II, normal 8q, disomy 3)
tcga_full$BAP1_Mut  <- factor(tcga_full$BAP1_Mut,  levels = c("WildType", "Mutant"))
tcga_full$Stage     <- factor(tcga_full$Stage,     levels = c("I/II", "III/IV"))
tcga_full$Gain8q    <- factor(tcga_full$Gain8q,    levels = c("No", "Yes"))
tcga_full$Monosomy3 <- factor(tcga_full$Monosomy3, levels = c("No", "Yes"))

# Complete-case subset for primary & chr3-stratified multivariate models (n = 79, 22 OS events)
df_multi <- droplevels(tcga_full[complete.cases(
  tcga_full[, c("OS.time", "OS", "RiskScore_z", "Age", "BAP1_Mut", "Stage", "Gain8q", "Monosomy3")]
), ])

# ------------------------------------------------------------------------------
# 1. Univariate, Primary Multivariate, Bivariate, & Sensitivity Cox Models
# ------------------------------------------------------------------------------
cat("[1/5] Fitting univariate, primary multivariate, and sensitivity Cox models...\n")

uni_specs <- list(
  "Risk Score (per 1-SD increase)"          = "RiskScore_z",
  "Age (years)"                             = "Age",
  "BAP1 Status (Mutant vs. Wild-type)"      = "BAP1_Mut",
  "AJCC Stage (III/IV vs. I/II)"            = "Stage",
  "Chromosome 8q Status (Gain vs. Normal)"  = "Gain8q",
  "Chromosome 3 Status (Monosomy vs. Disomy)" = "Monosomy3"
)

table_uni <- do.call(rbind, lapply(names(uni_specs), function(lbl) {
  v   <- uni_specs[[lbl]]
  sub <- tcga_full[!is.na(tcga_full[[v]]), ]
  fit <- suppressWarnings(coxph(as.formula(paste("Surv(OS.time, OS) ~", v)), data = sub))
  s   <- summary(fit)
  data.frame(
    Variable     = lbl,
    Uni_N_Events = sprintf("%d (%d)", nrow(sub), sum(sub$OS)),
    Uni_HR_95CI  = fmt_hr(s$conf.int[1, 1], s$conf.int[1, 3], s$conf.int[1, 4]),
    Uni_P        = fmt_p(s$coefficients[1, 5]),
    stringsAsFactors = FALSE
  )
}))

# Primary multivariate Cox model (n = 79, 22 OS events; EPV = 4.40)
cox_primary <- coxph(Surv(OS.time, OS) ~ RiskScore_z + Age + BAP1_Mut + Stage + Gain8q, data = df_multi)

# Bivariate Cox model (raw continuous risk score per 1-unit + BAP1 mutation; n = 80)
cox_bivar <- coxph(Surv(OS.time, OS) ~ RiskScore + BAP1_Mut, data = tcga_full)

# Sensitivity Model A: Stratified by chromosome 3 monosomy (n = 79, 22 OS events)
cox_sens_m3 <- coxph(
  Surv(OS.time, OS) ~ RiskScore_z + Age + BAP1_Mut + Stage + Gain8q + strata(Monosomy3),
  data = df_multi
)

# Sensitivity Model B: Parsimonious high-EPV model (univariately significant predictors; n = 80, EPV = 7.67)
cox_sens_pars <- coxph(Surv(OS.time, OS) ~ RiskScore_z + Age + Gain8q, data = tcga_full)

tbl_primary <- extract_cox_table(cox_primary,   "Primary_Multivariate_n79")
tbl_sens_m3 <- extract_cox_table(cox_sens_m3,   "Sensitivity_A_Monosomy3_Stratified_n79")
tbl_sens_pa <- extract_cox_table(cox_sens_pars, "Sensitivity_B_Parsimonious_HighEPV_n80")
tbl_bivar   <- extract_cox_table(cox_bivar,     "Bivariate_RawRiskScore_BAP1_n80")

# Table S11: Combined Univariate + Primary Multivariate Cox summary
table_s11 <- merge(
  table_uni,
  tbl_primary[, c("Variable", "HR_95CI", "P_fmt")],
  by = "Variable", all.x = TRUE, sort = FALSE
)
colnames(table_s11)[5:6] <- c("Multi_HR_95CI", "Multi_P")
table_s11 <- table_s11[match(names(uni_specs), table_s11$Variable), ]
write.csv(table_s11, file.path(res_dir, "Table_S11_Univariate_Primary_Multivariate_Cox.csv"), row.names = FALSE)

# Table S12: Sensitivity and Bivariate Multivariate Cox models
table_s12 <- rbind(tbl_sens_m3, tbl_sens_pa, tbl_bivar)
write.csv(table_s12, file.path(res_dir, "Table_S12_Sensitivity_Multivariate_Cox.csv"), row.names = FALSE)

cat("\n--- Table S11: Univariate & Primary Multivariate Cox ---\n")
print(table_s11, row.names = FALSE)
cat("\n--- Table S12: Sensitivity & Bivariate Cox Models ---\n")
print(table_s12[, c("Model", "Variable", "HR_95CI", "P_fmt")], row.names = FALSE)

# ------------------------------------------------------------------------------
# 2. Proportional-Hazards (Schoenfeld Residuals) and Multicollinearity (VIF)
# ------------------------------------------------------------------------------
cat("\n[2/5] Running Schoenfeld proportional-hazards tests and VIF diagnostics...\n")
cox_uni_rs <- coxph(Surv(OS.time, OS) ~ RiskScore_z, data = tcga_full)
zph_uni    <- cox.zph(cox_uni_rs)
zph_prim   <- cox.zph(cox_primary)
zph_m3     <- cox.zph(cox_sens_m3)
zph_pars   <- cox.zph(cox_sens_pars)

dd_multi <<- datadist(df_multi)
options(datadist = "dd_multi")
cph_primary <- cph(
  Surv(OS.time, OS) ~ RiskScore_z + Age + BAP1_Mut + Stage + Gain8q,
  data = df_multi, x = TRUE, y = TRUE, surv = TRUE
)
vif_vals <- rms::vif(cph_primary)

diag_tbl <- data.frame(
  Diagnostic = c(
    "Schoenfeld_Global_Univariate_RiskScore_z",
    paste0("Schoenfeld_Primary_", rownames(zph_prim$table)),
    "Schoenfeld_Global_Monosomy3_Stratified",
    "Schoenfeld_Global_Parsimonious_HighEPV",
    paste0("VIF_", names(vif_vals))
  ),
  Value = round(c(
    zph_uni$table["GLOBAL", "p"],
    as.numeric(zph_prim$table[, "p"]),
    zph_m3$table["GLOBAL", "p"],
    zph_pars$table["GLOBAL", "p"],
    as.numeric(vif_vals)
  ), 4),
  stringsAsFactors = FALSE
)
write.csv(diag_tbl, file.path(res_dir, "Table_Diagnostics_PH_VIF.csv"), row.names = FALSE)
cat(sprintf("  Schoenfeld global P: uni = %.3f | primary = %.3f | stratified = %.3f | parsimonious = %.3f\n",
            zph_uni$table["GLOBAL", "p"], zph_prim$table["GLOBAL", "p"],
            zph_m3$table["GLOBAL", "p"], zph_pars$table["GLOBAL", "p"]))
cat(sprintf("  Maximum VIF in primary multivariate model = %.3f\n", max(vif_vals)))

# ------------------------------------------------------------------------------
# 3. Figure 5A (Primary Multivariate Cox Forest Plot) & Figure 5B (BAP1 KM)
# ------------------------------------------------------------------------------
cat("\n[3/5] Generating Figure 5A (Multivariate Cox forest plot) and Figure 5B (BAP1 KM)...\n")

p_5a <- ggforest(
  cox_primary,
  data     = df_multi,
  main     = "Multivariate Cox Regression (Adjusted for Age, BAP1, Stage, and 8q Gain)",
  fontsize = 0.82
)
ggsave(file.path(fig_dir, "Figure_5A_Multivariate_Cox_Forest.pdf"), p_5a, width = 9.2, height = 5.2)

fit_bap1_km <- survminer::surv_fit(Surv(OS.time, OS) ~ BAP1_Mut, data = tcga_full)
bap1_lr_p   <- survdiff(Surv(OS.time, OS) ~ BAP1_Mut, data = tcga_full)$pvalue
cat(sprintf("  BAP1 mutation KM log-rank P = %.4f (Wild-type n = %d, Mutant n = %d)\n",
            bap1_lr_p, sum(tcga_full$BAP1_Mut == "WildType"), sum(tcga_full$BAP1_Mut == "Mutant")))

pdf(file.path(fig_dir, "Figure_5B_BAP1_KM.pdf"), width = 6.2, height = 6.2, onefile = FALSE)
print(ggsurvplot(
  fit_bap1_km,
  data         = tcga_full,
  pval         = TRUE,
  conf.int     = FALSE,
  risk.table   = TRUE,
  palette      = c("#377EB8", "#E41A1C"),
  legend.labs  = c("BAP1 Wild-type", "BAP1 Mutant"),
  legend.title = "",
  title        = "BAP1 Mutation and Overall Survival",
  xlab         = "Time (Days)",
  ylab         = "Overall Survival Probability"
))
dev.off()

# ------------------------------------------------------------------------------
# 4. Figure 5C: Multivariate Clinical Nomogram (3-Year and 5-Year OS)
# ------------------------------------------------------------------------------
cat("[4/5] Generating Figure 5C (3-year and 5-year OS nomogram)...\n")

surv_fn <- Survival(cph_primary)
nom_obj <- nomogram(
  cph_primary,
  fun      = list(function(x) surv_fn(1095, x), function(x) surv_fn(1825, x)),
  lp       = FALSE,
  funlabel = c("3-Year Survival", "5-Year Survival"),
  maxscale = 100
)
pdf(file.path(fig_dir, "Figure_5C_Nomogram.pdf"), width = 10.5, height = 7)
plot(nom_obj)
dev.off()

# ------------------------------------------------------------------------------
# 5. Figure 5D: 3-Year Decision Curve Analysis (Nomogram vs. Risk Score Alone)
# ------------------------------------------------------------------------------
cat("[5/5] Generating Figure 5D (3-year Decision Curve Analysis)...\n")

df_multi$Nomogram_Pred <- 1 - as.numeric(survest(cph_primary, newdata = df_multi, times = 1095)$surv)
cph_risk_only <- cph(Surv(OS.time, OS) ~ RiskScore_z, data = df_multi, x = TRUE, y = TRUE, surv = TRUE)
df_multi$RiskScore_Pred <- 1 - as.numeric(survest(cph_risk_only, newdata = df_multi, times = 1095)$surv)

dca_res <- dcurves::dca(
  Surv(OS.time, OS) ~ Nomogram_Pred + RiskScore_Pred,
  data  = df_multi,
  time  = 1095,
  label = list(Nomogram_Pred = "Combined Nomogram", RiskScore_Pred = "Risk Score Alone")
)
pdf(file.path(fig_dir, "Figure_5D_DCA_3Y.pdf"), width = 7, height = 6)
print(plot(dca_res, smooth = TRUE))
dev.off()

save(
  df_multi, cox_primary, cox_bivar, cox_sens_m3, cox_sens_pars,
  table_s11, table_s12, diag_tbl, zph_uni, zph_prim, zph_m3, zph_pars,
  vif_vals, bap1_lr_p, nom_obj, dca_res,
  file = file.path(res_dir, "Stage5_Multivariate_Clinical_Utility.RData")
)
writeLines(capture.output(sessionInfo()), file.path(res_dir, "sessionInfo_05_clinical.txt"))
cat("Completed: Script 05 finished successfully.\n")