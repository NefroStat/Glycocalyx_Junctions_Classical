# ==============================================================================
# COMPLETE REPRODUCIBLE ANALYTICAL PIPELINE
# ==============================================================================
# Study:
#   In Situ Mapping of Glypican-1 and VE-Cadherin in Human Coronary Arteries
#   and Myocardium: Radial Medial Spatial Distribution Patterns and
#   Erythrocytic Determinants of Glycocalyx Integrity
#
# Purpose:
#   Single unified, end-to-end reproducible R script that generates all
#   processed datasets, primary and sensitivity statistical tables, and
#   publication-grade figures directly from `data/raw/dataset_ideal.xlsx`:
#     1. Data loading, English snake_case standardization, missingness audit
#        (Table S1), and biological range screening.
#     2. Unimputed observed baseline comparisons (Table 1, Table 3, Table S2)
#        with continuity-corrected Mann-Whitney U tests, Hodges-Lehmann
#        estimates, and exact Fisher's exact tests (both 2x2 and full-tier).
#     3. Unified MICE PMM multiple imputation (m = 30 primary; m = 50
#        sensitivity; maxit = 20; seed = 123) and convergence/KS diagnostics.
#     4. Primary Rubin-pooled multivariable OLS regressions (Table 4, Table S3),
#        multi-imputation diagnostics (Shapiro-Wilk, Breusch-Pagan, VIF,
#        Cook's D, leverage), and comprehensive sensitivity suite:
#        - m = 50 pooled OLS, unimputed complete-case OLS (n = 40),
#          pooled sqrt-transformed OLS, and pooled Huber robust RLM (MASS::rlm)
#        - Extended LV remodeling models (binary LVH, continuous LV wall
#          thickness, and parsimonious renal-adjusted LVH model)
#        - Hemoglobin substitution models and RBC-hemoglobin collinearity audit
#        - Rubin-pooled proportional odds ordinal logistic regression
#          (MASS::polr with exact Barnard-Rubin t-based 95% CIs)
#     5. Pairwise Spearman rank correlations across all 14 retained continuous
#        variables (91 unique pairs): Fisher-z Rubin-pooled (m = 30) and
#        unimputed pairwise-complete observed data with BH-FDR adjustment
#        (Table S4).
#     6. Radial medial GPC-1 spatial distribution pattern (Patterns 1-4)
#        concordance and case-level comparison against QuPath scores.
#     7. Export of formatted supplementary workbooks:
#        - outputs/supplementary/Supplementary_Material_Tables_S1_S4.xlsx
#        - outputs/supplementary/Supplementary_Sensitivity_Compendium.xlsx
#     8. Export of 600 DPI TIFF and Vector PDF publication figures:
#        - Figure 4 (Baseline IHC comparisons)
#        - Figure 5 (Rubin-pooled OLS forest plot)
#        - Figure 6 (Rubin-pooled Spearman FDR correlation heatmap)
#        - Supplementary Fig. S2 (MICE convergence traceplots & density overlays)
#        - Supplementary Fig. S3 (Medial GPC-1 patterns vs. QuPath scores)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readxl)
  library(writexl)
  library(openxlsx)
  library(mice)
  library(MASS)
  library(Hmisc)
  library(lmtest)
  library(ggplot2)
  library(ggpubr)
})

# ==============================================================================
# 0. PORTABLE PROJECT ROOT DETECTION & DIRECTORY SETUP
# ==============================================================================
detect_project_root <- function() {
  candidates <- character()

  # 1) RStudio active script directory and its parent
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    sp <- tryCatch(rstudioapi::getActiveDocumentContext()$path, error = function(e) "")
    if (nzchar(sp)) {
      sd <- dirname(sp)
      candidates <- c(candidates, sd, dirname(sd))
    }
  }
  # 2) here::here() if available
  if (requireNamespace("here", quietly = TRUE)) {
    hp <- tryCatch(here::here(), error = function(e) "")
    if (nzchar(hp)) candidates <- c(candidates, hp)
  }
  # 3) Current working directory and parent
  wd <- getwd()
  candidates <- c(candidates, wd, dirname(wd))

  for (cand in unique(candidates)) {
    if (nzchar(cand) && file.exists(file.path(cand, "data", "raw", "dataset_ideal.xlsx"))) {
      return(normalizePath(cand, winslash = "/"))
    }
  }
  stop(
    "Could not locate 'data/raw/dataset_ideal.xlsx'.\n",
    "Please place this script inside the project root (or 'scripts/' subfolder), ",
    "or set your working directory to the project root using setwd()."
  )
}

project_root  <- detect_project_root()
raw_data_path <- file.path(project_root, "data", "raw", "dataset_ideal.xlsx")
proc_dir      <- file.path(project_root, "data", "processed")
fig_dir       <- file.path(project_root, "outputs", "figures")
supp_dir      <- file.path(project_root, "outputs", "supplementary")

dir.create(proc_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)

message("Project root detected: ", project_root)

# ==============================================================================
# 1. LOAD RAW DATASET, STANDARDIZE NAMES & BUILD LABEL DICTIONARY
# ==============================================================================
raw_orig <- read_excel(raw_data_path)
n_total  <- nrow(raw_orig)

col_rename_map <- c(
  "id"                      = "patient_id",
  "stat_ch"                 = "male_sex",
  "vik"                     = "age_years",
  "arterialna_gipertenziya" = "arterial_hypertension",
  "osnovne_zakhvoryuvannya" = "primary_diagnosis",
  "khkhn"                   = "chronic_kidney_disease",
  "infarkt_kardioskleroz"   = "mi_cardiosclerosis",
  "tsukrovyi_diabet"        = "type2_diabetes",
  "ozhyrinnya"              = "obesity",
  "ve_cadh_arteriya"        = "ve_cadherin_artery",
  "ve_cadh_arteriola"       = "ve_cadherin_arteriole",
  "gpc_1_stinka"            = "glypican1_vascular_wall",
  "gpc_1_stadiya"           = "glypican1_pattern",
  "gpc_1_endoteliy"         = "glypican1_endothelium",
  "stadiya"                 = "overall_remodeling_stage",
  "neovaskulyaryzatsiya"    = "microvascular_neovascularization",
  "kaltsynaty"              = "vascular_calcification",
  "nekroz"                  = "myocardial_vascular_necrosis",
  "zapalennya"              = "perivascular_inflammation",
  "grupa"                   = "study_group",
  "stinka_lsh"              = "lv_wall_thickness_cm",
  "zagalnyi_bilirubin"      = "total_bilirubin_umol_l",
  "zagalnyi_bilok"          = "total_protein_g_l",
  "kreatynin"               = "serum_creatinine_umol_l",
  "sechovyna"               = "blood_urea_mmol_l",
  "crp"                     = "crp_mg_l",
  "inr"                     = "inr",
  "pti"                     = "prothrombin_index_pct",
  "fibrynogen"              = "fibrinogen_g_l",
  "aptt"                    = "aptt_sec",
  "tch"                     = "thrombin_time_sec",
  "pch"                     = "recalcification_time_sec",
  "ast"                     = "ast_u_l",
  "alt"                     = "alt_u_l",
  "prokaltsytonin"          = "procalcitonin_ng_ml",
  "wbc"                     = "wbc_10e9_l",
  "rbc"                     = "rbc_10e12_l",
  "hgb"                     = "hemoglobin_g_l",
  "plt"                     = "platelets_10e9_l",
  "tryglitserydy"           = "triglycerides_mmol_l",
  "kholesteryn"             = "total_cholesterol_mmol_l",
  "lpvsh"                   = "hdl_cholesterol_mmol_l",
  "lpnsh"                   = "ldl_cholesterol_mmol_l",
  "troponin_i"              = "troponin_i_ng_ml"
)

master_label_dict <- c(
  "patient_id"                       = "Patient ID",
  "male_sex"                         = "Male sex",
  "age_years"                        = "Age, years",
  "arterial_hypertension"            = "Arterial hypertension",
  "primary_diagnosis"                = "Primary diagnosis",
  "chronic_kidney_disease"           = "Chronic kidney disease",
  "mi_cardiosclerosis"               = "Post-infarction scarring and/or diffuse fibrosis",
  "type2_diabetes"                   = "Type 2 diabetes mellitus",
  "obesity"                          = "Obesity",
  "ve_cadherin_artery"               = "Arterial VE-cadherin (IHC score), AU",
  "ve_cadherin_arteriole"            = "Arteriolar VE-cadherin (semi-quantitative score), points",
  "glypican1_vascular_wall"          = "Vascular wall GPC-1 (IHC score), AU",
  "glypican1_pattern"                = "Medial GPC-1 radial spatial pattern (Patterns 1–4)",
  "glypican1_endothelium"            = "Endothelial GPC-1 (IHC score), AU",
  "overall_remodeling_stage"         = "Coronary atherosclerosis stage (Stages 0–6)",
  "microvascular_neovascularization" = "Microvascular neovascularization",
  "vascular_calcification"           = "Vascular wall calcification (Grades 0–2)",
  "myocardial_vascular_necrosis"     = "Myocardial / vascular necrosis",
  "perivascular_inflammation"        = "Perivascular inflammation",
  "study_group"                      = "Study group (LV hypertrophy stratification)",
  "lv_wall_thickness_cm"             = "Left ventricular wall thickness, cm",
  "total_bilirubin_umol_l"           = "Total bilirubin, µmol/L",
  "total_protein_g_l"                = "Total protein, g/L",
  "serum_creatinine_umol_l"          = "Serum creatinine, µmol/L",
  "blood_urea_mmol_l"                = "Blood urea, mmol/L",
  "crp_mg_l"                         = "C-reactive protein, mg/L",
  "inr"                              = "International normalized ratio (INR)",
  "prothrombin_index_pct"            = "Prothrombin index, %",
  "fibrinogen_g_l"                   = "Fibrinogen, g/L",
  "aptt_sec"                         = "Activated partial thromboplastin time (aPTT), s",
  "thrombin_time_sec"                = "Thrombin time, s",
  "recalcification_time_sec"         = "Plasma recalcification time, s",
  "ast_u_l"                          = "Aspartate aminotransferase (AST), U/L",
  "alt_u_l"                          = "Alanine aminotransferase (ALT), U/L",
  "procalcitonin_ng_ml"              = "Procalcitonin, ng/mL",
  "wbc_10e9_l"                       = "White blood cell count, ×10⁹/L",
  "rbc_10e12_l"                      = "Red blood cell count, ×10¹²/L",
  "hemoglobin_g_l"                   = "Hemoglobin, g/L",
  "platelets_10e9_l"                 = "Platelet count, ×10⁹/L",
  "triglycerides_mmol_l"             = "Triglycerides, mmol/L",
  "total_cholesterol_mmol_l"         = "Total cholesterol, mmol/L",
  "hdl_cholesterol_mmol_l"           = "High-density lipoprotein (HDL) cholesterol, mmol/L",
  "ldl_cholesterol_mmol_l"           = "Low-density lipoprotein (LDL) cholesterol, mmol/L",
  "troponin_i_ng_ml"                 = "Troponin I, ng/mL"
)

get_pub_label <- function(code) {
  sapply(as.character(code), function(x) {
    ifelse(x %in% names(master_label_dict), master_label_dict[[x]], x)
  })
}

rename_en <- function(df) {
  cn <- names(df)
  for (i in seq_along(cn)) {
    if (cn[i] %in% names(col_rename_map)) cn[i] <- col_rename_map[[cn[i]]]
  }
  names(df) <- cn
  if ("study_group" %in% names(df)) {
    sg <- as.character(df$study_group)
    sg <- gsub("Гіпертрофія", "Hypertrophy", sg)
    sg <- gsub("Без гіпертрофії", "No Hypertrophy", sg)
    df$study_group <- factor(sg, levels = c("Hypertrophy", "No Hypertrophy"))
  }
  df
}

df_raw_en_export <- rename_en(raw_orig)
write_xlsx(df_raw_en_export, file.path(proc_dir, "dataset_ideal_standardized_en.xlsx"))

df_raw <- df_raw_en_export

bin_cat_vars <- intersect(
  c("male_sex", "arterial_hypertension", "chronic_kidney_disease",
    "mi_cardiosclerosis", "type2_diabetes", "obesity",
    "microvascular_neovascularization", "myocardial_vascular_necrosis",
    "perivascular_inflammation"),
  names(df_raw)
)
ord_cat_vars <- intersect(
  c("vascular_calcification", "glypican1_pattern", "overall_remodeling_stage"),
  names(df_raw)
)

df_raw <- df_raw %>%
  mutate(
    across(all_of(bin_cat_vars), ~ factor(as.integer(as.character(.x)), levels = c(0, 1))),
    lv_hypertrophy = factor(ifelse(study_group == "Hypertrophy", 1L, 0L), levels = c(0L, 1L))
  )

# Formatting helpers
fmt_med_iqr <- function(x) {
  x <- na.omit(as.numeric(x))
  if (length(x) == 0) return("NA")
  sprintf("%.2f [%.2f; %.2f]", median(x), quantile(x, 0.25), quantile(x, 0.75))
}
fmt_p3 <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
fmt_p4 <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.0001, "<0.0001", sprintf("%.4f", p)))
fmt_prop_ci <- function(k, n) {
  if (is.na(k) || is.na(n) || n == 0) return("NA")
  bt <- binom.test(as.integer(k), as.integer(n), conf.level = 0.95)
  sprintf("%d (%.1f%% [%.1f%%; %.1f%%])", as.integer(k), 100 * k / n,
          100 * bt$conf.int[1], 100 * bt$conf.int[2])
}
fmt_ci_bounds <- function(k, n) {
  if (is.na(k) || is.na(n) || n == 0) return("NA")
  bt <- binom.test(as.integer(k), as.integer(n), conf.level = 0.95)
  sprintf("[%.1f%%; %.1f%%]", 100 * bt$conf.int[1], 100 * bt$conf.int[2])
}

# ==============================================================================
# 2. DATA COMPLETENESS AUDIT (TABLE S1) & RANGE SUMMARY (COMPENDIUM SHEET 01)
# ==============================================================================
orig_en_cols <- setdiff(names(df_raw_en_export), "patient_id")
miss_counts  <- sapply(df_raw_en_export[orig_en_cols], function(x) sum(is.na(x)))
miss_pct     <- round(100 * miss_counts / n_total, 1)

table_s1_missingness <- data.frame(
  Variable_Code          = orig_en_cols,
  Variable_Label         = unname(get_pub_label(orig_en_cols)),
  Total_N                = n_total,
  Observed_N             = as.integer(n_total - miss_counts),
  Missing_N              = as.integer(miss_counts),
  Missing_Pct            = miss_pct,
  Missing_95_CI          = sapply(miss_counts, fmt_ci_bounds, n = n_total),
  Status_30Pct_Threshold = ifelse(miss_pct <= 30.0, "Retained (<=30%)", "Excluded (>30%)"),
  stringsAsFactors       = FALSE,
  row.names              = NULL
)

cont_14 <- c(
  "age_years", "lv_wall_thickness_cm",
  "glypican1_endothelium", "glypican1_vascular_wall",
  "ve_cadherin_artery", "ve_cadherin_arteriole",
  "wbc_10e9_l", "rbc_10e12_l", "hemoglobin_g_l", "platelets_10e9_l",
  "serum_creatinine_umol_l", "blood_urea_mmol_l",
  "total_bilirubin_umol_l", "ast_u_l"
)

data_range_summary <- bind_rows(lapply(cont_14, function(v) {
  x <- na.omit(as.numeric(df_raw[[v]]))
  q <- quantile(x, c(0.25, 0.50, 0.75))
  iqr_val <- q[3] - q[1]
  n_ext <- sum(x > (q[3] + 3 * iqr_val) | x < (q[1] - 3 * iqr_val))
  data.frame(
    Variable       = v,
    Label          = unname(get_pub_label(v)),
    Observed_N     = length(x),
    Missing_N      = n_total - length(x),
    Missing_Pct    = sprintf("%.1f%%", 100 * (n_total - length(x)) / n_total),
    Min            = round(min(x), 3),
    Q1             = round(q[1], 3),
    Median         = round(q[2], 3),
    Q3             = round(q[3], 3),
    Max            = round(max(x), 3),
    Mean           = round(mean(x), 3),
    SD             = round(sd(x), 3),
    Extreme_3IQR_N = n_ext,
    stringsAsFactors = FALSE
  )
}))

# Safety check for implausible physiological outliers
if (max(df_raw$blood_urea_mmol_l, na.rm = TRUE) > 100) {
  stop("Detected implausible blood urea (>100 mmol/L). Please verify 'data/raw/dataset_ideal.xlsx'.")
}

# ==============================================================================
# 3. UNIFIED MICE PMM MULTIPLE IMPUTATION (m = 30 PRIMARY; m = 50 SENSITIVITY)
# ==============================================================================
miss_pct_all  <- round(100 * sapply(df_raw, function(x) sum(is.na(x))) / n_total, 1)
retained_cols <- setdiff(
  names(miss_pct_all[miss_pct_all <= 30.0]),
  c("patient_id", "study_group", "lv_hypertrophy", "primary_diagnosis")
)

df_for_mice <- df_raw %>%
  dplyr::select(all_of(retained_cols)) %>%
  mutate(
    across(all_of(intersect(ord_cat_vars, retained_cols)), ~ as.numeric(as.character(.x)))
  )

set.seed(123)
imp_m30 <- mice(df_for_mice, m = 30, maxit = 20, method = "pmm", printFlag = FALSE)

set.seed(123)
imp_m50 <- mice(df_for_mice, m = 50, maxit = 20, method = "pmm", printFlag = FALSE)

get_comp <- function(mids_obj, k) {
  d <- complete(mids_obj, k)
  d$study_group    <- df_raw$study_group
  d$lv_hypertrophy <- df_raw$lv_hypertrophy
  d$patient_id     <- if ("patient_id" %in% names(df_raw)) df_raw$patient_id else seq_len(nrow(d))
  d
}

lab_vars_8 <- c(
  "rbc_10e12_l", "hemoglobin_g_l", "wbc_10e9_l", "platelets_10e9_l",
  "serum_creatinine_umol_l", "blood_urea_mmol_l", "total_bilirubin_umol_l", "ast_u_l"
)
lab_labels_8 <- c(
  "rbc_10e12_l"             = "RBC Count (×10¹²/L)",
  "hemoglobin_g_l"          = "Hemoglobin (g/L)",
  "wbc_10e9_l"              = "WBC Count (×10⁹/L)",
  "platelets_10e9_l"        = "Platelet Count (×10⁹/L)",
  "serum_creatinine_umol_l" = "Serum Creatinine (µmol/L)",
  "blood_urea_mmol_l"       = "Blood Urea (mmol/L)",
  "total_bilirubin_umol_l"  = "Total Bilirubin (µmol/L)",
  "ast_u_l"                 = "AST (U/L)"
)

mice_quality_df <- bind_rows(lapply(lab_vars_8, function(v) {
  obs_v    <- na.omit(df_for_mice[[v]])
  imp_mat  <- as.matrix(imp_m30$imp[[v]])
  ks_per_m <- apply(imp_mat, 2, function(col_k) suppressWarnings(ks.test(obs_v, col_k)$p.value))
  data.frame(
    Variable            = lab_labels_8[[v]],
    Variable_Code       = v,
    Observed_N          = length(obs_v),
    Missing_N           = sum(is.na(df_for_mice[[v]])),
    Missing_Pct         = sprintf("%.1f%%", 100 * mean(is.na(df_for_mice[[v]]))),
    Observed_Med_IQR    = fmt_med_iqr(obs_v),
    Imputed_m30_Med_IQR = fmt_med_iqr(as.numeric(imp_mat)),
    KS_Median_P_acrossM = sprintf("%.3f", median(ks_per_m)),
    KS_Pooled_P         = sprintf("%.3f", suppressWarnings(ks.test(obs_v, as.numeric(imp_mat))$p.value)),
    stringsAsFactors    = FALSE
  )
}))

pred_mat <- imp_m30$predictorMatrix
pred_mat_df <- cbind(Target_Variable = rownames(pred_mat), as.data.frame(pred_mat))
rownames(pred_mat_df) <- NULL

# ==============================================================================
# 4. UNIMPUTED OBSERVED BASELINE COMPARISONS (TABLE 1, TABLE 3 & TABLE S2)
# ==============================================================================
# 4A. Retained 14 continuous variables (Table 1 & Table 3)
table1_obs_cont <- bind_rows(lapply(cont_14, function(v) {
  g1 <- na.omit(df_raw[[v]][df_raw$study_group == "Hypertrophy"])
  g2 <- na.omit(df_raw[[v]][df_raw$study_group == "No Hypertrophy"])
  wt <- suppressWarnings(wilcox.test(g1, g2, conf.int = TRUE, exact = FALSE))
  hl_est <- ifelse(abs(wt$estimate) < 1e-9, 0, wt$estimate)
  data.frame(
    Variable               = v,
    Parameter              = unname(get_pub_label(v)),
    Missing_N_Pct          = sprintf("%d (%.1f%%)", sum(is.na(df_raw[[v]])), 100 * mean(is.na(df_raw[[v]]))),
    Obs_N_Hyp              = length(g1),
    Obs_N_NoHyp            = length(g2),
    LV_Hypertrophy_MedIQR  = fmt_med_iqr(g1),
    Non_Hypertrophy_MedIQR = fmt_med_iqr(g2),
    HL_Diff_95CI           = sprintf("%.3f [%.3f; %.3f]", hl_est, wt$conf.int[1], wt$conf.int[2]),
    Mann_Whitney_P         = fmt_p3(wt$p.value),
    stringsAsFactors       = FALSE
  )
}))

# 4B. Binary categorical variables (2x2 exact Fisher's test)
table1_obs_cat <- bind_rows(lapply(bin_cat_vars, function(v) {
  sub_df <- df_raw %>% filter(!is.na(.data[[v]]))
  tbl <- table(sub_df[[v]], sub_df$study_group)
  ft  <- fisher.test(tbl)
  n1 <- sum(tbl[, "Hypertrophy"]); n2 <- sum(tbl[, "No Hypertrophy"])
  k1 <- if ("1" %in% rownames(tbl)) tbl["1", "Hypertrophy"] else 0L
  k2 <- if ("1" %in% rownames(tbl)) tbl["1", "No Hypertrophy"] else 0L
  data.frame(
    Variable             = v,
    Parameter            = unname(get_pub_label(v)),
    Missing_N_Pct        = sprintf("%d (%.1f%%)", sum(is.na(df_raw[[v]])), 100 * mean(is.na(df_raw[[v]]))),
    LV_Hypertrophy_nPct  = fmt_prop_ci(k1, n1),
    Non_Hypertrophy_nPct = fmt_prop_ci(k2, n2),
    Fisher_Exact_P       = fmt_p3(ft$p.value),
    Test_Type            = "2x2 Exact Fisher",
    stringsAsFactors     = FALSE
  )
}))

# 4C. Multi-tier ordinal histomorphological variables (both 2x2 and full-tier)
set.seed(123)
calc_num <- as.numeric(as.character(df_raw$vascular_calcification))
gpc_pat  <- as.numeric(as.character(df_raw$glypican1_pattern))
rem_stg  <- as.numeric(as.character(df_raw$overall_remodeling_stage))

table3_ordinal_tests <- bind_rows(
  data.frame(
    Variable_Code   = "vascular_calcification",
    Feature         = "Vascular wall calcification — Any (Grades 1–2 vs. 0)",
    LV_Hypertrophy  = fmt_prop_ci(sum(calc_num[df_raw$study_group == "Hypertrophy"] >= 1), 30),
    Non_Hypertrophy = fmt_prop_ci(sum(calc_num[df_raw$study_group == "No Hypertrophy"] >= 1), 20),
    P_2x2_Exact     = fmt_p3(fisher.test(table(calc_num >= 1, df_raw$study_group))$p.value),
    P_Full_Table    = fmt_p3(fisher.test(table(calc_num, df_raw$study_group))$p.value),
    Note            = "Full table is 3x2 (Grades 0, 1, 2)",
    stringsAsFactors = FALSE
  ),
  data.frame(
    Variable_Code   = "glypican1_pattern",
    Feature         = "Medial GPC-1 radial pattern — Pattern 1 (diffuse) vs. Patterns 2–4",
    LV_Hypertrophy  = fmt_prop_ci(sum(gpc_pat[df_raw$study_group == "Hypertrophy"] == 1), 30),
    Non_Hypertrophy = fmt_prop_ci(sum(gpc_pat[df_raw$study_group == "No Hypertrophy"] == 1), 20),
    P_2x2_Exact     = fmt_p3(fisher.test(table(gpc_pat == 1, df_raw$study_group))$p.value),
    P_Full_Table    = fmt_p3(fisher.test(table(gpc_pat, df_raw$study_group))$p.value),
    Note            = "Full table is 4x2 (Patterns 1, 2, 3, 4)",
    stringsAsFactors = FALSE
  ),
  data.frame(
    Variable_Code   = "overall_remodeling_stage",
    Feature         = "Coronary atherosclerosis — Stage 1 vs. all other stages",
    LV_Hypertrophy  = fmt_prop_ci(sum(rem_stg[df_raw$study_group == "Hypertrophy"] == 1), 30),
    Non_Hypertrophy = fmt_prop_ci(sum(rem_stg[df_raw$study_group == "No Hypertrophy"] == 1), 20),
    P_2x2_Exact     = fmt_p3(fisher.test(table(rem_stg == 1, df_raw$study_group))$p.value),
    P_Full_Table    = fmt_p3(fisher.test(table(rem_stg, df_raw$study_group), simulate.p.value = TRUE, B = 10000)$p.value),
    Note            = "Full table is 7x2 (Stages 0–6; Monte Carlo B = 10,000)",
    stringsAsFactors = FALSE
  )
)

# 4D. Complete Table S2 (All observed continuous + categorical + ordinal variables)
all_cont_vars <- setdiff(orig_en_cols, c(bin_cat_vars, ord_cat_vars, "study_group", "primary_diagnosis"))

s2_cont <- bind_rows(lapply(all_cont_vars, function(v) {
  g1 <- na.omit(as.numeric(df_raw[[v]][df_raw$study_group == "Hypertrophy"]))
  g2 <- na.omit(as.numeric(df_raw[[v]][df_raw$study_group == "No Hypertrophy"]))
  pval <- if (length(g1) > 0 && length(g2) > 0) suppressWarnings(wilcox.test(g1, g2, exact = FALSE)$p.value) else NA_real_
  n_miss <- sum(is.na(df_raw[[v]]))
  data.frame(
    Variable_Code          = v,
    Parameter              = unname(get_pub_label(v)),
    Observed_N_Groups      = sprintf("%d vs. %d", length(g1), length(g2)),
    LV_Hypertrophy         = fmt_med_iqr(g1),
    Non_Hypertrophy        = fmt_med_iqr(g2),
    P_value                = fmt_p3(pval),
    Statistical_Test       = "Mann-Whitney U test (continuity-corrected)",
    Missing_n_Pct_95CI     = fmt_prop_ci(n_miss, n_total),
    Modeling_Status        = ifelse((100 * n_miss / n_total) <= 30.0, "Retained (<=30%)", "Excluded (>30%)"),
    stringsAsFactors       = FALSE
  )
}))

s2_cat <- table1_obs_cat %>%
  mutate(
    Observed_N_Groups  = sapply(Variable, function(v) {
      sprintf("%d vs. %d",
              sum(!is.na(df_raw[[v]][df_raw$study_group == "Hypertrophy"])),
              sum(!is.na(df_raw[[v]][df_raw$study_group == "No Hypertrophy"])))
    }),
    Missing_n_Pct_95CI = sapply(Variable, function(v) fmt_prop_ci(sum(is.na(df_raw[[v]])), n_total)),
    Modeling_Status    = "Retained (<=30%)"
  ) %>%
  transmute(
    Variable_Code      = Variable,
    Parameter          = Parameter,
    Observed_N_Groups  = Observed_N_Groups,
    LV_Hypertrophy     = LV_Hypertrophy_nPct,
    Non_Hypertrophy    = Non_Hypertrophy_nPct,
    P_value            = Fisher_Exact_P,
    Statistical_Test   = "Fisher's exact test (2x2 exact)",
    Missing_n_Pct_95CI = Missing_n_Pct_95CI,
    Modeling_Status    = Modeling_Status
  )

s2_ord <- table3_ordinal_tests %>%
  transmute(
    Variable_Code      = Variable_Code,
    Parameter          = Feature,
    Observed_N_Groups  = "30 vs. 20",
    LV_Hypertrophy     = LV_Hypertrophy,
    Non_Hypertrophy    = Non_Hypertrophy,
    P_value            = sprintf("%s (full: %s)", P_2x2_Exact, P_Full_Table),
    Statistical_Test   = paste0("Fisher's exact test (2x2 & ", Note, ")"),
    Missing_n_Pct_95CI = fmt_prop_ci(0, n_total),
    Modeling_Status    = "Retained (<=30%)"
  )

table_s2_baseline <- bind_rows(s2_cont, s2_cat, s2_ord)

# ==============================================================================
# 5. MULTIVARIABLE REGRESSION ENGINE (PRIMARY RUBIN-POOLED m = 30 & SENSITIVITY)
# ==============================================================================
endpoints <- list(
  "Endothelial GPC-1"      = "glypican1_endothelium",
  "Vascular Wall GPC-1"    = "glypican1_vascular_wall",
  "Arterial VE-Cadherin"   = "ve_cadherin_artery",
  "Arteriolar VE-Cadherin" = "ve_cadherin_arteriole"
)

predictor_labels <- c(
  "(Intercept)"             = "Intercept",
  "blood_urea_mmol_l"       = "Blood urea, mmol/L",
  "serum_creatinine_umol_l" = "Serum creatinine, µmol/L",
  "rbc_10e12_l"             = "Red blood cell count, ×10¹²/L",
  "hemoglobin_g_l"          = "Hemoglobin, g/L",
  "age_years"               = "Age, years",
  "male_sex1"               = "Male sex",
  "lv_hypertrophy1"         = "LV hypertrophy (≥1.5 vs. ≤1.2 cm)",
  "lv_wall_thickness_cm"    = "LV wall thickness, cm"
)

clean_pred_name <- function(x) {
  sapply(as.character(x), function(k) ifelse(k %in% names(predictor_labels), predictor_labels[[k]], k))
}

fit_pooled_ols <- function(mids_obj, ep_label, y_var, rhs, model_label, transform_sqrt = FALSE) {
  lhs      <- if (transform_sqrt) paste0("sqrt(", y_var, ")") else y_var
  fml_full <- as.formula(paste(lhs, "~", rhs))
  fml_null <- as.formula(paste(lhs, "~ 1"))

  fits_full <- lapply(seq_len(mids_obj$m), function(k) lm(fml_full, data = get_comp(mids_obj, k)))
  fits_null <- lapply(seq_len(mids_obj$m), function(k) lm(fml_null, data = get_comp(mids_obj, k)))

  pooled <- mice::pool(fits_full)
  s_pool <- summary(pooled, conf.int = TRUE)
  ci_lo  <- intersect(c("2.5 %", "conf.low"), names(s_pool))[1]
  ci_hi  <- intersect(c("97.5 %", "conf.high"), names(s_pool))[1]

  r2_est     <- mice::pool.r.squared(as.mira(fits_full))[1, "est"]
  adj_r2_est <- mice::pool.r.squared(as.mira(fits_full), adjusted = TRUE)[1, "est"]
  d1_p <- tryCatch({
    as.numeric(mice::D1(as.mira(fits_full), as.mira(fits_null))$result[1, "P(>F)"])
  }, error = function(e) NA_real_)

  data.frame(
    Endpoint     = ep_label,
    Model        = model_label,
    Term_Raw     = as.character(s_pool$term),
    Predictor    = clean_pred_name(s_pool$term),
    Beta_Num     = s_pool$estimate,
    SE_Num       = s_pool$std.error,
    CI_Low_Num   = s_pool[[ci_lo]],
    CI_High_Num  = s_pool[[ci_hi]],
    P_Num        = s_pool$p.value,
    Beta         = sprintf("%.4f", s_pool$estimate),
    SE           = sprintf("%.4f", s_pool$std.error),
    CI_95        = sprintf("[%.4f; %.4f]", s_pool[[ci_lo]], s_pool[[ci_hi]]),
    t_stat       = sprintf("%.3f", s_pool$statistic),
    df           = sprintf("%.1f", s_pool$df),
    P_value      = fmt_p4(s_pool$p.value),
    FMI          = sprintf("%.3f", pooled$pooled$fmi),
    Pooled_R2    = sprintf("%.3f", r2_est),
    Pooled_AdjR2 = sprintf("%.3f", adj_r2_est),
    Omnibus_D1_P = fmt_p4(d1_p),
    stringsAsFactors = FALSE
  )
}

fit_cc_ols <- function(df_in, ep_label, y_var, rhs, model_label) {
  fml         <- as.formula(paste(y_var, "~", rhs))
  vars_needed <- all.vars(fml)
  df_cc       <- df_in %>% dplyr::select(all_of(vars_needed)) %>% na.omit()
  fit         <- lm(fml, data = df_cc)
  s           <- summary(fit)
  ci          <- confint(fit)
  f_stat      <- s$fstatistic
  f_p         <- pf(f_stat[1], f_stat[2], f_stat[3], lower.tail = FALSE)
  data.frame(
    Endpoint     = ep_label,
    Model        = sprintf("%s (n=%d)", model_label, nrow(df_cc)),
    Term_Raw     = rownames(s$coefficients),
    Predictor    = clean_pred_name(rownames(s$coefficients)),
    Beta_Num     = s$coefficients[, "Estimate"],
    SE_Num       = s$coefficients[, "Std. Error"],
    CI_Low_Num   = ci[, 1],
    CI_High_Num  = ci[, 2],
    P_Num        = s$coefficients[, "Pr(>|t|)"],
    Beta         = sprintf("%.4f", s$coefficients[, "Estimate"]),
    SE           = sprintf("%.4f", s$coefficients[, "Std. Error"]),
    CI_95        = sprintf("[%.4f; %.4f]", ci[, 1], ci[, 2]),
    t_stat       = sprintf("%.3f", s$coefficients[, "t value"]),
    df           = sprintf("%.1f", s$df[2]),
    P_value      = fmt_p4(s$coefficients[, "Pr(>|t|)"]),
    FMI          = "NA",
    Pooled_R2    = sprintf("%.3f", s$r.squared),
    Pooled_AdjR2 = sprintf("%.3f", s$adj.r.squared),
    Omnibus_D1_P = fmt_p4(f_p),
    stringsAsFactors = FALSE
  )
}

fit_pooled_rlm <- function(mids_obj, ep_label, y_var, rhs, model_label) {
  fml    <- as.formula(paste(y_var, "~", rhs))
  m_val  <- mids_obj$m
  fits   <- lapply(seq_len(m_val), function(k) MASS::rlm(fml, data = get_comp(mids_obj, k), maxit = 100))
  terms  <- names(coef(fits[[1]]))
  df_com <- nrow(get_comp(mids_obj, 1)) - length(terms)

  Q_mat  <- sapply(fits, coef)
  U_mat  <- sapply(fits, function(f) diag(vcov(f)))
  Q_bar  <- rowMeans(Q_mat)
  U_bar  <- rowMeans(U_mat)
  B_var  <- apply(Q_mat, 1, stats::var)
  T_var  <- U_bar + (1 + 1 / m_val) * B_var
  SE     <- sqrt(T_var)
  t_val  <- Q_bar / SE

  lam    <- ((1 + 1 / m_val) * B_var) / T_var
  df_old <- ifelse(lam < 1e-8, 1e6, (m_val - 1) / (lam^2))
  df_obs <- ((df_com + 1) / (df_com + 3)) * df_com * (1 - lam)
  df_br  <- (df_old * df_obs) / (df_old + df_obs)
  t_crit <- qt(0.975, df = df_br)
  p_val  <- 2 * pt(abs(t_val), df = df_br, lower.tail = FALSE)

  data.frame(
    Endpoint  = ep_label,
    Model     = model_label,
    Predictor = clean_pred_name(terms),
    Beta      = sprintf("%.4f", Q_bar),
    SE        = sprintf("%.4f", SE),
    CI_95     = sprintf("[%.4f; %.4f]", Q_bar - t_crit * SE, Q_bar + t_crit * SE),
    t_stat    = sprintf("%.3f", t_val),
    df        = sprintf("%.1f", df_br),
    P_value   = fmt_p4(p_val),
    stringsAsFactors = FALSE
  )
}

diagnose_pooled_ols <- function(mids_obj, ep_label, y_var, rhs, model_label) {
  fml   <- as.formula(paste(y_var, "~", rhs))
  m_val <- mids_obj$m
  sw_w <- sw_p <- bp_s <- bp_p <- max_cook <- max_hat <- numeric(m_val)
  vif_list <- vector("list", m_val)

  for (k in seq_len(m_val)) {
    fit_k <- lm(fml, data = get_comp(mids_obj, k))
    sw_k  <- shapiro.test(residuals(fit_k))
    bp_k  <- lmtest::bptest(fit_k)
    sw_w[k] <- sw_k$statistic; sw_p[k] <- sw_k$p.value
    bp_s[k] <- bp_k$statistic; bp_p[k] <- bp_k$p.value
    max_cook[k] <- max(cooks.distance(fit_k))
    max_hat[k]  <- max(hatvalues(fit_k))

    X <- model.matrix(fit_k)[, -1, drop = FALSE]
    vif_list[[k]] <- sapply(seq_len(ncol(X)), function(j) {
      1 / (1 - summary(lm(X[, j] ~ X[, -j]))$r.squared)
    })
    names(vif_list[[k]]) <- colnames(X)
  }
  vif_mat <- do.call(rbind, vif_list)
  vif_med <- apply(vif_mat, 2, median)
  vif_str <- paste(sprintf("%s=%.2f", names(vif_med), vif_med), collapse = "; ")

  data.frame(
    Endpoint          = ep_label,
    Model             = model_label,
    SW_W_Median       = sprintf("%.3f", median(sw_w)),
    SW_P_Med_Range    = sprintf("%.3f [%.3f–%.3f]", median(sw_p), min(sw_p), max(sw_p)),
    BP_P_Med_Range    = sprintf("%.3f [%.3f–%.3f]", median(bp_p), min(bp_p), max(bp_p)),
    Max_VIF_Median    = sprintf("%.2f", max(vif_med)),
    Per_Covariate_VIF = vif_str,
    Max_CooksD_MedMax = sprintf("%.3f (max %.3f)", median(max_cook), max(max_cook)),
    Max_Hat_MedMax    = sprintf("%.3f (max %.3f)", median(max_hat),  max(max_hat)),
    stringsAsFactors  = FALSE
  )
}

fit_pooled_polr <- function(mids_obj, rhs, label_str) {
  m_val <- mids_obj$m
  fml   <- as.formula(paste("ve_ord ~", rhs))
  fits  <- lapply(seq_len(m_val), function(k) {
    dk <- get_comp(mids_obj, k)
    dk$ve_ord <- as.ordered(dk$ve_cadherin_arteriole)
    MASS::polr(fml, data = dk, Hess = TRUE)
  })
  terms  <- names(coef(fits[[1]]))
  df_com <- nrow(get_comp(mids_obj, 1)) - length(terms) - 4
  Q_mat  <- sapply(fits, coef)
  U_mat  <- sapply(fits, function(f) diag(vcov(f))[terms])
  Q_bar  <- rowMeans(Q_mat); U_bar <- rowMeans(U_mat)
  B_var  <- apply(Q_mat, 1, stats::var)
  T_var  <- U_bar + (1 + 1 / m_val) * B_var
  SE     <- sqrt(T_var); t_val <- Q_bar / SE
  lam    <- ((1 + 1 / m_val) * B_var) / T_var
  df_old <- ifelse(lam < 1e-8, 1e6, (m_val - 1) / (lam^2))
  df_obs <- ((df_com + 1) / (df_com + 3)) * df_com * (1 - lam)
  df_br  <- (df_old * df_obs) / (df_old + df_obs)
  t_crit <- qt(0.975, df = df_br)
  p_val  <- 2 * pt(abs(t_val), df = df_br, lower.tail = FALSE)
  data.frame(
    Model     = label_str,
    Predictor = clean_pred_name(terms),
    LogOdds_B = sprintf("%.4f", Q_bar),
    SE        = sprintf("%.4f", SE),
    OR        = sprintf("%.3f", exp(Q_bar)),
    OR_95_CI  = sprintf("[%.3f; %.3f]", exp(Q_bar - t_crit * SE), exp(Q_bar + t_crit * SE)),
    t_stat    = sprintf("%.3f", t_val),
    df        = sprintf("%.1f", df_br),
    P_value   = fmt_p4(p_val),
    stringsAsFactors = FALSE
  )
}

# Formulas
rhs_primary   <- "blood_urea_mmol_l + serum_creatinine_umol_l + rbc_10e12_l + age_years + male_sex"
rhs_plus_lvh  <- "blood_urea_mmol_l + serum_creatinine_umol_l + rbc_10e12_l + age_years + male_sex + lv_hypertrophy"
rhs_plus_lvwt <- "blood_urea_mmol_l + serum_creatinine_umol_l + rbc_10e12_l + age_years + male_sex + lv_wall_thickness_cm"
rhs_hgb_only  <- "blood_urea_mmol_l + serum_creatinine_umol_l + hemoglobin_g_l + age_years + male_sex"
rhs_hgb_lvh   <- "blood_urea_mmol_l + serum_creatinine_umol_l + hemoglobin_g_l + age_years + male_sex + lv_hypertrophy"
rhs_no_urea   <- "serum_creatinine_umol_l + rbc_10e12_l + age_years + male_sex + lv_hypertrophy"

# Fit Primary & Sensitivity Models
primary_ols_m30 <- bind_rows(lapply(names(endpoints), function(ep) {
  fit_pooled_ols(imp_m30, ep, endpoints[[ep]], rhs_primary, "Primary Pooled OLS (m=30, maxit=20)")
}))

primary_ols_sens <- bind_rows(lapply(names(endpoints), function(ep) {
  y <- endpoints[[ep]]
  bind_rows(
    fit_pooled_ols(imp_m30, ep, y, rhs_primary, "1. Primary Pooled OLS (m=30, maxit=20)"),
    fit_pooled_ols(imp_m50, ep, y, rhs_primary, "2. Sensitivity Pooled OLS (m=50, maxit=20)"),
    fit_cc_ols(df_raw,      ep, y, rhs_primary, "3. Complete-Case Unimputed OLS"),
    fit_pooled_ols(imp_m30, ep, y, rhs_primary, "4. Pooled Sqrt-Transformed OLS (m=30)", transform_sqrt = TRUE)
  )
}))

pooled_rlm_table <- bind_rows(lapply(names(endpoints), function(ep) {
  fit_pooled_rlm(imp_m30, ep, endpoints[[ep]], rhs_primary, "Pooled Huber Robust RLM (m=30)")
}))

lvh_models_table <- bind_rows(lapply(names(endpoints), function(ep) {
  y <- endpoints[[ep]]
  bind_rows(
    fit_pooled_ols(imp_m30, ep, y, rhs_plus_lvh,  "Model B: Primary + LV Hypertrophy (m=30)"),
    fit_cc_ols(df_raw,      ep, y, rhs_plus_lvh,  "Model B-CC: Primary + LV Hypertrophy"),
    fit_pooled_ols(imp_m30, ep, y, rhs_plus_lvwt, "Model C: Primary + LV Wall Thickness cm (m=30)"),
    fit_cc_ols(df_raw,      ep, y, rhs_plus_lvwt, "Model C-CC: Primary + LV Wall Thickness cm"),
    fit_pooled_ols(imp_m30, ep, y, rhs_no_urea,   "Model D: Parsimonious (No Urea) + LVH (m=30)")
  )
}))

hgb_models_table <- bind_rows(lapply(names(endpoints), function(ep) {
  y <- endpoints[[ep]]
  bind_rows(
    fit_pooled_ols(imp_m30, ep, y, rhs_hgb_only, "Model E: Hemoglobin Substitution (m=30)"),
    fit_cc_ols(df_raw,      ep, y, rhs_hgb_only, "Model E-CC: Hemoglobin Substitution"),
    fit_pooled_ols(imp_m30, ep, y, rhs_hgb_lvh,  "Model F: Hemoglobin + LV Hypertrophy (m=30)")
  )
}))

# RBC-Hemoglobin collinearity verification
cc_rbc_hgb <- df_raw %>% dplyr::select(rbc_10e12_l, hemoglobin_g_l) %>% na.omit()
obs_rho_rh <- cor.test(cc_rbc_hgb$rbc_10e12_l, cc_rbc_hgb$hemoglobin_g_l, method = "spearman", exact = FALSE)
obs_r_rh   <- cor.test(cc_rbc_hgb$rbc_10e12_l, cc_rbc_hgb$hemoglobin_g_l, method = "pearson")

vif_both_rh <- sapply(seq_len(imp_m30$m), function(k) {
  m_both <- lm(glypican1_endothelium ~ blood_urea_mmol_l + serum_creatinine_umol_l +
                 rbc_10e12_l + hemoglobin_g_l + age_years + male_sex, data = get_comp(imp_m30, k))
  X <- model.matrix(m_both)[, -1]
  c(
    VIF_RBC = 1 / (1 - summary(lm(X[, "rbc_10e12_l"]    ~ X[, setdiff(colnames(X), "rbc_10e12_l")]))$r.squared),
    VIF_HGB = 1 / (1 - summary(lm(X[, "hemoglobin_g_l"] ~ X[, setdiff(colnames(X), "hemoglobin_g_l")]))$r.squared)
  )
})

collinearity_audit <- data.frame(
  Metric = c(
    "Observed Spearman rho (RBC vs. Hemoglobin)",
    "Observed Pearson r (RBC vs. Hemoglobin)",
    "Median VIF for RBC if both RBC & HGB entered jointly (m=30)",
    "Median VIF for HGB if both RBC & HGB entered jointly (m=30)"
  ),
  Value = c(
    sprintf("%.4f (n=%d, p=%s)", obs_rho_rh$estimate, nrow(cc_rbc_hgb), fmt_p4(obs_rho_rh$p.value)),
    sprintf("%.4f (n=%d, p=%s)", obs_r_rh$estimate,   nrow(cc_rbc_hgb), fmt_p4(obs_r_rh$p.value)),
    sprintf("%.2f", median(vif_both_rh["VIF_RBC", ])),
    sprintf("%.2f", median(vif_both_rh["VIF_HGB", ]))
  ),
  stringsAsFactors = FALSE
)

diagnostics_all <- bind_rows(lapply(names(endpoints), function(ep) {
  y <- endpoints[[ep]]
  bind_rows(
    diagnose_pooled_ols(imp_m30, ep, y, rhs_primary,  "Primary OLS (5 covariates)"),
    diagnose_pooled_ols(imp_m30, ep, y, rhs_plus_lvh, "Model B (+ LV Hypertrophy)"),
    diagnose_pooled_ols(imp_m30, ep, y, rhs_hgb_only, "Model E (Hemoglobin substitution)")
  )
}))

ordinal_polr_table <- bind_rows(
  fit_pooled_polr(imp_m30, rhs_primary,  "Pooled Ordinal Logit — Primary (m=30)"),
  fit_pooled_polr(imp_m30, rhs_plus_lvh, "Pooled Ordinal Logit — + LV Hypertrophy (m=30)")
)

# Build clean Table S3 (Primary Rubin-pooled OLS + Diagnostics summary)
diag_primary <- diagnostics_all %>%
  filter(Model == "Primary OLS (5 covariates)") %>%
  mutate(
    Diagnostics_Summary = sprintf(
      "SW W=%s (med p=%s); BP med p=%s; Max VIF=%s; Max Cook's D=%s; Max Hat=%s",
      SW_W_Median, SW_P_Med_Range, BP_P_Med_Range, Max_VIF_Median, Max_CooksD_MedMax, Max_Hat_MedMax
    )
  ) %>%
  dplyr::select(Endpoint, Diagnostics_Summary)

table_s3_linear_models <- primary_ols_m30 %>%
  left_join(diag_primary, by = "Endpoint") %>%
  dplyr::select(
    Dependent_Marker = Endpoint, Predictor, Beta, SE, CI_95, t_stat, df,
    P_value, FMI, Pooled_R2, Pooled_AdjR2, Omnibus_D1_P, Diagnostics_Summary
  )

# ==============================================================================
# 6. SPEARMAN CORRELATIONS: 14 CONTINUOUS VARIABLES (91 PAIRS, POOLED & OBSERVED)
# ==============================================================================
res_obs_cor <- Hmisc::rcorr(as.matrix(df_raw[, cont_14]), type = "spearman")
ut <- upper.tri(res_obs_cor$r)

cor_obs <- data.frame(
  Var1    = rownames(res_obs_cor$r)[row(res_obs_cor$r)[ut]],
  Var2    = colnames(res_obs_cor$r)[col(res_obs_cor$r)[ut]],
  Obs_N   = res_obs_cor$n[ut],
  Obs_Rho = res_obs_cor$r[ut],
  Obs_P   = res_obs_cor$P[ut],
  stringsAsFactors = FALSE
) %>% mutate(Obs_FDR_q = p.adjust(Obs_P, method = "BH"))

m_c   <- imp_m30$m
z_mat <- matrix(NA_real_, nrow = nrow(cor_obs), ncol = m_c)
for (k in seq_len(m_c)) {
  rk <- cor(get_comp(imp_m30, k)[, cont_14], method = "spearman")
  z_mat[, k] <- atanh(pmax(pmin(rk[ut], 0.999999), -0.999999))
}
z_bar  <- rowMeans(z_mat)
B_var  <- apply(z_mat, 1, stats::var)
U_bar  <- 1.06 / (n_total - 3)
T_var  <- U_bar + (1 + 1 / m_c) * B_var
SE_z   <- sqrt(T_var)
r_rat  <- ((1 + 1 / m_c) * B_var) / U_bar
df_cor <- ifelse(r_rat < 1e-8, 1e6, (m_c - 1) * (1 + 1 / r_rat)^2)
p_pool <- 2 * pt(abs(z_bar / SE_z), df = df_cor, lower.tail = FALSE)
q_pool <- p.adjust(p_pool, method = "BH")

spearman_91_df <- cor_obs %>%
  mutate(
    Pooled30_Rho   = tanh(z_bar),
    Pooled30_P     = p_pool,
    Pooled30_FDR_q = q_pool,
    FDR_Sig_Pool30 = ifelse(q_pool < 0.05, "Yes (q<0.05)", "No"),
    FDR_Sig_Obs    = ifelse(Obs_FDR_q < 0.05, "Yes (q<0.05)", "No")
  ) %>%
  arrange(Pooled30_P)

spearman_91_export <- spearman_91_df %>%
  mutate(
    across(c(Obs_Rho, Pooled30_Rho), ~ sprintf("%.4f", .x)),
    across(c(Obs_P, Obs_FDR_q, Pooled30_P, Pooled30_FDR_q), fmt_p4)
  )

table_s4_spearman <- spearman_91_export %>%
  transmute(
    Variable_1     = unname(get_pub_label(Var1)),
    Variable_2     = unname(get_pub_label(Var2)),
    Pooled30_Rho   = Pooled30_Rho,
    Pooled30_P     = Pooled30_P,
    Pooled30_FDR_q = Pooled30_FDR_q,
    FDR_Sig_Pool30 = FDR_Sig_Pool30,
    Observed_N     = Obs_N,
    Observed_Rho   = Obs_Rho,
    Observed_P     = Obs_P,
    Observed_FDR_q = Obs_FDR_q
  )

# ==============================================================================
# 7. MEDIAL GPC-1 RADIAL SPATIAL PATTERNS (1-4) vs. QUANTITATIVE QUPATH
# ==============================================================================
df_pat <- df_raw %>%
  mutate(
    pattern_num = as.numeric(as.character(glypican1_pattern)),
    pattern_lbl = factor(paste0("Pattern ", pattern_num),
                         levels = c("Pattern 1", "Pattern 2", "Pattern 3", "Pattern 4"))
  )

pattern_summary_df <- df_pat %>%
  group_by(pattern_lbl) %>%
  summarise(
    N                = n(),
    Wall_GPC1_MedIQR = fmt_med_iqr(glypican1_vascular_wall),
    Wall_GPC1_MinMax = sprintf("%.4f – %.4f", min(glypican1_vascular_wall), max(glypican1_vascular_wall)),
    Endo_GPC1_MedIQR = fmt_med_iqr(glypican1_endothelium),
    Endo_GPC1_MinMax = sprintf("%.4f – %.4f", min(glypican1_endothelium), max(glypican1_endothelium)),
    RBC_Obs_MedIQR   = fmt_med_iqr(rbc_10e12_l),
    HGB_Obs_MedIQR   = fmt_med_iqr(hemoglobin_g_l),
    Urea_Obs_MedIQR  = fmt_med_iqr(blood_urea_mmol_l),
    .groups = "drop"
  )

kw_wall <- kruskal.test(glypican1_vascular_wall ~ pattern_lbl, data = df_pat)
sp_wall <- suppressWarnings(cor.test(df_pat$pattern_num, df_pat$glypican1_vascular_wall, method = "spearman"))
kw_endo <- kruskal.test(glypican1_endothelium ~ pattern_lbl, data = df_pat)
sp_endo <- suppressWarnings(cor.test(df_pat$pattern_num, df_pat$glypican1_endothelium, method = "spearman"))
kw_rbc  <- kruskal.test(rbc_10e12_l ~ pattern_lbl, data = df_pat)
sp_rbc  <- suppressWarnings(cor.test(df_pat$pattern_num, df_pat$rbc_10e12_l, method = "spearman"))
kw_hgb  <- kruskal.test(hemoglobin_g_l ~ pattern_lbl, data = df_pat)
sp_hgb  <- suppressWarnings(cor.test(df_pat$pattern_num, df_pat$hemoglobin_g_l, method = "spearman"))

pattern_trends_df <- data.frame(
  Parameter        = c("Vascular Wall GPC-1 (AU)", "Endothelial GPC-1 (AU)",
                       "Observed RBC Count (×10¹²/L)", "Observed Hemoglobin (g/L)"),
  Kruskal_Wallis_P = c(fmt_p4(kw_wall$p.value), fmt_p4(kw_endo$p.value),
                       fmt_p4(kw_rbc$p.value),  fmt_p4(kw_hgb$p.value)),
  Spearman_Rho     = sprintf("%.4f", c(sp_wall$estimate, sp_endo$estimate, sp_rbc$estimate, sp_hgb$estimate)),
  Spearman_P       = c(fmt_p4(sp_wall$p.value), fmt_p4(sp_endo$p.value),
                       fmt_p4(sp_rbc$p.value),  fmt_p4(sp_hgb$p.value)),
  stringsAsFactors = FALSE
)

pattern_case_level <- df_pat %>%
  mutate(Case_Index = row_number()) %>%
  dplyr::select(
    Case_Index, any_of("patient_id"), study_group, pattern_num,
    glypican1_vascular_wall, glypican1_endothelium,
    rbc_10e12_l, hemoglobin_g_l, blood_urea_mmol_l
  ) %>%
  arrange(pattern_num, desc(glypican1_vascular_wall))

# ==============================================================================
# 8. EXPORT FORMATTED SUPPLEMENTARY EXCEL WORKBOOKS
# ==============================================================================
header_style <- createStyle(
  fontSize = 10.5, fontColour = "#FFFFFF", fgFill = "#1F4E78",
  halign = "center", valign = "center", textDecoration = "bold",
  border = "TopBottomLeftRight", borderColour = "#D9D9D9"
)
title_style    <- createStyle(fontSize = 12.5, textDecoration = "bold", fontColour = "#1F4E78")
subtitle_style <- createStyle(fontSize = 9.5,  textDecoration = "italic", fontColour = "#595959")
body_style     <- createStyle(
  fontSize = 9.5, valign = "center",
  border = "TopBottomLeftRight", borderColour = "#E0E0E0"
)

add_pub_sheet <- function(wb, sheet_name, title_text, subtitle_text, df) {
  addWorksheet(wb, sheet_name)
  writeData(wb, sheet_name, title_text,    startCol = 1, startRow = 1)
  writeData(wb, sheet_name, subtitle_text, startCol = 1, startRow = 2)
  addStyle(wb, sheet_name, title_style,    rows = 1, cols = 1)
  addStyle(wb, sheet_name, subtitle_style, rows = 2, cols = 1)
  writeData(wb, sheet_name, df, startCol = 1, startRow = 4, headerStyle = header_style)
  if (nrow(df) > 0) {
    addStyle(wb, sheet_name, body_style, rows = 5:(4 + nrow(df)), cols = 1:ncol(df), gridExpand = TRUE)
  }
  setColWidths(wb, sheet_name, cols = 1:ncol(df), widths = "auto")
  freezePane(wb, sheet_name, firstActiveRow = 5)
}

# --- WORKBOOK 1: Supplementary_Material_Tables_S1_S4.xlsx ---
wb_s1_s4 <- createWorkbook()

add_pub_sheet(
  wb_s1_s4, "Table_S1_Missingness",
  "Table S1. Data Completeness Audit and Missingness Proportions Prior to Multiple Imputation",
  "Variables exceeding the 30.0% missingness threshold were excluded from multivariable modeling. Exact 95% Clopper-Pearson confidence intervals are reported.",
  table_s1_missingness
)
add_pub_sheet(
  wb_s1_s4, "Table_S2_Baseline_Cohort",
  "Table S2. Unimputed Observed Baseline Clinical, Biochemical, and Immunohistochemical Characteristics Stratified by LV Hypertrophy",
  "All values represent unimputed observed primary data. Continuous variables: median [Q1; Q3] (continuity-corrected Mann-Whitney U test). Categorical variables: n (% [95% Clopper-Pearson CI]) (exact Fisher's exact test).",
  table_s2_baseline
)
add_pub_sheet(
  wb_s1_s4, "Table_S3_Linear_Models",
  "Table S3. Primary Rubin-Pooled Multivariable OLS Linear Regression Models (m = 30 Imputations, 20 Iterations)",
  "Adjusted simultaneously for blood urea, serum creatinine, RBC count, age, and male sex. Barnard-Rubin t-based 95% CIs, FMI, pooled R2/Adjusted R2, omnibus D1 p-values, and diagnostics summarized across all 30 imputations.",
  table_s3_linear_models
)
add_pub_sheet(
  wb_s1_s4, "Table_S4_Spearman_Matrix",
  "Table S4. Pairwise Spearman's Rank Correlations (91 Unique Pairs Across 14 Continuous Parameters) with BH-FDR Adjustment",
  "Primary estimates computed via Fisher-z Rubin pooling across m = 30 MICE PMM datasets alongside unimputed pairwise-complete observed correlations.",
  table_s4_spearman
)

out_s1_s4 <- file.path(supp_dir, "Supplementary_Material_Tables_S1_S4.xlsx")
saveWorkbook(wb_s1_s4, out_s1_s4, overwrite = TRUE)

# --- WORKBOOK 2: Supplementary_Sensitivity_Compendium.xlsx (Sheets 01-18) ---
wb_comp <- createWorkbook()
add_clean_sheet <- function(wb, name, df) {
  addWorksheet(wb, name)
  writeData(wb, name, df, headerStyle = header_style)
  if (nrow(df) > 0) {
    addStyle(wb, name, body_style, rows = 2:(1 + nrow(df)), cols = 1:ncol(df), gridExpand = TRUE)
  }
  setColWidths(wb, name, cols = 1:ncol(df), widths = "auto")
  freezePane(wb, name, firstRow = TRUE)
}

drop_num_cols <- function(df) {
  df %>% dplyr::select(-any_of(c("Term_Raw", "Beta_Num", "SE_Num", "CI_Low_Num", "CI_High_Num", "P_Num")))
}

add_clean_sheet(wb_comp, "01_Data_Range_Summary",       data_range_summary)
add_clean_sheet(wb_comp, "02_MICE_Quality_KS_m30",      mice_quality_df)
add_clean_sheet(wb_comp, "03_Table1_Obs_Continuous",    table1_obs_cont)
add_clean_sheet(wb_comp, "04_Table1_Obs_BinaryCat",     table1_obs_cat)
add_clean_sheet(wb_comp, "05_Table3_Ordinal_Tests",     table3_ordinal_tests)
add_clean_sheet(wb_comp, "06_Primary_Pooled_OLS_m30",   drop_num_cols(primary_ols_m30))
add_clean_sheet(wb_comp, "07_OLS_Sensitivity_Suite",    drop_num_cols(primary_ols_sens))
add_clean_sheet(wb_comp, "08_Pooled_Huber_RLM_m30",     pooled_rlm_table)
add_clean_sheet(wb_comp, "09_LV_Remodeling_Models",     drop_num_cols(lvh_models_table))
add_clean_sheet(wb_comp, "10_Hemoglobin_Models",        drop_num_cols(hgb_models_table))
add_clean_sheet(wb_comp, "11_RBC_HGB_Collinearity",     collinearity_audit)
add_clean_sheet(wb_comp, "12_OLS_Diagnostics_VIF_Hat",  diagnostics_all)
add_clean_sheet(wb_comp, "13_Ordinal_Polr_Arteriolar",  ordinal_polr_table)
add_clean_sheet(wb_comp, "14_Spearman_91Pairs_ObsPool", spearman_91_export)
add_clean_sheet(wb_comp, "15_Medial_Pattern_Summary",   pattern_summary_df)
add_clean_sheet(wb_comp, "16_Medial_Pattern_Trends",    pattern_trends_df)
add_clean_sheet(wb_comp, "17_Medial_Pattern_CaseLevel", pattern_case_level)
add_clean_sheet(wb_comp, "18_MICE_Predictor_Matrix",    pred_mat_df)

out_comp <- file.path(supp_dir, "Supplementary_Sensitivity_Compendium.xlsx")
saveWorkbook(wb_comp, out_comp, overwrite = TRUE)

# ==============================================================================
# 9. PUBLICATION-GRADE FIGURES (600 DPI TIFF & VECTOR PDF)
# ==============================================================================
theme_pub <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      axis.title       = element_text(face = "bold", size = base_size, color = "black"),
      axis.text        = element_text(color = "black", size = base_size - 1),
      axis.line        = element_line(color = "black", linewidth = 0.6),
      axis.ticks       = element_line(color = "black", linewidth = 0.6),
      legend.title     = element_text(face = "bold", size = base_size - 1),
      legend.text      = element_text(size = base_size - 1),
      strip.background = element_rect(fill = "grey95", color = "black", linewidth = 0.6),
      strip.text       = element_text(face = "bold", size = base_size, color = "black"),
      panel.grid.major = element_line(color = "grey92", linewidth = 0.3),
      plot.margin      = margin(t = 10, r = 10, b = 8, l = 10, unit = "pt")
    )
}

# --- Figure 4: Baseline IHC Expression by Study Group (zero vertical jitter) ---
make_clean_boxplot <- function(data, y_col, y_title, discrete_y = FALSE) {
  g1 <- data[[y_col]][data$study_group == "Hypertrophy"]
  g2 <- data[[y_col]][data$study_group == "No Hypertrophy"]
  pval  <- suppressWarnings(wilcox.test(g1, g2, exact = FALSE)$p.value)
  p_lbl <- ifelse(pval < 0.001, "p < 0.001", sprintf("p = %.3f", pval))
  y_max <- max(data[[y_col]], na.rm = TRUE)
  y_min <- min(data[[y_col]], na.rm = TRUE)
  y_pos <- y_max + 0.09 * ifelse(y_max == y_min, 1, y_max - y_min)

  set.seed(42)
  p <- ggplot(data, aes(x = study_group, y = .data[[y_col]], color = study_group, fill = study_group)) +
    geom_boxplot(alpha = 0.25, width = 0.5, outlier.shape = NA, linewidth = 0.7) +
    geom_jitter(size = 2.2, alpha = 0.85, position = position_jitter(width = 0.14, height = 0)) +
    annotate("text", x = 1.5, y = y_pos, label = p_lbl, size = 3.8, fontface = "bold") +
    scale_color_manual(values = c("Hypertrophy" = "#0072B2", "No Hypertrophy" = "#D55E00")) +
    scale_fill_manual(values  = c("Hypertrophy" = "#0072B2", "No Hypertrophy" = "#D55E00")) +
    labs(x = "Study Group", y = y_title) +
    theme_pub() +
    theme(legend.position = "none")

  if (discrete_y) {
    p <- p + scale_y_continuous(breaks = 0:4, limits = c(-0.1, 4.6))
  } else {
    p <- p + scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))
  }
  p
}

fig4 <- ggarrange(
  make_clean_boxplot(df_raw, "glypican1_endothelium",   "Endothelial Glypican-1 (IHC Score)"),
  make_clean_boxplot(df_raw, "glypican1_vascular_wall", "Vascular Wall Glypican-1 (IHC Score)"),
  make_clean_boxplot(df_raw, "ve_cadherin_artery",      "Arterial VE-Cadherin (IHC Score)"),
  make_clean_boxplot(df_raw, "ve_cadherin_arteriole",   "Arteriolar VE-Cadherin (Score, 0–4)", discrete_y = TRUE),
  ncol = 2, nrow = 2, labels = c("A", "B", "C", "D"),
  font.label = list(size = 14, face = "bold")
)
ggsave(file.path(fig_dir, "Figure_4_Baseline_IHC_Comparisons.pdf"),  fig4, width = 10, height = 8, dpi = 600, device = cairo_pdf)
ggsave(file.path(fig_dir, "Figure_4_Baseline_IHC_Comparisons.tiff"), fig4, width = 10, height = 8, dpi = 600, compression = "lzw")

# --- Figure 5: Rubin-Pooled Multivariable OLS Forest Plot (m = 30) ---
pred_order <- c(
  "Age, years", "Serum creatinine, µmol/L", "Blood urea, mmol/L",
  "Male sex", "Red blood cell count, ×10¹²/L"
)
forest_df <- primary_ols_m30 %>%
  filter(Term_Raw != "(Intercept)") %>%
  mutate(
    Predictor_F = factor(Predictor, levels = pred_order),
    Sig_Flag    = ifelse(P_Num < 0.05, "p < 0.05", "p ≥ 0.05")
  )

fig5 <- ggplot(forest_df, aes(x = Beta_Num, y = Predictor_F, color = Sig_Flag)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.7) +
  geom_errorbarh(aes(xmin = CI_Low_Num, xmax = CI_High_Num), height = 0.22, linewidth = 0.8) +
  geom_point(size = 3.2) +
  scale_color_manual(
    values = c("p < 0.05" = "#D55E00", "p ≥ 0.05" = "#0072B2"),
    name   = "Rubin-Pooled Significance (m = 30)"
  ) +
  facet_wrap(~ Endpoint, scales = "free_x", ncol = 2) +
  labs(x = "Unstandardized Pooled Regression Coefficient (Beta, 95% CI)", y = "Predictors") +
  theme_pub() +
  theme(legend.position = "bottom")

ggsave(file.path(fig_dir, "Figure_5_Pooled_OLS_Forest.pdf"),  fig5, width = 10.5, height = 6.5, dpi = 600, device = cairo_pdf)
ggsave(file.path(fig_dir, "Figure_5_Pooled_OLS_Forest.tiff"), fig5, width = 10.5, height = 6.5, dpi = 600, compression = "lzw")

# --- Figure 6: Rubin-Pooled Spearman Correlation Heatmap (FDR q < 0.05) ---
axis_labels_14 <- c(
  "age_years"               = "Age (years)",
  "lv_wall_thickness_cm"    = "LV Wall Thickness (cm)",
  "glypican1_endothelium"   = "Endothelial GPC-1 (AU)",
  "glypican1_vascular_wall" = "Vascular Wall GPC-1 (AU)",
  "ve_cadherin_artery"      = "Arterial VE-Cadherin (AU)",
  "ve_cadherin_arteriole"   = "Arteriolar VE-Cadherin (0–4)",
  "wbc_10e9_l"              = "WBC (×10⁹/L)",
  "rbc_10e12_l"             = "RBC Count (×10¹²/L)",
  "hemoglobin_g_l"          = "Hemoglobin (g/L)",
  "platelets_10e9_l"        = "Platelets (×10⁹/L)",
  "serum_creatinine_umol_l" = "Serum Creatinine (µmol/L)",
  "blood_urea_mmol_l"       = "Blood Urea (mmol/L)",
  "total_bilirubin_umol_l"  = "Total Bilirubin (µmol/L)",
  "ast_u_l"                 = "AST (U/L)"
)

n14     <- length(cont_14)
mat_rho <- diag(1, n14); rownames(mat_rho) <- colnames(mat_rho) <- cont_14
mat_q   <- matrix(NA_real_, n14, n14, dimnames = list(cont_14, cont_14))
for (i in seq_len(nrow(spearman_91_df))) {
  v1 <- spearman_91_df$Var1[i]; v2 <- spearman_91_df$Var2[i]
  mat_rho[v1, v2] <- mat_rho[v2, v1] <- spearman_91_df$Pooled30_Rho[i]
  mat_q[v1, v2]   <- mat_q[v2, v1]   <- spearman_91_df$Pooled30_FDR_q[i]
}

hm_df <- expand.grid(Var1 = cont_14, Var2 = cont_14, stringsAsFactors = FALSE) %>%
  mutate(
    Rho = mapply(function(a, b) mat_rho[a, b], Var1, Var2),
    Q   = mapply(function(a, b) mat_q[a, b],   Var1, Var2),
    FDR_Star = case_when(
      Var1 == Var2 ~ "",
      Q < 0.001 ~ "***",
      Q < 0.01  ~ "**",
      Q < 0.05  ~ "*",
      TRUE ~ ""
    ),
    Label   = ifelse(Var1 == Var2, "1.00", sprintf("%.2f%s", Rho, FDR_Star)),
    FDR_Sig = !is.na(Q) & Q < 0.05,
    Var1_L  = factor(axis_labels_14[Var1], levels = unname(axis_labels_14)),
    Var2_L  = factor(axis_labels_14[Var2], levels = unname(axis_labels_14))
  )

fig6 <- ggplot(hm_df, aes(x = Var1_L, y = Var2_L, fill = Rho)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_tile(data = hm_df %>% filter(FDR_Sig), fill = NA, color = "black", linewidth = 0.9) +
  geom_text(aes(label = Label, fontface = ifelse(FDR_Sig, "bold", "plain")), size = 3.0, color = "black") +
  scale_fill_gradient2(low = "#D55E00", mid = "white", high = "#0072B2",
                       midpoint = 0, limits = c(-1, 1), name = "Pooled\nSpearman's\nrho") +
  labs(x = NULL, y = NULL) +
  theme_pub(base_size = 10.5) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.line   = element_blank(),
    axis.ticks  = element_blank()
  )

ggsave(file.path(fig_dir, "Figure_6_Pooled_Spearman_FDR_Heatmap.pdf"),  fig6, width = 9.8, height = 8.4, dpi = 600, device = cairo_pdf)
ggsave(file.path(fig_dir, "Figure_6_Pooled_Spearman_FDR_Heatmap.tiff"), fig6, width = 9.8, height = 8.4, dpi = 600, compression = "lzw")

# --- Supplementary Fig. S2: MICE Convergence Traceplots & Density Overlays ---
trace_df <- bind_rows(lapply(lab_vars_8, function(v) {
  cm <- imp_m30$chainMean[v, , ]; cv <- sqrt(imp_m30$chainVar[v, , ])
  bind_rows(
    as.data.frame(as.table(cm)) %>% rename(Iteration = Var1, Chain = Var2, Value = Freq) %>%
      mutate(Metric = "Imputed Mean", Variable = lab_labels_8[[v]]),
    as.data.frame(as.table(cv)) %>% rename(Iteration = Var1, Chain = Var2, Value = Freq) %>%
      mutate(Metric = "Imputed SD", Variable = lab_labels_8[[v]])
  )
})) %>%
  mutate(
    Iteration = as.integer(as.character(Iteration)),
    Variable  = factor(Variable, levels = unname(lab_labels_8)),
    Metric    = factor(Metric, levels = c("Imputed Mean", "Imputed SD"))
  )

p_trace <- ggplot(trace_df, aes(x = Iteration, y = Value, group = Chain, color = Chain)) +
  geom_line(linewidth = 0.35, alpha = 0.65) +
  facet_grid(Variable ~ Metric, scales = "free_y") +
  scale_x_continuous(breaks = c(1, 5, 10, 15, 20)) +
  labs(
    title    = "A. MICE PMM Convergence Diagnostics (m = 30 chains, 20 iterations)",
    subtitle = "Free intermingling of chains without trend confirms convergence. Type 2 diabetes (1 missing binary observation, 2.0%) omitted from continuous SD diagnostics.",
    x        = "Iteration Number",
    y        = "Parameter Value"
  ) +
  theme_pub(base_size = 9.5) +
  theme(
    legend.position = "none",
    plot.title      = element_text(face = "bold", size = 11),
    plot.subtitle   = element_text(size = 8.5, color = "grey30"),
    strip.text.y    = element_text(angle = 0, hjust = 0, size = 8.5)
  )

dens_df <- bind_rows(lapply(lab_vars_8, function(v) {
  obs_v   <- na.omit(df_for_mice[[v]])
  imp_mat <- imp_m30$imp[[v]]
  bind_rows(
    data.frame(Value = obs_v, Source = "Observed data", Imputation = "0", Variable = lab_labels_8[[v]]),
    bind_rows(lapply(seq_len(ncol(imp_mat)), function(k) {
      data.frame(Value = as.numeric(imp_mat[, k]), Source = "Imputed datasets (m = 30)",
                 Imputation = as.character(k), Variable = lab_labels_8[[v]])
    }))
  )
})) %>% mutate(Variable = factor(Variable, levels = unname(lab_labels_8)))

p_density <- ggplot() +
  geom_density(data = dens_df %>% filter(Source == "Imputed datasets (m = 30)"),
               aes(x = Value, group = Imputation, color = Source), linewidth = 0.35, alpha = 0.45, bounds = c(0, Inf)) +
  geom_density(data = dens_df %>% filter(Source == "Observed data"),
               aes(x = Value, color = Source), linewidth = 1.15, bounds = c(0, Inf)) +
  facet_wrap(~ Variable, scales = "free", ncol = 4) +
  scale_color_manual(values = c("Observed data" = "#0072B2", "Imputed datasets (m = 30)" = "#D55E00"), name = NULL) +
  labs(
    title    = "B. Distributional Fidelity: Observed vs. MICE PMM Imputed Values (m = 30)",
    subtitle = "Kernel density estimates bounded to non-negative physiological domains [0, ∞).",
    x        = "Laboratory Value",
    y        = "Kernel Density"
  ) +
  theme_pub(base_size = 10) +
  theme(
    legend.position = "bottom",
    plot.title      = element_text(face = "bold", size = 11),
    plot.subtitle   = element_text(size = 8.5, color = "grey30")
  )

pdf(file.path(supp_dir, "Supplementary_Fig_S2_MICE_Diagnostics.pdf"), width = 10, height = 11.5)
print(p_trace); print(p_density)
dev.off()
ggsave(file.path(supp_dir, "Supplementary_Fig_S2A_MICE_Traceplots.tiff"), p_trace,   width = 10, height = 11.5, dpi = 600, compression = "lzw")
ggsave(file.path(supp_dir, "Supplementary_Fig_S2B_MICE_Densities.tiff"),  p_density, width = 11, height = 6.2,  dpi = 600, compression = "lzw")

# --- Supplementary Fig. S3: Medial GPC-1 Spatial Patterns vs. QuPath Scores ---
set.seed(42)
p_s3_a <- ggplot(df_pat, aes(x = pattern_lbl, y = glypican1_vascular_wall, fill = pattern_lbl)) +
  geom_boxplot(alpha = 0.35, width = 0.55, outlier.shape = NA) +
  geom_jitter(width = 0.14, height = 0, size = 2.3, alpha = 0.85, color = "black") +
  labs(
    x        = "Medial GPC-1 Spatial Distribution Pattern",
    y        = "Vascular Wall GPC-1 (QuPath AU)",
    subtitle = sprintf("Kruskal–Wallis p = %s; Spearman rho = %.3f (p = %s)",
                       fmt_p4(kw_wall$p.value), sp_wall$estimate, fmt_p4(sp_wall$p.value))
  ) +
  scale_fill_brewer(palette = "Blues", direction = -1) +
  theme_pub() + theme(legend.position = "none")

p_s3_b <- ggplot(df_pat, aes(x = pattern_lbl, y = glypican1_endothelium, fill = pattern_lbl)) +
  geom_boxplot(alpha = 0.35, width = 0.55, outlier.shape = NA) +
  geom_jitter(width = 0.14, height = 0, size = 2.3, alpha = 0.85, color = "black") +
  labs(
    x        = "Medial GPC-1 Spatial Distribution Pattern",
    y        = "Endothelial GPC-1 (QuPath AU)",
    subtitle = sprintf("Kruskal–Wallis p = %s; Spearman rho = %.3f (p = %s)",
                       fmt_p4(kw_endo$p.value), sp_endo$estimate, fmt_p4(sp_endo$p.value))
  ) +
  scale_fill_brewer(palette = "Oranges", direction = -1) +
  theme_pub() + theme(legend.position = "none")

fig_s3 <- ggarrange(p_s3_a, p_s3_b, ncol = 2, labels = c("A", "B"), font.label = list(size = 14, face = "bold"))
ggsave(file.path(supp_dir, "Supplementary_Fig_S3_Patterns_vs_QuPath.pdf"),  fig_s3, width = 10.5, height = 4.8, dpi = 600, device = cairo_pdf)
ggsave(file.path(supp_dir, "Supplementary_Fig_S3_Patterns_vs_QuPath.tiff"), fig_s3, width = 10.5, height = 4.8, dpi = 600, compression = "lzw")

# ==============================================================================
# 10. CONSOLE VERIFICATION SUMMARY
# ==============================================================================
cat("\n==============================================================================\n")
cat("UNIFIED REPRODUCIBLE PIPELINE COMPLETED SUCCESSFULLY\n")
cat("==============================================================================\n")
cat("Primary Rubin-Pooled OLS (m = 30) — RBC Count & Model Fit:\n")
print(
  primary_ols_m30 %>%
    filter(Term_Raw == "rbc_10e12_l") %>%
    dplyr::select(Endpoint, Beta, CI_95, P_value, Pooled_R2, Omnibus_D1_P),
  row.names = FALSE
)
cat("\nExported Supplementary Workbooks:\n")
cat("  1) ", out_s1_s4, "\n")
cat("  2) ", out_comp, "\n")
cat("Exported Figures:\n")
cat("  - ", file.path(fig_dir,  "Figure_4_Baseline_IHC_Comparisons.{pdf,tiff}"), "\n")
cat("  - ", file.path(fig_dir,  "Figure_5_Pooled_OLS_Forest.{pdf,tiff}"), "\n")
cat("  - ", file.path(fig_dir,  "Figure_6_Pooled_Spearman_FDR_Heatmap.{pdf,tiff}"), "\n")
cat("  - ", file.path(supp_dir, "Supplementary_Fig_S2_MICE_Diagnostics.pdf (+ S2A/S2B .tiff)"), "\n")
cat("  - ", file.path(supp_dir, "Supplementary_Fig_S3_Patterns_vs_QuPath.{pdf,tiff}"), "\n")
cat("==============================================================================\n")
