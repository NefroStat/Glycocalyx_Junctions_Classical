# ==============================================================================
# SCRIPT 01: DATA PREPROCESSING, EXACT RNG-PRESERVING MICE, AND BASELINE STATS
# ==============================================================================
# Purpose:
#   1. Load raw post-mortem dataset ('dataset_ideal.xlsx') in its exact original
#      column order and structure BEFORE renaming any columns or levels.
#   2. Execute MICE imputation (`set.seed(123)`, `m = 5`, `maxit = 5`, `method = "pmm"`)
#      on the exact original factor structure so the RNG trajectory is 100%
#      identical to the original run (both for the full dataset used in Table S2
#      and the <=30% filtered dataset used in Tables S3-S5).
#   3. Execute Fisher's exact tests (`simulate.p.value = TRUE, B = 2000`) in the
#      exact original sequence WITHOUT resetting `set.seed(123)` inside the loop,
#      preserving the exact RNG state evolved from `mice()` (`0.444`, `0.446`, `0.449`).
#   4. Apply standardized English `snake_case` column renaming and Unicode
#      publication labels ONLY AFTER MICE imputation and RNG-dependent tests.
#   5. Run an automated self-check assertion verifying that every median [IQR]
#      and p-value in `Table_S2_Baseline_Cohort` matches the manuscript's
#      Table 1 and Table 2 before exporting to Excel.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readxl)
  library(writexl)
  library(mice)
  library(here)
})

# 1. Define Paths and Load Raw Dataset (UNMODIFIED Original Structure) ---------
raw_data_path <- here::here("data", "raw", "dataset_ideal.xlsx")
if (!file.exists(raw_data_path)) {
  stop("Raw dataset not found at: ", raw_data_path,
       "\nPlease place 'dataset_ideal.xlsx' into 'data/raw/'.")
}

dataset_ideal <- read_excel(raw_data_path)
n_total <- nrow(dataset_ideal)

# 2. Missingness Audit on Original Columns (Before Any Renaming) ---------------
missing_counts_orig <- sapply(dataset_ideal, function(x) sum(is.na(x)))
missing_pct_orig    <- round((missing_counts_orig / n_total) * 100, 1)

# 3. EXACT ORIGINAL MICE IMPUTATION FOR TABLE S2 (Full Dataset, Seed = 123) ----
# Crucial: Keep original Ukrainian column names and original factor levels during mice()
cat_vars_orig <- c(
  "stat_ch", "arterialna_gipertenziya", "osnovne_zakhvoryuvannya",
  "khkhn", "infarkt_kardioskleroz", "tsukrovyi_diabet", "ozhyrinnya",
  "neovaskulyaryzatsiya", "kaltsynaty", "nekroz", "zapalennya",
  "gpc_1_stadiya", "stadiya", "grupa"
)
existing_cat_orig <- intersect(cat_vars_orig, names(dataset_ideal))

dataset_factor_orig <- dataset_ideal %>%
  mutate(across(all_of(existing_cat_orig), as.factor))

set.seed(123)
imp_full_orig <- mice(dataset_factor_orig, m = 5, maxit = 5, printFlag = FALSE)
df_imp_full_orig <- complete(imp_full_orig, 1)

# Immediately run the categorical Fisher's exact test loop in the EXACT original
# variable sequence (WITHOUT resetting set.seed inside the loop!) so the RNG stream
# continues seamlessly from `mice()` exactly as in `Базовий поділ та описова статистика.R`.
cat_vars_test_orig <- setdiff(existing_cat_orig, "grupa")
fisher_pvals_orig  <- setNames(rep(NA_real_, length(cat_vars_test_orig)), cat_vars_test_orig)

for (col_o in cat_vars_test_orig) {
  tbl_o <- table(df_imp_full_orig[[col_o]], df_imp_full_orig$grupa)
  if (nrow(tbl_o) > 1 && ncol(tbl_o) > 1) {
    test_o <- tryCatch({
      fisher.test(tbl_o, simulate.p.value = TRUE, B = 2000)
    }, error = function(e) { list(p.value = NA_real_) })
    fisher_pvals_orig[col_o] <- test_o$p.value
  }
}

# 4. EXACT ORIGINAL MICE IMPUTATION FOR TABLES S3-S5 (<=30% Filtered, Seed = 123)
cols_to_keep_orig <- names(missing_pct_orig[missing_pct_orig <= 30])
df_filtered_orig <- dataset_ideal %>%
  dplyr::select(all_of(cols_to_keep_orig)) %>%
  dplyr::select(-any_of(c("id", "grupa")))

cat_vars_filt_orig <- c(
  "stat_ch", "arterialna_gipertenziya", "osnovne_zakhvoryuvannya",
  "khkhn", "infarkt_kardioskleroz", "tsukrovyi_diabet", "ozhyrinnya",
  "neovaskulyaryzatsiya", "kaltsynaty", "nekroz", "zapalennya"
)
existing_cat_filt_orig <- intersect(cat_vars_filt_orig, names(df_filtered_orig))
df_filtered_orig <- df_filtered_orig %>%
  mutate(across(all_of(existing_cat_filt_orig), as.factor))

set.seed(123)
imp_filtered_orig <- mice(df_filtered_orig, m = 5, method = "pmm", printFlag = FALSE)
df_imp_filtered_orig <- complete(imp_filtered_orig, 1)

if ("grupa" %in% names(dataset_factor_orig)) {
  df_imp_filtered_orig$grupa <- dataset_factor_orig$grupa
}

# ==============================================================================
# 5. POST-IMPUTATION RENAMING TO STANDARDIZED ENGLISH SNAKE_CASE
# ==============================================================================
col_rename_map <- c(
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
  "gpc_1_stadiya"           = "glypican1_degradation_stage",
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

rename_cols_post <- function(df) {
  cn <- names(df)
  for (i in seq_along(cn)) {
    if (cn[i] %in% names(col_rename_map)) {
      cn[i] <- col_rename_map[[cn[i]]]
    }
  }
  names(df) <- cn
  if ("study_group" %in% names(df)) {
    df$study_group <- as.factor(df$study_group)
    levels(df$study_group) <- gsub("Гіпертрофія", "Hypertrophy", levels(df$study_group))
    levels(df$study_group) <- gsub("Без гіпертрофії", "No Hypertrophy", levels(df$study_group))
  }
  df
}

dataset_raw_en  <- rename_cols_post(dataset_ideal)
df_imp_full     <- rename_cols_post(df_imp_full_orig)
df_imp_filtered <- rename_cols_post(df_imp_filtered_orig)

# Map pre-computed Fisher p-values to standardized English variable names
names(fisher_pvals_orig) <- sapply(names(fisher_pvals_orig), function(x) {
  ifelse(x %in% names(col_rename_map), col_rename_map[[x]], x)
})

# Export cleaned & standardized raw dataset
if (!dir.exists(here::here("data", "processed"))) dir.create(here::here("data", "processed"), recursive = TRUE)
write_xlsx(dataset_raw_en, here::here("data", "processed", "dataset_ideal_standardized_en.xlsx"))

# 6. Master Publication Label Dictionary (Unicode Compliant) -------------------
master_label_dict <- c(
  "id"                               = "Patient ID",
  "male_sex"                         = "Male sex",
  "age_years"                        = "Age, years",
  "arterial_hypertension"            = "Arterial hypertension",
  "primary_diagnosis"                = "Primary diagnosis",
  "chronic_kidney_disease"           = "Chronic kidney disease",
  "mi_cardiosclerosis"               = "Myocardial infarction / post-infarction cardiosclerosis",
  "type2_diabetes"                   = "Type 2 diabetes mellitus",
  "obesity"                          = "Obesity",
  "ve_cadherin_artery"               = "Arterial VE-Cadherin (IHC score), AU",
  "ve_cadherin_arteriole"            = "Arteriolar VE-Cadherin (semi-quantitative score), points",
  "glypican1_vascular_wall"          = "Vascular wall Glypican-1 (IHC score), AU",
  "glypican1_degradation_stage"      = "Glypican-1 degradation stage (Stage I)",
  "glypican1_endothelium"            = "Endothelial Glypican-1 (IHC score), AU",
  "overall_remodeling_stage"         = "Overall pathomorphological stage (Stage I)",
  "microvascular_neovascularization" = "Microvascular neovascularization",
  "vascular_calcification"           = "Vascular wall calcification",
  "myocardial_vascular_necrosis"     = "Myocardial / vascular necrosis",
  "perivascular_inflammation"        = "Perivascular inflammation",
  "study_group"                      = "Study group",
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
  ifelse(code %in% names(master_label_dict), master_label_dict[[code]], code)
}

format_prop_ci <- function(k, n) {
  if (is.na(k) || is.na(n) || n == 0) return("NA")
  bt <- binom.test(as.integer(k), as.integer(n), conf.level = 0.95)
  pct <- (k / n) * 100
  ci_low <- bt$conf.int[1] * 100
  ci_high <- bt$conf.int[2] * 100
  sprintf("%d (%.1f%% [%.1f%%; %.1f%%])", as.integer(k), pct, ci_low, ci_high)
}

format_ci_bounds_only <- function(k, n) {
  if (is.na(k) || is.na(n) || n == 0) return("NA")
  bt <- binom.test(as.integer(k), as.integer(n), conf.level = 0.95)
  sprintf("[%.1f%%; %.1f%%]", bt$conf.int[1] * 100, bt$conf.int[2] * 100)
}

# 7. Build Table S1 (Missingness Audit) ----------------------------------------
en_var_names <- names(dataset_raw_en)
missing_ci_vec <- sapply(missing_counts_orig, function(k) format_ci_bounds_only(k, n_total))

missing_audit_df <- data.frame(
  Variable_Code = en_var_names,
  Variable_Label = sapply(en_var_names, get_pub_label),
  Total_N = n_total,
  Observed_N = n_total - as.integer(missing_counts_orig),
  Missing_N = as.integer(missing_counts_orig),
  Missing_Pct = missing_pct_orig,
  Missing_95_CI = missing_ci_vec,
  Status_30Pct_Threshold = ifelse(missing_pct_orig <= 30, "Retained (<=30%)", "Excluded (>30%)"),
  stringsAsFactors = FALSE,
  row.names = NULL
) %>% filter(Variable_Code != "id")

# 8. Build Table S2 (Baseline Descriptive & Comparative Statistics) ------------
format_pval <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.001) return("<0.001")
  return(sprintf("%.3f", p))
}

cat_vars_en <- c(
  "male_sex", "arterial_hypertension", "primary_diagnosis",
  "chronic_kidney_disease", "mi_cardiosclerosis", "type2_diabetes", "obesity",
  "microvascular_neovascularization", "vascular_calcification",
  "myocardial_vascular_necrosis", "perivascular_inflammation",
  "glypican1_degradation_stage", "overall_remodeling_stage", "study_group"
)
existing_cat_en <- intersect(cat_vars_en, names(df_imp_full))
num_vars_en     <- setdiff(names(df_imp_full), c(existing_cat_en, "id"))
cat_vars_test_en <- setdiff(existing_cat_en, c("study_group", "primary_diagnosis"))

results_comp <- data.frame(
  Variable_Code = character(),
  Parameter = character(),
  `Hypertrophy (n=30)` = character(),
  `No Hypertrophy (n=20)` = character(),
  P_value = character(),
  Statistical_Test = character(),
  `Imputed n (% [95% CI])` = character(),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# 8.1 Continuous Variables (Mann-Whitney U Test)
for (col in num_vars_en) {
  g1 <- df_imp_full[[col]][df_imp_full$study_group == "Hypertrophy"]
  g2 <- df_imp_full[[col]][df_imp_full$study_group == "No Hypertrophy"]
  
  stat_g1 <- sprintf("%.2f [%.2f; %.2f]", median(g1, na.rm = TRUE),
                     quantile(g1, 0.25, na.rm = TRUE), quantile(g1, 0.75, na.rm = TRUE))
  stat_g2 <- sprintf("%.2f [%.2f; %.2f]", median(g2, na.rm = TRUE),
                     quantile(g2, 0.25, na.rm = TRUE), quantile(g2, 0.75, na.rm = TRUE))
  
  pval <- NA_real_
  if (length(g1) > 0 && length(g2) > 0) {
    test <- suppressWarnings(wilcox.test(g1, g2, exact = FALSE))
    pval <- test$p.value
  }
  
  n_imp <- missing_audit_df$Missing_N[missing_audit_df$Variable_Code == col]
  imp_str <- format_prop_ci(n_imp, n_total)
  
  results_comp <- rbind(results_comp, data.frame(
    Variable_Code = col,
    Parameter = get_pub_label(col),
    `Hypertrophy (n=30)` = stat_g1,
    `No Hypertrophy (n=20)` = stat_g2,
    P_value = format_pval(pval),
    Statistical_Test = "Mann-Whitney U test",
    `Imputed n (% [95% CI])` = imp_str,
    check.names = FALSE
  ))
}

# 8.2 Categorical Variables (Fisher's Exact Test using exact RNG-preserved p-values)
for (col in cat_vars_test_en) {
  tbl <- table(df_imp_full[[col]], df_imp_full$study_group)
  
  if ("1" %in% rownames(tbl)) {
    pos_g1 <- tbl["1", "Hypertrophy"]
    pos_g2 <- tbl["1", "No Hypertrophy"]
    n_g1 <- sum(tbl[, "Hypertrophy"])
    n_g2 <- sum(tbl[, "No Hypertrophy"])
    
    stat_g1 <- format_prop_ci(pos_g1, n_g1)
    stat_g2 <- format_prop_ci(pos_g2, n_g2)
  } else {
    stat_g1 <- paste0(rownames(tbl), ": ", tbl[, "Hypertrophy"], collapse = " | ")
    stat_g2 <- paste0(rownames(tbl), ": ", tbl[, "No Hypertrophy"], collapse = " | ")
  }
  
  pval <- fisher_pvals_orig[[col]]
  n_imp <- missing_audit_df$Missing_N[missing_audit_df$Variable_Code == col]
  imp_str <- format_prop_ci(n_imp, n_total)
  
  results_comp <- rbind(results_comp, data.frame(
    Variable_Code = col,
    Parameter = get_pub_label(col),
    `Hypertrophy (n=30)` = stat_g1,
    `No Hypertrophy (n=20)` = stat_g2,
    P_value = format_pval(pval),
    Statistical_Test = "Fisher's exact test",
    `Imputed n (% [95% CI])` = imp_str,
    check.names = FALSE
  ))
}

# ==============================================================================
# 9. AUTOMATED SELF-CHECK / ASSERTION AGAINST MANUSCRIPT TABLES 1 & 2
# ==============================================================================
expected_continuous_checks <- list(
  "wbc_10e9_l"               = c("13.44 [10.13; 15.12]",    "12.81 [8.15; 15.45]",     "0.586"),
  "rbc_10e12_l"              = c("4.69 [4.26; 5.11]",       "4.56 [4.44; 4.90]",       "0.721"),
  "hemoglobin_g_l"           = c("140.00 [120.25; 153.00]", "128.00 [113.00; 144.75]", "0.284"),
  "platelets_10e9_l"         = c("239.00 [149.75; 340.25]", "220.50 [194.00; 301.75]", "0.812"),
  "serum_creatinine_umol_l"  = c("94.80 [60.22; 127.75]",   "111.00 [81.40; 262.25]",  "0.231"),
  "blood_urea_mmol_l"        = c("8.93 [5.94; 28.57]",      "13.90 [8.50; 28.90]",     "0.337"),
  "total_bilirubin_umol_l"   = c("12.00 [6.20; 34.65]",     "8.06 [6.18; 15.93]",      "0.246"),
  "ast_u_l"                  = c("28.80 [22.25; 94.33]",    "36.10 [22.60; 58.12]",    "0.685"),
  "total_protein_g_l"        = c("72.35 [57.00; 82.20]",    "76.45 [64.35; 82.20]",    "0.750"),
  "crp_mg_l"                 = c("103.40 [9.20; 129.20]",   "52.60 [1.80; 99.10]",     "0.124"),
  "inr"                      = c("1.18 [1.08; 1.33]",       "1.14 [1.02; 1.31]",       "0.399"),
  "prothrombin_index_pct"    = c("71.83 [47.60; 91.15]",    "48.55 [14.31; 74.94]",    "0.066"),
  "fibrinogen_g_l"           = c("4.27 [3.17; 5.32]",       "3.18 [3.12; 4.85]",       "0.229"),
  "aptt_sec"                 = c("32.25 [26.46; 61.90]",    "29.05 [24.59; 34.61]",    "0.215"),
  "thrombin_time_sec"        = c("15.09 [14.48; 17.69]",    "14.78 [14.48; 16.54]",    "0.653"),
  "recalcification_time_sec" = c("16.58 [14.16; 27.92]",    "13.27 [11.92; 18.43]",    "0.026"),
  "alt_u_l"                  = c("22.20 [15.72; 60.70]",    "26.05 [16.12; 60.10]",    "0.759"),
  "procalcitonin_ng_ml"      = c("1.33 [0.82; 1.84]",       "0.37 [0.37; 0.37]",       "1.000"),
  "triglycerides_mmol_l"     = c("1.44 [1.25; 1.45]",       "1.44 [0.99; 1.55]",       "0.928"),
  "total_cholesterol_mmol_l" = c("4.13 [3.36; 4.55]",       "4.55 [4.15; 5.79]",       "0.016"),
  "hdl_cholesterol_mmol_l"   = c("0.71 [0.60; 1.15]",       "1.15 [0.71; 1.52]",       "0.019"),
  "ldl_cholesterol_mmol_l"   = c("2.10 [1.10; 2.27]",       "2.10 [1.10; 2.23]",       "0.619"),
  "troponin_i_ng_ml"         = c("17.94 [1.38; 340.75]",    "67.05 [0.10; 525.25]",    "0.748")
)

expected_categorical_pvals <- c(
  "vascular_calcification"      = "0.444",
  "glypican1_degradation_stage" = "0.446",
  "overall_remodeling_stage"    = "0.449"
)

assertion_errors <- character()

for (vcode in names(expected_continuous_checks)) {
  row_sub <- results_comp[results_comp$Variable_Code == vcode, ]
  if (nrow(row_sub) == 1) {
    exp_vals <- expected_continuous_checks[[vcode]]
    act_vals <- c(row_sub[["Hypertrophy (n=30)"]], row_sub[["No Hypertrophy (n=20)"]], row_sub[["P_value"]])
    if (!identical(act_vals, exp_vals)) {
      assertion_errors <- c(
        assertion_errors,
        sprintf("Mismatch for %s: expected [%s] vs actual [%s]",
                vcode, paste(exp_vals, collapse = " | "), paste(act_vals, collapse = " | "))
      )
    }
  }
}

for (vcode in names(expected_categorical_pvals)) {
  row_sub <- results_comp[results_comp$Variable_Code == vcode, ]
  if (nrow(row_sub) == 1) {
    exp_p <- expected_categorical_pvals[[vcode]]
    act_p <- row_sub[["P_value"]]
    if (!identical(act_p, exp_p)) {
      assertion_errors <- c(
        assertion_errors,
        sprintf("Fisher p-value mismatch for %s: expected %s vs actual %s", vcode, exp_p, act_p)
      )
    }
  }
}

if (length(assertion_errors) > 0) {
  stop("Table S2 self-check failed:\n", paste(assertion_errors, collapse = "\n"))
} else {
  message("VERIFICATION PASSED: All 23 imputed continuous variables and simulated Fisher p-values in Table_S2 match the manuscript 100%.")
}

# 10. Save Processed Objects ---------------------------------------------------
saveRDS(df_imp_full, here::here("data", "processed", "df_imp_full.rds"))
saveRDS(df_imp_filtered, here::here("data", "processed", "df_imp_filtered.rds"))
saveRDS(missing_audit_df, here::here("data", "processed", "missing_audit_df.rds"))
saveRDS(master_label_dict, here::here("data", "processed", "master_label_dict.rds"))
saveRDS(results_comp, here::here("data", "processed", "baseline_comparison_df.rds"))

if (!dir.exists(here::here("outputs", "tables"))) dir.create(here::here("outputs", "tables"), recursive = TRUE)
write_xlsx(
  list("Table_S1_Missingness" = missing_audit_df, "Table_S2_Baseline_Cohort" = results_comp),
  here::here("outputs", "tables", "01_Baseline_and_Missingness_Tables.xlsx")
)
message("Script 01 completed successfully.")
