# ==============================================================================
# SCRIPT 02: MULTIVARIABLE OLS REGRESSION (WITH MALE SEX), LOG/ROBUST 
#            SENSITIVITY DIAGNOSTICS & SPEARMAN CORRELATIONS
# ==============================================================================
# Purpose:
#   1. Fit multivariable ordinary least squares (OLS) linear regression models
#      for 4 IHC markers (glypican1_endothelium, glypican1_vascular_wall,
#      ve_cadherin_artery, ve_cadherin_arteriole) using the updated formula:
#      Marker ~ blood_urea_mmol_l + serum_creatinine_umol_l + rbc_10e12_l + age_years + male_sex
#   2. Compute full residual diagnostics (Shapiro-Wilk, Breusch-Pagan, Durbin-Watson)
#      and print a comprehensive console comparison of:
#      - Standard OLS (Raw)
#      - Log-transformed OLS: ln(Y + 1) and log10(Y + 0.001)
#      - Square-root OLS: sqrt(Y)
#      - Robust Regression (MASS::rlm Huber M-estimation)
#   3. Compute full pairwise Spearman's rank correlation coefficients (rho),
#      exact p-values, and 4-decimal Benjamini-Hochberg FDR q-values (Table S4).
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(broom)
  library(Hmisc)
  library(writexl)
  library(here)
  library(lmtest)
  library(MASS)
})

has_sfsmisc <- requireNamespace("sfsmisc", quietly = TRUE)

df_imp            <- readRDS(here::here("data", "processed", "df_imp_filtered.rds"))
master_label_dict <- readRDS(here::here("data", "processed", "master_label_dict.rds"))
df_model          <- df_imp %>% dplyr::select(-any_of("study_group"))

get_pub_label <- function(code) {
  ifelse(code %in% names(master_label_dict), master_label_dict[[code]], code)
}

# 1. Multivariable Linear Regression (4 IHC Endpoints x 5 Predictors) ----------
lin_model_gpc_endoteliy <- lm(
  glypican1_endothelium ~ blood_urea_mmol_l + serum_creatinine_umol_l + rbc_10e12_l + age_years + male_sex,
  data = df_model
)
lin_model_gpc_stinka <- lm(
  glypican1_vascular_wall ~ blood_urea_mmol_l + serum_creatinine_umol_l + rbc_10e12_l + age_years + male_sex,
  data = df_model
)
lin_model_ve_arteriya <- lm(
  ve_cadherin_artery ~ blood_urea_mmol_l + serum_creatinine_umol_l + rbc_10e12_l + age_years + male_sex,
  data = df_model
)
lin_model_ve_arteriola <- lm(
  ve_cadherin_arteriole ~ blood_urea_mmol_l + serum_creatinine_umol_l + rbc_10e12_l + age_years + male_sex,
  data = df_model
)

predictor_clean_map <- c(
  "(Intercept)"             = "Intercept",
  "blood_urea_mmol_l"       = "Blood urea, mmol/L",
  "serum_creatinine_umol_l" = "Serum creatinine, µmol/L",
  "rbc_10e12_l"             = "Red blood cell count, ×10¹²/L",
  "age_years"               = "Age, years",
  "male_sex1"               = "Male sex",
  "male_sex"                = "Male sex"
)

format_lm <- function(model, model_label) {
  gl   <- glance(model)
  sw_p <- shapiro.test(residuals(model))$p.value
  bp_p <- as.numeric(lmtest::bptest(model)$p.value)
  dw_p <- as.numeric(lmtest::dwtest(model)$p.value)
  
  tidy(model, conf.int = TRUE) %>%
    mutate(
      Dependent_Marker = model_label,
      Predictor        = ifelse(term %in% names(predictor_clean_map), predictor_clean_map[term], term),
      Beta_Estimate    = sprintf("%.4f", estimate),
      Std_Error        = sprintf("%.4f", std.error),
      CI_95            = sprintf("[%.4f; %.4f]", conf.low, conf.high),
      t_statistic      = sprintf("%.3f", statistic),
      P_value          = if_else(p.value < 0.001, "<0.001", sprintf("%.3f", p.value)),
      Model_R2         = sprintf("%.3f", gl$r.squared),
      Model_Adj_R2     = sprintf("%.3f", gl$adj.r.squared),
      Model_F_Pval     = if_else(gl$p.value < 0.001, "<0.001", sprintf("%.3f", gl$p.value)),
      Shapiro_Wilk_P   = sprintf("%.3f", sw_p),
      Breusch_Pagan_P  = sprintf("%.3f", bp_p),
      Durbin_Watson_P  = sprintf("%.3f", dw_p)
    ) %>%
    dplyr::select(
      Dependent_Marker, Predictor, Beta_Estimate, Std_Error,
      CI_95, t_statistic, P_value, Model_R2, Model_Adj_R2, Model_F_Pval,
      Shapiro_Wilk_P, Breusch_Pagan_P, Durbin_Watson_P
    )
}

lm_results <- bind_rows(
  format_lm(lin_model_gpc_endoteliy, "Glypican-1 Endothelium"),
  format_lm(lin_model_gpc_stinka, "Glypican-1 Vascular Wall"),
  format_lm(lin_model_ve_arteriya, "VE-Cadherin Artery"),
  format_lm(lin_model_ve_arteriola, "VE-Cadherin Arteriole")
)

# 2. Console Text Summary Printer for Manuscript Updates -----------------------
cat("\n==============================================================================\n")
cat("UPDATED MULTIVARIABLE OLS LINEAR REGRESSION SUMMARY (WITH MALE SEX)\n")
cat("Formula: Marker ~ blood_urea_mmol_l + serum_creatinine_umol_l + rbc_10e12_l + age_years + male_sex\n")
cat("==============================================================================\n")

for (m_name in unique(lm_results$Dependent_Marker)) {
  sub_df <- lm_results %>% filter(Dependent_Marker == m_name)
  cat(sprintf("\n--- %s (R2 = %s, Adj R2 = %s, F p = %s | SW p = %s, BP p = %s, DW p = %s) ---\n",
              m_name, sub_df$Model_R2[1], sub_df$Model_Adj_R2[1], sub_df$Model_F_Pval[1],
              sub_df$Shapiro_Wilk_P[1], sub_df$Breusch_Pagan_P[1], sub_df$Durbin_Watson_P[1]))
  for (i in seq_len(nrow(sub_df))) {
    r <- sub_df[i, ]
    cat(sprintf("  * %-32s: Beta = %s, SE = %s, 95%% CI %s, t = %s, p = %s\n",
                r$Predictor, r$Beta_Estimate, r$Std_Error, r$CI_95, r$t_statistic, r$P_value))
  }
}

# ==============================================================================
# 2B. CONSOLE COMPARISON: STANDARD OLS vs LOG-TRANSFORMATION vs ROBUST RLM
# ==============================================================================
cat("\n\n==============================================================================\n")
cat("SENSITIVITY ANALYSIS: LOG-TRANSFORMATIONS & ROBUST REGRESSION (MASS::rlm)\n")
cat("==============================================================================\n")

endpoints_list <- list(
  "Glypican-1 Endothelium"   = "glypican1_endothelium",
  "Glypican-1 Vascular Wall" = "glypican1_vascular_wall",
  "VE-Cadherin Artery"       = "ve_cadherin_artery",
  "VE-Cadherin Arteriole"    = "ve_cadherin_arteriole"
)

rhs_formula <- "blood_urea_mmol_l + serum_creatinine_umol_l + rbc_10e12_l + age_years + male_sex"

for (ep_label in names(endpoints_list)) {
  y_var <- endpoints_list[[ep_label]]
  
  # Fit 4 parametric transformations + 1 Robust Regression (Huber M-estimator)
  m_raw   <- lm(as.formula(paste(y_var, "~", rhs_formula)), data = df_model)
  m_log1p <- lm(as.formula(paste0("log1p(", y_var, ") ~ ", rhs_formula)), data = df_model)
  m_log10 <- lm(as.formula(paste0("log10(", y_var, " + 0.001) ~ ", rhs_formula)), data = df_model)
  m_sqrt  <- lm(as.formula(paste0("sqrt(", y_var, ") ~ ", rhs_formula)), data = df_model)
  m_rlm   <- MASS::rlm(as.formula(paste(y_var, "~", rhs_formula)), data = df_model, maxit = 100)
  
  extract_diag <- function(m, label_str) {
    gl <- glance(m)
    sw <- shapiro.test(residuals(m))$p.value
    bp <- as.numeric(lmtest::bptest(m)$p.value)
    dw <- as.numeric(lmtest::dwtest(m)$p.value)
    data.frame(
      Model_Type   = label_str,
      R2           = sprintf("%.3f", gl$r.squared),
      Adj_R2       = sprintf("%.3f", gl$adj.r.squared),
      F_pval       = ifelse(gl$p.value < 0.001, "<0.001", sprintf("%.3f", gl$p.value)),
      Shapiro_W_p  = sprintf("%.4f", sw),
      Normality_OK = ifelse(sw >= 0.05, "PASS (>=0.05)", "FAIL (<0.05)"),
      BP_p         = sprintf("%.3f", bp),
      DW_p         = sprintf("%.3f", dw),
      stringsAsFactors = FALSE
    )
  }
  
  cat(sprintf("\n>>> ENDPOINT: %s (%s) <<<\n", toupper(ep_label), y_var))
  cat("\n[1] ДІАГНОСТИКА ЗАЛИШКІВ (Чи виправляє трансформація Shapiro-Wilk та Durbin-Watson?):\n")
  diag_comp_df <- bind_rows(
    extract_diag(m_raw,   "1. Raw OLS (Untransformed)"),
    extract_diag(m_log1p, "2. Log1p OLS [ln(Y + 1)]"),
    extract_diag(m_log10, "3. Log10 OLS [log10(Y + 0.001)]"),
    extract_diag(m_sqrt,  "4. Sqrt OLS  [sqrt(Y)]")
  )
  print(diag_comp_df, row.names = FALSE)
  
  # Compare Predictor P-values and Betas across models
  c_raw   <- summary(m_raw)$coefficients
  c_log1p <- summary(m_log1p)$coefficients
  c_log10 <- summary(m_log10)$coefficients
  c_sqrt  <- summary(m_sqrt)$coefficients
  c_rlm   <- summary(m_rlm)$coefficients
  
  df_resid <- nrow(df_model) - nrow(c_rlm)
  rlm_pvals <- sapply(seq_len(nrow(c_rlm)), function(i) {
    term_name <- rownames(c_rlm)[i]
    if (has_sfsmisc && term_name != "(Intercept)") {
      tryCatch(
        sfsmisc::f.robftest(m_rlm, var = term_name)$p.value,
        error = function(e) 2 * (1 - pt(abs(c_rlm[i, "t value"]), df = df_resid))
      )
    } else {
      2 * (1 - pt(abs(c_rlm[i, "t value"]), df = df_resid))
    }
  })
  
  pred_comp_df <- data.frame(
    Predictor   = ifelse(rownames(c_raw) %in% names(predictor_clean_map),
                         predictor_clean_map[rownames(c_raw)], rownames(c_raw)),
    OLS_Beta    = sprintf("%.4f", c_raw[, "Estimate"]),
    OLS_p       = sprintf("%.4f", c_raw[, "Pr(>|t|)"]),
    Log1p_p     = sprintf("%.4f", c_log1p[, "Pr(>|t|)"]),
    Log10_p     = sprintf("%.4f", c_log10[, "Pr(>|t|)"]),
    Sqrt_p      = sprintf("%.4f", c_sqrt[, "Pr(>|t|)"]),
    Robust_Beta = sprintf("%.4f", c_rlm[, "Value"]),
    Robust_SE   = sprintf("%.4f", c_rlm[, "Std. Error"]),
    Robust_p    = sprintf("%.4f", rlm_pvals),
    stringsAsFactors = FALSE
  )
  
  cat("\n[2] ПОРІВНЯННЯ КОЕФІЦІЄНТІВ ТА P-VALUES (OLS vs LOG vs SQRT vs ROBUST RLM):\n")
  print(pred_comp_df, row.names = FALSE)
  cat("------------------------------------------------------------------------------\n")
}

# 3. Pairwise Spearman's Rank Correlation Matrix (Table S4) --------------------
res_cor <- rcorr(as.matrix(df_model %>% select_if(is.numeric)), type = "spearman")

flattenCorrMatrix <- function(cormat, pmat) {
  ut <- upper.tri(cormat)
  data.frame(
    Variable_1_Code = rownames(cormat)[row(cormat)[ut]],
    Variable_2_Code = rownames(cormat)[col(cormat)[ut]],
    Spearman_Rho_Num = cormat[ut],
    Raw_P_Num = pmat[ut],
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

cor_flat <- flattenCorrMatrix(res_cor$r, res_cor$P) %>%
  mutate(
    Variable_1 = sapply(Variable_1_Code, get_pub_label),
    Variable_2 = sapply(Variable_2_Code, get_pub_label),
    Spearman_Rho = sprintf("%.4f", Spearman_Rho_Num),
    Raw_P_value = sprintf("%.6f", Raw_P_Num),
    FDR_q_num = p.adjust(Raw_P_Num, method = "BH"),
    FDR_q_value = if_else(round(FDR_q_num, 4) == 0, "<0.0001", sprintf("%.4f", FDR_q_num)),
    Significant_P05 = if_else(Raw_P_Num < 0.05, "Yes", "No"),
    Formatted_P_value = if_else(Raw_P_Num < 0.001, "<0.001", sprintf("%.3f", Raw_P_Num))
  ) %>%
  arrange(Raw_P_Num) %>%
  dplyr::select(
    Variable_1, Variable_2, Spearman_Rho, Raw_P_value,
    FDR_q_value, Significant_P05, Formatted_P_value
  )

# 4. Save Processed Objects ----------------------------------------------------
saveRDS(lm_results, here::here("data", "processed", "lm_results.rds"))
saveRDS(cor_flat, here::here("data", "processed", "cor_flat.rds"))
saveRDS(res_cor, here::here("data", "processed", "res_cor_matrix.rds"))

if (!dir.exists(here::here("outputs", "tables"))) dir.create(here::here("outputs", "tables"), recursive = TRUE)
write_xlsx(
  list(
    "Table_S3_Linear_Models" = lm_results,
    "Table_S4_Spearman_Matrix" = cor_flat
  ),
  here::here("outputs", "tables", "02_Regression_and_Correlations.xlsx")
)
message("Script 02 completed successfully.")