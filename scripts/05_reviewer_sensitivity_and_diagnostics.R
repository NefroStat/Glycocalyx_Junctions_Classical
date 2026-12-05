# ==============================================================================
# SCRIPT 05 (FINAL): PEER-REVIEW SENSITIVITY SUITE, UPDATED TABLE S3 &
#                    PUBLICATION-GRADE MICE DIAGNOSTICS (FIG. S2)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readxl)
  library(mice)
  library(MASS)
  library(Hmisc)
  library(lmtest)
  library(ggplot2)
  library(openxlsx)
  library(here)
})

# 1. Load Raw & Saved Primary Objects ------------------------------------------
raw_data_path <- here::here("data", "raw", "dataset_ideal.xlsx")
if (!file.exists(raw_data_path)) stop("Raw dataset not found at: ", raw_data_path)

dataset_ideal <- read_excel(raw_data_path)
df_imp_full   <- readRDS(here::here("data", "processed", "df_imp_full.rds"))
df_imp_filt   <- readRDS(here::here("data", "processed", "df_imp_filtered.rds"))
n_total       <- nrow(dataset_ideal)
missing_pct   <- round((sapply(dataset_ideal, function(x) sum(is.na(x))) / n_total) * 100, 1)

col_rename_map <- c(
  "stat_ch" = "male_sex", "vik" = "age_years",
  "arterialna_gipertenziya" = "arterial_hypertension",
  "osnovne_zakhvoryuvannya" = "primary_diagnosis",
  "khkhn" = "chronic_kidney_disease",
  "infarkt_kardioskleroz" = "mi_cardiosclerosis",
  "tsukrovyi_diabet" = "type2_diabetes", "ozhyrinnya" = "obesity",
  "ve_cadh_arteriya" = "ve_cadherin_artery",
  "ve_cadh_arteriola" = "ve_cadherin_arteriole",
  "gpc_1_stinka" = "glypican1_vascular_wall",
  "gpc_1_stadiya" = "glypican1_degradation_stage",
  "gpc_1_endoteliy" = "glypican1_endothelium",
  "stadiya" = "overall_remodeling_stage",
  "neovaskulyaryzatsiya" = "microvascular_neovascularization",
  "kaltsynaty" = "vascular_calcification",
  "nekroz" = "myocardial_vascular_necrosis",
  "zapalennya" = "perivascular_inflammation",
  "grupa" = "study_group", "stinka_lsh" = "lv_wall_thickness_cm",
  "zagalnyi_bilirubin" = "total_bilirubin_umol_l",
  "zagalnyi_bilok" = "total_protein_g_l",
  "kreatynin" = "serum_creatinine_umol_l",
  "sechovyna" = "blood_urea_mmol_l", "ast" = "ast_u_l",
  "wbc" = "wbc_10e9_l", "rbc" = "rbc_10e12_l",
  "hgb" = "hemoglobin_g_l", "plt" = "platelets_10e9_l"
)

# Journal-standard labels for MICE diagnostic plots (8 continuous lab markers)
lab_pub_labels <- c(
  "rbc"                = "RBC Count (×10¹²/L)",
  "hgb"                = "Hemoglobin (g/L)",
  "wbc"                = "WBC Count (×10⁹/L)",
  "plt"                = "Platelet Count (×10⁹/L)",
  "kreatynin"          = "Serum Creatinine (µmol/L)",
  "sechovyna"          = "Blood Urea (mmol/L)",
  "zagalnyi_bilirubin" = "Total Bilirubin (µmol/L)",
  "ast"                = "AST (U/L)"
)
lab_orig_order <- names(lab_pub_labels)

rename_en <- function(df) {
  cn <- names(df)
  for (i in seq_along(cn)) {
    if (cn[i] %in% names(col_rename_map)) cn[i] <- col_rename_map[[cn[i]]]
  }
  names(df) <- cn
  if ("study_group" %in% names(df)) {
    df$study_group <- as.factor(df$study_group)
    levels(df$study_group) <- gsub("Гіпертрофія", "Hypertrophy", levels(df$study_group))
    levels(df$study_group) <- gsub("Без гіпертрофії", "No Hypertrophy", levels(df$study_group))
  }
  df
}

cols_to_keep <- names(missing_pct[missing_pct <= 30])
df_filt_raw  <- dataset_ideal %>%
  dplyr::select(all_of(cols_to_keep)) %>%
  dplyr::select(-any_of(c("id", "grupa")))

cat_vars_filt <- intersect(
  c("stat_ch", "arterialna_gipertenziya", "osnovne_zakhvoryuvannya",
    "khkhn", "infarkt_kardioskleroz", "tsukrovyi_diabet", "ozhyrinnya",
    "neovaskulyaryzatsiya", "kaltsynaty", "nekroz", "zapalennya"),
  names(df_filt_raw)
)
df_filt_raw <- df_filt_raw %>% mutate(across(all_of(cat_vars_filt), as.factor))

df_obs_en <- rename_en(dataset_ideal)
df_obs_en$male_sex <- as.factor(df_obs_en$male_sex)

fmt_med_iqr <- function(x) {
  sprintf("%.2f [%.2f; %.2f]", median(x, na.rm = TRUE),
          quantile(x, 0.25, na.rm = TRUE), quantile(x, 0.75, na.rm = TRUE))
}

# 2. MICE Imputations (m = 5, m = 30, m = 50) ----------------------------------
set.seed(123); imp_m5  <- mice(df_filt_raw, m = 5,  maxit = 5,  method = "pmm", printFlag = FALSE)
set.seed(123); imp_m30 <- mice(df_filt_raw, m = 30, maxit = 20, method = "pmm", printFlag = FALSE)
set.seed(123); imp_m50 <- mice(df_filt_raw, m = 50, maxit = 20, method = "pmm", printFlag = FALSE)

get_completed_en <- function(mids_obj, idx) rename_en(complete(mids_obj, idx))

# 3. JOURNAL-STANDARD MICE DIAGNOSTIC FIGURE (Supplementary Fig. S2) -----------
supp_dir <- here::here("outputs", "supplementary")
if (!dir.exists(supp_dir)) dir.create(supp_dir, recursive = TRUE)

theme_supp <- function(base_size = 10) {
  theme_classic(base_size = base_size) +
    theme(
      strip.background = element_rect(fill = "#F0F4F8", color = "black", linewidth = 0.5),
      strip.text       = element_text(face = "bold", size = base_size - 0.5, color = "black"),
      axis.title       = element_text(face = "bold", size = base_size, color = "black"),
      axis.text        = element_text(color = "black", size = base_size - 1.5),
      panel.border     = element_rect(color = "grey40", fill = NA, linewidth = 0.4),
      panel.grid.major = element_line(color = "grey92", linewidth = 0.25),
      legend.position  = "bottom",
      legend.title     = element_blank(),
      legend.text      = element_text(size = base_size - 0.5, face = "bold"),
      plot.title       = element_text(face = "bold", size = base_size + 1.5, hjust = 0),
      plot.subtitle    = element_text(size = base_size - 1, color = "grey30", hjust = 0),
      plot.margin      = margin(t = 8, r = 10, b = 8, l = 8, unit = "pt")
    )
}

# 3A. Panel A: Convergence Trace Plots (Mean & SD across 20 iterations, m = 30)
trace_list <- list()
for (v in lab_orig_order) {
  cm <- imp_m30$chainMean[v, , ]
  cv <- sqrt(imp_m30$chainVar[v, , ])
  df_m <- as.data.frame(as.table(cm)) %>%
    rename(Iteration = Var1, Chain = Var2, Value = Freq) %>%
    mutate(Metric = "Imputed Mean", Variable = lab_pub_labels[[v]])
  df_s <- as.data.frame(as.table(cv)) %>%
    rename(Iteration = Var1, Chain = Var2, Value = Freq) %>%
    mutate(Metric = "Imputed SD", Variable = lab_pub_labels[[v]])
  trace_list[[v]] <- bind_rows(df_m, df_s)
}
trace_df <- bind_rows(trace_list) %>%
  mutate(
    Iteration = as.integer(as.character(Iteration)),
    Variable  = factor(Variable, levels = unname(lab_pub_labels)),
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
  theme_supp(base_size = 9.5) +
  theme(
    legend.position = "none",
    strip.text.y    = element_text(angle = 0, hjust = 0, size = 8.5)
  )

# 3B. Panel B: Observed vs. Imputed Density Overlays (clipped to non-negative X)
dens_list <- list()
for (v in lab_orig_order) {
  obs_v <- na.omit(df_filt_raw[[v]])
  df_o  <- data.frame(
    Value = obs_v, Source = "Observed", Imputation = "0",
    Variable = lab_pub_labels[[v]], stringsAsFactors = FALSE
  )
  imp_mat <- imp_m30$imp[[v]]
  df_i <- bind_rows(lapply(seq_len(ncol(imp_mat)), function(k) {
    data.frame(
      Value = as.numeric(imp_mat[, k]), Source = "Imputed (m = 30)",
      Imputation = as.character(k), Variable = lab_pub_labels[[v]],
      stringsAsFactors = FALSE
    )
  }))
  dens_list[[v]] <- bind_rows(df_o, df_i)
}
dens_df <- bind_rows(dens_list) %>%
  mutate(Variable = factor(Variable, levels = unname(lab_pub_labels)))

p_density <- ggplot() +
  geom_density(
    data = dens_df %>% filter(Source == "Imputed (m = 30)"),
    aes(x = Value, group = Imputation, color = "Imputed datasets (m = 30)"),
    linewidth = 0.35, alpha = 0.45, bounds = c(0, Inf)
  ) +
  geom_density(
    data = dens_df %>% filter(Source == "Observed"),
    aes(x = Value, color = "Observed data"),
    linewidth = 1.15, bounds = c(0, Inf)
  ) +
  facet_wrap(~ Variable, scales = "free", ncol = 4) +
  scale_color_manual(
    values = c("Observed data" = "#0072B2", "Imputed datasets (m = 30)" = "#D55E00")
  ) +
  labs(
    title    = "B. Distributional Fidelity: Observed vs. MICE PMM Imputed Values (m = 30)",
    subtitle = "Kernel density estimates bounded to non-negative physiological domains [0, ∞).",
    x        = "Laboratory Value",
    y        = "Kernel Density"
  ) +
  theme_supp(base_size = 10)

# Export 2-page Vector PDF + 600 DPI TIFF panels
pdf(file.path(supp_dir, "Supplementary_Fig_S2_MICE_Diagnostics.pdf"), width = 10, height = 11.5)
print(p_trace)
print(p_density)
dev.off()

ggsave(file.path(supp_dir, "Supplementary_Fig_S2A_MICE_Traceplots.tiff"),
       p_trace, width = 10, height = 11.5, dpi = 600, compression = "lzw")
ggsave(file.path(supp_dir, "Supplementary_Fig_S2B_MICE_Densities.tiff"),
       p_density, width = 11, height = 6.2, dpi = 600, compression = "lzw")

# 4. Table 1 Audit: Observed vs. Primary Manuscript Table 1 (df_imp_full) ------
lab_vars_8 <- c("wbc_10e9_l", "rbc_10e12_l", "hemoglobin_g_l", "platelets_10e9_l",
                "serum_creatinine_umol_l", "blood_urea_mmol_l", "total_bilirubin_umol_l", "ast_u_l")

table1_audit <- bind_rows(lapply(lab_vars_8, function(v) {
  o1 <- na.omit(df_obs_en[[v]][df_obs_en$study_group == "Hypertrophy"])
  o2 <- na.omit(df_obs_en[[v]][df_obs_en$study_group == "No Hypertrophy"])
  i1 <- df_imp_full[[v]][df_imp_full$study_group == "Hypertrophy"]
  i2 <- df_imp_full[[v]][df_imp_full$study_group == "No Hypertrophy"]
  data.frame(
    Variable = v,
    Observed_N_Hyp = length(o1), Observed_N_NoHyp = length(o2),
    Observed_Hyp_MedIQR = fmt_med_iqr(o1), Observed_NoHyp_MedIQR = fmt_med_iqr(o2),
    Observed_P = sprintf("%.3f", suppressWarnings(wilcox.test(o1, o2, exact = FALSE)$p.value)),
    Table1_Imputed_Hyp_MedIQR = fmt_med_iqr(i1), Table1_Imputed_NoHyp_MedIQR = fmt_med_iqr(i2),
    Table1_Imputed_P = sprintf("%.3f", suppressWarnings(wilcox.test(i1, i2, exact = FALSE)$p.value)),
    stringsAsFactors = FALSE
  )
}))

# 5. MICE Quality (KS Tests) & Predictor Matrix --------------------------------
mice_diag_table <- bind_rows(lapply(lab_orig_order, function(v_orig) {
  v_en     <- col_rename_map[[v_orig]]
  obs_vals <- na.omit(df_filt_raw[[v_orig]])
  imp_vals <- as.numeric(as.matrix(imp_m30$imp[[v_orig]]))
  data.frame(
    Variable = lab_pub_labels[[v_orig]], Variable_Code = v_en,
    Observed_N = length(obs_vals), Missing_N = sum(is.na(df_filt_raw[[v_orig]])),
    Missing_Pct = sprintf("%.1f%%", 100 * mean(is.na(df_filt_raw[[v_orig]]))),
    Observed_Med_IQR = fmt_med_iqr(obs_vals), Imputed_m30_Med_IQR = fmt_med_iqr(imp_vals),
    KS_Test_P = sprintf("%.3f", suppressWarnings(ks.test(obs_vals, imp_vals)$p.value)),
    stringsAsFactors = FALSE
  )
}))

pred_mat <- imp_m30$predictorMatrix
en_names_pred <- sapply(colnames(pred_mat), function(x) ifelse(x %in% names(col_rename_map), col_rename_map[[x]], x))
colnames(pred_mat) <- rownames(pred_mat) <- en_names_pred
pred_mat_df <- cbind(Target_Variable = rownames(pred_mat), as.data.frame(pred_mat))

# 6. OLS Rubin's Rules Sensitivity (Row 1 = Exact Table 4 Model) & Diagnostics -
endpoints <- list(
  "Endothelial GPC-1"      = "glypican1_endothelium",
  "Vascular Wall GPC-1"    = "glypican1_vascular_wall",
  "Arterial VE-Cadherin"   = "ve_cadherin_artery",
  "Arteriolar VE-Cadherin" = "ve_cadherin_arteriole"
)
rhs_en <- "blood_urea_mmol_l + serum_creatinine_umol_l + rbc_10e12_l + age_years + male_sex"

run_pooled_ols <- function(mids_obj, ep_label, y_en, method_label) {
  fits   <- lapply(seq_len(mids_obj$m), function(k) lm(as.formula(paste(y_en, "~", rhs_en)), data = get_completed_en(mids_obj, k)))
  pooled <- mice::pool(fits)
  s_pool <- summary(pooled, conf.int = TRUE)
  ci_lo  <- intersect(c("2.5 %", "conf.low"), names(s_pool))[1]
  ci_hi  <- intersect(c("97.5 %", "conf.high"), names(s_pool))[1]
  r2_mat <- mice::pool.r.squared(as.mira(fits))
  data.frame(
    Endpoint = ep_label, Method = method_label, Predictor = as.character(s_pool$term),
    Beta = sprintf("%.4f", s_pool$estimate), SE = sprintf("%.4f", s_pool$std.error),
    CI_95 = sprintf("[%.4f; %.4f]", s_pool[[ci_lo]], s_pool[[ci_hi]]),
    t_stat = sprintf("%.3f", s_pool$statistic), df = sprintf("%.1f", s_pool$df),
    P_value = ifelse(s_pool$p.value < 0.001, "<0.001", sprintf("%.4f", s_pool$p.value)),
    FMI = sprintf("%.3f", pooled$pooled$fmi), Pooled_R2 = sprintf("%.3f", r2_mat[1, "est"]),
    stringsAsFactors = FALSE
  )
}

run_single_ols <- function(df_in, ep_label, y_en, method_label) {
  fit <- lm(as.formula(paste(y_en, "~", rhs_en)), data = df_in)
  s <- summary(fit); ci <- confint(fit)
  data.frame(
    Endpoint = ep_label, Method = method_label, Predictor = rownames(s$coefficients),
    Beta = sprintf("%.4f", s$coefficients[, "Estimate"]), SE = sprintf("%.4f", s$coefficients[, "Std. Error"]),
    CI_95 = sprintf("[%.4f; %.4f]", ci[, 1], ci[, 2]),
    t_stat = sprintf("%.3f", s$coefficients[, "t value"]), df = sprintf("%.1f", s$df[2]),
    P_value = ifelse(s$coefficients[, "Pr(>|t|)"] < 0.001, "<0.001", sprintf("%.4f", s$coefficients[, "Pr(>|t|)"])),
    FMI = "NA", Pooled_R2 = sprintf("%.3f", s$r.squared),
    stringsAsFactors = FALSE
  )
}

ols_sensitivity <- bind_rows(lapply(names(endpoints), function(ep) {
  y_en <- endpoints[[ep]]
  cc_n <- sum(complete.cases(df_obs_en[, c(y_en, "blood_urea_mmol_l", "serum_creatinine_umol_l", "rbc_10e12_l", "age_years", "male_sex")]))
  bind_rows(
    run_single_ols(df_imp_filt, ep, y_en, "1. Primary Manuscript OLS (Table 4)"),
    run_pooled_ols(imp_m5,      ep, y_en, "2. Rubin's Rules Pooled (m=5, maxit=5)"),
    run_pooled_ols(imp_m30,     ep, y_en, "3. Rubin's Rules Pooled (m=30, maxit=20)"),
    run_pooled_ols(imp_m50,     ep, y_en, "4. Rubin's Rules Pooled (m=50, maxit=20)"),
    run_single_ols(df_obs_en,   ep, y_en, sprintf("5. Complete-Case Unimputed (n=%d)", cc_n))
  )
}))

ols_diagnostics_df <- bind_rows(lapply(names(endpoints), function(ep) {
  y_en <- endpoints[[ep]]
  m    <- lm(as.formula(paste(y_en, "~", rhs_en)), data = df_imp_filt)
  sw   <- shapiro.test(residuals(m))
  bp   <- lmtest::bptest(m)
  X    <- model.matrix(m)[, -1]
  vifs <- sapply(seq_len(ncol(X)), function(j) 1 / (1 - summary(lm(X[, j] ~ X[, -j]))$r.squared))
  data.frame(
    Endpoint = ep,
    Shapiro_Wilk_W = sprintf("%.3f", sw$statistic), Shapiro_Wilk_P = sprintf("%.3f", sw$p.value),
    Breusch_Pagan_BP = sprintf("%.3f", bp$statistic), BP_df = as.integer(bp$parameter),
    Breusch_Pagan_P = sprintf("%.3f", bp$p.value),
    Max_VIF = sprintf("%.2f", max(vifs)),
    Max_Cooks_D = sprintf("%.3f", max(cooks.distance(m))),
    Max_Leverage_Hat = sprintf("%.3f", max(hatvalues(m))),
    stringsAsFactors = FALSE
  )
}))

# 7. Spearman Correlations: Exact 14 Continuous Vars (91 pairs, matching Table S4)
cont_14 <- c(
  "age_years", "lv_wall_thickness_cm",
  "glypican1_endothelium", "glypican1_vascular_wall",
  "ve_cadherin_artery", "ve_cadherin_arteriole",
  "wbc_10e9_l", "rbc_10e12_l", "hemoglobin_g_l", "platelets_10e9_l",
  "serum_creatinine_umol_l", "blood_urea_mmol_l", "total_bilirubin_umol_l", "ast_u_l"
)
res_obs_cor <- Hmisc::rcorr(as.matrix(df_obs_en[, cont_14]), type = "spearman")
ut <- upper.tri(res_obs_cor$r)

cor_obs_df <- data.frame(
  Var1 = rownames(res_obs_cor$r)[row(res_obs_cor$r)[ut]],
  Var2 = colnames(res_obs_cor$r)[col(res_obs_cor$r)[ut]],
  Obs_N = res_obs_cor$n[ut], Obs_Rho = res_obs_cor$r[ut], Obs_P = res_obs_cor$P[ut],
  stringsAsFactors = FALSE
) %>% mutate(Obs_FDR_q = p.adjust(Obs_P, method = "BH"))

m_cor <- imp_m30$m
z_mat <- matrix(NA_real_, nrow = nrow(cor_obs_df), ncol = m_cor)
for (k in seq_len(m_cor)) {
  rk <- cor(get_completed_en(imp_m30, k)[, cont_14], method = "spearman")
  z_mat[, k] <- atanh(pmax(pmin(rk[ut], 0.999999), -0.999999))
}
z_bar   <- rowMeans(z_mat)
B_var   <- apply(z_mat, 1, stats::var)
U_bar   <- 1.06 / (n_total - 3)
SE_z    <- sqrt(U_bar + (1 + 1 / m_cor) * B_var)
r_ratio <- ((1 + 1 / m_cor) * B_var) / U_bar
df_cor  <- ifelse(r_ratio < 1e-8, 1e6, (m_cor - 1) * (1 + 1 / r_ratio)^2)
p_pool  <- 2 * pt(abs(z_bar / SE_z), df = df_cor, lower.tail = FALSE)

cor_comp_df <- cor_obs_df %>%
  mutate(Pooled30_Rho = tanh(z_bar), Pooled30_P = p_pool, Pooled30_FDR_q = p.adjust(p_pool, method = "BH")) %>%
  arrange(Pooled30_P) %>%
  mutate(across(c(Obs_Rho, Pooled30_Rho), ~ sprintf("%.4f", .x)),
         across(c(Obs_P, Obs_FDR_q, Pooled30_P, Pooled30_FDR_q), ~ ifelse(.x < 0.0001, "<0.0001", sprintf("%.4f", .x))))

# 8. Ordinal Logistic Regression (MASS::polr) for Arteriolar VE-Cadherin -------
pool_polr <- function(mids_obj, label_str) {
  m_val <- mids_obj$m
  pred_names <- c("blood_urea_mmol_l", "serum_creatinine_umol_l", "rbc_10e12_l", "age_years", "male_sex1")
  Q_mat <- U_mat <- matrix(NA_real_, nrow = m_val, ncol = length(pred_names))
  for (k in seq_len(m_val)) {
    dk <- get_completed_en(mids_obj, k); dk$ve_ord <- as.ordered(dk$ve_cadherin_arteriole)
    fit_k <- MASS::polr(ve_ord ~ blood_urea_mmol_l + serum_creatinine_umol_l + rbc_10e12_l + age_years + male_sex, data = dk, Hess = TRUE)
    Q_mat[k, ] <- coef(fit_k)[pred_names]; U_mat[k, ] <- diag(vcov(fit_k))[pred_names]
  }
  Q_bar <- colMeans(Q_mat); U_bar <- colMeans(U_mat); B_var <- apply(Q_mat, 2, stats::var)
  SE <- sqrt(U_bar + (1 + 1 / m_val) * B_var); t_val <- Q_bar / SE
  r_rat <- ((1 + 1 / m_val) * B_var) / U_bar
  df_v  <- ifelse(r_rat < 1e-8, 1e6, (m_val - 1) * (1 + 1 / r_rat)^2)
  data.frame(
    Model = label_str, Predictor = pred_names, LogOdds_B = sprintf("%.4f", Q_bar),
    SE = sprintf("%.4f", SE), OR = sprintf("%.3f", exp(Q_bar)),
    OR_95_CI = sprintf("[%.3f; %.3f]", exp(Q_bar - 1.96 * SE), exp(Q_bar + 1.96 * SE)),
    t_stat = sprintf("%.3f", t_val), P_value = sprintf("%.4f", 2 * pt(abs(t_val), df = df_v, lower.tail = FALSE)),
    stringsAsFactors = FALSE
  )
}

df_obs_ord <- df_obs_en %>% dplyr::select(ve_cadherin_arteriole, blood_urea_mmol_l, serum_creatinine_umol_l, rbc_10e12_l, age_years, male_sex) %>% na.omit()
df_obs_ord$ve_ord <- as.ordered(df_obs_ord$ve_cadherin_arteriole)
fit_ord_cc <- MASS::polr(ve_ord ~ blood_urea_mmol_l + serum_creatinine_umol_l + rbc_10e12_l + age_years + male_sex, data = df_obs_ord, Hess = TRUE)
cc_coef <- coef(fit_ord_cc); cc_se <- sqrt(diag(vcov(fit_ord_cc))[names(cc_coef)]); cc_t <- cc_coef / cc_se

ordinal_sensitivity <- bind_rows(
  pool_polr(imp_m30, "Rubin's Rules Pooled Ordinal Logit (m=30, maxit=20)"),
  data.frame(
    Model = sprintf("Complete-Case Ordinal Logit (n=%d)", nrow(df_obs_ord)),
    Predictor = names(cc_coef), LogOdds_B = sprintf("%.4f", cc_coef), SE = sprintf("%.4f", cc_se),
    OR = sprintf("%.3f", exp(cc_coef)), OR_95_CI = sprintf("[%.3f; %.3f]", exp(cc_coef - 1.96 * cc_se), exp(cc_coef + 1.96 * cc_se)),
    t_stat = sprintf("%.3f", cc_t), P_value = sprintf("%.4f", 2 * pnorm(abs(cc_t), lower.tail = FALSE)),
    stringsAsFactors = FALSE
  )
)

# 9. Hodges-Lehmann Effect Sizes (fixing -0.000 -> 0.000) & Calcification ------
hl_effects_df <- bind_rows(lapply(names(endpoints), function(ep) {
  v  <- endpoints[[ep]]
  g1 <- df_imp_full[[v]][df_imp_full$study_group == "Hypertrophy"]
  g2 <- df_imp_full[[v]][df_imp_full$study_group == "No Hypertrophy"]
  wt <- suppressWarnings(wilcox.test(g1, g2, conf.int = TRUE, exact = FALSE))
  est <- ifelse(abs(wt$estimate) < 1e-9, 0, wt$estimate)
  data.frame(
    Marker = ep, HL_Median_Diff = sprintf("%.3f", est),
    CI_95 = sprintf("[%.3f; %.3f]", wt$conf.int[1], wt$conf.int[2]),
    Mann_Whitney_P = sprintf("%.3f", wt$p.value), stringsAsFactors = FALSE
  )
}))

df_imp_full$calc_any <- ifelse(df_imp_full$vascular_calcification == "0", "Absent", "Present")
calc_exploratory_df <- data.frame(
  Test = c(
    "Calcification Grade (0-2) vs. Medial GPC-1 Pattern (1-4) [3x4 Fisher]",
    "Any Calcification (1-2) vs. Medial GPC-1 Degradation (Patterns 2-4) [2x2 Fisher]",
    "Quantitative Medial GPC-1 across Calcification Grades (0-2) [Kruskal-Wallis]",
    "Quantitative Medial GPC-1: Absent vs. Any Calcification [Mann-Whitney U]"
  ),
  P_value = c(
    sprintf("%.3f", fisher.test(table(df_imp_full$vascular_calcification, df_imp_full$glypican1_degradation_stage))$p.value),
    sprintf("%.3f", fisher.test(table(df_imp_full$calc_any, df_imp_full$glypican1_degradation_stage != "1"))$p.value),
    sprintf("%.3f", kruskal.test(glypican1_vascular_wall ~ vascular_calcification, data = df_imp_full)$p.value),
    sprintf("%.3f", suppressWarnings(wilcox.test(glypican1_vascular_wall ~ calc_any, data = df_imp_full)$p.value))
  ),
  stringsAsFactors = FALSE
)

# 10. Export Sensitivity Compendium Workbook -----------------------------------
wb <- createWorkbook()
hdr_style <- createStyle(fontSize = 11, fontColour = "#FFFFFF", fgFill = "#1F4E78",
                         halign = "center", valign = "center", textDecoration = "bold")
add_sheet <- function(wb, name, df) {
  addWorksheet(wb, name)
  writeData(wb, name, df, headerStyle = hdr_style)
  setColWidths(wb, name, cols = 1:ncol(df), widths = "auto")
  freezePane(wb, name, firstRow = TRUE)
}

add_sheet(wb, "1_Table1_Obs_vs_Imp",      table1_audit)
add_sheet(wb, "2_MICE_Quality_KS",        mice_diag_table)
add_sheet(wb, "3_OLS_Rubins_Sensitivity", ols_sensitivity)
add_sheet(wb, "4_OLS_Diagnostics_VIF",    ols_diagnostics_df)
add_sheet(wb, "5_Spearman_Obs_vs_Pool30", cor_comp_df)
add_sheet(wb, "6_Ordinal_Arteriolar_VE",  ordinal_sensitivity)
add_sheet(wb, "7_Group_HL_Effect_Sizes",  hl_effects_df)
add_sheet(wb, "8_Calcification_GPC1",     calc_exploratory_df)
add_sheet(wb, "9_MICE_Predictor_Matrix",  pred_mat_df)

saveWorkbook(wb, file.path(supp_dir, "Supplementary_Sensitivity_Compendium.xlsx"), overwrite = TRUE)

# 11. Patch Table S3 in Supplementary_Material_Tables_S1_S4.xlsx (Remove DW) ---
s1_s4_path <- file.path(supp_dir, "Supplementary_Material_Tables_S1_S4.xlsx")
if (file.exists(s1_s4_path)) {
  wb_s <- loadWorkbook(s1_s4_path)
  s3_df <- read.xlsx(s1_s4_path, sheet = "Table_S3_Linear_Models", startRow = 4)
  diag_map <- setNames(
    sprintf("SW W = %s (p = %s); BP = %s (df = %d, p = %s); Max VIF = %s; Max Cook's D = %s",
            ols_diagnostics_df$Shapiro_Wilk_W, ols_diagnostics_df$Shapiro_Wilk_P,
            ols_diagnostics_df$Breusch_Pagan_BP, ols_diagnostics_df$BP_df,
            ols_diagnostics_df$Breusch_Pagan_P, ols_diagnostics_df$Max_VIF,
            ols_diagnostics_df$Max_Cooks_D),
    c("Glypican-1 Endothelium", "Glypican-1 Vascular Wall", "VE-Cadherin Artery", "VE-Cadherin Arteriole")
  )
  s3_df$Diagnostics <- diag_map[s3_df$Dependent_Marker]
  writeData(wb_s, "Table_S3_Linear_Models", s3_df, startRow = 4, startCol = 1, headerStyle = hdr_style)
  setColWidths(wb_s, "Table_S3_Linear_Models", cols = 1:ncol(s3_df), widths = "auto")
  saveWorkbook(wb_s, s1_s4_path, overwrite = TRUE)
  message("Patched Table_S3_Linear_Models in ", s1_s4_path, " (Durbin-Watson removed; W, BP, VIF, Cook's D added).")
}

message("Script 05 (FINAL) completed successfully!")