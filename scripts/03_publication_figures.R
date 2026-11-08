# ==============================================================================
# SCRIPT 03: PUBLICATION-READY VISUALIZATION SUITE (600 DPI TIFF & VECTOR PDF)
# ==============================================================================
# Purpose:
#   Generate high-resolution, journal-compliant figures using standardized
#   English snake_case variable names and Unicode axis labels:
#   - Figure 1: Baseline IHC Expression by Study Group (Panels A-D)
#   - Figure 2: Multivariable Linear Regression Forest Plot (Beta & 95% CI, with Male sex)
#   - Figure 3 (formerly Figure 4): Spearman Rank Correlation Matrix Heatmap
#   Note: The 6-panel median-stratified boxplot has been completely removed.
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(ggpubr)
  library(here)
})

df_imp_full <- readRDS(here::here("data", "processed", "df_imp_full.rds"))
lm_results  <- readRDS(here::here("data", "processed", "lm_results.rds"))
res_cor     <- readRDS(here::here("data", "processed", "res_cor_matrix.rds"))

fig_dir <- here::here("outputs", "figures")
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

theme_pub <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      axis.title = element_text(face = "bold", size = base_size, color = "black"),
      axis.text = element_text(color = "black", size = base_size - 1),
      axis.line = element_line(color = "black", linewidth = 0.6),
      axis.ticks = element_line(color = "black", linewidth = 0.6),
      legend.title = element_text(face = "bold", size = base_size - 1, color = "black"),
      legend.text = element_text(size = base_size - 1, color = "black"),
      strip.background = element_rect(fill = "grey95", color = "black", linewidth = 0.6),
      strip.text = element_text(face = "bold", size = base_size, color = "black"),
      panel.grid.major = element_line(color = "grey92", linewidth = 0.3),
      plot.margin = margin(t = 10, r = 10, b = 8, l = 10, unit = "pt")
    )
}

plot_axis_labels <- c(
  "age_years"               = "Age (years)",
  "male_sex"                = "Male sex",
  "arterial_hypertension"   = "Arterial Hypertension",
  "chronic_kidney_disease"  = "Chronic Kidney Disease",
  "mi_cardiosclerosis"      = "MI / Cardiosclerosis",
  "type2_diabetes"          = "Type 2 Diabetes Mellitus",
  "obesity"                 = "Obesity",
  "glypican1_endothelium"   = "Endothelial Glypican-1 (IHC Score)",
  "glypican1_vascular_wall" = "Vascular Wall Glypican-1 (IHC Score)",
  "ve_cadherin_artery"      = "Arterial VE-Cadherin (IHC Score)",
  "ve_cadherin_arteriole"   = "Arteriolar VE-Cadherin (IHC Score)",
  "lv_wall_thickness_cm"    = "LV Wall Thickness (cm)",
  "total_bilirubin_umol_l"  = "Total Bilirubin (µmol/L)",
  "blood_urea_mmol_l"       = "Blood Urea (mmol/L)",
  "serum_creatinine_umol_l" = "Serum Creatinine (µmol/L)",
  "rbc_10e12_l"             = "RBC Count (×10¹²/L)",
  "wbc_10e9_l"              = "WBC (×10⁹/L)",
  "hemoglobin_g_l"          = "HGB (g/L)",
  "platelets_10e9_l"        = "PLT (×10⁹/L)",
  "ast_u_l"                 = "AST (U/L)"
)

relabel_plot_vec <- function(x) {
  sapply(x, function(val) {
    if (val %in% names(plot_axis_labels)) {
      return(plot_axis_labels[[val]])
    } else {
      return(val)
    }
  })
}

# ==============================================================================
# FIGURE 1: BASELINE IHC MARKER DISTRIBUTIONS BY STUDY GROUP (PANELS A-D)
# ==============================================================================
make_group_plot <- function(data, y_col, y_title) {
  g1 <- data[[y_col]][data$study_group == "Hypertrophy"]
  g2 <- data[[y_col]][data$study_group == "No Hypertrophy"]
  pval <- suppressWarnings(wilcox.test(g1, g2, exact = FALSE)$p.value)
  p_label <- ifelse(pval < 0.001, "p < 0.001", sprintf("p = %.3f", pval))
  
  y_max <- max(data[[y_col]], na.rm = TRUE)
  y_min <- min(data[[y_col]], na.rm = TRUE)
  y_range <- ifelse(y_max == y_min, 1, y_max - y_min)
  y_pos <- y_max + 0.08 * y_range
  
  ggboxplot(
    data, x = "study_group", y = y_col,
    color = "study_group", fill = "study_group",
    palette = c("#0072B2", "#D55E00"),
    alpha = 0.25,
    width = 0.5,
    add = "jitter",
    add.params = list(size = 2.2, alpha = 0.8, width = 0.15),
    outlier.shape = NA
  ) +
    annotate(
      "text",
      x = 1.5,
      y = y_pos,
      label = p_label,
      size = 3.8,
      fontface = "bold",
      color = "black"
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    labs(x = "Study Group", y = y_title) +
    theme_pub() +
    theme(legend.position = "none")
}

p1_a <- make_group_plot(df_imp_full, "glypican1_endothelium", "Endothelial Glypican-1 (IHC Score)")
p1_b <- make_group_plot(df_imp_full, "glypican1_vascular_wall", "Vascular Wall Glypican-1 (IHC Score)")
p1_c <- make_group_plot(df_imp_full, "ve_cadherin_artery", "Arterial VE-Cadherin (IHC Score)")
p1_d <- make_group_plot(df_imp_full, "ve_cadherin_arteriole", "Arteriolar VE-Cadherin (IHC Score)")

fig1 <- ggarrange(
  p1_a, p1_b, p1_c, p1_d,
  ncol = 2, nrow = 2,
  labels = c("A", "B", "C", "D"),
  font.label = list(size = 14, color = "black", face = "bold")
)

ggsave(file.path(fig_dir, "Figure_1_Baseline_IHC_Comparisons.pdf"), fig1, width = 10, height = 8, dpi = 600, device = cairo_pdf)
ggsave(file.path(fig_dir, "Figure_1_Baseline_IHC_Comparisons.tiff"), fig1, width = 10, height = 8, dpi = 600, compression = "lzw")

# ==============================================================================
# FIGURE 2: MULTIVARIABLE LINEAR REGRESSION FOREST PLOT (WITH MALE SEX)
# ==============================================================================
lm_plot_df <- lm_results %>%
  filter(Predictor != "Intercept") %>%
  mutate(
    Beta = as.numeric(Beta_Estimate),
    SE = as.numeric(Std_Error),
    CI_Low = Beta - 1.96 * SE,
    CI_High = Beta + 1.96 * SE,
    Clean_Pred = case_when(
      Predictor == "Blood urea, mmol/L" ~ "Blood Urea (mmol/L)",
      Predictor == "Serum creatinine, µmol/L" ~ "Serum Creatinine (µmol/L)",
      Predictor == "Red blood cell count, ×10¹²/L" ~ "RBC Count (×10¹²/L)",
      Predictor == "Age, years" ~ "Age (years)",
      Predictor == "Male sex" ~ "Male sex",
      TRUE ~ Predictor
    ),
    Sig_Flag = ifelse(P_value == "<0.001" | as.numeric(P_value) < 0.05, "p < 0.05", "p ≥ 0.05")
  )

fig2 <- ggplot(lm_plot_df, aes(x = Beta, y = reorder(Clean_Pred, Beta), color = Sig_Flag)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.7) +
  geom_errorbarh(aes(xmin = CI_Low, xmax = CI_High), height = 0.22, linewidth = 0.8) +
  geom_point(size = 3.2) +
  scale_color_manual(
    values = c("p < 0.05" = "#D55E00", "p ≥ 0.05" = "#0072B2"),
    name = "Statistical Significance"
  ) +
  facet_wrap(~ Dependent_Marker, scales = "free_x", ncol = 2) +
  labs(
    x = "Unstandardized Regression Coefficient (Beta, 95% CI)",
    y = "Clinical and Biochemical Predictors"
  ) +
  theme_pub() +
  theme(legend.position = "bottom")

ggsave(file.path(fig_dir, "Figure_2_Linear_Regression_Forest.pdf"), fig2, width = 10.5, height = 6.5, dpi = 600, device = cairo_pdf)
ggsave(file.path(fig_dir, "Figure_2_Linear_Regression_Forest.tiff"), fig2, width = 10.5, height = 6.5, dpi = 600, compression = "lzw")

# ==============================================================================
# SPEARMAN RANK CORRELATION MATRIX HEATMAP
# ==============================================================================
cor_mat <- res_cor$r
p_mat   <- res_cor$P
colnames(cor_mat) <- relabel_plot_vec(colnames(cor_mat))
rownames(cor_mat) <- relabel_plot_vec(rownames(cor_mat))
colnames(p_mat)   <- colnames(cor_mat)
rownames(p_mat)   <- rownames(cor_mat)

cor_long <- as.data.frame(as.table(cor_mat))
p_long   <- as.data.frame(as.table(p_mat))
colnames(cor_long) <- c("Var1", "Var2", "Rho")
cor_long$P_val <- p_long$Freq
cor_long <- cor_long %>%
  mutate(
    Sig_Star = case_when(
      Var1 == Var2 ~ "",
      P_val < 0.001 ~ "***",
      P_val < 0.01  ~ "**",
      P_val < 0.05  ~ "*",
      TRUE ~ ""
    ),
    Label_Text = ifelse(Var1 == Var2, "1.00", sprintf("%.2f%s", Rho, Sig_Star))
  )

fig_cor <- ggplot(cor_long, aes(x = Var1, y = Var2, fill = Rho)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = Label_Text), size = 3.1, color = "black") +
  scale_fill_gradient2(
    low = "#D55E00", mid = "white", high = "#0072B2",
    midpoint = 0, limit = c(-1, 1), name = "Spearman's\nrho"
  ) +
  labs(x = NULL, y = NULL) +
  theme_pub() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.line = element_blank(),
    axis.ticks = element_blank()
  )

# Save under both Figure_3 and Figure_4 filenames for seamless manuscript numbering
ggsave(file.path(fig_dir, "Figure_3_Spearman_Correlation_Heatmap.pdf"), fig_cor, width = 9.5, height = 8, dpi = 600, device = cairo_pdf)
ggsave(file.path(fig_dir, "Figure_3_Spearman_Correlation_Heatmap.tiff"), fig_cor, width = 9.5, height = 8, dpi = 600, compression = "lzw")
ggsave(file.path(fig_dir, "Figure_4_Spearman_Correlation_Heatmap.pdf"), fig_cor, width = 9.5, height = 8, dpi = 600, device = cairo_pdf)
ggsave(file.path(fig_dir, "Figure_4_Spearman_Correlation_Heatmap.tiff"), fig_cor, width = 9.5, height = 8, dpi = 600, compression = "lzw")

message("Script 03 completed: Publication figures exported in 600 DPI TIFF and Vector PDF.")
