# ==============================================================================
# SCRIPT 04: STRUCTURED SUPPLEMENTARY DATA COMPENDIUM GENERATOR (TABLES S1-S4)
# ==============================================================================
# Purpose:
#   Compile the 4 supplementary tables sequentially into
#   `Supplementary_Material_Tables_S1_S4.xlsx`:
#   - Sheet 1: `Table_S1_Missingness`
#   - Sheet 2: `Table_S2_Baseline_Cohort`
#   - Sheet 3: `Table_S3_Linear_Models` (updated with `male_sex`)
#   - Sheet 4: `Table_S4_Spearman_Matrix` (renamed from S5)
# ==============================================================================

suppressPackageStartupMessages({
  library(openxlsx)
  library(dplyr)
  library(here)
})

missing_audit_df <- readRDS(here::here("data", "processed", "missing_audit_df.rds"))
baseline_comp_df <- readRDS(here::here("data", "processed", "baseline_comparison_df.rds"))
lm_results       <- readRDS(here::here("data", "processed", "lm_results.rds"))
cor_flat         <- readRDS(here::here("data", "processed", "cor_flat.rds"))

wb <- createWorkbook()

header_style <- createStyle(
  fontSize = 11, fontColour = "#FFFFFF", fgFill = "#1F4E78",
  halign = "center", valign = "center", textDecoration = "bold",
  border = "TopBottomLeftRight", borderColour = "#D9D9D9"
)
title_style <- createStyle(fontSize = 13, textDecoration = "bold", fontColour = "#1F4E78")
subtitle_style <- createStyle(fontSize = 10, textDecoration = "italic", fontColour = "#595959")
body_style <- createStyle(
  fontSize = 10, valign = "center",
  border = "TopBottomLeftRight", borderColour = "#E0E0E0"
)

add_pub_sheet <- function(wb, sheet_name, title_text, subtitle_text, df) {
  addWorksheet(wb, sheet_name)
  writeData(wb, sheet_name, title_text, startCol = 1, startRow = 1)
  writeData(wb, sheet_name, subtitle_text, startCol = 1, startRow = 2)
  addStyle(wb, sheet_name, title_style, rows = 1, cols = 1)
  addStyle(wb, sheet_name, subtitle_style, rows = 2, cols = 1)
  
  writeData(wb, sheet_name, df, startCol = 1, startRow = 4, headerStyle = header_style)
  if (nrow(df) > 0) {
    addStyle(wb, sheet_name, body_style, rows = 5:(4 + nrow(df)), cols = 1:ncol(df), gridExpand = TRUE)
  }
  setColWidths(wb, sheet_name, cols = 1:ncol(df), widths = "auto")
  freezePane(wb, sheet_name, firstActiveRow = 5)
}

add_pub_sheet(
  wb, "Table_S1_Missingness",
  "Table S1. Data Completeness Audit and Missingness Proportions Prior to MICE Imputation",
  "Variables exceeding the 30.0% missingness threshold were excluded from multivariable regression models. Exact 95% Clopper-Pearson confidence intervals are reported for all proportions.",
  missing_audit_df
)

add_pub_sheet(
  wb, "Table_S2_Baseline_Cohort",
  "Table S2. Baseline Clinical, Biochemical, and Immunohistochemical Characteristics Stratified by Myocardial Hypertrophy",
  "Continuous data presented as median [IQR] (Mann-Whitney U test); categorical data as n (% [95% Clopper-Pearson CI]) (Fisher's exact test, B = 2000). MICE PMM (m=5, seed=123).",
  baseline_comp_df
)

add_pub_sheet(
  wb, "Table_S3_Linear_Models",
  "Table S3. Multivariable Ordinary Least Squares (OLS) Linear Regression Models for Vascular Glycocalyx and Adherens Junctions",
  "Four independent models evaluating Glypican-1 (Endothelium, Vascular Wall) and VE-Cadherin (Artery, Arteriole) adjusted for Blood Urea, Serum Creatinine, RBC Count, Age, and Male Sex.",
  lm_results
)

add_pub_sheet(
  wb, "Table_S4_Spearman_Matrix",
  "Table S4. Pairwise Spearman's Rank Correlation Coefficients (rho), Exact P-Values, and Benjamini-Hochberg FDR Q-Values",
  "Computed across all continuous clinical, laboratory, and immunohistochemical metrics following MICE PMM imputation.",
  cor_flat
)

out_supp_file <- here::here("outputs", "supplementary", "Supplementary_Material_Tables_S1_S4.xlsx")
if (!dir.exists(dirname(out_supp_file))) dir.create(dirname(out_supp_file), recursive = TRUE)
saveWorkbook(wb, out_supp_file, overwrite = TRUE)
message("Script 04 completed: Master 4-sheet Supplementary Workbook saved to ", out_supp_file)
