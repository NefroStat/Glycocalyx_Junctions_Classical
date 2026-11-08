# ==============================================================================
# MASTER EXECUTION SCRIPT: CLASSICAL BIOSTATISTICS & REGRESSION PIPELINE
# ==============================================================================
# Instructions:
#   1. Place 'dataset_ideal.xlsx' inside 'data/raw/'.
#   2. Open the RStudio Project or set working directory to the repository root.
#   3. Run `source("run_all.R")` to execute the full pipeline end-to-end.
# ==============================================================================

required_pkgs <- c(
  "dplyr", "tidyr", "readxl", "writexl", "openxlsx", "mice", "MASS",
  "broom", "Hmisc", "ggplot2", "ggpubr", "qgraph", "here"
)

missing_pkgs <- required_pkgs[!(required_pkgs %in% installed.packages()[, "Package"])]
if (length(missing_pkgs) > 0) {
  message("Installing missing packages: ", paste(missing_pkgs, collapse = ", "))
  install.packages(missing_pkgs, dependencies = TRUE)
}

message("=== [1/4] Running Data Preprocessing, MICE Imputation & Baseline Stats ===")
source(here::here("scripts", "01_data_preprocessing_and_imputation.R"))

message("=== [2/4] Running Linear & Ordinal Regression Models, Stratification & Spearman ===")
source(here::here("scripts", "02_regression_models_and_correlations.R"))

message("=== [3/4] Generating Publication Figures (600 DPI TIFF & PDF) ===")
source(here::here("scripts", "03_publication_figures.R"))

message("=== [4/4] Compiling Master Supplementary Excel Compendium (Tables S1-S6) ===")
source(here::here("scripts", "04_generate_supplementary_excel.R"))

message("=== PIPELINE COMPLETED SUCCESSFULLY ===")
