# Vascular Glycocalyx (Glypican-1) and Adherens Junctions (VE-Cadherin): Classical Biostatistics & Regression Pipeline

[![R Version](https://img.shields.io/badge/R-%3E%3D%204.3.0-blue.svg)](https://cran.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](https://opensource.org/licenses/MIT)

## Overview
This repository contains the standardized, reproducible biostatistical workflow for evaluating post-mortem immunohistochemical (IHC) markers of endothelial glycocalyx integrity (**Glypican-1**: endothelium, vascular wall, and degradation stage) and intercellular adherens junctions (**VE-Cadherin**: arterial and arteriolar compartments) alongside clinical and biochemical parameters. The pipeline focuses strictly on classical non-parametric group comparisons, multivariable linear and ordinal regression models, median stratification, and Spearman rank correlation analyses.

## Repository Architecture
```text
Glycocalyx_Junctions_Classical_Stats_Repo/
├── data/
│   ├── raw/                  # Place 'dataset_ideal.xlsx' here (excluded from Git via .gitignore)
│   └── processed/            # Imputed RDS objects and intermediate analytical matrices
├── scripts/
│   ├── 01_data_preprocessing_and_imputation.R  # Missingness audit (>30% filter), MICE (PMM, m=5), Table 1
│   ├── 02_regression_models_and_correlations.R # 4 OLS models (5 predictors), ordinal polr, median splits, Spearman
│   ├── 03_publication_figures.R                # 600 DPI TIFF & Vector PDF generation (Figures 1-4)
│   └── 04_generate_supplementary_excel.R       # Compiles Tables S1-S6 into a single formatted XLSX workbook
├── outputs/
│   ├── figures/              # High-resolution TIFF (LZW, 600 DPI) and vector PDF figures
│   ├── tables/               # Individual analytical Excel outputs
│   └── supplementary/        # Master Supplementary Data Compendium (Tables S1-S6)
├── run_all.R                 # Master one-click execution script
├── .gitignore                # Protects raw clinical data from accidental upload
└── README.md                 # Documentation and reproducibility guide
```

## Statistical Methodology Summary
1. **Missing Data Audit & Multiple Imputation (`01_data_preprocessing_and_imputation.R`)**:
   - Missingness proportions are calculated across all variables ($N = 50$: Hypertrophy, $n = 30$; No Hypertrophy, $n = 20$).
   - Variables exceeding the **30.0% missingness threshold** are documented and excluded from multivariable regression modeling.
   - Multivariate Imputation by Chained Equations (`mice`, Predictive Mean Matching `method = "pmm"`, $m = 5$, `maxit = 5`, `seed = 123`) is applied to preserve physiological distributions.
   - Baseline comparisons utilize the **Mann-Whitney $U$ test** (median [IQR]) for continuous variables and **Fisher's exact test** with Monte Carlo simulation ($B = 2000$) for categorical variables.
2. **Multivariable Regression, Median Stratification & Correlation Analysis (`02_regression_models_and_correlations.R`)**:
   - **Multivariable Linear Regression (OLS)**: Four models evaluate `gpc_1_endoteliy`, `gpc_1_stinka`, `ve_cadh_arteriya`, and `ve_cadh_arteriola` adjusted for **Blood Urea (`sechovyna`)**, **Serum Creatinine (`kreatynin`)**, **Red Blood Cell Count (`rbc`)**, **Age (`vik`)**, and **Myocardial Infarction / Cardiosclerosis (`infarkt_kardioskleroz`)**.
   - **Proportional Odds Ordinal Logistic Regression**: Transitions across ordered Glypican-1 degradation stages (`gpc_1_stadiya`) are modeled via `MASS::polr` (`Hess = TRUE`), yielding Odds Ratios (OR) and 95% confidence intervals.
   - **Median Dichotomization**: Biochemical predictors (`sechovyna`, `kreatynin`, `rbc`) are dichotomized at the cohort median and compared via the Mann-Whitney $U$ test.
   - **Spearman's Rank Correlation**: Pairwise correlation matrices ($ho$, exact $p$-values, and Benjamini-Hochberg FDR $q$-values) and topological correlation networks (`qgraph`, $|ho| \ge 0.25$) are generated.

## Reproduction Instructions
1. Clone this repository and copy `dataset_ideal.xlsx` into `data/raw/dataset_ideal.xlsx`.
2. Open R / RStudio in the root directory and run:
   ```r
   source("run_all.R")
   ```
