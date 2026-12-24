# In Situ Mapping of Glypican-1 and VE-Cadherin in Human Coronary Arteries and Myocardium

[![R Version](https://img.shields.io/badge/R-%3E%3D%204.4.0-blue.svg)](https://cran.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](https://opensource.org/licenses/MIT)
[![DOI](https://img.shields.io/badge/Zenodo-10.5281%2Fzenodo.24866522-blue.svg)](https://doi.org/10.5281/zenodo.24866522)

## Overview
This repository contains the unified, end-to-end reproducible biostatistical pipeline accompanying the manuscript:

> **In Situ Mapping of Glypican-1 and VE-Cadherin in Human Coronary Arteries and Myocardium: Radial Medial Spatial Distribution Patterns and Erythrocytic Determinants of Glycocalyx Integrity**

The workflow evaluates post-mortem immunohistochemical (IHC) markers of endothelial glycocalyx integrity (**Glypican-1 [GPC-1]**: luminal endothelium, tunica media, and radial spatial distribution patterns 1–4) and intercellular adherens junctions (**VE-cadherin**: arterial and arteriolar compartments) alongside clinical, morphometric, hematological, and biochemical parameters ($N = 50$ elderly decedents; LV hypertrophy $n = 30$ vs. non-hypertrophy $n = 20$).

## Repository Architecture
```text
Glycocalyx_Junctions_Classical/
├── data/
│   ├── raw/
│   │   └── dataset_ideal.xlsx                           # De-identified raw dataset
│   └── processed/
│       └── dataset_ideal_standardized_en.xlsx           # Standardized English snake_case dataset
├── scripts/
│   └── 01_complete_reproducible_pipeline.R              # Single unified end-to-end analytical pipeline
├── outputs/
│   ├── figures/
│   │   ├── Figure_4_Baseline_IHC_Comparisons.{pdf,tiff}
│   │   ├── Figure_5_Pooled_OLS_Forest.{pdf,tiff}
│   │   └── Figure_6_Pooled_Spearman_FDR_Heatmap.{pdf,tiff}
│   └── supplementary/
│       ├── Supplementary_Material_Tables_S1_S4.xlsx     # Primary supplementary tables (S1–S4)
│       ├── Supplementary_Sensitivity_Compendium.xlsx    # 18-sheet sensitivity & diagnostic compendium
│       ├── Supplementary_Fig_S2_MICE_Diagnostics.pdf    # MICE convergence traceplots & density overlays
│       ├── Supplementary_Fig_S2A_MICE_Traceplots.tiff
│       ├── Supplementary_Fig_S2B_MICE_Densities.tiff
│       └── Supplementary_Fig_S3_Patterns_vs_QuPath.{pdf,tiff}
└── README.md
```

## Statistical Methodology Summary
All analyses are executed within a single reproducible script (`scripts/01_complete_reproducible_pipeline.R`):

1. **Data Completeness Audit & Unimputed Baseline Comparisons (`Table S1`, `Table S2`)**:
   - Missingness proportions with exact 95% Clopper–Pearson confidence intervals are audited across all 43 extracted variables; parameters exceeding the pre-specified **30.0% missingness threshold** are excluded from multivariable modeling.
   - Baseline group comparisons (LV hypertrophy $\ge 1.5\text{ cm}$ vs. non-hypertrophy $\le 1.2\text{ cm}$) are reported strictly on **unimputed observed data** using two-sided continuity-corrected Mann–Whitney $U$ tests (with Hodges–Lehmann median differences and 95% CIs) and exact Fisher's exact tests (both $2\times2$ and full multi-tier tables).
2. **Unified Multiple Imputation (`MICE PMM`)**:
   - Missing values among retained variables ($\le 30.0\%$ missingness) are imputed using Multivariate Imputation by Chained Equations with Predictive Mean Matching (`mice`, `method = "pmm"`, $m = 30$ primary / $m = 50$ sensitivity, `maxit = 20`, `seed = 123`).
   - Convergence and distributional fidelity are audited via chain traceplots, observed-versus-imputed kernel density overlays, and two-sample Kolmogorov–Smirnov tests (`Supplementary Fig. S2`).
3. **Rubin-Pooled Multivariable Regression & Sensitivity Suite (`Table S3`, `Compendium Sheets 06–13`)**:
   - **Primary Models**: Four multivariable OLS linear regression models (`endothelial GPC-1`, `vascular wall GPC-1`, `arterial VE-cadherin`, `arteriolar VE-cadherin`) adjusted for blood urea, serum creatinine, RBC count, age, and male sex, combined across $m = 30$ imputations via **Rubin's rules** (reporting Barnard–Rubin $t$-based 95% CIs, FMI, pooled $R^2$/adjusted $R^2$, and omnibus $D_1$ $F$-test $p$-values).
   - **Diagnostics**: Multi-imputation residual normality (Shapiro–Wilk), homoscedasticity (Breusch–Pagan), per-covariate VIF, Cook's distance, and leverage (hat values).
   - **Sensitivity Specifications**: $m = 50$ pooled OLS, unimputed complete-case OLS ($n = 40$), pooled $\sqrt{Y}$-transformed OLS, Rubin-pooled Huber M-estimation robust regression (`MASS::rlm`), extended LV remodeling models (binary LV hypertrophy, continuous LV wall thickness, and parsimonious renal-adjusted LVH model), dedicated hemoglobin substitution models (with RBC–hemoglobin collinearity audit), and Rubin-pooled proportional odds ordinal logistic regression (`MASS::polr`) for arteriolar VE-cadherin.
4. **Pairwise Spearman's Rank Correlations (`Table S4`, `Figure 6`)**:
   - 91 unique pairwise correlations across all 14 retained continuous variables computed via Fisher-$z$ Rubin pooling ($m = 30$) and unimputed pairwise-complete observed data, with Benjamini–Hochberg false discovery rate (FDR) adjustment ($q$-values).
5. **Radial Medial GPC-1 Spatial Pattern Concordance (`Supplementary Fig. S3`, `Compendium Sheets 15–17`)**:
   - Kruskal–Wallis and Spearman trend tests plus case-level alignment comparing descriptive radial medial GPC-1 spatial patterns (Patterns 1–4) against quantitative QuPath scores.

## Required R Packages
```r
install.packages(c(
  "dplyr", "tidyr", "readxl", "writexl", "openxlsx",
  "mice", "MASS", "Hmisc", "lmtest", "ggplot2", "ggpubr"
))
```

## Reproduction Instructions
1. Clone this repository and ensure `dataset_ideal.xlsx` is located at `data/raw/dataset_ideal.xlsx`.
2. Open R or RStudio in the repository root directory (or open `scripts/01_complete_reproducible_pipeline.R` directly in RStudio) and run:
   ```r
   source("scripts/01_complete_reproducible_pipeline.R")
   ```
3. All standardized datasets, Excel workbooks (`Supplementary_Material_Tables_S1_S4.xlsx` and `Supplementary_Sensitivity_Compendium.xlsx`), and 600 DPI TIFF / Vector PDF figures will be generated automatically in `data/processed/`, `outputs/figures/`, and `outputs/supplementary/`.