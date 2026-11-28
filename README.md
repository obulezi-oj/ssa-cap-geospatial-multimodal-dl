# Geospatial Econometrics, Spatio-Temporal Ensemble Modelling & Multi-Modal Deep Learning for Community-Acquired Pneumonia (CAP) Control and Prognostic Triage in Sub-Saharan Africa

**Author:** Dr. O. J. Obulezi  
**Reporting Standards:** TRIPOD+AI & CLAIM Compliant  
**Reproducibility Seed:** `2026`

---

## Overview

This repository contains an end-to-end, reproducible computational pipeline in **R** designed to model macro-epidemiological burden, spatial spillover dynamics, clinical hypoxemic triage, and antimicrobial resistance (AMR) drug discovery for **Community-Acquired Pneumonia (CAP)** across **16 high-priority Sub-Saharan African (SSA) countries** (`NGA`, `ETH`, `COD`, `TZA`, `UGA`, `KEN`, `GHA`, `CMR`, `AGO`, `MOZ`, `MDG`, `ZMB`, `MLI`, `BFA`, `NER`, `SEN`).

The pipeline integrates four analytical modalities into a single automated workflow that generates **24 publication-grade CSV tables** and **24 high-resolution (300 DPI) figures**:

1. **Longitudinal Epidemiological Surveillance & Forecasting:** Live ingestion of WHO Global Health Observatory (GHO) immunization/mortality indicators (`PCV3`, `Hib3`, under-5 pneumonia mortality) and World Bank demographic series (2005–2025), modeled via `ARIMA`, `ETS`, and covariate-adjusted `ARIMAX_PCV3` five-year projections.
2. **Geospatial Econometrics, Geostatistics & 12-Model Spatial Ensemble:** Analysis of $6{,}500$ hexagonal spatial grid cells using global/local spatial autocorrelation (Moran's $I$, Geary's $C$, Getis–Ord $G_i^*$, LISA), Spatial Lag (`SAR`) and Spatial Error (`SEM`) regressions, empirical variogram and ordinary kriging interpolation (`autoKrige`), and 5-fold spatially blocked cross-validation across 11 base learners plus a non-negative LASSO `SuperLearner` meta-stack.
3. **Multi-Modal Clinical & Medical Imaging Deep Learning:** Prognostic classification of severe hypoxemic CAP ($N = 3{,}200$) fusing clinical biomarkers ($\text{SpO}_2$, respiratory rate, CRP, HIV/ART status, nutritional status, microbiological etiology) with 32-dimensional ResNet-50 PCA embeddings from chest X-ray (CXR) and lung ultrasound (LUS) media across a **Residual Gated Late-Fusion Network**, **1D-CNN**, **Attentive TabNet**, **XGBoost**, and a **Deep Multi-Modal Meta-Ensemble**.
4. **Antimicrobial Resistance (AMR) & Virulence QSAR Screening:** Consensus gradient-boosted (`XGBoost` + `LightGBM`) quantitative structure–activity relationship (QSAR) prioritization across $2{,}400$ small-molecule ligands targeting *Streptococcus pneumoniae* (`PBP2x`, `23S rRNA ermB`, `Pneumolysin`) and *Klebsiella pneumoniae* (`CTX-M-15`).

---

## Repository & Directory Structure

Upon execution, the script initializes and populates the following workspace layout:

```text
CAP SSA/
├── R script_3.R                                 # Main end-to-end analytical pipeline
├── data/
│   ├── 01_ssa_cap_epidemiology/                 # Harmonized WHO GHO & World Bank surveillance CSV
│   ├── 02_ssa_cap_geospatial_grids/             # 6,500-hexagon SSA geospatial grid dataset
│   ├── 03_cap_clinical_cxr_lus/                 # Clinical cohort & CXR/LUS imaging subdirectory
│   └── 04_cap_amr_qsar_genomics/                # Chemical descriptors & AMR QSAR screening data
└── cap_outputs/
    ├── tables/                                  # 24 automated statistical & audit CSV tables
    └── figures/                                 # 24 publication-ready figures (300 DPI PNG)
