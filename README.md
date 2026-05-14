# Alcohol Abstinence and Respiratory Infection Risk in Men: A Target Trial Emulation

## Overview
This repository contains the R code for analyzing the per-protocol effect of alcohol consumption strategies on the 9-year risk of a composite of bronchitis, pneumonia, and all-cause death among men. The methodology employs a Clone-Censor-Weight (CCW) approach to adequately adjust for time-varying confounding and to account for baseline and post-baseline adherence.

## Project Structure
The code is organized to be modular and easy to read.

- `scripts/`
  - `00_functions.R`: Contains shared configurations, formulas, and core CCW pipeline functions (`calc_iptw`, `run_ccw_pipeline`).
  - `01_primary_analysis.R`: Executes the main analysis on the primary composite outcome (bronchitis, pneumonia, or all-cause death), including point estimates and non-parametric bootstrapping for 95% Confidence Intervals.
  - `02_secondary_analysis.R`: Prepares and executes the CCW pipeline for individual secondary outcomes (e.g., Bronchitis, Pneumonia, All-cause Death).
  - `03_table_1.R`: Generates the unweighted (raw baseline) and weighted (IPCW/IPTW adjusted at Year 3) baseline characteristics tables using the `tableone` and `survey` packages.
  - `04_subgroup_analyses.R`: Executes the CCW pipeline across various clinical and demographic subgroups (e.g., Age, BMI, Smoking status).
  - `05_sensitivity_analyses.R`: Performs various sensitivity checks by modifying cohort inclusion criteria and adjustment variables.
  - `06_g_formula.R`: Executes the Parametric g-formula analysis using Monte Carlo simulation for time-varying confounding adjustment (Sensitivity Analysis 9).

## Methodology Summary
1. **Target Trial Emulation**: Men with baseline alcohol intake >= 1 drink/week are cloned into two strategies:
   - **Reduction Strategy**: Reduce alcohol intake to <1 drink/week.
   - **Maintenance Strategy**: Maintain alcohol intake at >=1 drink/week.
2. **Grace Period**: Year 0 to Year 3.
3. **Weighting**: Inverse Probability of Censoring Weights (IPCW) and Inverse Probability of Treatment Weights (IPTW) are calculated to adjust for time-varying confounders.

## Execution
To reproduce the findings, ensure you have the imputed datasets loaded in the environment, and run the scripts sequentially from `01` to `06`.
