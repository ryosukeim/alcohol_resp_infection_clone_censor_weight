# ============================================================================
# Script: 05_sensitivity_analyses.R
# Description: Assorted sensitivity analyses modifying cohort selection,
#              adjustment variables, or exposure thresholds.
# ============================================================================

# 0. Load Libraries and Functions
# ============================================================================
library(dplyr)
library(tidyr)
library(boot)

# Source the shared functions and configurations
source("scripts/00_functions.R")

# Set seed for reproducibility
set.seed(2025)

# Number of bootstrap iterations
R_reps <- 500

# 1. Load Data
# ============================================================================
# Assign fully imputed dataset from the environment
df_imputed <- data_base_comp_all

# 2. Base Formulas (from 00_functions.R)
# ============================================================================
f_den_ipcw_base <- as.formula(paste("uncensored ~ time + I(time^2) + alcohol_lag +", covars_formula_ipcw))
f_num_ipcw_base <- as.formula("uncensored ~ time + I(time^2) + alcohol_lag")
f_den_iptw_base <- as.formula(paste("is_int ~ alcohol_lag +", covars_formula_iptw))
f_num_iptw_base <- as.formula("is_int ~ alcohol_lag")

# 3. Define Analysis Wrapper
# ============================================================================
#' Execute Sensitivity Analysis
#' @param data Cohort dataset (filtered if needed)
#' @param sa_name Name of the sensitivity analysis
#' @param outcome_var Outcome variable name
#' @param f_den_ipcw Formula for IPCW Denominator
#' @param f_num_ipcw Formula for IPCW Numerator
#' @param f_den_iptw Formula for IPTW Denominator
#' @param f_num_iptw Formula for IPTW Numerator
#' @param int_threshold Intervention threshold
#' @param trunc_weight_p Percentile for weight truncation
#' @param no_ay_assumption No A->Y Assumption flag
run_sa <- function(data, sa_name, outcome_var = "comp_event_all",
                   f_den_ipcw = f_den_ipcw_base, f_num_ipcw = f_num_ipcw_base, 
                   f_den_iptw = f_den_iptw_base, f_num_iptw = f_num_iptw_base,
                   int_threshold = 3, trunc_weight_p = 1.0, no_ay_assumption = FALSE) {
  
  cat("\n#########################################################\n")
  cat("### Sensitivity Analysis:", sa_name, "\n")
  cat("#########################################################\n")
  
  cat("[1] Point Estimate...\n")
  pe_raw <- run_ccw_pipeline(
    data             = data, 
    outcome_var      = outcome_var, 
    f_den_ipcw       = f_den_ipcw, 
    f_num_ipcw       = f_num_ipcw, 
    f_den_iptw       = f_den_iptw, 
    f_num_iptw       = f_num_iptw,
    int_threshold    = int_threshold,
    trunc_weight_p   = trunc_weight_p,
    no_ay_assumption = no_ay_assumption
  )
  
  if(all(is.na(pe_raw))) return(NULL)
  
  res_summary <- data.frame(
    Analysis       = sa_name,
    Risk_Reduce    = pe_raw[7],
    Risk_Maintain  = pe_raw[14],
    RR             = pe_raw[21],
    RD             = pe_raw[28]
  )
  
  cat("\n=== Completed:", sa_name, "===\n")
  return(res_summary)
}

# 4. Execute Sensitivity Analyses
# ============================================================================
results_sa <- list()

# ----------------------------------------------------------------------------
# SA 1: Exclude >=2 Baseline Comorbidities
# ----------------------------------------------------------------------------
df_sa1 <- df_imputed %>%
  mutate(comorb_count = chf + stroke + cancer + diabetes + cirrhosis + 
           depression + parkinsons + asthma + copd + bronchitis_b) %>%
  filter(comorb_count < 2)

results_sa[["SA1: Exclude >=2 Comorb"]] <- run_sa(df_sa1, "1. Exclude >=2 Baseline Comorbidities")

# ----------------------------------------------------------------------------
# SA 2: Complete Case Analysis
# ----------------------------------------------------------------------------
# Assumes data is cleaned from NAs in the covariates
df_sa2 <- df_imputed %>% drop_na(all_of(vars_covariates))

results_sa[["SA2: Complete Case"]] <- run_sa(df_sa2, "2. Complete Case Analysis")

# ----------------------------------------------------------------------------
# SA 3: Minimally Adjusted Model (Age Only)
# ----------------------------------------------------------------------------
f_den_ipcw_min <- as.formula("uncensored ~ time + I(time^2) + alcohol_lag + age_lag")
f_den_iptw_min <- as.formula("is_int ~ alcohol_lag + age + age_lag")

results_sa[["SA3: Min Adjusted"]] <- run_sa(
  df_imputed, "3. Minimally Adjusted Model (Age Only)", 
  f_den_ipcw = f_den_ipcw_min, f_den_iptw = f_den_iptw_min
)

# ----------------------------------------------------------------------------
# SA 4: Further Adjustment for Peptic Ulcer
# ----------------------------------------------------------------------------
# Requires 'ulcer' or 'ulcer_b' variable. In original code it was ulcer_b for baseline
if("ulcer_b" %in% names(df_imputed) || "ulcer" %in% names(df_imputed)) {
  ulcer_var <- if("ulcer_b" %in% names(df_imputed)) "ulcer_b" else "ulcer"
  covars_sa4 <- c(vars_covariates, ulcer_var)
  f_covars_current_sa4 <- paste(covars_sa4, collapse = " + ")
  f_covars_lag_sa4     <- paste(paste0(covars_sa4, "_lag"), collapse = " + ")
  
  f_den_ipcw_sa4 <- as.formula(paste("uncensored ~ time + I(time^2) + alcohol_lag +", f_covars_lag_sa4))
  f_den_iptw_sa4 <- as.formula(paste("is_int ~ alcohol_lag +", f_covars_current_sa4, "+", f_covars_lag_sa4))
  
  results_sa[["SA4: Peptic Ulcer"]] <- run_sa(
    df_imputed, "4. Further Adjustment (Peptic Ulcer)", 
    f_den_ipcw = f_den_ipcw_sa4, f_den_iptw = f_den_iptw_sa4
  )
}

# ----------------------------------------------------------------------------
# SA 5: Looser Threshold (<3 drinks/wk)
# ----------------------------------------------------------------------------
# Original threshold was 3 (i.e. <1 drink/wk since 1=None, 2=<1, 3=1-6).
# Looser threshold is <3 drinks/wk, which corresponds to categorical alcohol < 4 (i.e. categories 1, 2, 3)
results_sa[["SA5: Looser Threshold"]] <- run_sa(
  df_imputed, "5. Looser Threshold (<3 drinks/wk)", 
  int_threshold = 4
)

# ----------------------------------------------------------------------------
# SA 6: Strictly Defined Composite Outcome
# ----------------------------------------------------------------------------
# Excludes free-text self-reports of bronchitis.
df_sa6 <- df_imputed %>%
  mutate(
    has_bronchitis_quest = if_else(!is.na(bronchitis) & bronchitis == 1, 1, 0),
    is_all_death_now     = if_else(!is.na(time_all_death) & time == floor(time_all_death), 1, 0),
    comp_event_strict    = if_else(has_bronchitis_quest == 1 | is_all_death_now == 1, 1, 0)
  )

results_sa[["SA6: Strict Composite"]] <- run_sa(
  df_sa6, "6. Strictly Defined Composite Outcome", 
  outcome_var = "comp_event_strict"
)

# ----------------------------------------------------------------------------
# SA 7: Weight Truncation (99.5th percentile)
# ----------------------------------------------------------------------------
results_sa[["SA7: Weight Truncation"]] <- run_sa(
  df_imputed, "7. Weight Truncation (99.5th percentile)", 
  trunc_weight_p = 0.995
)

# ----------------------------------------------------------------------------
# SA 8: No A->Y Assumption
# ----------------------------------------------------------------------------
results_sa[["SA8: No A->Y"]] <- run_sa(
  df_imputed, "8. No A->Y Assumption", 
  no_ay_assumption = TRUE
)

