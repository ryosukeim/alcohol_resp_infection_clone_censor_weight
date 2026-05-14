# ============================================================================
# Script: 02_secondary_analysis.R
# Description: Secondary Outcome Analyses (Bronchitis, Pneumonia, Death individually)
#              using Clone-Censor-Weight (CCW) approach.
# ============================================================================

# 0. Load Libraries and Functions
# ============================================================================
library(dplyr)
library(tidyr)

# Source the shared functions and configurations
source("scripts/00_functions.R")

# Set seed for reproducibility
set.seed(2025)

# Number of bootstrap iterations
R_reps <- 500

# 1. Load Data
# ============================================================================
# Assign fully imputed dataset for secondary outcomes from the environment
# (Assuming data cleaning and imputation are already performed)
df_imputed_sec <- data_base_sec

# 2. Reusable Function for Running Point Estimate and Bootstrap
# ============================================================================
#' Analyze Secondary Outcome
#' @param data Dataset prepared for secondary outcomes
#' @param outcome_name Name of the outcome column (e.g., "event_bronch")
#' @param result_label Label for saving results
analyze_secondary_outcome <- function(data, outcome_name, result_label) {
  
  cat("\n#########################################################\n")
  cat("### Outcome:", result_label, "\n")
  cat("#########################################################\n")
  
  # Formulas defined in 00_functions.R
  f_den_ipcw_form <- as.formula(paste("uncensored ~ time + I(time^2) + alcohol_lag +", covars_formula_ipcw))
  f_num_ipcw_form <- as.formula("uncensored ~ time + I(time^2) + alcohol_lag")
  f_den_iptw_form <- as.formula(paste("is_int ~ alcohol_lag +", covars_formula_iptw))
  f_num_iptw_form <- as.formula("is_int ~ alcohol_lag")

  # -- A. Point Estimate --
  cat("[1] Point Estimate...\n")
  pe_raw <- run_ccw_pipeline(
    data        = data, 
    outcome_var = outcome_name, 
    f_den_ipcw  = f_den_ipcw_form, 
    f_num_ipcw  = f_num_ipcw_form, 
    f_den_iptw  = f_den_iptw_form, 
    f_num_iptw  = f_num_iptw_form
  )
  
  print(data.frame(
    Time = 3:9, Risk_Reduce = round(pe_raw[1:7], 4), 
    Risk_Maintain = round(pe_raw[8:14], 4), RR = round(pe_raw[15:21], 4), RD = round(pe_raw[22:28], 4)
  ))
  
  # -- B. Bootstrap --
  cat("\n[2] Running Bootstrap for 95% CI (", R_reps, " iterations)...\n", sep = "")
  
  unique_ids <- unique(data$mida)
  n_ids      <- length(unique_ids)
  res_list   <- list()
  
  for (i in seq_len(R_reps)) {
    if (i %% 50 == 0) cat("Iteration", i, "/", R_reps, "\n")
    
    boot_indices <- sample(1:n_ids, n_ids, replace = TRUE)
    
    res <- tryCatch({
      run_ccw_pipeline(
        data        = data, 
        indices     = boot_indices, 
        outcome_var = outcome_name,
        f_den_ipcw  = f_den_ipcw_form, 
        f_num_ipcw  = f_num_ipcw_form, 
        f_den_iptw  = f_den_iptw_form, 
        f_num_iptw  = f_num_iptw_form
      )
    }, error = function(e) rep(NA, 28))
    
    res_list[[i]] <- res
  }
  
  res_mat <- do.call(rbind, res_list)
  ci_lower <- apply(res_mat, 2, function(x) quantile(x, 0.025, na.rm = TRUE))
  ci_upper <- apply(res_mat, 2, function(x) quantile(x, 0.975, na.rm = TRUE))
  
  res_ci <- data.frame(
    Time            = 3:9,
    Risk_Reduce     = pe_raw[1:7],
    Risk_Reduce_CI  = paste0("(", round(ci_lower[1:7], 4), ", ", round(ci_upper[1:7], 4), ")"),
    Risk_Maintain   = pe_raw[8:14],
    Risk_Maintain_CI= paste0("(", round(ci_lower[8:14], 4), ", ", round(ci_upper[8:14], 4), ")"),
    RR              = pe_raw[15:21],
    RR_CI           = paste0("(", round(ci_lower[15:21], 4), ", ", round(ci_upper[15:21], 4), ")"),
    RD              = pe_raw[22:28],
    RD_CI           = paste0("(", round(ci_lower[22:28], 4), ", ", round(ci_upper[22:28], 4), ")")
  )
  
  cat("\n=== Completed:", result_label, "===\n")
  return(res_ci)
}

# 3. Execution for Individual Secondary Outcomes
# ============================================================================

# Outcome: Bronchitis
# res_bronchitis <- analyze_secondary_outcome(df_imputed_sec, "event_bronch", "Bronchitis")
# write.csv(res_bronchitis, "results/ccw_secondary_bronchitis.csv", row.names = FALSE)

# Outcome: Pneumonia
# res_pneumonia <- analyze_secondary_outcome(df_imputed_sec, "event_pneumo", "Pneumonia")
# write.csv(res_pneumonia, "results/ccw_secondary_pneumonia.csv", row.names = FALSE)

# Outcome: All-cause Death
# res_death <- analyze_secondary_outcome(df_imputed_sec, "event_death", "All-cause Death")
# write.csv(res_death, "results/ccw_secondary_death.csv", row.names = FALSE)
