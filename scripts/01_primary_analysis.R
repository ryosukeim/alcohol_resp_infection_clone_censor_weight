# ============================================================================
# Script: 01_primary_analysis.R
# Description: Primary Outcome Analysis (Bronchitis, Pneumonia, or All-cause Death)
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
# Assign fully imputed, longitudinal dataset from the environment
# (Assuming data cleaning and imputation are already performed)
df_imputed <- data_base_comp_all

# Identify eligible cohort at baseline (Time = 0, Alcohol >= 3 drinks/week)
ids_eligible <- df_imputed %>%
  filter(time == 0, alcohol >= 3) %>%
  pull(mida) %>%
  unique()

# Filter for the eligible cohort
data_primary <- df_imputed %>%
  filter(mida %in% ids_eligible) %>%
  arrange(mida, time)

# 2. Point Estimate Formulation
# ============================================================================
cat("\n[1] Running Point Estimate Pipeline...\n")

# Formulas defined in 00_functions.R are used here:
f_den_ipcw_form <- as.formula(paste("uncensored ~ time + I(time^2) + alcohol_lag +", covars_formula_ipcw))
f_num_ipcw_form <- as.formula("uncensored ~ time + I(time^2) + alcohol_lag")
f_den_iptw_form <- as.formula(paste("is_int ~ alcohol_lag +", covars_formula_iptw))
f_num_iptw_form <- as.formula("is_int ~ alcohol_lag")

point_estimates_raw <- run_ccw_pipeline(
  data        = data_primary, 
  outcome_var = "comp_event_all", 
  f_den_ipcw  = f_den_ipcw_form, 
  f_num_ipcw  = f_num_ipcw_form, 
  f_den_iptw  = f_den_iptw_form, 
  f_num_iptw  = f_num_iptw_form
)

# Display 7 years of results (Time 3-9)
point_estimate_table <- data.frame(
  Time          = 3:9,
  Risk_Reduce   = round(point_estimates_raw[1:7], 4),
  Risk_Maintain = round(point_estimates_raw[8:14], 4),
  RR            = round(point_estimates_raw[15:21], 4),
  RD            = round(point_estimates_raw[22:28], 4)
)

print(point_estimate_table)

# 3. Bootstrap for Confidence Intervals
# ============================================================================
cat("\n[2] Running Bootstrap for 95% CI (", R_reps, " iterations)...\n", sep = "")

unique_ids <- unique(data_primary$mida)
n_ids      <- length(unique_ids)

res_list <- list()

for (i in seq_len(R_reps)) {
  if (i %% 50 == 0) cat("Iteration", i, "/", R_reps, "\n")
  
  # Non-parametric patient-level sampling with replacement
  boot_indices <- sample(1:n_ids, n_ids, replace = TRUE)
  
  # Run pipeline on the bootstrap sample
  res <- tryCatch({
    run_ccw_pipeline(
      data        = data_primary, 
      indices     = boot_indices, 
      outcome_var = "comp_event_all",
      f_den_ipcw  = f_den_ipcw_form, 
      f_num_ipcw  = f_num_ipcw_form, 
      f_den_iptw  = f_den_iptw_form, 
      f_num_iptw  = f_num_iptw_form
    )
  }, error = function(e) {
    message("Error in iteration ", i, ": ", e$message)
    return(rep(NA, 28))
  })
  
  res_list[[i]] <- res
}

# 4. Aggregate Results
# ============================================================================
res_mat <- do.call(rbind, res_list)

# Calculate 2.5th and 97.5th percentiles from the bootstrap distribution
ci_lower <- apply(res_mat, 2, function(x) quantile(x, 0.025, na.rm = TRUE))
ci_upper <- apply(res_mat, 2, function(x) quantile(x, 0.975, na.rm = TRUE))

# Combine point estimates with Confidence Intervals
res_ci_primary <- data.frame(
  Time            = 3:9,
  Risk_Reduce     = point_estimates_raw[1:7],
  Risk_Reduce_CI  = paste0("(", round(ci_lower[1:7], 4), ", ", round(ci_upper[1:7], 4), ")"),
  Risk_Maintain   = point_estimates_raw[8:14],
  Risk_Maintain_CI= paste0("(", round(ci_lower[8:14], 4), ", ", round(ci_upper[8:14], 4), ")"),
  RR              = point_estimates_raw[15:21],
  RR_CI           = paste0("(", round(ci_lower[15:21], 4), ", ", round(ci_upper[15:21], 4), ")"),
  RD              = point_estimates_raw[22:28],
  RD_CI           = paste0("(", round(ci_lower[22:28], 4), ", ", round(ci_upper[22:28], 4), ")")
)

# print(res_ci_primary)
# write.csv(res_ci_primary, "results/ccw_primary_results.csv", row.names = FALSE)
cat("\n=== Primary Analysis Completed ===\n")
