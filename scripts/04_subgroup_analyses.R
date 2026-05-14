# ============================================================================
# Script: 04_subgroup_analyses.R
# Description: Subgroup analyses for the CCW pipeline.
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

# 2. Define Subgroups
# ============================================================================
# Helper function to extract a subgroup
prepare_subgroup_data <- function(df, condition) {
  df %>% filter({{ condition }})
}

# Calculate median age for split
med_age <- median(df_imputed$age[df_imputed$time == 0], na.rm = TRUE)

# Create a list of subgroup datasets
subgroups_list <- list(
  "Age < Median"   = prepare_subgroup_data(df_imputed, age < med_age),
  "Age >= Median"  = prepare_subgroup_data(df_imputed, age >= med_age),
  "BMI < 30"       = prepare_subgroup_data(df_imputed, bmi < 30),
  "BMI >= 30"      = prepare_subgroup_data(df_imputed, bmi >= 30),
  "Never Smoker"   = prepare_subgroup_data(df_imputed, smoke == 0),
  "Ever Smoker"    = prepare_subgroup_data(df_imputed, smoke == 1),
  "Alcohol 3-5/wk" = prepare_subgroup_data(df_imputed, alcohol >= 3 & alcohol <= 5),
  "Alcohol >= 6/wk"= prepare_subgroup_data(df_imputed, alcohol >= 6)
)

# ----------------------------------------------------------------------------
# 2.1 Add Beverage Preference Subgroups if diet_food is loaded
# ----------------------------------------------------------------------------
if(exists("diet_food")) {
  alc_type_pref <- df_imputed %>%
    select(mida) %>% distinct() %>%
    left_join(diet_food %>% select(mida, beer, wine, liquor), by = "mida") %>%
    mutate(
      beer   = replace_na(beer, 0),
      wine   = replace_na(wine, 0),
      liquor = replace_na(liquor, 0)
    ) %>%
    mutate(
      max_score      = pmax(beer, wine, liquor),
      is_pref_beer   = (beer == max_score & max_score > 0),
      is_pref_wine   = (wine == max_score & max_score > 0),
      is_pref_liquor = (liquor == max_score & max_score > 0)
    )
  
  ids_pref_beer   <- alc_type_pref %>% filter(is_pref_beer == TRUE) %>% pull(mida) %>% unique()
  ids_pref_wine   <- alc_type_pref %>% filter(is_pref_wine == TRUE) %>% pull(mida) %>% unique()
  ids_pref_liquor <- alc_type_pref %>% filter(is_pref_liquor == TRUE) %>% pull(mida) %>% unique()
  
  subgroups_list[["Prefers Beer"]]   <- df_imputed %>% filter(mida %in% ids_pref_beer)
  subgroups_list[["Prefers Wine"]]   <- df_imputed %>% filter(mida %in% ids_pref_wine)
  subgroups_list[["Prefers Liquor"]] <- df_imputed %>% filter(mida %in% ids_pref_liquor)
}

# 3. Define Analysis Wrapper
# ============================================================================
#' Execute Subgroup Analysis
#' @param data Subgroup dataset
#' @param subgroup_name Name of the subgroup for logging
#' @param remove_smoke_covar If TRUE, removes 'smoke' from covariates (e.g., for smoking subgroups)
run_subgroup_analysis <- function(data, subgroup_name, remove_smoke_covar = FALSE) {
  cat("\n#########################################################\n")
  cat("### Subgroup:", subgroup_name, "\n")
  cat("#########################################################\n")
  
  # Adjust covariates if needed
  current_covars <- vars_covariates
  if (remove_smoke_covar) {
    current_covars <- setdiff(current_covars, "smoke")
  }
  
  f_covars_current <- paste(current_covars, collapse = " + ")
  f_covars_lag     <- paste(paste0(current_covars, "_lag"), collapse = " + ")
  
  f_den_ipcw_sub <- as.formula(paste("uncensored ~ time + I(time^2) + alcohol_lag +", f_covars_lag))
  f_num_ipcw_sub <- as.formula("uncensored ~ time + I(time^2) + alcohol_lag")
  f_den_iptw_sub <- as.formula(paste("is_int ~ alcohol_lag +", f_covars_current, "+", f_covars_lag))
  f_num_iptw_sub <- as.formula("is_int ~ alcohol_lag")
  
  # -- Point Estimate --
  cat("[1] Point Estimate...\n")
  pe_raw <- run_ccw_pipeline(
    data        = data, 
    outcome_var = "comp_event_all", 
    f_den_ipcw  = f_den_ipcw_sub, 
    f_num_ipcw  = f_num_ipcw_sub, 
    f_den_iptw  = f_den_iptw_sub, 
    f_num_iptw  = f_num_iptw_sub
  )
  
  # If the pipeline failed (e.g., sample too small), return NA
  if(all(is.na(pe_raw))) return(NULL)
  
  # -- Bootstrap --
  cat("[2] Running Bootstrap for 95% CI (", R_reps, " iterations)...\n", sep = "")
  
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
        outcome_var = "comp_event_all",
        f_den_ipcw  = f_den_ipcw_sub, 
        f_num_ipcw  = f_num_ipcw_sub, 
        f_den_iptw  = f_den_iptw_sub, 
        f_num_iptw  = f_num_iptw_sub
      )
    }, error = function(e) rep(NA, 28))
    
    res_list[[i]] <- res
  }
  
  res_mat <- do.call(rbind, res_list)
  ci_lower <- apply(res_mat, 2, function(x) quantile(x, 0.025, na.rm = TRUE))
  ci_upper <- apply(res_mat, 2, function(x) quantile(x, 0.975, na.rm = TRUE))
  
  # Extract Time 9 values for summary
  res_summary <- data.frame(
    Subgroup       = subgroup_name,
    Risk_Reduce    = pe_raw[7],
    Risk_Reduce_CI = paste0("(", round(ci_lower[7], 4), ", ", round(ci_upper[7], 4), ")"),
    Risk_Maintain  = pe_raw[14],
    Risk_Maintain_CI= paste0("(", round(ci_lower[14], 4), ", ", round(ci_upper[14], 4), ")"),
    RR             = pe_raw[21],
    RR_CI          = paste0("(", round(ci_lower[21], 4), ", ", round(ci_upper[21], 4), ")"),
    RD             = pe_raw[28],
    RD_CI          = paste0("(", round(ci_lower[28], 4), ", ", round(ci_upper[28], 4), ")")
  )
  
  cat("\n=== Completed:", subgroup_name, "===\n")
  return(res_summary)
}

# 4. Execute Subgroup Analyses
# ============================================================================
results_all_subgroups <- list()

for(sg_name in names(subgroups_list)) {
  
  # Check if we are running a smoking-related subgroup to remove 'smoke' from covariates
  remove_smoke <- grepl("Smoker", sg_name)
  
  res <- run_subgroup_analysis(
    data               = subgroups_list[[sg_name]], 
    subgroup_name      = sg_name, 
    remove_smoke_covar = remove_smoke
  )
  
  if(!is.null(res)) {
    results_all_subgroups[[sg_name]] <- res
  }
}

# Combine and print summary table
# df_subgroups_summary <- bind_rows(results_all_subgroups)
# print(df_subgroups_summary)
# write.csv(df_subgroups_summary, "results/ccw_subgroups_summary.csv", row.names = FALSE)
