# ============================================================================
# Script: 03_table_1.R
# Description: Generates Unweighted and Weighted Baseline Characteristics (Table 1)
# ============================================================================

# 0. Load Libraries and Functions
# ============================================================================
library(dplyr)
library(tableone)
library(survey)

# Source the shared functions (for running CCW pipeline if we need the weights)
source("scripts/00_functions.R")

# 1. Load Data
# ============================================================================
# Assign datasets generated from the CCW pipeline (e.g., from 01_primary_analysis.R)
df_imputed <- final_long_fixed       # Represents raw/unimputed baseline cohort
df_weighted <- data_full_comp_all_pp # Represents the dataset with w_final calculated

# Identify the Analytic Cohort
ids_t0 <- df_imputed %>% 
  filter(time == 0, alcohol >= 3) %>% 
  pull(mida) %>% 
  unique()

valid_ids_t3 <- df_weighted %>%
  filter(time == 3, uncensored == 1) %>%
  pull(mida) %>%
  unique()

# 2. Define Variables for Table 1
# ============================================================================
vars_t1 <- c("age", "bmi", "AHEI_Score", "RACE", "smoke", "exercise", "asthma", "copd", 
             "diabetes", "htn_meds", "cancer", "chf", "stroke", 
             "cirrhosis", "depression", "parkinsons", "bronchitis_b")

catVars <- c("RACE", "smoke", "exercise", "asthma", "copd", "diabetes", 
             "htn_meds", "cancer", "chf", "stroke", 
             "cirrhosis", "depression", "parkinsons", "bronchitis_b")

# 3. Unweighted Table 1 (Raw Baseline)
# ============================================================================
cat("\n--- Generating Unweighted Table 1 ---\n")

df_unweighted <- df_imputed %>%
  filter(mida %in% ids_t0, time == 0)

tab1_unweighted <- CreateTableOne(vars = vars_t1, data = df_unweighted, factorVars = catVars)
print(tab1_unweighted, showAllLevels = TRUE, smd = FALSE)

# 4. Weighted Table 1 (Imputed Data + IPCW/IPTW Weights at Year 3)
# ============================================================================
cat("\n--- Generating Weighted Table 1 (Year 3) ---\n")

# Prepare Imputed Dataset and Join Weights
df_strat_weighted <- df_weighted %>% 
  filter(time == 3, mida %in% valid_ids_t3) %>%
  mutate(Arm_Label = if_else(is_int == 1, "Reduction Strategy", "Maintenance Strategy"))

# Create Survey Design object with w_final
design_weighted <- svydesign(ids = ~1, data = df_strat_weighted, weights = ~w_final)

# Generate Weighted Table 1 stratified by Arm
tab1_weighted <- svyCreateTableOne(vars = vars_t1, strata = "Arm_Label", 
                                   data = design_weighted, factorVars = catVars, test = FALSE)

print(tab1_weighted, showAllLevels = TRUE, smd = TRUE)

