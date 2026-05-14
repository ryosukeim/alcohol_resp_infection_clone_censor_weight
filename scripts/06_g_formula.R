# ============================================================================
# Script: 06_g_formula.R
# Description: Parametric g-formula analysis (Sensitivity Analysis 9)
# ============================================================================

# 0. Load Libraries and Setup
# ============================================================================
library(dplyr)
library(tidyr)
source("scripts/00_functions.R")

# Ensure fully imputed data is assigned to the variable used in the script
data_base_comp_all <- df_imputed 

# ==============================================================================
# 0. Configuration & Variable Definitions
# ==============================================================================
vars_fixed <- c("age", "mv", "vc", "ve", "RACE", "bronchitis_b", "copd", 
                "asthma", "AHEI_Score", "alcohol_b")

vars_tv_binary <- c("smoke", "htn_meds", "chf", "stroke", "cancer", "diabetes", 
                    "cirrhosis", "depression", "parkinsons")

vars_tv_cont <- c("bmi", "exercise")

absorbing_vars <- c("stroke", "cancer", "diabetes", "chf", "cirrhosis", "parkinsons")

val_reduce   <- 1 
val_maintain <- 3 

N_MC <- 10000
NUM_BOOTSTRAP <- 200
SEED_MAIN <- 2026

RESULT_FILE <- "results/gformula_boot_results.rds"
LOG_FILE    <- "results/gformula_progress.log"

# Create results directory if not exists
if(!dir.exists("results")) dir.create("results")

# ==============================================================================
# 0.5 Data Preparation
# ==============================================================================
cat("--- Preparing Dataset (Creating Lag Variables) ---\n")
data_ready <- data_base_comp_all %>%
  arrange(mida, time) %>%
  group_by(mida) %>%
  mutate(
    alcohol_lag = lag(alcohol, default = first(alcohol)),
    across(all_of(c(vars_tv_binary, vars_tv_cont)), ~ lag(., default = first(.)), .names = "{.col}_lag")
  ) %>%
  ungroup()

# ==============================================================================
# 0.6 Intervention Distribution
# ==============================================================================
cat("--- Calculating Intervention Distributions ---\n")
dist_reduce <- data_ready %>% 
  filter(alcohol %in% c(1, 2)) %>% 
  count(alcohol) %>% 
  mutate(prob = n / sum(n))

dist_maintain <- data_ready %>% 
  filter(alcohol >= 3) %>% 
  count(alcohol) %>% 
  mutate(prob = n / sum(n))

# ==============================================================================
# 1. Fit Pooled Models
# ==============================================================================
fit_gformula_models <- function(data) {
  models <- list()
  d_model <- data %>% filter(time > 0)
  
  f_L_rhs <- paste(c("time * alcohol", 
                     paste0(c(vars_tv_binary, vars_tv_cont), "_lag"), 
                     vars_fixed), collapse = " + ")
                   
  for (v in vars_tv_cont) {
    f <- as.formula(paste(v, "~", f_L_rhs))
    models[[v]] <- lm(f, data = d_model)
    models[[paste0(v, "_res")]] <- residuals(models[[v]]) 
  }
  
  for (v in vars_tv_binary) {
    f <- as.formula(paste(v, "~", f_L_rhs))
    models[[v]] <- tryCatch(
      glm(f, family = binomial(), data = d_model),
      error = function(e) { warning(paste("Error fitting model for", v)); return(NULL) }
    )
  }

  f_alc_rhs <- paste(c("time", vars_tv_binary, vars_tv_cont, "alcohol_lag", 
                       paste0(c(vars_tv_binary, vars_tv_cont), "_lag"), 
                       vars_fixed), collapse = " + ")
  
  f_alc <- as.formula(paste("alcohol ~", f_alc_rhs))
  models[["alcohol"]] <- lm(f_alc, data = d_model)
  models[["alcohol_res"]] <- residuals(models[["alcohol"]])
  
  d_model_outcome <- d_model %>%
    arrange(mida, time) %>%
    group_by(mida) %>%
    filter(cumsum(lag(comp_event_all, default = 0)) == 0) %>%
    ungroup()
  
  f_out_rhs <- paste(c("time * alcohol", vars_tv_binary, vars_tv_cont, vars_fixed), collapse = " + ")
  f_out <- as.formula(paste("comp_event_all ~", f_out_rhs))
  
  models[["outcome"]] <- glm(f_out, family = binomial(), data = d_model_outcome)
  
  return(models)
}

# ==============================================================================
# 2. Monte Carlo Simulation Step
# ==============================================================================
simulate_regime <- function(sim_pop_base, models, arm_strategy) {
  sim_pop <- sim_pop_base
  n_mc <- nrow(sim_pop)
  
  prob_surv <- rep(1, n_mc) 
  risk_results <- numeric(9)
  
  for (t in 1:9) {
    sim_pop[["alcohol_lag"]] <- sim_pop[["alcohol"]]
    for (v in c(vars_tv_binary, vars_tv_cont)) {
      sim_pop[[paste0(v, "_lag")]] <- sim_pop[[v]]
    }
    sim_pop$time <- t
    
    for (v in vars_tv_cont) {
      sim_pop[[v]] <- predict(models[[v]], newdata = sim_pop) + 
                      sample(models[[paste0(v, "_res")]], n_mc, replace = TRUE)
      
      if (v == "exercise") {
        sim_pop[[v]] <- ifelse(sim_pop[[v]] < 0, 0, sim_pop[[v]])
        sim_pop[[v]] <- ifelse(sim_pop[[v]] > 4, 4, sim_pop[[v]])
      }
      if (v == "bmi") {
        sim_pop[[v]] <- ifelse(sim_pop[[v]] < 15, 15, sim_pop[[v]])
        sim_pop[[v]] <- ifelse(sim_pop[[v]] > 60, 60, sim_pop[[v]])
      }
    }
    
    for (v in vars_tv_binary) {
      if(!is.null(models[[v]])) {
        p_bin <- predict(models[[v]], newdata = sim_pop, type = "response")
        new_draw <- rbinom(n_mc, 1, p_bin)
        
        if (v %in% absorbing_vars) {
          sim_pop[[v]] <- ifelse(sim_pop[[paste0(v, "_lag")]] == 1, 1, new_draw)
        } else {
          sim_pop[[v]] <- new_draw
        }
      }
    }

    pred_alc <- predict(models[["alcohol"]], newdata = sim_pop) + 
                sample(models[["alcohol_res"]], n_mc, replace = TRUE)
    sim_pop$alcohol_natural <- round(pred_alc)
    
    sim_pop$alcohol_natural <- ifelse(sim_pop$alcohol_natural < 1, 1, sim_pop$alcohol_natural)
    sim_pop$alcohol_natural <- ifelse(sim_pop$alcohol_natural > 7, 7, sim_pop$alcohol_natural)
    
    if (t < 3) {
      sim_pop$alcohol <- sim_pop$alcohol_natural
      
    } else {
      if (arm_strategy == 1) {
        needs_intervention <- !(sim_pop$alcohol_natural %in% c(1, 2))
        if (any(needs_intervention)) {
          n_need <- sum(needs_intervention)
          sim_pop$alcohol[needs_intervention] <- sample(dist_reduce$alcohol, size = n_need, replace = TRUE, prob = dist_reduce$prob)
        }
        sim_pop$alcohol[!needs_intervention] <- sim_pop$alcohol_natural[!needs_intervention]
        
      } else {
        needs_intervention <- sim_pop$alcohol_natural < 3
        if (any(needs_intervention)) {
          n_need <- sum(needs_intervention)
          sim_pop$alcohol[needs_intervention] <- sample(dist_maintain$alcohol, size = n_need, replace = TRUE, prob = dist_maintain$prob)
        }
        sim_pop$alcohol[!needs_intervention] <- sim_pop$alcohol_natural[!needs_intervention]
      }
    }
    
    p_event <- predict(models[["outcome"]], newdata = sim_pop, type = "response")
    prob_surv <- prob_surv * (1 - p_event)
    risk_results[t] <- 1 - mean(prob_surv)
  }
  
  return(risk_results)
}

# ==============================================================================
# 3. Core Execution Function (1 Bootstrap Iteration)
# ==============================================================================
run_one_iteration <- function(data_ready) {
  unique_ids <- unique(data_ready$mida)
  selected_ids <- sample(unique_ids, length(unique_ids), replace = TRUE)
  
  d_boot <- data_ready %>% 
    inner_join(data.frame(mida = selected_ids), by = "mida", relationship = "many-to-many") %>%
    mutate(mida = paste0(mida, "_", row_number())) 
  
  models <- fit_gformula_models(d_boot)
  d_t0 <- d_boot %>% filter(time == 0)
  
  idx <- sample(1:nrow(d_t0), size = N_MC, replace = TRUE)
  sim_pop_base <- d_t0[idx, ] %>% mutate(id = 1:N_MC)
  
  risk1 <- simulate_regime(sim_pop_base, models, arm_strategy = 1)
  risk0 <- simulate_regime(sim_pop_base, models, arm_strategy = 0)
  
  risk1_out <- risk1[3:9]
  risk0_out <- risk0[3:9]
  
  return(c(risk1_out, risk0_out, risk1_out / risk0_out, risk1_out - risk0_out))
}

# ==============================================================================
# Point Estimate
# ==============================================================================
run_point_estimate <- function(data_ready) {
  cat("  Fitting models on original data...\n")
  models <- fit_gformula_models(data_ready)
  
  d_t0 <- data_ready %>% filter(time == 0)
  
  idx <- sample(1:nrow(d_t0), size = N_MC, replace = TRUE)
  sim_pop_base <- d_t0[idx, ] %>% mutate(id = 1:N_MC)
  
  cat("  Simulating Reduce strategy...\n")
  risk1 <- simulate_regime(sim_pop_base, models, arm_strategy = 1)
  
  cat("  Simulating Maintain strategy...\n")
  risk0 <- simulate_regime(sim_pop_base, models, arm_strategy = 0)
  
  risk1_out <- risk1[3:9]
  risk0_out <- risk0[3:9]
  
  return(c(risk1_out, risk0_out, risk1_out / risk0_out, risk1_out - risk0_out))
}

cat("\n--- Running Quick Point Estimate ---\n")
set.seed(SEED_MAIN)
point_est_raw <- run_point_estimate(data_ready)
point_est_table <- data.frame(
  Time = 3:9,
  Risk_Reduce   = round(point_est_raw[1:7], 4),
  Risk_Maintain = round(point_est_raw[8:14], 4),
  RR            = round(point_est_raw[15:21], 4),
  RD            = round(point_est_raw[22:28], 4)
)
print(point_est_table)

# ==============================================================================
# 4. Custom Bootstrap Loop with Checkpointing
# ==============================================================================
cat("\n--- Starting Robust Bootstrap with Checkpointing ---\n")

if (file.exists(RESULT_FILE)) {
  boot_results_list <- readRDS(RESULT_FILE)
  start_b <- length(boot_results_list) + 1
  msg <- paste(Sys.time(), "- Found existing results. Resuming from iteration", start_b)
  cat(msg, "\n")
  write(msg, file = LOG_FILE, append = TRUE)
} else {
  boot_results_list <- list()
  start_b <- 1
  msg <- paste(Sys.time(), "- Starting new bootstrap process from iteration 1")
  cat(msg, "\n")
  write(msg, file = LOG_FILE, append = FALSE) 
}

set.seed(SEED_MAIN)

if (start_b <= NUM_BOOTSTRAP) {
  for (b in start_b:NUM_BOOTSTRAP) {
    
    iter_start_time <- Sys.time()
    msg <- paste("Starting iter", b, "/", NUM_BOOTSTRAP, "at", iter_start_time)
    cat(msg, "\n")
    write(msg, file = LOG_FILE, append = TRUE)
    
    res <- tryCatch({
      run_one_iteration(data_ready) 
    }, error = function(e) {
      err_msg <- paste("ERROR in iter", b, ":", e$message)
      cat(err_msg, "\n")
      write(err_msg, file = LOG_FILE, append = TRUE)
      return(rep(NA, 28)) 
    })
    
    boot_results_list[[b]] <- res
    saveRDS(boot_results_list, RESULT_FILE) 
    
    iter_end_time <- Sys.time()
    duration <- round(difftime(iter_end_time, iter_start_time, units = "mins"), 2)
    msg <- paste("Finished iter", b, "in", duration, "mins.\n")
    cat(msg)
    write(msg, file = LOG_FILE, append = TRUE)
  }
}

# ==============================================================================
# 5. Result Summarization (Wide Format)
# ==============================================================================
cat("\n--- Bootstrap Completed: Generating Summary Table ---\n")

boot_mat <- do.call(rbind, boot_results_list)

ci_lower <- apply(boot_mat, 2, quantile, probs = 0.025, na.rm = TRUE)
ci_upper <- apply(boot_mat, 2, quantile, probs = 0.975, na.rm = TRUE)

# Point Estimate
set.seed(SEED_MAIN)
point_est_raw <- run_point_estimate(data_ready)

format_ci <- function(est, lower, upper) {
  sprintf("%.4f (%.4f, %.4f)", est, lower, upper)
}

summary_table_wide <- data.frame(
  Time = 3:9,
  Risk_Reduce   = format_ci(point_est_raw[1:7],   ci_lower[1:7],   ci_upper[1:7]),
  Risk_Maintain = format_ci(point_est_raw[8:14],  ci_lower[8:14],  ci_upper[8:14]),
  RR            = format_ci(point_est_raw[15:21], ci_lower[15:21], ci_upper[15:21]),
  RD            = format_ci(point_est_raw[22:28], ci_lower[22:28], ci_upper[22:28])
)

print(summary_table_wide)
write.csv(summary_table_wide, "results/gformula_bootstrap.csv", row.names = FALSE)
