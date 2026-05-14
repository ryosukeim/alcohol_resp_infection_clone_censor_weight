# ============================================================================
# Script: 00_functions.R
# Description: This script contains shared configurations and functions 
#              for the Clone-Censor-Weight (CCW) analysis.
# ============================================================================

library(dplyr)
library(tidyr)

# ============================================================================
# 1. Global Configurations
# ============================================================================

# Define covariates used for IPCW and IPTW adjustments
vars_covariates <- c("bmi", "smoke", "htn_meds", "chf", "stroke", "cancer", "diabetes", 
                     "cirrhosis", "depression", "parkinsons", "exercise", "age", "mv", 
                     "vc", "ve", "RACE", "bronchitis_b", "copd", "asthma", "AHEI_Score", 
                     "alcohol_b")

# Formula components for current and lagged covariates
covars_current <- paste(vars_covariates, collapse = " + ")
covars_lag     <- paste(paste0(vars_covariates, "_lag"), collapse = " + ")

# For IPCW (Lag only: L_{t-1} -> C_t)
covars_formula_ipcw <- covars_lag

# For IPTW (Current + Lag: L_t + L_{t-1} -> A_t)
covars_formula_iptw <- paste(covars_current, covars_lag, sep = " + ")


# ============================================================================
# 2. Shared Functions
# ============================================================================

#' Calculate Inverse Probability of Treatment Weight (IPTW)
#' 
#' @param df Dataframe containing the cohort data
#' @param t_val Specific time point for IPTW calculation (e.g., 3 or 8)
#' @param f_den Formula for the denominator of the IPTW
#' @param f_num Formula for the numerator of the IPTW
#' @param int_threshold Intervention threshold (default 3: alcohol < 3 is intervention 1)
#' @return Dataframe mapping MIDA to the calculated IPTW and intervention status
calc_iptw <- function(df, t_val, f_den, f_num, int_threshold = 3) {
  d_t <- df %>% 
    filter(time == t_val, uncensored == 1) %>%
    mutate(is_int = case_when(
      alcohol < int_threshold ~ 1, 
      alcohol >= int_threshold ~ 0, 
      TRUE ~ NA_real_
    )) %>%
    filter(!is.na(is_int))
  
  if(nrow(d_t) == 0) {
    return(data.frame(mida = integer(), w_iptw = numeric(), is_int = numeric()))
  }
  
  # Fit logistic regression models safely
  fit_den <- tryCatch(glm(f_den, data = d_t, family = binomial(), na.action = na.exclude), error=function(e) NULL)
  fit_num <- tryCatch(glm(f_num, data = d_t, family = binomial(), na.action = na.exclude), error=function(e) NULL)
  
  if(is.null(fit_den) | is.null(fit_num)) {
    return(data.frame(mida = integer(), w_iptw = numeric(), is_int = numeric()))
  }
  
  # Predict probabilities and calculate IPTW
  d_t %>%
    mutate(
      p_den = predict(fit_den, type = "response"),
      p_num = predict(fit_num, type = "response"),
      w_iptw = if_else(is_int == 1, p_num / p_den, (1 - p_num) / (1 - p_den))
    ) %>% select(mida, w_iptw, is_int)
}

#' Run Clone-Censor-Weight Pipeline
#' 
#' @param data The base imputed dataset
#' @param indices Optional. Row indices for bootstrap sampling.
#' @param outcome_var The name of the outcome variable (default: comp_event_all)
#' @param f_den_ipcw Formula for IPCW denominator
#' @param f_num_ipcw Formula for IPCW numerator
#' @param f_den_iptw Formula for IPTW denominator
#' @param f_num_iptw Formula for IPTW numerator
#' @param return_full_data If TRUE, returns the weighted dataset instead of risk estimates
#' @param int_threshold Threshold for intervention (default 3)
#' @param trunc_weight_p Percentile for weight truncation (default 1.0, no truncation)
#' @param no_ay_assumption If TRUE, implements the No A->Y assumption (extends grace period smoothing to Time 3)
#' @return A numeric vector of risk estimates (if return_full_data = FALSE), or a dataframe (if TRUE)
run_ccw_pipeline <- function(data, indices = NULL, outcome_var = "comp_event_all",
                             f_den_ipcw, f_num_ipcw, f_den_iptw, f_num_iptw,
                             return_full_data = FALSE, int_threshold = 3, trunc_weight_p = 1.0, no_ay_assumption = FALSE) {
  
  # --- A. Bootstrap ID Sampling ---
  if (!is.null(indices)) {
    unique_ids <- unique(data$mida)
    selected_ids <- unique_ids[indices]
    id_map <- data.frame(mida = selected_ids, new_id = seq_along(selected_ids))
    d_base <- data %>% filter(mida %in% selected_ids) %>%
      right_join(id_map, by = "mida", relationship = "many-to-many") %>%
      select(-mida) %>% rename(mida = new_id)
  } else {
    d_base <- data
  }
  
  # --- B. Grid Expansion & Processing ---
  grid_ccw <- expand.grid(mida = unique(d_base$mida), time = 0:max(data$time))
  
  data_proc <- grid_ccw %>%
    left_join(d_base %>% select(-any_of(c("time_all_death"))), by = c("mida", "time")) %>%
    arrange(mida, time) %>% group_by(mida) %>%
    mutate(
      temp_event_time = if_else(time > 0 & .data[[outcome_var]] == 1, time, 999),
      first_event_time = min(temp_event_time, na.rm = TRUE)
    ) %>% filter(time <= first_event_time) %>%
    mutate(
      cens_alc_t3  = if_else(time == 3 & is.na(alcohol), TRUE, FALSE),
      cens_alc_t8  = if_else(time == 8 & is.na(alcohol), TRUE, FALSE),
      cens_row     = is.na(age),
      censored_inst = if_else(cens_alc_t3 | cens_alc_t8 | cens_row, 1, 0),
      censored_cum  = cumsum(censored_inst),
      uncensored    = if_else(censored_cum == 0, 1, 0),
      uncensored_lag = lag(uncensored, default = 1)
    ) %>%
    fill(all_of(c("alcohol", vars_covariates)), .direction = "downup") %>%
    mutate(
      alcohol_lag = lag(alcohol, default = first(alcohol)),
      across(all_of(vars_covariates), ~ lag(., default = first(.)), .names = "{.col}_lag")
    ) %>% ungroup() %>% select(-temp_event_time, -first_event_time)

  # --- C. Weight Calculation ---
  d_ipcw <- data_proc %>% filter(uncensored_lag == 1, time > 0)
  if(nrow(d_ipcw) == 0) return(rep(NA, 24))
  
  fit_den_ipcw <- tryCatch(glm(f_den_ipcw, data = d_ipcw, family = binomial(), na.action = na.exclude), error=function(e) NULL)
  fit_num_ipcw <- tryCatch(glm(f_num_ipcw, data = d_ipcw, family = binomial(), na.action = na.exclude), error=function(e) NULL)
  if(is.null(fit_den_ipcw) | is.null(fit_num_ipcw)) return(rep(NA, 24))
  
  d_ipcw$w_ipcw_inst <- ifelse(is.na(predict(fit_num_ipcw, type="response")) | is.na(predict(fit_den_ipcw, type="response")), 
                               1, predict(fit_num_ipcw, type="response") / predict(fit_den_ipcw, type="response"))
  
  d_w1 <- data_proc %>% left_join(d_ipcw %>% select(mida, time, w_ipcw_inst), by = c("mida", "time")) %>%
    mutate(w_ipcw_inst = replace_na(w_ipcw_inst, 1)) %>% arrange(mida, time) %>% group_by(mida) %>% 
    mutate(w_cens_cum = cumprod(w_ipcw_inst)) %>% ungroup()
  
  # IPTW
  data_iptw_t3 <- calc_iptw(d_w1, 3, f_den_iptw, f_num_iptw, int_threshold) %>% rename(w_iptw_t3 = w_iptw)
  data_iptw_t8 <- calc_iptw(d_w1, 8, f_den_iptw, f_num_iptw, int_threshold) %>% rename(w_iptw_t8 = w_iptw, is_int_t8 = is_int)
  
  # Grace period evaluation changes based on NO A->Y assumption
  grace_period_time <- if_else(no_ay_assumption, 3, 2)
  
  d_full <- d_w1 %>% left_join(data_iptw_t3, by = "mida") %>% left_join(data_iptw_t8, by = "mida") %>%
    group_by(mida) %>% fill(is_int, .direction = "updown") %>% fill(is_int_t8, .direction = "updown") %>% ungroup() %>%
    mutate(w_final = w_cens_cum * if_else(time <= grace_period_time, 1, replace_na(w_iptw_t3, 1)) * if_else(time < 8, 1, replace_na(w_iptw_t8, 1)))

  # Weight Truncation
  if (trunc_weight_p < 1.0) {
    w_cutoff <- quantile(d_full$w_final, probs = trunc_weight_p, na.rm = TRUE)
    d_full <- d_full %>% mutate(w_final = pmin(w_final, w_cutoff))
  }

  if(return_full_data) {
    return(d_full)
  }

  # --- D. Clone & Outcome Regression ---
  d_ccw <- d_full %>% filter(uncensored == 1, !is.na(w_final))
  
  c1 <- d_ccw %>% mutate(arm = 1, w_ccw = case_when(
    time <= grace_period_time ~ w_cens_cum, 
    time > grace_period_time & time < 8 & is_int %in% 1 ~ w_final, 
    time >= 8 & is_int %in% 1 & is_int_t8 %in% 1 ~ w_final, 
    TRUE ~ 0))
  
  c0 <- d_ccw %>% mutate(arm = 0, w_ccw = case_when(
    time <= grace_period_time ~ w_cens_cum, 
    time > grace_period_time & time < 8 & is_int %in% 0 ~ w_final, 
    time >= 8 & is_int %in% 0 & is_int_t8 %in% 0 ~ w_final, 
    TRUE ~ 0))
    
  d_mod <- bind_rows(c1, c0) %>% filter(w_ccw > 0, time > 0)
  
  if(nrow(d_mod) == 0) return(rep(NA, 24))
  
  # Outcome Model
  f_out <- as.formula(paste(outcome_var, "~ arm * (time + I(time^2))"))
  fit_out <- tryCatch(glm(f_out, data = d_mod, weights = w_ccw, family = quasibinomial()), error=function(e) NULL)
  
  if(is.null(fit_out)) return(rep(NA, 24))
  
  # Predict risks
  p1 <- tryCatch(sapply(1:9, function(t) predict(fit_out, newdata = data.frame(time = t, arm = 1), type = "response")), error=function(e) rep(NA, 9))
  p0 <- tryCatch(sapply(1:9, function(t) predict(fit_out, newdata = data.frame(time = t, arm = 0), type = "response")), error=function(e) rep(NA, 9))
  
  if(any(is.na(p1)) | any(is.na(p0))) return(rep(NA, 24))
  
  p1_adj <- p1
  p0_adj <- p0
  
  # Equalize risks for both arms during grace period
  grace_idx <- 1:grace_period_time
  p1_adj[grace_idx] <- (p1[grace_idx] + p0[grace_idx]) / 2 
  p0_adj[grace_idx] <- p1_adj[grace_idx]

  # Extract results (Time 3 to 9 or 4 to 9 depending on assumption)
  extract_start <- grace_period_time + 1
  risk1 <- (1 - cumprod(1 - p1_adj))[extract_start:9]
  risk0 <- (1 - cumprod(1 - p0_adj))[extract_start:9]
  
  # Ensure return vector is always size 28 by padding NAs if needed
  # For SA8, it returns 24 elements normally, but we pad it to 28 so matrix rows match.
  res_vec <- c(risk1, risk0, risk1 / risk0, risk1 - risk0)
  if (length(res_vec) < 28) {
    res_vec <- c(rep(NA, 28 - length(res_vec)), res_vec)
  }
  return(res_vec)
}
