library(doParallel)
library(foreach)

# ==============================================================================
# 1. Helper Functions: Log Difference, Gamma MLE Solver, and Standalone Timers
# ==============================================================================

# Calculate sample statistic L = log(mean(X)) - mean(log(X))
calc_L <- function(x) {
  return(log(mean(x)) - mean(log(x)))
}

# Gamma Shape Parameter (alpha) MLE Solver via uniroot
alpha_MLE_estimate_gamma <- function(L_val) {
  if (is.na(L_val) || L_val <= 0) return(NA)
  
  res <- uniroot(function(a) log(a) - digamma(a) - L_val, 
                 lower = 1e-8, upper = 1e5, tol = 1e-7)
  return(res$root)
}

# --- Standalone Function for Phase 2: Pure Resampling Overhead for Gamma (T_perm) ---
measure_t_perm_gamma <- function(data1, data2, B = 10000, perm_seed = NULL) {
  n1 <- length(data1)
  n2 <- length(data2)
  N <- n1 + n2
  combined <- c(data1, data2)
  
  if (!is.null(perm_seed)) set.seed(perm_seed)
  t_start <- proc.time()
  for (i in 1:B) {
    idx <- sample.int(N, n1)
    L1_star <- calc_L(combined[idx])
    L2_star <- calc_L(combined[-idx])
  }
  t_end <- proc.time()
  
  return(as.numeric((t_end - t_start)["elapsed"]))
}

# Decomposed Standard Permutation Test for Gamma Distribution
perm_standard_gamma_decomposed <- function(data1, data2, B = 10000, perm_seed = NULL, t_perm = NULL) {
  # Phase 1: Setup Overhead (T_setup)
  t_setup_start <- proc.time()
  n1 <- length(data1)
  n2 <- length(data2)
  N <- n1 + n2
  combined <- c(data1, data2)
  
  obs_L1 <- calc_L(data1)
  obs_L2 <- calc_L(data2)
  obs_diff <- alpha_MLE_estimate_gamma(obs_L1) - alpha_MLE_estimate_gamma(obs_L2)
  
  t_setup_end <- proc.time()
  t_setup <- as.numeric((t_setup_end - t_setup_start)["elapsed"])
  
  # Phase 2: Compute T_perm via standalone function if not pre-calculated
  if (is.null(t_perm)) {
    t_perm <- measure_t_perm_gamma(data1, data2, B = B, perm_seed = perm_seed)
  }
  
  # Phase 3: Standard Loop Execution
  if (!is.null(perm_seed)) set.seed(perm_seed)
  t_loop_start <- proc.time()
  count <- 0
  for (i in 1:B) {
    idx <- sample.int(N, n1)
    L1_star <- calc_L(combined[idx])
    L2_star <- calc_L(combined[-idx])
    
    t_star <- alpha_MLE_estimate_gamma(L1_star) - alpha_MLE_estimate_gamma(L2_star)
    if (t_star >= obs_diff) count <- count + 1
  }
  t_loop_end <- proc.time()
  t_loop <- as.numeric((t_loop_end - t_loop_start)["elapsed"])
  
  # Calculate Total Time and Isolated Optimizer Time
  t_total <- t_setup + t_loop
  t_opt <- max(0, t_loop - t_perm)
  
  share_setup <- if (t_total > 0) (t_setup / t_total) * 100 else 0
  share_perm  <- if (t_total > 0) (t_perm / t_total) * 100 else 0
  share_opt   <- if (t_total > 0) (t_opt / t_total) * 100 else 0 # Amdahl's Law Ceiling
  
  return(list(
    p_value = (count + 1) / (B + 1),
    obs_diff = obs_diff,
    t_setup = t_setup,
    t_perm = t_perm,
    t_opt = t_opt,
    t_total = t_total,
    share_setup = share_setup,
    share_perm = share_perm,
    share_opt = share_opt
  ))
}

# Decomposed MVT-Pruning Permutation Test for Gamma (Sign-Based)
perm_mvt_gamma_decomposed <- function(data1, data2, B = 10000, perm_seed = NULL) {
  t_start <- proc.time()
  n1 <- length(data1)
  n2 <- length(data2)
  N <- n1 + n2
  combined <- c(data1, data2)
  
  obs_L1 <- calc_L(data1)
  obs_L2 <- calc_L(data2)
  obs_diff <- alpha_MLE_estimate_gamma(obs_L1) - alpha_MLE_estimate_gamma(obs_L2)
  
  count <- 0
  skip_count <- 0
  solver_calls <- 0
  
  if (!is.null(perm_seed)) set.seed(perm_seed)
  
  for (i in 1:B) {
    idx <- sample.int(N, n1)
    L1_star <- calc_L(combined[idx])
    L2_star <- calc_L(combined[-idx])
    delta_L <- L1_star - L2_star
    
    skip_solver <- FALSE
    
    # Global Sign-based MVT Pruning Logic for Gamma
    # Since f'(alpha) < 0 globally, Delta alpha and Delta L always have opposite signs
    if (obs_diff > 0 && delta_L >= 0) {
      skip_solver <- TRUE
    } else if (obs_diff <= 0 && delta_L <= 0) {
      count <- count + 1
      skip_solver <- TRUE
    }
    
    if (skip_solver) {
      skip_count <- skip_count + 1
    } else {
      # Unpruned iteration: invoke uniroot numerical optimizer
      solver_calls <- solver_calls + 1
      t_star <- alpha_MLE_estimate_gamma(L1_star) - alpha_MLE_estimate_gamma(L2_star)
      if (t_star >= obs_diff) count <- count + 1
    }
  }
  t_end <- proc.time()
  t_total <- as.numeric((t_end - t_start)["elapsed"])
  
  return(list(
    p_value = (count + 1) / (B + 1),
    skip_rate = skip_count / B,
    solver_calls = solver_calls,
    t_total = t_total,
    obs_diff = obs_diff
  ))
}

# Utility Function for Summary Statistics
calc_stats <- function(vec) {
  vec_clean <- vec[!is.na(vec)]
  if (length(vec_clean) == 0) return(c(Mean = NA, SD = NA, CI_Lower = NA, CI_Upper = NA))
  m <- mean(vec_clean)
  s <- sd(vec_clean)
  n <- length(vec_clean)
  se <- s / sqrt(n)
  return(c(Mean = m, SD = s, CI_Lower = m - 1.96 * se, CI_Upper = m + 1.96 * se))
}

# ==============================================================================
# 2. Main Simulation Pipeline for Gamma (Parallel Execution)
# ==============================================================================
base_seed <- 12345
set.seed(base_seed)

n1_sample <- 100
n2_sample <- 100
B_perm <- 10000   
N_sim <- 1000     
shape2_fixed <- 4.0
rate_param <- 1.0
shape1_seq <- seq(0.25, 6, by = 0.25)

no_cores <- detectCores() - 1  
cl <- makeCluster(no_cores)
registerDoParallel(cl)

cat("============================================\n")
cat("Starting Parallel Gamma Simulation on", no_cores, "cores\n")
cat("Parameters: n =", n1_sample, n2_sample, ", B_total =", B_perm_total, ", N_sim =", N_sim, "\n")
cat("Base Master Seed:", base_seed, "\n")
cat("============================================\n")

final_summary_results <- data.frame()
final_raw_results <- data.frame()

s1_idx <- 0
for (s1 in shape1_seq) {
  s1_idx <- s1_idx + 1
  cat(sprintf("[%d/%d] Running shape1 = %.1f ... ", s1_idx, length(shape1_seq), s1))
  
  sim_results <- foreach(
    iter = 1:N_sim, 
    .combine = rbind, 
    .export = c("calc_L", "alpha_MLE_estimate_gamma", "measure_t_perm_gamma", 
                "perm_standard_gamma_decomposed", "perm_mvt_gamma_decomposed")
  ) %dopar% {
    
    # 1. Unique Dynamic Seed per Iteration
    iter_seed <- base_seed + (s1_idx * 100000) + iter
    set.seed(iter_seed)
    
    # 2. Generate Random Gamma Samples
    d1 <- rgamma(n1_sample, shape = s1, rate = rate_param)
    d2 <- rgamma(n2_sample, shape = shape2_fixed, rate = rate_param)
    
    # 3. Dedicated Seed for Paired Permutation Resampling
    perm_seed <- iter_seed + 99999
    
    # 4. Measure T_perm independently
    t_perm_val <- measure_t_perm_gamma(d1, d2, B = B_perm, perm_seed = perm_seed)
    
    # 5. Run Standard & MVT Tests
    res_std <- perm_standard_gamma_decomposed(d1, d2, B = B_perm, perm_seed = perm_seed, t_perm = t_perm_val)
    res_mvt <- perm_mvt_gamma_decomposed(d1, d2, B = B_perm, perm_seed = perm_seed)
    
    # 6. Compute Metrics
    prune_rate <- res_mvt$skip_rate * 100
    time_red   <- if (res_std$t_total > 0) (1 - res_mvt$t_total / res_std$t_total) * 100 else NA_real_
    
    c(
      s1,                      # 1. Shape1
      shape2_fixed,            # 2. Shape2
      iter,                    # 3. Simulation_Iter
      iter_seed,               # 4. Used_Iter_Seed
      res_std$p_value,         # 5. P_Value_Std
      res_mvt$p_value,         # 6. P_Value_MVT
      res_std$t_total,         # 7. Time_Total_Std_sec
      res_mvt$t_total,         # 8. Time_Total_MVT_sec
      time_red,                # 9. Time_Reduction_Pct
      prune_rate,              # 10. Prune_Rate_Pct
      res_std$t_setup,         # 11. Time_Setup_sec
      res_std$t_perm,          # 12. Time_Perm_sec
      res_std$t_opt,           # 13. Time_Opt_sec
      res_std$share_setup,     # 14. Share_Setup_Pct
      res_std$share_perm,      # 15. Share_Perm_Pct
      res_std$share_opt        # 16. Share_Opt_Pct_Ceiling
    )
  }
  
  iter_raw_df <- as.data.frame(sim_results)
  colnames(iter_raw_df) <- c(
    "Shape1", "Shape2", "Simulation_Iter", "Used_Iter_Seed",
    "P_Value_Std", "P_Value_MVT", 
    "Time_Total_Std_sec", "Time_Total_MVT_sec", "Time_Reduction_Pct", "Prune_Rate_Pct",
    "Time_Setup_sec", "Time_Perm_sec", "Time_Opt_sec", 
    "Share_Setup_Pct", "Share_Perm_Pct", "Share_Opt_Pct_Ceiling"
  )
  
  final_raw_results <- rbind(final_raw_results, iter_raw_df)
  
  # Summary Aggregation
  stats_p_std      <- calc_stats(iter_raw_df$P_Value_Std)
  stats_p_mvt      <- calc_stats(iter_raw_df$P_Value_MVT)
  stats_time_std   <- calc_stats(iter_raw_df$Time_Total_Std_sec)
  stats_time_mvt   <- calc_stats(iter_raw_df$Time_Total_MVT_sec)
  stats_time_red   <- calc_stats(iter_raw_df$Time_Reduction_Pct)
  stats_prune      <- calc_stats(iter_raw_df$Prune_Rate_Pct)
  stats_t_setup    <- calc_stats(iter_raw_df$Time_Setup_sec)
  stats_t_perm     <- calc_stats(iter_raw_df$Time_Perm_sec)
  stats_t_opt      <- calc_stats(iter_raw_df$Time_Opt_sec)
  stats_share_setup<- calc_stats(iter_raw_df$Share_Setup_Pct)
  stats_share_perm <- calc_stats(iter_raw_df$Share_Perm_Pct)
  stats_share_opt  <- calc_stats(iter_raw_df$Share_Opt_Pct_Ceiling)
  
  row_summary <- data.frame(
    Shape1             = s1, 
    Shape2             = shape2_fixed,
    
    P_Std_Mean         = stats_p_std["Mean"], 
    P_Std_SD           = stats_p_std["SD"], 
    
    P_MVT_Mean         = stats_p_mvt["Mean"], 
    P_MVT_SD           = stats_p_mvt["SD"], 
    
    Time_Total_Std_Mean= stats_time_std["Mean"],
    Time_Total_Std_SD  = stats_time_std["SD"],
    
    Time_Total_MVT_Mean= stats_time_mvt["Mean"],
    Time_Total_MVT_SD  = stats_time_mvt["SD"],
    
    Time_Red_Mean      = stats_time_red["Mean"],
    Time_Red_SD        = stats_time_red["SD"],
    Time_Red_95CI_L    = stats_time_red["CI_Lower"],
    Time_Red_95CI_U    = stats_time_red["CI_Upper"],
    
    Prune_Rate_Mean    = stats_prune["Mean"],
    Prune_Rate_SD      = stats_prune["SD"],
    Prune_Rate_95CI_L  = stats_prune["CI_Lower"],
    Prune_Rate_95CI_U  = stats_prune["CI_Upper"],
    
    Time_Setup_Mean    = stats_t_setup["Mean"],
    Time_Perm_Mean     = stats_t_perm["Mean"],
    Time_Opt_Mean      = stats_t_opt["Mean"],
    Time_Total_Sum_Mean= stats_t_setup["Mean"] + stats_t_perm["Mean"] + stats_t_opt["Mean"],
    
    Share_Setup_Mean   = stats_share_setup["Mean"],
    Share_Perm_Mean    = stats_share_perm["Mean"],
    
    Ceiling_Opt_Mean   = stats_share_opt["Mean"],
    Ceiling_Opt_SD     = stats_share_opt["SD"],
    Ceiling_Opt_95CI_L = stats_share_opt["CI_Lower"],
    Ceiling_Opt_95CI_U = stats_share_opt["CI_Upper"]
  )
  
  final_summary_results <- rbind(final_summary_results, row_summary)
  cat("Done!\n")
}

stopCluster(cl)

# ==========================================
# 3. Save Results
# ==========================================
csv_summary_file <- "Gamma_Simulation_Summary_s2.csv"
csv_raw_file <- "Gamma_Simulation_RawData_s2.csv"

write.csv(final_summary_results, file = csv_summary_file, row.names = FALSE)
write.csv(final_raw_results, file = csv_raw_file, row.names = FALSE)

cat("\n============================================\n")
cat("All Done! Data safely saved to:\n")
cat("- Summary File: ", csv_summary_file, "\n")
cat("- Raw Data File: ", csv_raw_file, " (Contains", nrow(final_raw_results), "rows)\n")
cat("============================================\n")