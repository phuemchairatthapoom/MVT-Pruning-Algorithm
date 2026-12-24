library(actuar)
library(doParallel)
library(foreach)

# ==============================================================================
# 1. Helper Functions: Solver, Resampling Benchmark, and Test Functions
# ==============================================================================

# ZTP MLE Solver via Fixed-Point Iteration
lambda_MLE_estimate_ztp <- function(means) {
  if (means <= 1) return(0)
  l_old <- means
  for (n in 1:100000) {
    l_new <- means * (1 - exp(-l_old))
    if (abs(l_new - l_old) < 1e-7) return(l_new)
    l_old <- l_new
  }
  return(l_old)
}

# --- Standalone Function for Phase 2: Pure Resampling Overhead (T_perm) ---
measure_t_perm <- function(data1, data2, B = 10000, perm_seed = NULL) {
  n1 <- length(data1)
  n2 <- length(data2)
  N <- n1 + n2
  combined <- c(data1, data2)
  
  if (!is.null(perm_seed)) set.seed(perm_seed)
  t_start <- proc.time()
  for (i in 1:B) {
    idx <- sample.int(N, n1)
    m1 <- mean(combined[idx])
    m2 <- mean(combined[-idx])
  }
  t_end <- proc.time()
  
  return(as.numeric((t_end - t_start)["elapsed"]))
}

# Decomposed Standard Permutation Test
perm_standard_decomposed <- function(data1, data2, B = 10000, perm_seed = NULL, t_perm = NULL) {
  # Phase 1: Setup Overhead (T_setup)
  t_setup_start <- proc.time()
  n1 <- length(data1)
  n2 <- length(data2)
  N <- n1 + n2
  combined <- c(data1, data2)
  obs_diff <- lambda_MLE_estimate_ztp(mean(data1)) - lambda_MLE_estimate_ztp(mean(data2))
  t_setup_end <- proc.time()
  t_setup <- as.numeric((t_setup_end - t_setup_start)["elapsed"])
  
  # Phase 2: If T_perm is not pre-calculated, compute via standalone function
  if (is.null(t_perm)) {
    t_perm <- measure_t_perm(data1, data2, B = B, perm_seed = perm_seed)
  }
  
  # Phase 3: Standard Loop Execution
  if (!is.null(perm_seed)) set.seed(perm_seed)
  t_loop_start <- proc.time()
  count <- 0
  for (i in 1:B) {
    idx <- sample.int(N, n1)
    m1 <- mean(combined[idx])
    m2 <- mean(combined[-idx])
    t_star <- lambda_MLE_estimate_ztp(m1) - lambda_MLE_estimate_ztp(m2)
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

# Decomposed MVT-Pruning Permutation Test
perm_mvt_decomposed <- function(data1, data2, B = 10000, perm_seed = NULL) {
  t_start <- proc.time()
  n1 <- length(data1)
  n2 <- length(data2)
  N <- n1 + n2
  combined <- c(data1, data2)
  
  obs_diff <- lambda_MLE_estimate_ztp(mean(data1)) - lambda_MLE_estimate_ztp(mean(data2))
  count <- 0
  skip_count <- 0
  
  if (!is.null(perm_seed)) set.seed(perm_seed)
  
  for (i in 1:B) {
    idx <- sample.int(N, n1)
    m1 <- mean(combined[idx])
    m2 <- mean(combined[-idx])
    dm <- m1 - m2
    
    if (obs_diff > 0) {
      if (dm < 0) {
        skip_count <- skip_count + 1
      } else if (dm >= obs_diff) {
        count <- count + 1
        skip_count <- skip_count + 1
      } else if (2 * dm < obs_diff) {
        skip_count <- skip_count + 1
      } else {
        t_star <- lambda_MLE_estimate_ztp(m1) - lambda_MLE_estimate_ztp(m2)
        if (t_star >= obs_diff) count <- count + 1
      }
    } else {
      if (dm >= 0) {
        count <- count + 1
        skip_count <- skip_count + 1
      } else if (2 * dm >= obs_diff) {
        count <- count + 1
        skip_count <- skip_count + 1
      } else if (dm < obs_diff) {
        skip_count <- skip_count + 1
      } else {
        t_star <- lambda_MLE_estimate_ztp(m1) - lambda_MLE_estimate_ztp(m2)
        if (t_star >= obs_diff) count <- count + 1
      }
    }
  }
  t_end <- proc.time()
  t_total <- as.numeric((t_end - t_start)["elapsed"])
  
  return(list(
    p_value = (count + 1) / (B + 1),
    skip_rate = skip_count / B,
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
# 2. Main Simulation Pipeline (Parallel Execution)
# ==============================================================================
base_seed <- 12345
set.seed(base_seed)

n1_sample <- 100
n2_sample <- 100
B_perm <- 10000   
N_sim <- 1000    
lambda2_fixed <- 4
lambda1_seq <- seq(0.2, 6.0, by = 0.2)

no_cores <- detectCores() - 1  
cl <- makeCluster(no_cores)
registerDoParallel(cl)

cat("============================================\n")
cat("Starting Parallel Simulation on", no_cores, "cores\n")
cat("Parameters: n =", n1_sample, n2_sample, ", B_total =", B_perm_total, ", N_sim =", N_sim, "\n")
cat("Base Master Seed:", base_seed, "\n")
cat("============================================\n")

final_summary_results <- data.frame()
final_raw_results <- data.frame()

l1_idx <- 0
for (l1 in lambda1_seq) {
  l1_idx <- l1_idx + 1
  cat(sprintf("[%d/%d] Running lambda1 = %.1f ... ", l1_idx, length(lambda1_seq), l1))
  
  sim_results <- foreach(
    iter = 1:N_sim, 
    .combine = rbind, 
    .packages = c("actuar"),
    .export = c("lambda_MLE_estimate_ztp", "measure_t_perm", "perm_standard_decomposed", "perm_mvt_decomposed")
  ) %dopar% {
    
    # 1. Unique Dynamic Seed per Iteration
    iter_seed <- base_seed + (l1_idx * 100000) + iter
    set.seed(iter_seed)
    
    # 2. Generate Random Samples
    d1 <- rztpois(n1_sample, lambda = l1)
    d2 <- rztpois(n2_sample, lambda = lambda2_fixed)
    
    # 3. Dedicated Seed for Paired Permutation Resampling
    perm_seed <- iter_seed + 99999
    
    # 4. Phase 2 Standalone Evaluation: Measure T_perm independently
    t_perm_val <- measure_t_perm(d1, d2, B = B_perm, perm_seed = perm_seed)
    
    # 5. Run Standard Test (Passing pre-calculated T_perm) and MVT Test
    res_std <- perm_standard_decomposed(d1, d2, B = B_perm, perm_seed = perm_seed, t_perm = t_perm_val)
    res_mvt <- perm_mvt_decomposed(d1, d2, B = B_perm, perm_seed = perm_seed)
    
    # 6. Compute Metrics
    prune_rate <- res_mvt$skip_rate * 100
    time_red   <- if (res_std$t_total > 0) (1 - res_mvt$t_total / res_std$t_total) * 100 else NA_real_
    
    c(
      l1,                      # 1. Lambda1
      lambda2_fixed,           # 2. Lambda2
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
    "Lambda1", "Lambda2", "Simulation_Iter", "Used_Iter_Seed",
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
    Lambda1            = l1, 
    Lambda2            = lambda2_fixed,
    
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
csv_summary_file <- "ZTP_Simulation_Summary.csv"
csv_raw_file <- "ZTP_Simulation_RawData.csv"

write.csv(final_summary_results, file = csv_summary_file, row.names = FALSE)
write.csv(final_raw_results, file = csv_raw_file, row.names = FALSE)

cat("\n============================================\n")
cat("All Done! Data safely saved to:\n")
cat("- Summary File: ", csv_summary_file, "\n")
cat("- Raw Data File: ", csv_raw_file, " (Contains", nrow(final_raw_results), "rows)\n")
cat("============================================\n")
