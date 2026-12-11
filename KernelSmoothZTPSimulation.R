library(actuar)
library(doParallel)
library(foreach)

# ==============================================================================
# 1. Helper Functions: Solver and Kernel-Smoothed Test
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

# Kernel-Smoothed Permutation Test for ZTP (No Transform, Standard Bandwidth)
kernel_smoothed_perm_ztp <- function(data1, data2, B_total = 10000, prop_sub = 0.1, B_sub = NULL, seed = 123) {
  
  # --- Phase 1: Setup Overhead (T_setup) ---
  t_setup_start <- proc.time()
  n1 <- length(data1)
  n2 <- length(data2)
  N <- n1 + n2
  combined <- c(data1, data2)
  
  # Calculate observed statistic difference T_obs = lambda1_hat - lambda2_hat
  obs_diff <- lambda_MLE_estimate_ztp(mean(data1)) - lambda_MLE_estimate_ztp(mean(data2))
  t_setup_end <- proc.time()
  t_setup <- as.numeric((t_setup_end - t_setup_start)["elapsed"])
  
  # Determine subset sample size B_sub based on proportion (prop_sub)
  if (is.null(B_sub)) {
    B_sub <- max(10, round(B_total * prop_sub))
  }
  
  # --- Phase 2: Resampling & Subsample Optimization (T_perm_sub) ---
  if (!is.null(seed)) set.seed(seed)
  t_perm_start <- proc.time()
  
  t_star_vec <- numeric(B_sub)
  
  for (i in 1:B_sub) {
    idx <- sample.int(N, n1)
    m1 <- mean(combined[idx])
    m2 <- mean(combined[-idx])
    
    # Evaluate ZTP MLE for subset
    t_star_vec[i] <- lambda_MLE_estimate_ztp(m1) - lambda_MLE_estimate_ztp(m2)
  }
  t_perm_end <- proc.time()
  t_perm_sub <- as.numeric((t_perm_end - t_perm_start)["elapsed"])
  
  # --- Phase 3: KDE Bandwidth & Analytical Tail Integration (T_kde) ---
  t_kde_start <- proc.time()
  
  # Standard bandwidth using Silverman's rule of thumb (bw.nrd0)
  h_bandwidth <- bw.nrd0(t_star_vec)
  
  # Safeguard for zero variance case
  if (is.na(h_bandwidth) || h_bandwidth <= 1e-12) {
    h_bandwidth <- 1e-5
  }
  
  # Compute Analytical Gaussian KDE P-value: P(T* >= T_obs)
  pvalue_kernel <- mean(pnorm(obs_diff, mean = t_star_vec, sd = h_bandwidth, lower.tail = FALSE))
  
  t_kde_end <- proc.time()
  t_kde <- as.numeric((t_kde_end - t_kde_start)["elapsed"])
  
  # Total execution time
  t_total <- t_setup + t_perm_sub + t_kde
  
  return(list(
    pvalue_kernel = pvalue_kernel,
    obs_diff      = obs_diff,
    B_sub         = B_sub,
    prop_sub      = B_sub / B_total,
    h_bandwidth   = h_bandwidth,
    t_setup       = t_setup,
    t_perm_sub    = t_perm_sub,
    t_kde         = t_kde,
    t_total       = t_total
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

n_sample      <- 100
B_perm_total  <- 10000   # ตั้งให้ตรงกับไฟล์ต้นฉบับ (หรือเปลี่ยนเป็น 50000 ตามต้องการ)
prop_sub_val  <- 0.5     # สัดส่วน subsample (เช่น 0.1 = 10% ของ B_perm_total)
N_sim         <- 1000     
lambda2_fixed <- 2
lambda1_seq   <- seq(0.2, 6.0, by = 0.2)

no_cores <- detectCores() - 1  
cl <- makeCluster(no_cores)
registerDoParallel(cl)

cat("============================================\n")
cat("Starting Parallel Simulation (Kernel-Smoothed Only) on", no_cores, "cores\n")
cat("Parameters: n =", n_sample, ", B_total =", B_perm_total, ", prop_sub =", prop_sub_val, ", N_sim =", N_sim, "\n")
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
    .export = c("lambda_MLE_estimate_ztp", "kernel_smoothed_perm_ztp")
  ) %dopar% {
    
    # 1. Unique Dynamic Seed per Iteration (ตรงกับไฟล์ต้นฉบับ 100%)
    iter_seed <- base_seed + (l1_idx * 100000) + iter
    set.seed(iter_seed)
    
    # 2. Generate Random Samples (ได้ข้อมูล d1, d2 เหมือนไฟล์ต้นฉบับเป๊ะ)
    d1 <- rztpois(n_sample, lambda = l1)
    d2 <- rztpois(n_sample, lambda = lambda2_fixed)
    
    # 3. Dedicated Seed for Paired Permutation Resampling
    perm_seed <- iter_seed + 99999
    
    # 4. Run Kernel-Smoothed Test
    res_kernel <- kernel_smoothed_perm_ztp(
      d1, d2, 
      B_total  = B_perm_total, 
      prop_sub = prop_sub_val, 
      seed     = perm_seed
    )
    
    c(
      l1,                        # 1. Lambda1
      lambda2_fixed,             # 2. Lambda2
      iter,                      # 3. Simulation_Iter
      iter_seed,                 # 4. Used_Iter_Seed
      res_kernel$obs_diff,       # 5. Obs_Diff
      res_kernel$pvalue_kernel,  # 6. P_Value_Kernel
      res_kernel$t_total,        # 7. Time_Total_Kernel_sec
      res_kernel$B_sub,          # 8. B_Sub
      res_kernel$h_bandwidth,    # 9. Bandwidth_h
      res_kernel$t_setup,        # 10. Time_Setup_sec
      res_kernel$t_perm_sub,     # 11. Time_PermSub_sec
      res_kernel$t_kde           # 12. Time_KDE_sec
    )
  }
  
  iter_raw_df <- as.data.frame(sim_results)
  colnames(iter_raw_df) <- c(
    "Lambda1", "Lambda2", "Simulation_Iter", "Used_Iter_Seed",
    "Obs_Diff", "P_Value_Kernel", "Time_Total_Kernel_sec",
    "B_Sub", "Bandwidth_h",
    "Time_Setup_sec", "Time_PermSub_sec", "Time_KDE_sec"
  )
  
  final_raw_results <- rbind(final_raw_results, iter_raw_df)
  
  # Summary Aggregation
  stats_p_kernel    <- calc_stats(iter_raw_df$P_Value_Kernel)
  stats_time_kernel <- calc_stats(iter_raw_df$Time_Total_Kernel_sec)
  stats_bw          <- calc_stats(iter_raw_df$Bandwidth_h)
  stats_t_setup     <- calc_stats(iter_raw_df$Time_Setup_sec)
  stats_t_permsub   <- calc_stats(iter_raw_df$Time_PermSub_sec)
  stats_t_kde       <- calc_stats(iter_raw_df$Time_KDE_sec)
  
  row_summary <- data.frame(
    Lambda1               = l1, 
    Lambda2               = lambda2_fixed,
    B_Total               = B_perm_total,
    B_Sub                 = iter_raw_df$B_Sub[1],
    
    P_Kernel_Mean         = stats_p_kernel["Mean"], 
    P_Kernel_SD           = stats_p_kernel["SD"], 
    P_Kernel_95CI_L       = stats_p_kernel["CI_Lower"],
    P_Kernel_95CI_U       = stats_p_kernel["CI_Upper"],
    
    Time_Total_Kernel_Mean= stats_time_kernel["Mean"],
    Time_Total_Kernel_SD  = stats_time_kernel["SD"],
    Time_Total_95CI_L     = stats_time_kernel["CI_Lower"],
    Time_Total_95CI_U     = stats_time_kernel["CI_Upper"],
    
    Bandwidth_Mean        = stats_bw["Mean"],
    Bandwidth_SD          = stats_bw["SD"],
    
    Time_Setup_Mean       = stats_t_setup["Mean"],
    Time_PermSub_Mean     = stats_t_permsub["Mean"],
    Time_KDE_Mean         = stats_t_kde["Mean"]
  )
  
  final_summary_results <- rbind(final_summary_results, row_summary)
  cat("Done!\n")
}

stopCluster(cl)

# ==========================================
# 3. Save Results
# ==========================================
csv_summary_file <- "ZTP_Kernel_Simulation_Summary.csv"
csv_raw_file     <- "ZTP_Kernel_Simulation_RawData.csv"

write.csv(final_summary_results, file = csv_summary_file, row.names = FALSE)
write.csv(final_raw_results, file = csv_raw_file, row.names = FALSE)

cat("\n============================================\n")
cat("All Done! Data safely saved to:\n")
cat("- Summary File: ", csv_summary_file, "\n")
cat("- Raw Data File: ", csv_raw_file, " (Contains", nrow(final_raw_results), "rows)\n")
cat("============================================\n")