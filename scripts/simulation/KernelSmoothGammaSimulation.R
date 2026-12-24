library(doParallel)
library(foreach)

# ==============================================================================
# 1. Helper Functions: Sample Statistic L, Gamma MLE, Kurtosis, and Kernel Test
# ==============================================================================

calc_L <- function(x) {
  return(log(mean(x)) - mean(log(x)))
}

alpha_MLE_estimate_gamma <- function(L_val) {
  if (is.na(L_val) || L_val <= 0) return(NA)
  res <- uniroot(function(a) log(a) - digamma(a) - L_val, 
                 lower = 1e-8, upper = 1e5, tol = 1e-7)
  return(res$root)
}

# Calculate Sample Kurtosis (Normal distribution has Kurtosis = 3)
calc_kurtosis <- function(x) {
  m4 <- mean((x - mean(x))^4)
  m2 <- mean((x - mean(x))^2)
  return(m4 / (m2^2))
}

# Kurtosis-driven Box-Cox Transformation
kurtosis_boxcox_transform <- function(t_star_vec, obs_diff) {
  # Step 1: Ensure all values are strictly positive (> 0) for Box-Cox
  all_vals <- c(t_star_vec, obs_diff)
  min_val <- min(all_vals)
  max_val <- max(all_vals)
  
  if (min_val <= 0) {
    range_val <- max_val - min_val
    if (range_val == 0) range_val <- 1
    t_star_pos <- (t_star_vec - min_val) / range_val + 1e-4
    obs_diff_pos <- (obs_diff - min_val) / range_val + 1e-4
  } else {
    t_star_pos <- t_star_vec
    obs_diff_pos <- obs_diff
  }
  
  # Step 2: Grid Search for Lambda minimizing |Kurtosis - 3|
  lambda_grid <- seq(-2, 2, by = 0.05)
  best_lambda <- 1
  min_kurt_diff <- Inf
  
  for (l in lambda_grid) {
    if (abs(l) < 1e-5) {
      trans_test <- log(t_star_pos)
    } else {
      trans_test <- (t_star_pos^l - 1) / l
    }
    
    kurt_val <- calc_kurtosis(trans_test)
    if (!is.na(kurt_val)) {
      diff_kurt <- abs(kurt_val - 3)
      if (diff_kurt < min_kurt_diff) {
        min_kurt_diff <- diff_kurt
        best_lambda <- l
      }
    }
  }
  
  # Step 3: Apply optimal transformation
  if (abs(best_lambda) < 1e-5) {
    t_star_trans <- log(t_star_pos)
    obs_diff_trans <- log(obs_diff_pos)
  } else {
    t_star_trans <- (t_star_pos^best_lambda - 1) / best_lambda
    obs_diff_trans <- (obs_diff_pos^best_lambda - 1) / best_lambda
  }
  
  return(list(
    t_star_trans = t_star_trans,
    obs_diff_trans = obs_diff_trans,
    optimal_lambda = best_lambda
  ))
}

# Kernel-Smoothed Permutation Test for Gamma (Decomposed Runtime)
kernel_smoothed_perm_gamma <- function(data1, data2, B_total = 10000, prop_sub = 0.1, B_sub = NULL, seed = 123) {
  
  # --- Phase 1: Setup Overhead (T_setup) ---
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
  
  if (is.null(B_sub)) {
    B_sub <- max(10, round(B_total * prop_sub))
  }
  
  # --- Phase 2: Resampling & Subsample Optimization (T_perm_sub) ---
  if (!is.null(seed)) set.seed(seed)
  t_perm_start <- proc.time()
  
  t_star_vec <- numeric(B_sub)
  for (i in 1:B_sub) {
    idx <- sample.int(N, n1)
    L1_star <- calc_L(combined[idx])
    L2_star <- calc_L(combined[-idx])
    
    t_star_vec[i] <- alpha_MLE_estimate_gamma(L1_star) - alpha_MLE_estimate_gamma(L2_star)
  }
  t_perm_end <- proc.time()
  t_perm_sub <- as.numeric((t_perm_end - t_perm_start)["elapsed"])
  
  # --- Phase 3: Kurtosis-driven Box-Cox Transformation (T_trans) ---
  t_trans_start <- proc.time()
  
  trans_res <- kurtosis_boxcox_transform(t_star_vec, obs_diff)
  t_star_trans <- trans_res$t_star_trans
  obs_diff_trans <- trans_res$obs_diff_trans
  opt_lambda <- trans_res$optimal_lambda
  
  t_trans_end <- proc.time()
  t_trans <- as.numeric((t_trans_end - t_trans_start)["elapsed"])
  
  # --- Phase 4: KDE Bandwidth & Analytical Tail Integration (T_kde) ---
  t_kde_start <- proc.time()
  
  h_bandwidth <- bw.nrd0(t_star_trans)
  if (is.na(h_bandwidth) || h_bandwidth <= 1e-12) {
    h_bandwidth <- 1e-5
  }
  
  pvalue_kernel <- mean(pnorm(obs_diff_trans, mean = t_star_trans, sd = h_bandwidth, lower.tail = FALSE))
  
  t_kde_end <- proc.time()
  t_kde <- as.numeric((t_kde_end - t_kde_start)["elapsed"])
  
  # Total execution time
  t_total <- t_setup + t_perm_sub + t_trans + t_kde
  
  return(list(
    pvalue_kernel  = pvalue_kernel,
    obs_diff       = obs_diff,
    optimal_lambda = opt_lambda,
    B_sub          = B_sub,
    prop_sub       = B_sub / B_total,
    h_bandwidth    = h_bandwidth,
    t_setup        = t_setup,
    t_perm_sub     = t_perm_sub,
    t_trans        = t_trans,
    t_kde          = t_kde,
    t_total        = t_total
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

n1_sample      <- 100
n2_sample      <- 100
B_perm_total  <- 10000  
prop_sub_val  <- 0.5    
N_sim         <- 1000    
alpha2_fixed  <- 4      
rate_fixed    <- 1      
alpha1_seq    <- seq(0.25, 6, by = 0.25)

no_cores <- detectCores() - 1  
cl <- makeCluster(no_cores)
registerDoParallel(cl)

cat("============================================\n")
cat("Starting Parallel Simulation (Gamma Kernel-Smoothed) on", no_cores, "cores\n")
cat("Parameters: n =", n1_sample, n2_sample, ", B_total =", B_perm_total, ", prop_sub =", prop_sub_val, ", N_sim =", N_sim, "\n")
cat("Base Master Seed:", base_seed, "\n")
cat("============================================\n")

final_summary_results <- data.frame()
final_raw_results <- data.frame()

a1_idx <- 0
for (a1 in alpha1_seq) {
  a1_idx <- a1_idx + 1
  cat(sprintf("[%d/%d] Running alpha1 = %.1f ... ", a1_idx, length(alpha1_seq), a1))
  
  sim_results <- foreach(
    iter = 1:N_sim, 
    .combine = rbind, 
    .export = c("calc_L", "alpha_MLE_estimate_gamma", "calc_kurtosis", 
                "kurtosis_boxcox_transform", "kernel_smoothed_perm_gamma")
  ) %dopar% {
    
    # 1. Unique Dynamic Seed per Iteration
    iter_seed <- base_seed + (a1_idx * 100000) + iter
    set.seed(iter_seed)
    
    # 2. Generate Random Gamma Samples
    d1 <- rgamma(n1_sample, shape = a1, rate = rate_fixed)
    d2 <- rgamma(n2_sample, shape = alpha2_fixed, rate = rate_fixed)
    
    # 3. Dedicated Seed for Paired Permutation Resampling
    perm_seed <- iter_seed + 99999
    
    # 4. Run Kernel-Smoothed Gamma Test
    res_kernel <- kernel_smoothed_perm_gamma(
      d1, d2, 
      B_total  = B_perm_total, 
      prop_sub = prop_sub_val, 
      seed     = perm_seed
    )
    
    c(
      a1,                        # 1. Alpha1
      alpha2_fixed,              # 2. Alpha2
      iter,                      # 3. Simulation_Iter
      iter_seed,                 # 4. Used_Iter_Seed
      res_kernel$obs_diff,       # 5. Obs_Diff
      res_kernel$pvalue_kernel,  # 6. P_Value_Kernel
      res_kernel$optimal_lambda, # 7. Optimal_Lambda_BoxCox
      res_kernel$t_total,        # 8. Time_Total_Kernel_sec
      res_kernel$B_sub,          # 9. B_Sub
      res_kernel$h_bandwidth,    # 10. Bandwidth_h
      res_kernel$t_setup,        # 11. Time_Setup_sec
      res_kernel$t_perm_sub,     # 12. Time_PermSub_sec
      res_kernel$t_trans,        # 13. Time_Trans_sec
      res_kernel$t_kde           # 14. Time_KDE_sec
    )
  }
  
  iter_raw_df <- as.data.frame(sim_results)
  colnames(iter_raw_df) <- c(
    "Alpha1", "Alpha2", "Simulation_Iter", "Used_Iter_Seed",
    "Obs_Diff", "P_Value_Kernel", "Optimal_Lambda_BoxCox", "Time_Total_Kernel_sec",
    "B_Sub", "Bandwidth_h",
    "Time_Setup_sec", "Time_PermSub_sec", "Time_Trans_sec", "Time_KDE_sec"
  )
  
  final_raw_results <- rbind(final_raw_results, iter_raw_df)
  
  # Summary Aggregation
  stats_p_kernel    <- calc_stats(iter_raw_df$P_Value_Kernel)
  stats_opt_lambda  <- calc_stats(iter_raw_df$Optimal_Lambda_BoxCox)
  stats_time_kernel <- calc_stats(iter_raw_df$Time_Total_Kernel_sec)
  stats_bw          <- calc_stats(iter_raw_df$Bandwidth_h)
  stats_t_setup     <- calc_stats(iter_raw_df$Time_Setup_sec)
  stats_t_permsub   <- calc_stats(iter_raw_df$Time_PermSub_sec)
  stats_t_trans     <- calc_stats(iter_raw_df$Time_Trans_sec)
  stats_t_kde       <- calc_stats(iter_raw_df$Time_KDE_sec)
  
  row_summary <- data.frame(
    Alpha1                = a1, 
    Alpha2                = alpha2_fixed,
    B_Total               = B_perm_total,
    B_Sub                 = iter_raw_df$B_Sub[1],
    
    P_Kernel_Mean         = stats_p_kernel["Mean"], 
    P_Kernel_SD           = stats_p_kernel["SD"], 
    P_Kernel_95CI_L       = stats_p_kernel["CI_Lower"],
    P_Kernel_95CI_U       = stats_p_kernel["CI_Upper"],
    
    Opt_Lambda_Mean       = stats_opt_lambda["Mean"],
    Opt_Lambda_SD         = stats_opt_lambda["SD"],
    
    Time_Total_Kernel_Mean= stats_time_kernel["Mean"],
    Time_Total_Kernel_SD  = stats_time_kernel["SD"],
    Time_Total_95CI_L     = stats_time_kernel["CI_Lower"],
    Time_Total_95CI_U     = stats_time_kernel["CI_Upper"],
    
    Bandwidth_Mean        = stats_bw["Mean"],
    Bandwidth_SD          = stats_bw["SD"],
    
    Time_Setup_Mean       = stats_t_setup["Mean"],
    Time_PermSub_Mean     = stats_t_permsub["Mean"],
    Time_Trans_Mean       = stats_t_trans["Mean"],
    Time_KDE_Mean         = stats_t_kde["Mean"]
  )
  
  final_summary_results <- rbind(final_summary_results, row_summary)
  cat("Done!\n")
}

stopCluster(cl)

# ==========================================
# 3. Save Results
# ==========================================
csv_summary_file <- "Gamma_Kernel_Simulation_Summary.csv"
csv_raw_file     <- "Gamma_Kernel_Simulation_RawData.csv"

write.csv(final_summary_results, file = csv_summary_file, row.names = FALSE)
write.csv(final_raw_results, file = csv_raw_file, row.names = FALSE)

cat("\n============================================\n")
cat("All Done! Data safely saved to:\n")
cat("- Summary File: ", csv_summary_file, "\n")
cat("- Raw Data File: ", csv_raw_file, " (Contains", nrow(final_raw_results), "rows)\n")
cat("============================================\n")