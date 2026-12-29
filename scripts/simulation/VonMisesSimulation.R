# ==============================================================================
# Von Mises distribution: two-sample permutation test for the concentration kappa
#   (a) standard test               (b) sign check only
#   (c) sign check + MVT-Pruning    (d) Kernel-Smoothed Permutation (rho = 0.5)
# Produces the numbers for the von Mises case study of manuscript 4702-SOIC.
#
# HOW TO RUN
#   1) Quick test (about a minute):  set QUICK_TEST <- TRUE  below, run the file.
#   2) Full run:                     set QUICK_TEST <- FALSE, run the file.
# Needs base R only. Each finished setting is saved, so the run can be stopped
# and started again; finished settings are skipped.
# The full run needs about 7 CPU-hours (probably less than 1 hour on 24 cores).
# Do not use the computer for other heavy work during the full run (timings).
# When it finishes, send back the whole folder "vonmises_results".
# ==============================================================================
library(parallel)
library(compiler)

# ---------------- SETTINGS (edit here) ----------------------------------------
QUICK_TEST <- F      # change to FALSE for the full run
CFG <- list(
  N_sim   = if (QUICK_TEST) 10   else 1000,     # trials per setting
  B       = if (QUICK_TEST) 1000 else 10000,    # permutations per test
  kappa1  = list("2" = c(2, 2.5, 3, 4, 5),       # values of kappa1 when kappa2 = 2
                 "4" = c(4, 5, 6, 8)),          # values of kappa1 when kappa2 = 4
  sizes   = list(c(25, 25), c(100, 100), c(25, 100)),
  cores   = max(1, detectCores() - 1),
  out_dir = if (QUICK_TEST) "vonmises_quick_test" else "vonmises_results"
)
base_seed <- 12345
cat(if (QUICK_TEST) "*** QUICK TEST: do not use these results in the paper ***\n" else "*** FULL RUN ***\n")

# ---------------- FUNCTIONS (all byte-compiled for fair timing) ---------------
elapsed <- function(t0) as.numeric((proc.time() - t0)["elapsed"])

# f(kappa) = I1(kappa) / I0(kappa), using exponentially scaled Bessel functions
f_ratio <- cmpfun(function(k) besselI(k, 1, TRUE) / besselI(k, 0, TRUE))
# f'(kappa) = 1 - f(kappa)/kappa - f(kappa)^2
f_deriv <- cmpfun(function(k) { a <- f_ratio(k); 1 - a / k - a * a })

# Von Mises random numbers with mean direction 0 (Best and Fisher, 1979)
r_vonmises <- cmpfun(function(n, k) {
  tau <- 1 + sqrt(1 + 4 * k^2); rho <- (tau - sqrt(2 * tau)) / (2 * k)
  r <- (1 + rho^2) / (2 * rho); x <- numeric(n)
  for (i in 1:n) repeat {
    u <- runif(3); z <- cos(pi * u[1]); w <- (1 + r * z) / (r + z); cc <- k * (r - w)
    if (cc * (2 - cc) - u[2] > 0 || log(cc / u[2]) + 1 - cc >= 0) {
      x[i] <- sign(u[3] - 0.5) * acos(max(-1, min(1, w))); break
    }
  }
  x
})

# MLE of kappa: solves f(kappa) = R by Newton-Raphson, tolerance 1e-7
# (starting value from Banerjee et al., 2005; uniroot is used only as a fallback)
solve_kappa <- cmpfun(function(R) {
  if (R <= 0) return(0)
  if (R >= 1) return(Inf)
  k <- R * (2 - R^2) / (1 - R^2)
  for (i in 1:100) {
    a <- f_ratio(k); step <- (a - R) / (1 - a / k - a * a); k_new <- k - step
    if (!is.finite(k_new) || k_new <= 0) break
    k <- k_new
    if (abs(step) < 1e-7) return(k)
  }
  hi <- R * (1 + sqrt(9 - 8 * R^2)) / (2 * (1 - R^2))
  uniroot(function(x) f_ratio(x) - R, lower = hi * 1e-8, upper = hi * (1 + 1e-8), tol = 1e-9)$root
})

# Mean resultant length from the sums of the cosines and sines
res_len <- cmpfun(function(C, S, n) sqrt(C * C + S * S) / n)

# Resampling and statistics only (T_perm)
time_perm <- cmpfun(function(x1, x2, B, seed) {
  z <- c(x1, x2); n1 <- length(x1); n2 <- length(x2); N <- n1 + n2
  co <- cos(z); si <- sin(z); Ct <- sum(co); St <- sum(si)
  set.seed(seed); t0 <- proc.time()
  for (b in 1:B) {
    idx <- sample.int(N, n1); C1 <- sum(co[idx]); S1 <- sum(si[idx])
    R1 <- res_len(C1, S1, n1); R2 <- res_len(Ct - C1, St - S1, n2)
  }
  elapsed(t0)
})

# Methods (a), (b), (c). steps = 0: standard; 1: sign check only; 2: both steps
test_perm <- cmpfun(function(x1, x2, B, seed, steps) {
  t0 <- proc.time()
  z <- c(x1, x2); n1 <- length(x1); n2 <- length(x2); N <- n1 + n2
  co <- cos(z); si <- sin(z); Ct <- sum(co); St <- sum(si)
  C1 <- sum(co[1:n1]); S1 <- sum(si[1:n1])
  T_obs <- solve_kappa(res_len(C1, S1, n1)) - solve_kappa(res_len(Ct - C1, St - S1, n2))
  count <- 0; s1 <- 0; c1 <- 0; c2 <- 0
  set.seed(seed)
  for (b in 1:B) {
    idx <- sample.int(N, n1); C1 <- sum(co[idx]); S1 <- sum(si[idx])
    R1 <- res_len(C1, S1, n1); R2 <- res_len(Ct - C1, St - S1, n2)
    if (steps >= 1) {                                   # Step 1: sign check
      dR <- R1 - R2
      if (T_obs > 0) { if (dR <= 0) { s1 <- s1 + 1; next } }
      else if (dR >= 0) { s1 <- s1 + 1; count <- count + 1; next }
      if (steps == 2) {                                 # Step 2: MVT-Pruning
        if (R1 < R2) { r_min <- R1; r_max <- R2 } else { r_min <- R2; r_max <- R1 }
        q <- 1 - r_min^2
        k_lo <- max(2 * r_min / sqrt(q), r_min / q)
        k_hi <- r_max * (1 + sqrt(9 - 8 * r_max^2)) / (2 * (1 - r_max^2))
        d_max <- f_deriv(k_lo); d_min <- f_deriv(k_hi)
        if (dR >= 0) { L <- dR / d_max; U <- dR / d_min } else { L <- dR / d_min; U <- dR / d_max }
        if (L >= T_obs) { c1 <- c1 + 1; count <- count + 1; next }   # Case 1
        if (U <  T_obs) { c2 <- c2 + 1; next }                       # Case 2
      }
    }
    if (solve_kappa(R1) - solve_kappa(R2) >= T_obs) count <- count + 1
  }
  c(p = (count + 1) / (B + 1), time = elapsed(t0),
    sign = 100 * s1 / B, case1 = 100 * c1 / B, case2 = 100 * c2 / B)
})

# (d) Kernel-Smoothed Permutation (same version as for the Gamma distribution)
test_kernel <- cmpfun(function(x1, x2, B, seed, rho = 0.5) {
  t0 <- proc.time()
  z <- c(x1, x2); n1 <- length(x1); n2 <- length(x2); N <- n1 + n2
  co <- cos(z); si <- sin(z); Ct <- sum(co); St <- sum(si)
  C1 <- sum(co[1:n1]); S1 <- sum(si[1:n1])
  T_obs <- solve_kappa(res_len(C1, S1, n1)) - solve_kappa(res_len(Ct - C1, St - S1, n2))
  B_sub <- max(10, round(B * rho)); ts <- numeric(B_sub); set.seed(seed)
  for (b in 1:B_sub) {
    idx <- sample.int(N, n1); C1 <- sum(co[idx]); S1 <- sum(si[idx])
    ts[b] <- solve_kappa(res_len(C1, S1, n1)) - solve_kappa(res_len(Ct - C1, St - S1, n2))
  }
  mn <- min(ts, T_obs); mx <- max(ts, T_obs)
  if (mn <= 0) {
    rg <- if (mx > mn) mx - mn else 1
    tp <- (ts - mn) / rg + 1e-4; op <- (T_obs - mn) / rg + 1e-4
  } else { tp <- ts; op <- T_obs }
  bc <- function(x, l) if (abs(l) < 1e-5) log(x) else (x^l - 1) / l
  best <- 1; best_d <- Inf
  for (l in seq(-2, 2, by = 0.05)) {
    y <- bc(tp, l); y <- y - mean(y); k <- mean(y^4) / mean(y^2)^2
    if (!is.na(k) && abs(k - 3) < best_d) { best_d <- abs(k - 3); best <- l }
  }
  y <- bc(tp, best); h <- bw.nrd0(y); if (is.na(h) || h <= 1e-12) h <- 1e-5
  p <- mean(pnorm(bc(op, best), mean = y, sd = h, lower.tail = FALSE))
  c(p = p, time = elapsed(t0))
})

# One trial: all methods use the same data and the same permutations.
# The order of the timed methods rotates between trials.
one_trial <- cmpfun(function(iter, k1, k2, n1, n2, B, set_id, base_seed) {
  iter_seed <- base_seed + set_id * 100000 + iter
  set.seed(iter_seed)
  x1 <- r_vonmises(n1, k1); x2 <- r_vonmises(n2, k2)
  ps <- iter_seed + 50000000; r <- list()
  for (m in ((0:3 + iter) %% 4)) {
    if (m == 0) r$std    <- test_perm(x1, x2, B, ps, 0)
    if (m == 1) r$sign   <- test_perm(x1, x2, B, ps, 1)
    if (m == 2) r$both   <- test_perm(x1, x2, B, ps, 2)
    if (m == 3) r$kernel <- test_kernel(x1, x2, B, ps)
  }
  tp <- time_perm(x1, x2, B, ps)
  c(Kappa1 = k1, Kappa2 = k2, n1 = n1, n2 = n2, Iter = iter, Seed = iter_seed,
    P_Std = r$std[["p"]], P_Sign = r$sign[["p"]], P_Both = r$both[["p"]], P_Kernel = r$kernel[["p"]],
    Time_Std = r$std[["time"]], Time_Sign = r$sign[["time"]], Time_Both = r$both[["time"]],
    Time_Kernel = r$kernel[["time"]], Time_Perm = tp,
    Prune_Sign = r$both[["sign"]], Prune_Case1 = r$both[["case1"]], Prune_Case2 = r$both[["case2"]])
})

# ---------------- RUN ---------------------------------------------------------
dir.create(CFG$out_dir, showWarnings = FALSE)
use_cluster <- CFG$cores > 1
fun_names <- c("elapsed", "f_ratio", "f_deriv", "r_vonmises", "solve_kappa", "res_len",
               "time_perm", "test_perm", "test_kernel", "one_trial")
if (use_cluster) { cl <- makeCluster(CFG$cores); clusterExport(cl, fun_names, envir = environment()) }
run_trials <- function(iters, ...) {
  if (use_cluster) parLapplyLB(cl, iters, one_trial, ...) else lapply(iters, one_trial, ...)
}
cat("Warm-up (discarded) ...\n")
invisible(run_trials(seq_len(CFG$cores), k1 = 2, k2 = 2, n1 = 25, n2 = 25, B = 500, set_id = 0, base_seed = 1))
set_id <- 0
for (sz in CFG$sizes) for (k2 in as.numeric(names(CFG$kappa1))) for (k1 in CFG$kappa1[[as.character(k2)]]) {
  set_id <- set_id + 1
  f <- file.path(CFG$out_dir, sprintf("raw_n%d_%d_k2_%g_k1_%g.csv", sz[1], sz[2], k2, k1))
  if (file.exists(f)) { cat("Already done:", f, "\n"); next }
  t0 <- proc.time()
  res <- run_trials(seq_len(CFG$N_sim), k1 = k1, k2 = k2, n1 = sz[1], n2 = sz[2],
                    B = CFG$B, set_id = set_id, base_seed = base_seed)
  df <- as.data.frame(do.call(rbind, res)); write.csv(df, f, row.names = FALSE)
  cat(sprintf("n=(%d,%d) kappa2=%g kappa1=%g done in %.1f min. Different p-values: sign %d, both %d\n",
              sz[1], sz[2], k2, k1, elapsed(t0) / 60, sum(df$P_Sign != df$P_Std), sum(df$P_Both != df$P_Std)))
}
if (use_cluster) stopCluster(cl)

# ---------------- SUMMARY AND TABLE ROWS --------------------------------------
se <- function(x) sd(x, na.rm = TRUE) / sqrt(length(na.omit(x)))
files <- list.files(CFG$out_dir, pattern = "^raw_.*csv$", full.names = TRUE)
all <- do.call(rbind, lapply(files, read.csv))
key <- interaction(all$n1, all$n2, all$Kappa2, all$Kappa1, drop = TRUE)
summ <- do.call(rbind, lapply(split(all, key), function(d) {
  tr <- function(x) 100 * mean(1 - x / d$Time_Std)
  data.frame(n1 = d$n1[1], n2 = d$n2[1], Kappa2 = d$Kappa2[1], Kappa1 = d$Kappa1[1], Trials = nrow(d),
    Prune_Sign = mean(d$Prune_Sign), Prune_Case1 = mean(d$Prune_Case1), Prune_Case2 = mean(d$Prune_Case2),
    Prune_Both = mean(d$Prune_Sign + d$Prune_Case1 + d$Prune_Case2),
    Time_Std = mean(d$Time_Std), Time_Sign = mean(d$Time_Sign), Time_Both = mean(d$Time_Both),
    Time_Kernel = mean(d$Time_Kernel), Time_Perm = mean(d$Time_Perm),
    Time_Std_se = se(d$Time_Std), Time_Sign_se = se(d$Time_Sign), Time_Both_se = se(d$Time_Both),
    Time_Kernel_se = se(d$Time_Kernel), Time_Perm_se = se(d$Time_Perm),
    TR_Sign = tr(d$Time_Sign), TR_Both = tr(d$Time_Both), TR_Kernel = tr(d$Time_Kernel),
    Ceiling = max(0, tr(d$Time_Perm)),
    Different_Sign = sum(d$P_Sign != d$P_Std), Different_Both = sum(d$P_Both != d$P_Std),
    Kernel_Min = min(d$P_Kernel - d$P_Std), Kernel_Max = max(d$P_Kernel - d$P_Std),
    Reject_01 = 100 * mean(d$P_Std <= 0.01), Reject_05 = 100 * mean(d$P_Std <= 0.05),
    Reject_10 = 100 * mean(d$P_Std <= 0.10))
}))
summ <- summ[order(match(paste(summ$n1, summ$n2), c("25 25", "100 100", "25 100")), summ$Kappa2, summ$Kappa1), ]
write.csv(summ, file.path(CFG$out_dir, "summary.csv"), row.names = FALSE)

# Rows for Table 4 (performance, kappa2 = 2)
ci_mult <- qt(0.975, df = 999)

d <- summ[summ$Kappa2 == 2, ]
lab <- sprintf("(%d, %d)", d$n1, d$n2); lab[duplicated(lab)] <- ""

rows <- sprintf("%s & %.1f & %.2f\\%% & %.2f\\%% & $%.2f \\pm %.3f$ & $%.2f \\pm %.3f$ & $%.2f \\pm %.3f$ & %.1f\\%% & %.1f\\%% & %.1f\\%% \\\\",
                lab, d$Kappa1, d$Prune_Sign, d$Prune_Both, 
                d$Time_Std,  ci_mult * d$Time_Std_se,
                d$Time_Sign, ci_mult * d$Time_Sign_se,
                d$Time_Both, ci_mult * d$Time_Both_se,
                d$TR_Sign, d$TR_Both, d$Ceiling)

writeLines(rows, file.path(CFG$out_dir, "table4_rows.tex"))

# Rows for Table 5: type I error (1%, 5%, 10%) for kappa = 2 and kappa = 4, then power (5%, kappa2 = 2)
rej <- sapply(split(summ, factor(paste(summ$n1, summ$n2), unique(paste(summ$n1, summ$n2)))), function(d) {
  null <- d[d$Kappa1 == d$Kappa2, ]; alt <- d[d$Kappa2 == 2 & d$Kappa1 > 2, ]
  v <- c(t(as.matrix(null[, c("Reject_01", "Reject_05", "Reject_10")])), alt$Reject_05)
  paste0(sprintf(" & (%d, %d) & ", d$n1[1], d$n2[1]), paste(sprintf("%.1f", v), collapse = " & "), " \\\\")
})
writeLines(rej, file.path(CFG$out_dir, "table5_rows.tex"))

rng <- function(x) sprintf("%.1f%% to %.1f%%", min(x), max(x))
txt <- c(
  sprintf("Trials with identical p-values (both steps): %d of %d", sum(all$P_Both == all$P_Std), nrow(all)),
  paste("Pruning rate, sign check:     ", rng(summ$Prune_Sign)),
  paste("Pruning rate, both steps:     ", rng(summ$Prune_Both)),
  paste("Time reduction, sign check:   ", rng(summ$TR_Sign)),
  paste("Time reduction, both steps:   ", rng(summ$TR_Both)),
  paste("Time reduction, kernel method:", rng(summ$TR_Kernel)),
  paste("Savings ceiling:              ", rng(summ$Ceiling)),
  sprintf("Kernel minus standard p-value: %.4f to %.4f", min(summ$Kernel_Min), max(summ$Kernel_Max)))
writeLines(txt, file.path(CFG$out_dir, "numbers_for_text.txt")); cat("\n"); cat(txt, sep = "\n")
bad <- sum(summ$Different_Sign) + sum(summ$Different_Both)
if (bad > 0) cat("\n*** CHECK:", bad, "p-values differ from the standard test. ***\n") else
  cat("\nAll p-values of the sign check and of both steps equal those of the standard test.\n")
