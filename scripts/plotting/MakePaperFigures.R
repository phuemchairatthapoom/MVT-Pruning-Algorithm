# ==============================================================================
# Draws the 48 panels of Figures 1-4 of the paper from the saved results in data/.
# No simulation is run. Run it from the main folder of the repository:
#     Rscript scripts/plotting/MakePaperFigures.R
# The .eps files are written to ResultPicture/ with the names used in the paper.
#   Figure 1: Pruning_rate_ZTP_*, Time_reduce_ZTP_*      (folder Sensitivity)
#   Figure 2: Pruning_rate_Gamma_*, Time_reduce_Gamma_*  (folder Sensitivity)
#   Figure 3: Time_Reduction_*                           (folder KernelSmoothPermutation)
#   Figure 4: Pvalue_*_Boxplot                           (folder KernelSmoothPermutation)
# ZTP starts at lambda1 = 0.4 (0.2 was simulated but is not used in the paper).
# Gamma starts at alpha1 = 0.25.
# ==============================================================================
library(ggplot2)
library(dplyr)
library(tidyr)

data_dir <- "data"
out_dir  <- "ResultPicture"
dir.create(file.path(out_dir, "Sensitivity"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "KernelSmoothPermutation"), recursive = TRUE, showWarnings = FALSE)

save_eps <- function(p, folder, name) {
  setEPS()
  postscript(file.path(out_dir, folder, paste0(name, ".eps")), width = 375 / 72, height = 225 / 72)
  suppressWarnings(print(p))
  dev.off()
}
cols <- c("MVT-Pruning" = "darkgreen", "Kernel-Smoothed" = "royalblue")

profile_plot <- function(d, xlab, ylab, color, ceiling = FALSE) {
  p <- ggplot(d, aes(x = x)) +
    geom_line(aes(y = y), color = color, linewidth = 1) +
    geom_point(aes(y = y), color = color, size = 2)
  if (ceiling) p <- p + geom_line(aes(y = Ceiling_Opt_Mean), color = "black", linewidth = 1, linetype = "dashed")
  p + labs(x = xlab, y = ylab) +
    scale_x_continuous(breaks = seq(0.2, 6.0, by = 0.4)) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, by = 10)) +
    theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank())
}

kernel_time_plot <- function(d, xlab) {
  ggplot(d, aes(x = x)) +
    geom_line(aes(y = Time_Red_Kernel, color = "Kernel-Smoothed"), linewidth = 1) +
    geom_point(aes(y = Time_Red_Kernel, color = "Kernel-Smoothed"), size = 2) +
    geom_line(aes(y = Time_Red_Mean, color = "MVT-Pruning"), linewidth = 1) +
    geom_point(aes(y = Time_Red_Mean, color = "MVT-Pruning"), size = 2) +
    scale_color_manual(name = "Method", values = cols, breaks = names(cols)) +
    labs(x = xlab, y = "Time Reduction (%)") +
    scale_x_continuous(breaks = seq(0.2, 6.0, by = 0.4)) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, by = 10)) +
    theme_minimal(base_size = 12) +
    theme(legend.position = c(0.80, 0.20), legend.title = element_blank(),
          legend.background = element_rect(fill = "white", color = NA),
          panel.grid.minor = element_blank())
}

box_plot <- function(d) {
  eps <- 1e-6   # added so that a difference of zero can be shown on the log scale
  d %>%
    mutate(Error_MVT = abs(P_Value_MVT - P_Value_Std), Error_Kernel = abs(P_Value_Kernel - P_Value_Std)) %>%
    select(Error_MVT, Error_Kernel) %>%
    pivot_longer(everything(), names_to = "Method", values_to = "Error") %>%
    mutate(Method = factor(Method, levels = c("Error_MVT", "Error_Kernel"), labels = names(cols))) %>%
    ggplot(aes(x = Method, y = Error + eps, fill = Method)) +
    geom_boxplot(width = 0.4, outlier.size = 1) +
    scale_y_log10(limits = c(1e-6, 1), breaks = 10^(-6:0),
                  labels = expression("0 (Exact)", 10^-5, 10^-4, 10^-3, 10^-2, 10^-1, 10^0)) +
    scale_fill_manual(values = cols) +
    labs(x = NULL, y = "Absolute Error") +
    theme_minimal(base_size = 12) +
    theme(legend.position = "none", panel.grid.minor = element_blank())
}

for (dist in c("ZTP", "Gamma")) for (n in c("n2525", "n100100", "n25100")) for (q in c(2, 4)) {
  ztp  <- dist == "ZTP"
  dir  <- file.path(data_dir, paste0(n, "l", q))
  suf  <- if (ztp) "" else "_s2"
  tag  <- paste0(n, "_", if (ztp) "l" else "a", q)
  xlab <- if (ztp) expression(paste("Value of ", lambda[1])) else expression(paste("Value of ", alpha[1]))
  read <- function(name) {
    d <- read.csv(file.path(dir, paste0(dist, "_", name, ".csv")))
    names(d)[1:2] <- c("x", "x2")
    if (ztp) filter(d, x > 0.3) else d
  }
  s <- read(paste0("Simulation_Summary", suf))
  k <- read("Kernel_Simulation_Summary")
  save_eps(profile_plot(mutate(s, y = Prune_Rate_Mean), xlab, "Pruning Rate (%)", "blue"),
           "Sensitivity", paste0("Pruning_rate_", dist, "_", tag))
  save_eps(profile_plot(mutate(s, y = Time_Red_Mean), xlab, "Time Reduction (%)", "darkgreen", TRUE),
           "Sensitivity", paste0("Time_reduce_", dist, "_", tag))
  sk <- inner_join(s, k, by = c("x", "x2"), suffix = c("", "_k")) %>%
    mutate(Time_Red_Kernel = (1 - Time_Total_Kernel_Mean / Time_Total_Std_Mean) * 100)
  save_eps(kernel_time_plot(sk, xlab), "KernelSmoothPermutation", paste0("Time_Reduction_", dist, "_", tag))
  r <- inner_join(read(paste0("Simulation_RawData", suf)), read("Kernel_Simulation_RawData"),
                  by = c("x", "x2", "Simulation_Iter"), suffix = c("", "_k"))
  stopifnot(nrow(r) == if (ztp) 29000 else 24000, all(r$P_Value_MVT == r$P_Value_Std))
  save_eps(box_plot(r), "KernelSmoothPermutation", paste0("Pvalue_", dist, "_", tag, "_Boxplot"))
  cat("Done:", dist, tag, "\n")
}
