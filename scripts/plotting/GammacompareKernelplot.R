library(ggplot2)
library(dplyr)
library(scales)


# 1. Load summary datasets
mvt_data <- read.csv("Gamma_Simulation_Summary_s2.csv")
kernel_data <- read.csv("Gamma_Kernel_Simulation_Summary.csv")

# 2. Merge datasets by Lambda1 and Lambda2, and compute Time Reduction for Kernel-Smoothed Permutation
plot_data <- mvt_data %>%
  inner_join(
    kernel_data, 
    by = c("Shape1" = "Alpha1", "Shape2" = "Alpha2")
  ) %>%
  mutate(
    # Compute % Time Reduction for Kernel-Smoothed Permutation
    Time_Red_Kernel_Mean   = (1 - Time_Total_Kernel_Mean / Time_Total_Std_Mean) * 100,
    # Compute 95% CI (Slowest runtime = lower savings, Fastest runtime = upper savings)
    Time_Red_Kernel_95CI_L = (1 - Time_Total_95CI_U / Time_Total_Std_Mean) * 100,
    Time_Red_Kernel_95CI_U = (1 - Time_Total_95CI_L / Time_Total_Std_Mean) * 100
  )

# 3. Plot comparison graph
ggplot(plot_data, aes(x = Shape1)) +
  
  # ================= Kernel-Smoothed Permutation =================
geom_ribbon(aes(ymin = Time_Red_Kernel_95CI_L, ymax = Time_Red_Kernel_95CI_U, fill = "Kernel-Smoothed"), alpha = 0.15) +
  geom_line(aes(y = Time_Red_Kernel_Mean, color = "Kernel-Smoothed"), linewidth = 1) +
  geom_point(aes(y = Time_Red_Kernel_Mean, color = "Kernel-Smoothed"), size = 2) +
  
  # ================= MVT-Pruning (Proposed) =================
geom_ribbon(aes(ymin = Time_Red_95CI_L, ymax = Time_Red_95CI_U, fill = "MVT-Pruning"), alpha = 0.15) +
  geom_line(aes(y = Time_Red_Mean, color = "MVT-Pruning"), linewidth = 1) +
  geom_point(aes(y = Time_Red_Mean, color = "MVT-Pruning"), size = 2) +
  
  # ================= Color and Legend Configurations =================
scale_color_manual(name = "Method", values = c("MVT-Pruning" = "darkgreen", "Kernel-Smoothed" = "royalblue")) +
  scale_fill_manual(name = "Method", values = c("MVT-Pruning" = "darkgreen", "Kernel-Smoothed" = "royalblue")) +
  
  # ================= Axis Formatting and Theme =================
labs(
  x = expression(paste("Value of ", alpha[1])),
  y = "Time Reduction (%)"
) +
  scale_x_continuous(breaks = seq(0.2, 6.0, by = 0.4)) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, by = 10)) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "none",       # Remove legend completely
    panel.grid.minor = element_blank()
  )

#############################################

# 1. Load raw datasets
mvt_raw <- read.csv("Gamma_Simulation_RawData_s2.csv")
kernel_raw <- read.csv("Gamma_Kernel_Simulation_RawData.csv")

# 2. Merge raw datasets by parameters, iteration index, and seed
raw_data <- mvt_raw %>%
  inner_join(
    kernel_raw, 
    by = c("Shape1" = "Alpha1", "Shape2" = "Alpha2", "Simulation_Iter", "Used_Iter_Seed")
  )


# 3. Plot raw p-value comparison on log scale
ggplot(raw_data, aes(x = P_Value_Std)) +
  
  # ================= Diagonal Reference Line (y = x) =================
geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "black", linewidth = 0.8) +
  
  # ================= Kernel-Smoothed Permutation (Royalblue) =================
geom_point(aes(y = P_Value_Kernel), color = "royalblue", size = 1) +
  
  # ================= MVT-Pruning (Proposed - Darkgreen) =================
# MVT p-values are mathematically exact (P_Value_MVT == P_Value_Std),
# so points fall exactly on the y = x diagonal line.
geom_point(aes(y = P_Value_MVT), color = "darkgreen", size = 1) +
  
  
  # ================= Axis Formatting and Theme =================
labs(
  x = expression(paste("Standard Permutation ", p, "-value")),
  y = expression(paste("Accelerated Method ", p, "-value"))
) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "none",       # No legend (described in caption)
    panel.grid.minor = element_blank()
  )
