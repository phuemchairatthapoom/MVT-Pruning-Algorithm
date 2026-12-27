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
  
  # ================= 1. Kernel-Smoothed Permutation (Drawn First / Underneath) =================
geom_ribbon(aes(ymin = Time_Red_Kernel_95CI_L, ymax = Time_Red_Kernel_95CI_U, fill = "Kernel-Smoothed"), alpha = 0.15) +
  geom_line(aes(y = Time_Red_Kernel_Mean, color = "Kernel-Smoothed"), linewidth = 1) +
  geom_point(aes(y = Time_Red_Kernel_Mean, color = "Kernel-Smoothed"), size = 2) +
  
  # ================= 2. MVT-Pruning (Proposed) (Drawn Last / On Top) =================
geom_ribbon(aes(ymin = Time_Red_95CI_L, ymax = Time_Red_95CI_U, fill = "MVT-Pruning"), alpha = 0.15) +
  geom_line(aes(y = Time_Red_Mean, color = "MVT-Pruning"), linewidth = 1) +
  geom_point(aes(y = Time_Red_Mean, color = "MVT-Pruning"), size = 2) +
  
  # ================= Color and Legend Configurations =================
scale_color_manual(
  name = "Method", 
  values = c("MVT-Pruning" = "darkgreen", "Kernel-Smoothed" = "royalblue"),
  breaks = c("MVT-Pruning", "Kernel-Smoothed") # Force MVT-Pruning to appear first/on top in legend
) +
  scale_fill_manual(
    name = "Method", 
    values = c("MVT-Pruning" = "darkgreen", "Kernel-Smoothed" = "royalblue"),
    breaks = c("MVT-Pruning", "Kernel-Smoothed") # Force MVT-Pruning to appear first/on top in legend
  ) +
  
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
    legend.position = c(0.80, 0.20),                              # Position legend inside plot (Bottom-Right)
    legend.title = element_blank(),                               # Remove legend title for clean look
    legend.background = element_rect(fill = "white", color = NA), # Clean white background behind legend
    panel.grid.minor = element_blank()
  )

