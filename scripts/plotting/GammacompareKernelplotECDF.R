# ==============================================================================
# R Script: Absolute Error Evaluation (Boxplot & ECDF Visualizations)
# Comparing MVT-Pruning (Proposed) and Kernel-Smoothed Permutation vs. Standard
# ==============================================================================

# 1. Load Required Libraries
library(ggplot2)   # Core plotting library
library(dplyr)     # Data manipulation utilities
library(tidyr)     # Data reshaping (pivot_longer)

# 2. Import Raw Simulation Results
mvt_raw    <- read.csv("Gamma_Simulation_RawData_s2.csv")
kernel_raw <- read.csv("Gamma_Kernel_Simulation_RawData.csv")

# 3. Merge Raw Data & Calculate Absolute p-value Deviations
# Absolute Error = |p_method - p_Standard|
raw_data <- mvt_raw %>%
  inner_join(
    kernel_raw, 
    by = c("Shape1" = "Alpha1", "Shape2" = "Alpha2", "Simulation_Iter", "Used_Iter_Seed")
  ) %>%
  mutate(
    # MVT-Pruning error is mathematically 0 (p_MVT == p_Std)
    Error_MVT    = abs(P_Value_MVT - P_Value_Std),
    # Kernel-Smoothed error reflects approximation discrepancy
    Error_Kernel = abs(P_Value_Kernel - P_Value_Std)
  )

# 4. Reshape Dataset into Long Format for Grouped ggplot Analysis
plot_error_data <- raw_data %>%
  select(Simulation_Iter, Error_MVT, Error_Kernel) %>%
  pivot_longer(
    cols = c(Error_MVT, Error_Kernel),
    names_to = "Method",
    values_to = "Absolute_Error"
  ) %>%
  mutate(
    # Set factor levels and human-readable method labels
    Method = factor(
      Method,
      levels = c("Error_MVT", "Error_Kernel"),
      labels = c("MVT-Pruning (Proposed)", "Kernel-Smoothed")
    )
  )

# 5. Construct ECDF: Cumulative Probability of Absolute Error
p_ecdf <- ggplot(plot_error_data, aes(x = Absolute_Error, color = Method)) +
  stat_ecdf(linewidth = 1.2) +
  # Lock X-axis bounds between 0 and 0.015 with breaks of 0.005
  scale_x_continuous(
    limits = c(0, 0.015),
    breaks = seq(0, 0.015, by = 0.005),
    labels = c("0", "0.005", "0.010", "0.015")
  ) +
  scale_color_manual(
    values = c("MVT-Pruning (Proposed)" = "darkgreen", "Kernel-Smoothed" = "royalblue")
  ) +
  labs(
    x = expression(paste("Absolute Error |", p[method] - p[Std], "|")),
    y = expression(paste("Empirical Cumulative Probability"))
  ) +
  theme_minimal(base_size = 12) +
  theme(
    # Position legend at the bottom-right corner inside the plot panel
    legend.position = c(0.75, 0.20),
    legend.title = element_blank(),
    legend.background = element_rect(fill = "white", color = NA),
    panel.grid.minor = element_blank()
  )
p_ecdf
