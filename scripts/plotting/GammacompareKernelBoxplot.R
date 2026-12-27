# ==============================================================================
# R Script: Absolute Error Evaluation for Gamma Distribution
# Log-Scale Boxplot Visualization (MVT-Pruning vs. Kernel-Smoothed)
# ==============================================================================

# 1. Load Required Libraries
library(ggplot2)   # Core plotting library
library(dplyr)     # Data manipulation utilities
library(tidyr)     # Data reshaping (pivot_longer)

# 2. Import Raw Simulation Results for Gamma Distribution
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

# 4. Reshape Dataset & Add Small Epsilon (1e-6) for Log-Scale Compatibility
eps <- 1e-6 # Pseudo-count offset to handle log10(0) for exact zero values

plot_error_data <- raw_data %>%
  select(Simulation_Iter, Error_MVT, Error_Kernel) %>%
  pivot_longer(
    cols = c(Error_MVT, Error_Kernel),
    names_to = "Method",
    values_to = "Absolute_Error"
  ) %>%
  mutate(
    # Add epsilon so exact 0 becomes 1e-6 on log scale
    Plot_Error = Absolute_Error + eps,
    Method = factor(
      Method,
      levels = c("Error_MVT", "Error_Kernel"),
      labels = c("MVT-Pruning", "Kernel-Smoothed")
    )
  )

# Define custom log10 breaks and mathematical superscript labels using expression()
log_breaks <- c(1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0)
log_labels <- expression(
  "0 (Exact)",
  10^-5,
  10^-4,
  10^-3,
  10^-2,
  10^-1,
  10^0
)

# 5. Construct Boxplot on Log10 Scale (Y-axis)
p_box_log <- ggplot(plot_error_data, aes(x = Method, y = Plot_Error, fill = Method)) +
  geom_boxplot(width = 0.4, outlier.size = 1) +
  
  # Set Y-axis to Log10 Scale with mathematical labels
  scale_y_log10(
    limits = c(1e-6, 1.0),
    breaks = log_breaks,
    labels = log_labels
  ) +
  
  # Define colors matching the palette
  scale_fill_manual(
    values = c("MVT-Pruning" = "darkgreen", "Kernel-Smoothed" = "royalblue"),
    breaks = c("MVT-Pruning", "Kernel-Smoothed")
  ) +
  
  labs(
    x = NULL,
    y = expression(paste("Absolute Error"))
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "none", # Hide legend since X-axis labels methods directly
    panel.grid.minor = element_blank()
  )

p_box_log