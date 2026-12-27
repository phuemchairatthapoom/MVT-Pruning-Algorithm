# ==============================================================================
# R Script: Empirical Power / Rejection Rate Calculation (MVT-Pruning Only)
# ==============================================================================

# 1. Load Required Library
library(dplyr)

# 2. User Configuration
sig_level <- 0.05  # Nominal significance level (alpha = 0.05)

# 3. Import MVT-Pruning Raw Results Only (No Join Needed)
mvt_raw <- read.csv("ZTP_Simulation_RawData.csv")


# 4. Calculate Empirical Power / Rejection Rate grouped by Parameter (Lambda1 or Shape1)
param_name <- if("Lambda1" %in% names(mvt_raw)) "Lambda1" else if("Shape1" %in% names(mvt_raw)) "Shape1" else "Alpha1"

power_table <- mvt_raw %>%
  group_by(across(all_of(param_name))) %>%
  summarise(
    Empirical_Power    = mean(P_Value_MVT <= sig_level),
    Total_Replications = n(),
    .groups = "drop"
  )

# 5. Display Numerical Table in Console
cat("========================================================\n")
cat(" Empirical Power Summary for MVT-Pruning (alpha =", sig_level, ")\n")
cat("========================================================\n\n")

print(as.data.frame(power_table), row.names = FALSE)