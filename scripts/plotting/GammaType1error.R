# ==============================================================================
# R Script: Type I Error Rate Calculation for Gamma Distribution (MVT-Pruning Only)
# Calculates Type I Error rates at alpha = 0.01, 0.05, and 0.10
# ==============================================================================

# 1. Load Required Library
library(dplyr)

# 2. User Configuration
target_alpha <- 4.0                             
file_path    <- "Gamma_Simulation_RawData_s2.csv"

# 3. Import MVT-Pruning Raw Results Only (No Join Needed)
mvt_raw <- read.csv(file_path)

# 4. Identify Parameter Column Names (Shape1/Shape2 หรือ Alpha1/Alpha2)
param1 <- if("Alpha1" %in% names(mvt_raw)) "Alpha1" else "Shape1"
param2 <- if("Alpha2" %in% names(mvt_raw)) "Alpha2" else "Shape2"

# 5. Filter for Null Hypothesis (H0: Alpha1 == Alpha2 == Target) & Calculate Type I Error Rates
type1_table_gamma <- mvt_raw %>%
  filter(.data[[param1]] == target_alpha & .data[[param2]] == target_alpha) %>%
  summarise(
    Target_Alpha       = target_alpha,
    Type1_Error_0.01   = mean(P_Value_MVT <= 0.01),
    Type1_Error_0.05   = mean(P_Value_MVT <= 0.05),
    Type1_Error_0.10   = mean(P_Value_MVT <= 0.10),
    Total_Replications = n(),
    .groups            = "drop"
  )

# 6. Display Numerical Table in Console
cat("========================================================\n")
cat(" Type I Error Summary for Gamma (Alpha Target =", target_alpha, ")\n")
cat("========================================================\n\n")

print(as.data.frame(type1_table_gamma), row.names = FALSE)