# ==============================================================================
# R Script: Type I Error Rate Calculation for MVT-Pruning
# Calculates Type I Error rates at alpha = 0.01, 0.05, and 0.10
# ==============================================================================

# 1. Load Required Library
library(dplyr)

# 2. User Configuration
target_param <- 4.0                            
file_path    <- "ZTP_Simulation_RawData.csv"

# 3. Import MVT-Pruning Raw Results Only (No Join Needed)
mvt_raw <- read.csv(file_path)

# 4. Identify Parameter Column Names
param1 <- if("Lambda1" %in% names(mvt_raw)) "Lambda1" else if("Shape1" %in% names(mvt_raw)) "Shape1" else "Alpha1"
param2 <- if("Lambda2" %in% names(mvt_raw)) "Lambda2" else if("Shape2" %in% names(mvt_raw)) "Shape2" else "Alpha2"

# 5. Filter for Null Hypothesis (H0: Param1 == Param2 == Target) & Calculate Type I Error Rates
type1_table <- mvt_raw %>%
  filter(.data[[param1]] == target_param & .data[[param2]] == target_param) %>%
  summarise(
    Target_Param       = target_param,
    Type1_Error_0.01   = mean(P_Value_MVT <= 0.01),
    Type1_Error_0.05   = mean(P_Value_MVT <= 0.05),
    Type1_Error_0.10   = mean(P_Value_MVT <= 0.10),
    Total_Replications = n(),
    .groups            = "drop"
  )

# 6. Display Numerical Table in Console
cat("========================================================\n")
cat(" Type I Error Summary for MVT-Pruning (Target =", target_param, ")\n")
cat("========================================================\n\n")

print(as.data.frame(type1_table), row.names = FALSE)