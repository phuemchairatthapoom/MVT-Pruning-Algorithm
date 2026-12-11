library(ggplot2)

mvt_data <- read.csv("ZTP_Simulation_Summary.csv")

##pruning rate plot
ggplot(mvt_data, aes(x = Lambda1)) +
  geom_ribbon(aes(ymin = Prune_Rate_95CI_L, ymax = Prune_Rate_95CI_U), fill = "blue", alpha = 0.15) +
  geom_line(aes(y = Prune_Rate_Mean), color = "blue", linewidth = 1) +
  geom_point(aes(y = Prune_Rate_Mean), color = "blue", size = 2) +
  
  labs(
    #title = expression(paste("Pruning Rate (%) across different ", lambda[1], " values")),
    #subtitle = expression(paste("Fixed ", lambda[2], " = 2.0, Sample Size (n) = 100")),
    x = expression(paste("Value of ", lambda[1])),
    y = "Pruning Rate (%)"
  ) +
  scale_x_continuous(breaks = seq(0.2, 6.0, by = 0.4)) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, by = 10)) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    panel.grid.minor = element_blank()
  )

##time reduction plot

ggplot(mvt_data, aes(x = Lambda1)) +
  geom_ribbon(aes(ymin = Time_Red_95CI_L, ymax = Time_Red_95CI_U), fill = "darkgreen", alpha = 0.15) +
  geom_line(aes(y = Time_Red_Mean), color = "darkgreen", linewidth = 1) +
  geom_point(aes(y = Time_Red_Mean), color = "darkgreen", size = 2) +
  geom_line(aes(y = Ceiling_Opt_Mean), color = "black", linewidth = 1, linetype = "dashed")+
  
  labs(
    x = expression(paste("Value of ", lambda[1])),
    y = "Time Reduction (%)"
  ) +
  scale_x_continuous(breaks = seq(0.2, 6.0, by = 0.4)) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, by = 10)) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    panel.grid.minor = element_blank()
  )
