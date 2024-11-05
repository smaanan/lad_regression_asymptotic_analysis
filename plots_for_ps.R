# Sample sizes (T values) used in the simulations
sample_sizes <- c(10, 50, 100, 500, 1000)

# Define true beta values for p = 1
beta_true <- c(1, 2)
png("hist_p1.png", width = 800, height = 600, res = 120)
# Set up the plotting layout to have two side-by-side plots
par(mfrow = c(1, 2))

# Loop over each beta (Beta_1 and Beta_2) and create a boxplot for each
for (j in 1:2) {
  # Extract the estimates for the current beta across different T values
  beta_estimates <- lapply(beta_estimates_p1, function(est) est[, j])
  
  # Create the boxplot
  boxplot(beta_estimates, names = sample_sizes, 
          main = paste("Estimates for Beta_", j - 1, sep = ""),
          xlab = "Sample Size (T)", ylab = "Estimate", col = "lightblue")
  
  # Add a horizontal line for the true beta value
  abline(h = beta_true[j], col = "red", lwd = 2, lty = 2)
}

# Reset plotting layout to default
par(mfrow = c(1, 1))
dev.off()

#=============================================================================#
#=============================================================================#
#=============================================================================#

png("hist_p2.png", width = 1200, height = 600, res = 120)

# Sample sizes (T values) used in the simulations
sample_sizes <- c(10, 50, 100, 500, 1000)

# Define true beta values for p = 2
beta_true <- c(1, 2, 3)

# Set up the plotting layout to have three side-by-side plots
par(mfrow = c(1, 3))

# Loop over each beta (Beta_0, Beta_1, Beta_2) and create a boxplot for each
for (j in 1:3) {
  # Extract the estimates for the current beta across different T values
  beta_estimates <- lapply(beta_estimates_p2, function(est) est[, j])
  
  # Create the boxplot
  boxplot(beta_estimates, names = sample_sizes, 
          main = paste("Boxplot of Estimates for Beta_", j - 1, sep = ""),
          xlab = "Sample Size (T)", ylab = "Estimate", col = "lightblue")
  
  # Add a horizontal line for the true beta value
  abline(h = beta_true[j], col = "red", lwd = 2, lty = 2)
}

# Reset plotting layout to default
par(mfrow = c(1, 1))


dev.off()

#=============================================================================#
#=============================================================================#
#=============================================================================#


png("hist_p3.png", width = 1600, height = 600, res = 120)

# Sample sizes (T values) used in the simulations
sample_sizes <- c(10, 50, 100, 500, 1000)

# Define true beta values for p = 3
beta_true <- c(1, 2, 3, 4)

# Set up the plotting layout to have four side-by-side plots
par(mfrow = c(1, 4))

# Loop over each beta (Beta_0, Beta_1, Beta_2, Beta_3) and create a boxplot for each
for (j in 1:4) {
  # Extract the estimates for the current beta across different T values
  beta_estimates <- lapply(beta_estimates_p3, function(est) est[, j])
  
  # Create the boxplot
  boxplot(beta_estimates, names = sample_sizes, 
          main = paste("Boxplot of Estimates for Beta_", j - 1, sep = ""),
          xlab = "Sample Size (T)", ylab = "Estimate", col = "lightblue")
  
  # Add a horizontal line for the true beta value
  abline(h = beta_true[j], col = "red", lwd = 2, lty = 2)
}

# Reset plotting layout to default
par(mfrow = c(1, 1))

dev.off()

#=============================================================================#
#=============================================================================#
#=============================================================================#

png("hist_p4.png", width = 2000, height = 600, res = 120)

# Sample sizes (T values) used in the simulations
sample_sizes <- c(10, 50, 100, 500, 1000)

# Define true beta values for p = 3
beta_true <- c(1, 2, 3, 4, 5)

# Set up the plotting layout to have four side-by-side plots
par(mfrow = c(1, 5))

# Loop over each beta (Beta_0, Beta_1, Beta_2, Beta_3) and create a boxplot for each
for (j in 1:5) {
  # Extract the estimates for the current beta across different T values
  beta_estimates <- lapply(beta_estimates_p4, function(est) est[, j])
  
  # Create the boxplot
  boxplot(beta_estimates, names = sample_sizes, 
          main = paste("Boxplot of Estimates for Beta_", j - 1, sep = ""),
          xlab = "Sample Size (T)", ylab = "Estimate", col = "lightblue")
  
  # Add a horizontal line for the true beta value
  abline(h = beta_true[j], col = "red", lwd = 2, lty = 2)
}

# Reset plotting layout to default
par(mfrow = c(1, 1))

dev.off()

#=============================================================================#
#=============================================================================#
#=============================================================================#

# Set up 1x2 plotting layout for side-by-side plots
par(mfrow = c(1, 2))  

# Plot the Frobenius norm differences
plot(sample_sizes, frobenius_results_p4, type = "b", col = "blue", pch = 19,
     xlab = "Sample Size (T)", ylab = "Frobenius Norm of Difference",
     main = "Frobenius Norm vs Sample Size")
grid()

# Plot the Euclidean norm of the scaled differences
plot(sample_sizes, mean_scaled_diff_whole_p4, type = "b", col = "red", pch = 19,
     xlab = "Sample Size (T)", ylab = "Euclidean Norm of Scaled Differences",
     main = "Euclidean Norm vs Sample Size")
grid()

# Reset plotting layout to default (1 plot per window)
par(mfrow = c(1, 1))



#==============================================================================#
#==============================================================================#
#==============================================================================#


png("mae_p4.png", width = 800, height = 600, res = 120)
plot(sample_sizes, avg_residual_errors_p1, type = "b", col = "purple", pch = 19,
     xlab = "Sample Size (T)", ylab = "Average Residual Error",
     main = expression(paste("Residual Error for ", p, "= ", 4)))
grid()
dev.off()



# Load necessary libraries
library(ggplot2)
library(dplyr)

# Sample sizes (T values)
sample_sizes <- c(10, 50, 100, 500, 1000)

# Combine all results into a single data frame
results_combined <- data.frame(
  T = rep(sample_sizes, times = 4 * 3),  # 4 sets of p, each with 3 measures
  Measure = rep(c("Frobenius Norm", "Euclidean Norm", "Residual Errors"), each = 5, times = 4),
  Value = c(frobenius_results_p1, mean_scaled_diff_whole_p1, avg_residual_errors_p1,
            frobenius_results_p2, mean_scaled_diff_whole_p2, avg_residual_errors_p2,
            frobenius_results_p3, mean_scaled_diff_whole_p3, avg_residual_errors_p3,
            frobenius_results_p4, mean_scaled_diff_whole_p4, avg_residual_errors_p4),
  p = rep(c("p=1", "p=2", "p=3", "p=4"), each = 15)
)

# Convert p and Measure to factor for ordered display in facet grid
results_combined$p <- factor(results_combined$p, levels = c("p=1", "p=2", "p=3", "p=4"))
results_combined$Measure <- factor(results_combined$Measure, levels = c("Frobenius Norm", "Euclidean Norm", "Residual Errors"))
png("12plots.png", width = 1200, height = 800, res = 120)
# Plot with facet grid
ggplot(results_combined, aes(x = T, y = Value)) +
  geom_line(color = "black") +
  geom_point(shape = 19, color = "black") +
  scale_x_continuous(trans = 'log10', breaks = sample_sizes) +
  labs(title = "", x = "Sample Size (T)", y = "Measure Value") +
  #labs(title = "Comparison of Measures Across p Values", x = "Sample Size (T)", y = "Measure Value") +
  ggh4x::facet_grid2(rows = vars(p), cols = vars(Measure), scales = "free_y", independent = "y") +
  #facet_grid(rows = vars(p), cols = vars(Measure), scales = "free_y") +
  theme_bw() +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(color = "gray90"),
        strip.text = element_text(face = "bold"))
dev.off()

#==============================================================================#
#==============================================================================#
#==============================================================================#


# Sample sizes (T values)
sample_sizes <- c(10, 50, 100, 500, 1000)

# Set up a 4x3 plotting layout (4 rows for p=1, p=2, p=3, p=4; 3 columns for the measures)
png("12plots_base_R_with_grid_blue.png", width = 1000, height = 1000, res = 120)
par(mfrow = c(4, 3), mar = c(4, 4, 2, 1), oma = c(0, 0, 2, 0))

# First row (p=1) for each measure
plot(sample_sizes, frobenius_results_p1, type = "b", pch = 19, col = "blue", lty = 1, log = "x",
     xlab = "Sample Size (T)", ylab = "Frobenius Norm", main = "Degree p=1")
grid()
plot(sample_sizes, mean_scaled_diff_whole_p1, type = "b", pch = 19, col = "blue", lty = 1, log = "x",
     xlab = "Sample Size (T)", ylab = "Euclidean Norm", main = "Degree p=1")
grid()
plot(sample_sizes, avg_residual_errors_p1, type = "b", pch = 19, col = "blue", lty = 1, log = "x",
     xlab = "Sample Size (T)", ylab = "Residual Errors", main = "Degree p=1")
grid()

# Second row (p=2) for each measure
plot(sample_sizes, frobenius_results_p2, type = "b", pch = 19, col = "blue", lty = 1, log = "x",
     xlab = "Sample Size (T)", ylab = "Frobenius Norm", main = "Degree p=2")
grid()
plot(sample_sizes, mean_scaled_diff_whole_p2, type = "b", pch = 19, col = "blue", lty = 1, log = "x",
     xlab = "Sample Size (T)", ylab = "Euclidean Norm", main = "Degree p=2")
grid()
plot(sample_sizes, avg_residual_errors_p2, type = "b", pch = 19, col = "blue", lty = 1, log = "x",
     xlab = "Sample Size (T)", ylab = "Residual Errors", main = "Degree p=2")
grid()

# Third row (p=3) for each measure
plot(sample_sizes, frobenius_results_p3, type = "b", pch = 19, col = "blue", lty = 1, log = "x",
     xlab = "Sample Size (T)", ylab = "Frobenius Norm", main = "Degree p=3")
grid()
plot(sample_sizes, mean_scaled_diff_whole_p3, type = "b", pch = 19, col = "blue", lty = 1, log = "x",
     xlab = "Sample Size (T)", ylab = "Euclidean Norm", main = "Degree p=3")
grid()
plot(sample_sizes, avg_residual_errors_p3, type = "b", pch = 19, col = "blue", lty = 1, log = "x",
     xlab = "Sample Size (T)", ylab = "Residual Errors", main = "Degree p=3")
grid()

# Fourth row (p=4) for each measure
plot(sample_sizes, frobenius_results_p4, type = "b", pch = 19, col = "blue", lty = 1, log = "x",
     xlab = "Sample Size (T)", ylab = "Frobenius Norm", main = "Degree p=4")
grid()
plot(sample_sizes, mean_scaled_diff_whole_p4, type = "b", pch = 19, col = "blue", lty = 1, log = "x",
     xlab = "Sample Size (T)", ylab = "Euclidean Norm", main = "Degree p=4")
grid()
plot(sample_sizes, avg_residual_errors_p4, type = "b", pch = 19, col = "blue", lty = 1, log = "x",
     xlab = "Sample Size (T)", ylab = "Residual Errors", main = "Degree p=4")
grid()

# Add a main title for the entire figure
mtext("Comparison of Measures Across Polynomial Degrees (p)", outer = TRUE, cex = 1.5, font = 2)

dev.off()

