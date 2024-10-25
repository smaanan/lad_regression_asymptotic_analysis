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
