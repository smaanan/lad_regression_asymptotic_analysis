# Load required library
library(quantreg)

# Define noise generators
generate_laplace_noise <- function(n, scale = 1) {
  rexp(n, rate = 1 / scale) - rexp(n, rate = 1 / scale)
}

# Generate data for Model 2: y_i = beta_0 + beta_1 * i + e_i
generate_data_model2 <- function(T, beta0, beta1, noise) {
  i <- 1:T
  e <- noise[1:T]
  y <- beta0 + beta1 * i + e
  return(data.frame(y = y, i = i))
}

# Compute beta_0 and beta_1 estimates using LAD
fit_lad_model2 <- function(data) {
  fit <- rq(y ~ i, data = data, tau = 0.5, method = "fn")
  return(coef(fit)) # Returns beta_0 and beta_1
}

# Parameters
beta0 <- 2
beta1 <- 0.5
max_length <- 10^6 # Fixed trajectory length
T_values <- seq(1000, 10^6, by = 1000) # Updated range for T values
scale <- 1

# Generate fixed trajectory of Laplace noise
set.seed(123)
fixed_laplace_noise <- generate_laplace_noise(max_length, scale = scale)

# Pre-allocate storage for results
trajectory_results <- data.frame(T = T_values, Scaled_Deviation_Beta1 = numeric(length(T_values)))

# Simulation
for (idx in seq_along(T_values)) {
  T <- T_values[idx]
  
  # Generate data for the current sample size using fixed noise
  data <- generate_data_model2(T, beta0, beta1, fixed_laplace_noise)
  
  # Estimate beta_0 and beta_1
  beta_hat <- fit_lad_model2(data)
  
  # Compute the scaled deviation for beta_1
  trajectory_results$Scaled_Deviation_Beta1[idx] <- T^(3/2) * (beta_hat[2] - beta1)
}

# Save results to CSV
write.csv(trajectory_results, 
          paste0("trajectory_scaled_deviation_beta1_", Sys.Date(), ".csv"), 
          row.names = FALSE)

# Save the plot as a PNG file
png("scaled_deviation_beta1_plot.png", width = 900, height = 600, res = 120)

# Update graphical parameters
par(mar = c(5, 5, 4, 2)) 

# Plot the scaled deviations for beta_1
plot(trajectory_results$T, trajectory_results$Scaled_Deviation_Beta1, type = "b", 
     xlab = "T", 
     ylab = expression(paste(T^"3/2","(",hat(beta)[1](T) - beta[1],")")), 
     main = expression(paste(T^"3/2","(",hat(beta)[1](T) - beta[1],")")),
     col = "blue", pch = 20, lty = 1)

# Add a horizontal line at zero
abline(h = 0, col = "red", lty = 2)

# Close the device
dev.off()
