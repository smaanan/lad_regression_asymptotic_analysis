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
# T_values <- c(1000, 2000, 5000, 10000, 50000, 100000, 500000) # Sample sizes
T_values <- seq(1000, 500000, by = 1000)
scale <- 1

# Generate fixed trajectory of Laplace noise
set.seed(123)
fixed_laplace_noise <- generate_laplace_noise(max_length, scale = scale)

# Initialize storage for results
trajectory_results <- data.frame(T = numeric(), Scaled_Deviation_Beta0 = numeric())

# Simulation
for (T in T_values) {
  # Generate data for the current sample size using fixed noise
  data <- generate_data_model2(T, beta0, beta1, fixed_laplace_noise)
  
  # Estimate beta_0 and beta_1
  beta_hat <- fit_lad_model2(data)
  
  # Compute the scaled deviation for beta_0
  scaled_deviation_beta0 <- sqrt(T) * (beta_hat[1] - beta0)
  
  # Store the results
  trajectory_results <- rbind(trajectory_results, 
                              data.frame(T = T, 
                                         Scaled_Deviation_Beta0 = scaled_deviation_beta0))
}

# Save results to CSV
write.csv(trajectory_results, "trajectory_scaled_deviation_beta0.csv", row.names = FALSE)

par(mar = c(5, 5, 4, 2)) 

# Plot the scaled deviations for beta_0
plot(trajectory_results$T, trajectory_results$Scaled_Deviation_Beta0, type = "b", 
     xlab = "T", 
     ylab = expression(paste(T^"1/2","(",hat(beta)[0](T) - beta[0],")")), 
     main = expression(paste(T^"1/2","(",hat(beta)[0](T) - beta[0],")")),
     col = "blue", pch = 16, lty = 1)
abline(h = 0, col = "red", lty = 2)
