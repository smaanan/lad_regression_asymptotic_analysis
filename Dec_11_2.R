# Load required library
library(quantreg)

# Define Laplace noise generator
generate_laplace_noise <- function(n, scale = 1) {
  rexp(n, rate = 1 / scale) - rexp(n, rate = 1 / scale)
}

# Generate data for Model 2: y_t = beta0 + beta1 * t + e_t
generate_data_model2 <- function(T, beta0, beta1, noise) {
  t <- 1:T
  e <- noise[1:T]
  y <- beta0 + beta1 * t + e
  return(data.frame(y = y, t = t))
}

# Fit LAD model
fit_lad_model2 <- function(data) {
  fit <- rq(y ~ t, data = data, tau = 0.5, method = "fn")
  return(coef(fit)) # Returns both beta_0 and beta_1 estimates
}

# Parameters
beta0 <- 2
beta1 <- 1
scale <- 1 # Laplace scale parameter
sigma0_squared <- scale^2 # Corrected calculation for sigma_0^2
T_values <- seq(1000, 50000, by = 1000) # Range of T values
N <- 1000 # Number of iterations for probability estimation

# Generate fixed noise trajectory
set.seed(123)
fixed_laplace_noise <- generate_laplace_noise(max(T_values) + N, scale = scale)

# Pre-allocate results
results <- data.frame(T = T_values, Ratio = numeric(length(T_values)))

# Simulation
for (idx in seq_along(T_values)) {
  T <- T_values[idx]
  
  # Empirical probability estimation
  abs_diff_beta0 <- replicate(N, {
    # Generate data for the current T using the fixed noise
    data <- generate_data_model2(T, beta0, beta1, fixed_laplace_noise)
    
    # Estimate parameters
    estimates <- fit_lad_model2(data)
    
    # Compute absolute deviation for beta_0
    abs(estimates[1] - beta0)
  })
  
  empirical_prob_beta0 <- mean(abs_diff_beta0 >= T^(-1/4))
  
  # Theoretical probability for beta_0
  theoretical_prob_beta0 <- 2 * exp(-T^(1/2) / (2 * sigma0_squared)) / 
    (T^(1/4) * sqrt(2 * pi) / sqrt(sigma0_squared))
  
  # Compute the ratio
  ratio_beta0 <- empirical_prob_beta0 / theoretical_prob_beta0
  
  # Store the ratio in the results data frame
  results$Ratio[idx] <- ratio_beta0
}

# Plot results
png("ratio_convergence_beta0.png", width = 800, height = 600, res = 120)
plot(results$T, results$Ratio, type = "b", log = "x", 
     xlab = "Sample Size (T) (log scale)", ylab = "Ratio",
     main = "Convergence of Ratio for Beta_0",
     col = "blue", pch = 16)
abline(h = 0, col = "red", lty = 2)
grid()
dev.off()

cat("Simulation complete. Results saved and plot generated.\n")
