# Load required library
library(quantreg)

# Define Laplace noise generator (difference of two independent exponentials)
generate_laplace_noise <- function(n, scale = 1) {
  rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale)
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
T_values <- c(1000, 2000, 5000, 10000, 50000, 100000, 500000) # Sample sizes
scale <- 1

# Generate a single fixed trajectory of Laplace noise
set.seed(123)
fixed_noise <- generate_laplace_noise(max_length, scale = scale)

# Initialize result storage
results_trajectory <- data.frame()

# Loop over increasing sample sizes T
for (T in T_values) {
  # Generate data for the current sample size using the fixed noise
  data <- generate_data_model2(T, beta0, beta1, fixed_noise)
  
  # Estimate beta_0 and beta_1
  beta_hat <- fit_lad_model2(data)
  
  # Store results
  results_trajectory <- rbind(results_trajectory, 
                              data.frame(T = T, 
                                         Beta0_Estimate = beta_hat[1], 
                                         Beta1_Estimate = beta_hat[2]))
}

# Save results to CSV
write.csv(results_trajectory, "results_trajectory.csv", row.names = FALSE)

# Plot convergence
png("trajectory_convergence.png", width = 1200, height = 600, res = 120)
par(mfrow = c(1, 2)) # Side-by-side plots

# Convergence of Beta0
plot(results_trajectory$T, results_trajectory$Beta0_Estimate, type = "b", log = "x", col = "red",
     xlab = "Sample Size (T)", ylab = expression(hat(beta)[0]),
     main = expression(paste("Convergence of ", hat(beta)[0], " to ", beta[0])),
     pch = 16)
abline(h = beta0, col = "black", lty = 2) # True value of beta0
grid()

# Convergence of Beta1
plot(results_trajectory$T, results_trajectory$Beta1_Estimate, type = "b", log = "x", col = "blue",
     xlab = "Sample Size (T)", ylab = expression(hat(beta)[1]),
     main = expression(paste("Convergence of ", hat(beta)[1], " to ", beta[1])),
     pch = 16)
abline(h = beta1, col = "black", lty = 2) # True value of beta1
grid()

dev.off()

cat("Simulation complete. Results saved and plots generated.\n")

