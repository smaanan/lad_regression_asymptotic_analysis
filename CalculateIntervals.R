# Load necessary libraries
library(quantreg)  # For LAD (L1) estimation

set.seed(123)  # Fix seed for reproducibility

# Function to generate the data with Laplace noise
generate_data <- function(T, beta_true, sigma0) {
  rlaplace <- function(n, scale) {
    return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
  }
  e <- rlaplace(T, scale = sigma0)  # Laplace noise
  X <- cbind(1, 1:T)  # Design matrix for y = beta_1 + beta_2 * t
  y <- X %*% beta_true + e
  return(list(X = X, y = y))
}

# Function to fit LAD models
fit_models <- function(X, y) {
  lad_fit <- rq(y ~ X[, 2], method = "fn")
  beta_lad <- coef(lad_fit)
  return(beta_lad)
}

# True values of beta
beta_true <- c(1, 2)

# Values of T to test
sample_sizes <- c(10, 50, 100, 500, 1000)
N <- 5000  # Number of simulations

# Initialize matrices to store results
results_beta1 <- matrix(NA, nrow = N, ncol = length(sample_sizes))
results_beta2 <- matrix(NA, nrow = N, ncol = length(sample_sizes))

for (i in seq_along(sample_sizes)) {
  T <- sample_sizes[i]
  
  for (n in 1:N) {
    # Generate data
    data <- generate_data(T, beta_true, sigma0 = 1)
    X <- data$X
    y <- data$y
    
    # Fit models
    estimates <- fit_models(X, y)
    
    # Calculate deltas
    delta_1 <- sqrt(T) * (estimates[1] - beta_true[1])
    delta_2 <- T^(3/2) * (estimates[2] - beta_true[2])
    
    # Store results
    results_beta1[n, i] <- delta_1
    results_beta2[n, i] <- delta_2
  }
}

# Calculate mean estimates across simulations
mean_estimate_beta1 <- apply(results_beta1, 2, mean)
mean_estimate_beta2 <- apply(results_beta2, 2, mean)

# Calculate the bounds for the intervals
lower_bound_1 <- -1.96 * sqrt(sample_sizes) / sqrt(12)
upper_bound_1 <- 1.96 * sqrt(sample_sizes) / sqrt(12)
lower_bound_2 <- -1.96 * sample_sizes^(3/2) / sqrt(12)
upper_bound_2 <- 1.96 * sample_sizes^(3/2) / sqrt(12)

# Set up plotting layout
png("robust_estimates_intervals_beta1_beta2.png", width = 1200, height = 600, res = 150)
par(mfrow = c(1, 2), mar = c(5, 4, 4, 2) + 0.1, mgp = c(2, 0.5, 0))  # Adjust mgp for closer ylab

# Plot for Beta 1 with average over N simulations
plot(sample_sizes, mean_estimate_beta1, type = "b", col = "red", pch = 19,
     xlab = "Sample Size (T)", ylab = expression(T^{1/2}*(hat(beta)[1] - beta[1]^{true})), log = "x",
     main = expression(paste("Estimates and Intervals for ", beta[1])),
     ylim = range(c(lower_bound_1, upper_bound_1)))

# Plot lower and upper bounds for Beta 1
lines(sample_sizes, lower_bound_1, col = "blue", lty = 2)
lines(sample_sizes, upper_bound_1, col = "blue", lty = 2)

# Add legend for Beta 1
legend("topleft", legend = c(expression(T^{1/2} %*% (hat(beta)[1] - beta[1]^{true})), 
                             expression(paste("\u00b1 1.96 ", sqrt(T)/sqrt(12)))),
       col = c("red", "blue"), lty = c(1, 2), pch = 19)

grid()

# Plot for Beta 2 with average over N simulations
plot(sample_sizes, mean_estimate_beta2, type = "b", col = "red", pch = 19,
     xlab = "Sample Size (T)", ylab = expression(T^{3/2}*(hat(beta)[2] - beta[2]^{true})), log = "x",
     main = expression(paste("Estimates and Intervals for ", beta[2])),
     ylim = range(c(lower_bound_2, upper_bound_2)))

# Plot lower and upper bounds for Beta 2
lines(sample_sizes, lower_bound_2, col = "blue", lty = 2)
lines(sample_sizes, upper_bound_2, col = "blue", lty = 2)

# Add legend for Beta 2
legend("topleft", legend = c(expression(T^{3/2} %*% (hat(beta)[2] - beta[2]^{true})), 
                             expression(paste("\u00b1 1.96 ", T^{3/2}/sqrt(12)))),
       col = c("red", "blue"), lty = c(1, 2), pch = 19)

grid()

# Reset plot layout
par(mfrow = c(1, 1))

# Save plot
dev.off()
