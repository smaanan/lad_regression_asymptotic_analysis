set.seed(123)
# Load necessary libraries
library(quantreg)
library(ggplot2)
library(dplyr)

# Function to generate Laplace-distributed noise
rlaplace <- function(n, scale) {
  return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
}

# Function to simulate LAD regression and compute Delta
simulate_lad_delta <- function(T, beta_true, N, sigma0) {
  deltas <- matrix(NA, N, 2)  # To store delta values
  
  for (i in 1:N) {
    # Simulate noise and observations
    e <- rlaplace(T, scale = sigma0)
    y <- beta_true[1] + (1:T) * beta_true[2] + e
    
    # Fit LAD regression
    fit <- rq(y ~ I(1:T))
    beta_hat <- coef(fit)
    
    # Compute Delta = sqrt(T) * (beta_hat - beta_true)
    delta <- sqrt(T) * (beta_hat - beta_true)
    deltas[i, ] <- delta
  }
  
  return(deltas)
}

# Parameters
beta_true <- c(1, 2)  # True beta values
N <- 1000  # Number of simulations for each T
sigma0 <- 1  # Noise scale

# Simulate for larger values of T
sample_sizes <- c(1000, 5000, 10000, 20000, 50000)
delta_results <- list()

# Generate Delta for each sample size
for (T in sample_sizes) {
  deltas <- simulate_lad_delta(T, beta_true, N, sigma0)
  delta_results[[as.character(T)]] <- deltas
}

# Compute empirical covariance matrices for each T
cov_matrices <- list()

for (T in sample_sizes) {
  deltas <- delta_results[[as.character(T)]]
  cov_matrices[[as.character(T)]] <- cov(deltas)
}

# Print covariance matrices for large T
cov_matrices

# Extract the diagonal and off-diagonal components of the covariance matrix
# to check convergence to the theoretical values
cov_diag_11 <- sapply(sample_sizes, function(T) cov_matrices[[as.character(T)]][1,1])
cov_diag_22 <- sapply(sample_sizes, function(T) cov_matrices[[as.character(T)]][2,2])
cov_off_diag <- sapply(sample_sizes, function(T) cov_matrices[[as.character(T)]][1,2])

# Plot the components of the covariance matrix over sample sizes
plot(sample_sizes, cov_diag_11, type = "b", col = "blue", pch = 19, lwd = 2,
     xlab = "Sample Size (T)", ylab = "Covariance", ylim = c(0, 5),
     main = expression(paste("Covariance Matrix Components vs. Sample Size")))
lines(sample_sizes, cov_diag_22, type = "b", col = "red", pch = 19, lwd = 2)
lines(sample_sizes, cov_off_diag, type = "b", col = "green", pch = 19, lwd = 2)

legend("topright", legend = c(expression(Cov[11]), expression(Cov[22]), expression(Cov[12])), 
       col = c("blue", "red", "green"), pch = 19, lwd = 2)

# Print the final covariance matrix for the largest T
cov_matrices[[as.character(max(sample_sizes))]]
