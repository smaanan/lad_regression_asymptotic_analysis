# Load necessary libraries
library(quantreg)  # For LAD regression

# Function to generate data with polynomial regressors and Laplace noise
generate_polynomial_data <- function(T, beta_true, p, scale = 1) {
  # Function for Laplace noise
  rlaplace <- function(n, scale = 1) {
    return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
  }
  
  # Generate Laplace noise
  e <- rlaplace(T, scale = scale)
  
  # Generate polynomial regressors (1, t, t^2, ..., t^p)
  t <- 1:T
  X <- cbind(1, poly(t, degree = p, raw = TRUE))
  
  # Generate response variable
  y <- X %*% beta_true + e
  
  return(list(X = X, y = y))
}

# Function to fit LAD regression model and return coefficient estimates
fit_lad <- function(X, y) {
  fit <- rq(y ~ X[, -1], tau = 0.5, method = "fn")  # LAD regression (excluding intercept column)
  return(coef(fit))
}

# Function to compute the scaling factors for coefficients (T^(1/2), T^(3/2), ...)
compute_scaling_factors <- function(T, p) {
  scaling_factors <- T^((2 * (0:p) + 1) / 2)  # Correct scaling powers for the coefficients
  return(scaling_factors)
}

# Function to compute the Frobenius norm
frobenius_norm <- function(A) {
  return(sqrt(sum(A^2)))
}

# Function to compute the theoretical inverse Hilbert matrix (H^-1)
compute_theoretical_hilbert_inv <- function(p) {
  H <- matrix(0, nrow = p + 1, ncol = p + 1)
  for (i in 1:(p + 1)) {
    for (j in 1:(p + 1)) {
      H[i, j] <- 1 / (i + j - 1)
    }
  }
  return(solve(H))  # Return the inverse of the Hilbert matrix
}

# Function to simulate the experiment for N iterations and compute results
simulate_hilbert_experiment_p4 <- function(T, beta_true, p, N) {
  scaled_estimator_differences <- matrix(0, nrow = N, ncol = p + 1)
  beta_estimates <- matrix(0, nrow = N, ncol = p + 1)
  residual_errors <- numeric(N)
  
  for (i in 1:N) {
    # Generate data
    data <- generate_polynomial_data(T, beta_true, p)
    X <- data$X
    y <- data$y
    
    # Fit LAD model and save estimated coefficients
    beta_hat <- fit_lad(X, y)
    beta_estimates[i, ] <- beta_hat
    
    # Calculate and save average absolute residual error
    residual_errors[i] <- mean(abs(y - X %*% beta_hat))
    
    # Scale the differences: (T^(1/2), T^(3/2), ...)
    scaling_factors <- compute_scaling_factors(T, p)
    scaled_estimator_differences[i, ] <- scaling_factors * (beta_hat - beta_true)
  }
  
  # Compute empirical covariance matrix of the scaled differences
  empirical_cov <- cov(scaled_estimator_differences)
  
  # Compute theoretical inverse Hilbert matrix H^-1
  theoretical_cov <- compute_theoretical_hilbert_inv(p)
  
  # Compute Frobenius norm of the difference between empirical and theoretical covariance matrices
  frobenius_difference <- frobenius_norm(empirical_cov - theoretical_cov)
  
  # Compute the mean of the Euclidean norm of the scaled estimator differences
  mean_scaled_diff_whole <- mean(apply(scaled_estimator_differences, 1, function(row) sqrt(sum(row^2))))
  
  # Return both Frobenius norm and the mean of the scaled differences (Euclidean norm),
  # along with the estimates and average residual errors
  return(list(frobenius_diff = frobenius_difference,
              mean_scaled_diff_whole = mean_scaled_diff_whole,
              beta_estimates = beta_estimates,
              avg_residual_errors = mean(residual_errors)))
}

# Parameters for p = 1
beta_true <- c(1, 2, 3, 4, 5)  # True beta values for polynomial regression (p = 1)
sample_sizes <- c(10, 50, 100, 500, 1000)  # Different values of T
p <- 4  # Degree of the polynomial
N <- 1000  # Number of iterations

# Simulate the experiment for each sample size
results_p4 <- lapply(sample_sizes, function(T) {
  simulate_hilbert_experiment_p4(T, beta_true, p, N)
})

# Extract the Frobenius norms and mean scaled differences (Euclidean norm)
frobenius_results_p4 <- sapply(results_p4, function(res) res$frobenius_diff)
mean_scaled_diff_whole_p4 <- sapply(results_p4, function(res) res$mean_scaled_diff_whole)

# Extract beta estimates and average residual errors for each sample size
beta_estimates_p4 <- lapply(results_p4, function(res) res$beta_estimates)
avg_residual_errors_p4 <- sapply(results_p4, function(res) res$avg_residual_errors)

# Print results
print("Frobenius Norms for each T:")
print(frobenius_results_p4)

print("Mean Euclidean Norm of Scaled Differences for each T:")
print(mean_scaled_diff_whole_p4)

print("Average Residual Errors for each T:")
print(avg_residual_errors_p4)

# Optional: Save beta estimates and residuals to files for analysis
save(beta_estimates_p4, avg_residual_errors_p4, file = "simulation_results_p4.RData")

