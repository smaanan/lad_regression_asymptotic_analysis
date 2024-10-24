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

# Function to compute the scaling factors for coefficients (T^(1/2), ..., T^(2p+1)/2)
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
simulate_hilbert_experiment <- function(T, beta_true, p, N) {
  scaled_estimator_differences <- matrix(0, nrow = N, ncol = p + 1)
  
  for (i in 1:N) {
    # Generate data
    data <- generate_polynomial_data(T, beta_true, p)
    X <- data$X
    y <- data$y
    
    # Fit LAD model
    beta_hat <- fit_lad(X, y)
    
    # Scale the differences: (T^(1/2), T^(3/2), ..., T^(2p+1)/2)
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
  
  # Return both Frobenius norm and the mean of the scaled differences (Euclidean norm)
  return(list(frobenius_diff = frobenius_difference, mean_scaled_diff_whole = mean_scaled_diff_whole))
}

# Parameters
beta_true <- c(1, 2, 3)  # True beta values for polynomial regression (p = 2)
sample_sizes <- c(10, 50, 100, 500, 1000)  # Different values of n
p <- 2  # Degree of the polynomial
N <- 1000  # Number of iterations

# Simulate the experiment for each sample size
results <- lapply(sample_sizes, function(T) {
  simulate_hilbert_experiment(T, beta_true, p, N)
})

# Extract the Frobenius norms and the means of the scaled differences (Euclidean norm)
frobenius_results <- sapply(results, function(res) res$frobenius_diff)
mean_scaled_diff_whole <- sapply(results, function(res) res$mean_scaled_diff_whole)

# Print the Frobenius norm differences for each sample size
print(frobenius_results)

# Print the means of the scaled differences for each sample size (Euclidean norm)
print(mean_scaled_diff_whole)

# Set up 1x2 plotting layout for side-by-side plots
par(mfrow = c(1, 2))  

# Plot the Frobenius norm differences
plot(sample_sizes, frobenius_results, type = "b", col = "blue", pch = 19,
     xlab = "Sample Size (T)", ylab = "Frobenius Norm of Difference",
     main = "Frobenius Norm vs Sample Size")
grid()

# Plot the Euclidean norm of the scaled differences
plot(sample_sizes, mean_scaled_diff_whole, type = "b", col = "red", pch = 19,
     xlab = "Sample Size (T)", ylab = "Euclidean Norm of Scaled Differences",
     main = "Euclidean Norm vs Sample Size")
grid()

# Reset plotting layout to default (1 plot per window)
par(mfrow = c(1, 1))
