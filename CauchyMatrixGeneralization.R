# Load necessary libraries
library(quantreg)  # For LAD regression

# Function to generate data with t^gamma_k regressors
generate_cauchy_data <- function(T, beta_true, gamma_values, noise_type = "laplace", scale = 1) {
  # Function for Laplace noise
  rlaplace <- function(n, scale = 1) {
    return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
  }
  
  # Generate noise
  if (noise_type == "laplace") {
    e <- rlaplace(T, scale = scale)
  } else if (noise_type == "normal") {
    e <- rnorm(T, mean = 0, sd = scale)
  }
  
  # Generate t^gamma_k regressors
  t <- 1:T
  X <- cbind(1, sapply(gamma_values, function(gamma) t^gamma))
  
  # Generate response variable
  y <- X %*% beta_true + e
  
  return(list(X = X, y = y))
}

# Function to fit LAD regression model and return coefficient estimates
fit_lad <- function(X, y) {
  fit <- rq(y ~ X[, -1], tau = 0.5)  # LAD regression (excluding intercept column)
  return(coef(fit))
}

# Function to compute theoretical Cauchy matrix covariance
compute_theoretical_cauchy <- function(T, gamma_values) {
  p <- length(gamma_values)
  Q <- matrix(0, nrow = p + 1, ncol = p + 1)
  
  for (i in 1:(p + 1)) {
    for (j in 1:(p + 1)) {
      Q[i, j] <- sum((1:T)^(gamma_values[i - 1] + gamma_values[j - 1] + 1)) / (gamma_values[i - 1] + gamma_values[j - 1] + 1)
    }
  }
  
  return(solve(Q))  # Return the inverse of the Cauchy matrix
}

# Parameters
beta_true <- c(1, 2, 3)  # True beta values for generalized polynomial regression (p = 2)
gamma_values <- c(0.5, 1, 1.5)  # Different values of gamma_k
sample_sizes <- c(10, 50, 100, 500)  # Sample sizes

# List to store covariance matrices for different sample sizes
cov_matrices <- list()
theoretical_cov_matrices <- list()

# Simulate data and fit LAD models for each sample size
for (T in sample_sizes) {
  # Generate data
  data <- generate_cauchy_data(T, beta_true, gamma_values)
  X <- data$X
  y <- data$y
  
  # Fit LAD model
  beta_hat <- fit_lad(X, y)
  
  # Compute empirical covariance matrix (X'X)^-1
  C_n <- solve(t(X) %*% X)
  
  # Store empirical covariance matrix
  cov_matrices[[as.character(T)]] <- C_n
  
  # Compute theoretical Cauchy covariance matrix
  theoretical_cov_matrices[[as.character(T)]] <- compute_theoretical_cauchy(T, gamma_values)
}

# Print the covariance matrices for different sample sizes
cov_matrices
theoretical_cov_matrices

# Compute Frobenius norm to compare empirical and theoretical matrices
frobenius_norm <- function(A) {
  return(sqrt(sum(A^2)))
}

# Compute the Frobenius norm of the differences between empirical and theoretical covariance matrices
frobenius_differences <- sapply(sample_sizes, function(T) {
  emp_cov <- cov_matrices[[as.character(T)]]
  theo_cov <- theoretical_cov_matrices[[as.character(T)]]
  
  # Frobenius norm of the difference
  frobenius_norm(emp_cov - theo_cov)
})

# Print the Frobenius norms of the differences
frobenius_differences

# Plot the Frobenius norm differences to show convergence
plot(sample_sizes, frobenius_differences, type = "b", col = "blue", pch = 19,
     xlab = "Sample Size (T)", ylab = "Frobenius Norm of Difference",
     main = expression(paste("Frobenius Norm of (", Sigma^e - Sigma^t, ")")))
