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
  
  return(frobenius_difference)
}

# Parameters
beta_true <- c(1, 2, 3)  # True beta values for polynomial regression (p = 2)
sample_sizes <- c(10, 50, 100, 500, 1000)  # Different values of n
p <- 2  # Degree of the polynomial
N <- 500  # Number of iterations

# Simulate the experiment for each sample size
frobenius_results <- sapply(sample_sizes, function(T) {
  simulate_hilbert_experiment(T, beta_true, p, N)
})

# Print the Frobenius norm differences for each sample size
print(frobenius_results)

# Plot the Frobenius norm differences
plot(sample_sizes, frobenius_results, type = "b", col = "blue", pch = 19,
     xlab = "Sample Size (T)", ylab = "Frobenius Norm of Difference",
     main = "Frobenius Norm of Empirical Covariance vs Theoretical Hilbert Matrix")
grid()


#==============================================================================#
# Function to simulate the scaled estimators and compare their distribution
simulate_scaled_estimators <- function(T, beta_true, p, N) {
  scaled_beta_differences <- matrix(0, nrow = N, ncol = p + 1)
  
  for (i in 1:N) {
    # Generate data
    data <- generate_polynomial_data(T, beta_true, p)
    X <- data$X
    y <- data$y
    
    # Fit LAD model
    beta_hat <- fit_lad(X, y)
    
    # Scale the differences: (T^(1/2), T^(3/2), ..., T^(2p+1)/2)
    scaling_factors <- compute_scaling_factors(T, p)
    scaled_beta_differences[i, ] <- scaling_factors * (beta_hat - beta_true)
  }
  
  return(scaled_beta_differences)
}

# Simulate scaled estimators for each sample size
scaled_results <- lapply(sample_sizes, function(T) {
  simulate_scaled_estimators(T, beta_true, p, N)
})

# Compute the mean of the scaled differences for each sample size and each coefficient
mean_scaled_results <- lapply(scaled_results, function(mat) {
  apply(mat, 2, mean)  # Compute mean for each coefficient (column)
})

# Convert the list of means into a matrix for easy plotting
mean_matrix <- do.call(rbind, mean_scaled_results)

# Take the absolute values of the means (since we're interested in the magnitude of the difference)
abs_mean_matrix <- abs(mean_matrix)

# Set up a 1x3 plotting layout for side-by-side line plots
par(mfrow = c(1, 3))  

# Plot for Beta_0 (first coefficient)
plot(sample_sizes, abs_mean_matrix[, 1], type = "b", col = "black", pch = 19,
     xlab = "Sample Size (T)", ylab = "Absolute Mean Scaled Difference",
     main = expression(paste("Beta_0: ", T^{1/2} * (hat(beta)[0] - beta^{true}_{0}))), 
     ylim = range(abs_mean_matrix))  # Ensure consistent y-axis across all plots
grid()

# Plot for Beta_1 (second coefficient)
plot(sample_sizes, abs_mean_matrix[, 2], type = "b", col = "black", pch = 19,
     xlab = "Sample Size (T)", ylab = "Absolute Mean Scaled Difference",
     main = expression(paste("Beta_1: ", T^{3/2} * (hat(beta)[1] - beta^{true}_{1}))),
     ylim = range(abs_mean_matrix))  # Same y-axis limit for comparability
grid()

# Plot for Beta_2 (third coefficient)
plot(sample_sizes, abs_mean_matrix[, 3], type = "b", col = "black", pch = 19,
     xlab = "Sample Size (T)", ylab = "Absolute Mean Scaled Difference",
     main = expression(paste("Beta_2: ", T^{5/2} * (hat(beta)[2] - beta^{true}_{2}))),
     ylim = range(abs_mean_matrix))  # Same y-axis limit
grid()

# Reset plotting layout to default (1 plot per window)
par(mfrow = c(1, 1))

# Print the matrix of absolute mean scaled differences
print(abs_mean_matrix)
