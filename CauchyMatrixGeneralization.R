# Load necessary libraries
library(quantreg)  # For LAD regression

# Function to generate data with t^gamma_k regressors and Laplace noise
generate_cauchy_data <- function(T, beta_true, gamma_values, scale = 1) {
  # Function for Laplace noise
  rlaplace <- function(n, scale = 1) {
    return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
  }
  
  # Generate Laplace noise
  e <- rlaplace(T, scale = scale)
  
  # Generate t^gamma_k regressors
  t <- 1:T
  X <- cbind(1, sapply(gamma_values, function(gamma) t^gamma))  # Include intercept
  
  # Ensure the length of beta_true matches the number of columns in X
  if (length(beta_true) != ncol(X)) {
    stop("Length of beta_true must match the number of columns in X")
  }
  
  # Generate response variable
  y <- X %*% beta_true + e
  
  return(list(X = X, y = y))
}

# Function to fit LAD regression model and return coefficient estimates
fit_lad <- function(X, y) {
  fit <- rq(y ~ X[, -1], tau = 0.5, method = "fn")  # LAD regression (excluding intercept column)
  return(coef(fit))
}

# Function to simulate the scaled estimators and their distribution
simulate_scaled_estimators <- function(T, beta_true, gamma_values, N) {
  p <- length(gamma_values)  # Number of regressors (excluding intercept)
  scaled_beta_differences <- matrix(NA, nrow = N, ncol = p + 1)  # Store results for N iterations
  
  # Perform N iterations
  for (i in 1:N) {
    # Generate data
    data <- generate_cauchy_data(T, beta_true, gamma_values)
    X <- data$X
    y <- data$y
    
    # Fit LAD model
    beta_hat <- fit_lad(X, y)
    
    # Scale the differences: T^{1/2} for intercept, T^{gamma_k + 1/2} for each coefficient
    scaling_factors <- c(T^(1/2), T^(gamma_values + 1/2))
    scaled_beta_differences[i, ] <- scaling_factors * (beta_hat - beta_true)
  }
  
  return(scaled_beta_differences)
}

# Function to compute the theoretical inverse Cauchy matrix
compute_theoretical_cauchy_inv <- function(gamma_values) {
  p <- length(gamma_values)
  C <- matrix(0, nrow = p + 1, ncol = p + 1)
  
  # Handle the intercept (i.e., the first row/column)
  for (i in 1:(p + 1)) {
    for (j in 1:(p + 1)) {
      if (i == 1 && j == 1) {
        # Intercept term
        C[i, j] <- 1  # Value for intercept vs intercept
      } else if (i == 1) {
        # Intercept and gamma term
        C[i, j] <- 1 / (1 + gamma_values[j - 1])
      } else if (j == 1) {
        # Gamma term and intercept
        C[i, j] <- 1 / (1 + gamma_values[i - 1])
      } else {
        # Gamma terms (both i and j)
        C[i, j] <- 1 / (gamma_values[i - 1] + gamma_values[j - 1] + 1)
      }
    }
  }
  
  return(solve(C))  # Return the inverse of the Cauchy matrix
}

# Function to compute the Frobenius norm
frobenius_norm <- function(A) {
  return(sqrt(sum(A^2)))
}

# Function to compute the empirical covariance matrix from scaled estimators
compute_empirical_cov <- function(scaled_beta_differences) {
  return(cov(scaled_beta_differences))  # Covariance of the scaled estimators
}

# Function to compare empirical and theoretical covariance matrices
compare_cov_matrices <- function(empirical_cov, theoretical_cov) {
  # Compute Frobenius norm of the difference
  return(frobenius_norm(empirical_cov - theoretical_cov))
}

# Parameters
gamma_values <- c(0.5, 1, 1.5)  # Different gamma_k values
beta_true <- c(1, 2, 3, 4)  # True beta values (including intercept)
p <- length(gamma_values)  # Set p based on the number of gamma values
sample_sizes <- c(100, 500, 1000, 5000)  # Larger sample sizes
N <- 100  # Number of iterations

# Theoretical inverse Cauchy matrix
theoretical_c_inv <- compute_theoretical_cauchy_inv(gamma_values)

# Simulate the experiment for each sample size
results <- lapply(sample_sizes, function(T) {
  # Simulate the scaled estimators
  scaled_estimators <- simulate_scaled_estimators(T, beta_true, gamma_values, N)
  
  # Compute the empirical covariance matrix
  empirical_cov <- compute_empirical_cov(scaled_estimators)
  
  # Compare empirical and theoretical covariance matrices
  # frobenius_diff <- compare_cov_matrices(empirical_cov, theoretical_c_inv)
  
  # Function to normalize a matrix
  normalize_matrix <- function(A) {
    return(A / sqrt(sum(diag(A)^2)))
  }
  
  # Compute the normalized empirical covariance matrix
  normalized_empirical_cov <- normalize_matrix(empirical_cov)
  normalized_theoretical_cov <- normalize_matrix(theoretical_c_inv)
  
  # Compare normalized matrices
  frobenius_diff <- compare_cov_matrices(normalized_empirical_cov, normalized_theoretical_cov)
  
  return(frobenius_diff)
})


# Analyze results: Frobenius norm differences for each sample size
mean_frobenius <- unlist(results)

# Print the Frobenius norm differences for each sample size
mean_frobenius

# Plot the Frobenius norm differences
plot(sample_sizes, mean_frobenius, type = "b", col = "blue", pch = 19,
     xlab = "Sample Size (T)", ylab = "Frobenius Norm of Difference",
     main = "Frobenius Norm of Scaled Empirical Covariance Matrix vs Cauchy Matrix")
grid()
