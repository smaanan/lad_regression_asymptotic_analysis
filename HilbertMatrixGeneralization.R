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

# Function to compute the diagonal scaling matrix diag(T^(1/2), ..., T^(p+1/2))
compute_scaling_matrix <- function(T, p) {
  scaling_factors <- T^((1:(p + 1)) / 2)
  return(diag(scaling_factors))
}

# Function to compute the Frobenius norm
frobenius_norm <- function(A) {
  return(sqrt(sum(A^2)))
}

# Function to simulate the experiment for N iterations and compute results
simulate_hilbert_experiment <- function(T, beta_true, p, N) {
  frobenius_differences <- numeric(N)  # To store Frobenius norm differences
  
  # Perform N iterations
  for (i in 1:N) {
    # Generate data
    data <- generate_polynomial_data(T, beta_true, p)
    X <- data$X
    y <- data$y
    
    # Fit LAD model
    beta_hat <- fit_lad(X, y)
    
    # Compute empirical covariance matrix (X'X)
    A_p1 <- t(X) %*% X
    
    # Diagonal scaling matrices
    scaling_matrix <- compute_scaling_matrix(T, p)
    
    # Apply the scaling
    scaled_empirical_cov <- scaling_matrix %*% solve(A_p1) %*% scaling_matrix
    
    # Compute theoretical Hilbert matrix
    H <- matrix(0, nrow = p + 1, ncol = p + 1)
    for (i in 1:(p + 1)) {
      for (j in 1:(p + 1)) {
        H[i, j] <- 1 / (i + j - 1)
      }
    }
    
    # Compute Frobenius norm of the difference
    frobenius_differences[i] <- frobenius_norm(scaled_empirical_cov - H)
  }
  
  return(frobenius_differences)
}

# Parameters
beta_true <- c(1, 2, 3)  # True beta values for polynomial regression (p = 2)
sample_sizes <- c(100, 500, 1000, 5000)  # Larger sample sizes
p <- 2  # Degree of the polynomial
N <- 100  # Number of iterations

# Simulate the experiment for each sample size
results <- lapply(sample_sizes, function(T) {
  simulate_hilbert_experiment(T, beta_true, p, N)
})

# Analyze results: Mean and standard deviation of the Frobenius norm differences
mean_frobenius <- sapply(results, mean)
sd_frobenius <- sapply(results, sd)

# Print the means and standard deviations for each sample size
mean_frobenius
sd_frobenius

# Plot the mean Frobenius norm differences with error bars
plot(sample_sizes, mean_frobenius, type = "b", col = "blue", pch = 19,
     xlab = "Sample Size (T)", ylab = "Mean Frobenius Norm of Difference",
     main = "Frobenius Norm of Scaled Empirical Covariance Matrix vs Hilbert Matrix")
#arrows(sample_sizes, mean_frobenius - sd_frobenius, sample_sizes, mean_frobenius + sd_frobenius, length = 0.1, angle = 90, code = 3, col = "blue")
grid()
