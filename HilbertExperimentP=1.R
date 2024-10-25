library(quantreg)

generate_polynomial_data <- function(T, beta_true, p, scale = 1) {
  rlaplace <- function(n, scale = 1) {
    return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
  }
  e <- rlaplace(T, scale = scale)
  t <- 1:T
  X <- cbind(1, poly(t, degree = p, raw = TRUE))
  y <- X %*% beta_true + e
  return(list(X = X, y = y))
}

fit_lad <- function(X, y) {
  fit <- rq(y ~ X[, -1], tau = 0.5, method = "fn")
  return(coef(fit))
}

compute_scaling_factors <- function(T, p) {
  scaling_factors <- T^((2 * (0:p) + 1) / 2)
  return(scaling_factors)
}

frobenius_norm <- function(A) {
  return(sqrt(sum(A^2)))
}

compute_theoretical_hilbert_inv <- function(p) {
  H <- matrix(0, nrow = p + 1, ncol = p + 1)
  for (i in 1:(p + 1)) {
    for (j in 1:(p + 1)) {
      H[i, j] <- 1 / (i + j - 1)
    }
  }
  return(solve(H))
}

simulate_hilbert_experiment_p1 <- function(T, beta_true, p, N) {
  scaled_estimator_differences <- matrix(0, nrow = N, ncol = p + 1)
  beta_estimates <- matrix(0, nrow = N, ncol = p + 1)
  residual_errors <- numeric(N)
  
  for (i in 1:N) {
    data <- generate_polynomial_data(T, beta_true, p)
    X <- data$X
    y <- data$y
    beta_hat <- fit_lad(X, y)
    beta_estimates[i, ] <- beta_hat
    residual_errors[i] <- mean(abs(y - X %*% beta_hat))
    scaling_factors <- compute_scaling_factors(T, p)
    scaled_estimator_differences[i, ] <- scaling_factors * (beta_hat - beta_true)
  }
  
  empirical_cov <- cov(scaled_estimator_differences)
  theoretical_cov <- compute_theoretical_hilbert_inv(p)
  frobenius_difference <- frobenius_norm(empirical_cov - theoretical_cov)
  mean_scaled_diff_whole <- mean(apply(scaled_estimator_differences, 1, function(row) sqrt(sum(row^2))))
  
  return(list(frobenius_diff = frobenius_difference,
              mean_scaled_diff_whole = mean_scaled_diff_whole,
              beta_estimates = beta_estimates,
              avg_residual_errors = mean(residual_errors)))
}

beta_true <- c(1, 2)
sample_sizes <- c(10, 50, 100, 500, 1000)
p <- 1
N <- 1000

results_p1 <- lapply(sample_sizes, function(T) {
  simulate_hilbert_experiment_p1(T, beta_true, p, N)
})

frobenius_results_p1 <- sapply(results_p1, function(res) res$frobenius_diff)
mean_scaled_diff_whole_p1 <- sapply(results_p1, function(res) res$mean_scaled_diff_whole)
beta_estimates_p1 <- lapply(results_p1, function(res) res$beta_estimates)
avg_residual_errors_p1 <- sapply(results_p1, function(res) res$avg_residual_errors)

print("Frobenius Norms for each T:")
print(frobenius_results_p1)

print("Mean Euclidean Norm of Scaled Differences for each T:")
print(mean_scaled_diff_whole_p1)

print("Average Residual Errors for each T:")
print(avg_residual_errors_p1)

save(beta_estimates_p1, avg_residual_errors_p1, file = "simulation_results_p1.RData")
