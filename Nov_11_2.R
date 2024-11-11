library(quantreg)
library(ellipse)
library(stringr)
library(MASS)

set.seed(123)
sample_sizes <- 5000
N <- 1000
max_p <- 2
density_types <- c("gaussian", "laplace", "cauchy")

generate_noise <- function(T, density_type, scale = 1) {
  if (density_type == "gaussian") {
    return(rnorm(T, mean = 0, sd = scale))
  } else if (density_type == "laplace") {
    rlaplace <- function(n, scale = 1) rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale)
    return(rlaplace(T, scale = scale))
  } else if (density_type == "cauchy") {
    return(rcauchy(T, location = 0, scale = scale))
  }
}

generate_polynomial_data <- function(T, beta_true, p, density_type, scale = 1) {
  e <- generate_noise(T, density_type, scale = scale)
  t <- 1:T
  X <- cbind(1, poly(t, degree = p, raw = TRUE))
  y <- X %*% beta_true + e
  return(list(X = X, y = y))
}

fit_lad <- function(X, y) {
  fit <- rq(y ~ X[, -1], tau = 0.5, method = "fn")
  return(coef(fit))
}

compute_theoretical_hilbert_inv <- function(p) {
  H <- matrix(0, nrow = p + 1, ncol = p + 1)
  for (i in 1:(p + 1)) for (j in 1:(p + 1)) H[i, j] <- 1 / (i + j - 1)
  return(solve(H))
}

compute_scaling_factors <- function(T, p) {
  return(T^((2 * (0:p) + 1) / 2))
}

analyze_variance_and_save_results <- function(sample_sizes, N, max_p, density_types) {
  results_list <- list()
  
  for (density_type in density_types) {
    density_results <- list()
    
    for (p in 1:max_p) {
      beta_true <- rep(1, p + 1)
      hilbert_inv <- compute_theoretical_hilbert_inv(p)
      
      f0 <- if (density_type == "gaussian") 1 / sqrt(2 * pi) else 1
      theoretical_cov <- hilbert_inv / (4 * f0^2)
      
      for (T in sample_sizes) {
        scaled_diffs <- matrix(0, nrow = N, ncol = p + 1)
        
        for (i in 1:N) {
          data <- generate_polynomial_data(T, beta_true, p, density_type)
          X <- data$X
          y <- data$y
          beta_hat <- fit_lad(X, y)
          scaling_factors <- compute_scaling_factors(T, p)
          scaled_diffs[i, ] <- scaling_factors * (beta_hat - beta_true)
        }
        
        empirical_cov <- cov(scaled_diffs)
        mean_scaled_diffs <- colMeans(scaled_diffs)
        eig <- eigen(empirical_cov)
        
        density_results[[paste0("p_", p, "_T_", T)]] <- list(
          mean_scaled_diffs = mean_scaled_diffs,
          empirical_cov = empirical_cov,
          eigenvalues = eig$values,
          eigenvectors = eig$vectors
        )
      }
    }
    
    results_list[[density_type]] <- density_results
  }
  
  return(results_list)
}

# Run analysis and save results
analysis_results <- analyze_variance_and_save_results(sample_sizes, N, max_p, density_types)

# Optionally, save results to file for later access
save(analysis_results, file = "Asymptotic_Covariance_Analysis_Results.RData")

load("Asymptotic_Covariance_Analysis_Results.RData")
print(analysis_results)  # View saved results
