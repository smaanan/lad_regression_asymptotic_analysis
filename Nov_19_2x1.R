library(quantreg)
library(ellipse)
library(MASS)

# Generate AR(1) noise
generate_ar1_noise <- function(T, rho, epsilon_dist) {
  e <- numeric(T)
  epsilon <- epsilon_dist(T)
  e[1] <- epsilon[1]
  for (t in 2:T) {
    e[t] <- rho * e[t - 1] + epsilon[t]
  }
  return(e)
}

# Generate data with AR(1) noise
generate_data_ar1 <- function(T, beta_true, rho, epsilon_dist) {
  e <- generate_ar1_noise(T, rho, epsilon_dist)
  t <- 1:T
  X <- cbind(1, t)  # Include intercept
  y <- X %*% beta_true + e
  return(list(X = X, y = y, e = e))
}

# Fit LAD model
fit_lad <- function(X, y) {
  fit <- rq(y ~ X[, -1], tau = 0.5, method = "fn")
  return(coef(fit))
}

# Compute scaling factors
compute_scaling_factors <- function(T) {
  return(c(sqrt(T), T^(3/2)))
}

# Compute theoretical covariance
compute_theoretical_cov <- function(T, rho) {
  cov_signs <- matrix(0, nrow = T, ncol = T)
  for (t in 1:T) {
    for (s in 1:T) {
      cov_signs[t, s] <- rho^(abs(t - s))  # AR(1) covariance of signs
    }
  }
  z_t_T <- cbind(1 / sqrt(T), (1:T) / sqrt(sum((1:T)^2)))  # Normalized design matrix
  theoretical_cov <- t(z_t_T) %*% cov_signs %*% z_t_T
  return(theoretical_cov)
}

# Simulation and validation
simulate_noise <- function(T, N, rho, beta_true, epsilon_dist, noise_type) {
  scaling_factors <- compute_scaling_factors(T)
  scaled_diffs <- matrix(0, nrow = N, ncol = 2)
  
  for (i in 1:N) {
    data <- generate_data_ar1(T, beta_true, rho, epsilon_dist)
    X <- data$X
    y <- data$y
    beta_hat <- fit_lad(X, y)
    scaled_diffs[i, ] <- scaling_factors * (beta_hat - beta_true)
  }
  
  empirical_cov <- cov(scaled_diffs)
  empirical_mean <- colMeans(scaled_diffs)
  theoretical_cov <- compute_theoretical_cov(T, rho)
  
  # Align the theoretical covariance eigenvectors with empirical covariance eigenvectors
  eig_empirical <- eigen(empirical_cov)
  eig_theoretical <- eigen(theoretical_cov)
  
  alignment_matrix <- eig_empirical$vectors %*% solve(eig_theoretical$vectors)
  theoretical_cov_aligned <- alignment_matrix %*% theoretical_cov %*% t(alignment_matrix)
  
  return(list(
    scaled_diffs = scaled_diffs,
    empirical_cov = empirical_cov,
    theoretical_cov = theoretical_cov_aligned,
    empirical_mean = empirical_mean,
    noise_type = noise_type
  ))
}

# Plot results
plot_results <- function(results, output_file) {
  png(output_file, width = 1200, height = 800, res = 150)
  par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))
  
  for (result in results) {
    scaled_diffs <- result$scaled_diffs
    theoretical_cov <- result$theoretical_cov
    empirical_cov <- result$empirical_cov
    empirical_mean <- result$empirical_mean
    noise_type <- result$noise_type
    
    plot(scaled_diffs, pch = 20, col = rgb(0.5, 0.5, 0.5, 0.3),
         xlab = expression(W[T]^1),
         ylab = expression(W[T]^2),
         main = paste("Scatter Plot of W_T Components\nNoise Type:", noise_type)
         )
    
    # Add theoretical ellipse
    lines(ellipse(theoretical_cov, centre = c(0, 0), level = 0.95), col = "black", lwd = 2)
    
    # Add empirical ellipse
    lines(ellipse(empirical_cov, centre = empirical_mean, level = 0.95), col = "blue", lwd = 2)
    
    # Add eigenvectors (empirical)
    eig_empirical <- eigen(empirical_cov)
    for (i in 1:2) {
      arrows(0, 0, eig_empirical$vectors[1, i] * sqrt(eig_empirical$values[i]),
             eig_empirical$vectors[2, i] * sqrt(eig_empirical$values[i]),
             col = "blue", lwd = 2, length = 0.1)
    }
    
    # Add eigenvectors (theoretical)
    eig_theoretical <- eigen(theoretical_cov)
    for (i in 1:2) {
      arrows(0, 0, eig_theoretical$vectors[1, i] * sqrt(eig_theoretical$values[i]),
             eig_theoretical$vectors[2, i] * sqrt(eig_theoretical$values[i]),
             col = "black", lwd = 2, length = 0.1)
    }
    
    # Add eigenvalues to the top right corner
    legend_text <- lapply(1:2, function(j) {
      bquote(lambda[.(j)] == .(round(eig_empirical$values[j], 2)))
    })
    legend("topright", legend = legend_text, text.col = "black", bty = "n", cex = 1)
  }
  
  dev.off()
}

# Parameters
T <- 500
N <- 1000
rho <- 0.5
beta_true <- c(1, 2)

# Noise distributions
epsilon_dist_gaussian <- function(n) rnorm(n, mean = 0, sd = 1)
epsilon_dist_laplace <- function(n) {
  signs <- rbinom(n, 1, 0.5) * 2 - 1
  noise <- signs * rexp(n, rate = 1 / 1)
  return(noise)
}

# Run simulations
results_gaussian <- simulate_noise(T, N, rho, beta_true, epsilon_dist_gaussian, "Gaussian")
results_laplace <- simulate_noise(T, N, rho, beta_true, epsilon_dist_laplace, "Laplace")

# Combine results and plot
plot_results(list(results_gaussian, results_laplace), "Stationary_Noise_Comparison_Fixed.png")
