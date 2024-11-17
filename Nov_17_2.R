# Load necessary libraries
library(quantreg)

# Function to generate Laplace-distributed noise
generate_laplace_noise <- function(n, scale) {
  signs <- rbinom(n, 1, 0.5) * 2 - 1
  noise <- signs * rexp(n, rate = 1 / scale)
  return(noise)
}

# Function to solve systems involving the Hilbert matrix
solve_hilbert <- function(p, rhs) {
  H <- matrix(1 / (outer(1:(p + 1), 1:(p + 1), `+`) - 1), nrow = p + 1)
  solve(H, rhs)  # Solve H * x = rhs
}

# Main simulation function
simulate_trajectory <- function(scale, T, K, p = 1) {
  n <- T + K
  time <- 1:n
  true_beta <- c(1, 2)  # True coefficients
  laplace_noise <- generate_laplace_noise(n, scale)
  series_value <- true_beta[1] + true_beta[2] * time + laplace_noise
  data <- data.frame(time = time, series_value = series_value)
  
  # Fit LAD model
  fit <- rq(series_value ~ time, data = data[1:T, ], tau = 0.5, method = "fn")
  beta_hat <- coef(fit)
  
  # Predictions
  predictions <- beta_hat[1] + beta_hat[2] * (T + 1):(T + K)
  true_values <- series_value[(T + 1):(T + K)]
  
  # Confidence intervals using Hilbert matrix
  hilbert_conf_intervals <- matrix(NA, nrow = K, ncol = 2)
  f0 <- 1 / (2 * scale)
  
  # Compute inverse Hilbert coefficients (avoiding direct inversion)
  rhs <- diag(1, p + 1)  # Identity matrix to compute rows of inverse
  H_inv_rows <- sapply(1:(p + 1), function(i) solve_hilbert(p, rhs[, i]))
  H_inv <- t(H_inv_rows)
  
  for (k in 1:K) {
    T_plus_k <- T + k
    variance_hilbert <- (H_inv[1, 1] / T + H_inv[2, 2] / T^3 + 2 * H_inv[1, 2] / T^2) / (4 * f0^2)
    error_margin <- qnorm(0.975) * sqrt(variance_hilbert)
    hilbert_conf_intervals[k, ] <- c(predictions[k] - error_margin, predictions[k] + error_margin)
  }
  
  # Confidence intervals using alternative covariance
  X <- cbind(1, 1:T)  # Design matrix
  alt_cov_matrix <- solve(t(X) %*% X) / (4 * f0^2)  # Solve without direct inversion
  alt_conf_intervals <- matrix(NA, nrow = K, ncol = 2)
  
  for (k in 1:K) {
    T_plus_k <- T + k
    x_new <- c(1, T_plus_k)
    variance_alt <- t(x_new) %*% alt_cov_matrix %*% x_new
    error_margin <- qnorm(0.975) * sqrt(variance_alt)
    alt_conf_intervals[k, ] <- c(predictions[k] - error_margin, predictions[k] + error_margin)
  }
  
  return(list(
    time = time,
    series_value = series_value,
    predictions = predictions,
    true_values = true_values,
    hilbert_conf_intervals = hilbert_conf_intervals,
    alt_conf_intervals = alt_conf_intervals
  ))
}

# Simulation parameters
scales <- c(1, 1/10, 1/100, 1/1000)
T <- 100
K <- 10  # Forecast periods

set.seed(123)
# Run simulations
results0 <- lapply(scales, function(scale) simulate_trajectory(scale, T, K))

# Example visualization for a single scale
plot_results <- function(results, scale) {
  idx <- which(scales == scale)
  res <- results[[idx]]
  
  # Plot the time series
  plot(
    res$time, res$series_value, type = "l", col = "black", lwd = 2,
    xlab = "Time", ylab = "Value", main = paste("Scale =", scale)
  )
  
  # Add predictions
  lines((T + 1):(T + K), res$predictions, col = "blue", lwd = 2)
  
  # Add confidence intervals
  polygon(c((T + 1):(T + K), rev((T + 1):(T + K))),
          c(res$hilbert_conf_intervals[, 1], rev(res$hilbert_conf_intervals[, 2])),
          col = rgb(1, 0, 0, 0.2), border = NA)
  
  polygon(c((T + 1):(T + K), rev((T + 1):(T + K))),
          c(res$alt_conf_intervals[, 1], rev(res$alt_conf_intervals[, 2])),
          col = rgb(0, 0, 1, 0.2), border = NA)
  
  legend("topleft", legend = c("True Values", "Predictions", "Hilbert CI", "Alt Covariance CI"),
         col = c("black", "blue", "red", "blue"), lty = 1, pch = NA, lwd = 2,
         fill = c(NA, NA, rgb(1, 0, 0, 0.2), rgb(0, 0, 1, 0.2)))
}

# Visualize results for a single scale (example: scale = 1/10)
plot_results(results, 1/10)
