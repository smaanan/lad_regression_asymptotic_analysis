# Load necessary libraries
library(quantreg)
# library(pracma)

# Function to generate Laplace-distributed noise
generate_laplace_noise <- function(n, scale) {
  signs <- rbinom(n, 1, 0.5) * 2 - 1
  noise <- signs * rexp(n, rate = 1 / scale)
  return(noise)
}

# Function to compute the inverse Hilbert matrix
inverse_hilbert <- function(p) {
  H <- matrix(1 / (outer(1:(p + 1), 1:(p + 1), `+`) - 1), nrow = p + 1)
  solve(H)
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
  H_inv <- inverse_hilbert(p)
  f0 <- 1 / (2 * scale)
  hilbert_conf_intervals <- matrix(NA, nrow = K, ncol = 2)
  for (k in 1:K) {
    T_plus_k <- T + k
    variance_hilbert <- (H_inv[1, 1] / T + H_inv[2, 2] / T^3 + 2 * H_inv[1, 2] / T^2) / (4 * f0^2)
    error_margin <- qnorm(0.975) * sqrt(variance_hilbert)
    hilbert_conf_intervals[k, ] <- c(predictions[k] - error_margin, predictions[k] + error_margin)
  }
  
  # Confidence intervals using alternative covariance
  X <- cbind(1, 1:T)  # Design matrix
  alt_cov_matrix <- solve(t(X) %*% X) / (4 * f0^2)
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
results <- lapply(scales, function(scale) simulate_trajectory(scale, T, K))

# Improved Visualization for All Results in a 2x2 Layout

plot_colors <- c("red", "blue")  # Distinct colors for the intervals
png("all_conf_intervalsX.png", width = 1200, height = 800, res = 120)
par(mfrow = c(2, 2), mar = c(5, 5, 4, 2))  # Set up 2x2 plot layout

for (i in seq_along(results)) {
  res <- results[[i]]  # Extract results for the current scale
  forecast_time <- (T + 1):(T + K)  # Forecast period
  
  # Plot the predictions
  plot(forecast_time, res$predictions, type = "l", col = "black", lwd = 2,
       xlab = "Time", ylab = "Series Value",
       main = paste("Scale =", format(scales[i], scientific = FALSE)),
       ylim = range(c(res$hilbert_conf_intervals, res$alt_conf_intervals, res$predictions)))
  
  # Add true values
  lines(forecast_time, res$true_values, col = "darkgray", lty = 2, lwd = 2)
  
  # Add Hilbert CI (solid lines)
  lines(forecast_time, res$hilbert_conf_intervals[, 1], col = plot_colors[1], lwd = 2)
  lines(forecast_time, res$hilbert_conf_intervals[, 2], col = plot_colors[1], lwd = 2)
  
  # Add Alternative CI (dashed lines)
  lines(forecast_time, res$alt_conf_intervals[, 1], col = plot_colors[2], lwd = 2, lty = 2)
  lines(forecast_time, res$alt_conf_intervals[, 2], col = plot_colors[2], lwd = 2, lty = 2)
  
  # Add legend (only in the first plot for clarity)
  if (i == 1) {
    legend("topleft",
           legend = c("Predictions", "True Values", "Hilbert CI", "Alternative CI"),
           col = c("black", "darkgray", plot_colors),
           lty = c(1, 2, 1, 2), lwd = c(2, 2, 2, 2), bty = "n")
  }
}

dev.off()


# Improved Visualization: Complete Series with Forecasts and Confidence Intervals

plot_colors <- c("red", "blue", "green", "black")  # Adjusted colors for each plot
png("trajectory_forecasts_improved.png", width = 1200, height = 800, res = 120)
par(mfrow = c(2, 2), mar = c(5, 5, 4, 2))  # 2x2 layout

for (i in seq_along(scales)) {
  res <- results[[i]]
  scale <- scales[i]
  time_full <- res$time
  observed <- res$series_value
  forecast_time <- (T + 1):(T + K)
  
  # Plot observed trajectory
  plot(time_full, observed, type = "l", col = "gray", lwd = 2,
       xlab = "Time", ylab = "Series Value",
       main = paste("Scale =", format(scale, scientific = TRUE)),
       ylim = range(c(observed, res$predictions, res$hilbert_conf_intervals, res$alt_conf_intervals)))
  
  # Add true future values
  lines(forecast_time, res$true_values, col = "black", lwd = 2, lty = 2)
  
  # Add predictions
  lines(forecast_time, res$predictions, col = plot_colors[i], lwd = 2)
  
  # Add Hilbert confidence intervals as lines
  lines(forecast_time, res$hilbert_conf_intervals[, 1], col = "red", lwd = 1, lty = 1)
  lines(forecast_time, res$hilbert_conf_intervals[, 2], col = "red", lwd = 1, lty = 1)
  
  # Add Alternative confidence intervals as lines
  lines(forecast_time, res$alt_conf_intervals[, 1], col = "blue", lwd = 1, lty = 2)
  lines(forecast_time, res$alt_conf_intervals[, 2], col = "blue", lwd = 1, lty = 2)
  
  # Add legend
  if (i == 1) {  # Add legend only to the first plot for clarity
    legend("topleft",
           legend = c("Observed", "True Future", "Predictions", "Hilbert CI", "Alternative CI"),
           col = c("gray", "black", plot_colors[i], "red", "blue"),
           lty = c(1, 2, 1, 1, 2), lwd = c(2, 2, 2, 1, 1), bty = "n")
  }
}

dev.off()
