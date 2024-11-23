# This is an updated version of the script Nov_17.R
# It uses explicit forms of variance and confidence intervals.

# Load necessary libraries
library(quantreg)

# Function to generate Laplace-distributed noise
generate_laplace_noise <- function(n, scale) {
  signs <- rbinom(n, 1, 0.5) * 2 - 1
  noise <- signs * rexp(n, rate = 1 / scale)
  return(noise)
}

# Explicit variance approximation formulas from colleague
compute_variance_p1 <- function(f0, T_plus_k) {
  1 / (f0^2 * T_plus_k)
}

compute_variance_p2 <- function(f0, T_plus_k) {
  9 / (4 * f0^2 * T_plus_k)
}

simulate_trajectory <- function(scale, T, K, p = 1) {
  n <- T + K
  time <- 1:n
  true_beta <- seq(1, p+1)  #rep(1, p + 1)  # True coefficients of length (p + 1)
  
  # Generate Laplace noise
  laplace_noise <- generate_laplace_noise(n, scale)
  
  # Construct predictors (polynomial terms up to degree p)
  predictors <- as.matrix(cbind(1, poly(time, degree = p, raw = TRUE)))
  series_value <- predictors %*% true_beta + laplace_noise
  
  # Split data into training and forecasting sets
  predictors_train <- predictors[1:T, ]
  predictors_forecast <- predictors[(T + 1):n, ]
  series_train <- series_value[1:T]
  series_forecast <- series_value[(T + 1):n]
  
  # Fit LAD model
  fit <- rq(series_train ~ predictors_train[, -1], tau = 0.5, method = "fn")
  beta_hat <- coef(fit)
  
  # Predictions
  predictions <- as.vector(predictors_forecast %*% beta_hat)
  true_values <- series_forecast
  
  # Density at zero for Laplace noise
  f0 <- 1 / (2 * scale)
  
  # Confidence intervals using explicit variance approximations
  hilbert_conf_intervals <- matrix(NA, nrow = K, ncol = 2)
  for (k in 1:K) {
    T_plus_k <- T + k
    if (p == 1) {
      variance <- compute_variance_p1(f0, T_plus_k)
    } else if (p == 2) {
      variance <- compute_variance_p2(f0, T_plus_k)
    } else {
      stop("Explicit variance approximation is only defined for p = 1 or p = 2.")
    }
    error_margin <- qnorm(0.975) * sqrt(variance)
    hilbert_conf_intervals[k, ] <- c(predictions[k] - error_margin, predictions[k] + error_margin)
  }
  
  # Confidence intervals using alternative covariance
  alt_cov_matrix <- solve(t(predictors_train) %*% predictors_train) / (4 * f0^2)
  alt_conf_intervals <- matrix(NA, nrow = K, ncol = 2)
  for (k in 1:K) {
    x_new <- predictors_forecast[k, ]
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
p_values <- c(1, 2)  # Orders of the polynomial
set.seed(123)

results <- lapply(p_values, function(p) {
  lapply(scales, function(scale) simulate_trajectory(scale, T, K, p))
})

# Plot for p = 1
png("conf_intervals_p1.png", width = 1600, height = 1200, res = 150)
par(mfrow = c(2, 2), mar = c(5, 5, 4, 2))  # 2x2 layout for the four scales

p_idx <- which(p_values == 1)  # Index for p = 1
for (scale_idx in seq_along(scales)) {
  res <- results[[p_idx]][[scale_idx]]  # Extract results for p = 1 and current scale
  forecast_time <- (T + 1):(T + K)  # Forecast period
  
  # Plot predictions with confidence intervals
  plot(forecast_time, res$predictions, type = "l", col = "black", lwd = 2,
       xlab = "Time", ylab = "Series Value",
       main = paste0("p = 1, Scale = ", scales[scale_idx]),
       ylim = range(c(res$hilbert_conf_intervals, res$alt_conf_intervals, res$predictions)))
  
  # Add true values
  lines(forecast_time, res$true_values, col = "darkgray", lty = 2, lwd = 2)
  
  # Add Hilbert-based confidence intervals
  lines(forecast_time, res$hilbert_conf_intervals[, 1], col = "red", lwd = 2)
  lines(forecast_time, res$hilbert_conf_intervals[, 2], col = "red", lwd = 2)
  
  # Add Alternative-based confidence intervals
  lines(forecast_time, res$alt_conf_intervals[, 1], col = "blue", lwd = 2, lty = 2)
  lines(forecast_time, res$alt_conf_intervals[, 2], col = "blue", lwd = 2, lty = 2)
  
  # Add legend (only for the first plot)
  if (scale_idx == 1) {
    legend("topleft",
           legend = c("Predictions", "True Values", "Hilbert CI", "Alternative CI"),
           col = c("black", "darkgray", "red", "blue"),
           lty = c(1, 2, 1, 2), lwd = c(2, 2, 2, 2), bty = "n")
  }
}
dev.off()

# Plot for p = 2
png("conf_intervals_p2.png", width = 1600, height = 1200, res = 150)
par(mfrow = c(2, 2), mar = c(5, 5, 4, 2))  # 2x2 layout for the four scales

p_idx <- which(p_values == 2)  # Index for p = 2
for (scale_idx in seq_along(scales)) {
  res <- results[[p_idx]][[scale_idx]]  # Extract results for p = 2 and current scale
  forecast_time <- (T + 1):(T + K)  # Forecast period
  
  # Plot predictions with confidence intervals
  plot(forecast_time, res$predictions, type = "l", col = "black", lwd = 2,
       xlab = "Time", ylab = "Series Value",
       main = paste0("p = 2, Scale = ", scales[scale_idx]),
       ylim = range(c(res$hilbert_conf_intervals, res$alt_conf_intervals, res$predictions)))
  
  # Add true values
  lines(forecast_time, res$true_values, col = "darkgray", lty = 2, lwd = 2)
  
  # Add Hilbert-based confidence intervals
  lines(forecast_time, res$hilbert_conf_intervals[, 1], col = "red", lwd = 2)
  lines(forecast_time, res$hilbert_conf_intervals[, 2], col = "red", lwd = 2)
  
  # Add Alternative-based confidence intervals
  lines(forecast_time, res$alt_conf_intervals[, 1], col = "blue", lwd = 2, lty = 2)
  lines(forecast_time, res$alt_conf_intervals[, 2], col = "blue", lwd = 2, lty = 2)
  
  # Add legend (only for the first plot)
  if (scale_idx == 1) {
    legend("topleft",
           legend = c("Predictions", "True Values", "Hilbert CI", "Alternative CI"),
           col = c("black", "darkgray", "red", "blue"),
           lty = c(1, 2, 1, 2), lwd = c(2, 2, 2, 2), bty = "n")
  }
}
dev.off()

