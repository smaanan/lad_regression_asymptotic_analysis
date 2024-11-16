# Estimate f(0) from residuals
estimate_f0 <- function(residuals) {
  density_est <- density(residuals, bw = "nrd0")  # Use kernel density estimation
  approx(density_est$x, density_est$y, xout = 0)$y  # Density at zero
}

# Main simulation with empirical f(0)
simulate_predictions_with_empirical_f0 <- function(scale, T_values, K, p = 1) {
  results <- list()
  for (T in T_values) {
    n <- T + K
    month <- 1:n
    true_beta <- c(1, 2)
    laplace_noise <- generate_laplace_noise(n, scale)
    series_value <- true_beta[1] + true_beta[2] * month + laplace_noise
    data <- data.frame(month = month, series_value = series_value)
    
    # Fit LAD model
    fit <- rq(series_value ~ month, data = data[1:T, ], tau = 0.5, method = "fn")
    beta_hat <- coef(fit)
    residuals <- resid(fit)
    
    # Estimate empirical f(0)
    f0_hat <- estimate_f0(residuals)
    variances <- numeric(K)
    for (k in 1:K) {
      T_plus_k <- T + k
      H_inv <- inverse_hilbert(p)
      variances[k] <- (H_inv[1, 1] / T + H_inv[2, 2] / T^3 + 2 * H_inv[1, 2] / T^2) / (4 * f0_hat^2)
    }
    
    # Forecast
    predictions <- numeric(K)
    forecast_errors <- numeric(K)
    for (k in 1:K) {
      T_plus_k <- T + k
      predictions[k] <- beta_hat[1] + beta_hat[2] * T_plus_k
      forecast_errors[k] <- abs(series_value[T_plus_k] - predictions[k])
    }
    
    results[[as.character(T)]] <- list(
      T = T,
      predictions = predictions,
      forecast_errors = forecast_errors,
      theoretical_variances = variances,
      true_values = series_value[(T + 1):(T + K)]
    )
  }
  return(results)
}

# Parameters
scale_values <- c(5, 100, 1000)
T_values <- c(50, 100, 200)  # Varying training sizes
K <- 5  # Forecast periods
N <- 1000  # Number of iterations for averaging

# Storage for averaged results
new_average_forecast_errors <- matrix(0, nrow = length(scale_values), ncol = length(T_values))
new_average_theoretical_variances <- matrix(0, nrow = length(scale_values), ncol = length(T_values))

# Run simulations for each scale and T, averaged over N iterations
for (i in seq_along(scale_values)) {
  scale <- scale_values[i]
  cat("Running simulations for scale =", scale, "\n")
  
  for (j in seq_along(T_values)) {
    T <- T_values[j]
    forecast_errors_accumulator <- numeric(K * N)
    variances_accumulator <- numeric(K * N)
    
    for (iter in 1:N) {
      results <- simulate_predictions_with_empirical_f0(scale, c(T), K)[[1]]  # Single T for each iteration
      
      forecast_errors_accumulator[((iter - 1) * K + 1):(iter * K)] <- results$forecast_errors
      variances_accumulator[((iter - 1) * K + 1):(iter * K)] <- results$theoretical_variances
    }
    
    # Store averages for the current scale and T
    new_average_forecast_errors[i, j] <- mean(forecast_errors_accumulator)
    new_average_theoretical_variances[i, j] <- mean(variances_accumulator)
  }
}

# Display the updated results
print(new_average_forecast_errors)
print(new_average_theoretical_variances)


png("scales_2.png", width = 900, height = 600, res = 120)
# Plotting comparison of theoretical variances
par(mfrow = c(1, 1), mar = c(5, 5, 4, 2))  # Single plot

# Determine the maximum y-axis limit to ensure all lines fit
y_max <- max(c(log10(average_theoretical_variances), log10(new_average_theoretical_variances)))

y_min <- min(c(log10(average_theoretical_variances), log10(new_average_theoretical_variances)))

# Plot theoretical variances from the previous method
matplot(
  T_values, t(log10(average_theoretical_variances)), type = "b", lty = 1:3, pch = 16:18, col = "black",
  xlab = "T", ylab = expression(paste("Theoretical Variances (average, ", log[10], ")")),
  main = "Comparison of Theoretical Variances by Scale", lwd = 2, ylim = c(y_min-0.1, y_max+1)
)

# Add theoretical variances from the new method
matpoints(
  T_values, t(log10(new_average_theoretical_variances)), type = "b", lty = 1:3, pch = 16:18, col = "red", lwd = 2
)

# Add legend
legend(180, 6.4,
       legend = c("Old", "New"),
       col = c("black", "red"), lty = 1, pch = 16, lwd = 2,
       bg = "white", title = expression(f(0)), bty = "n", cex = 0.8)
legend(145, 6.4, 
       legend = paste("Scale =", scale_values), lty = 1:3, pch = 16:18, col = "black", 
       title = "Scales", bg = "white", bty = "n", cex = 0.8)
dev.off()

