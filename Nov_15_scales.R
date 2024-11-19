library(quantreg)
library(pracma)

# Function to generate Laplace-distributed noise
generate_laplace_noise <- function(n, scale) {
  signs <- rbinom(n, 1, 0.5) * 2 - 1  # Randomly assigns +1 or -1
  noise <- signs * rexp(n, rate = 1 / scale)
  return(noise)
}

# Function to compute the inverse Hilbert matrix
inverse_hilbert <- function(p) {
  H <- matrix(1 / (outer(1:(p + 1), 1:(p + 1), `+`) - 1), nrow = p + 1)
  solve(H)
}

# Main simulation
simulate_predictions <- function(scale, T_values, K, p = 1) {
  results <- list()
  for (T in T_values) {
    n <- T + K
    month <- 1:n
    true_beta <- c(1, 2)  # True coefficients
    laplace_noise <- generate_laplace_noise(n, scale)
    series_value <- true_beta[1] + true_beta[2] * month + laplace_noise
    data <- data.frame(month = month, series_value = series_value)
    
    # Fit LAD model using training data
    fit <- rq(series_value ~ month, data = data[1:T, ], tau = 0.5, method = "fn")
    beta_hat <- coef(fit)
    
    # Forecast future values
    predictions <- numeric(K)
    forecast_errors <- numeric(K)
    for (k in 1:K) {
      T_plus_k <- T + k
      predictions[k] <- beta_hat[1] + beta_hat[2] * T_plus_k
      forecast_errors[k] <- abs(series_value[T_plus_k] - predictions[k])
    }
    
    # Calculate theoretical variance
    H_inv <- inverse_hilbert(p)
    f0 <- 1 / (2 * scale)
    variances <- numeric(K)
    for (k in 1:K) {
      T_plus_k <- T + k
      variances[k] <- (H_inv[1, 1] / T + H_inv[2, 2] / T^3 + 2 * H_inv[1, 2] / T^2) / (4 * f0^2)
    }
    
    # Store results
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
average_forecast_errors <- matrix(0, nrow = length(scale_values), ncol = length(T_values))
average_theoretical_variances <- matrix(0, nrow = length(scale_values), ncol = length(T_values))

# Run simulations for each scale and T, averaged over N iterations
for (i in seq_along(scale_values)) {
  scale <- scale_values[i]
  cat("Running simulations for scale =", scale, "\n")
  
  for (j in seq_along(T_values)) {
    T <- T_values[j]
    forecast_errors_accumulator <- numeric(K * N)
    variances_accumulator <- numeric(K * N)
    
    for (iter in 1:N) {
      results <- simulate_predictions(scale, c(T), K)[[1]]  # Single T for each iteration
      
      forecast_errors_accumulator[((iter - 1) * K + 1):(iter * K)] <- results$forecast_errors
      variances_accumulator[((iter - 1) * K + 1):(iter * K)] <- results$theoretical_variances
    }
    
    # Store averages for the current scale and T
    average_forecast_errors[i, j] <- mean(forecast_errors_accumulator)
    average_theoretical_variances[i, j] <- mean(variances_accumulator)
  }
}

png("scalesX.png", width = 900, height = 600, res = 120)
# Plotting results
par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))  # Side-by-side plots

# Plot 1: Log-average forecast errors
matplot(
  T_values, t(log10(average_forecast_errors)), type = "b", lty = 1:3, pch = 16:18, col = c("gray50", "blue", "black"),
  xlab = "T", ylab = expression(paste("Forecast Errors (average, ",log[10],")")),
  main = "Forecast Errors by Scale", lwd = 2
)
legend(100, 1.8, legend = paste("Scale =", scale_values), col = c("gray50", "blue", "black"),
       lty = 1:3, pch = 16:18, lwd = 2, bty = "n")

# Plot 2: Log-average theoretical variances
matplot(
  T_values, t(log10(average_theoretical_variances)), type = "b", lty = 1:3, pch = 16:18, col = c("gray50", "blue", "black"),
  xlab = "T", ylab = expression(paste("Theoretical Variances (average, ",log[10],")")),
  main = "Theoretical Variances by Scale", lwd = 2
)
legend(100, 2, legend = paste("Scale =", scale_values), col = c("gray50", "blue", "black"),
       lty = 1:3, pch = 16:18, lwd = 2, bty = "n")
dev.off()

