# Load necessary libraries
library(quantreg)

# Function to generate Laplace-distributed noise
generate_laplace_noise <- function(n, scale) {
  signs <- rbinom(n, 1, 0.5) * 2 - 1  # Randomly assigns +1 or -1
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

# Main simulation
simulate_predictions <- function(scale, T_values, K, p = 1) {
  results <- list()
  
  for (T in T_values) {
    n <- T + K
    month <- 1:n
    true_beta <- seq(1, p + 1)  # True coefficients of length (p + 1)
    laplace_noise <- generate_laplace_noise(n, scale)
    
    # Construct predictors (polynomial terms up to degree p)
    predictors <- as.matrix(cbind(1, poly(month, degree = p, raw = TRUE)))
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
    
    # Calculate explicit variances for Hilbert-based confidence intervals
    hilbert_variances <- numeric(K)
    for (k in 1:K) {
      T_plus_k <- T + k
      if (p == 1) {
        hilbert_variances[k] <- compute_variance_p1(f0, T_plus_k)
      } else if (p == 2) {
        hilbert_variances[k] <- compute_variance_p2(f0, T_plus_k)
      } else {
        stop("Explicit variance approximation is only defined for p = 1 or p = 2.")
      }
    }
    
    # Store results
    results[[as.character(T)]] <- list(
      T = T,
      predictions = predictions,
      forecast_errors = abs(true_values - predictions),
      theoretical_variances = hilbert_variances,
      true_values = true_values
    )
  }
  
  return(results)
}

# Parameters
scale_values <- c(5, 100, 1000)
T_values <- c(50, 100, 200)  # Varying training sizes
K <- 5  # Forecast periods
p_values <- c(1, 2)  # Orders of the polynomial
N <- 1000  # Number of iterations for averaging

# Run simulations for each scale and p
average_results <- list()
for (p in p_values) {
  average_forecast_errors <- matrix(0, nrow = length(scale_values), ncol = length(T_values))
  average_theoretical_variances <- matrix(0, nrow = length(scale_values), ncol = length(T_values))
  
  for (i in seq_along(scale_values)) {
    scale <- scale_values[i]
    for (j in seq_along(T_values)) {
      T <- T_values[j]
      forecast_errors_accumulator <- numeric(K * N)
      variances_accumulator <- numeric(K * N)
      
      for (iter in 1:N) {
        results <- simulate_predictions(scale, c(T), K, p)[[1]]  # Single T for each iteration
        
        forecast_errors_accumulator[((iter - 1) * K + 1):(iter * K)] <- results$forecast_errors
        variances_accumulator[((iter - 1) * K + 1):(iter * K)] <- results$theoretical_variances
      }
      
      # Store averages for the current scale and T
      average_forecast_errors[i, j] <- mean(forecast_errors_accumulator)
      average_theoretical_variances[i, j] <- mean(variances_accumulator)
    }
  }
  
  # Save results for current p
  average_results[[paste0("p=", p)]] <- list(
    forecast_errors = average_forecast_errors,
    theoretical_variances = average_theoretical_variances
  )
}


# Combine plots for p = 1 and p = 2 in a 2x2 layout
png("scales_combined.png", width = 900, height = 900, res = 120)
par(mfrow = c(2, 2), mar = c(5, 5, 4, 2))  # 2x2 layout

for (p_idx in seq_along(p_values)) {
  p <- p_values[p_idx]
  errors <- average_results[[paste0("p=", p)]]$forecast_errors
  variances <- average_results[[paste0("p=", p)]]$theoretical_variances
  
  # Plot 1: Forecast Errors
  matplot(
    T_values, t(log10(errors)), type = "b", lty = 1:3, pch = 16:18, col = c("gray50", "blue", "black"),
    xlab = "T", ylab = expression(paste("Forecast Errors (average, ", log[10], ")")),
    main = paste("Forecast Errors | p =", p), lwd = 2
  )
  legend(100, 1.8, legend = paste("Scale =", scale_values), col = c("gray50", "blue", "black"),
         lty = 1:3, pch = 16:18, lwd = 2, bty = "n")
  
  # Plot 2: Theoretical Variances
  matplot(
    T_values, t(log10(variances)), type = "b", lty = 1:3, pch = 16:18, col = c("gray50", "blue", "black"),
    xlab = "T", ylab = expression(paste("Theoretical Variances (average, ", log[10], ")")),
    main = paste("Theoretical Variances | p =", p), lwd = 2
  )
  legend(100, 2, legend = paste("Scale =", scale_values), col = c("gray50", "blue", "black"),
         lty = 1:3, pch = 16:18, lwd = 2, bty = "n")
}

dev.off()
