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

# Estimate f(0) from residuals
estimate_f0 <- function(residuals) {
  density_est <- density(residuals, bw = "nrd0")  # Use kernel density estimation
  approx(density_est$x, density_est$y, xout = 0)$y  # Density at zero
}

# Simulation with fixed f(0)
simulate_predictions_fixed_f0 <- function(scale, T_values, K, p = 1) {
  results <- list()
  
  for (T in T_values) {
    n <- T + K
    time <- 1:n
    true_beta <- seq(1, p + 1)  # True coefficients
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
    
    # Density at zero for Laplace noise
    f0 <- 1 / (2 * scale)
    
    # Calculate explicit variances
    variances <- numeric(K)
    for (k in 1:K) {
      T_plus_k <- T + k
      if (p == 1) {
        variances[k] <- compute_variance_p1(f0, T_plus_k)
      } else if (p == 2) {
        variances[k] <- compute_variance_p2(f0, T_plus_k)
      }
    }
    
    # Forecast
    predictions <- as.vector(predictors_forecast %*% beta_hat)
    forecast_errors <- abs(series_forecast - predictions)
    
    # Store results
    results[[as.character(T)]] <- list(
      T = T,
      predictions = predictions,
      forecast_errors = forecast_errors,
      theoretical_variances = variances
    )
  }
  
  return(results)
}

# Simulation with empirical f(0)
simulate_predictions_with_empirical_f0 <- function(scale, T_values, K, p = 1) {
  results <- list()
  
  for (T in T_values) {
    n <- T + K
    time <- 1:n
    true_beta <- seq(1, p + 1)  # True coefficients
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
    residuals <- resid(fit)
    
    # Estimate empirical f(0)
    f0_hat <- estimate_f0(residuals)
    
    # Calculate explicit variances
    variances <- numeric(K)
    for (k in 1:K) {
      T_plus_k <- T + k
      if (p == 1) {
        variances[k] <- compute_variance_p1(f0_hat, T_plus_k)
      } else if (p == 2) {
        variances[k] <- compute_variance_p2(f0_hat, T_plus_k)
      }
    }
    
    # Forecast
    predictions <- as.vector(predictors_forecast %*% beta_hat)
    forecast_errors <- abs(series_forecast - predictions)
    
    # Store results
    results[[as.character(T)]] <- list(
      T = T,
      predictions = predictions,
      forecast_errors = forecast_errors,
      theoretical_variances = variances
    )
  }
  
  return(results)
}

# Parameters
scale_values <- c(5, 100, 1000)
T_values <- c(50, 100, 200)
K <- 5
p_values <- c(1, 2)  # Polynomial orders
N <- 1000

# Storage for results
results <- list()

# Run simulations for each polynomial order
for (p in p_values) {
  cat("Running simulations for p =", p, "\n")
  
  # Initialize storage for current p
  average_forecast_errors <- matrix(0, nrow = length(scale_values), ncol = length(T_values))
  average_theoretical_variances <- matrix(0, nrow = length(scale_values), ncol = length(T_values))
  new_average_forecast_errors <- matrix(0, nrow = length(scale_values), ncol = length(T_values))
  new_average_theoretical_variances <- matrix(0, nrow = length(scale_values), ncol = length(T_values))
  
  # Run simulations for each scale and training size
  for (i in seq_along(scale_values)) {
    scale <- scale_values[i]
    for (j in seq_along(T_values)) {
      T <- T_values[j]
      
      # Accumulators for averaging
      forecast_errors_fixed <- numeric(K * N)
      variances_fixed <- numeric(K * N)
      forecast_errors_empirical <- numeric(K * N)
      variances_empirical <- numeric(K * N)
      
      for (iter in 1:N) {
        # Fixed f(0)
        fixed_results <- simulate_predictions_fixed_f0(scale, c(T), K, p)[[1]]
        forecast_errors_fixed[((iter - 1) * K + 1):(iter * K)] <- fixed_results$forecast_errors
        variances_fixed[((iter - 1) * K + 1):(iter * K)] <- fixed_results$theoretical_variances
        
        # Empirical f(0)
        empirical_results <- simulate_predictions_with_empirical_f0(scale, c(T), K, p)[[1]]
        forecast_errors_empirical[((iter - 1) * K + 1):(iter * K)] <- empirical_results$forecast_errors
        variances_empirical[((iter - 1) * K + 1):(iter * K)] <- empirical_results$theoretical_variances
      }
      
      # Store averaged results
      average_forecast_errors[i, j] <- mean(forecast_errors_fixed)
      average_theoretical_variances[i, j] <- mean(variances_fixed)
      new_average_forecast_errors[i, j] <- mean(forecast_errors_empirical)
      new_average_theoretical_variances[i, j] <- mean(variances_empirical)
    }
  }
  
  # Store results for current p
  results[[as.character(p)]] <- list(
    average_forecast_errors = average_forecast_errors,
    average_theoretical_variances = average_theoretical_variances,
    new_average_forecast_errors = new_average_forecast_errors,
    new_average_theoretical_variances = new_average_theoretical_variances
  )
}

# Plot results
png("comparison_variances_p1_p2.png", width = 1200, height = 600, res = 120)
par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))  # 1x2 layout

for (p in p_values) {
  res <- results[[as.character(p)]]
  average_theoretical_variances <- res$average_theoretical_variances
  new_average_theoretical_variances <- res$new_average_theoretical_variances
  
  # Determine y-axis limits
  y_max <- max(c(log10(average_theoretical_variances), log10(new_average_theoretical_variances)))
  y_min <- min(c(log10(average_theoretical_variances), log10(new_average_theoretical_variances)))
  
  # Plot for current p
  matplot(
    T_values, t(log10(average_theoretical_variances)), type = "b", lty = 1:3, pch = 16:18, col = "black",
    xlab = "T", ylab = expression(paste("Theoretical Variances (average, ", log[10], ")")),
    main = paste("Comparison for p =", p), lwd = 2, ylim = c(y_min, y_max)
  )
  
  # Add empirical f(0) results
  matpoints(
    T_values, t(log10(new_average_theoretical_variances)), type = "b", lty = 1:3, pch = 16:18, col = "blue", lwd = 2
  )
  
  # Add legend (only in the first plot)
  if (p == p_values[1]) {
    legend(135, 4.0,
           legend = c("Fixed f(0)", "Empirical f(0)"),
           col = c("black", "blue"), lty = 1, pch = 16, lwd = 2, bty = "n")
    legend(135, 2.0, 
           legend = paste("Scale =", scale_values), lty = 1:3, pch = 16:18, col = "black", 
           title = "Scales", bty = "n")
  }
}
dev.off()
