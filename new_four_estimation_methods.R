# Load necessary libraries
library(quantreg)  # For LAD regression
library(stats)      # For optimization functions
library(dplyr)
library(tidyr)

set.seed(123)
# Set true parameters
beta_true <- c(1, 2)  # beta_1 = 1, beta_2 = 2

# Function to generate data with Laplace white noise
generate_data <- function(T, beta_true, scale = 1) {
  rlaplace <- function(n, scale = 1) {
    rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale)
  }
  t <- 1:T
  e <- rlaplace(T, scale = scale)  # Laplace noise
  X <- cbind(1, t)
  y <- X %*% beta_true + e
  return(y)
}

# 1. LAD Estimator for beta_2
estimate_lad <- function(y, T) {
  t <- 1:T
  X <- cbind(1, t)
  fit <- rq(y ~ X[, -1], tau = 0.5, method = "fn")
  return(coef(fit)[2])  # Return beta_2 estimate
}

# 2. Median of Lagged Differences for beta_2
estimate_mle_lagged <- function(y, T) {
  lagged_diffs <- y[-1] - y[-T]  # y_t - y_{t-1} for t = 2,...,T
  return(median(lagged_diffs))
}

# 3. MLE Approximation for beta_2 using sampling approximation
estimate_mle_approx <- function(y, T, N = 1000) {
  v_samples <- rexp(N, rate = 1) - rexp(N, rate = 1)
  y_diff <- diff(y)
  
  approximate_log_likelihood <- function(beta2) {
    log_likelihoods <- sapply(v_samples, function(v) {
      sum_term <- abs(v + y_diff[1] - beta2)
      for (t in 2:length(y_diff)) {
        sum_term <- sum_term + abs(v + sum(y_diff[1:t] - beta2))
      }
      -sum_term
    })
    mean_log_likelihood <- (mean(log_likelihoods) - (T - 1) * log(2)) / N
    return(mean_log_likelihood)
  }
  
  nll_approx <- function(beta2) -approximate_log_likelihood(beta2)
  optim_result <- optimize(nll_approx, interval = c(1, 3), tol = 1e-8)
  
  return(optim_result$minimum)
}

# 4. MLE Integral estimation for beta_2
estimate_mle_integral <- function(y, T) {
  u <- diff(y)
  
  scale_factor <- 100
  
  inner_integral <- function(u1, u_diffs) {
    exp_term <- abs(u1) / scale_factor
    cum_sum <- u1
    
    for (t in 2:T) {
      cum_sum <- cum_sum + u_diffs[t - 1]
      exp_term <- exp_term + abs(cum_sum) / scale_factor
    }
    
    return(exp(-exp_term))
  }
  
  integral_likelihood <- function(beta2) {
    u_diffs <- u - beta2
    
    lower_bound <- min(u_diffs) - 5
    upper_bound <- max(u_diffs) + 5
    
    integral_value <- tryCatch({
      integrate(inner_integral, lower = lower_bound, upper = upper_bound, u_diffs = u_diffs)$value
    }, error = function(e) NA)
    
    if (is.na(integral_value) || integral_value == 0) {
      return(-Inf)
    }
    
    return(-T * log(2) + log(integral_value) * scale_factor)
  }
  
  nll_integral <- function(beta2) {
    integral_result <- integral_likelihood(beta2)
    if (is.na(integral_result) || is.infinite(integral_result)) return(1e6)
    return(-integral_result)
  }
  
  optim_result <- tryCatch({
    optimize(nll_integral, interval = c(1.7, 2.3), tol = 1e-8)$minimum
  }, error = function(e) NA)
  
  return(if (is.na(optim_result)) NA else optim_result)
}

# Run the simulation for different sample sizes and return estimates, with time tracking
run_simulation <- function(sample_sizes, beta_true, N = 10) {
  results <- data.frame()
  
  for (T in sample_sizes) {
    cat("\nSample Size T =", T, "\n")
    beta2_lad <- numeric(N)
    beta2_mle_lagged <- numeric(N)
    beta2_mle_approx <- numeric(N)
    beta2_mle_integral <- numeric(N)
    
    times_lad <- numeric(N)
    times_mle_lagged <- numeric(N)
    times_mle_approx <- numeric(N)
    times_mle_integral <- numeric(N)
    
    for (i in 1:N) {
      cat("Iteration:", i, "\n")
      y <- generate_data(T, beta_true)
      
      time_lad <- system.time(beta2_lad[i] <- estimate_lad(y, T))["elapsed"]
      times_lad[i] <- time_lad
      
      time_mle_lagged <- system.time(beta2_mle_lagged[i] <- estimate_mle_lagged(y, T))["elapsed"]
      times_mle_lagged[i] <- time_mle_lagged
      
      time_mle_approx <- system.time(beta2_mle_approx[i] <- estimate_mle_approx(y, T))["elapsed"]
      times_mle_approx[i] <- time_mle_approx
      
      time_mle_integral <- system.time(beta2_mle_integral[i] <- estimate_mle_integral(y, T))["elapsed"]
      times_mle_integral[i] <- time_mle_integral
    }
    
    results <- rbind(results, data.frame(
      T = T,
      Method = rep(c("LAD", "Median Lagged Differences", "MLE Approximation", "MLE Integral"), each = N),
      Estimate = c(beta2_lad, beta2_mle_lagged, beta2_mle_approx, beta2_mle_integral),
      Time = c(times_lad, times_mle_lagged, times_mle_approx, times_mle_integral)
    ))
  }
  return(results)
}

# Set parameters for the simulation
sample_sizes <- c(10, 50, 100, 500, 1000)
N <- 10

simulation_data <- run_simulation(sample_sizes, beta_true, N)

summary_stats <- simulation_data %>%
  group_by(T, Method) %>%
  summarise(Mean_Abs_Error = abs(mean(Estimate) - beta_true[2]), Variance = var(Estimate), 
            Avg_Time = mean(Time))

print(summary_stats)

# Plotting the results using base R

png("four_estimators.png", width = 900, height = 600, res = 120)
par(mfrow = c(1, 2))  # Set layout for side-by-side plots

# Plot Mean Absolute Error
plot(summary_stats$T[summary_stats$Method == "LAD"], 
     summary_stats$Mean_Abs_Error[summary_stats$Method == "LAD"], 
     type = "b", pch = 16, lty = 1, col = "red", log = "x",
     ylim = range(summary_stats$Mean_Abs_Error), xlab = "Sample Size (T)", ylab = "MAE", 
     main = expression("MAE of " ~ beta[2] ~ " Estimates"))
lines(summary_stats$T[summary_stats$Method == "Median Lagged Differences"], 
      summary_stats$Mean_Abs_Error[summary_stats$Method == "Median Lagged Differences"], 
      type = "b", pch = 17, lty = 2, col = "red")
lines(summary_stats$T[summary_stats$Method == "MLE Approximation"], 
      summary_stats$Mean_Abs_Error[summary_stats$Method == "MLE Approximation"], 
      type = "b", pch = 18, lty = 3, col = "blue")
lines(summary_stats$T[summary_stats$Method == "MLE Integral"], 
      summary_stats$Mean_Abs_Error[summary_stats$Method == "MLE Integral"], 
      type = "b", pch = 8, lty = 4, col = "blue")
grid()
legend("topright", legend = c("LAD", "Median Lag. Diff.", "MLE Approx", "MLE Integral"), 
       pch = c(16, 17, 18, 8), lty = c(1, 2, 3, 4), col = c("red", "red", "blue", "blue"))

# Plot Variance
plot(summary_stats$T[summary_stats$Method == "LAD"], 
     summary_stats$Variance[summary_stats$Method == "LAD"], 
     type = "b", pch = 16, lty = 1, col = "red", log = "x",
     ylim = range(summary_stats$Variance), xlab = "Sample Size (T)", ylab = "Variance", 
     main = expression("Variance of " ~ beta[2] ~ " Estimates"))
lines(summary_stats$T[summary_stats$Method == "Median Lagged Differences"], 
      summary_stats$Variance[summary_stats$Method == "Median Lagged Differences"], 
      type = "b", pch = 17, lty = 2, col = "red")
lines(summary_stats$T[summary_stats$Method == "MLE Approximation"], 
      summary_stats$Variance[summary_stats$Method == "MLE Approximation"], 
      type = "b", pch = 18, lty = 3, col = "blue")
lines(summary_stats$T[summary_stats$Method == "MLE Integral"], 
      summary_stats$Variance[summary_stats$Method == "MLE Integral"], 
      type = "b", pch = 8, lty = 4, col = "blue")
grid()
legend("topright", legend = c("LAD", "Median Lag. Diff.", "MLE Approx", "MLE Integral"), 
       pch = c(16, 17, 18, 8), lty = c(1, 2, 3, 4), col = c("red", "red", "blue", "blue"))

dev.off()
