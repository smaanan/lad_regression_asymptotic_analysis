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

# 3. MLE Approximation for beta_2 using Azzouz's suggested likelihood approximation
estimate_mle_approx <- function(y, T, N = 1000) {
  # Generate sample from Laplace for v_samples to approximate integration over e_1
  v_samples <- rexp(N, rate = 1) - rexp(N, rate = 1)
  
  # Compute differences y_t - y_{t-1}
  y_diff <- diff(y)
  
  # Define the approximate log-likelihood function with LLN normalization
  approximate_log_likelihood <- function(beta2) {
    log_likelihoods <- sapply(v_samples, function(v) {
      sum_term <- abs(v + y_diff[1] - beta2)
      for (t in 2:length(y_diff)) {
        sum_term <- sum_term + abs(v + sum(y_diff[1:t] - beta2))
      }
      -sum_term  # Returning negative sum for log-likelihood
    })
    mean_log_likelihood <- (mean(log_likelihoods) - (T - 1) * log(2)) / N  # Apply 1/N normalization
    return(mean_log_likelihood)
  }
  
  # Define the negative log-likelihood for optimization
  nll_approx <- function(beta2) -approximate_log_likelihood(beta2)
  
  # Run optimization using `optimize`
  optim_result <- optimize(nll_approx, interval = c(1, 3), tol = 1e-8)  # Adjust interval as needed
  
  # Return the optimized beta_2 estimate
  return(optim_result$minimum)
}

# Run the simulation for different sample sizes and return estimates, with time tracking
run_simulation <- function(sample_sizes, beta_true, N = 1000) {
  results <- data.frame()
  
  for (T in sample_sizes) {
    cat("\nSample Size T =", T, "\n")  # Display the sample size
    beta2_lad <- numeric(N)
    beta2_mle_lagged <- numeric(N)
    beta2_mle_approx <- numeric(N)
    
    times_lad <- numeric(N)
    times_mle_lagged <- numeric(N)
    times_mle_approx <- numeric(N)
    
    for (i in 1:N) {
      cat("Iteration:", i, "\n")  # Display current iteration number
      y <- generate_data(T, beta_true)
      
      # Time and compute LAD estimate
      time_lad <- system.time(beta2_lad[i] <- estimate_lad(y, T))["elapsed"]
      times_lad[i] <- time_lad
      
      # Time and compute Median Lagged Differences estimate
      time_mle_lagged <- system.time(beta2_mle_lagged[i] <- estimate_mle_lagged(y, T))["elapsed"]
      times_mle_lagged[i] <- time_mle_lagged
      
      # Time and compute MLE Approximation estimate
      time_mle_approx <- system.time(beta2_mle_approx[i] <- estimate_mle_approx(y, T))["elapsed"]
      times_mle_approx[i] <- time_mle_approx
    }
    
    # Combine results with running times for each method
    results <- rbind(results, data.frame(
      T = T,
      Method = rep(c("LAD", "Median Lagged Differences", "MLE Approximation"), each = N),
      Estimate = c(beta2_lad, beta2_mle_lagged, beta2_mle_approx),
      Time = c(times_lad, times_mle_lagged, times_mle_approx)
    ))
  }
  return(results)
}

# Set parameters for the simulation
sample_sizes <- c(10, 50, 100, 500, 1000)
N <- 10  # Number of iterations for each sample size

# Run simulation and collect results
simulation_data <- run_simulation(sample_sizes, beta_true, N)

# Calculate summary statistics for estimates and time
summary_stats <- simulation_data %>%
  group_by(T, Method) %>%
  summarise(Mean_Abs_Error = abs(mean(Estimate) - beta_true[2]), Variance = var(Estimate), 
            Avg_Time = mean(Time))

# Display summary statistics
print(summary_stats)

# Plotting the results using base R

png("three_estimators.png", width = 900, height = 600, res = 120)
par(mfrow = c(1, 2))  # Set layout for side-by-side plots

# Plot Mean Absolute Error
plot(summary_stats$T[summary_stats$Method == "LAD"], 
     summary_stats$Mean_Abs_Error[summary_stats$Method == "LAD"], 
     type = "b", pch = 16, lty = 1, ylim = range(summary_stats$Mean_Abs_Error),
     log = "x", xlab = "Sample Size (T)", ylab = "MAE", 
     main = expression("MAE of " ~ beta[2] ~ " Estimates"), col = "black")
lines(summary_stats$T[summary_stats$Method == "Median Lagged Differences"], 
      summary_stats$Mean_Abs_Error[summary_stats$Method == "Median Lagged Differences"], 
      type = "b", pch = 17, lty = 2, col = "black")
lines(summary_stats$T[summary_stats$Method == "MLE Approximation"], 
      summary_stats$Mean_Abs_Error[summary_stats$Method == "MLE Approximation"], 
      type = "b", pch = 18, lty = 3, col = "black")
grid()
legend("topright", legend = c("LAD", "Median Lagged Diff.", "MLE Approx"), 
       pch = c(16, 17, 18), lty = c(1, 2, 3), col = "black")

# Plot Variance
plot(summary_stats$T[summary_stats$Method == "LAD"], 
     summary_stats$Variance[summary_stats$Method == "LAD"], 
     type = "b", pch = 16, lty = 1, ylim = range(summary_stats$Variance),
     log = "x", xlab = "Sample Size (T)", ylab = "Variance", 
     main = expression("Variance of " ~ beta[2] ~ " Estimates"), col = "black")
lines(summary_stats$T[summary_stats$Method == "Median Lagged Differences"], 
      summary_stats$Variance[summary_stats$Method == "Median Lagged Differences"], 
      type = "b", pch = 17, lty = 2, col = "black")
lines(summary_stats$T[summary_stats$Method == "MLE Approximation"], 
      summary_stats$Variance[summary_stats$Method == "MLE Approximation"], 
      type = "b", pch = 18, lty = 3, col = "black")
grid()
legend("topright", legend = c("LAD", "Median Lagged Diff.", "MLE Approx"), 
       pch = c(16, 17, 18), lty = c(1, 2, 3), col = "black")

dev.off()
