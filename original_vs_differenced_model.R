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

# 1. LAD Estimator for beta_2 in the original model
estimate_lad <- function(y, T) {
  t <- 1:T
  X <- cbind(1, t)
  fit <- rq(y ~ X[, -1], tau = 0.5, method = "fn")
  return(coef(fit)[2])  # Return beta_2 estimate
}

# 2. LAD Estimator for beta_2 in the differenced model
estimate_lad_differenced <- function(y, T) {
  y_diff <- diff(y)  # Difference y_t - y_{t-1}
  t_diff <- 2:T  # Adjusted time variable for differenced series
  fit_diff <- rq(y_diff ~ t_diff - 1, tau = 0.5, method = "fn")  # No intercept term
  return(coef(fit_diff)[1])  # Return beta_2 estimate from differenced model
}

# Run the simulation for different sample sizes and compare estimators
run_simulation_comparison <- function(sample_sizes, beta_true, N = 10) {
  results <- data.frame()
  
  for (T in sample_sizes) {
    cat("\nSample Size T =", T, "\n")
    beta2_lad <- numeric(N)
    beta2_lad_differenced <- numeric(N)
    
    times_lad <- numeric(N)
    times_lad_differenced <- numeric(N)
    
    for (i in 1:N) {
      cat("Iteration:", i, "\n")
      y <- generate_data(T, beta_true)
      
      # LAD Estimator for original model
      time_lad <- system.time(beta2_lad[i] <- estimate_lad(y, T))["elapsed"]
      times_lad[i] <- time_lad
      
      # LAD Estimator for differenced model
      time_lad_differenced <- system.time(beta2_lad_differenced[i] <- estimate_lad_differenced(y, T))["elapsed"]
      times_lad_differenced[i] <- time_lad_differenced
    }
    
    # Store results for both estimators
    results <- rbind(results, data.frame(
      T = T,
      Method = rep(c("LAD Original", "LAD Differenced"), each = N),
      Estimate = c(beta2_lad, beta2_lad_differenced),
      Time = c(times_lad, times_lad_differenced)
    ))
  }
  return(results)
}

# Set parameters for the simulation
sample_sizes <- c(10, 50, 100, 500, 1000)
N <- 10

# Run simulation and summarize results
simulation_data <- run_simulation_comparison(sample_sizes, beta_true, N)

summary_stats <- simulation_data %>%
  group_by(T, Method) %>%
  summarise(
    Mean_Abs_Error = abs(mean(Estimate) - beta_true[2]),
    Variance = var(Estimate),
    Avg_Time = mean(Time)
  )

print(summary_stats)

png("original_vs_differenced.png", width = 900, height = 600, res = 120)
# Set up a 2x2 plot layout
par(mfrow = c(2, 2), mar = c(4, 4, 2, 1), oma = c(0, 0, 2, 0))

# Extract sample sizes for the x-axis
T_vals <- unique(summary_stats$T)

# Plot Mean Absolute Error for LAD Original
plot(
  T_vals, 
  summary_stats$Mean_Abs_Error[summary_stats$Method == "LAD Original"], 
  type = "b", col = "blue", pch = 16, lty = 1,
  log = "x", xlab = "Sample Size (T)", ylab = "MAE", 
  main = "MAE for LAD Original"
)
grid()

# Plot Variance for LAD Original
plot(
  T_vals, 
  summary_stats$Variance[summary_stats$Method == "LAD Original"], 
  type = "b", col = "blue", pch = 16, lty = 1,
  log = "x", xlab = "Sample Size (T)", ylab = "Variance", 
  main = "Variance for LAD Original"
)
grid()

# Plot Mean Absolute Error for LAD Differenced
plot(
  T_vals, 
  summary_stats$Mean_Abs_Error[summary_stats$Method == "LAD Differenced"], 
  type = "b", col = "blue", pch = 16, lty = 1,
  log = "x", xlab = "Sample Size (T)", ylab = "MAE", 
  main = "MAE for LAD Differenced"
)
grid()

# Plot Variance for LAD Differenced
plot(
  T_vals, 
  summary_stats$Variance[summary_stats$Method == "LAD Differenced"], 
  type = "b", col = "blue", pch = 16, lty = 1,
  log = "x", xlab = "Sample Size (T)", ylab = "Variance", 
  main = "Variance for LAD Differenced"
)
grid()
dev.off()
