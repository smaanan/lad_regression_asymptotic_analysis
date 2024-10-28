# Load necessary libraries
library(quantreg)  # For LAD regression
library(stats)      # For optimization functions
library(dplyr)
library(tidyr)
library(parallel)   # For parallel processing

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

# 1. LAD Estimator for beta_1 and beta_2
estimate_lad <- function(y, T) {
  t <- 1:T
  X <- cbind(1, t)
  fit <- rq(y ~ X[, -1], tau = 0.5, method = "fn")
  return(coef(fit)[2])  # Return beta_2 estimate
}

# 2. MLE of Differences for beta_2
estimate_mle_differences <- function(y, T) {
  differences <- diff(y)  # y_t - y_{t-1}
  nll <- function(beta2) {
    -sum(dexp(abs(differences - beta2), rate = 1, log = TRUE))
  }
  mle_beta2 <- optim(par = 1, fn = nll, method = "BFGS")$par
  return(mle_beta2)
}

# 3. Median of Lagged Differences for beta_2
estimate_mle_lagged <- function(y, T) {
  lagged_diffs <- y[-1] - y[-T]  # y_t - y_{t-1} for t = 2,...,T
  return(median(lagged_diffs))
}

# 4. MLE Approximation for beta_2 using Azzouz's suggested likelihood approximation
estimate_mle_approx <- function(y, T, N = 1000) {
  # Generate sample from Laplace for v_samples
  v_samples <- rexp(N, rate = 1) - rexp(N, rate = 1)
  
  # Compute differences y_t - y_{t-1}
  y_diff <- diff(y)
  
  # Define the approximate likelihood function
  approximate_likelihood <- function(beta2) {
    likelihoods <- sapply(v_samples, function(v) {
      sum_term <- abs(v + y_diff[1] - beta2)
      for (t in 2:length(y_diff)) {
        sum_term <- sum_term + abs(v + sum(y_diff[1:t] - beta2))
      }
      exp(-sum_term)
    })
    mean(likelihoods) * 2^-(T - 1)
  }
  
  # Minimize negative likelihood approximation
  nll_approx <- function(beta2) -approximate_likelihood(beta2)
  optim_result <- optim(par = 1, fn = nll_approx, method = "BFGS")$par
  
  return(optim_result)
}

# Function to run a single simulation and collect computational time
run_single_simulation <- function(T, beta_true) {
  y <- generate_data(T, beta_true)
  
  # Measure time and estimate for each method
  lad_time <- system.time(beta2_lad <- estimate_lad(y, T))[3]
  mle_diff_time <- system.time(beta2_mle_diff <- estimate_mle_differences(y, T))[3]
  mle_lagged_time <- system.time(beta2_mle_lagged <- estimate_mle_lagged(y, T))[3]
  mle_approx_time <- system.time(beta2_mle_approx <- estimate_mle_approx(y, T))[3]
  
  # Return results as a list
  return(data.frame(
    T = T,
    Method = c("LAD", "MLE Differences", "Median Lagged Differences", "MLE Approximation"),
    Estimate = c(beta2_lad, beta2_mle_diff, beta2_mle_lagged, beta2_mle_approx),
    Time = c(lad_time, mle_diff_time, mle_lagged_time, mle_approx_time)
  ))
}

# Run the simulation for different sample sizes and return estimates and times
run_simulation <- function(sample_sizes, beta_true, N = 1000) {
  results <- do.call(rbind, lapply(sample_sizes, function(T) {
    # Parallelize the simulations for each T
    sim_results <- mclapply(1:N, function(i) run_single_simulation(T, beta_true), mc.cores = detectCores() - 1)
    do.call(rbind, sim_results)
  }))
  return(results)
}

# Set parameters for the simulation
sample_sizes <- c(10, 50, 100, 500, 1000)
N <- 10  # Number of iterations for each sample size for testing; increase as needed

# Run simulation and collect results
simulation_data <- run_simulation(sample_sizes, beta_true, N)

# Calculate summary statistics
summary_stats <- simulation_data %>%
  group_by(T, Method) %>%
  summarise(Mean_Abs_Error = abs(mean(Estimate) - beta_true[2]),
            Variance = var(Estimate),
            Avg_Time = mean(Time))

# Plotting using base R
png("four_estimators_with_time.png", width = 1200, height = 800, res = 120)
par(mfrow = c(1, 3))  # Set layout for side-by-side plots

# Plot Mean Absolute Error
plot(summary_stats$T[summary_stats$Method == "LAD"], 
     summary_stats$Mean_Abs_Error[summary_stats$Method == "LAD"], 
     type = "b", pch = 16, lty = 1, ylim = range(summary_stats$Mean_Abs_Error),
     log = "x", xlab = "Sample Size (T)", ylab = "MAE", 
     main = expression("MAE of " ~ beta[2] ~ " Estimates"), col = "black")
lines(summary_stats$T[summary_stats$Method == "MLE Differences"], 
      summary_stats$Mean_Abs_Error[summary_stats$Method == "MLE Differences"], 
      type = "b", pch = 17, lty = 2, col = "black")
lines(summary_stats$T[summary_stats$Method == "Median Lagged Differences"], 
      summary_stats$Mean_Abs_Error[summary_stats$Method == "Median Lagged Differences"], 
      type = "b", pch = 8, lty = 3, col = "black")
lines(summary_stats$T[summary_stats$Method == "MLE Approximation"], 
      summary_stats$Mean_Abs_Error[summary_stats$Method == "MLE Approximation"], 
      type = "b", pch = 18, lty = 4, col = "black")
grid()
legend("topright", legend = c("LAD", "MLE Diff.", "Median Lagged Diff.", "MLE Approx"), 
       pch = c(16, 17, 8, 18), lty = c(1, 2, 3, 4), col = "black")

# Plot Variance
plot(summary_stats$T[summary_stats$Method == "LAD"], 
     summary_stats$Variance[summary_stats$Method == "LAD"], 
     type = "b", pch = 16, lty = 1, ylim = range(summary_stats$Variance),
     log = "x", xlab = "Sample Size (T)", ylab = "Variance", 
     main = expression("Variance of " ~ beta[2] ~ " Estimates"), col = "black")
lines(summary_stats$T[summary_stats$Method == "MLE Differences"], 
      summary_stats$Variance[summary_stats$Method == "MLE Differences"], 
      type = "b", pch = 17, lty = 2, col = "black")
lines(summary_stats$T[summary_stats$Method == "Median Lagged Differences"], 
      summary_stats$Variance[summary_stats$Method == "Median Lagged Differences"], 
      type = "b", pch = 8, lty = 3, col = "black")
lines(summary_stats$T[summary_stats$Method == "MLE Approximation"], 
      summary_stats$Variance[summary_stats$Method == "MLE Approximation"], 
      type = "b", pch = 18, lty = 4, col = "black")
grid()
legend("topright", legend = c("LAD", "MLE Diff.", "Median Lagged Diff.", "MLE Approx"), 
       pch = c(16, 17, 8, 18), lty = c(1, 2, 3, 4), col = "black")

# Plot Computational Time
plot(summary_stats$T[summary_stats$Method == "LAD"], 
     summary_stats$Avg_Time[summary_stats$Method == "LAD"], 
     type = "b", pch = 16, lty = 1, ylim = range(summary_stats$Avg_Time),
     log = "x", xlab = "Sample Size (T)", ylab = "Avg. Time (s)", 
     main = "Computational Time of Estimates", col = "black")
lines(summary_stats$T[summary_stats$Method == "MLE Differences"], 
      summary_stats$Avg_Time[summary_stats$Method == "MLE Differences"], 
      type = "b", pch = 17, lty = 2, col = "black")
lines(summary_stats$T[summary_stats$Method == "Median Lagged Differences"], 
      summary_stats$Avg_Time[summary_stats$Method == "Median Lagged Differences"], 
      type = "b", pch = 8, lty = 3, col = "black")
lines(summary_stats$T[summary_stats$Method == "MLE Approximation"], 
      summary_stats$Avg_Time[summary_stats$Method == "MLE Approximation"], 
      type = "b", pch = 18, lty = 4, col = "black")
grid()
legend("topright", legend = c("LAD", "MLE Diff.", "Median Lagged Diff.", "MLE Approx"), 
       pch = c(16, 17, 8, 18), lty = c(1, 2, 3, 4), col = "black")
dev.off()
