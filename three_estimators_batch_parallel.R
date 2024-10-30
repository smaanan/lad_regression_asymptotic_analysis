# Load necessary libraries
library(quantreg)   # For LAD regression
library(stats)       # For optimization functions
library(dplyr)
library(tidyr)
library(doParallel)  # For parallel computing
library(foreach)     # For parallel loops
library(parallel)    # For makeCluster

set.seed(123)
# Set true parameters
beta_true <- c(1, 2)  # beta_1 = 1, beta_2 = 2

# Function to generate data with Laplace white noise
generate_data <- function(T, beta_true, scale = 1) {
  rlaplace <- function(n, scale = 1) {
    rexp(n, rate = 1 / scale) - rexp(n, rate = 1 / scale)
  }
  t <- 1:T
  e <- rlaplace(T, scale = scale)  # Laplace noise
  X <- cbind(1, t)
  y <- X %*% beta_true + e
  return(y)
}

# Define estimation functions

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

# Set up the parallel backend with the number of cores available
outer_cl <- makeCluster(detectCores() - 1)  # Leave one core free for system processes
registerDoParallel(outer_cl)

# Export necessary functions and objects to each worker in the outer cluster
clusterExport(outer_cl, c("generate_data", "estimate_lad", "estimate_mle_lagged", "estimate_mle_approx", "beta_true"))

# Run the simulation for different sample sizes and return estimates, with time tracking
run_simulation <- function(sample_sizes, beta_true, N = 1000, batch_size = 10) {
  results <- data.frame()
  
  # Outer parallel loop for each sample size `T`
  outer_results <- foreach(T = sample_sizes, .combine = 'rbind', .packages = c("quantreg", "dplyr", "parallel", "doParallel")) %dopar% {
    cat("\nProcessing Sample Size T =", T, "\n")
    
    # Set up an inner parallel backend for batched iterations within each sample size `T`
    inner_cl <- makeCluster(detectCores() - 1) # Allocate cores for inner loop
    registerDoParallel(inner_cl)
    
    # Export necessary functions and objects to each worker in the inner cluster
    clusterExport(inner_cl, c("generate_data", "estimate_lad", "estimate_mle_lagged", "estimate_mle_approx", "beta_true"))
    
    # Batched inner parallel loop for `N` iterations with batches
    sim_results <- foreach(batch = 1:(N / batch_size), .combine = 'rbind', .packages = c("quantreg", "dplyr", "parallel")) %dopar% {
      batch_results <- data.frame()
      
      for (sim in 1:batch_size) {
        y <- generate_data(T, beta_true)
        
        # Measure computation time for each method
        time_lad <- system.time(beta2_lad <- estimate_lad(y, T))["elapsed"]
        time_mle_lagged <- system.time(beta2_mle_lagged <- estimate_mle_lagged(y, T))["elapsed"]
        time_mle_approx <- system.time(beta2_mle_approx <- estimate_mle_approx(y, T))["elapsed"]
        
        # Collect each batch result
        batch_results <- rbind(batch_results, data.frame(
          T = T,
          LAD = beta2_lad,
          Median_Lagged_Differences = beta2_mle_lagged,
          MLE_Approximation = beta2_mle_approx,
          Time_LAD = time_lad,
          Time_Median_Lagged_Differences = time_mle_lagged,
          Time_MLE_Approximation = time_mle_approx
        ))
      }
      batch_results
    }
    
    stopCluster(inner_cl) # Stop inner cluster
    sim_results
  }
  
  stopCluster(outer_cl) # Stop outer cluster
  
  return(outer_results)
}

# Set parameters for the simulation
sample_sizes <- c(10, 50, 100, 500, 1000)
N <- 100  # Number of iterations for each sample size
batch_size <- 10  # Set batch size for inner parallelism

# Run simulation and collect results
simulation_data <- run_simulation(sample_sizes, beta_true, N, batch_size)

# Calculate summary statistics for estimates and time
summary_stats <- simulation_data %>%
  gather(key = "Method", value = "Estimate", -T, -starts_with("Time")) %>%
  group_by(T, Method) %>%
  summarise(Mean_Abs_Error = abs(mean(Estimate) - beta_true[2]), Variance = var(Estimate))

# Calculate average computation time for each method
time_summary <- simulation_data %>%
  gather(key = "Method", value = "Average_Time", starts_with("Time_")) %>%
  group_by(T, Method) %>%
  summarise(Average_Time = mean(Average_Time))

# Display or save summary statistics
print(summary_stats)
print(time_summary)
