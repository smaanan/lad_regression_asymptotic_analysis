# Load necessary libraries
library(quantreg)  # For LAD regression
library(stats)      # For optimization functions
library(dplyr)
library(tidyr)
library(doParallel) # For parallel computing
library(foreach)    # For running loops in parallel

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

# Define estimation functions

# 1. LAD Estimator for beta_2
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

# 4. MLE Approximation for beta_2 using Azzouz's suggested likelihood approximation with `optimize`
estimate_mle_approx <- function(y, T, N = 1000) {
  # Generate sample from Laplace for v_samples to approximate integration over e_1
  v_samples <- rexp(N, rate = 1) - rexp(N, rate = 1)
  
  # Compute differences y_t - y_{t-1}
  y_diff <- diff(y)
  
  # Define the approximate log-likelihood function
  approximate_log_likelihood <- function(beta2) {
    log_likelihoods <- sapply(v_samples, function(v) {
      sum_term <- abs(v + y_diff[1] - beta2)
      for (t in 2:length(y_diff)) {
        sum_term <- sum_term + abs(v + sum(y_diff[1:t] - beta2))
      }
      -sum_term  # Returning negative sum for log-likelihood
    })
    mean_log_likelihood <- mean(log_likelihoods) - (T - 1) * log(2)  # Scale by 2^-(T - 1) in log form
    return(mean_log_likelihood)
  }
  
  # Define the negative log-likelihood for optimization
  nll_approx <- function(beta2) -approximate_log_likelihood(beta2)
  
  # Run optimization using `optimize`
  optim_result <- optimize(nll_approx, interval = c(1, 3), tol = 1e-8)  # Adjust interval as needed
  
  # Return the optimized beta_2 estimate
  return(optim_result$minimum)
}

# Set up parallel backend with the number of cores available
cl <- makeCluster(detectCores() - 1) # Leave one core free
registerDoParallel(cl)

# Run the simulation for different sample sizes and return estimates, with time tracking
# run_simulation <- function(sample_sizes, beta_true, N = 1000) {
#   results <- data.frame()
#   time_results <- data.frame() # For storing timing information
#   
#   for (T in sample_sizes) {
#     # Using foreach to parallelize estimation
#     sim_results <- foreach(sim = 1:N, .combine = 'rbind') %dopar% {
#       y <- generate_data(T, beta_true)
#       
#       # Measure computation time for each method
#       time_lad <- system.time(beta2_lad <- estimate_lad(y, T))["elapsed"]
#       time_mle_diff <- system.time(beta2_mle_diff <- estimate_mle_differences(y, T))["elapsed"]
#       time_mle_lagged <- system.time(beta2_mle_lagged <- estimate_mle_lagged(y, T))["elapsed"]
#       time_mle_approx <- system.time(beta2_mle_approx <- estimate_mle_approx(y, T))["elapsed"]
#       
#       # Return estimates and time for each iteration
#       data.frame(
#         T = T,
#         LAD = beta2_lad,
#         MLE_Differences = beta2_mle_diff,
#         Median_Lagged_Differences = beta2_mle_lagged,
#         MLE_Approximation = beta2_mle_approx,
#         Time_LAD = time_lad,
#         Time_MLE_Differences = time_mle_diff,
#         Time_MLE_Lagged = time_mle_lagged,
#         Time_MLE_Approximation = time_mle_approx
#       )
#     }
#     
#     # Append the results
#     results <- rbind(results, sim_results)
#     
#     # Average timing results for each sample size T
#     time_means <- colMeans(sim_results[ , c("Time_LAD", "Time_MLE_Differences", "Time_MLE_Lagged", "Time_MLE_Approximation")])
#     time_results <- rbind(time_results, data.frame(T = T, time_means))
#   }
#   
#   stopCluster(cl) # Stop parallel backend
#   
#   list(results = results, time_results = time_results)
# }


# Export required functions and objects to each worker in the cluster
clusterExport(cl, c("generate_data", "estimate_lad", "estimate_mle_differences", 
                    "estimate_mle_lagged", "estimate_mle_approx", "beta_true"))


# Run the simulation for different sample sizes and return estimates, with time tracking
run_simulation <- function(sample_sizes, beta_true, N = 1000) {
  results <- data.frame()
  time_results <- data.frame() # For storing timing information
  
  for (T in sample_sizes) {
    # Using foreach to parallelize estimation, with required packages specified
    sim_results <- foreach(sim = 1:N, .combine = 'rbind', .packages = c("quantreg")) %dopar% {
      y <- generate_data(T, beta_true)
      
      # Measure computation time for each method
      time_lad <- system.time(beta2_lad <- estimate_lad(y, T))["elapsed"]
      time_mle_diff <- system.time(beta2_mle_diff <- estimate_mle_differences(y, T))["elapsed"]
      time_mle_lagged <- system.time(beta2_mle_lagged <- estimate_mle_lagged(y, T))["elapsed"]
      time_mle_approx <- system.time(beta2_mle_approx <- estimate_mle_approx(y, T))["elapsed"]
      
      # Return estimates and time for each iteration
      data.frame(
        T = T,
        LAD = beta2_lad,
        MLE_Differences = beta2_mle_diff,
        Median_Lagged_Differences = beta2_mle_lagged,
        MLE_Approximation = beta2_mle_approx,
        Time_LAD = time_lad,
        Time_MLE_Differences = time_mle_diff,
        Time_MLE_Lagged = time_mle_lagged,
        Time_MLE_Approximation = time_mle_approx
      )
    }
    
    # Append the results
    results <- rbind(results, sim_results)
    
    # Average timing results for each sample size T
    time_means <- colMeans(sim_results[ , c("Time_LAD", "Time_MLE_Differences", "Time_MLE_Lagged", "Time_MLE_Approximation")])
    time_results <- rbind(time_results, data.frame(T = T, time_means))
  }
  
  stopCluster(cl) # Stop parallel backend
  
  list(results = results, time_results = time_results)
}

# Set parameters for the simulation
sample_sizes <- c(10, 50, 100, 500, 1000)
N <- 10  # Set to 1000 or higher for full simulations

# Run the simulation and collect results
sim_data <- run_simulation(sample_sizes, beta_true, N)

# Calculate summary statistics for estimates
summary_stats <- sim_data$results %>%
  gather(key = "Method", value = "Estimate", -T, -starts_with("Time")) %>%
  group_by(T, Method) %>%
  summarise(Mean_Abs_Error = abs(mean(Estimate) - beta_true[2]), Variance = var(Estimate))

# Calculate average computation time for each method
time_summary <- sim_data$time_results %>%
  gather(key = "Method", value = "Average_Time", -T)

# Display or save summary statistics
print(summary_stats)
print(time_summary)

# Save plots (optional) based on the summary statistics

# MAE Plot
png("four_estimators_parallel.png", width = 900, height = 600, res = 120)
par(mfrow = c(1, 2))  # Set layout for side-by-side plots
plot(summary_stats$T[summary_stats$Method == "LAD"], 
     summary_stats$Mean_Abs_Error[summary_stats$Method == "LAD"], 
     type = "b", pch = 16, lty = 1, ylim = range(summary_stats$Mean_Abs_Error),
     log = "x", xlab = "Sample Size (T)", ylab = "MAE", 
     main = expression("MAE of " ~ beta[2] ~ " Estimates"), col = "black")
lines(summary_stats$T[summary_stats$Method == "MLE_Differences"], 
      summary_stats$Mean_Abs_Error[summary_stats$Method == "MLE_Differences"], 
      type = "b", pch = 17, lty = 2, col = "black")
lines(summary_stats$T[summary_stats$Method == "Median_Lagged_Differences"], 
      summary_stats$Mean_Abs_Error[summary_stats$Method == "Median_Lagged_Differences"], 
      type = "b", pch = 8, lty = 3, col = "black")
lines(summary_stats$T[summary_stats$Method == "MLE_Approximation"], 
      summary_stats$Mean_Abs_Error[summary_stats$Method == "MLE_Approximation"], 
      type = "b", pch = 18, lty = 4, col = "black")
grid()
legend("topright", legend = c("LAD", "MLE Diff.", "Median Lagged Diff.", "MLE Approx"), 
       pch = c(16, 17, 8, 18), lty = c(1, 2, 3, 4), col = "black")

# Variance Plot
plot(summary_stats$T[summary_stats$Method == "LAD"], 
     summary_stats$Variance[summary_stats$Method == "LAD"], 
     type = "b", pch = 16, lty = 1, ylim = range(summary_stats$Variance),
     log = "x", xlab = "Sample Size (T)", ylab = "Variance", 
     main = expression("Variance of " ~ beta[2] ~ " Estimates"), col = "black")
lines(summary_stats$T[summary_stats$Method == "MLE_Differences"], 
      summary_stats$Variance[summary_stats$Method == "MLE_Differences"], 
      type = "b", pch = 17, lty = 2, col = "black")
lines(summary_stats$T[summary_stats$Method == "Median_Lagged_Differences"], 
      summary_stats$Variance[summary_stats$Method == "Median_Lagged_Differences"], 
      type = "b", pch = 8, lty = 3, col = "black")
lines(summary_stats$T[summary_stats$Method == "MLE_Approximation"], 
      summary_stats$Variance[summary_stats$Method == "MLE_Approximation"], 
      type = "b", pch = 18, lty = 4, col = "black")
grid()
legend("topright", legend = c("LAD", "MLE Diff.", "Median Lagged Diff.", "MLE Approx"), 
       pch = c(16, 17, 8, 18), lty = c(1, 2, 3, 4), col = "black")
dev.off()



#==============================================================================#
# FILTER OUT MLE DIFFERENCES









# Filter out "MLE_Differences" from summary statistics
summary_stats_filtered <- summary_stats %>% filter(Method != "MLE_Differences")
time_summary_filtered <- time_summary %>% filter(Method != "MLE_Differences")

# MAE Plot without "MLE_Differences"
png("four_estimators_parallel_2.png", width = 900, height = 600, res = 120)
par(mfrow = c(1, 2))  # Set layout for side-by-side plots

plot(summary_stats_filtered$T[summary_stats_filtered$Method == "LAD"], 
     summary_stats_filtered$Mean_Abs_Error[summary_stats_filtered$Method == "LAD"], 
     type = "b", pch = 16, lty = 1, ylim = range(summary_stats_filtered$Mean_Abs_Error),
     log = "x", xlab = "Sample Size (T)", ylab = "MAE", 
     main = expression("MAE of " ~ beta[2] ~ " Estimates"), col = "black")
lines(summary_stats_filtered$T[summary_stats_filtered$Method == "Median_Lagged_Differences"], 
      summary_stats_filtered$Mean_Abs_Error[summary_stats_filtered$Method == "Median_Lagged_Differences"], 
      type = "b", pch = 8, lty = 3, col = "black")
lines(summary_stats_filtered$T[summary_stats_filtered$Method == "MLE_Approximation"], 
      summary_stats_filtered$Mean_Abs_Error[summary_stats_filtered$Method == "MLE_Approximation"], 
      type = "b", pch = 18, lty = 4, col = "black")
grid()
legend("topright", legend = c("LAD", "Median Lagged Diff.", "MLE Approx"), 
       pch = c(16, 8, 18), lty = c(1, 3, 4), col = "black")

# Variance Plot without "MLE_Differences"
plot(summary_stats_filtered$T[summary_stats_filtered$Method == "LAD"], 
     summary_stats_filtered$Variance[summary_stats_filtered$Method == "LAD"], 
     type = "b", pch = 16, lty = 1, ylim = range(summary_stats_filtered$Variance),
     log = "x", xlab = "Sample Size (T)", ylab = "Variance", 
     main = expression("Variance of " ~ beta[2] ~ " Estimates"), col = "black")
lines(summary_stats_filtered$T[summary_stats_filtered$Method == "Median_Lagged_Differences"], 
      summary_stats_filtered$Variance[summary_stats_filtered$Method == "Median_Lagged_Differences"], 
      type = "b", pch = 8, lty = 3, col = "black")
lines(summary_stats_filtered$T[summary_stats_filtered$Method == "MLE_Approximation"], 
      summary_stats_filtered$Variance[summary_stats_filtered$Method == "MLE_Approximation"], 
      type = "b", pch = 18, lty = 4, col = "black")
grid()
legend("topright", legend = c("LAD", "Median Lagged Diff.", "MLE Approx"), 
       pch = c(16, 8, 18), lty = c(1, 3, 4), col = "black")
dev.off()





# Time plot without "MLE_Differences"
png("time_summary_plot.png", width = 900, height = 600, res = 120)
plot(time_summary_filtered$T[time_summary_filtered$Method == "LAD"], 
     time_summary_filtered$Average_Time[time_summary_filtered$Method == "LAD"], 
     type = "b", pch = 16, lty = 1, ylim = range(time_summary_filtered$Average_Time),
     log = "x", xlab = "Sample Size (T)", ylab = "Average Time (s)", 
     main = "Computation Time for Estimators", col = "black")
lines(time_summary_filtered$T[time_summary_filtered$Method == "Median_Lagged_Differences"], 
      time_summary_filtered$Average_Time[time_summary_filtered$Method == "Median_Lagged_Differences"], 
      type = "b", pch = 8, lty = 3, col = "black")
lines(time_summary_filtered$T[time_summary_filtered$Method == "MLE_Approximation"], 
      time_summary_filtered$Average_Time[time_summary_filtered$Method == "MLE_Approximation"], 
      type = "b", pch = 18, lty = 4, col = "black")
grid()
legend("topright", legend = c("LAD", "Median Lagged Diff.", "MLE Approx"), 
       pch = c(16, 8, 18), lty = c(1, 3, 4), col = "black")
dev.off()


time_summary
summary_stats
