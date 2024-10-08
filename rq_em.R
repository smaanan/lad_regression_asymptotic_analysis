# Load necessary libraries
library(quantreg)    # rq for quantile regression
library(doParallel)  # for parallel processing
library(foreach)     # for parallel looping
library(tidyr)       # for data reshaping
library(ggplot2)     # for plotting
library(L1pack)
set.seed(123)  # Fix seed for reproducibility

# Function to generate Laplace-distributed noise
rlaplace <- function(n, scale) {
  return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
}

# Function to simulate LAD regression and compute Delta using "fn" method
simulate_lad_delta <- function(T, beta_true, sigma0) {
  # Simulate noise and observations
  e <- rlaplace(T, scale = sigma0)
  y <- beta_true[1] + (1:T) * beta_true[2] + e
  
  # Fit LAD regression using the "fn" method
  fit <- lad(y ~ I(1:T), method = "EM")
  # fit <- rq(y ~ I(1:T), method = "fn")  # LAD using "fn" method
  beta_hat <- coef(fit)
  
  # Compute Delta = sqrt(T) * (beta_hat - beta_true)
  delta <- sqrt(T) * (beta_hat - beta_true)
  
  return(delta)
}

# List of sample sizes
sample_sizes <- c(1000, 2000, 5000, 10000, 20000)

# True values of beta
beta_true <- c(1, 2)

# Number of simulations for each sample size
N <- 1000

# Storage for results
results <- list()

# Set up parallel backend
cl <- makeCluster(detectCores() - 1) # Leave one core free
registerDoParallel(cl)

# Loop over each sample size (T)
for (T in sample_sizes) {
  start_time <- Sys.time()  # Start timer
  
  # Perform simulations in parallel
  deltas_list <- foreach(sim = 1:N, .combine = 'rbind', .packages = c('quantreg', 'L1pack')) %dopar% {
    # Call simulate_lad_delta for each simulation
    simulate_lad_delta(T, beta_true, sigma0 = 1)
  }
  
  # Store results in a data frame
  results[[as.character(T)]] <- data.frame(
    sim = 1:N,
    beta_1_delta = deltas_list[, 1],
    beta_2_delta = deltas_list[, 2]
  )
  
  # Stop timer and print time taken for each T
  end_time <- Sys.time()
  time_taken <- end_time - start_time
  cat("Time taken for T =", T, "with N =", N, "iterations: ", time_taken, "\n")
}

# Stop the cluster
stopCluster(cl)

# Now you can access results for each sample size
# Example: View results for T = 1000
print(results[["1000"]])


# Initialize a list to store summary statistics
summary_results <- list()

# Loop through the results for each sample size
for (T in sample_sizes) {
  # Extract the deltas for the current sample size
  deltas <- results[[as.character(T)]]
  
  # Calculate mean and standard deviation for beta_1 and beta_2 deltas
  summary_stats <- data.frame(
    sample_size = T,
    mean_beta_1_delta = mean(deltas$beta_1_delta),
    sd_beta_1_delta = sd(deltas$beta_1_delta),
    mean_beta_2_delta = mean(deltas$beta_2_delta),
    sd_beta_2_delta = sd(deltas$beta_2_delta)
  )
  
  # Store the summary stats in the list
  summary_results[[as.character(T)]] <- summary_stats
}

# Combine all summary statistics into a single data frame
final_summary_em <- do.call(rbind, summary_results)

# Print the final summary
print(final_summary_em)

# Set up a 1x2 plotting area
par(mfrow = c(1, 2))  

# First plot for mean_beta_1_delta
plot(final_summary_fn$sample_size, abs(final_summary_fn$mean_beta_1_delta), type = "b", pch = 16,
     xlab = "Sample Size (T)", ylab = "Mean Delta", main = expression(Delta[1] ~ "vs Sample Size"),
     col = "blue")

# Add grid for clarity
grid()

# Second plot for mean_beta_2_delta
plot(final_summary_fn$sample_size, abs(final_summary_fn$mean_beta_2_delta), type = "b", pch = 16,
     xlab = "Sample Size (T)", ylab = "Mean Delta", main = expression(Delta[2] ~ "vs Sample Size"),
     col = "red")

# Add grid for clarity
grid()

# Reset the plotting layout to default (1x1)
par(mfrow = c(1, 1))
