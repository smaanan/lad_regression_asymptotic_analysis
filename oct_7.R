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

# Function to simulate LAD regression and compute Delta for different methods
simulate_lad_delta <- function(T, beta_true, sigma0) {
  # Simulate noise and observations
  e <- rlaplace(T, scale = sigma0)
  y <- beta_true[1] + (1:T) * beta_true[2] + e
  
  # Fit models using three different methods
  fit_rq_default <- rq(y ~ I(1:T))  # rq default method
  fit_rq_fn <- rq(y ~ I(1:T), method = "fn")  # rq with "fn" method
  fit_lad_em <- lad(y ~ I(1:T), method = "EM")  # lad with "EM" method
  
  # Extract coefficients
  beta_hat_rq_default <- coef(fit_rq_default)
  beta_hat_rq_fn <- coef(fit_rq_fn)
  beta_hat_lad_em <- coef(fit_lad_em)
  
  # Compute Delta = sqrt(T) * (beta_hat - beta_true)
  delta_rq_default <- sqrt(T) * (beta_hat_rq_default - beta_true)
  delta_rq_fn <- sqrt(T) * (beta_hat_rq_fn - beta_true)
  delta_lad_em <- sqrt(T) * (beta_hat_lad_em - beta_true)
  
  return(list(
    rq_default = delta_rq_default,
    rq_fn = delta_rq_fn,
    lad_em = delta_lad_em
  ))
}

# List of sample sizes
# sample_sizes <- c(1000, 2000, 5000, 10000, 20000)
sample_sizes <- c(1000, 5000, 10000, 20000, 50000)


# True values of beta
beta_true <- c(1, 2)

# Number of simulations for each sample size
N <- 100  # Reduced N for faster results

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
    sim_results <- simulate_lad_delta(T, beta_true, sigma0 = 1)
    
    # Combine all deltas into a single row
    c(sim_results$rq_default, sim_results$rq_fn, sim_results$lad_em)
  }
  
  # Store results in a data frame
  results[[as.character(T)]] <- data.frame(
    sim = 1:N,
    beta_1_delta_rq_default = deltas_list[, 1],
    beta_2_delta_rq_default = deltas_list[, 2],
    beta_1_delta_rq_fn = deltas_list[, 3],
    beta_2_delta_rq_fn = deltas_list[, 4],
    beta_1_delta_lad_em = deltas_list[, 5],
    beta_2_delta_lad_em = deltas_list[, 6]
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

# Initialize a list to store summary statistics for all methods
summary_results <- list()

# Loop through the results for each sample size
for (T in sample_sizes) {
  # Extract the deltas for the current sample size
  deltas <- results[[as.character(T)]]
  
  # Calculate mean and standard deviation for each method and beta
  summary_stats <- data.frame(
    sample_size = T,
    mean_beta_1_delta_rq_default = mean(deltas$beta_1_delta_rq_default),
    sd_beta_1_delta_rq_default = sd(deltas$beta_1_delta_rq_default),
    mean_beta_2_delta_rq_default = mean(deltas$beta_2_delta_rq_default),
    sd_beta_2_delta_rq_default = sd(deltas$beta_2_delta_rq_default),
    
    mean_beta_1_delta_rq_fn = mean(deltas$beta_1_delta_rq_fn),
    sd_beta_1_delta_rq_fn = sd(deltas$beta_1_delta_rq_fn),
    mean_beta_2_delta_rq_fn = mean(deltas$beta_2_delta_rq_fn),
    sd_beta_2_delta_rq_fn = sd(deltas$beta_2_delta_rq_fn),
    
    mean_beta_1_delta_lad_em = mean(deltas$beta_1_delta_lad_em),
    sd_beta_1_delta_lad_em = sd(deltas$beta_1_delta_lad_em),
    mean_beta_2_delta_lad_em = mean(deltas$beta_2_delta_lad_em),
    sd_beta_2_delta_lad_em = sd(deltas$beta_2_delta_lad_em)
  )
  
  # Store the summary stats in the list
  summary_results[[as.character(T)]] <- summary_stats
}

# Combine all summary statistics into a single data frame
final_summary <- do.call(rbind, summary_results)

# Print the final summary
print(final_summary)
png("plots2_1200_600.png", width = 1200, height = 600, res = 150)
# Set up a 1x2 plotting area
par(mfrow = c(1, 2))  

# Define line types and point characters for each method
line_types <- c(1, 2, 3)  # Solid, dashed, dotted lines
point_chars <- c(16, 17, 18)  # Different point types for methods

# Define ylim for additional space
ylim_1 <- range(c(abs(final_summary$mean_beta_1_delta_rq_default),
                  abs(final_summary$mean_beta_1_delta_rq_fn),
                  abs(final_summary$mean_beta_1_delta_lad_em))) * c(0.9, 1.1)

ylim_2 <- range(c(abs(final_summary$mean_beta_2_delta_rq_default),
                  abs(final_summary$mean_beta_2_delta_rq_fn),
                  abs(final_summary$mean_beta_2_delta_lad_em))) * c(0.9, 1.1)

# First plot for mean_beta_1_delta (all methods)
plot(final_summary$sample_size, abs(final_summary$mean_beta_1_delta_rq_default), type = "b", pch = point_chars[1], 
     lty = line_types[1], col = "black", xlab = "Sample Size (T)", ylab = "Mean Delta", 
     main = expression(Delta[1] ~ "vs Sample Size"), ylim = ylim_1)
lines(final_summary$sample_size, abs(final_summary$mean_beta_1_delta_rq_fn), type = "b", pch = point_chars[2], 
      lty = line_types[2], col = "black")
lines(final_summary$sample_size, abs(final_summary$mean_beta_1_delta_lad_em), type = "b", pch = point_chars[3], 
      lty = line_types[3], col = "black")

# Add grid
grid()

# Add legend for the first plot
legend("topright", legend = c("Barrodale and Roberts", "Portnoy and Koenker", "Schlossmacher"), 
        pch = point_chars, lty = line_types, col = "black", bty = "n", cex = 0.8)

# Second plot for mean_beta_2_delta (all methods)
plot(final_summary$sample_size, abs(final_summary$mean_beta_2_delta_rq_default), type = "b", pch = point_chars[1], 
     lty = line_types[1], col = "black", xlab = "Sample Size (T)", ylab = "Mean Delta", 
     main = expression(Delta[2] ~ "vs Sample Size"), ylim = ylim_2)
lines(final_summary$sample_size, abs(final_summary$mean_beta_2_delta_rq_fn), type = "b", pch = point_chars[2], 
      lty = line_types[2], col = "black")
lines(final_summary$sample_size, abs(final_summary$mean_beta_2_delta_lad_em), type = "b", pch = point_chars[3], 
      lty = line_types[3], col = "black")

# Add grid
grid()

# Add legend for the second plot
legend("topright", legend = c("Barrodale and Roberts", "Portnoy and Koenker", "Schlossmacher"), 
        pch = point_chars, lty = line_types, col = "black", bty = "n", cex = 0.8)

# Reset the plotting layout to default (1x1)
par(mfrow = c(1, 1))
dev.off()
