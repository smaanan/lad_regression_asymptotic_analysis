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
# estimate_mle_approx <- function(y, T, N = 1000) {
#   # Generate sample from Laplace for v_samples
#   v_samples <- rexp(N, rate = 1) - rexp(N, rate = 1)
#   
#   # Compute differences y_t - y_{t-1}
#   y_diff <- diff(y)
#   
#   # Define the approximate likelihood function
#   approximate_likelihood <- function(beta2) {
#     likelihoods <- sapply(v_samples, function(v) {
#       sum_term <- abs(v + y_diff[1] - beta2)
#       for (t in 2:length(y_diff)) {
#         sum_term <- sum_term + abs(v + sum(y_diff[1:t] - beta2))
#       }
#       exp(-sum_term)
#     })
#     mean(likelihoods) * 2^-(T - 1)
#   }
#   
#   # Minimize negative likelihood approximation
#   nll_approx <- function(beta2) -approximate_likelihood(beta2)
#   optim_result <- optim(par = 1, fn = nll_approx, method = "BFGS")$par
#   
#   return(optim_result)
# }

# Revised MLE Approximation for beta_2 using Azzouz's suggested likelihood approximation with `optimize`
# estimate_mle_approx <- function(y, T, N = 1000) {
#   # Generate sample from Laplace for v_samples to approximate integration over e_1
#   v_samples <- rexp(N, rate = 1) - rexp(N, rate = 1)
#   
#   # Compute differences y_t - y_{t-1}
#   y_diff <- diff(y)
#   
#   # Define the approximate log-likelihood function
#   approximate_log_likelihood <- function(beta2) {
#     log_likelihoods <- sapply(v_samples, function(v) {
#       sum_term <- abs(v + y_diff[1] - beta2)
#       for (t in 2:length(y_diff)) {
#         sum_term <- sum_term + abs(v + sum(y_diff[1:t] - beta2))
#       }
#       -sum_term  # Returning negative sum for log-likelihood
#     })
#     mean_log_likelihood <- mean(log_likelihoods) - (T - 1) * log(2)  # Scale by 2^-(T - 1) in log form
#     return(mean_log_likelihood)
#   }
#   
#   # Define the negative log-likelihood for optimization
#   nll_approx <- function(beta2) -approximate_log_likelihood(beta2)
#   
#   # Run optimization using `optimize`
#   optim_result <- optimize(nll_approx, interval = c(1, 3), tol = 1e-8)  # Adjust interval as needed
#   
#   # Return the optimized beta_2 estimate
#   return(optim_result$minimum)
# }

# Revised MLE Approximation for beta_2 with LLN normalization by 1/N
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

# Run the simulation for different sample sizes and return estimates
run_simulation <- function(sample_sizes, beta_true, N = 1000) {
  results <- data.frame()
  
  for (T in sample_sizes) {
    beta2_lad <- numeric(N)
    beta2_mle_diff <- numeric(N)
    beta2_mle_lagged <- numeric(N)
    beta2_mle_approx <- numeric(N)
    
    for (i in 1:N) {
      y <- generate_data(T, beta_true)
      
      # Compute estimates for each method
      beta2_lad[i] <- estimate_lad(y, T)
      beta2_mle_diff[i] <- estimate_mle_differences(y, T)
      beta2_mle_lagged[i] <- estimate_mle_lagged(y, T)
      beta2_mle_approx[i] <- estimate_mle_approx(y, T)
    }
    
    # Store means and variances for each estimator
    results <- rbind(results, data.frame(
      T = T,
      Method = rep(c("LAD", "MLE Differences", "Median Lagged Differences", "MLE Approximation"), each = N),
      Estimate = c(beta2_lad, beta2_mle_diff, beta2_mle_lagged, beta2_mle_approx)
    ))
  }
  return(results)
}

# Set parameters for the simulation
sample_sizes <- c(10, 50, 100, 500, 1000)
# N <- 1000  # Number of iterations for each sample size
N <- 10
# Run simulation and collect results
simulation_data <- run_simulation(sample_sizes, beta_true, N)

# Calculate summary statistics
summary_stats <- simulation_data %>%
  group_by(T, Method) %>%
  summarise(Mean_Abs_Error = abs(mean(Estimate) - beta_true[2]), Variance = var(Estimate))

# Plotting using base R
png("four_estimators_function_7.png", width = 900, height = 600, res = 120)
par(mfrow = c(1, 2))  # Set layout for side-by-side plots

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
dev.off()

