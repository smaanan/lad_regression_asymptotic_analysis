# Load required library
library(quantreg)

# Define Laplace noise generator
generate_laplace_noise <- function(n, scale = 1) {
  rexp(n, rate = 1 / scale) - rexp(n, rate = 1 / scale)
}

# Generate data for Model 2: y_t = beta0 + beta1 * t + e_t
generate_data_model2 <- function(T, beta0, beta1, scale) {
  t <- 1:T
  e <- generate_laplace_noise(T, scale = scale) # Independent noise for each iteration
  y <- beta0 + beta1 * t + e
  return(data.frame(y = y, t = t))
}

# Fit LAD model
fit_lad_model2 <- function(data) {
  fit <- rq(y ~ t, data = data, tau = 0.5, method = "fn")
  return(coef(fit)) # Returns both beta_0 and beta_1 estimates
}

# Parameters
beta0 <- 2
beta1 <- 1
scale <- 1 # Laplace scale parameter
sigma0_squared <- scale^2 # Corrected calculation for sigma_0^2
T_values <- seq(1000, 50000, by = 1000) # Limited range of T values
N <- 1000 # Number of iterations for probability estimation

# Pre-allocate results
results <- data.frame(T = T_values, 
                      Empirical_Prob = numeric(length(T_values)), 
                      Theoretical_Prob = numeric(length(T_values)), 
                      Ratio = numeric(length(T_values)))

# Simulation
for (idx in seq_along(T_values)) {
  T <- T_values[idx]
  
  # Empirical probability estimation
  abs_diff_beta0 <- replicate(N, {
    # Generate data for the current T using independent noise
    data <- generate_data_model2(T, beta0, beta1, scale)
    
    # Estimate parameters
    estimates <- fit_lad_model2(data)
    
    # Compute absolute deviation for beta_0
    abs(estimates[1] - beta0)
  })
  
  empirical_prob_beta0 <- mean(abs_diff_beta0 >= T^(-1/4))
  
  # Theoretical probability for beta_0
  theoretical_prob_beta0 <- 2 * exp(-T^(1/2) / (2 * sigma0_squared)) / 
    (T^(1/4) * sqrt(2 * pi) / sqrt(sigma0_squared))
  
  # Compute the ratio
  ratio_beta0 <- empirical_prob_beta0 / theoretical_prob_beta0
  
  # Store the results in the data frame
  results$Empirical_Prob[idx] <- empirical_prob_beta0
  results$Theoretical_Prob[idx] <- theoretical_prob_beta0
  results$Ratio[idx] <- ratio_beta0
}

# Print results
print(results)

# Plot results
png("ratio_convergence_beta0.png", width = 800, height = 600, res = 120)
plot(results$T, results$Ratio, type = "b", 
     xlab = "Sample Size (T) (log scale)", ylab = "Ratio",
     main = "Convergence of Ratio for Beta_0",
     col = "blue", pch = 16)
abline(h = 0, col = "red", lty = 2)
grid()
dev.off()

cat("Simulation complete. Results saved and plot generated.\n")




# Load required libraries
library(quantreg)
library(doParallel)
library(foreach)

# Define Laplace noise generator
generate_laplace_noise <- function(n, scale = 1) {
  rexp(n, rate = 1 / scale) - rexp(n, rate = 1 / scale)
}

# Generate data for Model 2: y_t = beta0 + beta1 * t + e_t
generate_data_model2 <- function(T, beta0, beta1, scale) {
  t <- 1:T
  e <- generate_laplace_noise(T, scale = scale) # Independent noise for each iteration
  y <- beta0 + beta1 * t + e
  return(data.frame(y = y, t = t))
}

# Fit LAD model
fit_lad_model2 <- function(data) {
  fit <- rq(y ~ t, data = data, tau = 0.5, method = "fn")
  return(coef(fit)) # Returns both beta_0 and beta_1 estimates
}

# Parameters
beta0 <- 2
beta1 <- 1
scale <- 1 # Laplace scale parameter
sigma0_squared <- scale^2 # Corrected calculation for sigma_0^2
T_values <- seq(1000, 50000, by = 1000) # Limited range of T values
N <- 1000 # Number of iterations for probability estimation

# Set up parallel backend
cl <- makeCluster(detectCores() - 1) # Leave one core free
registerDoParallel(cl)

# Pre-allocate results
results <- data.frame(T = T_values, 
                      Empirical_Prob = numeric(length(T_values)), 
                      Theoretical_Prob = numeric(length(T_values)), 
                      Ratio = numeric(length(T_values)))

# Simulation
for (idx in seq_along(T_values)) {
  T <- T_values[idx]
  
  # Empirical probability estimation in parallel
  abs_diff_beta0 <- foreach(sim = 1:N, .combine = 'c', .packages = 'quantreg') %dopar% {
    # Generate data for the current T using independent noise
    data <- generate_data_model2(T, beta0, beta1, scale)
    
    # Estimate parameters
    estimates <- fit_lad_model2(data)
    
    # Compute absolute deviation for beta_0
    abs(estimates[1] - beta0)
  }
  
  empirical_prob_beta0 <- mean(abs_diff_beta0 >= T^(-1/4))
  
  # Theoretical probability for beta_0
  theoretical_prob_beta0 <- 2 * exp(-T^(1/2) / (2 * sigma0_squared)) / 
    (T^(1/4) * sqrt(2 * pi) / sqrt(sigma0_squared))
  
  # Compute the ratio
  ratio_beta0 <- empirical_prob_beta0 / theoretical_prob_beta0
  
  # Store the results in the data frame
  results$Empirical_Prob[idx] <- empirical_prob_beta0
  results$Theoretical_Prob[idx] <- theoretical_prob_beta0
  results$Ratio[idx] <- ratio_beta0
  
  # Print the completed T value
  cat("Completed T =", T, "\n")
}

# Stop the cluster
stopCluster(cl)

# Print results
print(results)
