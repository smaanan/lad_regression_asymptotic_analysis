# Load necessary libraries
library(quantreg)  # rq for quantile regression
library(doParallel)  # For parallel computing
library(foreach)     # For running loops in parallel

set.seed(123)

# Function to generate the data with noise
generate_data <- function(T, beta_true, sigma0 = 1) {
  rlaplace <- function(n, scale) {
    return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
  }
  e <- rlaplace(T, scale = sigma0)  # Laplace noise
  X <- cbind(1, 1:T)  # Design matrix for y = beta_1 + beta_2 * t
  y <- X %*% beta_true + e
  return(list(X = X, y = y))
}

# List of sample sizes
sample_sizes <- c(1000, 5000, 10000, 20000, 50000)

# True values of beta
beta_true <- c(1, 2)

# Number of simulations
N <- 5000

# Set up parallel backend with number of cores available
cl <- makeCluster(detectCores() - 1) # Leave one core free
registerDoParallel(cl)

# Initialize a list to store results for each sample size
results <- list()

# Loop through different values of T
for (T in sample_sizes) {
  start_time <- Sys.time()
  
  # Perform parallelized simulations for each T
  deltas_list <- foreach(sim = 1:N, .combine = 'rbind', .packages = c('quantreg')) %dopar% {
    data <- generate_data(T, beta_true, sigma0 = 1)
    X <- data$X
    y <- data$y
    
    # Estimate using rq method (quantile regression)
    rq_fit <- rq(y ~ X[, 2])
    beta_rq <- coef(rq_fit)
    
    # Calculate the empirical terms for rq
    delta_rq_1 <- sqrt(T) * (beta_rq[1] - beta_true[1])
    delta_rq_2 <- T^(3/2) * (beta_rq[2] - beta_true[2])
    
    return(c(delta_rq_1, delta_rq_2))  # Return the deltas
  }
  
  # Store the results for this sample size
  results[[as.character(T)]] <- deltas_list
  end_time <- Sys.time()
  time_taken <- end_time - start_time
  cat("Time taken for T =", T, "with N =", N, "iterations: ", time_taken, "\n")
}

# Stop the cluster
stopCluster(cl)

# Function to calculate standard deviation of the results
calculate_stability <- function(deltas) {
  sd_1 <- apply(deltas, 2, sd)[1]  # Standard deviation of T^{1/2}(\beta_1^* - \beta_1^{true})
  sd_2 <- apply(deltas, 2, sd)[2]  # Standard deviation of T^{3/2}(\beta_2^* - \beta_2^{true})
  return(c(sd_1, sd_2))
}

# Calculate standard deviations for each sample size
stabilities <- sapply(results, calculate_stability)

# Plot the standard deviations
par(mfrow = c(1, 2))

# Plot for T^{1/2}(\beta_1^* - \beta_1^{true})
plot(sample_sizes, stabilities[1, ], type = "b", col = "blue", pch = 19, 
     xlab = "Sample Size (T)", ylab = "Standard Deviation", 
     main = expression(sqrt(T) ~ "convergence of" ~ beta[1]))
grid()

# Plot for T^{3/2}(\beta_2^* - \beta_2^{true})
plot(sample_sizes, stabilities[2, ], type = "b", col = "red", pch = 19, 
     xlab = "Sample Size (T)", ylab = "Standard Deviation", 
     main = expression(T^{3/2} ~ "convergence of" ~ beta[2]))
grid()

# Reset plotting layout
par(mfrow = c(1, 1))
