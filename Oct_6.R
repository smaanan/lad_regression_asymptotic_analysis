# Load necessary libraries
library(quantreg)  # rq for quantile regression
library(L1pack)    # lad function for LAD regression
library(doParallel) # for parallel processing
library(foreach)   # for looping

set.seed(123)  # Fix seed for reproducibility

# Function to generate the data with noise
generate_data <- function(T, beta_true, sigma0) {
  rlaplace <- function(n, scale) {
    return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
  }
  e <- rlaplace(T, scale = sigma0)  # Laplace noise
  X <- cbind(1, 1:T)  # Design matrix for y = beta_1 + beta_2 * t
  y <- X %*% beta_true + e
  return(list(X = X, y = y))
}

# List of sample sizes
# sample_sizes <- c(1000, 5000, 10000, 20000, 50000)
sample_sizes <- c(100, 200, 500, 1000, 2000)

# True values of beta
beta_true <- c(1, 2)

# Storage for results
results <- list()

# Number of simulations for each T
N <- 1000  # Adjust N to a lower value for now

# Set up parallel backend
cl <- makeCluster(detectCores() - 1) # Leave one core free
registerDoParallel(cl)

# Track time for each T value
for (T in sample_sizes) {
  start_time <- Sys.time()  # Start timer
  
  # Perform simulations in parallel
  deltas_list <- foreach(sim = 1:N, .combine = 'c', .packages = c('quantreg', 'L1pack')) %dopar% {
    data <- generate_data(T, beta_true, sigma0 = 1)
    X <- data$X
    y <- data$y
    beta_estimates <- estimate_beta(X, y)
    
    # Compute sqrt(T)(beta^*(T) - beta_true)
    deltas <- lapply(beta_estimates, function(beta_hat) sqrt(T) * (beta_hat - beta_true))
    return(deltas)
  }
  
  # Aggregate results for this T
  results[[as.character(T)]] <- deltas_list
  
  # Stop timer and print time taken
  end_time <- Sys.time()
  time_taken <- end_time - start_time
  cat("Time taken for T =", T, "with N =", N, "iterations: ", time_taken, "\n")
}

# Stop the cluster
stopCluster(cl)
