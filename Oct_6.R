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

sample_sizes <- c(100, 200, 500, 1000, 2000)

# True values of beta
beta_true <- c(1, 2)

# Storage for results
results <- list()

# Function to estimate beta using the specified methods
estimate_beta <- function(X, y) {
  # Create a data frame for the rq and lad methods
  data <- data.frame(y = y, t = 1:nrow(X))  # Create a data frame with y and t
  
  # 1. rq method with "br" option
  rq_br_fit <- rq(y ~ t, data = data, tau = 0.5, method = "br")
  beta_rq_br <- coef(rq_br_fit)
  
  # 2. rq method with "fn" option
  rq_fn_fit <- rq(y ~ t, data = data, tau = 0.5, method = "fn")
  beta_rq_fn <- coef(rq_fn_fit)
  
  # 3. rq method with "pfn" option
  rq_pfn_fit <- rq(y ~ t, data = data, tau = 0.5, method = "pfn")
  beta_rq_pfn <- coef(rq_pfn_fit)
  
  # 4. lad method with "EM" option from L1pack
  lad_em_fit <- lad(y ~ t, data = data, method = "EM")
  beta_lad_em <- coef(lad_em_fit)
  
  return(list(rq_br = beta_rq_br, rq_fn = beta_rq_fn, rq_pfn = beta_rq_pfn, lad_em = beta_lad_em))
}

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


################################################################################
################ VISUALIZE THE RESULTS #########################################
################################################################################

deltas_1 <- sapply(results, function(d) sapply(d, `[`, 1))  # Extract beta_1 deltas
deltas_2 <- sapply(results, function(d) sapply(d, `[`, 2))  # Extract beta_2 deltas

