# Load required packages
library(stats)

# Define true parameters
true_params <- list(
  a0 = 1,
  b0 = 0.5,
  A0 = 2,
  l0 = 10,
  s0 = 5,
  sigma0 = 1
)

# Function to simulate time series data with white noise
simulate_data_white_noise <- function(T, true_params) {
  t <- 1:T
  epsilon <- rnorm(T, mean = 0, sd = true_params$sigma0)
  y <- true_params$a0 + true_params$b0 * t + true_params$A0 * sin((t - true_params$l0) / true_params$s0) + epsilon
  return(y)
}

# Function to optimize parameters using optim()
optimize_params_white_noise <- function(y) {
  objective_function <- function(params) {
    a <- params[1]
    b <- params[2]
    A <- params[3]
    l <- params[4]
    s <- params[5]
    residuals <- y - a - b * (1:length(y)) - A * sin((1:length(y) - l) / s)
    return(sum(residuals^2))
  }
  
  # Initial guess
  init_params <- c(a = 0, b = 0, A = 0, l = 0, s = 1)
  result <- optim(par = init_params, fn = objective_function)
  return(result$par)
}

# Iterative estimation function (simplified for white noise)
iterative_estimation_white_noise <- function(y, tol = 1e-6, max_iter = 100) {
  params <- c(a = 0, b = 0, A = 0, l = 0, s = 1)
  
  for (i in 1:max_iter) {
    opt <- optim(par = params, fn = function(params) {
      a <- params[1]
      b <- params[2]
      A <- params[3]
      l <- params[4]
      s <- params[5]
      residuals <- y - a - b * (1:length(y)) - A * sin((1:length(y) - l) / s)
      return(sum(residuals^2))
    })
    
    params_new <- opt$par
    
    if (sqrt(sum((params_new - params)^2)) < tol) {
      break
    }
    
    params <- params_new
  }
  
  return(params)
}

# Number of simulations and observations
n_sim <- 100
T <- 100

# Storage for results
results_optim_white_noise <- matrix(NA, nrow = n_sim, ncol = 5)
results_iterative_white_noise <- matrix(NA, nrow = n_sim, ncol = 5)

# Run simulations
for (i in 1:n_sim) {
  y <- simulate_data_white_noise(T, true_params)
  
  # Estimate using optim()
  est_optim <- optimize_params_white_noise(y)
  results_optim_white_noise[i, ] <- est_optim
  
  # Estimate using iterative method
  est_iterative <- iterative_estimation_white_noise(y)
  results_iterative_white_noise[i, ] <- est_iterative
}

# Store results in data frames
results_optim_df_white_noise <- as.data.frame(results_optim_white_noise)
results_iterative_df_white_noise <- as.data.frame(results_iterative_white_noise)

# Assign column names
colnames(results_optim_df_white_noise) <- c("a", "b", "A", "l", "s")
colnames(results_iterative_df_white_noise) <- c("a", "b", "A", "l", "s")

# Save results
write.csv(results_optim_df_white_noise, "results_optim_white_noise.csv", row.names = FALSE)
write.csv(results_iterative_df_white_noise, "results_iterative_white_noise.csv", row.names = FALSE)
