# Load necessary libraries
library(stats)

# Define true parameters
true_params <- list(
  a0 = 1,
  b0 = 0.5,
  A0 = 2,
  l0 = 10,
  s0 = 5,
  psi0 = 0.7,
  sigma0 = 1  # Scale parameter for Laplace noise
)

# Function to generate Laplace noise
rlaplace <- function(n, scale) {
  rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale)
}

# Function to simulate time series data with Laplace AR(1) noise
simulate_data_laplace_ar1 <- function(T, true_params) {
  t <- 1:T
  epsilon <- rlaplace(T - 1, scale = true_params$sigma0)
  e <- numeric(T)
  e[1] <- rlaplace(1, scale = true_params$sigma0)
  y <- true_params$a0 + true_params$b0 * t + true_params$A0 * sin((t - true_params$l0) / true_params$s0) + e[1]
  for (i in 2:T) {
    e[i] <- true_params$psi0 * e[i - 1] + epsilon[i - 1]
    y[i] <- true_params$a0 + true_params$b0 * i + true_params$A0 * sin((i - true_params$l0) / true_params$s0) + e[i]
  }
  return(y)
}

# Function to optimize parameters using optim()
optimize_params_laplace_ar1 <- function(y) {
  objective_function <- function(params) {
    a <- params[1]
    b <- params[2]
    A <- params[3]
    l <- params[4]
    s <- params[5]
    psi <- params[6]
    residuals <- y - a - b * (1:length(y)) - A * sin((1:length(y) - l) / s)
    return(sum(abs(residuals - psi * c(0, residuals[1:(length(residuals) - 1)])) / length(y)))  # Using Laplace noise
  }
  
  # Initial guess
  init_params <- c(a = 0, b = 0, A = 0, l = 0, s = 1, psi = 0)
  result <- optim(par = init_params, fn = objective_function)
  return(result$par)
}

# Iterative estimation function
iterative_estimation_laplace_ar1 <- function(y, tol = 1e-6, max_iter = 100) {
  params <- c(a = 0, b = 0, A = 0, l = 0, s = 1, psi = 0)
  
  for (i in 1:max_iter) {
    opt <- optim(par = params, fn = function(params) {
      a <- params[1]
      b <- params[2]
      A <- params[3]
      l <- params[4]
      s <- params[5]
      psi <- params[6]
      residuals <- y - a - b * (1:length(y)) - A * sin((1:length(y) - l) / s)
      return(sum(abs(residuals - psi * c(0, residuals[1:(length(residuals) - 1)])) / length(y)))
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
results_optim_laplace_ar1 <- matrix(NA, nrow = n_sim, ncol = 6)
results_iterative_laplace_ar1 <- matrix(NA, nrow = n_sim, ncol = 6)

# Run simulations
for (i in 1:n_sim) {
  y <- simulate_data_laplace_ar1(T, true_params)
  
  # Estimate using optim()
  est_optim <- optimize_params_laplace_ar1(y)
  results_optim_laplace_ar1[i, ] <- est_optim
  
  # Estimate using iterative method
  est_iterative <- iterative_estimation_laplace_ar1(y)
  results_iterative_laplace_ar1[i, ] <- est_iterative
}

# Store results in data frames
results_optim_df_laplace_ar1 <- as.data.frame(results_optim_laplace_ar1)
results_iterative_df_laplace_ar1 <- as.data.frame(results_iterative_laplace_ar1)

# Assign column names
colnames(results_optim_df_laplace_ar1) <- c("a", "b", "A", "l", "s", "psi")
colnames(results_iterative_df_laplace_ar1) <- c("a", "b", "A", "l", "s", "psi")

# Save results
write.csv(results_optim_df_laplace_ar1, "results_optim_laplace_ar1.csv", row.names = FALSE)
write.csv(results_iterative_df_laplace_ar1, "results_iterative_laplace_ar1.csv", row.names = FALSE)
