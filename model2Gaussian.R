# Model 2: a+bt+A*sin((t-l)/s)+e_t where e is AR(1)
# Gaussian noise
# 
# Load required packages
library(stats)

# Define true parameters
true_params <- list(
  a0 = 1,
  b0 = 0.5,
  A0 = 2,
  l0 = 10,
  s0 = 5,
  psi0 = 0.3,
  sigma0 = 1
)

# Function to simulate time series data
simulate_data <- function(T, true_params) {
  t <- 1:T
  epsilon <- rnorm(T, mean = 0, sd = true_params$sigma0)
  e <- filter(epsilon, filter = c(1, -true_params$psi0), method = "recursive")
  y <- true_params$a0 + true_params$b0 * t + true_params$A0 * sin((t - true_params$l0) / true_params$s0) + e
  return(y)
}

# Function to optimize parameters using optim()
optimize_params <- function(y) {
  objective_function <- function(params) {
    a <- params[1]
    b <- params[2]
    A <- params[3]
    l <- params[4]
    s <- params[5]
    residuals <- y - a - b * (1:length(y)) - A * sin((1:length(y) - l) / s)
    ar_model <- arima(residuals, order = c(1, 0, 0), include.mean = FALSE)
    psi <- ar_model$coef[1]
    residuals_ar1 <- residuals - filter(residuals, filter = c(1, -psi), method = "recursive")
    return(sum(residuals_ar1^2))
  }
  
  # Initial guess
  init_params <- c(a = 0, b = 0, A = 0, l = 0, s = 1)
  result <- optim(par = init_params, fn = objective_function, y = y)
  return(result$par)
}

# Function to fit AR(1) model
fit_ar1 <- function(params, y) {
  a <- params[1]
  b <- params[2]
  A <- params[3]
  l <- params[4]
  s <- params[5]
  residuals <- y - a - b * (1:length(y)) - A * sin((1:length(y) - l) / s)
  ar_model <- arima(residuals, order = c(1, 0, 0), include.mean = FALSE)
  psi_hat <- ar_model$coef[1]
  return(list(psi_hat = psi_hat, residuals = residuals))
}

# Objective function to estimate parameters
objective_function_params <- function(params, y, psi) {
  a <- params[1]
  b <- params[2]
  A <- params[3]
  l <- params[4]
  s <- params[5]
  fit <- fit_ar1(c(a, b, A, l, s), y)
  residuals <- fit$residuals
  return(sum(residuals^2))
}

# Objective function to estimate psi given fixed parameters
objective_function_psi <- function(psi, y, a, b, A, l, s) {
  fit <- fit_ar1(c(a, b, A, l, s), y)
  residuals <- fit$residuals
  return(sum((residuals - filter(residuals, filter = c(1, -psi), method = "recursive"))^2))
}

# Iterative estimation function
iterative_estimation <- function(y, tol = 1e-6, max_iter = 100) {
  params <- c(a = 0, b = 0, A = 0, l = 0, s = 1)
  psi <- 0
  
  for (i in 1:max_iter) {
    fit <- fit_ar1(params, y)
    psi_new <- fit$psi_hat
    
    opt <- optim(par = params, fn = objective_function_params, y = y, psi = psi_new)
    params_new <- opt$par
    
    if (sqrt(sum((params_new - params)^2)) < tol) {
      break
    }
    
    params <- params_new
    psi <- psi_new
  }
  
  return(c(params, psi = psi))
}

# Number of simulations and observations
n_sim <- 100
T <- 100

# Storage for results
results_optim <- matrix(NA, nrow = n_sim, ncol = 6)
results_iterative <- matrix(NA, nrow = n_sim, ncol = 6)

# Run simulations
for (i in 1:n_sim) {
  y <- simulate_data(T, true_params)
  
  # Estimate using optim()
  est_optim <- optimize_params(y)
  results_optim[i, ] <- est_optim
  
  # Estimate using iterative method
  est_iterative <- iterative_estimation(y)
  results_iterative[i, ] <- est_iterative
}

# Store results in data frames
results_optim_df <- as.data.frame(results_optim)
results_iterative_df <- as.data.frame(results_iterative)

# Assign column names
colnames(results_optim_df) <- c("a", "b", "A", "l", "s", "psi")
colnames(results_iterative_df) <- c("a", "b", "A", "l", "s", "psi")

# Save results
write.csv(results_optim_df, "results_optim.csv", row.names = FALSE)
write.csv(results_iterative_df, "results_iterative.csv", row.names = FALSE)
