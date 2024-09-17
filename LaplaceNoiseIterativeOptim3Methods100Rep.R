# Load necessary libraries
library(DEoptim)
library(nloptr)
library(ggplot2)

# Set seed for reproducibility
set.seed(123)

# Define parameters
T <- 100
a0 <- 1
b0 <- 2
psi0 <- 0.5
sigma0 <- 1

# Function to generate Laplace-distributed noise
rlaplace <- function(n, scale) {
  return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
}

# Simulate data with Laplace noise
simulate_data_laplace <- function(T, a0, b0, psi0, sigma0) {
  e <- rlaplace(T, scale = sigma0)  # Generate Laplace noise
  y <- numeric(T)
  y[1] <- e[1]
  for (t in 2:T) {
    y[t] <- a0 + b0 * t + psi0 * y[t-1] + e[t]
  }
  return(y)
}

# Define objective functions for iterative estimation
objective_a <- function(a, y, b, psi) {
  residuals <- y[2:length(y)] - (a + b * (2:length(y)) + psi * (y[1:(length(y)-1)] - a - b * (1:(length(y)-1))))
  return(sum(abs(residuals)) / (length(y) - 1))
}

objective_b <- function(b, y, a, psi) {
  residuals <- y[2:length(y)] - (a + b * (2:length(y)) + psi * (y[1:(length(y)-1)] - a - b * (1:(length(y)-1))))
  return(sum(abs(residuals)) / (length(y) - 1))
}

objective_psi <- function(psi, y, a, b) {
  residuals <- y[2:length(y)] - (a + b * (2:length(y)) + psi * (y[1:(length(y)-1)] - a - b * (1:(length(y)-1))))
  return(sum(abs(residuals)) / (length(y) - 1))
}

# Define the iterative method for parameter estimation with OLS initialization
iterative_estimation <- function(y, max_iter = 100, tol = 1e-6) {
  T <- length(y)
  
  # Initialize parameters using OLS regression
  time <- 1:T
  ols_model <- lm(y ~ time)
  a_init <- coef(ols_model)[1]  # Intercept
  b_init <- coef(ols_model)[2]  # Slope
  psi_init <- 0  # Set an initial guess for psi
  
  # Initialize parameters
  a <- a_init
  b <- b_init
  psi <- psi_init
  
  for (i in 1:max_iter) {
    # Optimize a
    a_new <- optimize(function(a) objective_a(a, y, b, psi), interval = c(-10, 10))$minimum
    
    # Optimize b
    b_new <- optimize(function(b) objective_b(b, y, a_new, psi), interval = c(-10, 10))$minimum
    
    # Optimize psi
    psi_new <- optimize(function(psi) objective_psi(psi, y, a_new, b_new), interval = c(-1, 1))$minimum
    
    # Check for convergence
    if (abs(a_new - a) < tol && abs(b_new - b) < tol && abs(psi_new - psi) < tol) {
      break
    }
    
    # Update parameters
    a <- a_new
    b <- b_new
    psi <- psi_new
  }
  
  return(psi)
}

# Function to run one replication for each method
run_optimization <- function(y, T) {
  # OLS Regression to estimate a and b
  time <- 1:T
  ols_model <- lm(y ~ time)
  a_init <- coef(ols_model)[1]  # Intercept
  b_init <- coef(ols_model)[2]  # Slope
  psi_init <- 0  # Set an initial guess for psi
  
  # Combine OLS results with psi for initial guess
  initial_guess <- c(a_init, b_init, psi_init)
  
  # optim() - Nelder-Mead
  optim_result <- optim(par = initial_guess, fn = laplace_objective, y = y, T = T, method = "Nelder-Mead")
  psi_optim <- optim_result$par[3]
  
  # nloptr() - Nelder-Mead
  nloptr_result <- nloptr(x0 = initial_guess, eval_f = laplace_objective, lb = c(-Inf, -Inf, -Inf), 
                          ub = c(Inf, Inf, Inf), opts = list(algorithm = "NLOPT_LN_NELDERMEAD", maxeval = 1000), 
                          y = y, T = T)
  psi_nloptr <- nloptr_result$solution[3]
  
  # DEoptim() - Differential Evolution
  lower_bounds <- c(-10, -10, -1)
  upper_bounds <- c(10, 10, 1)
  
  DEoptim_result <- DEoptim(fn = laplace_objective, lower = lower_bounds, upper = upper_bounds,
                            y = y, T = T, DEoptim.control(itermax = 1000))
  psi_DEoptim <- DEoptim_result$optim$bestmem[3]
  
  # Iterative method
  psi_iterative <- iterative_estimation(y)
  
  return(c(psi_optim, psi_nloptr, psi_DEoptim, psi_iterative))
}

# Number of replications
n_rep <- 100

# Storage for psi estimates
psi_estimates <- matrix(NA, nrow = n_rep, ncol = 4)
colnames(psi_estimates) <- c("optim", "nloptr", "DEoptim", "iterative")

# Run the replications
for (i in 1:n_rep) {
  y <- simulate_data_laplace(T, a0, b0, psi0, sigma0)  # Simulate data
  psi_estimates[i, ] <- run_optimization(y, T)  # Run optimization methods
}

# Convert to data frame for plotting
psi_estimates_df <- as.data.frame(psi_estimates)
