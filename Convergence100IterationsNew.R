# Simulation settings
set.seed(123)
T_values <- c(1000, 5000, 10000, 50000, 100000)  # Different values of T
a0 <- 1
b0 <- 2
psi0 <- 0.5
sigma0 <- 1
num_simulations <- 100

# Store estimates for both methods and both noise models across T values
# all_estimates_optim_gaussian <- array(NA, dim = c(length(T_values), 4, num_simulations))
# all_estimates_iterative_gaussian <- array(NA, dim = c(length(T_values), 4, num_simulations))
# all_estimates_optim_laplace <- array(NA, dim = c(length(T_values), 4, num_simulations))
# all_estimates_iterative_laplace <- array(NA, dim = c(length(T_values), 4, num_simulations))

# Parameter names
parameter_names <- c("a", "b", "psi", "sigma")

# Initialize arrays with dimension names
all_estimates_optim_gaussian <- array(NA, dim = c(length(T_values), length(parameter_names), num_simulations),
                                      dimnames = list(T_values, parameter_names, NULL))
all_estimates_iterative_gaussian <- array(NA, dim = c(length(T_values), length(parameter_names), num_simulations),
                                          dimnames = list(T_values, parameter_names, NULL))
all_estimates_optim_laplace <- array(NA, dim = c(length(T_values), length(parameter_names), num_simulations),
                                     dimnames = list(T_values, parameter_names, NULL))
all_estimates_iterative_laplace <- array(NA, dim = c(length(T_values), length(parameter_names), num_simulations),
                                         dimnames = list(T_values, parameter_names, NULL))


# Function to simulate Gaussian data
simulate_data_gaussian <- function(T, a0, b0, psi0, sigma0) {
  epsilon <- rnorm(T - 1, mean = 0, sd = sigma0)
  y <- numeric(T)
  e <- numeric(T)
  e[1] <- rnorm(1, mean = 0, sd = sigma0)
  y[1] <- a0 + b0 * 1 + e[1]
  for (t in 2:T) {
    e[t] <- psi0 * e[t-1] + epsilon[t-1]
    y[t] <- a0 + b0 * t + e[t]
  }
  return(y)
}

# Function to simulate Laplace data
simulate_data_laplace <- function(T, a0, b0, psi0, sigma0) {
  rlaplace <- function(n, scale) {
    return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
  }
  
  epsilon <- rlaplace(T - 1, scale = sigma0)
  y <- numeric(T)
  e <- numeric(T)
  e[1] <- rlaplace(1, scale = sigma0)
  y[1] <- a0 + b0 * 1 + e[1]
  for (t in 2:T) {
    e[t] <- psi0 * e[t-1] + epsilon[t-1]
    y[t] <- a0 + b0 * t + e[t]
  }
  return(y)
}

# Optim-based estimation
objective_gaussian <- function(params, y, T) {
  a <- params[1]
  b <- params[2]
  psi <- params[3]
  
  residuals <- y[2:T] - a - b * (2:T) - psi * (y[1:(T-1)] - a - b * (1:(T-1)))
  sum(residuals^2) / T
}

estimate_optim <- function(y, T, noise_model = "Gaussian") {
  initial_params <- c(a = 0, b = 0, psi = 0)
  fit <- optim(par = initial_params, fn = objective_gaussian, y = y, T = T)
  a_hat <- fit$par[1]
  b_hat <- fit$par[2]
  psi_hat <- fit$par[3]
  
  residuals <- y[2:T] - a_hat - b_hat * (2:T) - psi_hat * (y[1:(T-1)] - a_hat - b_hat * (1:(T-1)))
  if (noise_model == "Gaussian") {
    sigma_squared_hat <- sum(residuals^2) / (T - 2)
  } else if (noise_model == "Laplace") {
    sigma_squared_hat <- sum(abs(residuals)) / T
  }
  sigma_hat <- sqrt(sigma_squared_hat)
  
  return(c(a_hat, b_hat, psi_hat, sigma_hat))
}

# Iterative estimation
objective_a <- function(a, y, b, psi, T) {
  residuals <- y[2:T] - a - b * (2:T) - psi * (y[1:(T-1)] - a - b * (1:(T-1)))
  sum(residuals^2) / T
}

objective_b <- function(b, y, a, psi, T) {
  residuals <- y[2:T] - a - b * (2:T) - psi * (y[1:(T-1)] - a - b * (1:(T-1)))
  sum(residuals^2) / T
}

objective_psi <- function(psi, y, a, b, T) {
  residuals <- y[2:T] - a - b * (2:T) - psi * (y[1:(T-1)] - a - b * (1:(T-1)))
  sum(residuals^2) / T
}

optimize_a <- function(y, b, psi, T) {
  optimize(f = function(a) objective_a(a, y, b, psi, T), interval = c(-100, 100))$minimum
}

optimize_b <- function(y, a, psi, T) {
  optimize(f = function(b) objective_b(b, y, a, psi, T), interval = c(-100, 100))$minimum
}

optimize_psi <- function(y, a, b, T) {
  optimize(f = function(psi) objective_psi(psi, y, a, b, T), interval = c(-100, 100))$minimum
}

estimate_iterative <- function(y, T, noise_model = "Gaussian") {
  max_iterations <- 10000
  tolerance <- 1e-6
  
  a_old <- 0
  b_old <- 0
  psi_old <- 0
  
  for (i in 1:max_iterations) {
    a_new <- optimize_a(y, b_old, psi_old, T)
    b_new <- optimize_b(y, a_new, psi_old, T)
    psi_new <- optimize_psi(y, a_new, b_new, T)
    
    if (max(abs(c(a_new - a_old, b_new - b_old, psi_new - psi_old))) < tolerance) {
      break
    }
    
    a_old <- a_new
    b_old <- b_new
    psi_old <- psi_new
  }
  
  residuals <- y[2:T] - a_new - b_new * (2:T) - psi_new * (y[1:(T-1)] - a_new - b_new * (1:(T-1)))
  if (noise_model == "Gaussian") {
    sigma_squared_hat <- sum(residuals^2) / (T - 2)
  } else if (noise_model == "Laplace") {
    sigma_squared_hat <- sum(abs(residuals)) / T
  }
  sigma_hat <- sqrt(sigma_squared_hat)
  
  return(c(a_new, b_new, psi_new, sigma_hat))
}

# Run the simulation for different T values and estimate parameters
for (sim in 1:num_simulations) {
  for (i in 1:length(T_values)) {
    T <- T_values[i]
    
    # Gaussian noise model
    y_gaussian <- simulate_data_gaussian(T, a0, b0, psi0, sigma0)
    
    # Optim method (Gaussian noise)
    all_estimates_optim_gaussian[i, , sim] <- estimate_optim(y_gaussian, T, noise_model = "Gaussian")
    
    # Iterative method (Gaussian noise)
    all_estimates_iterative_gaussian[i, , sim] <- estimate_iterative(y_gaussian, T, noise_model = "Gaussian")
    
    # Laplace noise model
    y_laplace <- simulate_data_laplace(T, a0, b0, psi0, sigma0)
    
    # Optim method (Laplace noise)
    all_estimates_optim_laplace[i, , sim] <- estimate_optim(y_laplace, T, noise_model = "Laplace")
    
    # Iterative method (Laplace noise)
    all_estimates_iterative_laplace[i, , sim] <- estimate_iterative(y_laplace, T, noise_model = "Laplace")
  }
}

