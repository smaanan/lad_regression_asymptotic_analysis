# Simulation settings
set.seed(123)
T_values <- c(1000, 10000, 100000)  # Different values of T
a0 <- 1
b0 <- 2
psi0 <- 0.5
sigma0 <- 1

# Store estimates for both methods across T values
estimates_optim <- matrix(NA, nrow = length(T_values), ncol = 4, 
                          dimnames = list(NULL, c("a", "b", "psi", "sigma")))
estimates_iterative <- matrix(NA, nrow = length(T_values), ncol = 4, 
                              dimnames = list(NULL, c("a", "b", "psi", "sigma")))

# Function to simulate data
simulate_data <- function(T, a0, b0, psi0, sigma0) {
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

# Method 1: Optim-based estimation
objective_gaussian <- function(params, y, T) {
  a <- params[1]
  b <- params[2]
  psi <- params[3]
  
  residuals <- y[2:T] - a - b * (2:T) - psi * (y[1:(T-1)] - a - b * (1:(T-1)))
  sum(residuals^2) / T
}

estimate_optim <- function(y, T) {
  initial_params <- c(a = 0, b = 0, psi = 0)
  fit <- optim(par = initial_params, fn = objective_gaussian, y = y, T = T)
  a_hat <- fit$par[1]
  b_hat <- fit$par[2]
  psi_hat <- fit$par[3]
  
  residuals <- y[2:T] - a_hat - b_hat * (2:T) - psi_hat * (y[1:(T-1)] - a_hat - b_hat * (1:(T-1)))
  sigma_squared_hat <- sum(residuals^2) / (T - 2)
  sigma_hat <- sqrt(sigma_squared_hat)
  
  return(c(a_hat, b_hat, psi_hat, sigma_hat))
}

# Method 2: Iterative estimation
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

estimate_iterative <- function(y, T) {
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
  sigma_squared_hat <- sum(residuals^2) / (T - 2)
  sigma_hat <- sqrt(sigma_squared_hat)
  
  return(c(a_new, b_new, psi_new, sigma_hat))
}

# Run the simulation for different T values and estimate parameters
for (i in 1:length(T_values)) {
  T <- T_values[i]
  y <- simulate_data(T, a0, b0, psi0, sigma0)
  
  # Optim method
  estimates_optim[i, ] <- estimate_optim(y, T)
  
  # Iterative method
  estimates_iterative[i, ] <- estimate_iterative(y, T)
}

# Plot the results comparing both methods and showing convergence

par(mfrow = c(2, 2))

# Error for each parameter (difference from the true value) for both methods
# hat(a)
plot(T_values, abs(estimates_optim[, "a"] - a0), type = "b", col = "blue", 
     main = "Error in hat(a) vs T", xlab = "T", ylab = "Error in hat(a)")
lines(T_values, abs(estimates_iterative[, "a"] - a0), type = "b", col = "red")
legend("topright", legend = c("Optim", "Iterative"), col = c("blue", "red"), lty = 1)

# hat(b)
plot(T_values, abs(estimates_optim[, "b"] - b0), type = "b", col = "blue", 
     main = "Error in hat(b) vs T", xlab = "T", ylab = "Error in hat(b)")
lines(T_values, abs(estimates_iterative[, "b"] - b0), type = "b", col = "red")
legend("topright", legend = c("Optim", "Iterative"), col = c("blue", "red"), lty = 1)

# hat(psi)
plot(T_values, abs(estimates_optim[, "psi"] - psi0), type = "b", col = "blue", 
     main = "Error in hat(psi) vs T", xlab = "T", ylab = "Error in hat(psi)")
lines(T_values, abs(estimates_iterative[, "psi"] - psi0), type = "b", col = "red")
legend("topright", legend = c("Optim", "Iterative"), col = c("blue", "red"), lty = 1)

# hat(sigma)
plot(T_values, abs(estimates_optim[, "sigma"] - sigma0), type = "b", col = "blue", 
     main = "Error in hat(sigma) vs T", xlab = "T", ylab = "Error in hat(sigma)")
lines(T_values, abs(estimates_iterative[, "sigma"] - sigma0), type = "b", col = "red")
legend("topright", legend = c("Optim", "Iterative"), col = c("blue", "red"), lty = 1)
