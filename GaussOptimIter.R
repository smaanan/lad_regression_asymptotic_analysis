# Simulation settings
set.seed(123)
n_simulations <- 100  # Number of simulations
T <- 100  # Number of time points
a0 <- 1
b0 <- 2
psi0 <- 0.5
sigma0 <- 1

# Store estimates for both methods
estimates_optim <- matrix(NA, nrow = n_simulations, ncol = 4, 
                          dimnames = list(NULL, c("a", "b", "psi", "sigma")))
estimates_iterative <- matrix(NA, nrow = n_simulations, ncol = 4, 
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
objective_gaussian <- function(params, y) {
  a <- params[1]
  b <- params[2]
  psi <- params[3]
  
  residuals <- y[2:T] - a - b * (2:T) - psi * (y[1:(T-1)] - a - b * (1:(T-1)))
  sum(residuals^2) / T
}

estimate_optim <- function(y) {
  initial_params <- c(a = 0, b = 0, psi = 0)
  fit <- optim(par = initial_params, fn = objective_gaussian, y = y)
  a_hat <- fit$par[1]
  b_hat <- fit$par[2]
  psi_hat <- fit$par[3]
  
  residuals <- y[2:T] - a_hat - b_hat * (2:T) - psi_hat * (y[1:(T-1)] - a_hat - b_hat * (1:(T-1)))
  sigma_squared_hat <- sum(residuals^2) / (T - 2)
  sigma_hat <- sqrt(sigma_squared_hat)
  
  return(c(a_hat, b_hat, psi_hat, sigma_hat))
}

# Method 2: Iterative estimation
objective_a <- function(a, y, b, psi) {
  residuals <- y[2:T] - a - b * (2:T) - psi * (y[1:(T-1)] - a - b * (1:(T-1)))
  sum(residuals^2) / T
}

objective_b <- function(b, y, a, psi) {
  residuals <- y[2:T] - a - b * (2:T) - psi * (y[1:(T-1)] - a - b * (1:(T-1)))
  sum(residuals^2) / T
}

objective_psi <- function(psi, y, a, b) {
  residuals <- y[2:T] - a - b * (2:T) - psi * (y[1:(T-1)] - a - b * (1:(T-1)))
  sum(residuals^2) / T
}

optimize_a <- function(y, b, psi) {
  optimize(f = function(a) objective_a(a, y, b, psi), interval = c(-100, 100))$minimum
}

optimize_b <- function(y, a, psi) {
  optimize(f = function(b) objective_b(b, y, a, psi), interval = c(-100, 100))$minimum
}

optimize_psi <- function(y, a, b) {
  optimize(f = function(psi) objective_psi(psi, y, a, b), interval = c(-100, 100))$minimum
}

estimate_iterative <- function(y) {
  max_iterations <- 10000
  tolerance <- 1e-6
  
  a_old <- 0
  b_old <- 0
  psi_old <- 0
  
  for (i in 1:max_iterations) {
    a_new <- optimize_a(y, b_old, psi_old)
    b_new <- optimize_b(y, a_new, psi_old)
    psi_new <- optimize_psi(y, a_new, b_new)
    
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

# Run the simulation and estimate using both methods
for (i in 1:n_simulations) {
  y <- simulate_data(T, a0, b0, psi0, sigma0)
  
  # Optim method
  estimates_optim[i, ] <- estimate_optim(y)
  
  # Iterative method
  estimates_iterative[i, ] <- estimate_iterative(y)
}

# Compare results
par(mfrow = c(2, 3))

# Optim method plots
hist(estimates_optim[, "a"], main = "Optim: Distribution of a", xlab = "a", breaks = 20)
abline(v = a0, col = "red", lwd = 2)

hist(estimates_optim[, "b"], main = "Optim: Distribution of b", xlab = "b", breaks = 20)
abline(v = b0, col = "red", lwd = 2)

hist(estimates_optim[, "sigma"], main = "Optim: Distribution of sigma", xlab = "sigma", breaks = 20)
abline(v = sigma0, col = "red", lwd = 2)

# Iterative method plots
hist(estimates_iterative[, "a"], main = "Iterative: Distribution of a", xlab = "a", breaks = 20)
abline(v = a0, col = "red", lwd = 2)

hist(estimates_iterative[, "b"], main = "Iterative: Distribution of b", xlab = "b", breaks = 20)
abline(v = b0, col = "red", lwd = 2)

hist(estimates_iterative[, "sigma"], main = "Iterative: Distribution of sigma", xlab = "sigma", breaks = 20)
abline(v = sigma0, col = "red", lwd = 2)

# You can also compute mean and standard deviation of estimates for both methods
mean_optim <- colMeans(estimates_optim)
sd_optim <- apply(estimates_optim, 2, sd)

mean_iterative <- colMeans(estimates_iterative)
sd_iterative <- apply(estimates_iterative, 2, sd)

list(mean_optim = mean_optim, sd_optim = sd_optim, mean_iterative = mean_iterative, sd_iterative = sd_iterative)
