objective_gaussian <- function(params, y) {
  a <- params[1]
  b <- params[2]
  psi <- params[3]
  
  residuals <- y[2:T] - a - b * (2:T) - psi * (y[1:(T-1)] - a - b * (1:(T-1)))
  sum(residuals^2) / T
}

set.seed(123)
n_simulations <- 100  # Number of simulations
T <- 100  # Number of time points
a0 <- 1
b0 <- 2
sigma0 <- 1

# Store estimates
estimates <- matrix(NA, nrow = n_simulations, ncol = 4, 
                    dimnames = list(NULL, c("a", "b", "psi", "sigma")))

for (i in 1:n_simulations) {
  # Generate data
  epsilon <- rnorm(T - 1, mean = 0, sd = sigma0)
  y <- numeric(T)
  e <- numeric(T)
  e[1] <- rnorm(1, mean = 0, sd = sigma0)
  y[1] <- a0 + b0 * 1 + e[1]
  for (t in 2:T) {
    e[t] <- 0.5 * e[t-1] + epsilon[t-1]
    y[t] <- a0 + b0 * t + e[t]
  }
  
  # Optimize parameters using `optim`
  initial_params <- c(a = 0, b = 0, psi = 0)
  
  fit <- optim(par = initial_params, fn = objective_gaussian, y = y)
  
  a_hat <- fit$par[1]
  b_hat <- fit$par[2]
  psi_hat <- fit$par[3]
  
  # Calculate residuals and estimate sigma
  residuals <- y[2:T] - a_hat - b_hat * (2:T) - psi_hat * (y[1:(T-1)] - a_hat - b_hat * (1:(T-1)))
  sigma_squared_hat <- sum(residuals^2) / (T - 2)  # Degrees of freedom correction
  sigma_hat <- sqrt(sigma_squared_hat)
  
  estimates[i, ] <- c(a_hat, b_hat, psi_hat, sigma_hat)
}

mean_estimates <- colMeans(estimates)
sd_estimates <- apply(estimates, 2, sd)

list(mean = mean_estimates, sd = sd_estimates)

par(mfrow = c(1, 3))  # Set up a plotting area with 2 rows and 2 columns

# Plot for a
hist(estimates[, "a"], main = "Distribution of a", xlab = "a", breaks = 20)
abline(v = a0, col = "red", lwd = 2)

# Plot for b
hist(estimates[, "b"], main = "Distribution of b", xlab = "b", breaks = 20)
abline(v = b0, col = "red", lwd = 2)

# Plot for sigma
hist(estimates[, "sigma"], main = "Distribution of sigma", xlab = "sigma", breaks = 20)
abline(v = sigma0, col = "red", lwd = 2)
