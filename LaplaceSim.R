library(MASS)

# Generate Laplace noise
epsilon_laplace <- rlaplace(T - 1, location = 0, scale = sigma0)

# Initialize series
y_laplace <- numeric(T)
e_laplace <- numeric(T)

# Set initial values
e_laplace[1] <- rlaplace(1, location = 0, scale = sigma0)
y_laplace[1] <- a0 + b0 * 1 + e_laplace[1]

# Generate the rest of the series
for (t in 2:T) {
  e_laplace[t] <- 0.5 * e_laplace[t-1] + epsilon_laplace[t-1]  # AR(1) process
  y_laplace[t] <- a0 + b0 * t + e_laplace[t]
}

objective_laplace <- function(params, y) {
  a <- params[1]
  b <- params[2]
  psi <- params[3]
  
  residuals <- abs(y[2:T] - a - b * (2:T) - psi * (y[1:(T-1)] - a - b * (1:(T-1))))
  sum(residuals) / T
}

fit_laplace <- optim(par = initial_params, fn = objective_laplace, y = y_laplace)
fit_laplace$par

a_hat_laplace <- fit_laplace$par[1]
b_hat_laplace <- fit_laplace$par[2]
psi_hat_laplace <- fit_laplace$par[3]

residuals_laplace <- abs(y_laplace[2:T] - a_hat_laplace - b_hat_laplace * (2:T) - psi_hat_laplace * (y_laplace[1:(T-1)] - a_hat_laplace - b_hat_laplace * (1:(T-1))))
lambda_hat <- median(residuals_laplace) / sqrt(2)
lambda_hat

