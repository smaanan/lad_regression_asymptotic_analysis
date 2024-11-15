# Function to generate Laplace-distributed noise using two exponential variables
rlaplace <- function(n, scale = 1) {
  rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale)  # Laplace noise
}

# Set up simulated data with Laplace noise
set.seed(123)  # For reproducibility
n <- 100  # Number of observations
month <- 1:n
true_beta <- c(1, 2)  # True intercept and slope for the linear model
laplace_noise <- rlaplace(n, scale = 1)  # Laplace-distributed noise with scale parameter scale = 5
series_value <- true_beta[1] + true_beta[2] * month + laplace_noise

# Create data frame to use in the model
simulated_data <- data.frame(month = month, series_value = series_value)

# Set polynomial degree to 1
p <- 1

# Fit LAD model with polynomial degree 1
fit <- rq(series_value ~ poly(month, p), data = simulated_data, tau = 0.5, method = "fn")
aic <- AIC.rq(fit)
cat("AIC for p = 1:", aic, "\n")

# Extract coefficients and residuals from the model
beta_hat <- coef(fit)
residuals <- resid(fit)

# Estimate f(0) from residuals using kernel density estimation
density_est <- density(residuals, bw = "nrd0")
f0_sq <- (approx(density_est$x, density_est$y, xout = 0)$y)^2

# Function to compute the inverse Hilbert matrix for p = 1
H_inv <- function(p) {
  H <- matrix(1 / (outer(1:(p + 1), 1:(p + 1), `+`) - 1), nrow = p + 1)
  solve(H)
}
H_inv_p <- H_inv(p)

# Calculate V_T based on the unscaled month variable
V_T <- sqrt(sum((1 + simulated_data$month)^2))

# Predict future periods and calculate confidence intervals
forecast_periods <- 5
predictions <- numeric(forecast_periods)
conf_intervals <- matrix(NA, nrow = forecast_periods, ncol = 2)

for (k in 1:forecast_periods) {
  T_plus_k <- max(simulated_data$month) + k
  T_coeffs <- T_plus_k^(0:p)
  y_pred_poly <- sum(beta_hat * T_coeffs)
  
  # Pollard's prediction variance calculation
  pred_var <- sum((T_coeffs^2) * diag(H_inv_p)) / (4 * f0_sq * V_T^2) +
    2 * sum(outer(T_coeffs, T_coeffs) * H_inv_p) / (4 * f0_sq * V_T^2)
  
  # 95% confidence interval
  conf_interval <- qnorm(0.975) * sqrt(pred_var)
  predictions[k] <- y_pred_poly
  conf_intervals[k, ] <- c(y_pred_poly - conf_interval, y_pred_poly + conf_interval)
}

# Display predictions and intervals
predictions
conf_intervals
