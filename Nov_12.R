# Load necessary libraries
library(quantreg)
library(MASS)
library(dplyr)
library(fredr)

# Set API key and download GDP per capita data from FRED
fredr_set_key("810f2834f1b9b1d78f69693cc6507dcc")
GDPPC <- fredr(series_id = "A939RX0Q048SBEA", observation_start = as.Date("1947-01-01"))

# Data preparation: normalize `qrt` variable for scaled polynomial fitting
GDPPC <- GDPPC %>%
  mutate(qrt = round(as.numeric(difftime(date, min(date), units = "weeks")) / 13) + 1,
         qrt_scaled = (qrt - mean(qrt)) / sd(qrt)) %>%
  rename(gdp = value)

# Set maximum polynomial degree to consider
max_p <- 4

# Fit LAD models for each polynomial degree and select the model with the lowest AIC
fit_models <- lapply(1:max_p, function(p) {
  fit <- rq(gdp ~ poly(qrt_scaled, p), data = GDPPC, tau = 0.5)
  aic <- AIC.rq(fit)
  list(fit = fit, aic = aic, p = p)
})

# Select the model with the minimum AIC
best_model <- fit_models[[which.min(sapply(fit_models, function(m) m$aic))]]
best_p <- best_model$p
fit <- best_model$fit
cat("Selected polynomial degree (p) based on AIC:", best_p, "\n")

# Extract coefficients and residuals from the best model
beta_hat <- coef(fit)
residuals <- resid(fit)

# Estimate f(0) from residuals using kernel density estimation
density_est <- density(residuals, bw = "nrd0")
f0_sq <- (approx(density_est$x, density_est$y, xout = 0)$y)^2

# Function to compute the inverse Hilbert matrix for a given degree
H_inv <- function(p) {
  H <- matrix(1 / (outer(1:(p + 1), 1:(p + 1), `+`) - 1), nrow = p + 1)
  solve(H)
}
H_inv_p <- H_inv(best_p)

# Predict future periods and calculate confidence intervals
forecast_periods <- 5
predictions <- numeric(forecast_periods)
conf_intervals <- matrix(NA, nrow = forecast_periods, ncol = 2)

for (k in 1:forecast_periods) {
  T_plus_k <- max(GDPPC$qrt) + k
  T_plus_k_scaled <- (T_plus_k - mean(GDPPC$qrt)) / sd(GDPPC$qrt)
  T_coeffs <- T_plus_k_scaled^(0:best_p)
  y_pred_poly <- sum(beta_hat * T_coeffs)
  
  # Prediction variance calculation
  pred_var <- sum((T_coeffs^2) * diag(H_inv_p) / (f0_sq * nrow(GDPPC))) +
    2 * sum(outer(T_coeffs, T_coeffs) * H_inv_p) / (f0_sq * nrow(GDPPC))
  
  # 95% confidence interval
  conf_interval <- qnorm(0.975) * sqrt(pred_var)
  predictions[k] <- y_pred_poly
  conf_intervals[k, ] <- c(y_pred_poly - conf_interval, y_pred_poly + conf_interval)
}

# Display predictions and intervals
predictions
conf_intervals
