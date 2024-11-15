# Load necessary libraries
library(quantreg)
library(MASS)
library(dplyr)
library(fredr)

# Set API key for FRED and download A939RX0Q048SBEA series data
fredr_set_key("810f2834f1b9b1d78f69693cc6507dcc")
GDPPC <- fredr(series_id = "QUSR628BIS")

# Data preparation: use an unscaled time variable `qrt` for regression
GDPPC <- GDPPC %>%
  mutate(qrt = 1:n()) %>%
  rename(series_value = value)

# Set maximum polynomial degree to consider
max_p <- 4

# Fit LAD model and calculate AIC for polynomial degree p = 1
fit_models <- lapply(1:max_p, function(p) {
  fit <- rq(series_value ~ qrt, data = GDPPC, tau = 0.5, method = "fn")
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

# Calculate V_T based on the unscaled `qrt` variable
V_T <- sqrt(sum((1 + GDPPC$qrt)^2))

# Predict future periods and calculate confidence intervals
forecast_periods <- 5
predictions <- numeric(forecast_periods)
conf_intervals <- matrix(NA, nrow = forecast_periods, ncol = 2)

for (k in 1:forecast_periods) {
  T_plus_k <- max(GDPPC$qrt) + k
  T_coeffs <- T_plus_k^(0:best_p)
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



# Create the plot
plot(
  GDPPC$qrt, GDPPC$series_value,
  type = "l", col = "blue", lwd = 2,
  xlab = "Quarter", ylab = "Index (2010=100)",
  main = "Real Residential Property Prices for United States"
)

# Add predictions
points(
  max(GDPPC$qrt) + 1:forecast_periods, predictions,
  col = "red", pch = 19
)

# Add confidence intervals
arrows(
  x0 = max(GDPPC$qrt) + 1:forecast_periods, 
  y0 = conf_intervals[, 1], 
  x1 = max(GDPPC$qrt) + 1:forecast_periods, 
  y1 = conf_intervals[, 2], 
  angle = 90, code = 3, length = 0.1, col = "darkgreen"
)

# Save the plot to a file
dev.copy(png, filename = "GDP_Per_Capita_Predictions.png")
dev.off()









# Restrict data to recent quarters (e.g., last 50 observations)
recent_data <- GDPPC %>% tail(50)

# Refit the LAD model to recent data
fit_recent <- rq(series_value ~ qrt, data = recent_data, tau = 0.5, method = "fn")

# Predictions and confidence intervals
beta_hat_recent <- coef(fit_recent)
residuals_recent <- resid(fit_recent)
density_est_recent <- density(residuals_recent, bw = "nrd0")
f0_sq_recent <- (approx(density_est_recent$x, density_est_recent$y, xout = 0)$y)^2

# Update predictions
for (k in 1:forecast_periods) {
  T_plus_k <- max(recent_data$qrt) + k
  T_coeffs <- T_plus_k^(0:best_p)
  y_pred_poly <- sum(beta_hat_recent * T_coeffs)
  
  pred_var <- sum((T_coeffs^2) * diag(H_inv_p)) / (4 * f0_sq_recent * V_T^2) +
    2 * sum(outer(T_coeffs, T_coeffs) * H_inv_p) / (4 * f0_sq_recent * V_T^2)
  
  conf_interval <- qnorm(0.975) * sqrt(pred_var)
  predictions[k] <- y_pred_poly
  conf_intervals[k, ] <- c(y_pred_poly - conf_interval, y_pred_poly + conf_interval)
}

# Plot the updated predictions
plot(recent_data$qrt, recent_data$series_value, type = "l", col = "blue", xlab = "Quarter", ylab = "Value")
points(max(recent_data$qrt) + 1:forecast_periods, predictions, col = "red", pch = 19)
arrows(max(recent_data$qrt) + 1:forecast_periods, conf_intervals[, 1], max(recent_data$qrt) + 1:forecast_periods, conf_intervals[, 2], angle = 90, code = 3, length = 0.1, col = "darkgreen")
