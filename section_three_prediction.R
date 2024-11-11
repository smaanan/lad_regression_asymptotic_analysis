# Load libraries
library(quantreg)
library(forecast)

# Load temperature anomaly data (use appropriate file if needed)
# TempAnom <- read.csv("TempAnom.csv")

# Define the maximum polynomial degree and AR model
max_poly_order <- 4
TempAnom$Year_Centered <- TempAnom$Year - mean(TempAnom$Year)  # Center Year for numerical stability

# Fit polynomial regression models
poly_models <- lapply(1:max_poly_order, function(p) {
  rq(Anomaly ~ poly(Year_Centered, p, raw = TRUE), data = TempAnom)
})
names(poly_models) <- paste0("Poly_Order_", 1:max_poly_order)

# Fit AR model using AIC-based order selection
ar_model <- auto.arima(TempAnom$Anomaly, max.p = 4, stationary = TRUE)

# Predict y_{T+1}* using polynomial models and AR model
T_plus_1 <- max(TempAnom$Year_Centered) + 1
poly_predictions <- sapply(1:max_poly_order, function(p) {
  predict(poly_models[[p]], newdata = data.frame(Year_Centered = T_plus_1))
})

# Obtain AR forecast for y_{T+1}
ar_forecast <- forecast(ar_model, h = 1)$mean

# Calculate variance for polynomial prediction interval
H_inv <- function(p) {
  Hilbert <- matrix(1 / (outer(1:(p + 1), 1:(p + 1), `+`) - 1), nrow = p + 1)
  solve(Hilbert)
}

f0_sq <- 1 / (4 * density(TempAnom$Anomaly)$y[1]^2)  # Approximation for f(0) based on density

# Compute prediction intervals for each polynomial degree
poly_prediction_intervals <- sapply(1:max_poly_order, function(p) {
  H_inv_p <- H_inv(p)
  beta_var <- diag(H_inv_p) / (f0_sq * nrow(TempAnom))
  T_coeffs <- (T_plus_1)^(0:p)
  pred_var <- sum((T_coeffs^2) * beta_var) + 2 * sum(outer(T_coeffs, T_coeffs) * H_inv_p)
  conf_interval <- qnorm(0.975) * sqrt(pred_var)
  c(poly_predictions[p] - conf_interval, poly_predictions[p] + conf_interval)
})

# Print prediction intervals for polynomial models and AR model forecast
poly_prediction_intervals
ar_forecast
