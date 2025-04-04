# Load required packages
library(dplyr)
library(quantreg)
library(pracma)      # For hilb()
library(forecast)    # For fourier()
library(lubridate)

# -------------------------------
# 1. Data Preparation and Model Fitting
# -------------------------------
# (Assuming spain_daily is already prepared and spain_model is already fitted)
# spain_daily is assumed to have at least the columns: Date, Daily_Load.
# newdata is constructed by adding t, t_sq, and seasonal Fourier terms.

# Compute Fourier terms for seasonal effects
weekly_fourier <- forecast::fourier(ts(spain_daily$Daily_Load, frequency = 7), K = 1)
yearly_fourier <- forecast::fourier(ts(spain_daily$Daily_Load, frequency = 365.25), K = 2)

# Add Fourier terms to newdata
newdata <- spain_daily %>%
  mutate(
    t = row_number(),
    t_sq = t^2
  ) %>%
  bind_cols(as.data.frame(weekly_fourier), as.data.frame(yearly_fourier))

# -------------------------------
# 2. Compute Full-Model Predictions and Noise-Specific CIs
# -------------------------------
# Create the design matrix for the full model
X_full <- model.matrix(formula(spain_model), data = newdata)
beta_hat <- coef(spain_model)
# Full predictions (including seasonal effects)
y_fit_full <- as.numeric(X_full %*% beta_hat)

# Separate the polynomial part (columns 1:3) and seasonal part (columns 4:9)
X_poly <- X_full[, 1:3]
X_seasonal <- X_full[, -(1:3)]
beta_poly <- beta_hat[1:3]
beta_seasonal <- beta_hat[-(1:3)]
seasonal_pred <- as.numeric(X_seasonal %*% beta_seasonal)

# -------------------------------
# Compute Noise-Specific Hilbert-Based CIs for the Polynomial Part
# -------------------------------
n <- nrow(spain_daily)
scaling_factors <- c(n^(1/2), n^(3/2), n^(5/2))
H3 <- hilb(3)
H3_inv <- solve(H3)
tau_val <- 0.95

# Define noise-specific densities at τ = 0.95
noise_params <- list(
  Laplace  = list(f0 = 1/2, name = "Laplace"),
  Gaussian = list(f0 = dnorm(qnorm(tau_val)), name = "Gaussian"),
  Cauchy   = list(f0 = dcauchy(qcauchy(tau_val)), name = "Cauchy")
)

noise_predictions <- list()
for(np in noise_params) {
  omega2 <- (tau_val * (1 - tau_val)) / (np$f0^2)
  Sigma_poly <- omega2 * diag(1/scaling_factors) %*% H3_inv %*% diag(1/scaling_factors)
  pred_var_poly <- diag(X_poly %*% Sigma_poly %*% t(X_poly))
  se_poly <- sqrt(pred_var_poly)
  
  lower_poly <- as.numeric(X_poly %*% beta_poly) - 1.96 * se_poly
  upper_poly <- as.numeric(X_poly %*% beta_poly) + 1.96 * se_poly
  
  lower_full <- lower_poly + seasonal_pred
  upper_full <- upper_poly + seasonal_pred
  
  noise_predictions[[np$name]] <- list(
    lower_full = lower_full,
    upper_full = upper_full,
    name = np$name
  )
}

# -------------------------------
# 4. Create Plot in Base R (Last Two Months) with adjusted ylim
# -------------------------------

# Subset data for the last two months
end_date <- max(newdata$Date)
start_date <- end_date %m-% months(2)
mask <- newdata$Date >= start_date

plot_dates <- newdata$Date[mask]
plot_obs <- newdata$Daily_Load[mask]
plot_fit <- y_fit_full[mask]

# Subset noise-specific predictions for the last two months
noise_plot <- lapply(noise_predictions, function(np) {
  list(lower = np$lower_full[mask],
       upper = np$upper_full[mask],
       name = np$name)
})

# Compute overall y-range for the plot: observations, fitted line, and all CI bounds
all_values <- c(plot_obs, plot_fit)
for(np in noise_plot) {
  all_values <- c(all_values, np$lower, np$upper)
}
y_range <- range(all_values, na.rm = TRUE)

# Define colors and line types for each noise type
cols <- c("Laplace" = "blue", "Gaussian" = "darkgreen", "Cauchy" = "red")
ltys <- c("Laplace" = 2, "Gaussian" = 3, "Cauchy" = 4)

# Create the plot in base R
png("full_model_noise_specific_CI_plot_last2m.png", width = 900, height = 600, res = 120)
# par(mar = c(5, 8, 4, 2))
plot(plot_dates, plot_obs, 
     pch = 16, col = "grey50", cex = 0.7,
     xlab = "Date", ylab = "Daily Load",
     main = "Quantile Regression Fit (τ = 0.95) with Noise-Specific CIs",
     ylim = y_range)
# Add the full fitted line (including seasonal effects)
lines(plot_dates, plot_fit, col = "darkorange", lwd = 2)
# Add noise-specific confidence intervals
for(name in names(noise_plot)) {
  np_pred <- noise_plot[[name]]
  lines(plot_dates, np_pred$lower, col = cols[name], lty = ltys[name], lwd = 2)
  lines(plot_dates, np_pred$upper, col = cols[name], lty = ltys[name], lwd = 2)
}
grid()
# Add legend
legend("bottomright", legend = c("Observations", "Fitted line", names(noise_plot)),
       col = c("grey50", "darkorange", cols), 
       pch = c(16, NA, NA, NA), 
       lty = c(NA, 1, ltys),
       lwd = c(NA, 2, rep(2, length(noise_plot))),
       bg = "white")
dev.off()
