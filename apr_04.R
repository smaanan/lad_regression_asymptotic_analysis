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
# 4. Create Simplified Plot (Last Two Months)
# -------------------------------

# Subset data for the last two months
end_date <- max(newdata$Date)
start_date <- end_date %m-% months(12)
mask <- newdata$Date >= start_date

plot_dates <- newdata$Date[mask]
plot_obs <- newdata$Daily_Load[mask]
plot_fit <- y_fit_full[mask]

# Compute y-range for the plot (observations + fitted line)
y_range <- range(c(plot_obs, plot_fit), na.rm = TRUE)

# Create the plot in base R
png("full_model_fit_plot_last2m.png", width = 900, height = 600, res = 120)
plot(plot_dates, plot_obs, 
     pch = 16, col = "grey50", cex = 0.7,
     xlab = "Date", ylab = "Daily Load (MW)",
     main = "Quantile Regression Fit (τ = 0.95) for Spain Electricity Demand",
     ylim = y_range)

# Add the fitted line (including seasonal effects)
lines(plot_dates, plot_fit, col = "darkorange", lwd = 2)

grid()
legend("bottomright", 
       legend = c("Observations", "Fitted Line"),
       col = c("grey50", "darkorange"), 
       pch = c(16, NA), 
       lty = c(NA, 1),
       lwd = c(NA, 2),
       bg = "white")
dev.off()
