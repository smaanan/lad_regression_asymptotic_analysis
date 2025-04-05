# ------------------------------------------------------------
# Combined R Script for Quantile Regression Applications
# ------------------------------------------------------------

# 1. Load required packages
library(dplyr)
library(lubridate)
library(forecast)
library(quantreg)
library(ggplot2)
library(pracma)     # For Hilbert matrix operations
library(jmuOutlier)

# ------------------------------------------------------------
# 2. Data Preprocessing
# ------------------------------------------------------------
# Assuming you have hourly data files (e.g., hourly_load_22, hourly_load_23, hourly_load_24)
process_hourly_data <- function(data) {
  data %>%
    mutate(DateTime = dmy_hm(DateUTC, tz = "UTC")) %>%
    select(CountryCode, DateTime, Value) %>%
    filter(CountryCode == "ES")  # Keep only Spain data
}

combined_data <- bind_rows(
  process_hourly_data(hourly_load_22),
  process_hourly_data(hourly_load_23),
  process_hourly_data(hourly_load_24)
) %>% arrange(DateTime)

# ------------------------------------------------------------
# 3. Create Daily Data
# ------------------------------------------------------------
create_daily_data <- function(country_data) {
  country_data %>%
    mutate(Date = as.Date(DateTime)) %>%
    group_by(Date) %>%
    summarise(Daily_Load = mean(Value), .groups = "drop") %>%
    arrange(Date)
}

spain_daily <- combined_data %>% create_daily_data()

# ------------------------------------------------------------
# 4. Time Series Decomposition (Optional Plot)
# ------------------------------------------------------------
decompose_daily <- function(daily_data) {
  msts_data <- msts(daily_data$Daily_Load, seasonal.periods = c(7, 365.25))
  mstl(msts_data)
}

spain_decomp <- decompose_daily(spain_daily)
png("series_decomposition.png", width = 900, height = 600, res = 120)
autoplot(spain_decomp) + 
  ggtitle("Spain Daily Load Decomposition") + 
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_x_continuous(breaks=1:4, labels=2022:2025)
dev.off()

# ------------------------------------------------------------
# 5. Quantile Regression Model Fitting with Seasonal Fourier Terms
# ------------------------------------------------------------
fit_qr_model <- function(daily_data, tau_val = 0.95) {
  daily_data %>%
    mutate(
      t = row_number(),
      t_sq = t^2,
      weekly_fourier = forecast::fourier(ts(Daily_Load, frequency = 7), K = 1),
      yearly_fourier = forecast::fourier(ts(Daily_Load, frequency = 365.25), K = 2)
    ) %>%
    rq(Daily_Load ~ t + I(t^2) + weekly_fourier + yearly_fourier,
       data = ., tau = tau_val)
}

# Fit model for Spain; you can change tau (e.g., 0.95 for high quantiles or 0.05 for low quantiles)
spain_model <- fit_qr_model(spain_daily, tau_val = 0.95)

# ------------------------------------------------------------
# 6. Turning Point Calculation (For polynomial part only)
# ------------------------------------------------------------
calculate_turning_point <- function(model, daily_data) {
  beta1 <- coef(model)["t"]
  beta2 <- coef(model)["I(t^2)"]
  
  turning_day <- round(-beta1 / (2 * beta2))
  turning_date <- daily_data$Date[turning_day]
  
  list(
    turning_day = turning_day,
    turning_date = turning_date,
    formula = paste0("t = -β1/(2β2) = -", round(beta1, 2), "/(2*", round(beta2, 4), ")")
  )
}

turning_point <- calculate_turning_point(spain_model, spain_daily)
cat("Turning point calculation:\n")
cat(turning_point$formula, "\n")
cat("Estimated turning point at day", turning_point$turning_day, "\n")
cat("Corresponding date:", as.character(turning_point$turning_date), "\n")

# Display model summary
summary(spain_model)

# ------------------------------------------------------------
# 7. Compute Hilbert-Based Confidence Intervals for the Polynomial Coefficients
# ------------------------------------------------------------
compute_hilbert_cis <- function(model, data, tau = 0.95) {
  # Extract polynomial coefficients: (Intercept), t, and t^2
  beta_poly <- coef(model)[c("(Intercept)", "t", "I(t^2)")]
  
  n <- nrow(data)
  # Scaling matrix Δ_n = diag(n^(1/2), n^(3/2), n^(5/2))
  scaling_factors <- c(n^(1/2), n^(3/2), n^(5/2))
  
  H3 <- hilb(3)  # 3x3 Hilbert matrix
  H3_inv <- solve(H3)
  
  # Define noise-specific density at the quantile tau for common distributions.
  noise_params <- list(
    Laplace  = list(f0 = (1/2) * exp(-abs(qlaplace(tau))), name = "Laplace"),
    Gaussian = list(f0 = dnorm(qnorm(tau)), name = "Gaussian"),
    Cauchy   = list(f0 = dcauchy(qcauchy(tau)), name = "Cauchy")
  )
  
  results <- lapply(noise_params, function(np) {
    # Asymptotic variance factor: ω² = τ(1-τ)/f₀²
    omega2 <- (tau * (1 - tau)) / (np$f0^2)
    Sigma <- omega2 * diag(1 / scaling_factors) %*% H3_inv %*% diag(1 / scaling_factors)
    se <- sqrt(diag(Sigma))
    data.frame(
      Parameter = c("Intercept", "t", "t^2"),
      Estimate = beta_poly,
      CI_Lower = beta_poly - 1.96 * se,
      CI_Upper = beta_poly + 1.96 * se,
      Noise = np$name
    )
  }) %>% bind_rows()
  
  return(results)
}

hilbert_results <- compute_hilbert_cis(spain_model, spain_daily, tau = 0.95)
print(hilbert_results)

# ------------------------------------------------------------
# 8. Full-Model Predictions and Plotting (Last Two Months)
# ------------------------------------------------------------
# Prepare new data with Fourier terms for seasonal effects
weekly_fourier <- forecast::fourier(ts(spain_daily$Daily_Load, frequency = 7), K = 1)
yearly_fourier <- forecast::fourier(ts(spain_daily$Daily_Load, frequency = 365.25), K = 2)

newdata <- spain_daily %>%
  mutate(
    t = row_number(),
    t_sq = t^2
  ) %>%
  bind_cols(as.data.frame(weekly_fourier), as.data.frame(yearly_fourier))

X_full <- model.matrix(formula(spain_model), data = newdata)
beta_hat <- coef(spain_model)
y_fit_full <- as.numeric(X_full %*% beta_hat)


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

# End of script
