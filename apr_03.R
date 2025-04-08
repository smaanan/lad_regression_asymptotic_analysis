# ------------------------------------------------------------
# Combined R Script for Quantile Regression Applications
# ------------------------------------------------------------

library(dplyr)
library(lubridate)
library(forecast)
library(quantreg)
library(ggplot2)
library(pracma)
library(jmuOutlier)

# ------------------------------------------------------------
# 1. Data Preprocessing
# ------------------------------------------------------------

process_hourly_data <- function(data) {
  data %>%
    mutate(DateTime = dmy_hm(DateUTC, tz = "UTC")) %>%
    select(CountryCode, DateTime, Value) %>%
    filter(CountryCode == "ES")
}

combined_data <- bind_rows(
  process_hourly_data(hourly_load_22),
  process_hourly_data(hourly_load_23),
  process_hourly_data(hourly_load_24)
) %>% arrange(DateTime)

# ------------------------------------------------------------
# 2. Create Daily Data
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
# 3. Time Series Decomposition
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
  scale_x_continuous(breaks = 1:4, labels = 2022:2025)
dev.off()

# ------------------------------------------------------------
# 4. Quantile Regression Model Fitting
# ------------------------------------------------------------

fit_qr_model <- function(daily_data, tau_val = 0.95) {
  daily_data <- daily_data %>%
    mutate(t = row_number(), t_sq = t^2)
  
  weekly_fourier <- forecast::fourier(ts(daily_data$Daily_Load, frequency = 7), K = 1)
  yearly_fourier <- forecast::fourier(ts(daily_data$Daily_Load, frequency = 365.25), K = 2)
  
  fourier_terms <- cbind(weekly_fourier, yearly_fourier)
  colnames(fourier_terms) <- c("weekly_sin", "weekly_cos", 
                               "yearly_sin1", "yearly_cos1", 
                               "yearly_sin2", "yearly_cos2")
  
  fourier_residuals <- apply(fourier_terms, 2, function(col) {
    lm(col ~ t + t_sq, data = daily_data)$residuals
  })
  
  daily_data <- cbind(daily_data, fourier_residuals)
  
  model_formula <- as.formula(paste("Daily_Load ~ t + t_sq +", paste(colnames(fourier_residuals), collapse = " + ")))
  rq(model_formula, data = daily_data, tau = tau_val)
}

spain_model <- fit_qr_model(spain_daily, tau_val = 0.95)

# ------------------------------------------------------------
# 5. Turning Point Calculation
# ------------------------------------------------------------

calculate_turning_point <- function(model, daily_data) {
  beta1 <- coef(model)["t"]
  beta2 <- coef(model)["t_sq"]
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

summary(spain_model)

# ------------------------------------------------------------
# 6. Hilbert-Based Confidence Intervals
# ------------------------------------------------------------

compute_hilbert_cis <- function(model, data, tau = 0.95) {
  beta_poly <- coef(model)[c("(Intercept)", "t", "t_sq")]
  n <- nrow(data)
  scaling_factors <- c(n^(1/2), n^(3/2), n^(5/2))
  
  H3 <- hilb(3)
  H3_inv <- solve(H3)
  
  noise_params <- list(
    Laplace  = list(f0 = (1/2) * exp(-abs(qlaplace(tau))), name = "Laplace"),
    Gaussian = list(f0 = dnorm(qnorm(tau)), name = "Gaussian"),
    Cauchy   = list(f0 = dcauchy(qcauchy(tau)), name = "Cauchy")
  )
  
  results <- lapply(noise_params, function(np) {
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
# 7. Prediction and Plotting
# ------------------------------------------------------------

newdata <- spain_daily %>%
  mutate(t = row_number(), t_sq = t^2)

weekly_fourier_new <- forecast::fourier(ts(newdata$Daily_Load, frequency = 7), K = 1)
yearly_fourier_new <- forecast::fourier(ts(newdata$Daily_Load, frequency = 365.25), K = 2)
fourier_terms_new <- cbind(weekly_fourier_new, yearly_fourier_new)
colnames(fourier_terms_new) <- c("weekly_sin", "weekly_cos", 
                                 "yearly_sin1", "yearly_cos1", 
                                 "yearly_sin2", "yearly_cos2")

fourier_residuals_new <- apply(fourier_terms_new, 2, function(col) {
  lm(col ~ t + t_sq, data = newdata)$residuals
})

newdata <- cbind(newdata, fourier_residuals_new)

X_full <- model.matrix(formula(spain_model), data = newdata)
beta_hat <- coef(spain_model)
y_fit_full <- as.numeric(X_full %*% beta_hat)

end_date <- max(newdata$Date)
start_date <- end_date %m-% months(12)
mask <- newdata$Date >= start_date

plot_dates <- newdata$Date[mask]
plot_obs <- newdata$Daily_Load[mask]
plot_fit <- y_fit_full[mask]

y_range <- range(c(plot_obs, plot_fit), na.rm = TRUE)

# png("full_model_fit_plot_last2m.png", width = 900, height = 600, res = 120)
# plot(plot_dates, plot_obs, 
#      pch = 16, col = "grey50", cex = 0.7,
#      xlab = "Date", ylab = "Daily Load (MW)",
#      main = "Quantile Regression Fit (τ = 0.95) for Spain Electricity Demand",
#      ylim = y_range)
# lines(plot_dates, plot_fit, col = "darkorange", lwd = 2)
# grid()
# legend("bottomright", 
#        legend = c("Observations", "Fitted Line"),
#        col = c("grey50", "darkorange"), 
#        pch = c(16, NA), 
#        lty = c(NA, 1),
#        lwd = c(NA, 2),
#        bg = "white")
# dev.off()


png("full_model_fit_plot_last2m.png", width = 900, height = 600, res = 120)
plot(plot_dates, plot_obs, type = "l", col = "grey", lwd = 2,
     xlab = "Date", ylab = "Daily Load (MW)",
     main = "Quantile Regression Fit (τ = 0.95) for Spain Electricity Demand",
     ylim = y_range)
lines(plot_dates, plot_fit, col = "red", lwd = 2)
grid()
legend("bottomright", 
       legend = c("Observed", "Fitted Line"),
       col = c("grey", "red"), 
       lty = c(1, 1), 
       lwd = c(2, 2),
       bg = "white")
dev.off()
