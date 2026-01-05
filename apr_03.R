# ------------------------------------------------------------
# Spain Peak Demand – Unified Quantile Regression Script
# τ = 0.95
# ------------------------------------------------------------

library(dplyr)
library(lubridate)
library(forecast)
library(quantreg)
library(ggplot2)
library(pracma)
library(jmuOutlier)
library(KernSmooth)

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
# 2. Daily Aggregation
# ------------------------------------------------------------

create_daily_data <- function(country_data) {
  country_data %>%
    mutate(Date = as.Date(DateTime)) %>%
    group_by(Date) %>%
    summarise(Daily_Load = mean(Value), .groups = "drop") %>%
    arrange(Date)
}

spain_daily <- create_daily_data(combined_data)

# ------------------------------------------------------------
# 2b. Time Series Decomposition (New)
# ------------------------------------------------------------

library(stR)

# Build multi-seasonal time series: weekly + annual
msts_spain <- msts(
  spain_daily$Daily_Load,
  seasonal.periods = c(7, 365.25),
  start = c(2022, 1)
)

fit_decomp <- AutoSTR(msts_spain)

# EPS decomposition plot
setEPS()
postscript("series_decomposition.eps", width = 9, height = 6)

plot(
  components(fit_decomp),
  nc = 1,
  xaxt = "n",
  xaxs = "r",
  yax.flip = TRUE,
  main = "Spain Daily Load Decomposition"
)

axis(
  side = 1,
  at = 2022:2025,
  line = 1.1
)

dev.off()


# ------------------------------------------------------------
# 3. Fourier + Polynomial Quantile Regression (τ = 0.95)
# ------------------------------------------------------------

fit_qr_model <- function(daily_data, tau_val = 0.95) {
  daily_data <- daily_data %>% mutate(t = row_number(), t_sq = t^2)
  
  weekly_fourier  <- forecast::fourier(ts(daily_data$Daily_Load, frequency = 7), K = 1)
  yearly_fourier  <- forecast::fourier(ts(daily_data$Daily_Load, frequency = 365.25), K = 2)
  
  fourier_terms <- cbind(weekly_fourier, yearly_fourier)
  colnames(fourier_terms) <- c(
    "weekly_sin", "weekly_cos",
    "yearly_sin1", "yearly_cos1",
    "yearly_sin2", "yearly_cos2"
  )
  
  # Orthogonalization of Fourier terms against t, t^2
  fourier_residuals <- apply(fourier_terms, 2, function(col) {
    lm(col ~ t + t_sq, data = daily_data)$residuals
  })
  
  daily_data <- cbind(daily_data, fourier_residuals)
  
  model_formula <- as.formula(
    paste("Daily_Load ~ t + t_sq +", paste(colnames(fourier_residuals), collapse = " + "))
  )
  
  rq(model_formula, data = daily_data, tau = tau_val)
}

spain_model <- fit_qr_model(spain_daily, tau_val = 0.95)

# ------------------------------------------------------------
# 4. Turning Point
# ------------------------------------------------------------

calculate_turning_point <- function(model, daily_data) {
  beta1 <- coef(model)["t"]
  beta2 <- coef(model)["t_sq"]
  turning_day <- round(-beta1 / (2 * beta2))
  
  list(
    turning_day = turning_day,
    turning_date = daily_data$Date[turning_day]
  )
}

turning_point <- calculate_turning_point(spain_model, spain_daily)

# ------------------------------------------------------------
# 5. Hilbert-Based CIs (Laplace, Gaussian, Cauchy)
# ------------------------------------------------------------

compute_hilbert_cis <- function(model, data, tau = 0.95) {
  beta_poly <- coef(model)[c("(Intercept)", "t", "t_sq")]
  n <- nrow(data)
  
  scaling_factors <- c(n^(1/2), n^(3/2), n^(5/2))
  H3_inv <- solve(hilb(3))
  
  noise_params <- list(
    Laplace  = list(f0 = (1/2) * exp(-abs(qlaplace(tau))), name = "Laplace"),
    Gaussian = list(f0 = dnorm(qnorm(tau)), name = "Gaussian"),
    Cauchy   = list(f0 = dcauchy(qcauchy(tau)), name = "Cauchy")
  )
  
  results <- lapply(noise_params, function(np) {
    omega2 <- (tau * (1 - tau)) / (np$f0^2)
    Sigma <- omega2 * diag(1/scaling_factors) %*% H3_inv %*% diag(1/scaling_factors)
    se <- sqrt(diag(Sigma))
    data.frame(
      Parameter = c("Intercept", "t", "t^2"),
      Estimate = beta_poly,
      CI_Lower = beta_poly - 1.96 * se,
      CI_Upper = beta_poly + 1.96 * se,
      Noise = np$name
    )
  }) %>% bind_rows()
  
  results
}

hilbert_results <- compute_hilbert_cis(spain_model, spain_daily, tau = 0.95)
print(hilbert_results)

# ------------------------------------------------------------
# 6. Kernel-Based CIs (Distribution-Free)
# ------------------------------------------------------------

compute_kernel_cis <- function(model, data, tau = 0.95) {
  beta_poly <- coef(model)[c("(Intercept)", "t", "t_sq")]
  n <- nrow(data)
  
  residuals <- resid(model)
  h <- bw.SJ(residuals)
  kde <- bkde(residuals, bandwidth = h, kernel = "normal")
  f0_est <- approx(kde$x, kde$y, xout = 0)$y
  
  if (is.na(f0_est) || f0_est < 1e-10)
    f0_est <- 1/(n * h)
  
  H3_inv <- solve(hilb(3))
  scaling_factors <- c(n^(1/2), n^(3/2), n^(5/2))
  
  omega2 <- (tau * (1 - tau)) / (f0_est^2)
  Sigma <- omega2 * diag(1/scaling_factors) %*% H3_inv %*% diag(1/scaling_factors)
  
  se <- sqrt(diag(Sigma))
  
  data.frame(
    Parameter = c("Intercept", "t", "t^2"),
    Estimate = beta_poly,
    CI_Lower = beta_poly - 1.96 * se,
    CI_Upper = beta_poly + 1.96 * se,
    Method = "Kernel"
  )
}

kernel_results <- compute_kernel_cis(spain_model, spain_daily, tau = 0.95)
print(kernel_results)

# ------------------------------------------------------------
# 7. Plot (Original Only)
# ------------------------------------------------------------

newdata <- spain_daily %>% mutate(t = row_number(), t_sq = t^2)
fourier_week <- forecast::fourier(ts(newdata$Daily_Load, frequency=7), K=1)
fourier_year <- forecast::fourier(ts(newdata$Daily_Load, frequency=365.25), K=2)

fourier_terms_new <- cbind(fourier_week, fourier_year)
colnames(fourier_terms_new) <- c(
  "weekly_sin", "weekly_cos",
  "yearly_sin1", "yearly_cos1",
  "yearly_sin2", "yearly_cos2"
)

fourier_res <- apply(fourier_terms_new, 2, function(col) {
  lm(col ~ t + t_sq, data = newdata)$residuals
})

# fourier_res <- apply(cbind(fourier_week, fourier_year), 2, function(col) {
#   lm(col ~ t + t_sq, data = newdata)$residuals
# })

newdata <- cbind(newdata, fourier_res)
X_full <- model.matrix(formula(spain_model), data = newdata)
beta_hat <- coef(spain_model)
y_fit_full <- as.numeric(X_full %*% beta_hat)

end_date <- max(newdata$Date)
start_date <- end_date %m-% months(12)
mask <- newdata$Date >= start_date

plot_dates <- newdata$Date[mask]
plot_obs   <- newdata$Daily_Load[mask]
plot_fit   <- y_fit_full[mask]

# Calculate appropriate y-axis limits
y_min <- min(plot_obs, plot_fit) * 0.99  # Add small margin
y_max <- max(plot_obs, plot_fit) * 1.01  # Add small margin

# Create EPS plot
setEPS()
postscript("full_model_fit_plot_last12m.eps", width = 7.5, height = 5)

# Base plot with proper y-axis limits
plot(plot_dates, plot_obs, type = "l", col = "grey", lwd = 2,
     xlab = "Date", ylab = "Daily Load (MW)",
     main = expression(paste("Quantile Regression Fit (", tau, " = 0.95): Spain Electricity Demand")),
     ylim = c(y_min, y_max),  # Explicit limits to prevent cutoff
     cex.lab = 1.2, cex.main = 1.3)

# Add grid lines
grid(col = "lightgray", lty = "dotted")

# Redraw the observed line on top of grid
lines(plot_dates, plot_obs, col = "grey", lwd = 2)

# Add fitted line
lines(plot_dates, plot_fit, col = "red", lwd = 3)

# Legend
legend("bottomright",
       legend = c("Observed Daily Load", expression(paste("Fitted (", tau, " = 0.95)"))),
       col = c("grey", "red"),
       lty = c(1, 1), 
       lwd = c(2, 3), 
       bg = "white",
       cex = 1.1)

dev.off()



# Jan 5, 2026 : n_1 and n_2 code

# ------------------------------------------------------------
# Compute n1 and n2 boundaries for Electricity Demand Application
# Using the same parameters as temperature example
# ------------------------------------------------------------

# First, let's compute the kernel-based f(0) estimate for τ=0.95
# (This is already computed in your script, but let's extract it)

# From your compute_kernel_cis function, we can get f0_est:
compute_f0_est <- function(model, tau = 0.95) {
  residuals <- resid(model)
  h <- bw.SJ(residuals)
  kde <- bkde(residuals, bandwidth = h, kernel = "normal")
  f0_est <- approx(kde$x, kde$y, xout = 0)$y
  
  if (is.na(f0_est) || f0_est < 1e-10) {
    n <- length(residuals)
    f0_est <- 1/(n * h)
  }
  
  return(f0_est)
}

# Get f0_est for electricity model
f0_est_elec <- compute_f0_est(spain_model, tau = 0.95)

# Compute sigma_0 for intercept (j=0)
# For τ=0.95, τ(1-τ) = 0.95 * 0.05 = 0.0475
# H_inv[1,1] = 9 (for 3x3 Hilbert matrix inverse)
tau <- 0.95
H3_inv <- solve(hilb(3))  # 3x3 Hilbert inverse
sigma_0_elec <- sqrt((tau * (1 - tau)) / (f0_est_elec^2) * H3_inv[1, 1])

# Alternatively, you can compute from kernel results:
n_elec <- nrow(spain_daily)
# Get standard error for intercept from kernel_results
se_intercept <- (kernel_results$CI_Upper[1] - kernel_results$Estimate[1]) / (2 * 1.96)
# sigma_0 = sqrt(n) * se
sigma_0_elec_alt <- sqrt(n_elec) * se_intercept

# Check both methods give similar results
cat(sprintf("Method 1 (from f0_est): sigma_0 = %.4f\n", sigma_0_elec))
cat(sprintf("Method 2 (from kernel CI): sigma_0 = %.4f\n", sigma_0_elec_alt))

# Use the average or choose one
sigma_0 <- mean(c(sigma_0_elec, sigma_0_elec_alt))

# Compute critical value
critical_value <- 1.96 * sigma_0

# Set calibration parameters (same as temperature example)
eta <- 0.01
delta1 <- 0.98
delta2 <- 1.1

# Compute boundaries
n1 <- exp((1 - delta1)/eta * log(critical_value))
n2 <- exp((delta2 - 1)/eta * log(critical_value))

# Display results
cat("\n============================================\n")
cat("Electricity Demand Application (τ=0.95)\n")
cat("============================================\n")
cat(sprintf("Sample size (n): %d\n", n_elec))
cat(sprintf("Estimated f(0): %.4f\n", f0_est_elec))
cat(sprintf("Sigma_0 for intercept: %.4f\n", sigma_0))
cat(sprintf("Critical value (1.96*sigma_0): %.4f\n", critical_value))
cat(sprintf("n1 boundary: %.2f\n", n1))
cat(sprintf("n2 boundary: %.2f\n", n2))
cat("\nRegime classification:\n")
if (n_elec < n1) {
  cat(sprintf("  n=%d < n1=%.2f → SMALL-SAMPLE REGIME\n", n_elec, n1))
} else if (n_elec >= n1 & n_elec <= n2) {
  cat(sprintf("  n1=%.2f ≤ n=%d ≤ n2=%.2f → MODERATE-SAMPLE REGIME\n", n1, n_elec, n2))
} else {
  cat(sprintf("  n=%d > n2=%.2f → LARGE-SAMPLE REGIME\n", n_elec, n2))
}
cat("============================================\n")