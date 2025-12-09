# ------------------------------------------------------------
# São Francisco River – Unified Quantile Regression Script
# τ = 0.05
# ------------------------------------------------------------

library(dplyr)
library(lubridate)
library(tsibble)
library(readr)
library(ggplot2)
library(pracma)
library(forecast)
library(quantreg)
library(KernSmooth)

# ------------------------------------------------------------
# 1. Data Import and Preprocessing
# ------------------------------------------------------------
river_tsibble <- read_delim("river_discharge.txt", delim = ";", skip = 36, trim_ws = TRUE) %>%
  select(-`hh:mm`) %>%
  rename(Date = `YYYY-MM-DD`) %>%
  as_tsibble(index = Date) %>%
  filter(Date >= as.Date("2000-01-01"), Date < as.Date("2020-03-01"))

# ------------------------------------------------------------
# 2. Time Series Decomposition
# ------------------------------------------------------------
ts_msts <- msts(river_tsibble$Value, seasonal.periods = c(365.25), start = 2000)
decomp_msts <- mstl(ts_msts)

png("river_series_decomposition.png", width = 900, height = 600, res = 120)
autoplot(decomp_msts) + 
  ggtitle("River Discharge Decomposition") + 
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_x_continuous(name = "Year", breaks = seq(2000, 2020, by = 5))
dev.off()





# ------------------------------------------------------------
# 2b. STR Decomposition (Fully Compatible with Spain)
# ------------------------------------------------------------

library(stR)

river_msts <- msts(
  river_tsibble$Value,
  seasonal.periods = c(365.25),
  start = c(2000, 1)
)

river_decomp <- AutoSTR(river_msts)

# EPS decomposition plot
setEPS()
postscript("river_series_decomposition.eps", width = 9, height = 6)

plot(
  components(river_decomp),
  nc = 1,
  xaxt = "n",
  xaxs = "r",
  yax.flip = TRUE,
  main = "River Discharge Decomposition"
)

axis(
  side = 1,
  at = seq(2000, 2020, by = 5),
  line = 1.1
)

dev.off()

# ------------------------------------------------------------
# 3. Prepare Data for Regression
# ------------------------------------------------------------
river_data <- river_tsibble %>%
  mutate(t = as.numeric(Date - min(Date)) + 1,
         t_sq = t^2)

# ------------------------------------------------------------
# 4. Fourier Terms (Yearly) + Orthogonalization
# ------------------------------------------------------------
fourier_terms <- forecast::fourier(ts(river_data$Value, frequency = 365.25), K = 1)

fourier_residuals <- apply(fourier_terms, 2, function(col) {
  lm(col ~ t + t_sq, data = river_data)$residuals
})

fourier_resid_df <- as.data.frame(fourier_residuals)
colnames(fourier_resid_df) <- c("yearly_sin", "yearly_cos")

river_data <- bind_cols(river_data, fourier_resid_df)

# ------------------------------------------------------------
# 5. Quantile Regression Model (τ = 0.05)
# ------------------------------------------------------------
qr_low <- rq(Value ~ t + t_sq + yearly_sin + yearly_cos,
             tau = 0.05, data = river_data, method = "fn")

summary(qr_low)

# ------------------------------------------------------------
# 6. Turning Point
# ------------------------------------------------------------
calculate_turning_point <- function(model, data) {
  beta1 <- coef(model)["t"]
  beta2 <- coef(model)["t_sq"]
  turning_day <- round(-beta1 / (2 * beta2))
  
  list(
    turning_day = turning_day,
    turning_date = data$Date[turning_day]
  )
}

turning_point <- calculate_turning_point(qr_low, river_data)

# ------------------------------------------------------------
# 7. Hilbert-Based Confidence Intervals (Laplace, Gaussian, Cauchy)
# ------------------------------------------------------------
compute_hilbert_cis <- function(model, data, tau = 0.05) {
  beta_poly <- coef(model)[c("(Intercept)", "t", "t_sq")]
  n <- nrow(data)
  scaling_factors <- c(n^(1/2), n^(3/2), n^(5/2))
  H3_inv <- solve(hilb(3))
  
  noise_params <- list(
    Laplace  = list(f0 = (1/2) * exp(-abs(VGAM::qlaplace(tau))), name = "Laplace"),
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

hilbert_results <- compute_hilbert_cis(qr_low, river_data, tau = 0.05)
print(hilbert_results)

# ------------------------------------------------------------
# 8. Kernel-Based Confidence Intervals
# ------------------------------------------------------------
compute_kernel_cis <- function(model, data, tau = 0.05) {
  beta_poly <- coef(model)[c("(Intercept)", "t", "t_sq")]
  n <- nrow(data)
  scaling_factors <- c(n^(1/2), n^(3/2), n^(5/2))
  
  residuals <- resid(model)
  h <- bw.SJ(residuals)
  kde <- bkde(residuals, bandwidth = h, kernel = "normal")
  f0_est <- approx(kde$x, kde$y, xout = 0)$y
  
  if (is.na(f0_est) || f0_est < 1e-10)
    f0_est <- 1/(n * h)
  
  H3_inv <- solve(hilb(3))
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

kernel_results <- compute_kernel_cis(qr_low, river_data, tau = 0.05)
print(kernel_results)

# ------------------------------------------------------------
# 9. Plot (Original Only) — EPS output
# ------------------------------------------------------------
predicted_values <- predict(qr_low, newdata = river_data)
yrange <- range(c(river_data$Value, predicted_values), na.rm = TRUE)

# Save to EPS
postscript("fit_line_plot.eps", width = 7.5, height = 5, horizontal = FALSE, onefile = FALSE, paper = "special")

plot(river_data$Date, river_data$Value, type = "l", col = "gray", lwd = 2,
     xlab = "Date", ylab = "Discharge Value",
     main = expression("River Discharge with Quantile Regression Fit (" * tau == 0.05 * ")"),
     ylim = yrange)

lines(river_data$Date, predicted_values, col = "red", lwd = 2)

# Turning point
abline(v = turning_point$turning_date, lty = 2, col = "blue", lwd = 2)

grid()

legend("topright",
       legend = c("Observed", "Fitted Line", "Turning Point"),
       col = c("gray", "red", "blue"),
       lty = c(1, 1, 2),
       lwd = c(2, 2, 2))

dev.off()
