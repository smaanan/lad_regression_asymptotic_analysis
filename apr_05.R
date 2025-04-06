library(dplyr)
library(lubridate)
library(tsibble)
library(readr)
library(ggplot2)
library(pracma)
library(forecast)
library(quantreg)

river_tsibble <- read_delim("river_discharge.txt", delim = ";", skip = 36, trim_ws = TRUE) %>%
  select(-`hh:mm`) %>%
  rename(Date = `YYYY-MM-DD`) %>%
  as_tsibble(index = Date) %>%
  filter(Date >= as.Date("2000-01-01"), Date < as.Date("2020-03-01"))

ts_msts <- msts(river_tsibble$Value, seasonal.periods = c(365.25))
decomp_msts <- mstl(ts_msts)
autoplot(decomp_msts)

river_data <- river_tsibble %>%
  mutate(t = as.numeric(Date - min(Date)) + 1,
         t_sq = t^2)
fourier_terms <- forecast::fourier(ts(river_data$Value, frequency = 365.25), K = 1)
river_data <- bind_cols(river_data, as.data.frame(fourier_terms))

qr_low <- rq(Value ~ t + t_sq + `S1-365` + `C1-365`, tau = 0.05, data = river_data, method = "fn")
summary(qr_low)

compute_hilbert_cis <- function(model, data, tau = 0.05) {
  beta_poly <- coef(model)[c("(Intercept)", "t", "t_sq")]
  n <- nrow(data)
  scaling_factors <- c(n^(1/2), n^(3/2), n^(5/2))
  H3 <- hilb(3)
  H3_inv <- solve(H3)
  noise_params <- list(
    Laplace = list(f0 = (1/2) * exp(-abs(VGAM::qlaplace(tau))), name = "Laplace"),
    Gaussian = list(f0 = dnorm(qnorm(tau)), name = "Gaussian"),
    Cauchy = list(f0 = dcauchy(qcauchy(tau)), name = "Cauchy")
  )
  results <- lapply(noise_params, function(np) {
    omega2 <- (tau * (1 - tau)) / (np$f0^2)
    Sigma <- omega2 * diag(1 / scaling_factors) %*% H3_inv %*% diag(1 / scaling_factors)
    se <- sqrt(diag(Sigma))
    data.frame(
      Parameter = c("Intercept", "t", "t_sq"),
      Estimate = beta_poly,
      CI_Lower = beta_poly - 1.96 * se,
      CI_Upper = beta_poly + 1.96 * se,
      Noise = np$name
    )
  }) %>% bind_rows()
  return(results)
}
hilbert_cis <- compute_hilbert_cis(qr_low, river_data, tau = 0.05)
print(hilbert_cis)

predicted_values <- predict(qr_low, newdata = river_data)
yrange <- range(c(river_data$Value, predicted_values), na.rm = TRUE)

png("fit_line_plot.png", width = 900, height = 600, res = 120)
plot(river_data$Date, river_data$Value, type = "l", col = "gray", lwd = 2,
     xlab = "Date", ylab = "Discharge Value",
     main = "River Discharge with Quantile Regression Fit (tau = 0.05)",
     ylim = yrange)
lines(river_data$Date, predicted_values, col = "red", lwd = 2)
grid()
legend("topright", legend = c("Observed", "Fitted Line"),
       col = c("gray", "red"), lty = c(1, 1), lwd = c(2, 2))
dev.off()