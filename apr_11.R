library(dplyr)
library(lubridate)
library(tsibble)
library(readr)
library(ggplot2)
library(pracma)
library(forecast)
library(quantreg)

# ------------------------------------------------------------
# 1. Data Import and Preprocessing
# ------------------------------------------------------------
river_tsibble <- read_delim("river_discharge.txt", delim = ";", skip = 36, trim_ws = TRUE) %>%
  select(-`hh:mm`) %>%
  rename(Date = `YYYY-MM-DD`) %>%
  as_tsibble(index = Date) %>%
  filter(Date >= as.Date("2000-01-01"), Date < as.Date("2020-03-01"))

river_data <- river_tsibble %>%
  mutate(t = as.numeric(Date - min(Date)) + 1,
         t_sq = t^2)

# ------------------------------------------------------------
# 2. Compute Fourier Terms for Yearly Seasonality
# ------------------------------------------------------------
# Compute Fourier terms for yearly seasonality with K = 1
fourier_terms <- forecast::fourier(ts(river_data$Value, frequency = 365.25), K = 1)

# ------------------------------------------------------------
# 3. Orthogonalization Approach
# ------------------------------------------------------------
orthogonalized_data <- river_data

# Orthogonalize each Fourier term with respect to t and t_sq
fourier_residuals <- apply(fourier_terms, 2, function(col) {
  lm(col ~ t + t_sq, data = river_data)$residuals
})

# Convert the residuals matrix to a data frame and rename columns
fourier_resid_df <- as.data.frame(fourier_residuals)
colnames(fourier_resid_df) <- c("yearly_sin", "yearly_cos")

# Bind the orthogonalized Fourier terms to the data
orthogonalized_data <- bind_cols(orthogonalized_data, fourier_resid_df)

# Fit quantile regression model (orthogonalization approach)
qr_low_orthogonal <- rq(Value ~ t + t_sq + yearly_sin + yearly_cos, tau = 0.05, data = orthogonalized_data, method = "fn")
summary(qr_low_orthogonal)

# ------------------------------------------------------------
# 4. Simultaneous Regression Approach
# ------------------------------------------------------------
simultaneous_data <- river_data

# Bind the Fourier terms directly to the data without orthogonalization
simultaneous_data <- bind_cols(simultaneous_data, as.data.frame(fourier_terms))
colnames(simultaneous_data)[(ncol(simultaneous_data) - 1):ncol(simultaneous_data)] <- c("yearly_sin", "yearly_cos")

# Fit quantile regression model (simultaneous approach)
qr_low_simultaneous <- rq(Value ~ t + t_sq + yearly_sin + yearly_cos, tau = 0.05, data = simultaneous_data, method = "fn")
summary(qr_low_simultaneous)

# ------------------------------------------------------------
# 5. FFT-Based Seasonal Extraction Approach (Yearly Cycle)
# ------------------------------------------------------------
fft_data <- river_data

# Apply FFT to identify and extract the seasonal component
fft_values <- fft(fft_data$Value)
N <- length(fft_values)

# Calculate the FFT index corresponding to the yearly frequency (1 cycle/365.25 days)
f_yearly <- 1 / 365.25  # Correct frequency in cycles/day
k_yearly <- f_yearly * N  # Correct index calculation
k_round <- round(k_yearly)

# Handle Nyquist frequency and R's 1-based indexing
seasonal_indices <- c(k_round + 1, (N - k_round) + 1)  # Positive + mirrored negative frequency

# Zero out all frequencies except the yearly cycle
fft_seasonal <- fft_values * 0
fft_seasonal[seasonal_indices] <- fft_values[seasonal_indices]

# Reconstruct the seasonal component
seasonal_component <- Re(fft(fft_seasonal, inverse = TRUE) / N)

# Subtract seasonal component from original data
fft_data <- fft_data %>%
  mutate(Residual = Value - seasonal_component)

# Fit quantile regression model (FFT-based approach)
qr_low_fft <- rq(Residual ~ t + t_sq, tau = 0.05, data = fft_data, method = "fn")
summary(qr_low_fft)

# ------------------------------------------------------------
# 6. Hilbert-Based Confidence Intervals
# ------------------------------------------------------------
compute_hilbert_cis <- function(model, data, tau = 0.05) {
  beta_poly <- coef(model)[c("(Intercept)", "t", "t_sq")]
  n <- nrow(data)
  scaling_factors <- c(n^(1/2), n^(3/2), n^(5/2))
  
  H3 <- hilb(3)
  H3_inv <- solve(H3)
  
  noise_params <- list(
    Laplace = list(f0 = (1/2) * exp(-abs(VGAM::qlaplace(tau))), name = "Laplace"),
    Gaussian = list(f0 = dnorm(qnorm(tau)), name = "Gaussian"),
    Cauchy  = list(f0 = dcauchy(qcauchy(tau)), name = "Cauchy")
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

# Compute Hilbert confidence intervals (orthogonalization approach)
hilbert_cis_orthogonal <- compute_hilbert_cis(qr_low_orthogonal, orthogonalized_data, tau = 0.05)
print("Hilbert Confidence Intervals (Orthogonalization Approach):")
print(hilbert_cis_orthogonal)

# Compute Hilbert confidence intervals (simultaneous approach)
hilbert_cis_simultaneous <- compute_hilbert_cis(qr_low_simultaneous, simultaneous_data, tau = 0.05)
print("Hilbert Confidence Intervals (Simultaneous Approach):")
print(hilbert_cis_simultaneous)

# Compute Hilbert confidence intervals (FFT-based approach)
hilbert_cis_fft <- compute_hilbert_cis(qr_low_fft, fft_data, tau = 0.05)
print("Hilbert Confidence Intervals (FFT-Based Approach):")
print(hilbert_cis_fft)

# ------------------------------------------------------------
# 7. Comparison and Visualization
# ------------------------------------------------------------
# Generate comparison plots for all three approaches
predicted_values_orthogonal <- predict(qr_low_orthogonal, newdata = orthogonalized_data)
predicted_values_simultaneous <- predict(qr_low_simultaneous, newdata = simultaneous_data)
predicted_values_fft <- predict(qr_low_fft, newdata = fft_data)

yrange <- range(c(river_data$Value, predicted_values_orthogonal, predicted_values_simultaneous, predicted_values_fft), na.rm = TRUE)

png("comparison_fit_line_plot.png", width = 900, height = 600, res = 120)
plot(river_data$Date, river_data$Value, type = "l", col = "gray", lwd = 2,
     xlab = "Date", ylab = "Discharge Value",
     main = "Comparison of Quantile Regression Fits (tau = 0.05)",
     ylim = yrange)
lines(river_data$Date, predicted_values_orthogonal, col = "red", lwd = 2)
lines(river_data$Date, predicted_values_simultaneous, col = "blue", lwd = 2)
lines(river_data$Date, predicted_values_fft, col = "green", lwd = 2)

legend("topright", 
       legend = c("Observed", "Orthogonalization Fit", "Simultaneous Fit", "FFT-Based Fit"),
       col = c("gray", "red", "blue", "green"), 
       lty = c(1, 1, 1, 1), 
       lwd = c(2, 2, 2, 2))
dev.off()