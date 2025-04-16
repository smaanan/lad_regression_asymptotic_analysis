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
river_tsibble <- read_delim("river_discharge.txt", 
                            delim = ";", 
                            skip = 36, 
                            trim_ws = TRUE) %>%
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
qr_low_orthogonal <- rq(Value ~ t + t_sq + yearly_sin + yearly_cos, 
                        tau = 0.05, data = orthogonalized_data, method = "fn")
summary(qr_low_orthogonal)

# ------------------------------------------------------------
# 4. Two-Step Regression Approach (Seasonality First)
# ------------------------------------------------------------
two_step_data <- river_data

# Step 1: Regress data on Fourier terms to remove seasonality
lm_seasonal <- lm(Value ~ fourier_terms, data = two_step_data)
two_step_data$residuals_seasonal <- residuals(lm_seasonal)

# Step 2: Quantile regression on residuals with polynomials
qr_low_two_step <- rq(residuals_seasonal ~ t + t_sq, 
                      tau = 0.05, data = two_step_data, method = "fn")
summary(qr_low_two_step)

# ------------------------------------------------------------
# 5. FFT-Based Seasonal Extraction Approach (Yearly Cycle)
# ------------------------------------------------------------
fft_data <- river_data

# Apply FFT to identify and extract the seasonal component
fft_values <- fft(fft_data$Value)
N <- length(fft_values)

# Calculate the FFT index corresponding to the yearly frequency (1 cycle/365.25 days)
f_yearly <- 1 / 365.25  # Frequency in cycles/day
k_yearly <- f_yearly * N  # Index calculation
k_round <- round(k_yearly)

# Handle Nyquist frequency and R's 1-based indexing:
seasonal_indices <- c(k_round + 1, (N - k_round) + 1)  # Positive and mirrored negative frequencies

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
# 6. Hilbert-Based Confidence Intervals Function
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

# Compute Hilbert confidence intervals for each approach
hilbert_cis_orthogonal <- compute_hilbert_cis(qr_low_orthogonal, orthogonalized_data, tau = 0.05)
hilbert_cis_two_step   <- compute_hilbert_cis(qr_low_two_step, two_step_data, tau = 0.05)
hilbert_cis_fft        <- compute_hilbert_cis(qr_low_fft, fft_data, tau = 0.05)

# ------------------------------------------------------------
# 7. Rearranging and Printing Confidence Interval Tables
# ------------------------------------------------------------
library(kableExtra)
library(tibble)

rearrange_hilbert_table <- function(hilbert_cis) {
  hilbert_cis %>%
    rownames_to_column("row_name") %>%  # Optional: move row names into a column if needed
    select(Noise, Parameter, Estimate, CI_Lower, CI_Upper)
}

hilbert_cis_orthogonal <- rearrange_hilbert_table(hilbert_cis_orthogonal)
hilbert_cis_two_step   <- rearrange_hilbert_table(hilbert_cis_two_step)
hilbert_cis_fft        <- rearrange_hilbert_table(hilbert_cis_fft)

print(hilbert_cis_orthogonal)
print(hilbert_cis_two_step)
print(hilbert_cis_fft)

# ------------------------------------------------------------
# 8. Method Comparison: Coefficient Comparison
# ------------------------------------------------------------
compare_coefs <- data.frame(
  Method = c("Orthogonalization", "Two-Step", "FFT"),
  Intercept = c(coef(qr_low_orthogonal)[1], coef(qr_low_two_step)[1], coef(qr_low_fft)[1]),
  t = c(coef(qr_low_orthogonal)[2], coef(qr_low_two_step)[2], coef(qr_low_fft)[2]),
  t_sq = c(coef(qr_low_orthogonal)[3], coef(qr_low_two_step)[3], coef(qr_low_fft)[3])
)

print("Coefficient Comparison:")
print(compare_coefs)
