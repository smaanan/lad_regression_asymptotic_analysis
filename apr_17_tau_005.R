library(dplyr)
library(lubridate)
library(tsibble)
library(readr)
library(ggplot2)
library(pracma)
library(forecast)
library(quantreg)
library(VGAM)
library(kableExtra)
library(tibble)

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
fourier_terms <- forecast::fourier(ts(river_data$Value, frequency = 365.25), K = 1)

# ------------------------------------------------------------
# 3. Orthogonalization Approach
# ------------------------------------------------------------
orthogonalized_data <- river_data
fourier_residuals <- apply(fourier_terms, 2, function(col) {
  lm(col ~ t + t_sq, data = river_data)$residuals
})
fourier_resid_df <- as.data.frame(fourier_residuals)
colnames(fourier_resid_df) <- c("yearly_sin", "yearly_cos")
orthogonalized_data <- bind_cols(orthogonalized_data, fourier_resid_df)

qr_low_orthogonal <- rq(Value ~ t + t_sq + yearly_sin + yearly_cos, 
                        tau = 0.05, data = orthogonalized_data, method = "fn")

# ------------------------------------------------------------
# 4. Two-Step Regression Approach (Seasonality First)
# ------------------------------------------------------------
two_step_data <- river_data
lm_seasonal <- lm(Value ~ fourier_terms, data = two_step_data)
two_step_data$residuals_seasonal <- residuals(lm_seasonal)
qr_low_two_step <- rq(residuals_seasonal ~ t + t_sq, 
                      tau = 0.05, data = two_step_data, method = "fn")

# ------------------------------------------------------------
# 5. FFT-Based Seasonal Extraction Approach (Yearly Cycle)
# ------------------------------------------------------------
fft_data <- river_data
fft_values <- fft(fft_data$Value)
N <- length(fft_values)
f_yearly <- 1 / 365.25
k_yearly <- f_yearly * N
k_round <- round(k_yearly)
seasonal_indices <- c(k_round + 1, (N - k_round) + 1)
fft_seasonal <- fft_values * 0
fft_seasonal[seasonal_indices] <- fft_values[seasonal_indices]
seasonal_component <- Re(fft(fft_seasonal, inverse = TRUE) / N)
fft_data <- fft_data %>%
  mutate(Residual = Value - seasonal_component)
qr_low_fft <- rq(Residual ~ t + t_sq, tau = 0.05, data = fft_data, method = "fn")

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

# Compute Hilbert confidence intervals for each approach
hilbert_cis_orthogonal <- compute_hilbert_cis(qr_low_orthogonal, orthogonalized_data, tau = 0.05)
hilbert_cis_two_step   <- compute_hilbert_cis(qr_low_two_step, two_step_data, tau = 0.05)
hilbert_cis_fft        <- compute_hilbert_cis(qr_low_fft, fft_data, tau = 0.05)

# ------------------------------------------------------------
# 7. Rearranging and Printing Confidence Interval Tables
# ------------------------------------------------------------
rearrange_hilbert_table <- function(hilbert_cis) {
  hilbert_cis %>%
    select(Noise, Parameter, Estimate, CI_Lower, CI_Upper)
}

hilbert_cis_orthogonal <- rearrange_hilbert_table(hilbert_cis_orthogonal)
hilbert_cis_two_step   <- rearrange_hilbert_table(hilbert_cis_two_step)
hilbert_cis_fft        <- rearrange_hilbert_table(hilbert_cis_fft)

print("Hilbert Confidence Intervals (Orthogonalization Approach):")
print(hilbert_cis_orthogonal)
print("Hilbert Confidence Intervals (Two-Step Regression Approach):")
print(hilbert_cis_two_step)
print("Hilbert Confidence Intervals (FFT-Based Approach):")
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

# ------------------------------------------------------------
# 9. Covariance Matrix Comparison
# ------------------------------------------------------------
compute_covariance <- function(model) {
  summary(model, covariance = TRUE)$cov[1:3, 1:3]
}

cov_orthogonal <- compute_covariance(qr_low_orthogonal)
cov_two_step <- compute_covariance(qr_low_two_step)
cov_fft <- compute_covariance(qr_low_fft)

# Theoretical covariance matrix
n <- nrow(river_data)
tau <- 0.05
H3_inv <- solve(hilb(3))
scaling_factors <- c(n^(1/2), n^(3/2), n^(5/2))
f0 <- 0.5 * exp(-abs(VGAM::qlaplace(tau)))
omega2 <- tau * (1 - tau) / f0^2
Sigma_hilbert <- omega2 * diag(1 / scaling_factors) %*% H3_inv %*% diag(1 / scaling_factors)

# Comparison metrics
frobenius_norm <- function(mat1, mat2) sqrt(sum((mat1 - mat2)^2))
eigen_rmse <- function(mat1, mat2) sqrt(mean((eigen(mat1)$values - eigen(mat2)$values)^2))

compare_cov <- list(
  Orthogonalization = cov_orthogonal,
  TwoStep = cov_two_step,
  FFT = cov_fft
)

results <- lapply(compare_cov, function(emp_cov) {
  data.frame(
    Frobenius = frobenius_norm(emp_cov, Sigma_hilbert),
    Eigen_RMSE = eigen_rmse(emp_cov, Sigma_hilbert)
  )
}) %>% bind_rows(.id = "Method")

print("Covariance Matrix Comparison:")
print(results)