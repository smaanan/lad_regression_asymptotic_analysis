library(dplyr)
library(lubridate)
library(forecast)
library(quantreg)
library(pracma)
library(VGAM)
library(kableExtra)
library(tibble)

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

create_daily_data <- function(country_data) {
  country_data %>%
    mutate(Date = as.Date(DateTime)) %>%
    group_by(Date) %>%
    summarise(Daily_Load = mean(Value), .groups = "drop") %>%
    arrange(Date)
}

spain_daily <- combined_data %>% create_daily_data()

# ------------------------------------------------------------
# 2. Compute Fourier Terms for Weekly and Yearly Seasonality
# ------------------------------------------------------------
fourier_terms <- function(data) {
  weekly <- forecast::fourier(ts(data$Daily_Load, frequency = 7), K = 1)
  yearly <- forecast::fourier(ts(data$Daily_Load, frequency = 365.25), K = 2)
  cbind(weekly, yearly)
}

fourier_terms_data <- fourier_terms(spain_daily)

# Add time-related columns
spain_daily <- spain_daily %>%
  mutate(t = row_number(), 
         t_sq = t^2)

# ------------------------------------------------------------
# 3. Orthogonalization Approach
# ------------------------------------------------------------
orthogonalized_data <- spain_daily
fourier_residuals <- apply(fourier_terms_data, 2, function(col) {
  lm(col ~ t + t_sq, data = spain_daily)$residuals
})
fourier_resid_df <- as.data.frame(fourier_residuals)
colnames(fourier_resid_df) <- c("weekly_sin", "weekly_cos", 
                                "yearly_sin1", "yearly_cos1", 
                                "yearly_sin2", "yearly_cos2")
orthogonalized_data <- bind_cols(orthogonalized_data, fourier_resid_df)

qr_high_orthogonal <- rq(Daily_Load ~ t + t_sq + weekly_sin + weekly_cos +
                           yearly_sin1 + yearly_cos1 + yearly_sin2 + yearly_cos2, 
                         tau = 0.95, data = orthogonalized_data, method = "fn")

# ------------------------------------------------------------
# 4. Two-Step Regression Approach (Seasonality First)
# ------------------------------------------------------------
two_step_data <- spain_daily
lm_seasonal <- lm(Daily_Load ~ fourier_terms_data, data = two_step_data)
two_step_data$residuals_seasonal <- residuals(lm_seasonal)
qr_high_two_step <- rq(residuals_seasonal ~ t + t_sq, 
                       tau = 0.95, data = two_step_data, method = "fn")

# ------------------------------------------------------------
# 5. Updated FFT-Based Seasonal Extraction Approach
# ------------------------------------------------------------
fft_data <- spain_daily
fft_values <- fft(fft_data$Daily_Load)  # Perform FFT on the data
N <- length(fft_values)                # Number of data points

# Calculate FFT indices for weekly (1/7) and yearly (1/365.25, 2/365.25) cycles
f_weekly <- 1 / 7
f_yearly1 <- 1 / 365.25
f_yearly2 <- 2 / 365.25

k_weekly <- round(f_weekly * N)         # Index for the weekly cycle
k_yearly1 <- round(f_yearly1 * N)       # Index for the first yearly cycle
k_yearly2 <- round(f_yearly2 * N)       # Index for the second yearly cycle

# Handle Nyquist frequency and R's 1-based indexing:
seasonal_indices <- c(
  k_weekly + 1, (N - k_weekly) + 1,     # Weekly cycle (positive and mirrored)
  k_yearly1 + 1, (N - k_yearly1) + 1,  # First yearly cycle
  k_yearly2 + 1, (N - k_yearly2) + 1   # Second yearly cycle
)

# Zero out all frequencies except the selected seasonal indices
fft_seasonal <- fft_values * 0
fft_seasonal[seasonal_indices] <- fft_values[seasonal_indices]

# Reconstruct the seasonal component
seasonal_component <- Re(fft(fft_seasonal, inverse = TRUE) / N)

# Subtract the seasonal component from the original data
fft_data <- fft_data %>%
  mutate(Residual = Daily_Load - seasonal_component)

# Fit the quantile regression model using the residuals
qr_high_fft <- rq(Residual ~ t + t_sq, tau = 0.95, data = fft_data, method = "fn")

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

hilbert_cis_orthogonal <- compute_hilbert_cis(qr_high_orthogonal, orthogonalized_data, tau = 0.95)
hilbert_cis_two_step   <- compute_hilbert_cis(qr_high_two_step, two_step_data, tau = 0.95)
hilbert_cis_fft        <- compute_hilbert_cis(qr_high_fft, fft_data, tau = 0.95)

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
# 7. Method Comparison
# ------------------------------------------------------------
compare_coefs <- data.frame(
  Method = c("Orthogonalization", "Two-Step", "FFT"),
  Intercept = c(coef(qr_high_orthogonal)[1], coef(qr_high_two_step)[1], coef(qr_high_fft)[1]),
  t = c(coef(qr_high_orthogonal)[2], coef(qr_high_two_step)[2], coef(qr_high_fft)[2]),
  t_sq = c(coef(qr_high_orthogonal)[3], coef(qr_high_two_step)[3], coef(qr_high_fft)[3])
)

print("Coefficient Comparison:")
print(compare_coefs)

compute_covariance <- function(model) {
  summary(model, covariance = TRUE)$cov[1:3, 1:3]
}

cov_orthogonal <- compute_covariance(qr_high_orthogonal)
cov_two_step <- compute_covariance(qr_high_two_step)
cov_fft <- compute_covariance(qr_high_fft)

# Theoretical covariance matrix
n <- nrow(spain_daily)
tau <- 0.95
H3_inv <- solve(hilb(3))
scaling_factors <- c(n^(1/2), n^(3/2), n^(5/2))
f0 <- 0.5 * exp(-abs(VGAM::qlaplace(tau)))
omega2 <- tau * (1 - tau) / f0^2
Sigma_hilbert <- omega2 * diag(1 / scaling_factors) %*% H3_inv %*% diag(1 / scaling_factors)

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















# ------------------------------------------------------------
# 8. Compute Method-Specific f0 and Theoretical Covariance
# ------------------------------------------------------------

# Function to compute f0 using Hall-Sheather sparsity estimator
compute_f0 <- function(residuals, tau) {
  n <- length(residuals)
  h <- 1.5 * n^(-1/3) * qnorm(1 - 0.05/2)  # Bandwidth
  q_upper <- quantile(residuals, probs = pmin(tau + h, 1), names = FALSE)
  q_lower <- quantile(residuals, probs = pmax(tau - h, 0), names = FALSE)
  f0 <- (2 * h) / (q_upper - q_lower)
  return(f0)
}

# Extract residuals from each model
resid_ortho <- residuals(qr_high_orthogonal)
resid_two_step <- residuals(qr_high_two_step)
resid_fft <- residuals(qr_high_fft)

# Compute f0 for each method
tau <- 0.95
f0_ortho <- compute_f0(resid_ortho, tau)
f0_two_step <- compute_f0(resid_two_step, tau)
f0_fft <- compute_f0(resid_fft, tau)

# Define common parameters
n <- nrow(spain_daily)
H3_inv <- solve(hilb(3))
scaling_factors <- c(n^(1/2), n^(3/2), n^(5/2))

# Compute theoretical covariance matrices for each method
compute_theo_cov <- function(f0) {
  omega2 <- tau * (1 - tau) / f0^2
  Sigma <- omega2 * diag(1 / scaling_factors) %*% H3_inv %*% diag(1 / scaling_factors)
  return(Sigma)
}

Sigma_hilbert_ortho <- compute_theo_cov(f0_ortho)
Sigma_hilbert_two_step <- compute_theo_cov(f0_two_step)
Sigma_hilbert_fft <- compute_theo_cov(f0_fft)

# ------------------------------------------------------------
# 9. Covariance Matrix Comparison (Method-Specific)
# ------------------------------------------------------------
compare_cov <- list(
  Orthogonalization = list(empirical = cov_orthogonal, theoretical = Sigma_hilbert_ortho),
  TwoStep = list(empirical = cov_two_step, theoretical = Sigma_hilbert_two_step),
  FFT = list(empirical = cov_fft, theoretical = Sigma_hilbert_fft)
)

results <- lapply(compare_cov, function(method) {
  data.frame(
    Frobenius = frobenius_norm(method$empirical, method$theoretical),
    Eigen_RMSE = eigen_rmse(method$empirical, method$theoretical)
  )
}) %>% bind_rows(.id = "Method")

print("Covariance Matrix Comparison (Method-Specific Theoretical Covariance):")
print(results)
