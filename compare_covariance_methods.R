library(VGAM)
library(dplyr)

# ------------------------------------------------------------
# 1. Compute Covariance Matrices for Each Method
# ------------------------------------------------------------

# Compute covariance matrices with summaries
compute_covariance <- function(model) {
  summary(model, covariance = TRUE)$cov[1:3, 1:3]
}

# Covariance matrices for each method
cov_orthogonal <- compute_covariance(qr_low_orthogonal)
cov_two_step <- compute_covariance(qr_low_two_step)
cov_fft <- compute_covariance(qr_low_fft)

# ------------------------------------------------------------
# 2. Compute Theoretical Hilbert-Based Covariance Matrix
# ------------------------------------------------------------

# Parameters for the Hilbert matrix
n <- nrow(river_data)  # Number of observations
tau <- 0.05            # Quantile level
H3_inv <- solve(hilb(3))  # Inverse of 3x3 Hilbert matrix
scaling_factors <- c(n^(1/2), n^(3/2), n^(5/2))

# Noise density for Laplace distribution at τ=0.05
f0 <- 0.5 * exp(-abs(VGAM::qlaplace(tau)))
omega2 <- tau * (1 - tau) / f0^2

# Theoretical covariance matrix
Sigma_hilbert <- omega2 * diag(1 / scaling_factors) %*% H3_inv %*% diag(1 / scaling_factors)

# ------------------------------------------------------------
# 3. Define Comparison Metrics
# ------------------------------------------------------------

# Frobenius norm between two matrices
frobenius_norm <- function(mat1, mat2) {
  sqrt(sum((mat1 - mat2)^2))
}

# Root Mean Square Error (RMSE) of eigenvalues
eigen_rmse <- function(mat1, mat2) {
  sqrt(mean((eigen(mat1)$values - eigen(mat2)$values)^2))
}

# Correlation similarity between correlation matrices (optional)
correlation_sim <- function(mat1, mat2) {
  cor(cov2cor(mat1), cov2cor(mat2))[1]
}

# ------------------------------------------------------------
# 4. Compare Empirical Covariance Matrices with Theoretical Matrix
# ------------------------------------------------------------

# List of empirical covariance matrices
compare_cov <- list(
  Orthogonalization = cov_orthogonal,
  TwoStep = cov_two_step,
  FFT = cov_fft
)

# Compute comparison metrics for each method
results <- lapply(compare_cov, function(emp_cov) {
  data.frame(
    Frobenius = frobenius_norm(emp_cov, Sigma_hilbert),
    Eigen_RMSE = eigen_rmse(emp_cov, Sigma_hilbert) # Uncomment if correlation similarity is needed
    # Corr_Similarity = correlation_sim(emp_cov, Sigma_hilbert)
  )
}) %>% bind_rows(.id = "Method")

# Print results
print(results)
