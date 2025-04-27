# ---------------------------------------------
# Confidence Interval Validation for (p=2) Model
# Single Seed, Single Trajectory, Laplace Noise
# ---------------------------------------------

library(quantreg)

# ------------------------
# Parameters
# ------------------------
beta_true <- c(1, 0.5, -0.01)  # True beta0, beta1, beta2
T_values <- c(10, 100, 1000)   # Sample sizes
scale <- 1                     # Laplace scale parameter
seed_fixed <- 2024             # Fixed seed for noise

# Relaxed exponents (alpha) for each beta_j
relaxed_alpha <- c(0.4, 1.4, 2.4)

# ------------------------
# Core Functions
# ------------------------

# Generate quadratic data
generate_quadratic_data <- function(T, beta, noise) {
  t <- 1:T
  y <- beta[1] + beta[2] * t + beta[3] * t^2 + noise[1:T]
  return(data.frame(y = y, t = t, t2 = t^2))
}

# ------------------------
# Generate fixed noise
# ------------------------

set.seed(seed_fixed)
noise_full <- rexp(max(T_values), rate = 1/scale) - rexp(max(T_values), rate = 1/scale)

# Compute f(0) for Laplace noise
f0 <- 1/2  # PDF at 0 for standard Laplace

tau <- 0.5  # Median regression

# Hilbert matrix inverse for p=2
H3_inv <- solve(hilbert(3))

# Theoretical asymptotic variances for beta0, beta1, beta2
omega2 <- (tau * (1 - tau)) / (f0^2)
sigma2_j <- omega2 * diag(H3_inv)  # Extract variances
sigma_j <- sqrt(sigma2_j)           # Standard deviations

# ------------------------
# Validation Loop
# ------------------------

results <- data.frame()

cat("Starting validation...\n")

for (T in T_values) {
  data_T <- generate_quadratic_data(T, beta_true, noise_full)
  fit <- rq(y ~ t + t2, data = data_T, tau = tau)
  beta_hat <- coef(fit)
  
  for (j in 0:2) {  # For beta0, beta1, beta2
    beta_j_true <- beta_true[j + 1]
    beta_j_hat <- beta_hat[j + 1]
    sigma_j_val <- sigma_j[j + 1]
    
    # Standard interval
    lower_std <- beta_j_hat - 1.96 * sigma_j_val / T^(j + 0.5)
    upper_std <- beta_j_hat + 1.96 * sigma_j_val / T^(j + 0.5)
    in_standard <- beta_j_true >= lower_std && beta_j_true <= upper_std
    
    # Relaxed interval
    alpha_relaxed <- relaxed_alpha[j + 1]
    lower_relaxed <- beta_j_hat - 1.96 * sigma_j_val / T^(alpha_relaxed)
    upper_relaxed <- beta_j_hat + 1.96 * sigma_j_val / T^(alpha_relaxed)
    in_relaxed <- beta_j_true >= lower_relaxed && beta_j_true <= upper_relaxed
    
    # Save results
    results <- rbind(
      results,
      data.frame(
        T = T,
        Beta_j = paste0("beta", j),
        Estimate = round(beta_j_hat, 5),
        True_Value = beta_j_true,
        In_Standard_Interval = ifelse(in_standard, "Yes", "No"),
        In_Relaxed_Interval = ifelse(in_relaxed, "Yes", "No")
      )
    )
  }
}

cat("Validation completed!\n")

# ------------------------
# Display Results
# ------------------------

print(results)

# Optionally, save to CSV
# write.csv(results, "Confidence_Interval_Validation.csv", row.names = FALSE)
