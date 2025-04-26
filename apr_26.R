# ----------------------------------------
# Quantile Regression Simulation (p=2 case) - Clean Version
# ----------------------------------------

library(quantreg)

# ------------------------
# Simulation Parameters
# ------------------------
beta_true <- c(0.5, 0.1, -0.005)  # True coefficients: (beta0, beta1, beta2)
max_T <- 1e5                      # Maximum sample size
num_seeds <- 50                   # Number of Monte Carlo seeds
noise_types <- c("Laplace", "Gaussian", "Cauchy")  # Noise types
scale <- 1                        # Noise scale

# ------------------------
# Core Functions
# ------------------------

# Generate quadratic data: y_t = beta0 + beta1 * t + beta2 * t^2 + noise
generate_quadratic_data <- function(T, beta, noise) {
  t <- 1:T
  y <- beta[1] + beta[2] * t + beta[3] * t^2 + noise[1:T]
  return(data.frame(y = y, t = t, t2 = t^2))
}

# Compute scaled estimation error vector
compute_scaled_errors <- function(data, beta_true, T) {
  fit <- rq(y ~ t + t2, data = data, tau = 0.5)
  beta_hat <- coef(fit)
  scaling_matrix <- diag(c(T^(1/2), T^(3/2), T^(5/2)))
  scaled_error <- scaling_matrix %*% (beta_hat - beta_true)
  return(scaled_error)
}

# ------------------------
# Setup for Theoretical Covariance (H3^{-1})
# ------------------------

H3_inv <- solve(hilbert(3))  # Hilbert matrix inverse for p = 2

# ------------------------
# Simulation: Convergence Trajectory for Beta2
# ------------------------

cat("Starting convergence trajectory analysis...\n")

png("Quadratic_Term_Convergence.png", width = 1200, height = 400)
par(mfrow = c(1, 3))  # 1 row, 3 plots

for (noise_type in noise_types) {
  
  set.seed(456)  # Fixed seed for reproducibility
  
  # Generate noise
  noise <- switch(
    noise_type,
    "Laplace" = rexp(max_T, rate = 1/scale) - rexp(max_T, rate = 1/scale),
    "Gaussian" = rnorm(max_T, sd = scale),
    "Cauchy" = rcauchy(max_T, scale = scale)
  )
  
  T_values <- seq(1000, max_T, by = 1000)
  n_T <- length(T_values)
  
  # Create progress bar
  cat(sprintf("Processing %s noise...\n", noise_type))
  pb <- txtProgressBar(min = 0, max = n_T, style = 3)
  
  beta2_errors <- numeric(n_T)
  
  for (i in seq_along(T_values)) {
    T <- T_values[i]
    data <- generate_quadratic_data(T, beta_true, noise)
    fit <- rq(y ~ t + t2, data = data, tau = 0.5)
    beta2_errors[i] <- T^(5/2) * (coef(fit)[3] - beta_true[3])
    setTxtProgressBar(pb, i)
  }
  
  close(pb)
  cat(sprintf("Convergence completed for %s noise.\n", noise_type))
  
  # Plot
  plot(
    T_values, beta2_errors, type = "l",
    main = paste(noise_type, "Noise"),
    xlab = "T", ylab = expression(T^{5/2} * (hat(beta)[2] - beta[2])),
    col = "blue", lwd = 2
  )
  abline(h = 0, col = "red", lty = 2)
  grid()
}

dev.off()
cat("Convergence plots saved as 'Quadratic_Term_Convergence.png'.\n")

# ------------------------
# Confidence Interval Coverage Analysis for Beta2
# ------------------------

cat("Starting confidence interval coverage analysis...\n")

# Setup parameters
alphas <- c(5/2, 5/2 - 0.1, 5/2 - 0.2)  # Different exponents for scaling
critical_value <- 1.96
T_sample <- max_T
n_seeds <- num_seeds

# Initialize storage
coverage_results <- data.frame()

total_steps <- length(noise_types) * length(alphas) * n_seeds
pb <- txtProgressBar(min = 0, max = total_steps, style = 3)
step_counter <- 0

for (noise_type in noise_types) {
  
  set.seed(789)  # Different seed for coverage analysis
  
  noise <- switch(
    noise_type,
    "Laplace" = rexp(T_sample, rate = 1/scale) - rexp(T_sample, rate = 1/scale),
    "Gaussian" = rnorm(T_sample, sd = scale),
    "Cauchy" = rcauchy(T_sample, scale = scale)
  )
  
  # Compute theoretical standard deviation for beta2
  f0 <- switch(
    noise_type,
    "Laplace" = 1/2,
    "Gaussian" = dnorm(0),
    "Cauchy" = dcauchy(0)
  )
  omega2 <- (0.5 * 0.5) / (f0^2)
  sigma_beta2 <- sqrt(omega2 * H3_inv[3, 3])
  
  for (alpha_val in alphas) {
    
    coverage_count <- 0
    
    for (seed in 1:n_seeds) {
      set.seed(seed + 1000)
      data <- generate_quadratic_data(T_sample, beta_true, noise)
      fit <- rq(y ~ t + t2, data = data, tau = 0.5)
      beta2_hat <- coef(fit)[3]
      
      lower_bound <- beta2_hat - critical_value * sigma_beta2 / T_sample^alpha_val
      upper_bound <- beta2_hat + critical_value * sigma_beta2 / T_sample^alpha_val
      
      if (beta_true[3] >= lower_bound && beta_true[3] <= upper_bound) {
        coverage_count <- coverage_count + 1
      }
      
      step_counter <- step_counter + 1
      setTxtProgressBar(pb, step_counter)
    }
    
    # Store coverage
    coverage_results <- rbind(
      coverage_results,
      data.frame(
        Noise_Type = noise_type,
        Alpha = round(alpha_val, 3),
        Coverage = round(coverage_count / n_seeds, 3)
      )
    )
  }
}

close(pb)
cat("\nConfidence interval coverage analysis completed!\n")

# Save results if needed
write.csv(coverage_results, "beta2_coverage_results.csv", row.names = FALSE)
cat("Coverage results saved as 'beta2_coverage_results.csv'.\n")
