# ----------------------------------------
# Quantile Regression Simulation (p=2 case) with Progress Bar
# ----------------------------------------

library(quantreg)
library(gplots)  # For nice heatmaps

# ------------------------
# Simulation Parameters
# ------------------------
beta_true <- c(0.5, 0.1, -0.005)  # True coefficients (beta0, beta1, beta2)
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
# Setup for theoretical covariance (H3^{-1})
# ------------------------

H3_inv <- solve(hilbert(3))  # Hilbert matrix inverse for p=2

# ------------------------
# Simulation Loop
# ------------------------

results <- list()

cat("Starting simulation...\n")
total_steps <- length(noise_types) * num_seeds
pb <- txtProgressBar(min = 0, max = total_steps, style = 3)  # Create progress bar
step_counter <- 0

for (noise_type in noise_types) {
  
  set.seed(123)  # For reproducibility
  noise <- switch(
    noise_type,
    "Laplace" = rexp(max_T, 1/scale) - rexp(max_T, 1/scale),
    "Gaussian" = rnorm(max_T, sd = scale),
    "Cauchy" = rcauchy(max_T, scale = scale)
  )
  
  # Store empirical covariance
  cov_matrix <- matrix(0, nrow = 3, ncol = 3)
  
  for (seed in 1:num_seeds) {
    data <- generate_quadratic_data(max_T, beta_true, noise)
    scaled_error <- compute_scaled_errors(data, beta_true, max_T)
    cov_matrix <- cov_matrix + scaled_error %*% t(scaled_error)
    
    # Update progress bar
    step_counter <- step_counter + 1
    setTxtProgressBar(pb, step_counter)
  }
  
  # Average covariance across seeds
  empirical_cov <- cov_matrix / num_seeds
  
  # Compute theoretical adjustment
  f0 <- switch(
    noise_type,
    "Laplace" = 1/2,
    "Gaussian" = dnorm(0),
    "Cauchy" = dcauchy(0)
  )
  omega2 <- (0.5 * 0.5) / (f0^2)  # tau = 0.5 fixed
  
  results[[noise_type]] <- list(
    empirical = empirical_cov,
    theoretical = omega2 * H3_inv
  )
}
close(pb)  # Close progress bar
cat("\nSimulation completed!\n")

# ------------------------
# Visualization
# ------------------------

# Plot empirical vs theoretical covariance matrices
png("Hilbert_Covariance_Comparison.png", width = 1200, height = 800)
par(mfrow = c(2, 3))  # 2 rows, 3 columns

for (noise_type in noise_types) {
  
  # Empirical Covariance
  heatmap.2(
    results[[noise_type]]$empirical,
    main = paste(noise_type, "Empirical Covariance"),
    dendrogram = "none", Rowv = FALSE, Colv = FALSE,
    trace = "none", key = TRUE, symkey = FALSE,
    col = bluered(100),
    breaks = 101  # FIXED: breaks must be length(colors) + 1
  )
  
  # Theoretical Covariance
  heatmap.2(
    results[[noise_type]]$theoretical,
    main = paste(noise_type, "Theoretical H3^{-1}"),
    dendrogram = "none", Rowv = FALSE, Colv = FALSE,
    trace = "none", key = TRUE, symkey = FALSE,
    col = bluered(100),
    breaks = 101  # FIXED: breaks must be length(colors) + 1
  )
}

dev.off()
cat("Covariance comparison plots saved as 'Hilbert_Covariance_Comparison.png'.\n")


# ------------------------
# Convergence Diagnostics
# ------------------------

# Plot trajectory of T^{5/2}*(hat{beta}_2 - beta_2) vs T
png("Quadratic_Term_Convergence.png", width = 1200, height = 400)
par(mfrow = c(1, 3))  # 1 row, 3 plots

for (noise_type in noise_types) {
  
  set.seed(456)
  noise <- switch(
    noise_type,
    "Laplace" = rexp(max_T, 1/scale) - rexp(max_T, 1/scale),
    "Gaussian" = rnorm(max_T, sd = scale),
    "Cauchy" = rcauchy(max_T, scale = scale)
  )
  
  T_values <- seq(1000, max_T, by = 1000)
  beta2_errors <- sapply(T_values, function(T) {
    data <- generate_quadratic_data(T, beta_true, noise)
    fit <- rq(y ~ t + t2, data = data, tau = 0.5)
    T^(5/2) * (coef(fit)[3] - beta_true[3])  # Focus on beta2 (quadratic term)
  })
  
  plot(
    T_values, beta2_errors, type = "l",
    main = paste(noise_type, "Quadratic Term Error"),
    xlab = "T", ylab = expression(T^{5/2}*(hat(beta)[2] - beta[2])),
    col = "blue", lwd = 2
  )
  abline(h = 0, col = "red", lty = 2)
  grid()
}

dev.off()
cat("Convergence plots saved as 'Quadratic_Term_Convergence.png'.\n")



# Plot trajectory of T^{5/2}*(hat{beta}_2 - beta_2) vs T
png("Quadratic_Term_Convergence.png", width = 1200, height = 400)
par(mfrow = c(1, 3))  # 1 row, 3 plots

for (noise_type in noise_types) {
  
  set.seed(456)
  noise <- switch(
    noise_type,
    "Laplace" = rexp(max_T, 1/scale) - rexp(max_T, 1/scale),
    "Gaussian" = rnorm(max_T, sd = scale),
    "Cauchy" = rcauchy(max_T, scale = scale)
  )
  
  T_values <- seq(1000, max_T, by = 1000)
  n_T <- length(T_values)
  
  # Create a progress bar for T loop
  cat(sprintf("Starting convergence trajectory for %s noise...\n", noise_type))
  pb <- txtProgressBar(min = 0, max = n_T, style = 3)
  
  beta2_errors <- numeric(n_T)
  
  for (i in seq_along(T_values)) {
    T <- T_values[i]
    data <- generate_quadratic_data(T, beta_true, noise)
    fit <- rq(y ~ t + t2, data = data, tau = 0.5)
    beta2_errors[i] <- T^(5/2) * (coef(fit)[3] - beta_true[3])
    
    setTxtProgressBar(pb, i)  # Update progress bar
  }
  
  close(pb)  # Close progress bar after loop
  cat(sprintf("Convergence trajectory completed for %s noise.\n", noise_type))
  
  # Plot results
  plot(
    T_values, beta2_errors, type = "l",
    main = paste(noise_type, "Quadratic Term Error"),
    xlab = "T", ylab = expression(T^{5/2}*(hat(beta)[2] - beta[2])),
    col = "blue", lwd = 2
  )
  abline(h = 0, col = "red", lty = 2)
  grid()
}

dev.off()
cat("Convergence plots saved as 'Quadratic_Term_Convergence.png'.\n")


# ----------------------------------------
# Confidence Interval Coverage Analysis for beta2 (with Progress Bar and Base R)
# ----------------------------------------

cat("Starting confidence interval coverage analysis...\n")

# Setup parameters
alphas <- c(5/2, 5/2 - 0.1, 5/2 - 0.2)  # Different scaling exponents
critical_value <- 1.96
T_sample <- max_T  # Use the final sample size T = 1e5
n_seeds <- num_seeds

# Initialize storage
coverage_results <- data.frame()

total_steps <- length(noise_types) * length(alphas) * n_seeds
pb <- txtProgressBar(min = 0, max = total_steps, style = 3)  # Create progress bar
step_counter <- 0

for (noise_type in noise_types) {
  
  set.seed(789)  # Different seed for coverage analysis
  noise <- switch(
    noise_type,
    "Laplace" = rexp(T_sample, 1/scale) - rexp(T_sample, 1/scale),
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
  sigma_beta2 <- sqrt(omega2 * H3_inv[3, 3])  # Focus on variance of beta2
  
  for (alpha_val in alphas) {
    
    coverage_count <- 0
    
    for (seed in 1:n_seeds) {
      set.seed(seed + 1000)  # To ensure reproducibility but vary seeds
      
      # Generate data
      data <- generate_quadratic_data(T_sample, beta_true, noise)
      
      # Fit quantile regression
      fit <- rq(y ~ t + t2, data = data, tau = 0.5)
      beta2_hat <- coef(fit)[3]
      
      # Compute confidence interval
      lower_bound <- beta2_hat - critical_value * sigma_beta2 / T_sample^alpha_val
      upper_bound <- beta2_hat + critical_value * sigma_beta2 / T_sample^alpha_val
      
      # Check coverage
      if (beta_true[3] >= lower_bound && beta_true[3] <= upper_bound) {
        coverage_count <- coverage_count + 1
      }
      
      # Update progress bar
      step_counter <- step_counter + 1
      setTxtProgressBar(pb, step_counter)
    }
    
    # Store results
    coverage_rate <- coverage_count / n_seeds
    coverage_results <- rbind(
      coverage_results,
      data.frame(
        Noise_Type = noise_type,
        Alpha = round(alpha_val, 3),
        Coverage = round(coverage_rate, 3)
      )
    )
  }
}

close(pb)
cat("\nConfidence interval coverage analysis completed!\n")

# ------------------------
# Visualization with Base R
# ------------------------

png("Beta2_Coverage_Comparison.png", width = 1000, height = 600)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)

for (noise_type in noise_types) {
  
  # Subset results for current noise type
  subset_data <- subset(coverage_results, Noise_Type == noise_type)
  
  # Bar plot
  barplot(
    height = subset_data$Coverage,
    names.arg = subset_data$Alpha,
    ylim = c(0, 1),
    col = "skyblue",
    main = paste(noise_type, "Noise"),
    xlab = expression(alpha),
    ylab = "Coverage Probability",
    cex.names = 1.2,
    cex.lab = 1.2,
    cex.main = 1.4
  )
  
  # Add target line at 0.95
  abline(h = 0.95, col = "red", lty = 2, lwd = 2)
  
  # Add grid
  grid(nx = NA, ny = NULL)
}

dev.off()

cat("Coverage comparison plots saved as 'Beta2_Coverage_Comparison.png'.\n")
