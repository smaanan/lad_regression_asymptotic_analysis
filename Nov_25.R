# Load required libraries
library(quantreg)
library(stats)
library(knitr)

# Function to generate polynomial data
generate_polynomial_data <- function(T, beta_true, p, density_type, scale = 1) {
  e <- generate_noise(T, density_type, scale = scale)
  t <- 1:T
  X <- cbind(1, poly(t, degree = p, raw = TRUE))
  y <- X %*% beta_true + e
  return(list(X = X, y = y))
}

# Function to fit LAD model and retrieve coefficients
fit_lad <- function(X, y) {
  fit <- rq(y ~ X[, -1], tau = 0.5, method = "fn")
  return(coef(fit))
}

# Function to compute inverse Hilbert matrix
compute_theoretical_hilbert_inv <- function(p) {
  H <- matrix(0, nrow = p + 1, ncol = p + 1)
  for (i in 1:(p + 1)) for (j in 1:(p + 1)) H[i, j] <- 1 / (i + j - 1)
  return(solve(H))
}

# Function to compute theoretical variance
compute_sigma_squared <- function(h_inv) {
  h_inv[1, 1] + 2 * h_inv[1, 2] + h_inv[2, 2]
}

# Function to compute scaled Z_T
compute_scaled_Z_T <- function(T, beta_true, noise_type, f0, h_inv) {
  z_vals <- numeric(N)
  for (i in 1:N) {
    # Generate data
    data <- generate_polynomial_data(T, beta_true, p = 1, density_type = noise_type)
    X <- data$X
    y <- data$y
    
    # Fit LAD model
    beta_hat <- fit_lad(X, y)
    # Scale estimates
    z_vals[i] <- 2 * f0 * (sqrt(T) * (beta_hat[1] - beta_true[1]) + T^(3/2) * (beta_hat[2] - beta_true[2]))
  }
  return(z_vals)
}

# Parameters
sample_sizes <- seq(50, 5000, by = 50)  # Range of T to analyze
N <- 1000  # Number of replications
noise_types <- c("gaussian", "laplace", "cauchy")
beta_true <- c(1, 2)  # True coefficients
h_inv <- compute_theoretical_hilbert_inv(p = 1)
sigma_squared <- compute_sigma_squared(h_inv)

# Improved confidence tube definition and robustness for T*
results <- list()
summary_table <- data.frame(Noise = character(), T_star = numeric())

for (noise in noise_types) {
  f0 <- if (noise == "gaussian") 1 / sqrt(2 * pi) else if (noise == "laplace") 1 / 2 else 1  # Density at 0
  convergence_results <- data.frame(T = numeric(), T_star = numeric())
  T_star_found <- FALSE
  
  for (T in sample_sizes) {
    # Compute scaled Z_T
    z_vals <- compute_scaled_Z_T(T, beta_true, noise, f0, h_inv)
    empirical_cdf <- ecdf(z_vals)  # Empirical CDF of Z_T
    
    # Define dynamic x-range
    x_vals <- seq(min(z_vals) - 0.5, max(z_vals) + 0.5, length.out = 100)
    if (diff(range(x_vals)) < 1e-3) x_vals <- seq(-3, 3, length.out = 100)
    
    # Theoretical CDF and confidence tube
    theoretical_cdf <- function(x) pnorm(x, mean = 0, sd = sqrt(sigma_squared))
    upper_bound <- theoretical_cdf(x_vals) + 1.96 / sqrt(N)
    lower_bound <- theoretical_cdf(x_vals) - 1.96 / sqrt(N)
    
    # Check if empirical CDF falls within the tube
    emp_cdf_vals <- empirical_cdf(x_vals)
    within_tube <- all(emp_cdf_vals >= lower_bound & emp_cdf_vals <= upper_bound)
    
    if (within_tube) {
      if (!T_star_found) {
        T_star_found <- TRUE
        convergence_results <- rbind(convergence_results, data.frame(T = T, T_star = T))
      }
    }
  }
  
  if (!T_star_found) {
    convergence_results <- rbind(convergence_results, data.frame(T = NA, T_star = Inf))
    print(paste("No Convergence for", noise, "Noise"))
  }
  
  results[[noise]] <- convergence_results
  summary_table <- rbind(summary_table, data.frame(Noise = noise, T_star = ifelse(convergence_results$T_star[1] == Inf, "No Convergence", convergence_results$T_star[1])))
}

# Display the summary table
print(kable(summary_table, caption = "Summary Table of T*"))

# Visualization of convergence results
par(mfrow = c(1, length(noise_types)))
for (noise in noise_types) {
  if (all(results[[noise]]$T_star == Inf)) {
    plot.new()
    title(main = paste("No Convergence for", noise, "Noise"))
  } else {
    plot(results[[noise]]$T, results[[noise]]$T_star, type = "b", col = "blue",
         main = paste("Convergence for", noise, "Noise"), xlab = "T", ylab = "T*")
    abline(h = min(results[[noise]]$T_star, na.rm = TRUE), col = "red", lty = 2)
  }
}
