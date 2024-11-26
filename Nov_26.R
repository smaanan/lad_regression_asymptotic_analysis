# Load required libraries
library(quantreg)
library(stringr)

# Function to generate noise
generate_noise <- function(T, density_type, scale = 1) {
  if (density_type == "gaussian") {
    return(rnorm(T, mean = 0, sd = scale))
  } else if (density_type == "laplace") {
    return(rexp(T, rate = 1 / scale) - rexp(T, rate = 1 / scale))
  } else if (density_type == "cauchy") {
    return(rcauchy(T, location = 0, scale = scale))
  } else {
    stop("Unknown density type!")
  }
}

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
  for (i in 1:(p + 1)) {
    for (j in 1:(p + 1)) {
      H[i, j] <- 1 / (i + j - 1)
    }
  }
  return(solve(H))
}

# Function to compute the theoretical variance
compute_sigma_squared <- function(h_inv) {
  h_inv[1, 1] + 2 * h_inv[1, 2] + h_inv[2, 2]
}

# Function to compute the scaled variable
compute_scaled_variable <- function(T, beta_true, density_type, f0) {
  z_vals <- numeric(N)
  for (i in 1:N) {
    data <- generate_polynomial_data(T, beta_true, p = 1, density_type = density_type)
    X <- data$X
    y <- data$y
    beta_hat <- fit_lad(X, y)
    z_vals[i] <- 2 * f0 * (sqrt(T) * (beta_hat[1] - beta_true[1]) + T^(3/2) * (beta_hat[2] - beta_true[2]))
  }
  return(z_vals)
}

# Parameters
sample_sizes <- seq(50, 5000, by = 50)  # Range of T to analyze
N <- 1000  # Number of replications
noise_types <- c("gaussian", "laplace", "cauchy")
beta_true <- c(1, 2)  # True coefficients
f0_values <- c(gaussian = 1 / sqrt(2 * pi), laplace = 1 / 2, cauchy = 1 / pi)
h_inv <- compute_theoretical_hilbert_inv(p = 1)
sigma_squared <- compute_sigma_squared(h_inv)

# Results storage
results <- list()

for (noise in noise_types) {
  f0 <- f0_values[noise]
  noise_results <- list()  # Initialize a list to store results for this noise type
  
  for (T in sample_sizes) {
    z_vals <- compute_scaled_variable(T, beta_true, noise, f0)
    empirical_cdf <- ecdf(z_vals)
    
    # Define x-range dynamically
    x_vals <- seq(min(z_vals) - 0.5, max(z_vals) + 0.5, length.out = 100)
    theoretical_cdf <- function(x) pnorm(x, mean = 0, sd = sqrt(sigma_squared))
    upper_bound <- theoretical_cdf(x_vals) + 1.96 / sqrt(N)
    lower_bound <- theoretical_cdf(x_vals) - 1.96 / sqrt(N)
    
    # Check if the empirical CDF falls within the confidence tube
    emp_cdf_vals <- empirical_cdf(x_vals)
    within_tube <- all(emp_cdf_vals >= lower_bound & emp_cdf_vals <= upper_bound)
    
    # Append results to the list
    noise_results[[as.character(T)]] <- list(
      T = T,
      Converged = within_tube,
      Empirical_CDF = empirical_cdf
    )
  }
  results[[noise]] <- noise_results
}

# Save the plot as a PNG file
png("Empirical_vs_Theoretical_CDFs.png", width = 1200, height = 900, res = 120)

# Visualization of empirical vs. theoretical CDFs for all noise types and selected T values
selected_Ts <- c(50, 500, 5000)  # Example T values for visualization
noise_types <- c("gaussian", "laplace", "cauchy")  # Noise types

# Create a 3x3 plotting layout
par(mfrow = c(length(noise_types), length(selected_Ts)), mar = c(4, 4, 2, 1))

for (noise in noise_types) {
  for (T in selected_Ts) {
    empirical_cdf <- results[[noise]][[as.character(T)]]$Empirical_CDF
    x_vals <- seq(-3 * sqrt(sigma_squared), 3 * sqrt(sigma_squared), length.out = 100)
    
    # Compute theoretical CDF and bounds
    theoretical_cdf_vals <- pnorm(x_vals, mean = 0, sd = sqrt(sigma_squared))
    upper_bound <- theoretical_cdf_vals + 1.96 / sqrt(N)
    lower_bound <- theoretical_cdf_vals - 1.96 / sqrt(N)
    
    # Determine ylim range dynamically
    ylim_range <- range(c(empirical_cdf(x_vals), upper_bound, lower_bound))
    
    # Plot
    plot(x_vals, empirical_cdf(x_vals), type = "l", col = "blue", lwd = 2,
         main = paste(str_to_title(noise), "| T =", T),
         xlab = expression(Scaled~Variable~(Z[T])), ylab = "CDF",
         ylim = ylim_range)
    lines(x_vals, theoretical_cdf_vals, col = "red", lwd = 2, lty = 2)
    lines(x_vals, upper_bound, col = "black", lty = 3)
    lines(x_vals, lower_bound, col = "black", lty = 3)
    
    # Add legend to the first plot in each row
    if (T == selected_Ts[1]) {
      legend("topleft", legend = c("Empirical CDF", "Theoretical CDF", "Confidence Tube"),
             col = c("blue", "red", "black"), lty = c(1, 2, 3), bty = "n")
    }
  }
}

# Reset plot layout
par(mfrow = c(1, 1))

# Close the PNG device
dev.off()
