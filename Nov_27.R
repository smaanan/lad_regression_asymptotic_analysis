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

# Function to compute theoretical variance
compute_sigma_squared <- function(h_inv) {
  h_inv[1, 1] + 2 * h_inv[1, 2] + h_inv[2, 2]
}

# Analyze variance convergence
analyze_variance_convergence <- function(sample_sizes, beta_true, density_types, f0_values, N, h_inv) {
  sigma_squared <- compute_sigma_squared(h_inv)
  results <- list()
  
  for (density_type in density_types) {
    f0 <- f0_values[density_type]
    density_results <- data.frame(T = numeric(), Variance = numeric(), RelativeError = numeric())
    
    for (T in sample_sizes) {
      z_vals <- numeric(N)
      
      for (i in 1:N) {
        data <- generate_polynomial_data(T, beta_true, p = 1, density_type)
        X <- data$X
        y <- data$y
        beta_hat <- fit_lad(X, y)
        z_vals[i] <- 2 * f0 * (sqrt(T) * (beta_hat[1] - beta_true[1]) + T^(3/2) * (beta_hat[2] - beta_true[2]))
      }
      
      variance <- var(z_vals)
      relative_error <- abs(variance - sigma_squared) / sigma_squared
      
      density_results <- rbind(density_results, data.frame(
        T = T, Variance = variance, RelativeError = relative_error
      ))
    }
    
    results[[density_type]] <- density_results
  }
  
  return(results)
}

set.seed(123)

sample_sizes <- c(50, 100, 200, 500, 1000, 2000, 5000)

N <- 5000  # Number of replications

noise_types <- c("gaussian", "laplace", "cauchy")

beta_true <- c(1, 2)  # True coefficients

f0_values <- c(gaussian = 1 / sqrt(2 * pi), laplace = 1 / 2, cauchy = 1 / pi)

h_inv <- compute_theoretical_hilbert_inv(p = 1)

# Analyze variance convergence
variance_results <- analyze_variance_convergence(sample_sizes, beta_true, noise_types, f0_values, N, h_inv)

plot_variance_absolute_difference <- function(variance_results, sample_sizes, sigma_squared, file_name) {
  # Open a PNG device
  png(file_name, width = 900, height = 600, res = 120)
  
  # Set up the plot with a log-scaled x-axis and y-axis
  plot(NULL, xlim = range(sample_sizes), 
       ylim = range(sapply(variance_results, function(x) abs(x$Variance - sigma_squared))),
       log = "xy", xlab = "Sample Size (T)", ylab = "Absolute Difference",
       main = "Convergence of Variances (Absolute Differences)", type = "n")
  
  # Colors for noise types
  colors <- c("red", "blue", "gray60")
  
  # Add lines and points for absolute differences for each noise type
  for (i in seq_along(noise_types)) {
    density_type <- noise_types[i]
    abs_diff <- abs(variance_results[[density_type]]$Variance - sigma_squared)
    points(sample_sizes, abs_diff, col = colors[i], pch = 19)
    lines(sample_sizes, abs_diff, col = colors[i], lty = i, lwd = 2)
  }
  
  # Add legend
  legend("topright", legend = str_to_title(noise_types), col = colors, lty = 1:length(noise_types), 
         pch = 19, bty = "n", lwd = 2)
  
  # Close the PNG device
  dev.off()
}

# Generate variance plot with base R
plot_variance_absolute_difference(variance_results, sample_sizes, sigma_squared, file_name = "BaseR_Variance_Convergence.png")



# Analyze variance convergence with outlier detection and debugging
analyze_variance_convergence_debug <- function(sample_sizes, beta_true, density_types, f0_values, N, h_inv) {
  sigma_squared <- compute_sigma_squared(h_inv)
  results <- list()
  
  for (density_type in density_types) {
    f0 <- f0_values[density_type]
    density_results <- data.frame(T = numeric(), Variance = numeric(), RelativeError = numeric())
    
    for (T in sample_sizes) {
      z_vals <- numeric(N)
      
      for (i in 1:N) {
        data <- generate_polynomial_data(T, beta_true, p = 1, density_type)
        X <- data$X
        y <- data$y
        beta_hat <- fit_lad(X, y)
        z_vals[i] <- 2 * f0 * (sqrt(T) * (beta_hat[1] - beta_true[1]) + T^(3/2) * (beta_hat[2] - beta_true[2]))
      }
      
      # Detect outliers and compute variance
      outlier_threshold <- quantile(z_vals, c(0.01, 0.99))  # 1% and 99% thresholds
      z_vals_filtered <- z_vals[z_vals >= outlier_threshold[1] & z_vals <= outlier_threshold[2]]
      
      variance <- var(z_vals_filtered)
      relative_error <- abs(variance - sigma_squared) / sigma_squared
      
      density_results <- rbind(density_results, data.frame(
        T = T, Variance = variance, RelativeError = relative_error
      ))
    }
    
    results[[density_type]] <- density_results
  }
  
  return(results)
}

# Analyze variance with debugging
variance_results_debug <- analyze_variance_convergence_debug(sample_sizes[-6], beta_true, noise_types, f0_values, N, h_inv)

plot_variance_absolute_difference(variance_results_debug, sample_sizes[-6], sigma_squared, file_name = "Debug_Variance_Convergence.png")











# Visualize Z_T distributions for Gaussian noise
plot_z_t_distributions <- function(sample_sizes, beta_true, density_type, f0_values, N) {
  f0 <- f0_values[density_type]
  par(mfrow = c(ceiling(length(sample_sizes) / 2), 2), mar = c(4, 4, 2, 1))
  
  for (T in sample_sizes) {
    z_vals <- numeric(N)
    
    for (i in 1:N) {
      data <- generate_polynomial_data(T, beta_true, p = 1, density_type)
      X <- data$X
      y <- data$y
      beta_hat <- fit_lad(X, y)
      z_vals[i] <- 2 * f0 * (sqrt(T) * (beta_hat[1] - beta_true[1]) + T^(3/2) * (beta_hat[2] - beta_true[2]))
    }
    
    hist(z_vals, breaks = 30, main = paste(density_type, "| T =", T), 
         xlab = "Z_T Values", col = "lightblue", border = "white")
  }
  
  par(mfrow = c(1, 1))
}

# Visualize Z_T distributions for Gaussian noise
plot_z_t_distributions(sample_sizes, beta_true, "gaussian", f0_values, N)

