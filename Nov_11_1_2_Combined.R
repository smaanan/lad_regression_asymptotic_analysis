# Load required libraries
library(quantreg)
library(ellipse)
library(stringr)
library(MASS)

# Set random seed for reproducibility
set.seed(123)

# Define parameters
sample_sizes <- 5000
N <- 1000
max_p <- 2
density_types <- c("gaussian", "laplace", "cauchy")

# Function to generate noise based on density type
generate_noise <- function(T, density_type, scale = 1) {
  if (density_type == "gaussian") {
    return(rnorm(T, mean = 0, sd = scale))
  } else if (density_type == "laplace") {
    rlaplace <- function(n, scale = 1) rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale)
    return(rlaplace(T, scale = scale))
  } else if (density_type == "cauchy") {
    return(rcauchy(T, location = 0, scale = scale))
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
  for (i in 1:(p + 1)) for (j in 1:(p + 1)) H[i, j] <- 1 / (i + j - 1)
  return(solve(H))
}

# Function to compute scaling factors for covariance
compute_scaling_factors <- function(T, p) {
  return(T^((2 * (0:p) + 1) / 2))
}

# Combined function to analyze variance, save results, and create plots
analyze_variance_and_save_plots <- function(sample_sizes, N, max_p, density_types) {
  results_list <- list()
  
  # Set up the 3x2 plotting grid
  png("Combined_Asymptotic_Covariance_Analysis.png", width = 1200, height = 1200, res = 150)
  par(mfrow = c(3, 2), mar = c(4, 4, 2, 1))
  
  for (density_type in density_types) {
    density_results <- list()
    
    for (p in 1:max_p) {
      beta_true <- rep(1, p + 1)
      hilbert_inv <- compute_theoretical_hilbert_inv(p)
      
      f0 <- if (density_type == "gaussian") 1 / sqrt(2 * pi) else 1
      theoretical_cov <- hilbert_inv / (4 * f0^2)
      eig_theoretical <- eigen(theoretical_cov[1:2, 1:2])
      
      scaled_diffs <- matrix(0, nrow = N, ncol = p + 1)
      
      for (T in sample_sizes) {
        for (i in 1:N) {
          data <- generate_polynomial_data(T, beta_true, p, density_type)
          X <- data$X
          y <- data$y
          beta_hat <- fit_lad(X, y)
          scaling_factors <- compute_scaling_factors(T, p)
          scaled_diffs[i, ] <- scaling_factors * (beta_hat - beta_true)
        }
        
        empirical_cov <- cov(scaled_diffs)
        cov_ellipse <- empirical_cov[1:2, 1:2]
        mean_scaled_diffs <- colMeans(scaled_diffs)
        
        eig <- eigen(empirical_cov)
        
        density_results[[paste0("p_", p, "_T_", T)]] <- list(
          mean_scaled_diffs = mean_scaled_diffs,
          empirical_cov = empirical_cov,
          eigenvalues = eig$values,
          eigenvectors = eig$vectors
        )
        
        # Plotting
        plot(NULL, xlim = range(scaled_diffs[, 1]), ylim = range(scaled_diffs[, 2]), 
             xlab = expression(T^{1/2} * (hat(beta)[0] - beta[0])),
             ylab = "", main = paste(str_to_title(density_type), "| p =", p))
        title(ylab = expression(T^{3/2} * (hat(beta)[1] - beta[1])), line = 2)
        
        points(scaled_diffs[, 1:2], pch = 20, col = rgb(0, 0, 0, 0.1), cex = 0.5)
        
        ellipse_points <- ellipse(cov_ellipse, centre = mean_scaled_diffs, level = 0.95, npoints = 100)
        lines(ellipse_points, col = "blue", lwd = 2, lty = 2)
        
        arrows(mean_scaled_diffs[1], mean_scaled_diffs[2], 
               mean_scaled_diffs[1] + sqrt(eig$values[1]) * eig$vectors[1, 1],
               mean_scaled_diffs[2] + sqrt(eig$values[1]) * eig$vectors[2, 1], 
               col = "blue", lwd = 2, length = 0.1)
        
        arrows(mean_scaled_diffs[1], mean_scaled_diffs[2], 
               mean_scaled_diffs[1] + sqrt(eig$values[2]) * eig$vectors[1, 2],
               mean_scaled_diffs[2] + sqrt(eig$values[2]) * eig$vectors[2, 2], 
               col = "blue", lwd = 2, length = 0.1)
        
        # Plot theoretical ellipse
        theoretical_ellipse <- ellipse(theoretical_cov[1:2, 1:2], centre = c(0, 0), level = 0.95, npoints = 100)
        lines(theoretical_ellipse, col = "black", lty = 2, lwd = 2)
        
        arrows(0, 0, sqrt(eig_theoretical$values[1]) * eig_theoretical$vectors[1, 1],
               sqrt(eig_theoretical$values[1]) * eig_theoretical$vectors[2, 1],
               col = "black", lwd = 2, length = 0.1)
        arrows(0, 0, sqrt(eig_theoretical$values[2]) * eig_theoretical$vectors[1, 2],
               sqrt(eig_theoretical$values[2]) * eig_theoretical$vectors[2, 2],
               col = "black", lwd = 2, length = 0.1)
      }
    }
    
    results_list[[density_type]] <- density_results
  }
  
  dev.off()
  
  return(results_list)
}

# Run analysis and save results
analysis_results <- analyze_variance_and_save_plots(sample_sizes, N, max_p, density_types)

# Optionally, save results to file for later access
save(analysis_results, file = "Asymptotic_Covariance_Analysis_Results.RData")

# Load and print results
load("Asymptotic_Covariance_Analysis_Results.RData")
print(analysis_results)
