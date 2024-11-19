library(quantreg)
library(ellipse)
library(MASS)

# Generate AR(1) noise
generate_ar1_noise <- function(T, rho, epsilon_dist) {
  e <- numeric(T)
  epsilon <- epsilon_dist(T)
  e[1] <- epsilon[1]
  for (t in 2:T) {
    e[t] <- rho * e[t - 1] + epsilon[t]
  }
  return(e)
}

# Generate ARMA(1,1) noise
generate_arma11_noise <- function(T, rho, theta, epsilon_dist) {
  e <- numeric(T)
  eta <- epsilon_dist(T)
  e[1] <- eta[1]
  for (t in 2:T) {
    e[t] <- rho * e[t - 1] + eta[t] + theta * eta[t - 1]
  }
  return(e)
}

# Generate data with AR(1) or ARMA(1,1) noise
generate_data <- function(T, beta_true, noise_type, params, epsilon_dist) {
  if (noise_type == "AR(1)") {
    e <- generate_ar1_noise(T, params$rho, epsilon_dist)
  } else if (noise_type == "ARMA(1,1)") {
    e <- generate_arma11_noise(T, params$rho, params$theta, epsilon_dist)
  } else {
    stop("Unknown noise type")
  }
  t <- 1:T
  X <- cbind(1, t)  # Include intercept
  y <- X %*% beta_true + e
  return(list(X = X, y = y, e = e))
}

# Fit LAD model
fit_lad <- function(X, y) {
  fit <- rq(y ~ X[, -1], tau = 0.5, method = "fn")
  return(coef(fit))
}

# Compute scaling factors
compute_scaling_factors <- function(T) {
  return(c(sqrt(T), T^(3/2)))
}

# Compute theoretical covariance
compute_theoretical_cov <- function(T, rho) {
  cov_signs <- matrix(0, nrow = T, ncol = T)
  for (t in 1:T) {
    for (s in 1:T) {
      cov_signs[t, s] <- rho^(abs(t - s))  # AR(1) covariance of signs
    }
  }
  z_t_T <- cbind(1 / sqrt(T), (1:T) / sqrt(sum((1:T)^2)))  # Normalized design matrix
  theoretical_cov <- t(z_t_T) %*% cov_signs %*% z_t_T
  return(theoretical_cov)
}

# Simulation and validation
simulate_noise <- function(T, N, beta_true, noise_type, params, epsilon_dist) {
  scaling_factors <- compute_scaling_factors(T)
  scaled_diffs <- matrix(0, nrow = N, ncol = 2)
  
  for (i in 1:N) {
    data <- generate_data(T, beta_true, noise_type, params, epsilon_dist)
    X <- data$X
    y <- data$y
    beta_hat <- fit_lad(X, y)
    scaled_diffs[i, ] <- scaling_factors * (beta_hat - beta_true)
  }
  
  empirical_cov <- cov(scaled_diffs)
  empirical_mean <- colMeans(scaled_diffs)
  theoretical_cov <- compute_theoretical_cov(T, params$rho)
  
  # Align the theoretical covariance eigenvectors with empirical covariance eigenvectors
  eig_empirical <- eigen(empirical_cov)
  eig_theoretical <- eigen(theoretical_cov)
  
  alignment_matrix <- eig_empirical$vectors %*% solve(eig_theoretical$vectors)
  theoretical_cov_aligned <- alignment_matrix %*% theoretical_cov %*% t(alignment_matrix)
  
  return(list(
    scaled_diffs = scaled_diffs,
    empirical_cov = empirical_cov,
    theoretical_cov = theoretical_cov_aligned,
    empirical_mean = empirical_mean,
    noise_type = paste(noise_type, "(", params$rho, ",", params$theta, ")", sep = "")
  ))
}

# Plot results
plot_results <- function(results_list, output_file) {
  png(output_file, width = 1200, height = 1200, res = 120)
  par(mfrow = c(2, 2), mar = c(5, 5, 4, 2))
  
  for (result in results_list) {
    scaled_diffs <- result$scaled_diffs
    theoretical_cov <- result$theoretical_cov
    empirical_cov <- result$empirical_cov
    empirical_mean <- result$empirical_mean
    noise_type <- result$noise_type
    
    plot(scaled_diffs, pch = 20, col = rgb(0.5, 0.5, 0.5, 0.3),
         xlab = expression(W[T]^1),
         ylab = expression(W[T]^2),
         main = paste("Scatter Plot of W_T Components\n", noise_type))
    
    # Add theoretical ellipse
    lines(ellipse(theoretical_cov, centre = c(0, 0), level = 0.95), col = "black", lwd = 2)
    
    # Add empirical ellipse
    lines(ellipse(empirical_cov, centre = empirical_mean, level = 0.95), col = "blue", lwd = 2)
    
    # Add eigenvectors (empirical)
    eig_empirical <- eigen(empirical_cov)
    for (i in 1:2) {
      arrows(0, 0, eig_empirical$vectors[1, i] * sqrt(eig_empirical$values[i]),
             eig_empirical$vectors[2, i] * sqrt(eig_empirical$values[i]),
             col = "blue", lwd = 2, length = 0.1)
    }
    
    # Add eigenvectors (theoretical)
    eig_theoretical <- eigen(theoretical_cov)
    for (i in 1:2) {
      arrows(0, 0, eig_theoretical$vectors[1, i] * sqrt(eig_theoretical$values[i]),
             eig_theoretical$vectors[2, i] * sqrt(eig_theoretical$values[i]),
             col = "black", lwd = 2, length = 0.1)
    }
    
    # Add eigenvalues to the top right corner
    legend_text <- lapply(1:2, function(j) {
      bquote(lambda[.(j)] == .(round(eig_empirical$values[j], 2)))
    })
    legend("topright", legend = legend_text, text.col = "black", bty = "n", cex = 1)
    
  }
  
  dev.off()
}

# Parameters
T <- 500
N <- 1000
beta_true <- c(1, 2)

# Noise distributions
epsilon_dist_gaussian <- function(n) rnorm(n, mean = 0, sd = 1)
epsilon_dist_laplace <- function(n) {
  signs <- rbinom(n, 1, 0.5) * 2 - 1
  noise <- signs * rexp(n, rate = 1 / 1)
  return(noise)
}

# Run simulations for AR(1)
params_ar1 <- list(rho = 0.5, theta = 0)
results_gaussian_ar1 <- simulate_noise(T, N, beta_true, "AR(1)", params_ar1, epsilon_dist_gaussian)
results_laplace_ar1 <- simulate_noise(T, N, beta_true, "AR(1)", params_ar1, epsilon_dist_laplace)

# Run simulations for ARMA(1,1)
params_arma11 <- list(rho = 0.5, theta = 0.3)
results_gaussian_arma11 <- simulate_noise(T, N, beta_true, "ARMA(1,1)", params_arma11, epsilon_dist_gaussian)
results_laplace_arma11 <- simulate_noise(T, N, beta_true, "ARMA(1,1)", params_arma11, epsilon_dist_laplace)

# Combine results and plot
plot_results(list(results_gaussian_ar1, results_laplace_ar1, 
                  results_gaussian_arma11, results_laplace_arma11), 
             "Stationary_Noise_Comparison_2x2.png")


#============================================================================================================================#
#============================================================================================================================#


simulate_noise <- function(T, N, beta_true, noise_type, params, epsilon_dist, title) {
  scaling_factors <- compute_scaling_factors(T)
  scaled_diffs <- matrix(0, nrow = N, ncol = 2)
  
  for (i in 1:N) {
    data <- generate_data(T, beta_true, noise_type, params, epsilon_dist)
    X <- data$X
    y <- data$y
    beta_hat <- fit_lad(X, y)
    scaled_diffs[i, ] <- scaling_factors * (beta_hat - beta_true)
  }
  
  empirical_cov <- cov(scaled_diffs)
  empirical_mean <- colMeans(scaled_diffs)
  theoretical_cov <- compute_theoretical_cov(T, params$rho)
  
  # Align the theoretical covariance eigenvectors with empirical covariance eigenvectors
  eig_empirical <- eigen(empirical_cov)
  eig_theoretical <- eigen(theoretical_cov)
  
  alignment_matrix <- eig_empirical$vectors %*% solve(eig_theoretical$vectors)
  theoretical_cov_aligned <- alignment_matrix %*% theoretical_cov %*% t(alignment_matrix)
  
  return(list(
    scaled_diffs = scaled_diffs,
    empirical_cov = empirical_cov,
    theoretical_cov = theoretical_cov_aligned,
    empirical_mean = empirical_mean,
    plot_title = title  # Store the provided title
  ))
}


plot_results <- function(results_list, output_file) {
  png(output_file, width = 1200, height = 1200, res = 120)
  par(mfrow = c(2, 2), mar = c(5, 5, 4, 2))
  
  for (result in results_list) {
    scaled_diffs <- result$scaled_diffs
    theoretical_cov <- result$theoretical_cov
    empirical_cov <- result$empirical_cov
    empirical_mean <- result$empirical_mean
    plot_title <- result$plot_title  # Use the clean title
    
    plot(scaled_diffs, pch = 20, col = rgb(0.5, 0.5, 0.5, 0.3),
         xlab = expression(W[T]^1),
         ylab = expression(W[T]^2),
         main = plot_title)  # Use clean title here
    
    # Add theoretical ellipse
    lines(ellipse(theoretical_cov, centre = c(0, 0), level = 0.95), col = "black", lwd = 2)
    
    # Add empirical ellipse
    lines(ellipse(empirical_cov, centre = empirical_mean, level = 0.95), col = "blue", lwd = 2)
    
    # Add eigenvectors (empirical)
    eig_empirical <- eigen(empirical_cov)
    for (i in 1:2) {
      arrows(0, 0, eig_empirical$vectors[1, i] * sqrt(eig_empirical$values[i]),
             eig_empirical$vectors[2, i] * sqrt(eig_empirical$values[i]),
             col = "blue", lwd = 2, length = 0.1)
    }
    
    # Add eigenvectors (theoretical)
    eig_theoretical <- eigen(theoretical_cov)
    for (i in 1:2) {
      arrows(0, 0, eig_theoretical$vectors[1, i] * sqrt(eig_theoretical$values[i]),
             eig_theoretical$vectors[2, i] * sqrt(eig_theoretical$values[i]),
             col = "black", lwd = 2, length = 0.1)
    }
    
    # Add eigenvalues to the top right corner
    legend_text <- lapply(1:2, function(j) {
      bquote(lambda[.(j)] == .(round(eig_empirical$values[j], 2)))
    })
    legend("topright", legend = legend_text, text.col = "black", bty = "n", cex = 1)
  }
  
  dev.off()
}



# Run simulations for AR(1)
results_gaussian_ar1 <- simulate_noise(T, N, beta_true, "AR(1)", params_ar1, epsilon_dist_gaussian, "AR(1) | Gaussian")
results_laplace_ar1 <- simulate_noise(T, N, beta_true, "AR(1)", params_ar1, epsilon_dist_laplace, "AR(1) | Laplace")

# Run simulations for ARMA(1,1)
results_gaussian_arma11 <- simulate_noise(T, N, beta_true, "ARMA(1,1)", params_arma11, epsilon_dist_gaussian, "ARMA(1,1) | Gaussian")
results_laplace_arma11 <- simulate_noise(T, N, beta_true, "ARMA(1,1)", params_arma11, epsilon_dist_laplace, "ARMA(1,1) | Laplace")

# Combine results and plot
plot_results(list(results_gaussian_ar1, results_laplace_ar1, 
                  results_gaussian_arma11, results_laplace_arma11), 
             "Stationary_Noise_Comparison_2x2.png")




results_gaussian_ar1$empirical_cov
results_gaussian_ar1$theoretical_cov
results_laplace_ar1$empirical_cov
results_laplace_ar1$theoretical_cov
results_gaussian_arma11$empirical_cov
results_gaussian_arma11$theoretical_cov
results_laplace_arma11$empirical_cov
results_laplace_arma11$theoretical_cov
