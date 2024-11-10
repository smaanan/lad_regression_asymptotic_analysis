# Load necessary libraries
library(quantreg)
library(ellipse)
library(MASS)

# Set parameters
set.seed(123)
sample_sizes <- c(500, 1000, 2000)
N <- 1000
rho <- 0.5  # AR(1) parameter
beta_true <- c(1, 1)  # True beta values for p = 1
colors <- c("blue", "red", "gray30")

# Generate AR(1) noise
generate_ar1_noise <- function(T, rho) {
  e <- numeric(T)
  epsilon <- rnorm(T)
  e[1] <- epsilon[1]
  for (t in 2:T) {
    e[t] <- rho * e[t - 1] + epsilon[t]
  }
  return(e)
}

# Generate polynomial data with AR(1) noise for p = 1
generate_polynomial_data_ar1 <- function(T, beta_true, rho) {
  e <- generate_ar1_noise(T, rho)
  t <- 1:T
  X <- cbind(1, t)
  y <- X %*% beta_true + e
  return(list(X = X, y = y))
}

# Fit LAD model to data
fit_lad <- function(X, y) {
  fit <- rq(y ~ X[, -1], tau = 0.5, method = "fn")
  return(coef(fit))
}

# Scaling factors
compute_scaling_factors <- function(T) {
  return(c(sqrt(T), T^(3/2)))
}

# Analysis and plotting for AR(1) noise, p = 1
analyze_ar1_and_plot <- function(sample_sizes, N, rho) {
  png("AR1_Parameter_Convergence_Ellipse.png", width = 1800, height = 1200, res = 150)
  par(mfrow = c(1, 1), mar = c(5, 5, 4, 2))
  
  xlims <- c()
  ylims <- c()
  ellipses <- list()
  eigenvalues <- matrix(NA, nrow = length(sample_sizes), ncol = 2)
  eigenvectors <- list()
  
  for (idx in seq_along(sample_sizes)) {
    T <- sample_sizes[idx]
    color <- colors[idx]
    scaling_factors <- compute_scaling_factors(T)
    scaled_diffs <- matrix(0, nrow = N, ncol = 2)
    
    for (i in 1:N) {
      data <- generate_polynomial_data_ar1(T, beta_true, rho)
      X <- data$X
      y <- data$y
      beta_hat <- fit_lad(X, y)
      scaled_diffs[i, ] <- scaling_factors * (beta_hat - beta_true)
    }
    
    empirical_cov <- cov(scaled_diffs)
    cov_ellipse <- empirical_cov
    mean_ellipse <- colMeans(scaled_diffs)
    ellipses[[idx]] <- list(points = scaled_diffs, mean = mean_ellipse, cov = cov_ellipse, color = color)
    
    eig <- eigen(cov_ellipse)
    eigenvalues[idx, ] <- round(eig$values, 2)
    eigenvectors[[idx]] <- eig$vectors
    
    xlims <- range(c(xlims, range(scaled_diffs[, 1])))
    ylims <- range(c(ylims, range(scaled_diffs[, 2])))
  }
  
  plot(NULL, xlim = xlims, ylim = ylims,
       xlab = expression(T^{1/2} * (hat(beta)[0] - beta[0])),
       ylab = expression(T^{3/2} * (hat(beta)[1] - beta[1])),
       main = paste("AR(1) Noise with ρ =", rho))
  
  for (idx in seq_along(ellipses)) {
    ellipse_data <- ellipses[[idx]]
    
    points(ellipse_data$points, pch = 20, col = rgb(col2rgb(ellipse_data$color)[1]/255, 
                                                    col2rgb(ellipse_data$color)[2]/255, 
                                                    col2rgb(ellipse_data$color)[3]/255, 0.3), cex = 1)
    
    ellipse_points <- ellipse(ellipse_data$cov, centre = ellipse_data$mean, level = 0.95, npoints = 100)
    lines(ellipse_points, col = ellipse_data$color, lwd = 2)
    
    eigvecs <- eigenvectors[[idx]]
    eigvals <- eigenvalues[idx, ]
    arrows(ellipse_data$mean[1], ellipse_data$mean[2],
           ellipse_data$mean[1] + sqrt(eigvals[1]) * eigvecs[1, 1],
           ellipse_data$mean[2] + sqrt(eigvals[1]) * eigvecs[2, 1],
           col = ellipse_data$color, lwd = 2, length = 0.1)
    arrows(ellipse_data$mean[1], ellipse_data$mean[2],
           ellipse_data$mean[1] + sqrt(eigvals[2]) * eigvecs[1, 2],
           ellipse_data$mean[2] + sqrt(eigvals[2]) * eigvecs[2, 2],
           col = ellipse_data$color, lwd = 2, length = 0.1)
  }
  
  legend_text <- cbind(
    paste("T =", sample_sizes),
    paste("λ1 =", eigenvalues[, 1]),
    paste("λ2 =", eigenvalues[, 2])
  )
  legend("topright", legend = as.vector(t(legend_text)), text.col = rep(colors, each = 3),
         bty = "o", cex = 1, text.font = 1, inset = c(0, 0))
  
  dev.off()
}

# Run analysis and plot for AR(1) noise
analyze_ar1_and_plot(sample_sizes, N, rho)
