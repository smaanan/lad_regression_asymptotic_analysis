library(quantreg)
library(ellipse)
library(stringr)
library(MASS)

set.seed(123)
sample_sizes <- c(500, 1000, 2000)
N <- 1000
max_p <- 4
density_types <- c("gaussian", "laplace", "cauchy")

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

generate_polynomial_data <- function(T, beta_true, p, density_type, scale = 1) {
  e <- generate_noise(T, density_type, scale = scale)
  t <- 1:T
  X <- cbind(1, poly(t, degree = p, raw = TRUE))
  y <- X %*% beta_true + e
  return(list(X = X, y = y))
}

fit_lad <- function(X, y) {
  fit <- rq(y ~ X[, -1], tau = 0.5, method = "fn")
  return(coef(fit))
}

compute_theoretical_hilbert_inv <- function(p) {
  H <- matrix(0, nrow = p + 1, ncol = p + 1)
  for (i in 1:(p + 1)) for (j in 1:(p + 1)) H[i, j] <- 1 / (i + j - 1)
  return(solve(H))
}

compute_scaling_factors <- function(T, p) {
  return(T^((2 * (0:p) + 1) / 2))
}

analyze_variance_and_plot_ellipses <- function(sample_sizes, N, max_p, density_types) {
  variance_results <- data.frame(p = integer(), T = integer(), Density = character(), Asymptotic_Variance = numeric())
  eigen_data <- list()
  
  for (density_type in density_types) {
    file_name <- paste0("2_Most_Enhanced_Parameter_Convergence_Ellipses_", density_type, ".png")
    png(file_name, width = 1800, height = 1200, res = 150)
    par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
    
    colors <- c("blue", "red", "gray30")
    
    for (p in 1:max_p) {
      beta_true <- rep(1, p + 1)
      hilbert_inv <- compute_theoretical_hilbert_inv(p)
      
      f0 <- if (density_type == "gaussian") 1 / sqrt(2 * pi) else 1
      theoretical_cov <- hilbert_inv / (4 * f0^2)
      eig_theoretical <- eigen(theoretical_cov[1:2, 1:2])
      
      xlims <- c()
      ylims <- c()
      ellipses <- list()
      eigenvalues <- matrix(NA, nrow = length(sample_sizes), ncol = 2)
      eigenvectors <- list()
      
      for (idx in seq_along(sample_sizes)) {
        T <- sample_sizes[idx]
        color <- colors[idx]
        
        scaled_diffs <- matrix(0, nrow = N, ncol = p + 1)
        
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
        mean_ellipse <- colMeans(scaled_diffs[, 1:2])
        ellipses[[idx]] <- list(points = scaled_diffs[, 1:2], mean = mean_ellipse, cov = cov_ellipse, color = color)
        
        eig <- eigen(cov_ellipse)
        eigenvalues[idx, ] <- round(eig$values, 2)
        eigenvectors[[idx]] <- eig$vectors
        
        xlims <- range(c(xlims, range(scaled_diffs[, 1])))
        ylims <- range(c(ylims, range(scaled_diffs[, 2])))
      }
      
      plot(NULL, xlim = xlims, ylim = ylims, xlab = expression(T^{1/2} * (hat(beta)[0] - beta[0])),
           ylab = "", main = paste("Density:", str_to_title(density_type), "| Polynomial Order p =", p))
      title(ylab=expression(T^{3/2} * (hat(beta)[1] - beta[1])), line=2)
      
      for (idx in seq_along(ellipses)) {
        ellipse_data <- ellipses[[idx]]
        
        points(ellipse_data$points, pch = 20, col = rgb(col2rgb(ellipse_data$color)[1]/255, 
                                                        col2rgb(ellipse_data$color)[2]/255, 
                                                        col2rgb(ellipse_data$color)[3]/255, 0.2), cex = 0.3)
        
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
      
      theoretical_ellipse <- ellipse(theoretical_cov[1:2, 1:2], centre = c(0, 0), level = 0.95, npoints = 100)
      lines(theoretical_ellipse, col = "black", lty = 2, lwd = 2)
      
      arrows(0, 0, sqrt(eig_theoretical$values[1]) * eig_theoretical$vectors[1, 1],
             sqrt(eig_theoretical$values[1]) * eig_theoretical$vectors[2, 1],
             col = "black", lwd = 2, lty = 2, length = 0.1)
      arrows(0, 0, sqrt(eig_theoretical$values[2]) * eig_theoretical$vectors[1, 2],
             sqrt(eig_theoretical$values[2]) * eig_theoretical$vectors[2, 2],
             col = "black", lwd = 2, lty = 2, length = 0.1)
      
      legend_text <- cbind(
        paste("T =", sample_sizes),
        paste("λ1 =", eigenvalues[, 1]),
        paste("λ2 =", eigenvalues[, 2])
      )
      legend("topright", legend = as.vector(t(legend_text)), text.col = rep(colors, each = 3),
             bty = "o", cex = 1, text.font = 1, inset = c(0, 0))
      
      eigen_data[[paste(density_type, "p", p, sep = "_")]] <- list(
        sample_sizes = sample_sizes,
        eigenvalues = eigenvalues,
        eigenvectors = eigenvectors
      )
    }
    
    dev.off()
  }
  
  return(list(variance_results = variance_results, eigen_data = eigen_data))
}

analysis_results <- analyze_variance_and_plot_ellipses(sample_sizes, N, max_p, density_types)

variance_table <- analysis_results$variance_results
eigen_data <- analysis_results$eigen_data

print(variance_table)
print(eigen_data)
