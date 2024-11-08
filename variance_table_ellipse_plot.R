# Load necessary libraries
library(quantreg)
library(ellipse)
library(MASS)

# Set parameters
set.seed(123)
sample_sizes <- c(500, 1000, 2000)  # Increasing T to observe asymptotic behavior
N <- 1000  # Number of simulations
max_p <- 4  # Maximum polynomial order
density_types <- c("gaussian", "laplace")  # Types of noise distributions

# Helper function for noise generation
generate_noise <- function(T, density_type, scale = 1) {
  if (density_type == "gaussian") {
    return(rnorm(T, mean = 0, sd = scale))
  } else if (density_type == "laplace") {
    rlaplace <- function(n, scale = 1) rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale)
    return(rlaplace(T, scale = scale))
  }
}

# Generate polynomial data with specified noise
generate_polynomial_data <- function(T, beta_true, p, density_type, scale = 1) {
  e <- generate_noise(T, density_type, scale = scale)
  t <- 1:T
  X <- cbind(1, poly(t, degree = p, raw = TRUE))
  y <- X %*% beta_true + e
  return(list(X = X, y = y))
}

# Fit LAD model to data
fit_lad <- function(X, y) {
  fit <- rq(y ~ X[, -1], tau = 0.5, method = "fn")
  return(coef(fit))
}

# Compute theoretical Hilbert matrix inverse for asymptotic variance
compute_theoretical_hilbert_inv <- function(p) {
  H <- matrix(0, nrow = p + 1, ncol = p + 1)
  for (i in 1:(p + 1)) for (j in 1:(p + 1)) H[i, j] <- 1 / (i + j - 1)
  return(solve(H))
}

# Compute scaling factors based on T and polynomial order p
compute_scaling_factors <- function(T, p) {
  return(T^((2 * (0:p) + 1) / 2))
}

# Variance analysis and plotting function
analyze_variance_and_plot_ellipses <- function(sample_sizes, N, max_p, density_types) {
  variance_results <- data.frame(p = integer(), T = integer(), Density = character(), Asymptotic_Variance = numeric())
  
  for (density_type in density_types) {
    file_name <- paste0("Parameter_Convergence_Ellipses_", density_type, ".png")
    png(file_name, width = 1800, height = 1200, res = 150)
    par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))  # Set up 2x2 plot grid for each density type
    
    colors <- c("blue", "red", "gray70")  # Distinct colors for T = 500, 1000, 2000
    
    for (p in 1:max_p) {
      beta_true <- rep(1, p + 1)
      hilbert_inv <- compute_theoretical_hilbert_inv(p)
      
      # Determine plot limits dynamically based on the scaled differences
      xlims <- c()
      ylims <- c()
      ellipses <- list()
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
        f0 <- if (density_type == "gaussian") 1 / sqrt(2 * pi) else 1
        theoretical_var <- diag(hilbert_inv / (4 * f0^2))
        
        # Store results for comparison
        for (j in 1:(p + 1)) {
          variance_results <- rbind(variance_results, data.frame(
            p = p, T = T, Density = density_type, Asymptotic_Variance = theoretical_var[j]
          ))
        }
        
        # Save points for plotting ellipses and data points
        if (p >= 1) {
          cov_ellipse <- empirical_cov[1:2, 1:2]
          mean_ellipse <- colMeans(scaled_diffs[, 1:2])
          ellipses[[idx]] <- list(points = scaled_diffs[, 1:2], mean = mean_ellipse, cov = cov_ellipse, color = color)
          
          # Expand xlim and ylim based on data ranges
          xlims <- range(c(xlims, range(scaled_diffs[, 1])))
          ylims <- range(c(ylims, range(scaled_diffs[, 2])))
        }
      }
      
      # Plot with dynamic limits
      plot(NULL, xlim = xlims, ylim = ylims, xlab = expression(T^{1/2} * (hat(beta)[0] - beta[0])),
           ylab = "",
           main = paste("Density:", density_type, "| Polynomial Order p =", p))
      title(ylab=expression(T^{3/2} * (hat(beta)[1] - beta[1])), line=2)
      # Draw points and ellipses for each T
      for (ellipse_data in ellipses) {
        points(ellipse_data$points, pch = 20, col = rgb(col2rgb(ellipse_data$color)[1]/255, 
                                                        col2rgb(ellipse_data$color)[2]/255, 
                                                        col2rgb(ellipse_data$color)[3]/255, 0.2), 
               cex = 0.7)  # Smaller, more transparent points
        
        # Add confidence ellipse
        ellipse_points <- ellipse(ellipse_data$cov, centre = ellipse_data$mean, level = 0.95, npoints = 100)
        lines(ellipse_points, col = ellipse_data$color, lwd = 2)
      }
      
      legend("topright", legend = paste("T =", sample_sizes), col = colors, lty = 1, lwd = 2, bty = "n")
    }
    
    dev.off()  # Save the plot for the current density type
  }
  
  return(variance_results)
}

# Run analysis and save variance results for both density types
variance_table <- analyze_variance_and_plot_ellipses(sample_sizes, N, max_p, density_types)

# Print variance table
print(variance_table)

