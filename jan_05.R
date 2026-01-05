# Required libraries
library(quantreg)
library(KernSmooth)

# For reproducibility
set.seed(123)

# Kernel density estimation of f(0)
estimate_f0 <- function(residuals) {
  # Use Silverman's rule for bandwidth
  h <- bw.SJ(residuals)
  # Kernel density estimation
  kde <- bkde(residuals, bandwidth = h, kernel = "normal")
  # Extract density at 0
  f0_est <- approx(kde$x, kde$y, xout = 0)$y
  
  # Avoid numerical issues
  if (is.na(f0_est) || f0_est < 1e-10) {
    n <- length(residuals)
    f0_est <- 1/(n * h)  # Fallback estimate
  }
  
  return(f0_est)
}

# Noise generator
generate_noise <- function(n, scale = 1, type = "Laplace") {
  switch(type,
         "Laplace" = rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale),
         "Gaussian" = rnorm(n, mean = 0, sd = scale),
         "Cauchy" = rcauchy(n, scale = scale),
         stop("Unsupported noise type"))
}

# Generate data
generate_data_model1 <- function(T, beta0, noise) {
  y <- beta0 + noise[1:T]
  return(data.frame(y = y))
}

# Main simulation with estimated sigma
run_simulation_with_estimated_sigma <- function() {
  beta0 <- 2
  alpha_values <- c(0.5, 0.4, 0.3, 0.2)
  noise_types <- c("Laplace", "Gaussian", "Cauchy")
  T_values <- c(100, 500, 1000, 5000, 10000, 50000, 100000, 500000)
  num_simulations <- 1000
  
  results <- data.frame()
  
  cat("Starting simulations with estimated sigma...\n")
  
  for (noise_type in noise_types) {
    cat("Processing noise type:", noise_type, "\n")
    
    for (T in T_values) {
      coverage_matrix <- matrix(0, nrow = num_simulations, ncol = length(alpha_values))
      
      for (sim in 1:num_simulations) {
        # Generate data
        noise <- generate_noise(T, scale = 1, type = noise_type)
        data <- generate_data_model1(T, beta0, noise)
        
        # Estimate beta (sample median)
        beta_hat <- median(data$y)
        
        # Compute residuals
        residuals <- data$y - beta_hat
        
        # Estimate f(0) using KDE
        f0_est <- estimate_f0(residuals)
        
        # Estimate sigma: sigma_hat = sqrt(tau*(1-tau))/f0_est
        # For tau=0.5: sqrt(0.5*0.5) = 0.5
        sigma_hat <- 0.5 / f0_est
        
        # Compute coverage for each alpha
        for (j in seq_along(alpha_values)) {
          alpha <- alpha_values[j]
          margin <- 1.96 * sigma_hat / T^alpha
          lower <- beta_hat - margin
          upper <- beta_hat + margin
          coverage_matrix[sim, j] <- as.numeric(beta0 >= lower & beta0 <= upper)
        }
      }
      
      # Compute empirical coverage rates
      coverage_rates <- colMeans(coverage_matrix)
      
      # Store results
      for (j in seq_along(alpha_values)) {
        results <- rbind(results, data.frame(
          Noise_Type = noise_type,
          T = T,
          Alpha = alpha_values[j],
          Coverage = coverage_rates[j]
        ))
      }
    }
  }
  
  return(results)
}

# Run simulation and save results
results_estimated <- run_simulation_with_estimated_sigma()
write.csv(results_estimated, "coverage_experiment_estimated_sigma.csv", row.names = FALSE)

# Create the plot
setEPS()
postscript("coverage_experiment_estimated_sigma.eps",
           width = 10, height = 4,
           family = "Helvetica")

par(mfrow = c(1, 3))

for (noise_type in c("Laplace", "Gaussian", "Cauchy")) {
  noise_data <- subset(results_estimated, Noise_Type == noise_type)
  
  plot(NA, NA,
       xlim = range(noise_data$T),
       ylim = c(0.9, 1.001),
       xlab = "Sample Size (T)",
       ylab = "Empirical Coverage Probability",
       # main = paste(noise_type, "Noise (estimated σ)"),
       main = substitute(paste(noise, " Noise (estimated ", sigma, ")"),
                         list(noise = noise_type)),
       log = "x")
  
  grid(col = "gray", lty = "dotted", lwd = 0.8)
  
  # Plot each alpha
  alpha_colors <- c("blue", "red", "red", "red")
  alpha_lty <- c(1, 2, 3, 4)
  alpha_pch <- c(19, 17, 18, 15)
  
  for (i in 1:4) {
    alpha <- c(0.5, 0.4, 0.3, 0.2)[i]
    sub_data <- noise_data[noise_data$Alpha == alpha, ]
    lines(sub_data$T, sub_data$Coverage,
          type = "b", pch = alpha_pch[i],
          col = alpha_colors[i], lty = alpha_lty[i])
  }
  
  abline(h = 0.95, col = "black", lty = 2)
  
  legend("bottomright",
         legend = c(expression(alpha == 0.5),
                    expression(alpha == 0.4),
                    expression(alpha == 0.3),
                    expression(alpha == 0.2)),
         col = alpha_colors, lty = alpha_lty,
         pch = alpha_pch, bg = "white")
}

dev.off()
