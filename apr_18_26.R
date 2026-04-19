# ==============================
# Quantile Regression Simulation
# Estimated sparsity function f(0)
# + multiple taus + skewed distribution
# ==============================

# Required libraries
library(quantreg)
library(KernSmooth)
library(sn)   # Skew-normal

# Reproducibility
set.seed(123)

# ------------------------------
# Kernel density estimation of f(0)
# ------------------------------
estimate_f0 <- function(residuals) {
  h <- bw.SJ(residuals)
  kde <- bkde(residuals, bandwidth = h, kernel = "normal")
  f0_est <- approx(kde$x, kde$y, xout = 0)$y
  
  if (is.na(f0_est) || f0_est < 1e-10) {
    n <- length(residuals)
    f0_est <- 1/(n * h)
  }
  
  return(f0_est)
}

# ------------------------------
# Noise generator
# ------------------------------
generate_noise <- function(n, scale = 1, type = "Laplace") {
  switch(type,
         "Laplace"    = rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale),
         "Gaussian"   = rnorm(n, mean = 0, sd = scale),
         "Cauchy"     = rcauchy(n, location = 0, scale = scale),
         "SkewNormal" = rsn(n, xi = 0, omega = scale, alpha = 5),
         stop("Unsupported noise type"))
}

# ------------------------------
# True quantile of noise
# ------------------------------
true_noise_quantile <- function(tau, type = "Laplace", scale = 1) {
  switch(type,
         "Laplace" = {
           if (tau < 0.5) {
             scale * log(2 * tau)
           } else {
             -scale * log(2 * (1 - tau))
           }
         },
         "Gaussian"   = qnorm(tau, mean = 0, sd = scale),
         "Cauchy"     = qcauchy(tau, location = 0, scale = scale),
         "SkewNormal" = qsn(tau, xi = 0, omega = scale, alpha = 5),
         stop("Unsupported noise type"))
}

# ------------------------------
# Data generation
# ------------------------------
generate_data_model1 <- function(T, beta0, noise) {
  data.frame(y = beta0 + noise[1:T])
}

# ------------------------------
# Main simulation
# ------------------------------
run_simulation_estimated_sigma <- function() {
  
  beta0 <- 2
  alpha_values <- c(0.5, 0.4, 0.3, 0.2)
  tau_values <- c(0.5, 0.75)   # extended beyond median
  noise_types <- c("Laplace", "Gaussian", "Cauchy", "SkewNormal")
  T_values <- c(100, 500, 1000, 5000, 10000, 50000, 100000, 500000)
  num_simulations <- 1000
  
  results <- data.frame()
  
  cat("Starting simulations with estimated sparsity...\n")
  
  for (tau in tau_values) {
    
    cat("Processing tau =", tau, "\n")
    
    for (noise_type in noise_types) {
      
      cat("  Noise type:", noise_type, "\n")
      
      # TRUE quantile of the model
      true_q <- beta0 + true_noise_quantile(tau, type = noise_type, scale = 1)
      
      for (T in T_values) {
        
        coverage_matrix <- matrix(0, nrow = num_simulations, ncol = length(alpha_values))
        
        for (sim in 1:num_simulations) {
          
          # Generate data
          noise <- generate_noise(T, scale = 1, type = noise_type)
          data <- generate_data_model1(T, beta0, noise)
          
          # Quantile estimator
          beta_hat <- as.numeric(quantile(data$y, probs = tau, type = 7))
          
          # Residuals
          residuals <- data$y - beta_hat
          
          # Estimate f(0)
          f0_est <- estimate_f0(residuals)
          
          # Estimated sigma (correct for general tau)
          sigma_hat <- sqrt(tau * (1 - tau)) / f0_est
          
          # Coverage for each alpha
          for (j in seq_along(alpha_values)) {
            alpha <- alpha_values[j]
            
            margin <- 1.96 * sigma_hat / T^alpha
            lower <- beta_hat - margin
            upper <- beta_hat + margin
            
            coverage_matrix[sim, j] <- as.numeric(true_q >= lower & true_q <= upper)
          }
        }
        
        coverage_rates <- colMeans(coverage_matrix)
        
        for (j in seq_along(alpha_values)) {
          results <- rbind(results, data.frame(
            Tau = tau,
            Noise_Type = noise_type,
            T = T,
            Alpha = alpha_values[j],
            Coverage = coverage_rates[j]
          ))
        }
      }
    }
  }
  
  return(results)
}

# ------------------------------
# Run simulation
# ------------------------------
results_estimated <- run_simulation_estimated_sigma()

write.csv(results_estimated,
          "coverage_experiment_estimated_sigma_extended.csv",
          row.names = FALSE)

# ------------------------------
# Plotting
# ------------------------------
setEPS()
postscript("coverage_experiment_estimated_sigma_extended.eps",
           width = 9, height = 6)

# png("coverage_experiment_estimated_sigma_extended.png",
#     width = 2100, height = 1350, res = 300)

# Layout: rows = tau, columns = noise
tau_values <- c(0.5, 0.75)
noise_types <- c("Laplace", "Gaussian", "Cauchy", "SkewNormal")

par(mfrow = c(length(tau_values), length(noise_types)),
    mar = c(2, 2, 2, 1),
    oma = c(4, 4, 3, 1),
    cex = 0.75)

for (tau in tau_values) {
  
  for (noise_type in noise_types) {
    
    noise_data <- subset(results_estimated,
                         Noise_Type == noise_type & Tau == tau)
    
    plot(
      x = noise_data$T[noise_data$Alpha == 0.5],
      y = noise_data$Coverage[noise_data$Alpha == 0.5],
      type = "b", pch = 19, col = "blue", lty = 1,
      xlab = "",
      ylab = "",
      main = bquote(.(noise_type) * ", " * tau == .(tau)),
      ylim = c(0.9, 1.001),
      log = "x"
    )
    
    grid(col = "gray", lty = "dotted", lwd = 0.8)
    
    line_types <- c(2, 3, 4)
    point_types <- c(17, 18, 15)
    
    for (i in 2:4) {
      alpha <- c(0.5, 0.4, 0.3, 0.2)[i]
      
      lines(
        x = noise_data$T[noise_data$Alpha == alpha],
        y = noise_data$Coverage[noise_data$Alpha == alpha],
        type = "b",
        pch = point_types[i - 1],
        col = "red",
        lty = line_types[i - 1]
      )
    }
    
    abline(h = 0.95, col = "black", lty = 2)
    
    legend(
      "bottomright",
      legend = c(expression(alpha == 0.5),
                 expression(alpha == 0.4),
                 expression(alpha == 0.3),
                 expression(alpha == 0.2)),
      col = c("blue", rep("red", 3)),
      lty = c(1, line_types),
      pch = c(19, point_types),
      bg = "white",
      cex = 0.7
    )
  }
}

# Global axis labels
mtext("Sample Size (T)", side = 1, outer = TRUE, line = 2)
mtext("Empirical Coverage Probability", side = 2, outer = TRUE, line = 2)

dev.off()

cat("Simulation and plotting completed.\n")
