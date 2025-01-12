library(quantreg)

# Noise generator
generate_noise <- function(n, scale = 1, type = "Laplace") {
  if (type == "Laplace") {
    return(rexp(n, rate = 1 / scale) - rexp(n, rate = 1 / scale))
  } else if (type == "Gaussian") {
    return(rnorm(n, mean = 0, sd = scale))
  } else if (type == "Cauchy") {
    return(rcauchy(n, scale = scale))
  } else {
    stop("Unsupported noise type")
  }
}

# Generate data for Model 1: y_t = beta0 + e_t
generate_data_model1 <- function(T, beta0, noise) {
  y <- beta0 + noise[1:T]
  return(data.frame(y = y))
}

# LAD estimator for beta_0
compute_beta0_hat <- function(data) {
  return(median(data$y))
}

# Perform hypothesis test with txtProgressBar
perform_hypothesis_test <- function(beta0, noise_type, max_T, sigma0, power_threshold, alpha = 0.05) {
  T_values <- seq(100, max_T, by = 100)
  critical_value <- qnorm(1 - alpha / 2)  # Two-tailed critical value
  power_results <- data.frame(T = numeric(), Power = numeric())
  
  # Initialize progress bar
  pb <- txtProgressBar(min = 0, max = length(T_values), style = 3)
  
  for (i in seq_along(T_values)) {
    T <- T_values[i]
    set.seed(123)  # For reproducibility
    noise <- generate_noise(T, type = noise_type)
    data <- generate_data_model1(T, beta0, noise)
    T_half_error <- sqrt(T) * (compute_beta0_hat(data) - beta0)
    
    # Test under H0
    reject_H0 <- abs(T_half_error) > critical_value
    
    # Simulate for H1
    sim_errors <- replicate(1000, {
      noise_sim <- generate_noise(T, type = noise_type)
      data_sim <- generate_data_model1(T, beta0, noise_sim)
      sqrt(T) * (compute_beta0_hat(data_sim) - beta0)
    })
    power <- mean(abs(sim_errors) > critical_value)
    
    # Store power
    power_results <- rbind(power_results, data.frame(T = T, Power = power))
    
    # Update progress bar
    setTxtProgressBar(pb, i)
    
    # Stop if power exceeds the threshold
    if (power > power_threshold) {
      break
    }
  }
  
  close(pb)
  return(power_results)
}

# Parameters
beta0 <- 2
scale <- 1
sigma0 <- 1 / (2 * dnorm(0))  # Example for Gaussian noise
noise_types <- c("Laplace", "Gaussian", "Cauchy")  # Noise types to test
max_T <- 1e5
power_threshold <- 0.9  # Power threshold

# Run hypothesis test for all noise types
results_list <- list()
for (noise_type in noise_types) {
  cat(sprintf("Running hypothesis test for %s noise...\n", noise_type))
  results_list[[noise_type]] <- perform_hypothesis_test(beta0, noise_type, max_T, sigma0, power_threshold)
}

# Plot power curves for all noise types
png("power_curves_hypothesis_test.png", width = 1200, height = 400, res = 120)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)  # Set 1x3 layout

for (noise_type in noise_types) {
  results <- results_list[[noise_type]]
  
  plot(
    results$T, results$Power, type = "l", col = "blue", lwd = 2,
    xlab = "T", ylab = "Power",
    main = paste("Power vs. T (", noise_type, "Noise)", sep = ""),
    ylim = c(0, 1)
  )
  abline(h = power_threshold, col = "red", lty = 2, lwd = 2)
  grid()
  legend("bottomright", legend = c("Power", sprintf("Threshold = %.2f", power_threshold)),
         col = c("blue", "red"), lty = c(1, 2), lwd = c(2, 2), bty = "n")
}

dev.off()
cat("Power curves saved as 'power_curves_hypothesis_test.png'.\n")
