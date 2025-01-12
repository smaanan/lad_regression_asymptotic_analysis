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

# Parameters
beta0 <- 2
sigma0 <- 1  # Theoretical standard deviation for Laplace noise (adjust as needed for other noise types)
alpha_values <- seq(0.1, 0.4, by = 0.05)  # Alpha values to test
noise_types <- c("Laplace", "Gaussian", "Cauchy")
max_T <- 1e5  # Adjust for practical computation
seed_count <- 50
T_values <- seq(100, max_T, by = 100)

# Results storage
all_results <- list()

# Simulation loop for each noise type and alpha
for (noise_type in noise_types) {
  message(sprintf("Processing noise type: %s", noise_type))
  noise_results <- list()
  
  for (alpha in alpha_values) {
    message(sprintf("  Processing alpha: %.2f", alpha))
    empirical_probs <- numeric(length(T_values))
    
    for (i in seq_along(T_values)) {
      T <- T_values[i]
      threshold <- (1.96 * sigma0) * T^(-1/2)  # Threshold for comparison
      
      counts <- 0
      for (seed in 1:seed_count) {
        set.seed(seed)
        noise <- generate_noise(max_T, scale = 1, type = noise_type)
        data <- generate_data_model1(T, beta0, noise)
        beta0_hat <- compute_beta0_hat(data)
        
        # Check if the estimate falls within the threshold
        if (abs(beta0_hat - beta0) <= threshold) {
          counts <- counts + 1
        }
      }
      
      # Calculate empirical probability
      empirical_probs[i] <- counts / seed_count
    }
    
    # Store results for this alpha
    noise_results[[sprintf("Alpha_%.2f", alpha)]] <- data.frame(T = T_values, Prob = empirical_probs)
  }
  
  all_results[[noise_type]] <- noise_results
}

# Save results to CSV
for (noise_type in names(all_results)) {
  for (alpha_name in names(all_results[[noise_type]])) {
    file_name <- sprintf("empirical_probs_%s_%s.csv", noise_type, alpha_name)
    write.csv(all_results[[noise_type]][[alpha_name]], file_name, row.names = FALSE)
    message(sprintf("Results saved to %s", file_name))
  }
}

# Plotting
png("empirical_probabilities.png", width = 1200, height = 800, res = 120)
par(mfrow = c(length(alpha_values), length(noise_types)), mar = c(4, 4, 2, 1))

for (noise_type in names(all_results)) {
  for (alpha_name in names(all_results[[noise_type]])) {
    data <- all_results[[noise_type]][[alpha_name]]
    plot(
      data$T, data$Prob,
      type = "l",
      col = "blue",
      xlab = "T",
      ylab = "Empirical Probability",
      main = sprintf("%s, %s", noise_type, alpha_name),
      ylim = c(0, 1)
    )
    abline(h = 0.95, col = "red", lty = 2, lwd = 1.5)  # Theoretical 95% line
    grid()
  }
}

dev.off()
message("Empirical probability plots saved as 'empirical_probabilities.png'.")
