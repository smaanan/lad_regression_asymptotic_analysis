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
sigma0 <- 1  # Adjust as needed for different noise types
alpha_values <- seq(0.01, 0.5, by = 0.01)  # Wide range of alpha values
noise_types <- c("Laplace", "Gaussian", "Cauchy")
max_T <- 1e5
seed_count <- 50
T_values <- seq(10, max_T, by = 10)

# Filter alpha values where (1.96 * sigma0)^{1 / (1/2 - alpha)} <= max_T
alpha_conditions <- (1.96 * sigma0)^(1 / (1/2 - alpha_values)) <= max_T
valid_alpha <- alpha_values[alpha_conditions]
cat("Valid alpha values:", valid_alpha, "\n")

sample_alpha <- seq(0.3, 0.4, by = 0.05)
# Results storage
all_results <- list()

# Simulation loop for each noise type and alpha
for (noise_type in noise_types) {
  message(sprintf("Processing noise type: %s", noise_type))
  noise_results <- list()
  
  for (alpha in sample_alpha) {
    message(sprintf("  Processing alpha: %.2f", alpha))
    T_upper_limit <- (1.96 * sigma0)^(1 / (1/2 - alpha))
    empirical_probs <- numeric(length(T_values))
    
    for (i in seq_along(T_values)) {
      T <- T_values[i]
      if (T > T_upper_limit) next  # Skip if T exceeds the upper limit
      threshold <- (1.96 * sigma0) * T^(-1/2)
      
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
    noise_results[[sprintf("Alpha_%.2f", alpha)]] <- data.frame(
      T = T_values[T_values <= T_upper_limit],
      Prob = empirical_probs[T_values <= T_upper_limit]
    )
  }
  
  all_results[[noise_type]] <- noise_results
}

# Save valid alpha values and corresponding T ranges
valid_alpha_df <- data.frame(
  Alpha = valid_alpha,
  T_Lower = (1.96 * sigma0)^(1 / (1/2 - valid_alpha)),
  T_Upper = max_T
)
write.csv(valid_alpha_df, "valid_alpha_values.csv", row.names = FALSE)
cat("Valid alpha values and ranges saved to 'valid_alpha_values.csv'.\n")

# Save results to CSV
for (noise_type in names(all_results)) {
  for (alpha_name in names(all_results[[noise_type]])) {
    file_name <- sprintf("empirical_probs_%s_%s.csv", noise_type, alpha_name)
    write.csv(all_results[[noise_type]][[alpha_name]], file_name, row.names = FALSE)
    message(sprintf("Results saved to %s", file_name))
  }
}

# Plotting empirical probabilities
png("empirical_probabilities_adjusted.png", width = 1200, height = 800, res = 120)
par(mfrow = c(length(sample_alpha), length(noise_types)), mar = c(4, 4, 2, 1))  # Grid layout for plots

for (noise_type in names(all_results)) {
  for (alpha_name in names(all_results[[noise_type]])) {
    data <- all_results[[noise_type]][[alpha_name]]
    
    # Check if data is empty
    if (nrow(data) == 0) {
      message(sprintf("Skipping plot for %s, %s: No valid data", noise_type, alpha_name))
      next
    }
    
    # Plot the empirical probabilities
    plot(
      data$T, data$Prob,
      type = "l",               # Line plot
      col = "blue",             # Line color
      xlab = "T",               # X-axis label
      ylab = "Empirical Probability", # Y-axis label
      main = sprintf("%s, %s", noise_type, alpha_name), # Title
      ylim = c(0, 1)            # Limit Y-axis from 0 to 1
    )
    abline(h = 0.95, col = "red", lty = 2, lwd = 1.5)  # Add 95% reference line
    grid()  # Add grid for readability
    
    # Add diagnostic information
    message(sprintf("Plotted for %s, %s: T range = [%d, %d]", 
                    noise_type, alpha_name, 
                    min(data$T, na.rm = TRUE), max(data$T, na.rm = TRUE)))
  }
}

dev.off()  # Save the plot
message("Empirical probability plots saved as 'empirical_probabilities_adjusted.png'.")





# Plotting empirical probabilities
png("empirical_probabilities_adjusted.png", width = 1200, height = 800, res = 120)
par(mfrow = c(length(sample_alpha), length(noise_types)), mar = c(4, 4, 2, 1))  # Grid layout for plots

for (noise_type in names(all_results)) {
  for (alpha_name in names(all_results[[noise_type]])) {
    data <- all_results[[noise_type]][[alpha_name]]
    
    # Check if data is empty
    if (nrow(data) == 0) {
      message(sprintf("Skipping plot for %s, %s: No valid data", noise_type, alpha_name))
      next
    }
    
    # Extract alpha value from alpha_name
    alpha_value <- as.numeric(sub("Alpha_", "", alpha_name))
    
    # Calculate the average empirical probability
    avg_prob <- mean(data$Prob, na.rm = TRUE)
    
    # Plot the empirical probabilities as points
    plot(
      data$T, data$Prob,
      type = "p",               # Points instead of lines
      pch = 20,                 # Filled circles
      col = "gray",             # Point color
      xlab = "T",               # X-axis label
      ylab = "Empirical Probability", # Y-axis label
      main = sprintf("%s (α = %.2f)", noise_type, alpha_value), # Title as an expression
      ylim = c(0, 1)            # Limit Y-axis from 0 to 1
    )
    
    # Add the 0.95 reference line
    abline(h = 0.95, col = "red", lty = 2, lwd = 1.5)
    grid()  # Add grid for readability
    # Add the average empirical probability line
    abline(h = avg_prob, col = "black", lty = 2, lwd = 1.5)
    
    # Add a legend
    legend(
      "bottomright", 
      legend = c("Empirical Probabilities", "Threshold (0.95)", "Average"),
      col = c("gray", "red", "black"),
      pch = c(20, NA, NA),       # Points for data, lines for others
      lty = c(NA, 2, 2),         # No line for points, dashed for threshold
      lwd = c(NA, 1.5, 1.5),     # Line widths
      bty = "o"                  # No box around the legend
    )
    
    # Add diagnostic information
    message(sprintf("Plotted for %s (α = %.2f): T range = [%d, %d], Avg Prob = %.4f", 
                    noise_type, alpha_value, 
                    min(data$T, na.rm = TRUE), max(data$T, na.rm = TRUE), avg_prob))
  }
}

dev.off()  # Save the plot
message("Empirical probability plots saved as 'empirical_probabilities_adjusted.png'.")
