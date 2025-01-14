library(quantreg)

# Noise generator with variance adjustment
generate_noise <- function(n, scale = 1, type = "Laplace", sigma_factor = 1) {
  adjusted_scale <- scale * sqrt(sigma_factor)  # Adjust scale based on sigma_factor
  if (type == "Laplace") {
    return(rexp(n, rate = 1 / adjusted_scale) - rexp(n, rate = 1 / adjusted_scale))
  } else if (type == "Gaussian") {
    return(rnorm(n, mean = 0, sd = adjusted_scale))
  } else if (type == "Cauchy") {
    return(rcauchy(n, scale = adjusted_scale))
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

# Compute T(alpha) for a given noise trajectory
compute_T_alpha <- function(alpha, beta0, noise, max_T, N, sigma_factor) {
  for (T in seq(100, max_T, by = 100)) {
    abs_diff <- replicate(N, {
      fixed_noise <- generate_noise(T, scale = 1, type = "Laplace", sigma_factor = sigma_factor)  # Adjusted noise
      data <- generate_data_model1(T, beta0, fixed_noise)
      abs(compute_beta0_hat(data) - beta0)
    })
    if (all(abs_diff < T^(-alpha))) {
      return(T)
    }
  }
  return(NA)
}

# Compute max(T^{1/2}|hat(beta_0) - beta_0|) for T >= T(alpha)
compute_max_half_diff <- function(beta0, noise, T_alpha, max_T, sigma_factor) {
  if (is.na(T_alpha)) return(NA)  # Return NA if T_alpha is not found
  T_values <- seq(T_alpha, max_T, by = 100)
  pb <- txtProgressBar(min = 0, max = length(T_values), style = 3)  # Progress bar for T values
  max_T_half_diff <- max(sapply(seq_along(T_values), function(i) {
    T <- T_values[i]
    fixed_noise <- generate_noise(T, scale = 1, type = "Laplace", sigma_factor = sigma_factor)  # Adjusted noise
    data <- generate_data_model1(T, beta0, fixed_noise)
    abs_hat_beta <- abs(compute_beta0_hat(data) - beta0)
    setTxtProgressBar(pb, i)  # Update progress bar
    sqrt(T) * abs_hat_beta
  }))
  close(pb)  # Close progress bar
  return(max_T_half_diff)
}

# Parameters
beta0 <- 2
sigma_factor <- 0.5  # Adjusted variance (use this to change the variance of the noise)
max_T <- 1e6
seed_count <- 50  # Use a large number of seeds
alpha <- 1/4  # Desired alpha value
noise_types <- c("Laplace", "Gaussian", "Cauchy")

# Initialize results storage
results <- data.frame(Noise_Type = character(), Seed = integer(), Max_T_Half_Diff = numeric())

# Main analysis loop
cat("Starting simulations with adjusted variance...\n")
pb_outer <- txtProgressBar(min = 0, max = length(noise_types), style = 3)  # Progress bar for noise types
for (noise_type_index in seq_along(noise_types)) {
  noise_type <- noise_types[noise_type_index]
  cat(sprintf("Processing %s noise...\n", noise_type))
  
  pb_inner <- txtProgressBar(min = 0, max = seed_count, style = 3)  # Progress bar for seeds
  for (i in 1:seed_count) {
    seed <- sample.int(1e6, 1)  # Random seed
    set.seed(seed)
    fixed_noise <- generate_noise(max_T, scale = 1, type = noise_type, sigma_factor = sigma_factor)  # Adjusted noise
    
    # Compute T(alpha)
    T_alpha <- compute_T_alpha(alpha, beta0, fixed_noise, max_T, 100, sigma_factor)  # N set to 100 as an example
    if (is.na(T_alpha)) {
      cat(sprintf("  Seed: %d, T(alpha) not found, skipping...\n", seed))
      next
    }
    
    # Compute maximum T^{1/2}|hat(beta_0) - beta_0|
    max_diff <- compute_max_half_diff(beta0, fixed_noise, T_alpha, max_T, sigma_factor)
    cat(sprintf("  Seed: %d, T(alpha): %d, Max_T_Half_Diff: %.4f\n", seed, T_alpha, max_diff))
    
    # Store results
    results <- rbind(results, data.frame(Noise_Type = noise_type, Seed = seed, Max_T_Half_Diff = max_diff))
    setTxtProgressBar(pb_inner, i)  # Update progress bar for seeds
  }
  close(pb_inner)  # Close progress bar for seeds
  setTxtProgressBar(pb_outer, noise_type_index)  # Update progress bar for noise types
}
close(pb_outer)  # Close progress bar for noise types

# Save results
write.csv(results, "max_T_half_diff_results_with_adjusted_variance.csv", row.names = FALSE)
cat("Results saved to 'max_T_half_diff_results_with_adjusted_variance.csv'.\n")

# Load results
results <- read.csv("max_T_half_diff_results_with_adjusted_variance.csv")

# Ensure Noise_Type is a factor for consistent ordering
results$Noise_Type <- factor(results$Noise_Type, levels = c("Laplace", "Gaussian", "Cauchy"))

# Define plot layout and parameters
png("max_T_half_diff_plots_with_adjusted_variance.png", width = 1200, height = 600, res = 120)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)  # Set 1x3 layout

# Define labels for the noise types
noise_labels <- levels(results$Noise_Type)

for (i in seq_along(noise_labels)) {
  # Filter data for the current noise type
  noise_type <- noise_labels[i]
  noise_data <- results[results$Noise_Type == noise_type, ]
  
  # Calculate the average
  avg_value <- mean(noise_data$Max_T_Half_Diff, na.rm = TRUE)
  
  # Create scatter plot for this noise type
  plot(
    x = 1:nrow(noise_data), 
    y = noise_data$Max_T_Half_Diff, 
    col = "blue",  # All dots are blue
    pch = 16, 
    xlab = "Seed Index", 
    ylab = expression(max(T^{1/2} * "|" * hat(beta)[0](T) - beta[0] * "|")),
    main = paste(noise_type, "Noise"),
    ylim = range(results$Max_T_Half_Diff, na.rm = TRUE)
  )
  
  # Add average line
  abline(h = avg_value, col = "red", lty = 3, lwd = 2)
  
  # Add grid for better readability
  grid()
  
  # Add legend for both dots and average line
  legend(
    "topright", 
    legend = c("Max Values", sprintf("Avg: %.4f", avg_value)), 
    col = c("blue", "red"), 
    pch = c(16, NA), 
    lty = c(NA, 3), 
    bty = "o", 
    lwd = c(NA, 2)
  )
}

# Close the plotting device
dev.off()

cat("Plots with adjusted variance saved as 'max_T_half_diff_plots_with_adjusted_variance.png'.\n")
