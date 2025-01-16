# Required libraries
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

# Function to compute max(T^{1/2} * (hat(beta_0) - beta_0)) for T >= T_c
compute_max_signed_diff <- function(beta0, max_T, noise, T_c) {
  T_values <- seq(T_c, max_T, by = 100)
  pb <- txtProgressBar(min = 0, max = length(T_values), style = 3)  # Progress bar for T values
  
  max_diff <- max(sapply(seq_along(T_values), function(i) {
    T <- T_values[i]
    data <- generate_data_model1(T, beta0, noise)
    sqrt(T) * (compute_beta0_hat(data) - beta0)
    setTxtProgressBar(pb, i)  # Update progress bar for each T value
  }))
  
  close(pb)  # Close progress bar
  return(max_diff)
}

# Parameters
beta0 <- 2
max_T <- 500000  # Maximum T
seed_count <- 3  # Number of seeds
T_c_values <- c(100, 1000, 5000, 10000, 20000, 30000, 40000, 50000)
noise_types <- c("Laplace", "Gaussian", "Cauchy")

# Storage for combined results
results_combined <- data.frame(T_c = integer(), Seed = integer(), Noise_Type = character(), Variance_Type = character(), Max_Diff = numeric())

# Set up the progress bar
total_iterations <- length(noise_types) * length(T_c_values) * seed_count * 2  # Multiplied by 2 for both variance types
pb <- txtProgressBar(min = 0, max = total_iterations, style = 3)

seeds <- sample.int(1e6, 3)  # Random seed

# Main loop for all noise types and variance types
iteration <- 0  # Initialize iteration count


for (noise_type in noise_types) {
  cat(sprintf("Processing noise: %s...\n", noise_type))  # Message for current noise type
  for (T_c in T_c_values) {
    cat(sprintf("  T_c: %d...\n", T_c))  # Message for current T_c value
    for (i in 1:seed_count) {
      
      # seed <- sample.int(1e6, 1)  # Random seed
      
      cat(sprintf("Seed: %d...\n", seeds[i]))  # Message for current seed
      
      set.seed(seeds[i])
      
      # Generate noise for original variance
      fixed_noise_original <- generate_noise(max_T, scale = 1, type = noise_type)
      max_diff_original <- compute_max_signed_diff(beta0, max_T, fixed_noise_original, T_c)
      results_combined <- rbind(results_combined, data.frame(T_c = T_c, Seed = seeds[i], Noise_Type = noise_type, Variance_Type = "Original", Max_Diff = max_diff_original))
      
      # Generate noise for reduced variance
      fixed_noise_reduced <- generate_noise(max_T, scale = 0.1, type = noise_type)
      max_diff_reduced <- compute_max_signed_diff(beta0, max_T, fixed_noise_reduced, T_c)
      results_combined <- rbind(results_combined, data.frame(T_c = T_c, Seed = seeds[i], Noise_Type = noise_type, Variance_Type = "Reduced", Max_Diff = max_diff_reduced))
      
      # Update progress bar
      iteration <- iteration + 2  # Increment by 2 for each variance type
      setTxtProgressBar(pb, iteration)
    }
  }
}

# Close the progress bar
close(pb)

cat("All results generated successfully.\n")

# Plotting results using base R
png("max_signed_diff_combined.png", width = 1200, height = 500, res = 120)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)  # 1x3 layout

for (noise_type in noise_types) {
  # Filter data for the current noise type
  noise_data <- results_combined[results_combined$Noise_Type == noise_type, ]
  
  # Define the plot limits
  ylim_range <- range(noise_data$Max_Diff, na.rm = TRUE)
  xlim_range <- range(T_c_values)
  
  # Create an empty plot
  plot(NULL,
       xlim = xlim_range,
       ylim = ylim_range,
       xlab = expression(T[c]),
       ylab = expression(max(sqrt(T) * (hat(beta)[0] - beta[0]))),
       main = paste(noise_type, "Noise"))
  
  # Plot trajectories for each variance type and seed
  colors <- c("blue", "red")  # Color for Original and Reduced
  ltys <- c(1, 2)             # Line types for Original and Reduced
  variance_types <- unique(noise_data$Variance_Type)
  
  for (var_idx in seq_along(variance_types)) {
    var_type <- variance_types[var_idx]
    var_data <- noise_data[noise_data$Variance_Type == var_type, ]
    
    for (seed in unique(var_data$Seed)) {
      seed_data <- var_data[var_data$Seed == seed, ]
      lines(seed_data$T_c, seed_data$Max_Diff, col = colors[var_idx], lty = ltys[var_idx])
    }
  }
  
  # Add a legend
  legend("topright", legend = variance_types, col = colors, lty = ltys, bty = "n")
}

# Close the plotting device
dev.off()

cat("Combined plots saved as 'max_signed_diff_combined.png'.\n")
