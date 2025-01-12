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

# Generate data for Model 2: y_t = beta0 + beta1 * t + e_t
generate_data_model2 <- function(T, beta0, beta1, noise) {
  t <- 1:T  # Time indices
  y <- beta0 + beta1 * t + noise[1:T]
  return(data.frame(y = y, t = t))
}

# LAD estimator for beta_1
compute_beta1_hat <- function(data) {
  model <- rq(y ~ t, data = data)  # LAD regression
  return(coef(model)["t"])  # Extract the slope coefficient (beta_1)
}

# Compute max(T^{3/2}|hat(beta_1) - beta_1|) for T <= max_T
compute_max_three_halves_diff <- function(beta1, noise, max_T) {
  T_values <- seq(100, max_T, by = 100)
  pb <- txtProgressBar(min = 0, max = length(T_values), style = 3)  # Progress bar for T values
  max_T_three_halves_diff <- max(sapply(seq_along(T_values), function(i) {
    T <- T_values[i]
    data <- generate_data_model2(T, beta0 = 2, beta1 = beta1, noise)
    abs_hat_beta1 <- abs(compute_beta1_hat(data) - beta1)
    setTxtProgressBar(pb, i)  # Update progress bar
    T^(3/2) * abs_hat_beta1
  }))
  close(pb)  # Close progress bar
  return(max_T_three_halves_diff)
}

# Parameters
beta0 <- 2
beta1 <- 1
scale <- 1
noise_types <- c("Laplace", "Gaussian", "Cauchy")
max_T <- 1e6
seed_count <- 50  # Use a large number of seeds

# Initialize results storage
results <- data.frame(Noise_Type = character(), Seed = integer(), Max_T_Three_Halves_Diff = numeric())

# Main analysis loop
cat("Starting simulations for Model 2...\n")
pb_outer <- txtProgressBar(min = 0, max = length(noise_types), style = 3)  # Progress bar for noise types
for (noise_type_index in seq_along(noise_types)) {
  noise_type <- noise_types[noise_type_index]
  cat(sprintf("Processing %s noise...\n", noise_type))
  
  pb_inner <- txtProgressBar(min = 0, max = seed_count, style = 3)  # Progress bar for seeds
  for (i in 1:seed_count) {
    seed <- sample.int(1e6, 1)  # Random seed
    set.seed(seed)
    fixed_noise <- generate_noise(max_T, scale = scale, type = noise_type)
    
    # Compute maximum T^{3/2}|hat(beta_1) - beta_1|
    max_diff <- compute_max_three_halves_diff(beta1, fixed_noise, max_T)
    cat(sprintf("  Seed: %d, Max_T_Three_Halves_Diff: %.4f\n", seed, max_diff))
    
    # Store results
    results <- rbind(results, data.frame(Noise_Type = noise_type, Seed = seed, Max_T_Three_Halves_Diff = max_diff))
    setTxtProgressBar(pb_inner, i)  # Update progress bar for seeds
  }
  close(pb_inner)  # Close progress bar for seeds
  setTxtProgressBar(pb_outer, noise_type_index)  # Update progress bar for noise types
}
close(pb_outer)  # Close progress bar for noise types

# Save results
write.csv(results, "max_T_three_halves_diff_results.csv", row.names = FALSE)
cat("Results saved to 'max_T_three_halves_diff_results.csv'.\n")

# Load results
results <- read.csv("max_T_three_halves_diff_results.csv")

# Ensure Noise_Type is a factor for consistent ordering
results$Noise_Type <- factor(results$Noise_Type, levels = c("Laplace", "Gaussian", "Cauchy"))

# Define plot layout and parameters
png("max_T_three_halves_diff_plots_with_avg.png", width = 1200, height = 600, res = 120)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)  # Set 1x3 layout

# Define labels for the noise types
noise_labels <- levels(results$Noise_Type)

for (i in seq_along(noise_labels)) {
  # Filter data for the current noise type
  noise_type <- noise_labels[i]
  noise_data <- results[results$Noise_Type == noise_type, ]
  
  # Calculate the average
  avg_value <- mean(noise_data$Max_T_Three_Halves_Diff, na.rm = TRUE)
  
  # Create scatter plot for this noise type
  plot(
    x = 1:nrow(noise_data), 
    y = noise_data$Max_T_Three_Halves_Diff, 
    col = "blue",  # All dots are blue
    pch = 16, 
    xlab = "Seed Index", 
    ylab = expression(max(T^{3/2} * "|" * hat(beta)[1](T) - beta[1] * "|")),
    main = paste(noise_type, "Noise"),
    ylim = range(results$Max_T_Three_Halves_Diff, na.rm = TRUE)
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

cat("Plots with averages and legend saved as 'max_T_three_halves_diff_plots_with_avg.png'.\n")
