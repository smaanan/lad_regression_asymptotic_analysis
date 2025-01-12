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

# Analyze T^{1/2}|hat(beta_0) - beta_0| and T^{1/4}|hat(beta_0) - beta_0| for T >= T_alpha
analyze_trajectory <- function(beta0, noise, T_alpha, max_T) {
  T_values <- seq(T_alpha, max_T, by = 100)
  pb <- txtProgressBar(min = 0, max = length(T_values), style = 3)  # Initialize progress bar
  results <- lapply(seq_along(T_values), function(i) {
    T <- T_values[i]
    data <- generate_data_model1(T, beta0, noise)
    abs_hat_beta <- abs(compute_beta0_hat(data) - beta0)
    setTxtProgressBar(pb, i)  # Update progress bar
    list(T_half = sqrt(T) * abs_hat_beta, T_quarter = T^(1/4) * abs_hat_beta)
  })
  close(pb)  # Close progress bar
  
  T_half_abs_diff <- sapply(results, function(res) res$T_half)  # Use explicit naming
  T_quarter_abs_diff <- sapply(results, function(res) res$T_quarter)  # Use explicit naming
  return(data.frame(T = T_values, T_half_abs_diff = T_half_abs_diff, T_quarter_abs_diff = T_quarter_abs_diff))
}

# Parameters
alpha <- 1/4
beta0 <- 2
scale <- 1
noise_types <- c("Laplace", "Gaussian", "Cauchy")
max_T <- 1e6
seeds <- c(123, 456, 789)

# Main analysis loop
all_results <- list()

for (noise_type in noise_types) {
  message(sprintf("Processing %s noise...", noise_type))
  noise_results <- list()
  
  for (seed_index in seq_along(seeds)) {
    seed <- seeds[seed_index]
    message(sprintf("  Seed %d (%d/%d)...", seed, seed_index, length(seeds)))
    set.seed(seed)
    fixed_noise <- generate_noise(max_T, scale = scale, type = noise_type)
    
    # Compute T(alpha, epsilon) and analyze trajectories
    T_alpha <- 100  # Start analyzing from T = 100
    trajectory_results <- analyze_trajectory(beta0, fixed_noise, T_alpha, max_T)
    trajectory_results$Seed <- seed  # Add seed identifier
    noise_results[[paste0("Seed_", seed)]] <- trajectory_results
  }
  
  all_results[[noise_type]] <- noise_results
}



# Set up output image
png("T_scaling_trajectories_full.png", width = 1200, height = 800, res = 120)
par(mfrow = c(3, 2), mar = c(5, 5, 4, 2) + 0.1)  # Adjust layout for 3x2 grid

# Define colors for seeds
seed_colors <- c("red", "black", "blue")

# Loop through noise types
for (noise_type in names(all_results)) {
  noise_data <- all_results[[noise_type]]
  
  # Plot T^{1/2} scale
  for (seed_index in seq_along(seeds)) {
    seed_name <- paste0("Seed_", seeds[seed_index])
    data <- noise_data[[seed_name]]
    
    if (seed_index == 1) {
      # First trajectory initializes the plot
      plot(data$T, data$T_half_abs_diff, type = "l", col = seed_colors[seed_index],
           xlab = "T", ylab = expression(T^{1/2} * "|" * hat(beta)[0](T) - beta[0] * "|"),
           main = paste(noise_type, "Noise (T^{1/2})"),
           ylim = range(sapply(noise_data, function(d) d$T_half_abs_diff)))
    } else {
      # Overlay additional trajectories
      lines(data$T, data$T_half_abs_diff, col = seed_colors[seed_index])
    }
  }
  legend("topright", legend = paste("Seed", seeds), lty = 1, col = seed_colors, bty = "n")
  
  # Plot T^{1/4} scale
  for (seed_index in seq_along(seeds)) {
    seed_name <- paste0("Seed_", seeds[seed_index])
    data <- noise_data[[seed_name]]
    
    if (seed_index == 1) {
      # First trajectory initializes the plot
      plot(data$T, data$T_quarter_abs_diff, type = "l", col = seed_colors[seed_index],
           xlab = "T", ylab = expression(T^{1/4} * "|" * hat(beta)[0](T) - beta[0] * "|"),
           main = paste(noise_type, "Noise (T^{1/4})"),
           ylim = range(sapply(noise_data, function(d) d$T_quarter_abs_diff)))
    } else {
      # Overlay additional trajectories
      lines(data$T, data$T_quarter_abs_diff, col = seed_colors[seed_index])
    }
  }
  legend("topright", legend = paste("Seed", seeds), lty = 1, col = seed_colors, bty = "n")
}

# Close the plotting device
dev.off()



# Set up output image
png("T_half_trajectory_single_seed.png", width = 1200, height = 500, res = 120)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)  # Adjust layout for 1x3 grid

# Define the seed to plot
single_seed <- 123
seed_color <- "blue"

# Loop through noise types
for (noise_type in names(all_results)) {
  # Retrieve data for the specified seed
  seed_name <- paste0("Seed_", single_seed)
  data <- all_results[[noise_type]][[seed_name]]
  
  # Plot T^{1/2} scale trajectory for the specified seed
  plot(
    data$T, 
    data$T_half_abs_diff, 
    type = "l", 
    col = seed_color, 
    lwd = 1, 
    xlab = "T", 
    ylab = expression(T^{1/2} * "|" * hat(beta)[0](T) - beta[0] * "|"),
    main = paste(noise_type, "Noise"),
    ylim = range(data$T_half_abs_diff, na.rm = TRUE)
  )
  
  # Add grid for better readability
  grid()
}

# Close the plotting device
dev.off()

cat("Trajectory plots for T^{1/2} saved as 'T_half_trajectory_single_seed.png'.\n")





# Set up output image
png("T_quarter_trajectory_all_seeds.png", width = 1200, height = 500, res = 120)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)  # Adjust layout for 1x3 grid

# Define colors for the seeds
seed_colors <- c("red", "black", "blue")
seed_labels <- c("Seed 123", "Seed 456", "Seed 789")

# Loop through noise types
for (noise_type in names(all_results)) {
  # Initialize the plot for the first seed
  for (seed_index in seq_along(seeds)) {
    seed <- seeds[seed_index]
    seed_name <- paste0("Seed_", seed)
    data <- all_results[[noise_type]][[seed_name]]
    
    if (seed_index == 1) {
      # Create the base plot for the first trajectory
      plot(
        data$T, 
        data$T_quarter_abs_diff, 
        type = "l", 
        col = seed_colors[seed_index], 
        lwd = 1, 
        xlab = "T", 
        ylab = expression(T^{1/4} * "|" * hat(beta)[0](T) - beta[0] * "|"),
        main = paste(noise_type, "Noise"),
        ylim = range(unlist(lapply(all_results[[noise_type]], function(d) d$T_quarter_abs_diff)), na.rm = TRUE)
      )
    } else {
      # Add other trajectories to the same plot
      lines(data$T, data$T_quarter_abs_diff, col = seed_colors[seed_index], lwd = 1)
    }
  }
  
  # Add a legend to the plot
  legend(
    "topright", 
    legend = seed_labels, 
    col = seed_colors, 
    lty = 1, 
    bty = "n", 
    lwd = 1
  )
  
  # Add grid for readability
  grid()
}

# Close the plotting device
dev.off()

cat("Trajectory plots for T^{1/4} saved as 'T_quarter_trajectory_all_seeds.png'.\n")
