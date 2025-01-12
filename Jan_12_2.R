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

# Analyze T^{3/2}|hat(beta_1) - beta_1| and T^{1}|hat(beta_1) - beta_1| for T >= T_alpha
analyze_trajectory_model2 <- function(beta0, beta1, noise, T_alpha, max_T) {
  T_values <- seq(T_alpha, max_T, by = 100)
  pb <- txtProgressBar(min = 0, max = length(T_values), style = 3)  # Initialize progress bar
  results <- lapply(seq_along(T_values), function(i) {
    T <- T_values[i]
    data <- generate_data_model2(T, beta0, beta1, noise)
    abs_hat_beta1 <- abs(compute_beta1_hat(data) - beta1)
    setTxtProgressBar(pb, i)  # Update progress bar
    list(T_three_halves = T^(3/2) * abs_hat_beta1, T_one = T * abs_hat_beta1)
  })
  close(pb)  # Close progress bar
  
  T_three_halves_abs_diff <- sapply(results, function(res) res$T_three_halves)
  T_one_abs_diff <- sapply(results, function(res) res$T_one)
  return(data.frame(T = T_values, T_three_halves_abs_diff = T_three_halves_abs_diff, T_one_abs_diff = T_one_abs_diff))
}

# Parameters
beta0 <- 2
beta1 <- 0.5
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
    
    # Analyze trajectories for Model 2
    T_alpha <- 100  # Start analyzing from T = 100
    trajectory_results <- analyze_trajectory_model2(beta0, beta1, fixed_noise, T_alpha, max_T)
    trajectory_results$Seed <- seed  # Add seed identifier
    noise_results[[paste0("Seed_", seed)]] <- trajectory_results
  }
  
  all_results[[noise_type]] <- noise_results
}

# Visualization: Trajectories for T^{3/2}|hat(beta_1) - beta_1|

# Set up output image
png("T_three_halves_trajectory_all_seeds_model2.png", width = 1200, height = 500, res = 120)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)  # Adjust layout for 1x3 grid

# Define colors for the seeds
seed_colors <- c("red", "black", "blue")
seed_labels <- c("Seed 123", "Seed 456", "Seed 789")

# Loop through noise types
for (noise_type in names(all_results)) {
  noise_data <- all_results[[noise_type]]
  
  # Plot T^{3/2} scale
  for (seed_index in seq_along(seeds)) {
    seed <- seeds[seed_index]
    seed_name <- paste0("Seed_", seed)
    data <- noise_data[[seed_name]]
    
    if (seed_index == 1) {
      # Create the base plot for the first trajectory
      plot(
        data$T, 
        data$T_three_halves_abs_diff, 
        type = "l", 
        col = seed_colors[seed_index], 
        lwd = 1, 
        xlab = "T", 
        ylab = expression(T^{3/2} * "|" * hat(beta)[1](T) - beta[1] * "|"),
        main = paste(noise_type, "Noise"),
        ylim = range(unlist(lapply(noise_data, function(d) d$T_three_halves_abs_diff)), na.rm = TRUE)
      )
    } else {
      # Add other trajectories to the same plot
      lines(data$T, data$T_three_halves_abs_diff, col = seed_colors[seed_index], lwd = 1)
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

cat("Trajectory plots for T^{3/2} saved as 'T_three_halves_trajectory_all_seeds_model2.png'.\n")
