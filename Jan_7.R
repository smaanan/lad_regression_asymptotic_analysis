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

# Compute T(alpha) for a given noise trajectory
compute_T_alpha <- function(alpha, beta0, noise, max_T, N) {
  for (T in seq(100, max_T, by = 100)) {
    abs_diff <- replicate(N, {
      data <- generate_data_model1(T, beta0, noise)
      abs(compute_beta0_hat(data) - beta0)
    })
    if (all(abs_diff < T^(-alpha))) {
      return(T)
    }
  }
  return(NA)
}

# Analyze T^{1/2}|hat(beta_0) - beta_0| for T >= T(alpha)
analyze_trajectory <- function(beta0, noise, T_alpha, max_T) {
  T_values <- seq(T_alpha, max_T, by = 100)
  T_half_abs_diff <- sapply(T_values, function(T) {
    data <- generate_data_model1(T, beta0, noise)
    sqrt(T) * abs(compute_beta0_hat(data) - beta0)
  })
  return(data.frame(T = T_values, T_half_abs_diff = T_half_abs_diff))
}

# Parameters
alpha <- 1/4
beta0 <- 2
scale <- 1
noise_types <- c("Laplace", "Gaussian", "Cauchy")
max_T <- 50000
N <- 1000
seeds <- c(123, 456, 789)  # Three seeds for generating noise trajectories

# Initialize results storage
all_results <- list()

# Main analysis loop
for (noise_type in noise_types) {
  cat(sprintf("Processing %s noise...\n", noise_type))
  noise_results <- list()
  
  for (seed in seeds) {
    set.seed(seed)
    fixed_noise <- generate_noise(max_T, scale = scale, type = noise_type)
    
    # Compute T(alpha)
    T_alpha <- compute_T_alpha(alpha, beta0, fixed_noise, max_T, N)
    if (is.na(T_alpha)) {
      cat(sprintf("No valid T(alpha) found for %s noise with seed %d.\n", noise_type, seed))
      next
    }
    cat(sprintf("T(alpha) for %s noise with seed %d: %d\n", noise_type, seed, T_alpha))
    
    # Analyze trajectory for T >= T(alpha)
    trajectory_results <- analyze_trajectory(beta0, fixed_noise, T_alpha, max_T)
    trajectory_results$Seed <- seed  # Add seed identifier
    noise_results[[paste0("Seed_", seed)]] <- trajectory_results
  }
  
  all_results[[noise_type]] <- noise_results
}

# Plot results with side-by-side alignment and differentiated seeds
png("T_half_abs_diff_trajectories_fixed_seeds.png", width = 1200, height = 500, res = 120)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)  # Adjust to 1x3 layout

seed_colors <- c("red", "black", "blue")  # Colors for seeds

for (noise_type in noise_types) {
  noise_data <- all_results[[noise_type]]
  
  for (seed_index in seq_along(noise_data)) {
    seed_name <- names(noise_data)[seed_index]
    data <- noise_data[[seed_name]]
    
    if (seed_index == 1) {
      # Create the initial plot for the first trajectory
      plot(data$T, data$T_half_abs_diff, type = "l", col = seed_colors[seed_index], lty = seed_index,
           xlab = "T", ylab = expression(T^{1/2} * "|" * hat(beta)[0](T) - beta[0] * "|"),
           main = paste(noise_type, "Noise"),
           ylim = range(sapply(noise_data, function(d) d$T_half_abs_diff), na.rm = TRUE))
    } else {
      # Overlay additional trajectories on the same plot
      lines(data$T, data$T_half_abs_diff, col = seed_colors[seed_index], lty = seed_index)
    }
  }
  
  # Determine legend position based on noise_type
  legend_position <- ifelse(noise_type == "Laplace", "topright", "topleft")
  
  # Add a legend for the trajectories
  legend(legend_position, legend = gsub("_", " ", names(noise_data)), 
         lty = 1:length(noise_data), col = seed_colors, bty = "n")
}

dev.off()

# Save results
saveRDS(all_results, "fixed_trajectories_results.rds")
cat("Analysis complete. Results saved to 'fixed_trajectories_results.rds'.\n")

