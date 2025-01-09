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

# Compute T(alpha, epsilon) for a given condition
compute_T_alpha_epsilon <- function(alpha, beta0, noise, epsilon, max_T, N) {
  for (T in seq(100, max_T, by = 100)) {
    abs_diff <- replicate(N, {
      data <- generate_data_model1(T, beta0, noise)
      T^alpha * abs(compute_beta0_hat(data) - beta0)
    })
    if (all(abs_diff <= epsilon)) {
      return(T)
    }
  }
  return(NA)
}


# Analyze T^{alpha}|hat(beta_0) - beta_0| for T >= T(alpha, epsilon)
analyze_trajectory <- function(alpha, beta0, noise, T_alpha, max_T) {
  T_values <- seq(T_alpha, max_T, by = 100)
  T_alpha_abs_diff <- sapply(T_values, function(T) {
    data <- generate_data_model1(T, beta0, noise)
    T^alpha * abs(compute_beta0_hat(data) - beta0)
  })
  return(data.frame(T = T_values, T_alpha_abs_diff = T_alpha_abs_diff))
}

# Parameters
alpha <- 1/4
beta0 <- 2
scale <- 1
noise_types <- c("Laplace", "Gaussian", "Cauchy")
max_T <- 50000
N <- 1000
seeds <- c(123, 456, 789)  # Three seeds for generating noise trajectories
epsilons <- c(1, 1/2)  # Test for epsilon = 1 and epsilon = 1/2

# Initialize results storage
all_results <- list()

# Main analysis loop
for (noise_type in noise_types) {
  cat(sprintf("Processing %s noise...\n", noise_type))
  noise_results <- list()
  
  for (seed in seeds) {
    set.seed(seed)
    fixed_noise <- generate_noise(max_T, scale = scale, type = noise_type)
    
    for (epsilon in epsilons) {
      # Compute T(alpha, epsilon)
      T_alpha <- compute_T_alpha_epsilon(alpha, beta0, fixed_noise, epsilon, max_T, N)
      if (is.na(T_alpha)) {
        cat(sprintf("No valid T(%f, %f) found for %s noise with seed %d.\n", alpha, epsilon, noise_type, seed))
        next
      }
      cat(sprintf("T(%f, %f) for %s noise with seed %d: %d\n", alpha, epsilon, noise_type, seed, T_alpha))
      
      # Analyze trajectory for T >= T(alpha, epsilon)
      trajectory_results <- analyze_trajectory(alpha, beta0, fixed_noise, T_alpha, max_T)
      trajectory_results$Seed <- seed  # Add seed identifier
      trajectory_results$Epsilon <- epsilon
      noise_results[[paste0("Seed_", seed, "_Epsilon_", epsilon)]] <- trajectory_results
    }
  }
  
  all_results[[noise_type]] <- noise_results
}

# Plot results with pre-scaled values
png("T_alpha_epsilon_abs_diff_trajectories.png", width = 1200, height = 800, res = 120)
par(mfrow = c(2, 3), mar = c(5, 5, 4, 2) + 0.1)  # Adjust to 2x3 layout

seed_colors <- c("red", "black", "blue")  # Colors for seeds

for (epsilon in epsilons) {
  for (noise_type in noise_types) {
    noise_data <- all_results[[noise_type]]
    
    for (seed_index in seq_along(seeds)) {
      seed_name <- paste0("Seed_", seeds[seed_index], "_Epsilon_", epsilon)
      if (!seed_name %in% names(noise_data)) next
      data <- noise_data[[seed_name]]
      
      if (seed_index == 1) {
        # Determine maximum ylim dynamically without epsilon
        max_ylim <- max(sapply(noise_data, function(d) max(d$T_alpha_abs_diff, na.rm = TRUE)))
        
        # Create the initial plot for the first trajectory
        plot(data$T, data$T_alpha_abs_diff, type = "l", col = seed_colors[seed_index], lty = seed_index,
             xlab = "T", ylab = bquote(T^{alpha} * "|" * hat(beta)[0](T) - beta[0] * "|"),
             main = paste(noise_type, "Noise, Epsilon =", epsilon),
             ylim = c(0, max_ylim))
      } else {
        # Overlay additional trajectories on the same plot
        lines(data$T, data$T_alpha_abs_diff, col = seed_colors[seed_index], lty = seed_index)
      }
    }
    
    # Add a legend for the trajectories
    legend("topright", legend = paste("Seed", seeds), 
           lty = 1:length(seeds), col = seed_colors, bty = "n")
  }
}

dev.off()

