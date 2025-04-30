# Extended Trajectory Analysis for p = 1: Model y_t = beta0 + beta1 * t + e_t

library(quantreg)

# ------------------------
# Noise Generator
# ------------------------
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

# ------------------------
# Data Generator for p = 1
# ------------------------
generate_data_model2 <- function(T, beta0, beta1, noise) {
  t <- 1:T
  y <- beta0 + beta1 * t + noise[1:T]
  return(data.frame(y = y, t = t))
}

# ------------------------
# Compute beta1 hat
# ------------------------
compute_beta1_hat <- function(data) {
  fit <- rq(y ~ t, data = data, tau = 0.5)
  return(coef(fit)[2])  # Second coefficient is beta1
}

# ------------------------
# Trajectory Analysis
# ------------------------
analyze_trajectory <- function(beta0, beta1, noise, T_alpha, max_T) {
  T_values <- seq(T_alpha, max_T, by = 100)
  pb <- txtProgressBar(min = 0, max = length(T_values), style = 3)
  results <- lapply(seq_along(T_values), function(i) {
    T <- T_values[i]
    data <- generate_data_model2(T, beta0, beta1, noise)
    abs_hat_beta <- abs(compute_beta1_hat(data) - beta1)
    setTxtProgressBar(pb, i)
    list(
      T_three_half = T^(3/2) * abs_hat_beta,
      T_three_quarter = T^(3/4) * abs_hat_beta
    )
  })
  close(pb)
  T_three_half_abs_diff <- sapply(results, function(res) res$T_three_half)
  T_three_quarter_abs_diff <- sapply(results, function(res) res$T_three_quarter)
  return(data.frame(T = T_values, T_three_half_abs_diff, T_three_quarter_abs_diff))
}

# ------------------------
# Parameters
# ------------------------
beta0 <- 2
beta1 <- 0.1
scale <- 1
noise_types <- c("Laplace", "Gaussian", "Cauchy")
max_T <- 1e6
seeds <- c(123, 456, 789)
T_alpha <- 100

# ------------------------
# Main Analysis
# ------------------------
all_results <- list()

for (noise_type in noise_types) {
  message(sprintf("Processing %s noise...", noise_type))
  noise_results <- list()
  
  for (seed_index in seq_along(seeds)) {
    seed <- seeds[seed_index]
    message(sprintf("  Seed %d (%d/%d)...", seed, seed_index, length(seeds)))
    set.seed(seed)
    fixed_noise <- generate_noise(max_T, scale = scale, type = noise_type)
    traj_results <- analyze_trajectory(beta0, beta1, fixed_noise, T_alpha, max_T)
    traj_results$Seed <- seed
    noise_results[[paste0("Seed_", seed)]] <- traj_results
  }
  all_results[[noise_type]] <- noise_results
}

# ------------------------
# Plot T^{3/2} Trajectories (Single Seed)
# ------------------------
png("T_three_half_trajectory_single_seed.png", width = 1200, height = 500, res = 120)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)
single_seed <- 123
seed_color <- "blue"

for (noise_type in names(all_results)) {
  seed_name <- paste0("Seed_", single_seed)
  data <- all_results[[noise_type]][[seed_name]]
  plot(
    data$T, data$T_three_half_abs_diff,
    type = "l", col = seed_color,
    xlab = "T",
    ylab = expression(T^{3/2} * "|" * hat(beta)[1](T) - beta[1] * "|"),
    main = paste(noise_type, "Noise"),
    ylim = range(data$T_three_half_abs_diff, na.rm = TRUE)
  )
  grid()
}
dev.off()

# ------------------------
# Plot T^{3/4} Trajectories (All Seeds)
# ------------------------
png("T_three_quarter_trajectory_all_seeds.png", width = 1200, height = 500, res = 120)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)
seed_colors <- c("red", "black", "blue")

for (noise_type in names(all_results)) {
  for (seed_index in seq_along(seeds)) {
    seed <- seeds[seed_index]
    seed_name <- paste0("Seed_", seed)
    data <- all_results[[noise_type]][[seed_name]]
    
    if (seed_index == 1) {
      plot(
        data$T, data$T_three_quarter_abs_diff,
        type = "l", col = seed_colors[seed_index],
        xlab = "T",
        ylab = expression(T^{3/4} * "|" * hat(beta)[1](T) - beta[1] * "|"),
        main = paste(noise_type, "Noise"),
        ylim = range(unlist(lapply(all_results[[noise_type]], function(d) d$T_three_quarter_abs_diff)), na.rm = TRUE)
      )
    } else {
      lines(data$T, data$T_three_quarter_abs_diff, col = seed_colors[seed_index])
    }
  }
  legend("topright", legend = paste("Seed", seeds), col = seed_colors, lty = 1, lwd = 1, bty = "n")
  grid()
}
dev.off()
