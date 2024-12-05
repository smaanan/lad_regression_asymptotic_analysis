# Load required libraries
library(quantreg)
library(stringr)
library(tidyr)

# Define noise generation functions
generate_fixed_noise <- function(max_T, density_type, scale = 1) {
  if (density_type == "gaussian") {
    return(rnorm(max_T, mean = 0, sd = scale))
  } else if (density_type == "laplace") {
    # Laplace distribution
    u <- runif(max_T, min = -0.5, max = 0.5)
    return(-scale * sign(u) * log(1 - 2 * abs(u)))
  } else if (density_type == "cauchy") {
    return(rcauchy(max_T, location = 0, scale = scale))
  } else {
    stop("Unknown density type!")
  }
}

# Generate data for beta_0 estimation
generate_data_for_beta0 <- function(T, beta0, fixed_noise) {
  e <- fixed_noise[1:T]  # Use the first T values of the fixed noise
  y <- beta0 + e
  return(y)
}

# Compute beta_0 (median of y_i)
compute_beta0 <- function(y) {
  return(median(y))
}

# Simulation parameters
beta0 <- 2                       # True beta0 value
T_values <- c(50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000) # Sample sizes
noise_types <- c("gaussian", "laplace", "cauchy") # Noise types
scale <- 1                       # Noise scale
max_T <- max(T_values)           # Maximum sample size
N <- 1000                        # Number of repetitions per configuration

# Generate fixed noise trajectories for each noise type
fixed_noises <- lapply(noise_types, function(noise) {
  generate_fixed_noise(max_T, density_type = noise, scale = scale)
})
names(fixed_noises) <- noise_types

# Run simulations
results <- list()

set.seed(123)

for (noise in noise_types) {
  fixed_noise <- fixed_noises[[noise]]
  for (T in T_values) {
    beta_estimates <- numeric(N)
    for (i in 1:N) {
      # Generate data and compute beta0 estimate
      y <- generate_data_for_beta0(T, beta0, fixed_noise)
      beta_estimates[i] <- compute_beta0(y)
    }
    # Store mean absolute error
    mean_abs_error <- mean(abs(beta_estimates - beta0))
    results[[paste(noise, T, sep = "_")]] <- list(
      T = T,
      noise = noise,
      mean_abs_error = mean_abs_error
    )
  }
}

# Organize results for plotting
errors_df <- do.call(rbind, lapply(results, function(res) c(res$T, res$noise, res$mean_abs_error)))
colnames(errors_df) <- c("T", "Noise", "Error")
errors_df <- as.data.frame(errors_df)
errors_df$T <- as.numeric(errors_df$T)
errors_df$Error <- as.numeric(errors_df$Error)

# Reshape for plotting
errors_wide <- pivot_wider(errors_df, names_from = Noise, values_from = Error)

# Plot convergence
png("convergence_beta0_mean_abs_error.png", width = 800, height = 600, res = 120)
matplot(errors_wide$T, errors_wide[, -1], type = "b", log = "x",
        xlab = "Sample Size (T)", 
        ylab = expression(paste("|", hat(beta)[0](T) - beta[0], "|")), 
        col = c("red", "blue", "gray60"), pch = c(8, 16, 18), lty = 1:3, 
        main = expression(paste("Mean Convergence of ", hat(beta)[0])))
legend("topright", legend = str_to_title(noise_types), 
       col = c("red", "blue", "gray60"), pch = c(8, 16, 18), lty = 1:3)
grid()
dev.off()
