# Required library
library(quantreg)
library(stringr)
library(tidyr)

# Define noise generation functions
generate_fixed_noise <- function(max_T, density_type, scale = 1) {
  if (density_type == "gaussian") {
    return(rnorm(max_T, mean = 0, sd = scale))
  } else if (density_type == "laplace") {
    return(rlaplace(max_T, scale = scale))
  } else if (density_type == "cauchy") {
    return(rcauchy(max_T, location = 0, scale = scale))
  } else {
    stop("Unknown density type!")
  }
}

# Generate polynomial data
generate_polynomial_data_fixed <- function(T, beta_true, fixed_noise) {
  e <- fixed_noise[1:T]  # Use the first T values of the fixed noise
  t <- 1:T
  X <- sapply(0:(length(beta_true) - 1), function(p) t^p)
  y <- X %*% beta_true + e
  return(list(X = X, y = y))
}

# Fit LAD model
fit_lad <- function(X, y) {
  fit <- rq(y ~ X[, -1], tau = 0.5, method = "fn")
  return(coef(fit))
}

# Parameters
beta_true <- c(0, 1)  # True beta values
T_values <- c(50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000)
noise_types <- c("gaussian", "laplace", "cauchy")
scale <- 1  # Noise scale
max_T <- max(T_values)  # Maximum sample size

# Generate fixed noise trajectories for each noise type
fixed_noises <- lapply(noise_types, function(noise) {
  generate_fixed_noise(max_T, density_type = noise, scale = scale)
})
names(fixed_noises) <- noise_types

# Initialize result storage
results <- list()

set.seed(123)

# Loop over noise types and sample sizes
for (noise in noise_types) {
  fixed_noise <- fixed_noises[[noise]]  # Use the fixed noise trajectory
  for (T in T_values) {
    # Generate data
    data <- generate_polynomial_data_fixed(T, beta_true, fixed_noise)
    X <- data$X
    y <- data$y
    
    # Fit LAD model
    beta_hat <- fit_lad(X, y)
    
    # Compute errors for j = 0 (intercept) and j = 1 (slope)
    abs_errors <- abs(beta_hat - beta_true)
    
    # Store results
    results[[paste(noise, T, sep = "_")]] <- list(
      T = T,
      noise = noise,
      abs_errors = abs_errors
    )
  }
}

# Organize results for plotting
errors_j0 <- do.call(rbind, lapply(results, function(res) c(res$T, res$noise, res$abs_errors[1])))
errors_j1 <- do.call(rbind, lapply(results, function(res) c(res$T, res$noise, res$abs_errors[2])))

# Convert to data frame
colnames(errors_j0) <- colnames(errors_j1) <- c("T", "Noise", "Error")
errors_j0 <- as.data.frame(errors_j0)
errors_j1 <- as.data.frame(errors_j1)

# Reshape results for plotting
reshape_errors <- function(errors_df) {
  errors_df$T <- as.numeric(errors_df$T)  # Ensure T is numeric
  errors_wide <- pivot_wider(errors_df, names_from = Noise, values_from = Error)
  return(errors_wide)
}

# Reshape data for j=0 and j=1
errors_j0_wide <- reshape_errors(errors_j0)
errors_j1_wide <- reshape_errors(errors_j1)

# Combine plots side by side
png("convergence_combined_ext_2.png", width = 1200, height = 600, res = 120)
par(mfrow = c(1, 2))  # Set up a 1x2 layout

# Plot for j = 0
matplot(errors_j0_wide$T, errors_j0_wide[, -1], type = "b", log = "x",
        xlab = "Sample Size (T)", 
        ylab = "",
        col = c("red", "blue", "gray60"), pch = c(8, 16, 18), lty = 1:3, 
        main = expression(paste("Convergence of ", beta[0])))
title(ylab = expression(paste("|", hat(beta)[0](T)-beta[0], "|")), line = 2.5)
legend("topright", legend = str_to_title(noise_types), col = c("red", "blue", "gray60"), pch = c(8, 16, 18), lty = 1:3)
grid()

# Plot for j = 1
matplot(errors_j1_wide$T, errors_j1_wide[, -1], type = "b", log = "x",
        xlab = "Sample Size (T)", 
        ylab = "",
        col = c("red", "blue", "gray60"), pch = c(8, 16, 18), lty = 1:3, 
        main = expression(paste("Convergence of ", beta[1])))
title(ylab = expression(paste("|", hat(beta)[1](T)-beta[1], "|")), line = 2.5)
legend("topright", legend = str_to_title(noise_types), col = c("red", "blue", "gray60"), pch = c(8, 16, 18), lty = 1:3)
grid()

dev.off()

