# Required libraries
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

# Function to simulate and reshape errors for a given trajectory
simulate_and_reshape <- function(T_values, noise_types, beta_true, scale, seed) {
  set.seed(seed)  # Set seed for reproducibility
  fixed_noises <- lapply(noise_types, function(noise) {
    generate_fixed_noise(max(T_values), density_type = noise, scale = scale)
  })
  names(fixed_noises) <- noise_types
  
  results <- list()
  for (noise in noise_types) {
    fixed_noise <- fixed_noises[[noise]]
    for (T in T_values) {
      data <- generate_polynomial_data_fixed(T, beta_true, fixed_noise)
      X <- data$X
      y <- data$y
      beta_hat <- fit_lad(X, y)
      abs_errors <- abs(beta_hat - beta_true)
      results[[paste(noise, T, sep = "_")]] <- list(
        T = T,
        noise = noise,
        abs_errors = abs_errors
      )
    }
  }
  
  errors_j0 <- do.call(rbind, lapply(results, function(res) c(res$T, res$noise, res$abs_errors[1])))
  errors_j1 <- do.call(rbind, lapply(results, function(res) c(res$T, res$noise, res$abs_errors[2])))
  
  colnames(errors_j0) <- colnames(errors_j1) <- c("T", "Noise", "Error")
  errors_j0 <- as.data.frame(errors_j0)
  errors_j1 <- as.data.frame(errors_j1)
  
  return(list(
    j0 = pivot_wider(errors_j0, names_from = Noise, values_from = Error),
    j1 = pivot_wider(errors_j1, names_from = Noise, values_from = Error)
  ))
}

# Parameters
beta_true <- c(0, 1)  # True beta values
T_values <- c(50, 100, 200, 500, 1000, 2000, 5000, 5500, 6000, 6500, 7000)
noise_types <- c("gaussian", "laplace", "cauchy")
scale <- 1  # Noise scale

# Simulate results for two different noise trajectories
original_results <- simulate_and_reshape(T_values, noise_types, beta_true, scale, seed = 123)
new_results <- simulate_and_reshape(T_values, noise_types, beta_true, scale, seed = 456)


# Combine plots to compare the original and new trajectories
png("convergence_comparison.png", width = 1200, height = 600, res = 120)
par(mfrow = c(1, 2))  # 1x2 layout

# Plot for j = 0
matplot(original_results$j0$T, original_results$j0[, -1], type = "b", log = "x",
        xlab = "Sample Size (T)", 
        ylab = "",
        col = c("red", "blue", "gray60"), pch = c(8, 16, 18), lty = 1, 
        main = expression(paste("Convergence of ", beta[0])))

# Overlay the new results for j = 0
matpoints(new_results$j0$T, new_results$j0[, -1], type = "b",
          col = c("red", "blue", "gray60"), pch = c(8, 16, 18), lty = 2)

# Title and axis labels for j = 0
title(ylab = expression(paste("|", hat(beta)[0](T)-beta[0], "|")), line = 2.5)

# First legend: Noise types with respective symbols (pch)
legend("topright", legend = c("Gaussian", "Laplace", "Cauchy"),
       col = c("red", "blue", "gray60"), pch = c(8, 16, 18), bty = "n", inset = c(0.4, 0))

# Second legend: Trajectories with line types (lty)
legend("topright", legend = c("Trajectory 1", "Trajectory 2"),
       col = "black", pch = c(NA, NA), lty = c(1, 2), bty = "n")

grid()

# Plot for j = 1
matplot(original_results$j1$T, original_results$j1[, -1], type = "b", log = "x",
        xlab = "Sample Size (T)", 
        ylab = "",
        col = c("red", "blue", "gray60"), pch = c(8, 16, 18), lty = 1, 
        main = expression(paste("Convergence of ", beta[1])))

# Overlay the new results for j = 1
matpoints(new_results$j1$T, new_results$j1[, -1], type = "b",
          col = c("red", "blue", "gray60"), pch = c(8, 16, 18), lty = 2)

# Title and axis labels for j = 1
title(ylab = expression(paste("|", hat(beta)[1](T)-beta[1], "|")), line = 2.5)

# First legend: Noise types with respective symbols (pch)
legend("topright", legend = c("Gaussian", "Laplace", "Cauchy"),
       col = c("red", "blue", "gray60"), pch = c(8, 16, 18), bty = "n", inset = c(0.4, 0))

# Second legend: Trajectories with line types (lty)
legend("topright", legend = c("Trajectory 1", "Trajectory 2"),
       col = "black", pch = c(NA, NA), lty = c(1, 2), bty = "n")

grid()

dev.off()
