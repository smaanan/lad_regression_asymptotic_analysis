# Load necessary libraries
library(quantreg)
library(ggplot2)
library(dplyr)

# Function to simulate LAD regression and compute Delta
simulate_lad_delta <- function(T, beta_true, N, sigma0) {
  deltas <- matrix(NA, N, 2)  # To store delta values
  
  for (i in 1:N) {
    # Simulate noise and observations
    e <- rlaplace(T, scale = sigma0)
    y <- beta_true[1] + (1:T) * beta_true[2] + e
    
    # Fit LAD regression
    fit <- rq(y ~ I(1:T))
    beta_hat <- coef(fit)
    
    # Corrected: Compute Delta = T^{1/2} (beta_hat - beta_true)
    delta <- sqrt(T) * (beta_hat - beta_true)
    deltas[i, ] <- delta
  }
  
  return(deltas)
}

# Parameters
beta_true <- c(1, 2)  # True beta values
N <- 1000  # Number of simulations for each T
sigma0 <- 1  # Noise scale

# Simulate for different values of T
sample_sizes <- c(10, 50, 100, 500, 1000)
delta_results <- list()

for (T in sample_sizes) {
  deltas <- simulate_lad_delta(T, beta_true, N, sigma0)
  delta_results[[as.character(T)]] <- deltas
}


