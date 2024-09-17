
library(ggplot2)
library(dplyr)
library(tidyr)

# Set seed for reproducibility
set.seed(123)

# Define parameters
T <- 100
a0 <- 1
b0 <- 2
psi0 <- 0.5
sigma0 <- 1

# Number of simulations
n_simulations <- 100

# Function to run a single simulation
run_simulation <- function() {
  # Simulate data
  y_gaussian <- simulate_data_gaussian(T, a0, b0, psi0, sigma0)
  y_laplace <- simulate_data_laplace(T, a0, b0, psi0, sigma0)
  
  # Compute objective function values
  f_values_gaussian <- sapply(psi_values, function(psi) compute_f_psi(psi, y_gaussian, objective_function_l2))
  f_values_laplace <- sapply(psi_values, function(psi) compute_f_psi(psi, y_laplace, objective_function_l1))
  
  # Find the minimum psi and corresponding f for Gaussian and Laplace
  min_index_gaussian <- which.min(f_values_gaussian)
  min_psi_gaussian <- psi_values[min_index_gaussian]
  min_f_gaussian <- f_values_gaussian[min_index_gaussian]
  
  min_index_laplace <- which.min(f_values_laplace)
  min_psi_laplace <- psi_values[min_index_laplace]
  min_f_laplace <- f_values_laplace[min_index_laplace]
  
  return(c(min_psi_gaussian, min_f_gaussian, min_psi_laplace, min_f_laplace))
}

# Run multiple simulations
results <- replicate(n_simulations, run_simulation(), simplify = TRUE)

# Convert results to a data frame
results_df <- as.data.frame(t(results))
colnames(results_df) <- c("Min_Psi_Gaussian", "Min_F_Gaussian", "Min_Psi_Laplace", "Min_F_Laplace")
