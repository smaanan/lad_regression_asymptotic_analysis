# Load required libraries
library(quantreg)
library(future)
library(future.apply)

# library(future.batchtools)
# plan(future.batchtools::batchtools_slurm, template = "slurm-template.tmpl")


# 23.12.24

library(future.batchtools)

# Setup nested future topology
login <- tweak(cluster, workers = "your-username@login.cluster.url", persistent = TRUE)
slurm <- tweak(batchtools_slurm, template = "slurm-template.tmpl", resources = list(
  n_cpu = 20,
  mem = "32G",
  queue = "standard",
  walltime = "06:00:00"
))

plan(list(login, slurm))


# Noise generator function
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
  t <- 1:T
  y <- beta0 + beta1 * t + noise[1:T]
  return(data.frame(y = y, t = t))
}

# Compute beta0_hat for Model 2 using LAD regression
compute_beta0_hat_model2 <- function(data) {
  model <- rq(y ~ t, data = data, tau = 0.5, method = "fn")  # LAD regression
  return(coef(model)[1])  # Extract beta_0
}

# Compute H inverse for the covariance matrix calculation
H_inv <- function(p) {
  H <- matrix(1 / (outer(1:(p + 1), 1:(p + 1), `+`) - 1), nrow = p + 1)
  solve(H)
}

# Function to find T(alpha) for Model 2
find_T_alpha_model2 <- function(alpha, beta0, beta1, scale, noise_type, max_T, N) {
  for (T in seq(100, max_T, by = 100)) {
    abs_diff <- replicate(N, {
      noise <- generate_noise(T, scale, noise_type)
      data <- generate_data_model2(T, beta0, beta1, noise)
      abs(compute_beta0_hat_model2(data) - beta0)
    })
    
    if (all(abs_diff < T^(-alpha))) {
      return(T)
    }
  }
  return(NA)  # Return NA if no T(alpha) is found
}

# Compute satisfied percentages in parallel
compute_percentages_parallel <- function(T_values, beta0, beta1, scale, noise_type, sigma_0, N) {
  satisfied_percentages <- numeric(length(T_values))
  
  for (i in seq_along(T_values)) {
    T <- T_values[i]
    
    # Parallel computation over N
    satisfied_counts <- future_lapply(1:N, function(sim) {
      noise <- generate_noise(T, scale, noise_type)
      data <- generate_data_model2(T, beta0, beta1, noise)
      beta0_hat <- compute_beta0_hat_model2(data)
      sqrt(T) * abs(beta0_hat - beta0) <= 1.96 * sqrt(sigma_0)
    }, future.packages = 'quantreg')
    
    satisfied_percentages[i] <- (sum(unlist(satisfied_counts)) / N) * 100
  }
  
  return(satisfied_percentages)
}

# Parameters
beta0 <- 2
beta1 <- 0.5
alpha <- 1/4
scale <- 1
noise_types <- c("Laplace", "Gaussian", "Cauchy")
L <- 50000  # Corresponds to max_T
N <- 1000   # Number of trajectories

# Precompute sigma^2 using H inverse
H_inv_matrix <- H_inv(1)  # For beta0 and beta1
sigma_0 <- H_inv_matrix[1, 1] / (4 * scale^2)

# Parallelize the outer loop
# results <- future_lapply(noise_types, function(noise_type) {
#   cat(sprintf("Processing noise type: %s (Model 2)\n", noise_type))
#   
#   # Find T(alpha) for Model 2
#   T_alpha <- find_T_alpha_model2(alpha, beta0, beta1, scale, noise_type, L, N)
#   
#   if (is.na(T_alpha)) {
#     cat(sprintf("No valid T(alpha) found for %s (Model 2).\n", noise_type))
#     return(NULL)
#   }
#   
#   cat(sprintf("T(alpha) for %s (Model 2): %d\n", noise_type, T_alpha))
#   
#   # Check condition for T in [(1.96 * sqrt(sigma_0))^(-1/2 + alpha), L]
#   T_min <- ceiling((1.96 * sqrt(sigma_0))^(-1/2 + alpha))
#   T_values <- seq(max(T_min, T_alpha), L, by = 100)
#   
#   # Compute satisfied percentages in parallel
#   satisfied_percentages <- compute_percentages_parallel(T_values, beta0, beta1, scale,
#                                                         noise_type, sigma_0, N)
#   
#   # Return results for this noise type
#   list(
#     noise_type = noise_type,
#     T_alpha = T_alpha,
#     percentages = data.frame(T = T_values, Percentage = satisfied_percentages)
#   )
# })

# Stop the future plan
# plan(sequential)

# Replace existing outer loop
results <- future_lapply(noise_types, function(noise_type) {
  cat(sprintf("Processing noise type: %s (Model 2)\n", noise_type))
  
  T_alpha <- find_T_alpha_model2(alpha, beta0, beta1, scale, noise_type, L, N)
  if (is.na(T_alpha)) {
    cat(sprintf("No valid T(alpha) found for %s (Model 2).\n", noise_type))
    return(NULL)
  }
  
  cat(sprintf("T(alpha) for %s (Model 2): %d\n", noise_type, T_alpha))
  T_min <- ceiling((1.96 * sqrt(sigma_0))^(-1/2 + alpha))
  T_values <- seq(max(T_min, T_alpha), L, by = 100)
  
  satisfied_percentages <- compute_percentages_parallel(T_values, beta0, beta1, scale, noise_type, sigma_0, N)
  
  list(
    noise_type = noise_type,
    T_alpha = T_alpha,
    percentages = data.frame(T = T_values, Percentage = satisfied_percentages)
  )
}, future.packages = c("quantreg"))

# Stop nested plan after execution
plan(sequential)


# Organize results
# names(results) <- noise_types
# 
# output_dir <- "/home/$USER/Cluster_Files/results"
# dir.create(output_dir, showWarnings = FALSE)

# Save the results
# saveRDS(results, file = file.path(output_dir, "results.rds"))

# 23.12.24

output_dir <- file.path(getwd(), "results")
dir.create(output_dir, showWarnings = FALSE)
saveRDS(results, file = file.path(output_dir, "results.rds"))
