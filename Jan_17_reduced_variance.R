# Required libraries
library(quantreg)
library(parallel)
library(doParallel)
library(foreach)

# Noise generator with variance normalization and optional reduction
generate_noise <- function(n, scale = 1, type = "Laplace", reduce_variance = FALSE) {
  noise <- switch(type,
                  "Laplace" = rexp(n, rate = 1 / scale) - rexp(n, rate = 1 / scale),
                  "Gaussian" = rnorm(n, mean = 0, sd = scale),
                  "Cauchy" = rcauchy(n, scale = scale),
                  stop("Unsupported noise type"))
  
  # Optionally reduce variance
  if (reduce_variance) {
    noise <- noise / sqrt(10)
  }
  
  return(noise)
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

compute_supremum_signed_diff <- function(beta0, max_T, T_c_values, predefined_seeds, noise_type, reduce_variance) {
  supremum_results <- numeric(length(T_c_values))
  main_pb <- txtProgressBar(min = 0, max = length(T_c_values), style = 3)  # Main progress bar
  
  for (i in seq_along(T_c_values)) {
    T_c <- T_c_values[i]
    T_values <- seq(T_c, max_T, by = 100)
    
    # Set up parallel backend
    num_cores <- detectCores() - 1
    cl <- makeCluster(num_cores)
    registerDoParallel(cl)
    
    # Parallel computation across seeds
    seed_maxima <- foreach(
      j = seq_along(predefined_seeds),
      .combine = c,
      .packages = c("quantreg"),
      .export = c("generate_noise", "generate_data_model1", "compute_beta0_hat")
    ) %dopar% {
      seed <- predefined_seeds[j]
      set.seed(seed)
      noise <- generate_noise(max_T, scale = 1, type = noise_type, reduce_variance = reduce_variance)
      
      traced_diff <- sapply(T_values, function(T) {
        data <- generate_data_model1(T, beta0, noise)
        sqrt(T) * (compute_beta0_hat(data) - beta0)
      })
      max(abs(traced_diff))
    }
    
    stopCluster(cl)  # Stop the cluster
    supremum_results[i] <- max(seed_maxima)  # Supremum across seeds
    setTxtProgressBar(main_pb, i)  # Update main progress bar
  }
  
  close(main_pb)  # Close main progress bar
  return(data.frame(T_c = T_c_values, Supremum_Signed_Diff = supremum_results))
}

# Parameters
beta0 <- 2
max_T <- 500000
T_c_values <- c(100, 1000, 5000, 10000, 20000, 30000, 40000, 50000)
noise_types <- c("Laplace", "Gaussian", "Cauchy")
num_seeds <- 50
new_results <- data.frame()

# Compute results for all noise types with reduced variance
cat("Starting simulations with reduced variance...\n")
set.seed(123)  # Fix the seed for reproducibility
for (noise_type in noise_types) {
  cat("Processing", noise_type, "Noise with Reduced Variance...\n")
  supremum_results <- compute_supremum_signed_diff(beta0, max_T, T_c_values, predefined_seeds, noise_type, reduce_variance = TRUE)
  supremum_results$Noise_Type <- noise_type
  new_results <- rbind(new_results, supremum_results)
}

# Plot results
png("supremum_signed_diff_reduced_variance_comparison.png", width = 1200, height = 500, res = 120)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)  # 1x3 layout

for (noise_type in noise_types) {
  noise_data <- subset(new_results, Noise_Type == noise_type)
  
  plot(noise_data$T_c, noise_data$Supremum_Signed_Diff, type = "b", 
       xlab = expression(T[c]), 
       ylab = expression(sup ~ max ~ sqrt(T) * (hat(beta)[0] - beta[0])),
       main = paste(noise_type, "Noise with Reduced Variance"),
       col = "red", pch = 19, lwd = 1,
       ylim = range(new_results$Supremum_Signed_Diff))
  
  # Add grid
  grid(col = "gray", lty = "dotted", lwd = 0.8)
}

dev.off()
cat("Plots saved as 'supremum_signed_diff_reduced_variance_comparison.png'.\n")
