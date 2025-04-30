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

# Generate data for Model 2: y_t = beta0 + beta1 * t + e_t
generate_data_model2 <- function(T, beta0, beta1, noise) {
  t <- 1:T
  y <- beta0 + beta1 * t + noise[1:T]
  return(data.frame(y = y, t = t))
}

# LAD estimator for beta_1
compute_beta1_hat <- function(data) {
  fit <- rq(y ~ t, data = data, tau = 0.5)
  return(coef(fit)[2])
}

# Compute supremum of T^{3/2} * |hat(beta_1) - beta_1| over seeds and T_c
compute_supremum_signed_diff <- function(beta0, beta1, max_T, T_c_values, predefined_seeds, noise_type, reduce_variance) {
  supremum_results <- numeric(length(T_c_values))
  main_pb <- txtProgressBar(min = 0, max = length(T_c_values), style = 3)
  
  for (i in seq_along(T_c_values)) {
    T_c <- T_c_values[i]
    T_values <- seq(T_c, max_T, by = 100)
    
    # Parallel backend
    num_cores <- detectCores() - 1
    cl <- makeCluster(num_cores)
    registerDoParallel(cl)
    
    seed_maxima <- foreach(
      j = seq_along(predefined_seeds),
      .combine = c,
      .packages = c("quantreg"),
      .export = c("generate_noise", "generate_data_model2", "compute_beta1_hat")
    ) %dopar% {
      seed <- predefined_seeds[j]
      set.seed(seed)
      noise <- generate_noise(max_T, scale = 1, type = noise_type, reduce_variance = reduce_variance)
      
      sapply(T_values, function(T) {
        data <- generate_data_model2(T, beta0, beta1, noise)
        abs_diff <- abs(compute_beta1_hat(data) - beta1)
        T^(3/2) * abs_diff
      }) |> max()
    }
    
    stopCluster(cl)
    supremum_results[i] <- max(seed_maxima)
    setTxtProgressBar(main_pb, i)
  }
  
  close(main_pb)
  return(data.frame(T_c = T_c_values, Supremum_Signed_Diff = supremum_results))
}

# Parameters
beta0 <- 2
beta1 <- 0.1
max_T <- 500000
T_c_values <- c(100, 1000, 5000, 10000, 20000, 30000, 40000, 50000)
noise_types <- c("Laplace", "Gaussian", "Cauchy")
num_seeds <- 50
predefined_seeds <- sample.int(1e6, num_seeds)
set.seed(123)

# Collect results under normal and reduced variance
results <- data.frame()
new_results <- data.frame()

for (noise_type in noise_types) {
  cat("Processing", noise_type, "noise (normal variance)...\n")
  res_norm <- compute_supremum_signed_diff(beta0, beta1, max_T, T_c_values, predefined_seeds, noise_type, reduce_variance = FALSE)
  res_norm$Noise_Type <- noise_type
  res_norm$Variance_Type <- "Normal"
  results <- rbind(results, res_norm)
  
  cat("Processing", noise_type, "noise (reduced variance)...\n")
  res_reduced <- compute_supremum_signed_diff(beta0, beta1, max_T, T_c_values, predefined_seeds, noise_type, reduce_variance = TRUE)
  res_reduced$Noise_Type <- noise_type
  res_reduced$Variance_Type <- "Reduced"
  new_results <- rbind(new_results, res_reduced)
}

combined_results <- rbind(results, new_results)
write.csv(combined_results, "supremum_beta1_results.csv", row.names = FALSE)
cat("Saved combined results to 'supremum_beta1_results.csv'.\n")

# Load combined results
combined_results <- read.csv("supremum_beta1_results.csv")

# Plot results
png("supremum_beta1_combined_comparison.png", width = 1200, height = 500, res = 120)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)

for (noise_type in unique(combined_results$Noise_Type)) {
  data_subset <- subset(combined_results, Noise_Type == noise_type)
  normal <- subset(data_subset, Variance_Type == "Normal")
  reduced <- subset(data_subset, Variance_Type == "Reduced")
  
  plot(normal$T_c, normal$Supremum_Signed_Diff, type = "b", col = "blue", pch = 19, lwd = 1,
       xlab = expression(T[c]), 
       ylab = expression(sup ~ max ~ T^{3/2} * "|" * hat(beta)[1] - beta[1] * "|"),
       main = paste(noise_type, "Noise"),
       ylim = range(combined_results$Supremum_Signed_Diff, na.rm = TRUE))
  
  lines(reduced$T_c, reduced$Supremum_Signed_Diff, type = "b", col = "red", pch = 19, lwd = 1, lty = 2)
  grid(col = "gray", lty = "dotted", lwd = 0.8)
  
  legend("topright", legend = c("Normal", "Reduced"), col = c("blue", "red"), 
         lty = c(1, 2), pch = c(19, 19), bty = "n")
}

dev.off()
cat("Plot saved as 'supremum_beta1_combined_comparison.png'.\n")
