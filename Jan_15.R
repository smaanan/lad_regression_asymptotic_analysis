# Required libraries
library(quantreg)

# Noise generator with variance normalization and reduction
generate_noise <- function(n, scale = 1, type = "Laplace", normalize_variance = FALSE, reduce_variance = FALSE) {
  # Compute the variance scaling factor for the original noise
  variance_scaling <- switch(type,
                             "Laplace" = scale^2 / 4,
                             "Gaussian" = scale^2 * pi / 2,
                             "Cauchy" = scale^2 * pi^2,
                             stop("Unsupported noise type")
  )
  
  # Generate the raw noise
  noise <- switch(type,
                  "Laplace" = rexp(n, rate = 1 / scale) - rexp(n, rate = 1 / scale),
                  "Gaussian" = rnorm(n, mean = 0, sd = scale),
                  "Cauchy" = rcauchy(n, scale = scale),
                  stop("Unsupported noise type")
  )
  
  # Normalize variance to 1/(4f^2(0)) if requested
  if (normalize_variance) {
    noise <- noise / sqrt(variance_scaling)
  }
  
  # Reduce variance to 1/(40f^2(0)) if requested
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

# Function to calculate the maximum of T^{1/2} * (hat(beta_0) - beta_0)
compute_max_signed_diff <- function(beta0, max_T, noise, T_c_values) {
  max_values <- numeric(length(T_c_values))
  main_pb <- txtProgressBar(min = 0, max = length(T_c_values), style = 3)  # Main progress bar for T_c values
  
  for (i in seq_along(T_c_values)) {
    T_c <- T_c_values[i]
    T_values <- seq(T_c, max_T, by = 100)
    sub_pb <- txtProgressBar(min = 0, max = length(T_values), style = 3)  # Sub progress bar for T values
    
    traced_diff <- sapply(seq_along(T_values), function(j) {
      T <- T_values[j]
      data <- generate_data_model1(T, beta0, noise)
      setTxtProgressBar(sub_pb, j)  # Update sub progress bar
      sqrt(T) * (compute_beta0_hat(data) - beta0)
    })
    
    close(sub_pb)  # Close sub progress bar
    max_values[i] <- max(abs(traced_diff))
    setTxtProgressBar(main_pb, i)  # Update main progress bar
  }
  
  close(main_pb)  # Close main progress bar
  return(data.frame(T_c = T_c_values, Max_Signed_Diff = max_values))
}

# Parameters
beta0 <- 2
max_T <- 500000
T_c_values <- c(100, 1000, 5000, 10000, 20000, 30000, 40000, 50000)
noise_types <- c("Laplace", "Gaussian", "Cauchy")
variance_cases <- c("Original", "Reduced")
results <- data.frame()

# Compute results for all noise types and variance cases
set.seed(123)  # Fix the seed for reproducibility
for (variance_case in variance_cases) {
  normalize_variance <- (variance_case == "Original")
  reduce_variance <- (variance_case == "Reduced")
  for (noise_type in noise_types) {
    cat("Processing", noise_type, "Noise with", variance_case, "Variance...\n")
    fixed_noise <- generate_noise(max_T, scale = 1, type = noise_type, 
                                  normalize_variance = normalize_variance, 
                                  reduce_variance = reduce_variance)
    max_results <- compute_max_signed_diff(beta0, max_T, fixed_noise, T_c_values)
    max_results$Noise_Type <- noise_type
    max_results$Variance_Case <- variance_case
    results <- rbind(results, max_results)
  }
}

# Plot results with original and reduced variance on the same subplot
png("max_signed_diff_comparison.png", width = 1200, height = 500, res = 120)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)  # 1x3 layout

for (noise_type in noise_types) {
  original_data <- subset(results, Noise_Type == noise_type & Variance_Case == "Original")
  reduced_data <- subset(results, Noise_Type == noise_type & Variance_Case == "Reduced")
  
  # Plot original variance results
  plot(original_data$T_c, original_data$Max_Signed_Diff, type = "b", 
       xlab = expression(T[c]), 
       ylab = expression(max ~ sqrt(T) * (hat(beta)[0] - beta[0])),
       main = paste(noise_type, "Noise"),
       col = "blue", pch = 19, lwd = 1,
       ylim = range(c(original_data$Max_Signed_Diff, reduced_data$Max_Signed_Diff)))
  
  # Add reduced variance results to the same plot
  points(reduced_data$T_c, reduced_data$Max_Signed_Diff, type = "b", 
         col = "red", pch = 17, lwd = 1)
  
  # Add grid
  grid(col = "gray", lty = "dotted", lwd = 0.8)
  
  # Set legend position based on noise type
  legend_position <- ifelse(noise_type == "Laplace", "right", "topright")
  
  # Add legend to distinguish the variance cases
  legend(legend_position, legend = c("Original Variance", "Reduced Variance"), 
         col = c("blue", "red"), pch = c(19, 17), lwd = 1)
}

dev.off()
cat("Plots saved as 'max_signed_diff_comparison.png'.\n")


