# ----------------------------------------
# Coverage Analysis: p=1 (Intercept Only)
# ----------------------------------------

library(quantreg)

cat("Starting coverage analysis for p=1 model...\n")

# ------------------------
# Simulation Parameters
# ------------------------
beta0_true <- 2  # True intercept
T_values <- c(10, 100, 1000, 10000)  # Sample sizes
alphas <- c(0.5, 0.4, 0.3)  # Scaling exponents (including classical)
critical_value <- 1.96  # For 95% confidence intervals
num_seeds <- 1000  # Number of Monte Carlo repetitions
noise_types <- c("Laplace", "Gaussian", "Cauchy")

# ------------------------
# Core Functions
# ------------------------

# Noise generator
generate_noise <- function(n, type = "Laplace", scale = 1) {
  if (type == "Laplace") {
    return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
  } else if (type == "Gaussian") {
    return(rnorm(n, mean = 0, sd = scale))
  } else if (type == "Cauchy") {
    return(rcauchy(n, scale = scale))
  } else {
    stop("Unsupported noise type")
  }
}

# ------------------------
# Simulation Loop
# ------------------------

results <- data.frame()

# Total number of steps for progress bar
total_steps <- length(T_values) * length(noise_types) * num_seeds
pb <- txtProgressBar(min = 0, max = total_steps, style = 3)
step_counter <- 0

for (T in T_values) {
  for (noise_type in noise_types) {
    
    set.seed(1234)  # For reproducibility
    noise_full <- generate_noise(T * num_seeds, type = noise_type)
    
    # Compute f(0) for each noise type
    f0 <- switch(
      noise_type,
      "Laplace" = 1/2,
      "Gaussian" = dnorm(0),
      "Cauchy" = dcauchy(0)
    )
    
    # Theoretical standard error for beta0
    omega2 <- (0.5 * 0.5) / (f0^2)
    sigma_beta0 <- sqrt(omega2)
    
    for (seed_idx in 1:num_seeds) {
      
      noise <- noise_full[((seed_idx-1)*T+1):(seed_idx*T)]
      y <- beta0_true + noise
      data <- data.frame(y = y)
      
      fit <- rq(y ~ 1, data = data, tau = 0.5)
      beta0_hat <- coef(fit)[1]
      
      for (alpha_val in alphas) {
        lower_bound <- beta0_hat - critical_value * sigma_beta0 / T^alpha_val
        upper_bound <- beta0_hat + critical_value * sigma_beta0 / T^alpha_val
        
        covered <- (beta0_true >= lower_bound) && (beta0_true <= upper_bound)
        
        results <- rbind(results, data.frame(
          T = T,
          Noise_Type = noise_type,
          Alpha = round(alpha_val, 2),
          Covered = covered
        ))
      }
      
      step_counter <- step_counter + 1
      setTxtProgressBar(pb, step_counter)
    }
  }
}
close(pb)

cat("\nCoverage simulation completed!\n")

# ------------------------
# Summarize Results
# ------------------------

library(dplyr)

coverage_summary <- results %>%
  group_by(T, Noise_Type, Alpha) %>%
  summarise(Coverage = mean(Covered), .groups = "drop")

print(coverage_summary)

# ------------------------
# Base R Visualization
# ------------------------

png("Beta0_Coverage_Comparison_Simple.png", width = 1200, height = 600, res = 120)
par(mfrow = c(1, length(noise_types)))

# Color and shape settings for alphas
unique_alphas <- sort(unique(coverage_summary$Alpha))
alpha_colors <- rainbow(length(unique_alphas))  # Automatic colors
alpha_shapes <- 15:(15 + length(unique_alphas) - 1)  # Different shapes (square, diamond, etc.)

# Map alpha values to colors and shapes
names(alpha_colors) <- unique_alphas
names(alpha_shapes) <- unique_alphas

for (noise_type in noise_types) {
  
  subset_data <- subset(coverage_summary, Noise_Type == noise_type)
  
  # Empty plot
  plot(NA, xlim = range(subset_data$T), ylim = c(0.7, 1.02), log = "x",
       xlab = "Sample Size T", ylab = "Coverage Probability",
       main = paste(noise_type, "Noise"),
       xaxt = "n", yaxt = "n", bty = "n")
  
  # Axes
  axis(1, at = unique(subset_data$T), labels = unique(subset_data$T))
  axis(2, at = seq(0.7, 1, 0.05), las = 2)
  # grid(col = "grey80", lty = 2)
  # 
  # Reference line
  grid()
  abline(h = 0.95, col = "orange", lwd = 3, lty = 2)
  
  # Plot curves
  for (alpha_val in unique_alphas) {
    alpha_subset <- subset(subset_data, Alpha == alpha_val)
    lines(alpha_subset$T, alpha_subset$Coverage,
          type = "b", lwd = 2,
          col = alpha_colors[as.character(alpha_val)],
          pch = alpha_shapes[as.character(alpha_val)],
          cex = 1.5)
  }
  
  # Legend
  legend("right",
         legend = c(paste0("α = ", unique_alphas), "95% Reference"),
         col = c(alpha_colors, "orange"),
         pch = c(alpha_shapes, NA),
         lty = c(rep(1, length(unique_alphas)), 2),
         lwd = 2, pt.cex = 1.5,
         bg = "white")
}

dev.off()

cat("Simplified Beta0 coverage comparison plot saved as 'Beta0_Coverage_Comparison_Simple.png'.\n")
