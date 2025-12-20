# Required libraries
library(quantreg)

# For reproducibility
set.seed(123)


# Noise generator
generate_noise <- function(n, scale = 1, type = "Laplace") {
  switch(type,
         "Laplace" = rexp(n, rate = 1 / scale) - rexp(n, rate = 1 / scale),
         "Gaussian" = rnorm(n, mean = 0, sd = scale),
         "Cauchy" = rcauchy(n, scale = scale),
         stop("Unsupported noise type"))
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

# Function to calculate confidence intervals
compute_confidence_intervals <- function(beta_hat, T, sigma, alpha_values) {
  intervals <- lapply(alpha_values, function(alpha) {
    margin <- 1.96 * sigma / T^alpha
    return(c(lower = beta_hat - margin, upper = beta_hat + margin))
  })
  names(intervals) <- paste0("alpha_", alpha_values)
  return(intervals)
}

# Experiment parameters
beta0 <- 2
sigma0 <- 1  # Standard deviation (assumed known for CLT)
alpha_values <- c(0.5, 0.4, 0.3, 0.2)  # CLT (0.5) and relaxed exponents
noise_types <- c("Laplace", "Gaussian", "Cauchy")
T_values <- c(100, 500, 1000, 5000, 10000, 50000, 100000, 500000)
num_simulations <- 1000  # Number of simulations per setting

# Storage for results
results <- data.frame()

cat("Starting simulations...\n")
for (noise_type in noise_types) {
  cat("Processing noise type:", noise_type, "...\n")
  for (T in T_values) {
    coverage <- sapply(alpha_values, function(alpha) {
      covered <- replicate(num_simulations, {
        # Generate noise and data
        noise <- generate_noise(T, scale = sigma0, type = noise_type)
        data <- generate_data_model1(T, beta0, noise)
        
        # Compute LAD estimator
        beta_hat <- compute_beta0_hat(data)
        
        # Compute confidence interval
        interval <- compute_confidence_intervals(beta_hat, T, sigma0, c(alpha))[[1]]
        
        # Check if beta0 is within the interval
        return(beta0 >= interval["lower"] && beta0 <= interval["upper"])
      })
      mean(covered)  # Empirical coverage probability
    })
    
    # Store results
    temp <- data.frame(
      Noise_Type = noise_type,
      T = T,
      Alpha = alpha_values,
      Coverage = coverage
    )
    results <- rbind(results, temp)
  }
}


# Plotting results using Base R
# png("coverage_experiment_baseR_modified.png", width = 1200, height = 500, res = 120)
setEPS()
postscript("coverage_experiment_baseR_modified.eps",
           width = 10, height = 4,   # in inches
           family = "Helvetica")

par(mfrow = c(1, 3))#, mar = c(5, 5, 4, 2) + 0.1)  # 1x3 layout for noise types

for (noise_type in noise_types) {
  # Filter data for the current noise type
  noise_data <- subset(results, Noise_Type == noise_type)
  
  # Set up plot for alpha = 0.5
  plot(
    x = noise_data$T[noise_data$Alpha == 0.5], 
    y = noise_data$Coverage[noise_data$Alpha == 0.5], 
    type = "b", pch = 19, col = "blue", lty = 1,
    xlab = "Sample Size (T)", ylab = "Empirical Coverage Probability",
    main = paste(noise_type, "Noise"), ylim = c(0.7, 1.001), log = "x"
  )
  
  # Add grid
  grid(col = "gray", lty = "dotted", lwd = 0.8)
  
  # Add curves for alpha != 0.5
  line_types <- c(2, 3, 4)  # Line types for alpha = 0.4, 0.3, 0.2
  point_types <- c(17, 18, 15)  # Different pch values for alpha = 0.4, 0.3, 0.2
  for (i in 2:length(alpha_values)) {
    lines(
      x = noise_data$T[noise_data$Alpha == alpha_values[i]], 
      y = noise_data$Coverage[noise_data$Alpha == alpha_values[i]], 
      type = "b", pch = point_types[i - 1], col = "red", lty = line_types[i - 1]
    )
  }
  
  # Add reference line at 0.95
  abline(h = 0.95, col = "black", lty = 2)
  
  # Add legend
  legend(
    "bottomright", legend = c(expression(alpha == 0.5), 
                              expression(alpha == 0.4), 
                              expression(alpha == 0.3), 
                              expression(alpha == 0.2)),
    col = c("blue", rep("red", length(alpha_values) - 1)), 
    lty = c(1, line_types), pch = c(19, point_types), bg = "white",
  )
}

dev.off()

