# Load required libraries
library(quantreg)
library(stringr)

# Define noise generation functions
generate_noise <- function(T, density_type, scale = 1) {
  if (density_type == "gaussian") {
    return(rnorm(T, mean = 0, sd = scale))
  } else if (density_type == "laplace") {
    return(rlaplace(T, scale = scale))
  } else if (density_type == "cauchy") {
    return(rcauchy(T, location = 0, scale = scale))
  } else {
    stop("Unknown density type!")
  }
}

# Generate polynomial data
generate_polynomial_data <- function(T, beta_true, density_type, scale = 1) {
  e <- generate_noise(T, density_type, scale = scale)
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

# Define parameters
sample_sizes <- c(50, 100, 200, 500, 1000, 2000, 5000)
N <- 1000  # Number of replications
noise_types <- c("gaussian", "laplace", "cauchy")
betas <- list(
  p1 = c(1, 2)  # True coefficients for p=1
)

cases <- list(
  case1 = list(gaussian = 1, laplace = 1, cauchy = 1),
  case2 = list(gaussian = 1, laplace = 2, cauchy = 1),
  case3 = list(gaussian = 1, laplace = 0.5, cauchy = 1),
  case4 = list(gaussian = 1 / sqrt(2 * pi), laplace = 1 / 2, cauchy = 1 / pi)
)

# Storage for results
results_coef <- list()
set.seed(123)

# Simulation
simulate_and_store <- function(noise, scale, T_values, N, beta_true) {
  bias_results <- list(beta_0 = numeric(), beta_1 = numeric())
  variance_results <- list(beta_0 = numeric(), beta_1 = numeric())
  
  for (T in T_values) {
    biases_beta_0 <- numeric(N)
    biases_beta_1 <- numeric(N)
    
    for (i in 1:N) {
      data <- generate_polynomial_data(T, beta_true, noise, scale = scale)
      X <- data$X
      y <- data$y
      beta_hat <- fit_lad(X, y)
      
      # Compute Biases
      biases_beta_0[i] <- beta_hat[1] - beta_true[1]
      biases_beta_1[i] <- beta_hat[2] - beta_true[2]
    }
    
    # Store Results
    bias_results$beta_0 <- c(bias_results$beta_0, mean(biases_beta_0))
    bias_results$beta_1 <- c(bias_results$beta_1, mean(biases_beta_1))
    variance_results$beta_0 <- c(variance_results$beta_0, var(biases_beta_0))
    variance_results$beta_1 <- c(variance_results$beta_1, var(biases_beta_1))
  }
  
  return(list(bias = bias_results, variance = variance_results))
}

# Run simulations for each noise type and case
for (case_name in names(cases)) {
  results_coef[[case_name]] <- list()  # Initialize storage for each case
  
  for (noise in noise_types) {
    scale <- cases[[case_name]][[noise]]
    
    # Perform simulation and store results
    results_coef[[case_name]][[noise]] <- simulate_and_store(
      noise, scale, sample_sizes, N, betas$p1
    )
  }
}

# Define plotting parameters
pch_values <- c(16, 17)  # Different symbols for beta_0 and beta_1
colors <- c("red", "blue", "gray60")  # Colors for different noise types
lty_values <- c(1, 2, 3)  # Line types for different noise types
plot_titles <- c("Bias", "Variance")

# Directory for saving plots
output_dir <- "Case_Plots_Another_Experiment"
if (!dir.exists(output_dir)) dir.create(output_dir)

# Generate plots for each case
for (case_name in names(results_coef)) {
  # Construct the scale string for the title
  scale_values <- round(unlist(cases[[case_name]]), 2)
  scale_str <- paste("(", paste(scale_values, collapse = ", "), ")", sep = "")
  
  # Set output file for each case
  png(file.path(output_dir, paste0("Another_Case_", case_name, ".png")), 
      width = 900, height = 400, res = 120)
  par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))  # Side-by-side subplots
  
  # Plot Bias and Variance
  for (plot_type in c("bias", "variance")) {
    # Determine overall ylim across beta_0 and beta_1 for consistent scaling
    ylim_range <- range(sapply(results_coef[[case_name]], function(noise_data) {
      sapply(noise_data[[plot_type]], function(coef_data) abs(coef_data))
    }), na.rm = TRUE)
    
    # Start a blank plot
    plot(NULL, log = "x", xlim = range(sample_sizes), ylim = ylim_range, 
         xlab = "Sample Size (T)", 
         ylab = str_to_title(plot_type),
         main = paste(plot_titles[ifelse(plot_type == "bias", 1, 2)], "-", scale_str))
    
    # Add lines and points for beta_0 and beta_1 for each noise type
    for (noise_idx in seq_along(noise_types)) {
      noise <- noise_types[noise_idx]
      for (coef_name_idx in seq_along(pch_values)) {
        coef_name <- c("beta_0", "beta_1")[coef_name_idx]  # Explicitly specify coefficient names
        
        y_values <- abs(results_coef[[case_name]][[noise]][[plot_type]][[coef_name]])
        
        # Plot lines
        lines(sample_sizes, y_values, col = colors[noise_idx], lty = lty_values[noise_idx], lwd = 1)
        # Plot points
        points(sample_sizes, y_values, col = colors[noise_idx], pch = pch_values[coef_name_idx])
      }
    }
    
    # Add legends
    if (plot_type == "bias") {  # Only add legends to the first plot
      legend("topright", 
             legend = c(expression(beta[0]), expression(beta[1])),
             # legend = c("beta_0", "beta_1"), 
             pch = pch_values, 
             col = "black", bty = "n")
      legend("topright", 
             legend = str_to_title(noise_types), 
             col = colors, 
             lty = lty_values, 
             lwd = 1, bty = "n", inset = c(.18, 0))
    }
  }
  
  dev.off()
}

















# Define plotting parameters
pch_values <- c(16, 17)  # Different symbols for beta_0 and beta_1
colors <- c("red", "blue", "gray60")  # Colors for different noise types
lty_values <- c(1, 2, 3)  # Line types for different noise types
plot_titles <- c("Bias", "Variance")

# Directory for saving plots
output_dir <- "Case_Plots_Another_Experiment"
if (!dir.exists(output_dir)) dir.create(output_dir)

# Set output file for the figure with 4x2 subplots (4 rows for cases, 2 columns for bias/variance)
png(file.path(output_dir, "Another_Experiment_All_Cases.png"), 
    width = 900, height = 1200, res = 120)
par(mfrow = c(4, 2), mar = c(4, 4, 2, 1))  # 4 rows and 2 columns for subplots

# Loop through each case
for (case_idx in 1:4) {  # Loop through the 4 cases
  case_name <- names(results_coef)[case_idx]
  scale_values <- round(unlist(cases[[case_name]]), 2)
  scale_str <- paste("(", paste(scale_values, collapse = ", "), ")", sep = "")
  
  # Plot Bias and Variance for each case
  for (plot_type in c("bias", "variance")) {  # Loop through "bias" and "variance"
    # Determine overall ylim across beta_0 and beta_1 for consistent scaling
    ylim_range <- range(sapply(results_coef[[case_name]], function(noise_data) {
      sapply(noise_data[[plot_type]], function(coef_data) abs(coef_data))
    }), na.rm = TRUE)
    
    # Start a blank plot
    plot(NULL, log = "x", xlim = range(sample_sizes), ylim = ylim_range, 
         xlab = "Sample Size (T)", 
         ylab = str_to_title(plot_type),
         main = paste(plot_titles[ifelse(plot_type == "bias", 1, 2)], "-", scale_str))
    
    # Add lines and points for beta_0 and beta_1 for each noise type
    for (noise_idx in seq_along(noise_types)) {
      noise <- noise_types[noise_idx]
      for (coef_name_idx in seq_along(pch_values)) {
        coef_name <- c("beta_0", "beta_1")[coef_name_idx]  # Explicitly specify coefficient names
        
        y_values <- abs(results_coef[[case_name]][[noise]][[plot_type]][[coef_name]])
        
        # Plot lines
        lines(sample_sizes, y_values, col = colors[noise_idx], lty = lty_values[noise_idx], lwd = 1)
        # Plot points
        points(sample_sizes, y_values, col = colors[noise_idx], pch = pch_values[coef_name_idx])
      }
    }
    
    # Add legends to the first column of subplots (Bias and Variance)
    if (plot_type == "bias") {  # Only add legends to the first plot
      legend("topright", 
             legend = c(expression(beta[0]), expression(beta[1])),
             pch = pch_values, 
             col = "black", bty = "n")
      legend("topright", 
             legend = str_to_title(noise_types), 
             col = colors, 
             lty = lty_values, 
             lwd = 1, bty = "n", inset = c(.18, 0))
    }
  }
}

dev.off()
