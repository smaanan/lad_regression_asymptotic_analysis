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
  p1 = c(1, 2),       # True coefficients for p=1
  p2 = c(1, 2, 3)     # True coefficients for p=2
)

cases <- list(
  case1 = list(gaussian = 1, laplace = 1, cauchy = 1),
  case2 = list(gaussian = 1, laplace = 2, cauchy = 1),
  case3 = list(gaussian = 1, laplace = 0.5, cauchy = 1),
  case4 = list(gaussian = 1 / sqrt(2 * pi), laplace = 1 / 2, cauchy = 1 / pi)
)

# Storage for results
results <- list()
set.seed(123)

for (p in names(betas)) {
  beta_true <- betas[[p]]  # Select true coefficients for the current polynomial degree
  
  for (case_name in names(cases)) {
    scales <- cases[[case_name]]
    
    for (noise in noise_types) {
      scale <- scales[[noise]]
      
      bias_results <- numeric()
      variance_results <- numeric()
      
      for (T in sample_sizes) {
        biases <- numeric(N)
        
        for (i in 1:N) {
          data <- generate_polynomial_data(T, beta_true, noise, scale = scale)  # Use beta_true for the current degree
          X <- data$X
          y <- data$y
          beta_hat <- fit_lad(X, y)
          
          # Compute the unnormalized quantity
          bias_term <- sum(abs((beta_hat - beta_true) * T^(0:(length(beta_true) - 1))))
          biases[i] <- bias_term
        }
        
        # Store mean (bias) and variance
        bias_results <- c(bias_results, mean(biases))
        variance_results <- c(variance_results, var(biases))
      }
      
      # Store results for the current case and noise type
      results[[p]][[case_name]]$bias[[noise]] <- bias_results
      results[[p]][[case_name]]$variance[[noise]] <- variance_results
    }
  }
}

# Duplicate results for redundant cases
duplicate_redundant_cases <- function(results, cases, noise_types) {
  updated_results <- results
  
  for (p in names(results)) {  # Loop over polynomial degrees
    for (case_name in names(cases)) {  # Loop over cases
      scales <- cases[[case_name]]
      
      for (noise in noise_types) {  # Loop over noise types
        scale <- scales[[noise]]
        scale_str <- as.character(scale)
        
        # Find any existing case with this scale
        existing_case <- NULL
        for (existing_case_name in names(cases)) {
          if (existing_case_name != case_name) {  # Avoid self-check
            existing_scale <- cases[[existing_case_name]][[noise]]
            if (existing_scale == scale) {
              existing_case <- existing_case_name
              break
            }
          }
        }
        
        if (!is.null(existing_case)) {
          # Copy bias and variance from the existing case
          updated_results[[p]][[case_name]]$bias[[noise]] <- updated_results[[p]][[existing_case]]$bias[[noise]]
          updated_results[[p]][[case_name]]$variance[[noise]] <- updated_results[[p]][[existing_case]]$variance[[noise]]
        }
      }
    }
  }
  
  return(updated_results)
}

# Update the results with redundant cases copied
results <- duplicate_redundant_cases(results, cases, noise_types)

# Define plotting parameters
pch_values <- c(16, 17)  # Different symbols for p=1 and p=2
colors <- c("red", "blue", "gray60")  # Colors for noise types
plot_titles <- c("Bias", "Variance")

# Directory for saving plots
output_dir <- "Case_Plots"
if (!dir.exists(output_dir)) dir.create(output_dir)

# Generate plots for each case
for (case_name in names(cases)) {
  # Construct the scale string for the title
  scale_values <- round(unlist(cases[[case_name]]), 2)
  scale_str <- paste("(", paste(scale_values, collapse = ", "), ")", sep = "")
  
  png(file.path(output_dir, paste0("Case_", case_name, ".png")), 
      width = 900, height = 400, res = 120)
  par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))  # Side-by-side plots
  
  for (plot_type in c("bias", "variance")) {
    # Determine overall ylim across p=1 and p=2 for consistent scaling
    ylim_range <- range(sapply(results, function(p_results) {
      sapply(p_results[[case_name]][[plot_type]], range)
    }))
    
    # Start a blank plot
    plot(NULL, log = "x", xlim = range(sample_sizes), 
         ylim = ylim_range, 
         xlab = "Sample Size (T)", 
         ylab = str_to_title(plot_type), 
         main = paste(plot_titles[ifelse(plot_type == "bias", 1, 2)], "-", scale_str))
    
    # Add lines and points for each polynomial degree and noise type
    for (p_idx in seq_along(results)) {
      p_name <- names(results)[p_idx]
      for (i in seq_along(noise_types)) {
        noise <- noise_types[i]
        # Plot lines
        lines(sample_sizes, results[[p_name]][[case_name]][[plot_type]][[noise]], 
              col = colors[i], lwd = 1, lty = i)
        # Plot points
        points(sample_sizes, results[[p_name]][[case_name]][[plot_type]][[noise]], 
               col = colors[i], pch = pch_values[p_idx])
      }
    }
    
    # Add legends
    if (plot_type == "bias") {  # Only add legend to the first plot
      legend("topright", 
             legend = paste0("p=", seq_along(pch_values)), 
             pch = pch_values, 
             col = "black", bty = "n")
      legend("topright", 
             legend = str_to_title(noise_types), 
             col = colors, 
             lty = 1:length(noise_types), 
             lwd = 1, bty = "n", inset = c(.25, 0))
    }
  }
  
  dev.off()
}




# Define plotting parameters
pch_values <- c(16, 17)  # Different symbols for p=1 and p=2
colors <- c("red", "blue", "gray60")  # Colors for noise types
plot_titles <- c("Bias", "Variance")

# Directory for saving plots
output_dir <- "Case_Plots"
if (!dir.exists(output_dir)) dir.create(output_dir)

# Set output file for the figure with 4x2 subplots (4 rows for cases, 2 columns for bias/variance)
png(file.path(output_dir, "First_Experiment_All_Cases.png"), 
    width = 900, height = 1200, res = 120)
par(mfrow = c(4, 2), mar = c(4, 4, 2, 1))  # 4 rows and 2 columns for subplots

# Generate plots for each case
for (case_name in names(cases)) {
  # Construct the scale string for the title
  scale_values <- round(unlist(cases[[case_name]]), 2)
  scale_str <- paste("(", paste(scale_values, collapse = ", "), ")", sep = "")
  
  # Plot Bias and Variance for each case
  for (plot_type in c("bias", "variance")) {  # Loop through "bias" and "variance"
    # Determine overall ylim across p=1 and p=2 for consistent scaling
    ylim_range <- range(sapply(results, function(p_results) {
      sapply(p_results[[case_name]][[plot_type]], range)
    }), na.rm = TRUE)
    
    # Start a blank plot
    plot(NULL, log = "x", xlim = range(sample_sizes), 
         ylim = ylim_range, 
         xlab = "Sample Size (T)", 
         ylab = str_to_title(plot_type), 
         main = paste(plot_titles[ifelse(plot_type == "bias", 1, 2)], "-", scale_str))
    
    # Add lines and points for each polynomial degree (p=1, p=2) and noise type
    for (p_idx in seq_along(results)) {
      p_name <- names(results)[p_idx]
      for (i in seq_along(noise_types)) {
        noise <- noise_types[i]
        # Plot lines
        lines(sample_sizes, results[[p_name]][[case_name]][[plot_type]][[noise]], 
              col = colors[i], lwd = 1, lty = i)
        # Plot points
        points(sample_sizes, results[[p_name]][[case_name]][[plot_type]][[noise]], 
               col = colors[i], pch = pch_values[p_idx])
      }
    }
    
    # Add legends to the first column of subplots (Bias and Variance)
    if (plot_type == "bias") {  # Only add legends to the first plot
      legend("topright", 
             legend = paste0("p=", seq_along(pch_values)), 
             pch = pch_values, 
             col = "black", bty = "n")
      legend("topright", 
             legend = str_to_title(noise_types), 
             col = colors, 
             lty = 1:length(noise_types), 
             lwd = 1, bty = "n", inset = c(.25, 0))
    }
  }
}

dev.off()
