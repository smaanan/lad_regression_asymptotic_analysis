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

# Simulation for absolute quartile biases (directly structured output)
simulate_and_store_abs_quartile_bias <- function(noise, scale, T_values, N, beta_true) {
  quartile_names <- c("25%", "50%", "75%")
  
  # Initialize storage with quartiles as top-level keys
  abs_quartile_bias_results <- list(
    beta_0 = setNames(vector("list", length(quartile_names)), quartile_names),
    beta_1 = setNames(vector("list", length(quartile_names)), quartile_names)
  )
  
  for (T in T_values) {
    beta_0_estimates <- numeric(N)
    beta_1_estimates <- numeric(N)
    
    for (i in 1:N) {
      data <- generate_polynomial_data(T, beta_true, noise, scale = scale)
      X <- data$X
      y <- data$y
      beta_hat <- fit_lad(X, y)
      
      beta_0_estimates[i] <- beta_hat[1]
      beta_1_estimates[i] <- beta_hat[2]
    }
    
    # Calculate absolute biases for each quartile and store under respective quartiles
    for (q_idx in seq_along(quartile_names)) {
      q_name <- quartile_names[q_idx]
      abs_quartile_bias_results$beta_0[[q_name]][as.character(T)] <- abs(quantile(beta_0_estimates, probs = q_idx / 4) - beta_true[1])
      abs_quartile_bias_results$beta_1[[q_name]][as.character(T)] <- abs(quantile(beta_1_estimates, probs = q_idx / 4) - beta_true[2])
    }
  }
  
  return(abs_quartile_bias_results)
}

# Storage for structured results
results_abs_quartile_bias <- list()
set.seed(123)

# Run simulations for each noise type and case
for (case_name in names(cases)) {
  results_abs_quartile_bias[[case_name]] <- list()  # Initialize storage for each case
  
  for (noise in noise_types) {
    scale <- cases[[case_name]][[noise]]
    
    # Perform simulation and store directly structured absolute quartile bias results
    results_abs_quartile_bias[[case_name]][[noise]] <- simulate_and_store_abs_quartile_bias(
      noise, scale, sample_sizes, N, betas$p1
    )
  }
}

# Define plotting parameters
pch_values <- c(16, 17)  # Symbols for beta_0 and beta_1
colors <- c("red", "blue", "gray60")  # Colors for noise types
lty_values <- c(1, 2, 3)  # Line types for noise types
quartile_titles <- c(
  "First Quartile",
  "Second Quartile",
  "Third Quartile"
)

# Directory for saving plots
output_dir <- "Abs_Quartile_Bias_Plots"
if (!dir.exists(output_dir)) dir.create(output_dir)

# Generate absolute quartile bias plots for each case
for (case_name in names(results_abs_quartile_bias)) {
  # Construct the scale string for the title
  scale_values <- round(unlist(cases[[case_name]]), 2)
  scale_str <- paste("(", paste(scale_values, collapse = ", "), ")", sep = "")
  
  # Extract restructured data for the case
  case_data <- results_abs_quartile_bias[[case_name]]
  
  # Set output file for the case
  png(file.path(output_dir, paste0("Abs_Quartile_Bias_Case_", case_name, ".png")), 
      width = 900, height = 300, res = 120)
  par(mfrow = c(1, 3), mar = c(4, 4, 2, 2) + 0.1)  # 3 side-by-side subplots
  
  # Plot each quartile
  for (quartile_idx in 1:3) {
    quartile_name <- c("25%", "50%", "75%")[quartile_idx]  # Get quartile name
    
    # Combine data for this quartile across all noise types and coefficients
    data_matrix <- do.call(
      "cbind",
      lapply(case_data, function(noise_data) {
        cbind(
          beta_0 = noise_data$beta_0[[quartile_name]],
          beta_1 = noise_data$beta_1[[quartile_name]]
        )
      })
    )
    
    # Transpose for correct orientation: rows = sample sizes, cols = data series
    if (nrow(data_matrix) != length(sample_sizes)) {
      stop("Number of rows in `data_matrix` does not match `sample_sizes`.")
    }
    rownames(data_matrix) <- sample_sizes
    
    # Calculate dynamic y-axis range
    ylim_range <- range(data_matrix, na.rm = TRUE) * c(0.95, 1.05)
    
    # Plot with matplot
    matplot(
      sample_sizes, data_matrix, type = "o", 
      pch = rep(pch_values, times = 3),  # Correct: Repeat pch for each coefficient
      col = rep(colors, each = 2),       # Correct: Repeat color for each noise type
      lty = rep(lty_values, each = 2),   # Correct: Repeat lty for each noise type
      xlab = "Sample Size (T)", ylab = quartile_titles[quartile_idx], 
      main = paste(quartile_titles[quartile_idx], "-", scale_str), 
      xaxt = "n", ylim = ylim_range
    )
    axis(1, at = sample_sizes, labels = sample_sizes)
    
    # Add legends
    if (quartile_idx == 1) {  # Only add legends to the first plot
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
  
  dev.off()
}
















# Define plotting parameters
pch_values <- c(16, 17)  # Symbols for beta_0 and beta_1
colors <- c("red", "blue", "gray60")  # Colors for noise types
lty_values <- c(1, 2, 3)  # Line types for noise types
quartile_titles <- c(
  "First Quartile",
  "Second Quartile",
  "Third Quartile"
)

# Directory for saving plots
output_dir <- "Abs_Quartile_Bias_Plots"
if (!dir.exists(output_dir)) dir.create(output_dir)

# Set output file for the figure with 4x3 subplots
png(file.path(output_dir, "Abs_Quartile_Bias_All_Cases3.png"), 
    width = 1200, height = 1200, res = 120)
par(mfrow = c(4, 3), mar = c(4, 4, 2, 2) + 0.1)  # 4 rows and 3 columns for subplots

# Loop through each case and quartile to plot
for (case_idx in 1:4) {  # Loop through cases
  case_name <- names(results_abs_quartile_bias)[case_idx]
  scale_values <- round(unlist(cases[[case_name]]), 2)
  scale_str <- paste("(", paste(scale_values, collapse = ", "), ")", sep = "")
  
  case_data <- results_abs_quartile_bias[[case_name]]
  
  for (quartile_idx in 1:3) {  # Loop through quartiles
    quartile_name <- c("25%", "50%", "75%")[quartile_idx]  # Get quartile name
    
    # Combine data for this quartile across all noise types and coefficients
    data_matrix <- do.call(
      "cbind",
      lapply(case_data, function(noise_data) {
        cbind(
          beta_0 = noise_data$beta_0[[quartile_name]],
          beta_1 = noise_data$beta_1[[quartile_name]]
        )
      })
    )
    
    # Transpose for correct orientation: rows = sample sizes, cols = data series
    if (nrow(data_matrix) != length(sample_sizes)) {
      stop("Number of rows in `data_matrix` does not match `sample_sizes`.")
    }
    rownames(data_matrix) <- sample_sizes
    
    # Calculate dynamic y-axis range
    ylim_range <- range(data_matrix, na.rm = TRUE) * c(0.95, 1.05)
    
    # Plot with matplot and log scale for x-axis
    matplot(
      sample_sizes, data_matrix, type = "o", 
      pch = rep(pch_values, times = 3),  # Repeat pch for each coefficient
      col = rep(colors, each = 2),       # Repeat color for each noise type
      lty = rep(lty_values, each = 2),   # Repeat lty for each noise type
      xlab = "Sample Size (T)", ylab = quartile_titles[quartile_idx], 
      main = paste(quartile_titles[quartile_idx], "-", scale_str), 
      log = "x", ylim = ylim_range
    )
    axis(1, at = sample_sizes, labels = sample_sizes)
    
    # Add legends for the first subplot of each row
    if (quartile_idx == 1) {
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
