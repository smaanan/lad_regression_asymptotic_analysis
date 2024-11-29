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

# Run simulations for each noise type and scale
for (noise in noise_types) {
  results_coef[[noise]] <- list()
  
  for (scale in unique(unlist(lapply(cases, `[[`, noise)))) {
    if (!is.null(results_coef[[noise]][[as.character(scale)]])) {
      # Skip simulation if results already exist
      next
    }
    
    # Perform simulation and store results
    results_coef[[noise]][[as.character(scale)]] <- simulate_and_store(
      noise, scale, sample_sizes, N, betas$p1
    )
  }
}

# Define plotting parameters
pch_values <- c(3, 4, 18, 20)  # Symbols for different cases
colors <- c("red", "blue", "gray60")  # Colors for different noises
plot_titles <- c("Bias Curves", "Variance Curves")
coeff_labels <- c(expression(beta[0]), expression(beta[1]))

# Output to a PNG file
png("Bias_Variance_Combined_2x2.png", width = 1200, height = 800, res = 120)
par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))  # 2x2 layout

# Adjusted plotting loop
for (plot_type in c("bias", "variance")) {
  for (coef_idx in seq_along(coeff_labels)) {
    coef_name <- ifelse(coef_idx == 1, "beta_0", "beta_1")
    
    # Compute y-axis range
    ylim_range <- range(sapply(results_coef, function(noise_list) {
      sapply(noise_list, function(case_list) {
        y_values <- abs(case_list[[plot_type]][[coef_name]])  # Absolute for bias
        return(y_values)
      })
    }), na.rm = TRUE)
    
    # Create dynamic main title using `substitute`
    main_title <- substitute(
      paste(plot_title, " (", coeff_label, ")"), 
      list(plot_title = plot_titles[ifelse(plot_type == "bias", 1, 2)], 
           coeff_label = coeff_labels[[coef_idx]])
    )
    
    # Initialize the plot
    plot(NULL, log = "x", xlim = range(sample_sizes), ylim = ylim_range,
         xlab = "Sample Size (T)", ylab = str_to_title(plot_type),
         main = main_title)
    
    for (noise_idx in seq_along(noise_types)) {
      noise <- noise_types[noise_idx]
      case_counter <- 1
      
      for (scale in unique(unlist(lapply(cases, `[[`, noise)))) {
        y_values <- abs(results_coef[[noise]][[as.character(scale)]][[plot_type]][[coef_name]])  # Absolute for bias
        
        lines(sample_sizes, y_values, col = colors[noise_idx], lty = noise_idx, lwd = 1)
        points(sample_sizes, y_values, col = colors[noise_idx], pch = pch_values[case_counter])
        case_counter <- case_counter + 1
      }
    }
    
    # Add legends
    legend("topright", legend = str_to_title(noise_types), col = colors,
           lty = 1:length(noise_types), lwd = 1, bty = "n", inset = c(.2, 0))
    legend("topright", legend = paste("Case", seq_along(pch_values)),
           pch = pch_values, col = "black", bty = "n")
  }
}

dev.off()
















# Load required libraries
library(quantreg)
library(stringr)

# Define noise generation functions
generate_noise <- function(T, density_type, scale = 1) {
  switch(density_type,
         gaussian = rnorm(T, mean = 0, sd = scale),
         laplace = rlaplace(T, scale = scale),
         cauchy = rcauchy(T, location = 0, scale = scale),
         stop("Unknown density type!")
  )
}

# Generate polynomial data
generate_polynomial_data <- function(T, beta_true, density_type, scale = 1) {
  e <- generate_noise(T, density_type, scale = scale)
  t <- 1:T
  X <- cbind(1, t)  # Design matrix for p=1
  y <- X %*% beta_true + e
  return(list(X = X, y = y))
}

# Fit LAD model
fit_lad <- function(X, y) {
  fit <- rq(y ~ X[, 2], tau = 0.5, method = "fn")
  return(coef(fit))
}

# Define simulation function
simulate_and_store <- function(noise, scale, T_values, N, beta_true) {
  bias_results <- list(beta_0 = numeric(), beta_1 = numeric())
  variance_results <- list(beta_0 = numeric(), beta_1 = numeric())
  
  for (T in T_values) {
    biases_beta_0 <- numeric(N)
    biases_beta_1 <- numeric(N)
    
    for (i in seq_len(N)) {
      data <- generate_polynomial_data(T, beta_true, noise, scale = scale)
      beta_hat <- fit_lad(data$X, data$y)
      
      # Compute Biases
      biases_beta_0[i] <- beta_hat[1] - beta_true[1]
      biases_beta_1[i] <- beta_hat[2] - beta_true[2]
    }
    
    # Store mean bias and variance
    bias_results$beta_0 <- c(bias_results$beta_0, mean(biases_beta_0))
    bias_results$beta_1 <- c(bias_results$beta_1, mean(biases_beta_1))
    variance_results$beta_0 <- c(variance_results$beta_0, var(biases_beta_0))
    variance_results$beta_1 <- c(variance_results$beta_1, var(biases_beta_1))
  }
  
  return(list(bias = bias_results, variance = variance_results))
}

# Define parameters
sample_sizes <- c(50, 100, 200, 500, 1000, 2000, 5000)
N <- 1000  # Number of replications
noise_types <- c("gaussian", "laplace", "cauchy")
beta_true <- c(1, 2)  # True coefficients for p=1
cases <- list(
  case1 = list(gaussian = 1, laplace = 1, cauchy = 1),
  case2 = list(gaussian = 1, laplace = 2, cauchy = 1),
  case3 = list(gaussian = 1, laplace = 0.5, cauchy = 1),
  case4 = list(gaussian = 1 / sqrt(2 * pi), laplace = 1 / 2, cauchy = 1 / pi)
)

# Storage for results
results_coef <- list()
set.seed(123)

# Run simulations
for (noise in noise_types) {
  results_coef[[noise]] <- list()
  for (scale in unique(unlist(lapply(cases, `[[`, noise)))) {
    if (!is.null(results_coef[[noise]][[as.character(scale)]])) {
      next  # Skip if already simulated
    }
    results_coef[[noise]][[as.character(scale)]] <- simulate_and_store(
      noise, scale, sample_sizes, N, beta_true
    )
  }
}

# Define plotting parameters
plot_bias_variance <- function(results_coef, sample_sizes, noise_types, cases) {
  colors <- c("red", "blue", "gray60")
  pch_values <- c(3, 4, 18, 20)
  coeff_labels <- c("Beta 0", "Beta 1")
  
  par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))  # 2x2 layout
  
  for (plot_type in c("bias", "variance")) {
    for (coef_idx in seq_along(coeff_labels)) {
      coef_name <- ifelse(coef_idx == 1, "beta_0", "beta_1")
      ylim_range <- range(sapply(results_coef, function(noise_list) {
        sapply(noise_list, function(case_list) {
          abs(case_list[[plot_type]][[coef_name]])
        })
      }), na.rm = TRUE)
      
      plot(NULL, log = "x", xlim = range(sample_sizes), ylim = ylim_range,
           xlab = "Sample Size (T)", ylab = str_to_title(plot_type),
           main = paste(str_to_title(plot_type), "(", coeff_labels[coef_idx], ")"))
      
      for (noise_idx in seq_along(noise_types)) {
        noise <- noise_types[noise_idx]
        case_counter <- 1
        
        for (scale in unique(unlist(lapply(cases, `[[`, noise)))) {
          y_values <- abs(results_coef[[noise]][[as.character(scale)]][[plot_type]][[coef_name]])
          lines(sample_sizes, y_values, col = colors[noise_idx], lty = noise_idx)
          points(sample_sizes, y_values, col = colors[noise_idx], pch = pch_values[case_counter])
          case_counter <- case_counter + 1
        }
      }
      
      legend("topright", legend = str_to_title(noise_types), col = colors, lty = 1:length(noise_types), bty = "n", , inset = c(.2, 0))
      legend("topright", legend = paste("Case", seq_along(pch_values)), pch = pch_values, bty = "n")
    }
  }
}

# Generate and save plot
png("Bias_Variance_Combined.png", width = 1200, height = 800, res = 120)
plot_bias_variance(results_coef, sample_sizes, noise_types, cases)
dev.off()














