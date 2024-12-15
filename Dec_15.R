# Load required libraries
library(quantreg)
library(doParallel)
library(foreach)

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
  model <- rq(y ~ t, data = data, tau = 0.5)  # LAD regression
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

# Function to compute sigma^2 for Model 2 based on H inverse
compute_sigma2_model2 <- function(scale, noise_type) {
  H_inv_matrix <- H_inv(1)  # For beta0 and beta1
  
  if (noise_type == "Laplace") {
    variance <- H_inv_matrix / (4 * scale^2)
  } else if (noise_type == "Gaussian") {
    variance <- H_inv_matrix / (4 * (scale^2))
  } else if (noise_type == "Cauchy") {
    variance <- H_inv_matrix / (4 * (scale^2))
  } else {
    stop("Unsupported noise type")
  }
  
  return(variance)
}

# Compute percentages with parallelization and progress bar
compute_percentages_parallel <- function(T_values, beta0, beta1, scale, noise_type, sigma_0_matrix, N) {
  satisfied_percentages <- numeric(length(T_values))
  
  # Initialize progress bar
  pb <- txtProgressBar(min = 0, max = length(T_values), style = 3)
  
  for (i in seq_along(T_values)) {
    T <- T_values[i]
    
    # Parallel computation over N
    satisfied_counts <- foreach(sim = 1:N, .combine = '+', .packages = 'quantreg') %dopar% {
      noise <- generate_noise(T, scale, noise_type)
      data <- generate_data_model2(T, beta0, beta1, noise)
      beta0_hat <- compute_beta0_hat_model2(data)
      sqrt(T) * abs(beta0_hat - beta0) <= 1.96 * sqrt(sigma_0_matrix[1, 1])
    }
    
    satisfied_percentages[i] <- (satisfied_counts / N) * 100
    
    # Update progress bar
    setTxtProgressBar(pb, i)
  }
  
  # Close progress bar
  close(pb)
  
  return(satisfied_percentages)
}

# Parameters
beta0 <- 2
beta1 <- 0.5
alpha <- 1/4
scale <- 1
noise_types <- c("Laplace", "Gaussian", "Cauchy")
L <- 10000  # Corresponds to max_T
N <- 1000   # Number of trajectories

n_cores <- detectCores() - 1  # Use all cores except one

# Set up parallel backend once
cl <- makeCluster(n_cores)
registerDoParallel(cl)

# Export necessary functions and variables to the cluster
clusterExport(cl, c("generate_noise", "generate_data_model2", 
                    "compute_beta0_hat_model2", "alpha", 
                    "beta0", "beta1", "scale", "H_inv", "compute_sigma2_model2"))

# Storage for results for Model 2
percentage_results_model2 <- list()
T_alpha_results_model2 <- list()

# Outer loop: Process each noise type for Model 2
for (noise_type in noise_types) {
  cat(sprintf("Processing noise type: %s (Model 2)\n", noise_type))
  
  # Compute sigma^2 for Model 2
  sigma_0_matrix <- compute_sigma2_model2(scale, noise_type)
  
  # Find T(alpha) for Model 2
  T_alpha <- find_T_alpha_model2(alpha, beta0, beta1, scale, noise_type, L, N)
  
  if (is.na(T_alpha)) {
    cat(sprintf("No valid T(alpha) found for %s (Model 2).\n", noise_type))
    next
  }
  T_alpha_results_model2[[noise_type]] <- T_alpha
  cat(sprintf("T(alpha) for %s (Model 2): %d\n", noise_type, T_alpha))
  
  # Check condition for T in [(1.96 * sqrt(sigma_0[1,1]))^(-1/2 + alpha), L]
  T_min <- ceiling((1.96 * sqrt(sigma_0_matrix[1, 1]))^(-1/2 + alpha))
  T_values <- seq(max(T_min, T_alpha), L, by = 100)
  
  # Compute satisfied percentages in parallel with progress bar
  satisfied_percentages <- compute_percentages_parallel(T_values, beta0, beta1, scale,
                                                        noise_type, sigma_0_matrix, N)
  
  # Store results for Model 2
  percentage_results_model2[[noise_type]] <- data.frame(T = T_values, Percentage = satisfied_percentages)
}

# Stop parallel backend
stopCluster(cl)

plot_percentage_results <- function(percentage_results) {
  # Open plotting device
  png("percentage_satisfied_conditions15.png", width = 1200, height = 500, res = 120)
  
  # Set up 1x3 layout
  par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)
  
  # Colors and line types
  colors <- c("blue", "red", "black")
  ltypes <- c(1, 2, 3)
  
  # Calculate global min and max across all noise types
  all_percentages <- unlist(lapply(percentage_results, function(x) x$Percentage))
  y_min <- min(all_percentages) - 5  # Add padding
  y_min <- ifelse(y_min < 0, 0, y_min)  # Ensure y_min is non-negative
  y_max <- max(95, max(all_percentages))  # Ensure 95 is included
  
  # Loop through each noise type
  for (noise_type in names(percentage_results)) {
    data <- percentage_results[[noise_type]]
    
    # Plot percentages
    plot(data$T, data$Percentage, type = "l", col = colors[1], lwd = 2,
         xlab = "Sample Size (T)", ylab = "Percentage (%)",
         ylim = c(y_min, y_max),
         main = paste("Satisfied Percentages for", noise_type, "Noise"))
    
    grid()
    # Add threshold line
    abline(h = 95, col = colors[2], lty = ltypes[2], lwd = 2)
    
    # Add average line
    avg_percentage <- mean(data$Percentage)
    abline(h = avg_percentage, col = colors[3], lty = ltypes[3], lwd = 2)
    
    # Add legend
    legend("topright", 
           legend = c("Satisfied Percentages", "95% Threshold", "Average"), 
           col = colors, 
           lty = ltypes, 
           lwd = 2)
  }
  
  # Close plotting device
  dev.off()
}

plot_percentage_results(percentage_results_model2)
