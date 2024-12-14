library(quantreg)

# Define noise generator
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

# Generate data for Model 1: y_t = beta0 + e_t
generate_data_model1 <- function(T, beta0, noise) {
  y <- beta0 + noise[1:T]
  return(data.frame(y = y))
}

# Compute median (LAD estimator for beta_0 in Model 1)
compute_beta0_hat <- function(data) {
  return(median(data$y))
}

# Function to find T(alpha) for a given noise type and alpha
find_T_alpha <- function(alpha, beta0, scale, noise_type, max_T, N) {
  for (T in seq(100, max_T, by = 100)) {
    abs_diff <- replicate(N, {
      noise <- generate_noise(T, scale, noise_type)
      data <- generate_data_model1(T, beta0, noise)
      abs(compute_beta0_hat(data) - beta0)
    })
    
    if (all(abs_diff < T^(-alpha))) {
      return(T)
    }
  }
  return(NA)  # Return NA if no T(alpha) is found
}

# Parameters
beta0 <- 2
alpha <- 1/4
scale <- 1
sigma_0_values <- list(
  Laplace = 1 / (4 * (1 / (2 * scale))^2),
  Gaussian = 1 / (4 * (1 / (sqrt(2 * pi) * scale))^2),
  Cauchy = 1 / (4 * (1 / (pi * scale))^2)
)
noise_types <- names(sigma_0_values)
L <- 50000  # Corresponds to max_T in the previous experiment
N <- 1000

# Generate fixed noise trajectory
set.seed(123)

# Storage for results
percentage_results <- list()
T_alpha_results <- list()

# Outer loop: Process each noise type
for (noise_type in noise_types) {
  cat(sprintf("Processing noise type: %s\n", noise_type))
  
  # Find T(alpha)
  T_alpha <- find_T_alpha(alpha, beta0, scale, noise_type, L, N)
  
  if (is.na(T_alpha)) {
    cat(sprintf("No valid T(alpha) found for %s.\n", noise_type))
    next
  }
  T_alpha_results[[noise_type]] <- T_alpha
  cat(sprintf("T(alpha) for %s: %d\n", noise_type, T_alpha))
  
  # Check condition for T in [(1.96 * sigma_0)^(-1/2 + alpha), L]
  T_min <- ceiling((1.96 * sigma_0_values[[noise_type]])^(-1/2 + alpha))
  T_values <- seq(max(T_min, T_alpha), L, by = 100)
  
  satisfied_percentages <- numeric(length(T_values))
  
  # Initialize progress bar
  pb <- txtProgressBar(min = 0, max = length(T_values), style = 3)
  
  for (i in seq_along(T_values)) {
    T <- T_values[i]
    satisfied_counts <- 0
    
    for (trajectory in 1:N) {
      noise <- generate_noise(T, scale, noise_type)
      data <- generate_data_model1(T, beta0, noise)
      beta0_hat <- compute_beta0_hat(data)
      
      # Check the condition
      if (sqrt(T) * abs(beta0_hat - beta0) <= 1.96 * sigma_0_values[[noise_type]]) {
        satisfied_counts <- satisfied_counts + 1
      }
    }
    
    satisfied_percentages[i] <- (satisfied_counts / N) * 100
    
    # Update progress bar
    setTxtProgressBar(pb, i)
  }
  
  # Close progress bar
  close(pb)
  
  # Store results
  percentage_results[[noise_type]] <- data.frame(T = T_values, Percentage = satisfied_percentages)
}

plot_percentage_results <- function(percentage_results) {
  # Open plotting device
  png("percentage_satisfied_conditions.png", width = 1200, height = 500, res = 120)
  
  # Set up 1x3 layout
  par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)
  
  # Colors and line types
  colors <- c("blue", "red", "black")
  ltypes <- c(1, 2, 3)
  
  # Loop through each noise type
  for (noise_type in names(percentage_results)) {
    data <- percentage_results[[noise_type]]
    
    # Dynamic range for y-axis
    y_range <- range(data$Percentage) + c(-5, 5)
    
    # Plot percentages
    plot(data$T, data$Percentage, type = "l", col = colors[1], lwd = 2,
         xlab = "Sample Size (T)", ylab = "Percentage (%)",
         ylim = y_range,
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

# Example Usage
plot_percentage_results(percentage_results)
