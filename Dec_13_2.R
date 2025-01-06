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
max_T <- 50000
N <- 1000

# Generate fixed noise trajectory
set.seed(123)

# Storage for results
beta0_hats <- list()
T_alpha_values <- list()

# Determine T(alpha) and verify the condition for T >= T(alpha)
for (noise_type in noise_types) {
  cat(sprintf("Processing noise type: %s\n", noise_type))
  
  # Generate fixed noise trajectory
  fixed_noise <- generate_noise(10^6, scale = scale, type = noise_type)
  
  # Find T(alpha)
  T_alpha <- find_T_alpha(alpha, beta0, scale, noise_type, max_T, N)
  T_alpha_values[[noise_type]] <- T_alpha
  cat(sprintf("T(alpha) for %s: %d\n", noise_type, T_alpha))
  
  # Initialize storage for beta0_hat
  beta0_hats[[noise_type]] <- numeric(length = length(seq(T_alpha, max_T, by = 100)))
  
  # Verify condition for T >= T(alpha)
  idx <- 1
  for (T in seq(T_alpha, max_T, by = 100)) {
    data <- generate_data_model1(T, beta0, fixed_noise)
    beta0_hat <- compute_beta0_hat(data)
    beta0_hats[[noise_type]][idx] <- sqrt(T) * abs(beta0_hat - beta0)
    idx <- idx + 1
  }
}

# Plot the results
png("condition_check_plot.png", width = 1200, height = 800, res = 150)
par(mfrow = c(3, 1), mar = c(5, 5, 4, 2) + 0.1)

for (noise_type in noise_types) {
  T_values <- seq(T_alpha_values[[noise_type]], max_T, by = 100)
  plot(T_values, beta0_hats[[noise_type]], type = "l", col = "blue",
       xlab = "T", ylab = expression(T^{1/2} * "|" * hat(beta)[0](T) - beta[0] * "|"),
       main = paste("Condition Check for", noise_type, "Noise"))
  abline(h = 1.96 * sigma_0_values[[noise_type]], col = "red", lty = 2)  # Threshold
}

dev.off()

# Save T(alpha) results
write.csv(data.frame(Noise_Type = names(T_alpha_values), T_alpha = unlist(T_alpha_values)),
          "T_alpha_results.csv", row.names = FALSE)

cat("Simulation complete. Results saved.\n")




# Plot the results with adjusted ylim and side-by-side layout
png("condition_check_plot2x.png", width = 1200, height = 500, res = 120)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)

for (noise_type in noise_types) {
  T_values <- seq(T_alpha_values[[noise_type]], max_T, by = 100)
  threshold <- 1.96 * sigma_0_values[[noise_type]]
  
  # Determine ylim dynamically to include the threshold line
  ylim_range <- range(c(beta0_hats[[noise_type]], threshold))
  
  plot(T_values, beta0_hats[[noise_type]], type = "l", col = "blue", ylim = ylim_range,
       xlab = "T", ylab = expression(T^{1/2} * "|" * hat(beta)[0](T) - beta[0] * "|"),
       # main = paste("Condition Check for", noise_type, "Noise"),
       main = bquote(T^{1/2} * "|" * hat(beta)[0](T) - beta[0] * "|" ~ "vs" ~ 1.96 * sigma[0] ~ "|" ~ .(noise_type) ~ "Noise"))
  abline(h = threshold, col = "red", lty = 2)  # Threshold line
  
  grid()
  
  # Add a legend
  legend("topright", legend = c(expression(1.96 * sigma[0]), 
                                expression(T^{1/2} * "|" * hat(beta)[0](T) - beta[0] * "|")), 
         col = c("red", "blue"), lty = c(2, 1))
}

dev.off()

