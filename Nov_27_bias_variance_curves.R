# Load required libraries
library(quantreg)

# Function to generate noise
generate_noise <- function(T, density_type, scale = 1) {
  if (density_type == "gaussian") {
    return(rnorm(T, mean = 0, sd = scale))
  } else if (density_type == "laplace") {
    return(rexp(T, rate = 1 / scale) - rexp(T, rate = 1 / scale))
  } else if (density_type == "cauchy") {
    return(rcauchy(T, location = 0, scale = scale))
  } else {
    stop("Unknown density type!")
  }
}

# Function to generate polynomial data
generate_polynomial_data <- function(T, beta_true, density_type, scale = 1) {
  e <- generate_noise(T, density_type, scale = scale)
  t <- 1:T
  X <- cbind(1, t)
  y <- X %*% beta_true + e
  return(list(X = X, y = y))
}

# Function to fit LAD model and retrieve coefficients
fit_lad <- function(X, y) {
  fit <- rq(y ~ X[, -1], tau = 0.5, method = "fn")
  return(coef(fit))
}

# Parameters
sample_sizes <- c(50, 100, 200, 500, 1000, 2000, 5000)
N <- 1000  # Number of replications
noise_types <- c("gaussian", "laplace", "cauchy")
beta_true <- c(1, 2)  # True coefficients

# Initialize results storage
bias_results <- list()
variance_results <- list()

for (noise in noise_types) {
  bias_results[[noise]] <- numeric()
  variance_results[[noise]] <- numeric()
  
  for (T in sample_sizes) {
    biases <- numeric(N)
    
    for (i in 1:N) {
      data <- generate_polynomial_data(T, beta_true, noise)
      X <- data$X
      y <- data$y
      beta_hat <- fit_lad(X, y)
      
      # Compute the unnormalized quantity
      bias_term <- abs((beta_hat[1] - beta_true[1]) + (beta_hat[2] - beta_true[2]) * T)
      biases[i] <- bias_term
    }
    
    # Store mean (bias) and variance
    bias_results[[noise]] <- c(bias_results[[noise]], mean(biases))
    variance_results[[noise]] <- c(variance_results[[noise]], var(biases))
  }
}

# Plot results
colors <- c("red", "blue", "gray60")

# Bias Plot
png("Bias_Curves.png", width = 900, height = 600, res = 120)
plot(NULL, log = "x", xlim = range(sample_sizes), ylim = range(unlist(bias_results)),
     xlab = "Sample Size (T)", ylab = "Bias", main = "Bias Curves")
for (i in seq_along(noise_types)) {
  lines(sample_sizes, bias_results[[noise_types[i]]], col = colors[i], lwd = 2, lty = i)
  points(sample_sizes, bias_results[[noise_types[i]]], col = colors[i], pch = 20)
}
legend("topright", legend = str_to_title(noise_types), col = colors, lty = 1:length(noise_types), lwd = 2)
dev.off()

# Variance Plot
png("Variance_Curves.png", width = 900, height = 600, res = 120)
plot(NULL, log = "x", xlim = range(sample_sizes), ylim = range(unlist(variance_results)),
     xlab = "Sample Size (T)", ylab = "Variance", main = "Variance Curves")
for (i in seq_along(noise_types)) {
  lines(sample_sizes, variance_results[[noise_types[i]]], col = colors[i], lwd = 2, lty = i)
  points(sample_sizes, variance_results[[noise_types[i]]], col = colors[i], pch = 20)
}
legend("topright", legend = str_to_title(noise_types), col = colors, lty = 1:length(noise_types), lwd = 2)
dev.off()
