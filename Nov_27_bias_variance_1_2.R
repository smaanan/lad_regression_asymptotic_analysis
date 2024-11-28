# Load required libraries
library(quantreg)
library(stringr)
# Function to generate noise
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

# Function to generate noise with standardized f(0)
generate_noise <- function(T, density_type) {
  if (density_type == "gaussian") {
    scale <- 1 / sqrt(2 * pi)  # Ensures f(0) = 1
    return(rnorm(T, mean = 0, sd = scale))
  } else if (density_type == "laplace") {
    scale <- 1 / 2  # Ensures f(0) = 1
    return(rlaplace(T, scale = scale))
  } else if (density_type == "cauchy") {
    scale <- 1 / pi  # Ensures f(0) = 1
    return(rcauchy(T, location = 0, scale = scale))
  } else {
    stop("Unknown density type!")
  }
}

generate_noise <- function(T, density_type, scale = 1) {
  if (density_type == "gaussian") {
    return(rnorm(T, mean = 0, sd = 1 / sqrt(2 * pi)))
  } else if (density_type == "laplace") {
    return(rlaplace(T, scale = 1 / 2 ))
  } else if (density_type == "cauchy") {
    return(rcauchy(T, location = 0, scale = 1 / pi))
  } else {
    stop("Unknown density type!")
  }
}


# Function to generate polynomial data for any p
generate_polynomial_data <- function(T, beta_true, density_type, scale = 1) {
  e <- generate_noise(T, density_type, scale = scale)
  t <- 1:T
  X <- sapply(0:(length(beta_true) - 1), function(p) t^p)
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
betas <- list(
  p1 = c(1, 2),       # True coefficients for p=1
  p2 = c(1, 2, 3)     # True coefficients for p=2
)

# Initialize results storage
results <- list()

set.seed(123)

for (p in names(betas)) {
  beta_true <- betas[[p]]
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
        bias_term <- sum(abs((beta_hat - beta_true) * T^(0:(length(beta_true) - 1))))
        biases[i] <- bias_term
      }
      
      # Store mean (bias) and variance
      bias_results[[noise]] <- c(bias_results[[noise]], mean(biases))
      variance_results[[noise]] <- c(variance_results[[noise]], var(biases))
    }
  }
  results[[p]] <- list(bias = bias_results, variance = variance_results)
}

# Plot results
colors <- c("red", "blue", "gray60")
plot_titles <- c("Bias Curves", "Variance Curves")

png("Bias_Variance_2x2_same_f(0).png", width = 1200, height = 800, res = 120)
par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))

for (p in names(betas)) {
  for (plot_type in c("bias", "variance")) {
    plot_data <- results[[p]][[plot_type]]
    plot(NULL, log = "x", xlim = range(sample_sizes), 
         ylim = range(unlist(plot_data)), 
         xlab = "Sample Size (T)", 
         ylab = str_to_title(plot_type), 
         main = paste(plot_titles[ifelse(plot_type == "bias", 1, 2)], sprintf("(p=%d)", length(betas[[p]]) - 1)))
    
    for (i in seq_along(noise_types)) {
      lines(sample_sizes, plot_data[[noise_types[i]]], col = colors[i], lwd = 2, lty = i)
      points(sample_sizes, plot_data[[noise_types[i]]], col = colors[i], pch = 20)
    }
    legend("topright", legend = str_to_title(noise_types), col = colors, lty = 1:length(noise_types), lwd = 2, pch = 20)
  }
}

dev.off()
