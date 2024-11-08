# Load necessary libraries
library(quantreg)

set.seed(123)  # For reproducibility

# Function to generate data with normal or heavy-tailed noise
generate_data <- function(T, beta_true, noise_type = "normal", scale = 1) {
  if (noise_type == "normal") {
    e <- rnorm(T, mean = 0, sd = scale)  # Normal noise
  } else if (noise_type == "cauchy") {
    e <- rcauchy(T, scale = scale)  # Cauchy noise for heavy-tailed distribution
  }
  
  X <- cbind(1, 1:T)  # Design matrix for y = beta_1 + beta_2 * t
  y <- X %*% beta_true + e
  return(list(X = X, y = y))
}

# Function to fit OLS and LAD models
fit_models <- function(X, y) {
  ols_fit <- lm(y ~ X[, 2])
  lad_fit <- rq(y ~ X[, 2], tau = 0.5, method = "fn")
  
  return(list(beta_ols = coef(ols_fit), beta_lad = coef(lad_fit)))
}

# Function to calculate MAE
calculate_mae <- function(beta_hat, beta_true) {
  return(mean(abs(beta_hat - beta_true)))
}

# Parameters
beta_true <- c(1, 2)  # True beta values
sample_sizes <- c(10, 50, 100, 500, 1000)  # Different sample sizes
iterations <- 100  # Number of iterations
noise_type <- "cauchy"  # Use heavy-tailed noise

# Data frame to store results
results <- data.frame(SampleSize = integer(),
                      Estimator = character(),
                      MAE = numeric())

# Simulation loop
for (T in sample_sizes) {
  mae_ols <- numeric(iterations)
  mae_lad <- numeric(iterations)
  
  for (i in 1:iterations) {
    # Generate data with heavy-tailed Cauchy noise
    data <- generate_data(T, beta_true, noise_type)
    X <- data$X
    y <- data$y
    
    # Fit models
    estimates <- fit_models(X, y)
    
    # Calculate MAE for OLS and LAD
    mae_ols[i] <- calculate_mae(estimates$beta_ols, beta_true)
    mae_lad[i] <- calculate_mae(estimates$beta_lad, beta_true)
  }
  
  # Store average MAE for each sample size and estimator
  results <- rbind(results, data.frame(SampleSize = T, Estimator = "L2 (OLS)", MAE = mean(mae_ols)))
  results <- rbind(results, data.frame(SampleSize = T, Estimator = "L1 (LAD)", MAE = mean(mae_lad)))
}

png("cauchy_noise.png", width = 800, height = 600, res = 120)

# Plot L1 (LAD) results first with log scale
plot(results$SampleSize[results$Estimator == "L1 (LAD)"], 
     results$MAE[results$Estimator == "L1 (LAD)"], 
     type = "b", col = "red", pch = 19, log = "x", 
     xlab = "Sample Size (T)", ylab = "MAE (Log scale)", 
     main = "Mean Absolute Error (Cauchy Noise)",
     ylim = range(results$MAE))  # Set ylim to cover both L1 and L2 ranges

# Add L2 (OLS) results to the same plot
lines(results$SampleSize[results$Estimator == "L2 (OLS)"], 
      results$MAE[results$Estimator == "L2 (OLS)"], 
      type = "b", col = "blue", pch = 19)

grid()

# Add legend
legend("topright", legend = c("L1 (LAD)", "L2 (OLS)"), col = c("red", "blue"), pch = 19)

dev.off()
