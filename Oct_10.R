# Load necessary libraries
library(quantreg)  # For LAD (L1) estimation

set.seed(123)  # Fix seed for reproducibility

# Function to generate the data with normal or Laplace noise
generate_data <- function(T, beta_true, noise_type = "normal", sigma0 = 1) {
  if (noise_type == "normal") {
    e <- rnorm(T, mean = 0, sd = sigma0)  # Normal noise
  } else if (noise_type == "laplace") {
    rlaplace <- function(n, scale) {
      return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
    }
    e <- rlaplace(T, scale = sigma0)  # Laplace noise
  }
  
  X <- cbind(1, 1:T)  # Design matrix for y = beta_1 + beta_2 * t
  y <- X %*% beta_true + e
  return(list(X = X, y = y))
}

# Function to fit OLS (L2) and LAD (L1) models
fit_models <- function(X, y) {
  # Fit OLS (L2) using lm
  ols_fit <- lm(y ~ X[, 2])
  beta_ols <- coef(ols_fit)
  
  # Fit LAD (L1) using rq
  lad_fit <- rq(y ~ X[, 2], tau = 0.5)
  beta_lad <- coef(lad_fit)
  
  return(list(beta_ols = beta_ols, beta_lad = beta_lad))
}

# Function to calculate error metrics (MSE and MAE)
calculate_errors <- function(beta_hat, beta_true) {
  mse <- mean((beta_hat - beta_true)^2)  # Mean squared error
  mae <- mean(abs(beta_hat - beta_true))  # Mean absolute error
  return(list(mse = mse, mae = mae))
}

# Parameters
beta_true <- c(1, 2)  # True beta values
sample_size <- 100  # Sample size
noise_levels <- c(0.5, 1, 2)  # Different noise scales
iterations <- 100  # Number of iterations

# Simulate and compare performance for both noise types
results <- data.frame(NoiseType = character(),
                      NoiseLevel = numeric(),
                      Estimator = character(),
                      MSE = numeric(),
                      MAE = numeric())

# Run multiple simulations
for (noise_level in noise_levels) {
  for (noise_type in c("normal", "laplace")) {
    for (i in 1:iterations) {
      # Generate data
      data <- generate_data(sample_size, beta_true, noise_type = noise_type, sigma0 = noise_level)
      X <- data$X
      y <- data$y
      
      # Fit models
      estimates <- fit_models(X, y)
      
      # Calculate errors for OLS (L2)
      errors_ols <- calculate_errors(estimates$beta_ols, beta_true)
      results <- rbind(results, data.frame(NoiseType = noise_type,
                                           NoiseLevel = noise_level,
                                           Estimator = "L2 (OLS)",
                                           MSE = errors_ols$mse,
                                           MAE = errors_ols$mae))
      
      # Calculate errors for LAD (L1)
      errors_lad <- calculate_errors(estimates$beta_lad, beta_true)
      results <- rbind(results, data.frame(NoiseType = noise_type,
                                           NoiseLevel = noise_level,
                                           Estimator = "L1 (LAD)",
                                           MSE = errors_lad$mse,
                                           MAE = errors_lad$mae))
    }
  }
}

# Prepare data for plotting
results_normal <- subset(results, NoiseType == "normal")
results_laplace <- subset(results, NoiseType == "laplace")

png("L1vsL2New.png", width = 1200, height = 900, res = 150)
# Set up 2x2 plotting layout
par(mfrow = c(2, 2))

# Aggregate MSE and MAE by NoiseLevel and Estimator for Normal noise
agg_normal <- aggregate(cbind(MSE, MAE) ~ NoiseLevel + Estimator, data = results_normal, FUN = mean)

# Plot MSE for Normal noise
plot(agg_normal$NoiseLevel[agg_normal$Estimator == "L2 (OLS)"], 
     agg_normal$MSE[agg_normal$Estimator == "L2 (OLS)"], 
     type = "b", col = "blue", pch = 19, xlab = "Noise Level", ylab = "MSE",
     main = "MSE (Normal Noise)", ylim = range(agg_normal$MSE))
lines(agg_normal$NoiseLevel[agg_normal$Estimator == "L1 (LAD)"], 
      agg_normal$MSE[agg_normal$Estimator == "L1 (LAD)"], 
      type = "b", col = "red", pch = 19)
legend("topleft", legend = c("L2 (OLS)", "L1 (LAD)"), col = c("blue", "red"), pch = 19)

# Plot MAE for Normal noise
plot(agg_normal$NoiseLevel[agg_normal$Estimator == "L2 (OLS)"], 
     agg_normal$MAE[agg_normal$Estimator == "L2 (OLS)"], 
     type = "b", col = "blue", pch = 19, xlab = "Noise Level", ylab = "MAE",
     main = "MAE (Normal Noise)", ylim = range(agg_normal$MAE))
lines(agg_normal$NoiseLevel[agg_normal$Estimator == "L1 (LAD)"], 
      agg_normal$MAE[agg_normal$Estimator == "L1 (LAD)"], 
      type = "b", col = "red", pch = 19)

# Aggregate MSE and MAE by NoiseLevel and Estimator for Laplace noise
agg_laplace <- aggregate(cbind(MSE, MAE) ~ NoiseLevel + Estimator, data = results_laplace, FUN = mean)

# Plot MSE for Laplace noise
plot(agg_laplace$NoiseLevel[agg_laplace$Estimator == "L2 (OLS)"], 
     agg_laplace$MSE[agg_laplace$Estimator == "L2 (OLS)"], 
     type = "b", col = "blue", pch = 19, xlab = "Noise Level", ylab = "MSE",
     main = "MSE (Laplace Noise)", ylim = range(agg_laplace$MSE))
lines(agg_laplace$NoiseLevel[agg_laplace$Estimator == "L1 (LAD)"], 
      agg_laplace$MSE[agg_laplace$Estimator == "L1 (LAD)"], 
      type = "b", col = "red", pch = 19)

# Plot MAE for Laplace noise
plot(agg_laplace$NoiseLevel[agg_laplace$Estimator == "L2 (OLS)"], 
     agg_laplace$MAE[agg_laplace$Estimator == "L2 (OLS)"], 
     type = "b", col = "blue", pch = 19, xlab = "Noise Level", ylab = "MAE",
     main = "MAE (Laplace Noise)", ylim = range(agg_laplace$MAE))
lines(agg_laplace$NoiseLevel[agg_laplace$Estimator == "L1 (LAD)"], 
      agg_laplace$MAE[agg_laplace$Estimator == "L1 (LAD)"], 
      type = "b", col = "red", pch = 19)

# Reset plot layout
par(mfrow = c(1, 1))
dev.off()
