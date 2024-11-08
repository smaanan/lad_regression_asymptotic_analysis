# Load necessary libraries
library(quantreg)  # For LAD (L1) estimation

set.seed(123)  # Fix seed for reproducibility

# Function to generate data with Cauchy or t-distributed noise
generate_data <- function(T, beta_true, noise_type = "cauchy", df = 3) {
  if (noise_type == "cauchy") {
    e <- rcauchy(T, location = 0, scale = 1)  # Cauchy noise
  } else if (noise_type == "t") {
    e <- rt(T, df = df)  # t-distributed noise
  }
  
  X <- cbind(1, 1:T)  # Design matrix for y = beta_1 + beta_2 * t
  y <- X %*% beta_true + e
  return(list(X = X, y = y))
}

# Function to fit OLS (L2) and LAD (L1) models
fit_models <- function(X, y) {
  ols_fit <- lm(y ~ X[, 2])
  lad_fit <- rq(y ~ X[, 2], tau = 0.5, method = "fn")
  return(list(beta_ols = coef(ols_fit), beta_lad = coef(lad_fit)))
}

# Function to calculate error metrics (MSE and MAE)
calculate_errors <- function(beta_hat, beta_true) {
  mse <- mean((beta_hat - beta_true)^2)  # Mean squared error
  mae <- mean(abs(beta_hat - beta_true))  # Mean absolute error
  return(list(mse = mse, mae = mae))
}

# Parameters
beta_true <- c(1, 2)  # True beta values
sample_sizes <- c(10, 50, 100, 500, 1000)  # Different sample sizes
iterations <- 1000  # Number of iterations

# Simulate and compare performance for both noise types
results <- data.frame(SampleSize = integer(),
                      NoiseType = character(),
                      Estimator = character(),
                      MSE = numeric(),
                      MAE = numeric())

# Run simulations for each sample size and noise type
for (T in sample_sizes) {
  for (noise_type in c("cauchy", "t")) {
    for (i in 1:iterations) {
      data <- generate_data(T, beta_true, noise_type = noise_type, df = 3)
      X <- data$X
      y <- data$y
      
      # Fit models
      estimates <- fit_models(X, y)
      
      # Calculate errors for OLS
      errors_ols <- calculate_errors(estimates$beta_ols, beta_true)
      results <- rbind(results, data.frame(SampleSize = T,
                                           NoiseType = noise_type,
                                           Estimator = "L2 (OLS)",
                                           MSE = errors_ols$mse,
                                           MAE = errors_ols$mae))
      
      # Calculate errors for LAD
      errors_lad <- calculate_errors(estimates$beta_lad, beta_true)
      results <- rbind(results, data.frame(SampleSize = T,
                                           NoiseType = noise_type,
                                           Estimator = "L1 (LAD)",
                                           MSE = errors_lad$mse,
                                           MAE = errors_lad$mae))
    }
  }
}

# Aggregate results
agg_results <- aggregate(cbind(MSE, MAE) ~ SampleSize + NoiseType + Estimator, data = results, FUN = mean)

# Separate aggregated results by noise type
agg_cauchy <- subset(agg_results, NoiseType == "cauchy")
agg_t <- subset(agg_results, NoiseType == "t")

# Plot MAE and MSE for LAD and OLS with log scale
png("LAD_vs_OLS_MAE_MSE_log_scale.png", width = 1200, height = 800, res = 150)
par(mfrow = c(2, 2))

# MAE Comparison for Cauchy noise
plot(agg_cauchy$SampleSize[agg_cauchy$Estimator == "L1 (LAD)"], 
     agg_cauchy$MAE[agg_cauchy$Estimator == "L1 (LAD)"], 
     type = "b", col = "red", pch = 19, log = "y", ylim = range(agg_cauchy$MAE),
     xlab = "Sample Size (T)", ylab = "MAE (Log Scale)",
     main = "MAE (Cauchy Noise)")
lines(agg_cauchy$SampleSize[agg_cauchy$Estimator == "L2 (OLS)"], 
      agg_cauchy$MAE[agg_cauchy$Estimator == "L2 (OLS)"], 
      type = "b", col = "blue", pch = 19)
grid()

# MAE Comparison for t-distribution noise
plot(agg_t$SampleSize[agg_t$Estimator == "L1 (LAD)"], 
     agg_t$MAE[agg_t$Estimator == "L1 (LAD)"], 
     type = "b", col = "red", pch = 19, log = "y", ylim = range(agg_t$MAE),
     xlab = "Sample Size (T)", ylab = "MAE (Log Scale)",
     main = "MAE (t-Distribution Noise)")
lines(agg_t$SampleSize[agg_t$Estimator == "L2 (OLS)"], 
      agg_t$MAE[agg_t$Estimator == "L2 (OLS)"], 
      type = "b", col = "blue", pch = 19)
grid()

legend("topright", legend = c("L1 (LAD)", "L2 (OLS)"), col = c("red", "blue"), pch = 19)

# MSE Comparison for Cauchy noise
plot(agg_cauchy$SampleSize[agg_cauchy$Estimator == "L1 (LAD)"], 
     agg_cauchy$MSE[agg_cauchy$Estimator == "L1 (LAD)"], 
     type = "b", col = "red", pch = 19, log = "y", ylim = range(agg_cauchy$MSE),
     xlab = "Sample Size (T)", ylab = "MSE (Log Scale)",
     main = "MSE (Cauchy Noise)")
lines(agg_cauchy$SampleSize[agg_cauchy$Estimator == "L2 (OLS)"], 
      agg_cauchy$MSE[agg_cauchy$Estimator == "L2 (OLS)"], 
      type = "b", col = "blue", pch = 19)
grid()

# MSE Comparison for t-distribution noise
plot(agg_t$SampleSize[agg_t$Estimator == "L1 (LAD)"], 
     agg_t$MSE[agg_t$Estimator == "L1 (LAD)"], 
     type = "b", col = "red", pch = 19, log = "y", ylim = range(agg_t$MSE),
     xlab = "Sample Size (T)", ylab = "MSE (Log Scale)",
     main = "MSE (t-Distribution Noise)")
lines(agg_t$SampleSize[agg_t$Estimator == "L2 (OLS)"], 
      agg_t$MSE[agg_t$Estimator == "L2 (OLS)"], 
      type = "b", col = "blue", pch = 19)
grid()

legend("topright", legend = c("L1 (LAD)", "L2 (OLS)"), col = c("red", "blue"), pch = 19)

par(mfrow = c(1, 1))
dev.off()
