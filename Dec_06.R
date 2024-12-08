# Load required libraries
library(quantreg)

# Define Laplace noise generator
generate_laplace_noise <- function(n, scale = 1) {
  u <- runif(n, min = -0.5, max = 0.5)
  return(-scale * sign(u) * log(1 - 2 * abs(u)))
}

# Generate data for Model 1: y_i = beta_0 + e_i
generate_data_model1 <- function(T, beta0, noise) {
  e <- noise[1:T]
  y <- beta0 + e
  return(y)
}

# Generate data for Model 2: y_i = beta_0 + beta_1 * i + e_i
generate_data_model2 <- function(T, beta0, beta1, noise) {
  i <- 1:T
  e <- noise[1:T]
  y <- beta0 + beta1 * i + e
  return(data.frame(y = y, i = i))
}

# Compute beta_0 and beta_1 estimates
fit_lad_model2 <- function(data) {
  fit <- rq(y ~ i, data = data, tau = 0.5)
  return(coef(fit)) # Returns beta_0 and beta_1
}

# Define Hilbert matrix inverse function
H_inv <- function(p) {
  H <- matrix(1 / (outer(1:(p + 1), 1:(p + 1), `+`) - 1), nrow = p + 1)
  solve(H)
}

# Parameters
beta0 <- 2
beta1 <- 0.5
T_values <- c(1000, 2000, 5000, 10000, 20000, 30000, 40000, 50000) # Sample sizes
scale <- 1
N <- 1000  # Number of repetitions
set.seed(123)

# Pre-computed normal probabilities
normal_prob <- function(sigma2, T) {
  threshold <- T^(-1/4)
  2 * (1 - pnorm(threshold, mean = 0, sd = sqrt(sigma2)))
}

# Initialize results
results_model1 <- data.frame()
results_model2 <- data.frame()

# Run simulations
for (T in T_values) {
  
  print(paste("Processing T =", T)) # Log the current sample size
  
  laplace_noise <- generate_laplace_noise(N * T, scale = scale)
  sigma2_model1 <- 1 / (4 * scale^2)  # Variance for Laplace density
  
  # Model 1
  abs_diff_model1 <- replicate(N, {
    y <- generate_data_model1(T, beta0, laplace_noise)
    beta0_hat <- median(y)
    abs(beta0_hat - beta0)
  })
  
  prob_model1 <- mean(abs_diff_model1 >= T^(-1/4))
  ratio_model1 <- prob_model1 / normal_prob(sigma2_model1, T)
  results_model1 <- rbind(results_model1, data.frame(T = T, Ratio = ratio_model1))
  
  # Model 2
  H_inv_matrix <- H_inv(1)  # Hilbert matrix inverse for p = 1 (intercept and slope)
  
  # Absolute differences
  abs_diff_beta0 <- replicate(N, {
    data <- generate_data_model2(T, beta0, beta1, laplace_noise)
    beta_hat <- fit_lad_model2(data)
    abs(beta_hat[1] - beta0)
  })
  
  abs_diff_beta1 <- replicate(N, {
    data <- generate_data_model2(T, beta0, beta1, laplace_noise)
    beta_hat <- fit_lad_model2(data)
    abs(beta_hat[2] - beta1)
  })
  
  # Probabilities
  prob_beta0 <- mean(abs_diff_beta0 >= T^(-1/4))
  prob_beta1 <- mean(abs_diff_beta1 >= T^(-5/4))
  
  # Variances
  sigma2_beta0 <- H_inv_matrix[1, 1] / (4 * scale^2)
  sigma2_beta1 <- H_inv_matrix[2, 2] / (4 * scale^2)
  
  # Ratios
  ratio_beta0 <- prob_beta0 / normal_prob(sigma2_beta0, T)
  ratio_beta1 <- prob_beta1 / normal_prob(sigma2_beta1, T)
  
  # Store results
  results_model2 <- rbind(results_model2, data.frame(T = T, Ratio_Beta0 = ratio_beta0, Ratio_Beta1 = ratio_beta1))
}

# Save results
write.csv(results_model1, "results_model1.csv", row.names = FALSE)
write.csv(results_model2, "results_model2.csv", row.names = FALSE)

# Plot results
png("ratios_model1.png", width = 800, height = 600, res = 120)
plot(results_model1$T, results_model1$Ratio, type = "b", log = "x", col = "blue",
     xlab = "Sample Size (T)", ylab = "Ratio", main = "Ratios for Model 1")
grid()
dev.off()

png("ratios_model2.png", width = 800, height = 600, res = 120)
matplot(results_model2$T, results_model2[, -1], type = "b", log = "x", col = c("red", "green"),
        xlab = "Sample Size (T)", ylab = "Ratio",
        main = "Ratios for Model 2", lty = 1, pch = 16:17)
legend("topright", legend = c(expression(beta[0]), expression(beta[1])),
       col = c("red", "green"), lty = 1, pch = 16:17)
grid()
dev.off()
