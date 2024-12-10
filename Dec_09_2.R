# Load required library
library(quantreg)

# Define noise generators
generate_laplace_noise <- function(n, scale = 1) {
  rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale)
}

generate_gaussian_noise <- function(n, mean = 0, sd = 1) {
  rnorm(n, mean = mean, sd = sd)
}

generate_cauchy_noise <- function(n, location = 0, scale = 1) {
  rcauchy(n, location = location, scale = scale)
}

# Generate data for Model 2: y_i = beta_0 + beta_1 * i + e_i
generate_data_model2 <- function(T, beta0, beta1, noise) {
  i <- 1:T
  e <- noise[1:T]
  y <- beta0 + beta1 * i + e
  return(data.frame(y = y, i = i))
}

# Compute beta_0 and beta_1 estimates using LAD
fit_lad_model2 <- function(data) {
  fit <- rq(y ~ i, data = data, tau = 0.5, method = "fn")
  return(coef(fit)) # Returns beta_0 and beta_1
}

# Parameters
beta0 <- 2
beta1 <- 0.5
max_length <- 10^6 # Fixed trajectory length
T_values <- c(1000, 2000, 5000, 10000, 50000, 100000, 500000) # Sample sizes
scale <- 1

# Generate fixed trajectories for each noise type
set.seed(123)
fixed_laplace_noise <- generate_laplace_noise(max_length, scale = scale)
fixed_gaussian_noise <- generate_gaussian_noise(max_length, mean = 0, sd = scale)
fixed_cauchy_noise <- generate_cauchy_noise(max_length, location = 0, scale = scale)

# Initialize result storage
results <- list(Laplace = data.frame(), Gaussian = data.frame(), Cauchy = data.frame())

# Helper function to compute results for a given noise type
compute_results <- function(T_values, fixed_noise, noise_type) {
  result <- data.frame()
  for (T in T_values) {
    # Generate data for the current sample size using the fixed noise
    data <- generate_data_model2(T, beta0, beta1, fixed_noise)
    
    # Estimate beta_0 and beta_1
    beta_hat <- fit_lad_model2(data)
    
    # Store results
    result <- rbind(result, 
                    data.frame(T = T, 
                               Beta0_Estimate = beta_hat[1], 
                               Beta1_Estimate = beta_hat[2]))
  }
  return(result)
}

# Compute results for each noise type
results$Laplace <- compute_results(T_values, fixed_laplace_noise, "Laplace")
results$Gaussian <- compute_results(T_values, fixed_gaussian_noise, "Gaussian")
results$Cauchy <- compute_results(T_values, fixed_cauchy_noise, "Cauchy")

# Save results to CSV
write.csv(results$Laplace, "results_laplace.csv", row.names = FALSE)
write.csv(results$Gaussian, "results_gaussian.csv", row.names = FALSE)
write.csv(results$Cauchy, "results_cauchy.csv", row.names = FALSE)

# Print summary of results
print("Results for Laplace noise:")
print(results$Laplace)
print("Results for Gaussian noise:")
print(results$Gaussian)
print("Results for Cauchy noise:")
print(results$Cauchy)




# Plot convergence for each noise type
png("trajectory_convergence_3x2.png", width = 1000, height = 1200, res = 150)

# Set up 3x2 layout
par(mfrow = c(3, 2))

# Helper function to plot results for a given noise type
plot_results <- function(results, noise_type, beta0, beta1) {
  # Adjust margins to avoid truncation of labels and titles
  par(mar = c(5, 5, 4, 2))  # Bottom, left, top, right margins
  
  # Determine ylim dynamically for better visibility
  ylim_beta0 <- range(results$Beta0_Estimate, beta0) + c(-0.001, 0.001)
  ylim_beta1 <- range(results$Beta1_Estimate, beta1)
  
  # Plot for Beta0
  plot(results$T, results$Beta0_Estimate, type = "b", log = "x", col = "red",
       xlab = "Sample Size (T)", ylab = expression(hat(beta)[0]),
       main = bquote("Convergence of " ~ hat(beta)[0] ~ "(" ~ .(noise_type) ~ ")"),
       pch = 16, ylim = ylim_beta0)
  abline(h = beta0, col = "black", lty = 2) # True value of beta0
  grid()
  
  # Plot for Beta1
  plot(results$T, results$Beta1_Estimate, type = "b", log = "x", col = "blue",
       xlab = "Sample Size (T)", ylab = expression(hat(beta)[1]),
       main = bquote("Convergence of " ~ hat(beta)[1] ~ "(" ~ .(noise_type) ~ ")"),
       pch = 16, ylim = ylim_beta1)
  abline(h = beta1, col = "black", lty = 2) # True value of beta1
  grid()
}


# Generate plots for each noise type
plot_results(results$Laplace, "Laplace", beta0, beta1)
plot_results(results$Gaussian, "Gaussian", beta0, beta1)
plot_results(results$Cauchy, "Cauchy", beta0, beta1)

dev.off()

cat("Plots saved as 'trajectory_convergence_3x2.png'.\n")
