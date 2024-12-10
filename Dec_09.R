library(quantreg)

generate_noise <- function(n, noise_type, scale = 1) {
  if (noise_type == "Laplace") {
    return(rexp(n, rate = 1 / scale) - rexp(n, rate = 1 / scale))
  } else if (noise_type == "Gaussian") {
    return(rnorm(n, mean = 0, sd = scale))
  } else if (noise_type == "Cauchy") {
    return(rcauchy(n, location = 0, scale = scale))
  } else {
    stop("Invalid noise type. Choose 'Laplace', 'Gaussian', or 'Cauchy'.")
  }
}

generate_data_model1 <- function(T, beta0, noise) {
  e <- noise[1:T]
  y <- beta0 + e
  return(y)
}

generate_data_model2 <- function(T, beta0, beta1, noise) {
  i <- 1:T
  e <- noise[1:T]
  y <- beta0 + beta1 * i + e
  return(data.frame(y = y, i = i))
}

fit_lad_model2 <- function(data) {
  fit <- rq(y ~ i, data = data, tau = 0.5, method = "fn")
  return(coef(fit))
}

H_inv <- function(p) {
  H <- matrix(1 / (outer(1:(p + 1), 1:(p + 1), `+`) - 1), nrow = p + 1)
  solve(H)
}

normal_prob <- function(sigma2, T, power) {
  threshold <- T^power
  2 * (1 - pnorm(threshold, mean = 0, sd = sqrt(sigma2)))
}

combined_results <- function(beta0, beta1, T_values, scale, N, noise_type) {
  set.seed(123)
  
  results_model1 <- data.frame()
  results_model2 <- data.frame()
  results_t3_over_2 <- data.frame()
  
  H_inv_matrix <- H_inv(1)
  
  for (T in T_values) {
    cat("Processing T =", T, "for", noise_type, "noise...\n")
    
    sigma2_model1 <- switch(noise_type,
                            "Laplace" = 1 / (4 * (1 / (2 * scale))^2),
                            "Gaussian" = 1 / (4 * (1 / (sqrt(2 * pi) * scale))^2),
                            "Cauchy" = 1 / (4 * (1 / (pi * scale))^2)
    )
    
    # Experiment 1: Ratios for Model 1 and Model 2
    abs_diff_model1 <- replicate(N, {
      noise <- generate_noise(T, noise_type, scale = scale)
      y <- generate_data_model1(T, beta0, noise)
      beta0_hat <- median(y)
      abs(beta0_hat - beta0)
    })
    
    prob_model1 <- mean(abs_diff_model1 >= T^(-1/4))
    ratio_model1 <- prob_model1 / normal_prob(sigma2_model1, T, -1/4)
    results_model1 <- rbind(results_model1, data.frame(T = T, Ratio = ratio_model1))
    
    abs_diff_beta0 <- replicate(N, {
      noise <- generate_noise(T, noise_type, scale = scale)
      data <- generate_data_model2(T, beta0, beta1, noise)
      beta_hat <- fit_lad_model2(data)
      abs(beta_hat[1] - beta0)
    })
    
    abs_diff_beta1 <- replicate(N, {
      noise <- generate_noise(T, noise_type, scale = scale)
      data <- generate_data_model2(T, beta0, beta1, noise)
      beta_hat <- fit_lad_model2(data)
      abs(beta_hat[2] - beta1)
    })
    
    prob_beta0 <- mean(abs_diff_beta0 >= T^(-1/4))
    prob_beta1 <- mean(abs_diff_beta1 >= T^(-1/4))
    
    sigma2_beta0 <- H_inv_matrix[1, 1] / (4 * scale^2)
    sigma2_beta1 <- H_inv_matrix[2, 2] / (4 * scale^2)
    
    ratio_beta0 <- prob_beta0 / normal_prob(sigma2_beta0, T, -1/4)
    ratio_beta1 <- prob_beta1 / normal_prob(sigma2_beta1, T, -5/4)
    
    results_model2 <- rbind(results_model2, data.frame(T = T, Ratio_Beta0 = ratio_beta0, Ratio_Beta1 = ratio_beta1))
    
    # Experiment 2: Rescaled probabilities
    t3_over_2_beta0 <- T^(3/2) * prob_beta0
    t3_over_2_beta1 <- T^(3/2) * prob_beta1
    
    results_t3_over_2 <- rbind(results_t3_over_2, 
                               data.frame(T = T, 
                                          T3_over_2_Beta0 = t3_over_2_beta0, 
                                          T3_over_2_Beta1 = t3_over_2_beta1))
  }
  
  # Save results
  write.csv(results_model1, paste0("results_model1_", noise_type, ".csv"), row.names = FALSE)
  write.csv(results_model2, paste0("results_model2_", noise_type, ".csv"), row.names = FALSE)
  write.csv(results_t3_over_2, paste0("results_t3_over_2_", noise_type, ".csv"), row.names = FALSE)
  
  list(model1 = results_model1, model2 = results_model2, t3_over_2 = results_t3_over_2)
}

# Example usage
beta0 <- 2
beta1 <- 0.5
T_values <- c(1000, 2000, 5000, 10000, 20000, 30000, 40000, 50000)
scale <- 1
N <- 1000

# Run for different noise types
results_laplace <- combined_results(beta0, beta1, T_values, scale, N, "Laplace")
results_gaussian <- combined_results(beta0, beta1, T_values, scale, N, "Gaussian")
results_cauchy <- combined_results(beta0, beta1, T_values, scale, N, "Cauchy")


plot_combined_results_all <- function(results_laplace, results_gaussian, results_cauchy) {
  # Helper function for individual noise type plotting
  plot_noise_results <- function(results, noise_name) {
    # Extract individual result components
    results_model1 <- results$model1
    results_model2 <- results$model2
    results_t3_over_2 <- results$t3_over_2
    
    # Merge results for easier plotting
    results_combined <- merge(results_model1, results_model2, by = "T", all = TRUE)
    
    # Plot for Model 1 and Model 2
    plot(results_combined$T, results_combined$Ratio, type = "b", log = "x", col = "blue",
         lty = 2, pch = 16, xlab = "Sample Size (T)", ylab = "Ratio",
         main = paste("Ratios for", noise_name), ylim = c(0, max(results_combined[, -1], na.rm = TRUE)))
    lines(results_combined$T, results_combined$Ratio_Beta0, type = "b", col = "blue", lty = 1, pch = 16)
    lines(results_combined$T, results_combined$Ratio_Beta1, type = "b", col = "red", lty = 1, pch = 17)
    
    legend("topright", legend = c(expression(beta[0]), expression(beta[1])), lty = 1,
           col = c("blue", "red"), pch = c(16, 17), bty = "n")
    legend("topright", legend = c("Model 1", "Model 2"),
           lty = c(2, 1), col = "black", bty = "n", inset = c(0.2, 0))
    grid()
    
    # Plot for T^(3/2) Results
    matplot(results_t3_over_2$T, results_t3_over_2[, -1], type = "b", log = "x", col = c("blue", "red"),
            xlab = "Sample Size (T)", ylab = "",
            main = expression(T^{3/2} * P(group("|", hat(beta)[j] - beta[j], "|") >= T^{-1/4})),
            lty = 1, pch = 16:17)
    title(ylab = expression(T^{3/2} * P(group("|", hat(beta)[j] - beta[j], "|") >= T^{-1/4})), line = 2.5)
    
    legend("topright", legend = c(expression(beta[0]), expression(beta[1])),
           col = c("blue", "red"), lty = 1, pch = 16:17, bty = "n")
    grid()
  }
  
  # Create the combined plot
  png("combined_experiment_results_all.png", width = 1000, height = 1200, res = 150)
  
  # Set up 3x2 layout
  par(mfrow = c(3, 2), mar = c(5, 5, 4, 2) + 0.1)
  
  # Top Row: Laplace Noise
  plot_noise_results(results_laplace, "Laplace Noise")
  
  # Middle Row: Gaussian Noise
  plot_noise_results(results_gaussian, "Gaussian Noise")
  
  # Bottom Row: Cauchy Noise
  plot_noise_results(results_cauchy, "Cauchy Noise")
  
  dev.off()
}

# Example Usage
plot_combined_results_all(results_laplace, results_gaussian, results_cauchy)








#==============================================================================#
#==============================================================================#
#==============================================================================#

plot_combined_results_ratios <- function(results_laplace, results_gaussian, results_cauchy) {
  # Helper function for individual noise type plotting
  plot_ratios <- function(results, noise_name) {
    # Extract Model 1 and Model 2 results
    results_model1 <- results$model1
    results_model2 <- results$model2
    
    # Merge results for easier plotting
    results_combined <- merge(results_model1, results_model2, by = "T", all = TRUE)
    
    # Plot ratios for Model 1 and Model 2
    plot(results_combined$T, results_combined$Ratio, type = "b", log = "x", col = "blue",
         lty = 2, pch = 16, xlab = "Sample Size (T)", ylab = "Ratio",
         main = paste("Ratios for", noise_name), ylim = c(0, max(results_combined[, -1], na.rm = TRUE)))
    lines(results_combined$T, results_combined$Ratio_Beta0, type = "b", col = "blue", lty = 1, pch = 16)
    lines(results_combined$T, results_combined$Ratio_Beta1, type = "b", col = "red", lty = 1, pch = 17)
    
    legend("topright", legend = c(expression(beta[0]), expression(beta[1])), lty = 1,
           col = c("blue", "red"), pch = c(16, 17), bty = "n")
    legend("topright", legend = c("Model 1", "Model 2"),
           lty = c(2, 1), col = "black", bty = "n", inset = c(0.3, 0))
    grid()
  }
  
  # Create the combined plot
  png("combined_experiment_results_ratios.png", width = 1200, height = 500, res = 150)
  
  # Set up 1x3 layout for side-by-side plots
  par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)
  
  # Plot for Laplace Noise
  plot_ratios(results_laplace, "Laplace Noise")
  
  # Plot for Gaussian Noise
  plot_ratios(results_gaussian, "Gaussian Noise")
  
  # Plot for Cauchy Noise
  plot_ratios(results_cauchy, "Cauchy Noise")
  
  dev.off()
}

# Example Usage
plot_combined_results_ratios(results_laplace, results_gaussian, results_cauchy)
