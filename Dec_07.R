library(quantreg)

generate_laplace_noise <- function(n, scale = 1) {
  rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale)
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

combined_results <- function(beta0, beta1, T_values, scale, N) {
  set.seed(123)
  
  results_model1 <- data.frame()
  results_model2 <- data.frame()
  results_t3_over_2 <- data.frame()
  
  H_inv_matrix <- H_inv(1)
  
  for (T in T_values) {
    cat("Processing T =", T, "...\n")
    
    sigma2_model1 <- 1 / (4 * scale^2)
    
    # Experiment 1: Ratios for Model 1 and Model 2
    abs_diff_model1 <- replicate(N, {
      laplace_noise <- generate_laplace_noise(T, scale = scale)
      y <- generate_data_model1(T, beta0, laplace_noise)
      beta0_hat <- median(y)
      abs(beta0_hat - beta0)
    })
    
    prob_model1 <- mean(abs_diff_model1 >= T^(-1/4))
    ratio_model1 <- prob_model1 / normal_prob(sigma2_model1, T, -1/4)
    results_model1 <- rbind(results_model1, data.frame(T = T, Ratio = ratio_model1))
    
    abs_diff_beta0 <- replicate(N, {
      laplace_noise <- generate_laplace_noise(T, scale = scale)
      data <- generate_data_model2(T, beta0, beta1, laplace_noise)
      beta_hat <- fit_lad_model2(data)
      abs(beta_hat[1] - beta0)
    })
    
    abs_diff_beta1 <- replicate(N, {
      laplace_noise <- generate_laplace_noise(T, scale = scale)
      data <- generate_data_model2(T, beta0, beta1, laplace_noise)
      beta_hat <- fit_lad_model2(data)
      abs(beta_hat[2] - beta1)
    })
    
    prob_beta0 <- mean(abs_diff_beta0 >= T^(-1/4))
    prob_beta1 <- mean(abs_diff_beta1 >= T^(-5/4))
    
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
  write.csv(results_model1, "results_model1.csv", row.names = FALSE)
  write.csv(results_model2, "results_model2.csv", row.names = FALSE)
  write.csv(results_t3_over_2, "results_t3_over_2.csv", row.names = FALSE)
  
  list(model1 = results_model1, model2 = results_model2, t3_over_2 = results_t3_over_2)
}

# Example usage
beta0 <- 2
beta1 <- 0.5
T_values <- c(1000, 2000, 5000, 10000, 20000, 30000, 40000, 50000)
scale <- 1
N <- 1000

results <- combined_results(beta0, beta1, T_values, scale, N)




plot_combined_results <- function(results) {
  # Extract individual result components
  results_model1 <- results$model1
  results_model2 <- results$model2
  results_t3_over_2 <- results$t3_over_2
  
  # Merge results for easier plotting
  results_combined <- merge(results_model1, results_model2, by = "T", all = TRUE)
  
  # Create combined plots
  png("combined_experiment_results.png", width = 1200, height = 600, res = 120)
  
  # Set up 1x2 layout
  par(mfrow = c(1, 2))
  
  # Plot for the first experiment
  plot(results_combined$T, results_combined$Ratio, type = "b", log = "x", col = "blue",
       lty = 2, pch = 16, xlab = "Sample Size (T)", ylab = "Ratio",
       main = "Ratios for Models 1 and 2", ylim = c(0, max(results_combined[, -1], na.rm = TRUE)))
  lines(results_combined$T, results_combined$Ratio_Beta0, type = "b", col = "blue", lty = 1, pch = 16)
  lines(results_combined$T, results_combined$Ratio_Beta1, type = "b", col = "red", lty = 1, pch = 17)
  
  legend("topright", legend = c(expression(beta[0]), expression(beta[1])), lty = 1,
         col = c("blue", "red"), pch = c(16, 17), bty = "n")
  legend("topright", legend = c("Model 1", "Model 2"),
         lty = c(2, 1), col = "black", bty = "n", inset = c(0.2, 0))
  grid()
  
  # Plot for the second experiment
  matplot(results_t3_over_2$T, results_t3_over_2[, -1], type = "b", log = "x", col = c("blue", "red"),
          xlab = "Sample Size (T)", ylab = "",
          main = expression(T^{3/2} * P(group("|", hat(beta)[j] - beta[j], "|") >= T^{-1/4})),
          lty = 1, pch = 16:17)
  title(ylab = expression(T^{3/2} * P(group("|", hat(beta)[j] - beta[j], "|") >= T^{-1/4})), line = 2.5)
  
  legend("topright", legend = c(expression(beta[0]), expression(beta[1])),
         col = c("blue", "red"), lty = 1, pch = 16:17, bty = "n")
  grid()
  
  dev.off()
}

# Example usage
plot_combined_results(results)
