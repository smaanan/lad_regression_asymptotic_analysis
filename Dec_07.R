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

beta0 <- 2
beta1 <- 0.5
T_values <- c(1000, 2000, 5000, 10000, 20000, 30000, 40000, 50000) # Sample sizes
scale <- 1
N <- 1000
set.seed(123)

results_model1 <- data.frame()
results_model2 <- data.frame()

H_inv_matrix <- H_inv(1)

for (T in T_values) {
  cat("Processing T =", T, "...\n")
  sigma2_model1 <- 1 / (4 * scale^2)
  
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
}

write.csv(results_model1, "results_model1.csv", row.names = FALSE)
write.csv(results_model2, "results_model2.csv", row.names = FALSE)

png("ratios_model1.png", width = 800, height = 600, res = 120)
plot(results_model1$T, results_model1$Ratio, type = "b", log = "x", col = "blue",
     xlab = "Sample Size (T)", ylab = "Ratio", main = "Ratios for Model 1")
grid()
dev.off()

png("ratios_model2.png", width = 800, height = 600, res = 120)
matplot(results_model2$T, results_model2[, -1], type = "b", log = "x", col = c("red", "blue"),
        xlab = "Sample Size (T)", ylab = "Ratio",
        main = "Ratios for Model 2", lty = 1, pch = 16:17)
legend("topright", legend = c(expression(beta[0]), expression(beta[1])),
       col = c("red", "blue"), lty = 1, pch = 16:17)
grid()
dev.off()

cat("Simulation complete. Results saved and plots generated.\n")














# Compute T^{3/2} * P(|hat(beta_j) - beta_j| >= T^{-1/4})
results_t3_over_2 <- data.frame()

for (T in T_values) {
  cat("Processing T =", T, "...\n")
  
  # Simulate abs(|hat(beta_0) - beta_0|)
  abs_diff_beta0 <- replicate(N, {
    laplace_noise <- generate_laplace_noise(T, scale = scale)
    data <- generate_data_model2(T, beta0, beta1, laplace_noise)
    beta_hat <- fit_lad_model2(data)
    abs(beta_hat[1] - beta0)
  })
  
  # Simulate abs(|hat(beta_1) - beta_1|)
  abs_diff_beta1 <- replicate(N, {
    laplace_noise <- generate_laplace_noise(T, scale = scale)
    data <- generate_data_model2(T, beta0, beta1, laplace_noise)
    beta_hat <- fit_lad_model2(data)
    abs(beta_hat[2] - beta1)
  })
  
  # Probabilities for thresholds T^{-1/4}
  prob_beta0 <- mean(abs_diff_beta0 >= T^(-1/4))
  prob_beta1 <- mean(abs_diff_beta1 >= T^(-1/4))
  
  # Calculate T^{3/2} * probabilities
  t3_over_2_beta0 <- T^(3/2) * prob_beta0
  t3_over_2_beta1 <- T^(3/2) * prob_beta1
  
  # Store results
  results_t3_over_2 <- rbind(results_t3_over_2, 
                             data.frame(T = T, 
                                        T3_over_2_Beta0 = t3_over_2_beta0, 
                                        T3_over_2_Beta1 = t3_over_2_beta1))
}

# Save results
write.csv(results_t3_over_2, "results_t3_over_2.csv", row.names = FALSE)

# Plot results
png("t3_over_2_results.png", width = 800, height = 600, res = 120)
matplot(results_t3_over_2$T, results_t3_over_2[, -1], type = "b", log = "x", col = c("red", "blue"),
        xlab = "Sample Size (T)", ylab = "",
        main = expression(T^{3/2} * P(group("|", hat(beta)[j] - beta[j], "|") >= T^{-1/4})),
        lty = 1, pch = 16:17)

title(ylab = expression(T^{3/2} * P(group("|", hat(beta)[j] - beta[j], "|") >= T^{-1/4})), line = 2.5)

legend("topright", legend = c(expression(beta[0]), expression(beta[1])),
       col = c("red", "blue"), lty = 1, pch = 16:17)
grid()
dev.off()

cat("New simulation complete. Results saved and plots generated.\n")


