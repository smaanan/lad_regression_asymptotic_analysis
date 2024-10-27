library(quantreg)
library(stats)
library(ggplot2)
library(dplyr)

beta_true <- c(1, 2)

generate_data <- function(T, beta_true, scale = 1) {
  rlaplace <- function(n, scale = 1) {
    rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale)
  }
  t <- 1:T
  e <- rlaplace(T, scale = scale)
  X <- cbind(1, t)
  y <- X %*% beta_true + e
  return(y)
}

estimate_lad <- function(y, T) {
  t <- 1:T
  X <- cbind(1, t)
  fit <- rq(y ~ X[, -1], tau = 0.5, method = "fn")
  return(coef(fit)[2])
}

estimate_mle_differences <- function(y, T) {
  differences <- diff(y)
  nll <- function(beta2) {
    -sum(dexp(abs(differences - beta2), rate = 1, log = TRUE))
  }
  mle_beta2 <- optim(par = 1, fn = nll, method = "BFGS")$par
  return(mle_beta2)
}

estimate_mle_lagged <- function(y, T) {
  lagged_diffs <- y[-1] - y[-T]
  nll <- function(beta2) {
    -sum(dexp(abs(lagged_diffs - beta2), rate = 1, log = TRUE))
  }
  mle_beta2_lagged <- optim(par = 1, fn = nll, method = "BFGS")$par
  return(mle_beta2_lagged)
}

run_simulation <- function(sample_sizes, beta_true, N = 1000) {
  results <- data.frame()
  
  for (T in sample_sizes) {
    beta2_lad <- numeric(N)
    beta2_mle_diff <- numeric(N)
    beta2_mle_lagged <- numeric(N)
    
    for (i in 1:N) {
      y <- generate_data(T, beta_true)
      
      beta2_lad[i] <- estimate_lad(y, T)
      beta2_mle_diff[i] <- estimate_mle_differences(y, T)
      beta2_mle_lagged[i] <- estimate_mle_lagged(y, T)
    }
    
    results <- rbind(results, data.frame(
      T = T,
      Method = rep(c("LAD", "MLE Differences", "MLE Lagged"), each = N),
      Estimate = c(beta2_lad, beta2_mle_diff, beta2_mle_lagged)
    ))
  }
  return(results)
}

sample_sizes <- c(10, 50, 100, 500, 1000)
N <- 1000

simulation_data <- run_simulation(sample_sizes, beta_true, N)

summary_stats <- simulation_data %>%
  group_by(T, Method) %>%
  summarise(Mean_Abs_Error = abs(mean(Estimate) - beta_true[2]), Variance = var(Estimate))

png("three_estimators.png", width = 900, height = 600, res = 120)
par(mfrow = c(1, 2))

plot(summary_stats$T[summary_stats$Method == "LAD"], 
     summary_stats$Mean_Abs_Error[summary_stats$Method == "LAD"], 
     type = "b", pch = 16, lty = 1, ylim = range(summary_stats$Mean_Abs_Error),
     log = "x", xlab = "Sample Size (T)", ylab = "MAE", 
     main = expression("MAE of " ~ beta[2] ~ "Estimates"), col = "black")
lines(summary_stats$T[summary_stats$Method == "MLE Differences"], 
      summary_stats$Mean_Abs_Error[summary_stats$Method == "MLE Differences"], 
      type = "b", pch = 17, lty = 2, col = "black")
lines(summary_stats$T[summary_stats$Method == "MLE Lagged"], 
      summary_stats$Mean_Abs_Error[summary_stats$Method == "MLE Lagged"], 
      type = "b", pch = 8, lty = 3, col = "black")
grid()
legend("topright", legend = c("LAD", "MLE Differences", "MLE Lagged"), 
       pch = c(16, 17, 8), lty = c(1, 2, 3), col = "black")

plot(summary_stats$T[summary_stats$Method == "LAD"], 
     summary_stats$Variance[summary_stats$Method == "LAD"], 
     type = "b", pch = 16, lty = 1, ylim = range(summary_stats$Variance),
     log = "x", xlab = "Sample Size (T)", ylab = "Variance", 
     main = expression("Variance of " ~ beta[2] ~ "Estimates"), col = "black")
lines(summary_stats$T[summary_stats$Method == "MLE Differences"], 
      summary_stats$Variance[summary_stats$Method == "MLE Differences"], 
      type = "b", pch = 17, lty = 2, col = "black")
lines(summary_stats$T[summary_stats$Method == "MLE Lagged"], 
      summary_stats$Variance[summary_stats$Method == "MLE Lagged"], 
      type = "b", pch = 8, lty = 3, col = "black")
grid()
legend("topright", legend = c("LAD", "MLE Differences", "MLE Lagged"), 
       pch = c(16, 17, 8), lty = c(1, 2, 3), col = "black")
dev.off()
