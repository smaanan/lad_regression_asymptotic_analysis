library(quantreg)

set.seed(123)

generate_data <- function(T, beta_true, sigma0) {
  rlaplace <- function(n, scale) {
    return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
  }
  e <- rlaplace(T, scale = sigma0)
  X <- cbind(1, 1:T)
  y <- X %*% beta_true + e
  return(list(X = X, y = y))
}

fit_models <- function(X, y) {
  lad_fit <- rq(y ~ X[, 2], method = "fn")
  beta_lad <- coef(lad_fit)
  return(beta_lad)
}

beta_true <- c(1, 2)
sample_sizes <- c(10, 50, 100, 500, 1000)
N <- 5000

results_beta1 <- matrix(NA, nrow = N, ncol = length(sample_sizes))
results_beta2 <- matrix(NA, nrow = N, ncol = length(sample_sizes))

for (i in seq_along(sample_sizes)) {
  T <- sample_sizes[i]
  
  for (n in 1:N) {
    data <- generate_data(T, beta_true, sigma0 = 1)
    X <- data$X
    y <- data$y
    
    estimates <- fit_models(X, y)
    
    delta_1 <- sqrt(T) * (estimates[1] - beta_true[1]) / sqrt(4)
    delta_2 <- T^(3/2) * (estimates[2] - beta_true[2]) / sqrt(12)
    
    results_beta1[n, i] <- delta_1
    results_beta2[n, i] <- delta_2
  }
}

mean_estimate_beta1 <- apply(results_beta1, 2, mean)
mean_estimate_beta2 <- apply(results_beta2, 2, mean)

lower_bound_1 <- rep(-1.96, length(sample_sizes))
upper_bound_1 <- rep(1.96, length(sample_sizes))
lower_bound_2 <- rep(-1.96, length(sample_sizes))
upper_bound_2 <- rep(1.96, length(sample_sizes))

png("plot_intervals.png", width = 1200, height = 600, res = 150)
par(mfrow = c(1, 2), mar = c(5, 4, 4, 2) + 0.1, mgp = c(2, 0.5, 0))

plot(sample_sizes, mean_estimate_beta1, type = "b", col = "red", pch = 19,
     xlab = "Sample Size (T)", ylab = expression(T^{1/2}*(hat(beta)[1] - beta[1]^{true})/sqrt(4)),
     main = expression(paste("Estimates and Intervals for ", beta[1])),
     ylim = range(c(lower_bound_1, upper_bound_1)), log = "x")

lines(sample_sizes, lower_bound_1, col = "blue", lty = 2)
lines(sample_sizes, upper_bound_1, col = "blue", lty = 2)

legend("topleft", legend = c(expression(T^{1/2} %*% (hat(beta)[1] - beta[1]^{true})/sqrt(4)), 
                             expression(paste("\u00b1 1.96"))),
       col = c("red", "blue"), lty = c(1, 2), pch = 19)

grid()

plot(sample_sizes, mean_estimate_beta2, type = "b", col = "red", pch = 19,
     xlab = "Sample Size (T)", ylab = expression(T^{3/2}*(hat(beta)[2] - beta[2]^{true})/sqrt(12)),
     main = expression(paste("Estimates and Intervals for ", beta[2])),
     ylim = range(c(lower_bound_2, upper_bound_2)), log = "x")

lines(sample_sizes, lower_bound_2, col = "blue", lty = 2)
lines(sample_sizes, upper_bound_2, col = "blue", lty = 2)

legend("topleft", legend = c(expression(T^{3/2} %*% (hat(beta)[2] - beta[2]^{true})/sqrt(12)), 
                             expression(paste("\u00b1 1.96"))),
       col = c("red", "blue"), lty = c(1, 2), pch = 19)

grid()

par(mfrow = c(1, 1))
dev.off()
