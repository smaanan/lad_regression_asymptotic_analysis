library(quantreg)
# Set seed for reproducibility
set.seed(123)

# Parameters
beta_true <- 1  # True value of beta (p=1)
T_values <- c(50, 100, 200, 500, 1000, 2000, 5000)  # Sample sizes
noise_length <- max(T_values)  # Length of the noise trajectory
sigma <- 1  # Standard deviation of the noise (adjust if needed)

# Generate a fixed noise trajectory
noise <- rnorm(noise_length, mean = 0, sd = sigma)

# Function to estimate beta_j for given T
estimate_beta <- function(T, beta_true, noise) {
  # Generate response variable y_t = beta_true * t + noise_t
  t <- 1:T
  y <- beta_true * t + noise[1:T]
  
  # Perform LAD regression (minimizing L1 loss)
  model <- quantreg::rq(y ~ t, tau = 0.5)  # Median regression (tau = 0.5)
  
  # Extract estimated coefficient for t (slope)
  beta_hat <- coef(model)[2]
  return(beta_hat)
}

# Compute |hat{beta}_j(T) - beta_j| for each T
absolute_errors <- sapply(T_values, function(T) {
  beta_hat <- estimate_beta(T, beta_true, noise)
  abs(beta_hat - beta_true)
})

# Plot the results
plot(T_values, absolute_errors, type = "b", log = "x", pch = 19, col = "blue",
     xlab = "Sample Size (T)", 
     ylab = "",
     # ylab = expression(paste("|", hat(beta)[j](T)-beta[j], "|")),
     main = expression(paste("Convergence of |", hat(beta)[j]-beta[j], "| to 0 (p = 1)"))
     # main = "Convergence of |hat{beta}_j - beta_j| to 0 (p = 1)"
     )
title(ylab = expression(paste("|", hat(beta)[j](T)-beta[j], "|")), line = 2.5)
grid()
