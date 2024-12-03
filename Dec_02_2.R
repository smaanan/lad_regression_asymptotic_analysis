library(quantreg)

# Set seed for reproducibility
set.seed(123)

# Parameters
beta_true <- 1  # True value of beta (p=1)
max_T <- 5000  # Maximum sample size
sigma <- 1  # Standard deviation of the noise (adjust if needed)

# Generate a fixed noise trajectory
noise <- rnorm(max_T, mean = 0, sd = sigma)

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

# Initialize vector to store absolute errors
absolute_errors <- numeric(max_T)

# Compute |hat{beta}_j(T) - beta_j| for each T from 1 to max_T
for (T in 1:max_T) {
  beta_hat <- estimate_beta(T, beta_true, noise)
  absolute_errors[T] <- abs(beta_hat - beta_true)
}

# Save the plot to a file
png("almost_sure_convergence.png", width = 900, height = 600, res = 120)

# Plot the results
plot(1:max_T, absolute_errors, type = "l", col = "blue", 
     xlab = "Sample Size (T)", 
     ylab = "",
     main = expression(paste("Examination of Almost Sure Convergence: |", hat(beta)[j](T)-beta[j], "| (p = 1)")))
title(ylab = expression(paste("|", hat(beta)[j](T)-beta[j], "|")), line = 2.5)
grid()

# Close the plotting device
dev.off()
