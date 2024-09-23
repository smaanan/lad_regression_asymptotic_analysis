# Set parameters
beta_1 <- 1
beta_2 <- 2
T <- 10
sigma0 <- 1  # Set your scale parameter

# Function to generate Laplace-distributed noise
rlaplace <- function(n, scale) {
  return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
}

# Generate Laplace noise
e <- rlaplace(T, scale = sigma0)

# Construct response variable
y_t <- beta_1 + (1:T) * beta_2 + e

# Fit LAD model
library(quantreg)
fit <- rq(y_t ~ I(1:T), tau = 0.5)
beta_hat <- coef(fit)

# Calculate T^{1/2}(\beta^* - \beta)
T_half_diff <- sqrt(T) * (beta_hat - c(beta_1, beta_2))

# Density estimation
density_estimate <- density(T_half_diff)
# Plot density with mathematical expression in title
plot(density_estimate, main = expression(paste("Dsitribution of ", T^{1/2}, "(", beta^"*"-beta,")")), xlab = "Value", ylab = "Density")

# Summary statistics
mean_diff <- mean(T_half_diff)
var_diff <- var(T_half_diff)

cat("Mean of T^{1/2}(beta^* - beta):", mean_diff, "\n")
cat("Variance of T^{1/2}(beta^* - beta):", var_diff, "\n")
