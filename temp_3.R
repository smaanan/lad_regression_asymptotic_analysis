set.seed(123)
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

# Calculate T^{-1/2}(\beta^* - \beta)
T_half_diff <- sqrt(T) * (beta_hat - c(beta_1, beta_2))
delta <- T_half_diff

# Define the Z_T function for pairwise terms
Z_T <- function(delta, t1, t2, T) {
  z_sum <- 0
  for (t in setdiff(1:T, c(t1, t2))) {
    u_t <- y_t[t] - beta_1 - beta_2 * t
    residual <- sign(u_t - sqrt(T)^(-1) * (delta[1] + t * delta[2]))
    z_sum <- z_sum + residual * c(t2 - t, t - t1) / abs(t2 - t1)
  }
  return(z_sum)
}

# Calculate pairwise sums for the density approximation
density_vals <- numeric(choose(T, 2))  # Number of pairwise combinations
idx <- 1

for (t1 in 1:(T-1)) {
  for (t2 in (t1+1):T) {
    z_val <- Z_T(delta, t1, t2, T)
    norm_z <- max(abs(z_val))
    
    # Approximate the density contribution if the norm is less than 1
    if (norm_z < 1) {
      density_vals[idx] <- abs(z_val[1]) * abs(z_val[2])  # Modify this according to your exact formula
    }
    idx <- idx + 1
  }
}

# Normalize the density values
density_vals <- density_vals / sum(density_vals)

# Plot the approximated density
hist(density_vals, probability = TRUE,
     main = expression(paste("Density of ", T^{1/2}, "(", beta^"*"-beta,")")),
     xlab = "Value", ylab = "Density")
