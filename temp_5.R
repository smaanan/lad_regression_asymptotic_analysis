set.seed(123)
# Load necessary libraries
library(quantreg)

# Function to generate Laplace-distributed noise
rlaplace <- function(n, scale) {
  return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
}

flaplace <- function(x, scale) {
  return(1/(2 * scale) * exp(-abs(x) / scale))
}

# Define the Z_T function
Z_T <- function(delta, t1, t2, e, T) {
  Z_val <- c(0, 0) # Initialize Z_val as a 2D vector
  
  for (t in setdiff(1:T, c(t1, t2))) {
    sign_val <- sign(e[t] - T^(-1/2) * (delta[1] + t * delta[2]))
    factor <- 1 / abs(t2 - t1)
    
    Z_val <- Z_val + factor * c((t2 - t), (t - t1)) * sign_val
  }
  
  return(Z_val)
}

# Monte Carlo estimation of the probability
estimate_probability <- function(delta, t1, t2, N, T, sigma0) {
  count <- 0
  
  for (i in 1:N) {
    e_i <- rlaplace(T, scale = sigma0)  # Generate a new sample of noise (Laplace-distributed)
    
    Z_val <- Z_T(delta, t1, t2, e_i, T)  # Compute Z_T for this sample
    
    # Check if the norm condition is satisfied: max(|a|, |b|) < 1
    if (max(abs(Z_val[1]), abs(Z_val[2])) < 1) {
      count <- count + 1
    }
  }
  
  # Estimate the probability by counting the occurrences where the norm condition is satisfied
  return(count / N)
}

# Main density calculation loop
calculate_density <- function(beta_1, beta_2, beta_hat, T, sigma0, N) {
  delta <- sqrt(T) * (beta_hat - c(beta_1, beta_2))  # Calculate delta
  density_vals <- c()  # Initialize a vector to store density values
  
  for (t1 in 1:(T - 1)) {
    for (t2 in (t1 + 1):T) {
      X_val <- abs(1 + t1 * beta_2)  # Calculate X(t1, t2) = |1 + t1 * beta_2|
      
      # Calculate f(T^(-1/2) * x_t * delta) for t1 and t2
      f_t1 <- flaplace(T^(-1/2) * (1 + t1) * delta[1], scale = sigma0)
      f_t2 <- flaplace(T^(-1/2) * (1 + t2) * delta[2], scale = sigma0)
      
      # Estimate P(||Z_T(delta, (t1, t2))|| < 1) using Monte Carlo simulation
      P_val <- estimate_probability(delta, t1, t2, N, T, sigma0)
      
      # Only include this pair in the density calculation if P_val is non-zero
      if (P_val > 0) {
        density_val <- (X_val * f_t1 * f_t2 * P_val) / T
        density_vals <- c(density_vals, density_val)
      }
    }
  }
  
  # Return the sum of density values
  return(sum(density_vals))
}

# Parameters
T <- 100  # Sample size
beta_1 <- 1  # True beta_1
beta_2 <- 2  # True beta_2
sigma0 <- 1  # Noise scale (Laplace noise)
N <- 1000  # Number of Monte Carlo samples for estimating the probability

# Simulate observations (y_t)
e <- rlaplace(T, scale = sigma0)  # Generate Laplace-distributed noise
y_t <- beta_1 + (1:T) * beta_2 + e  # Observations

# Fit LAD (L1) regression to estimate beta^*
fit <- rq(y_t ~ I(1:T))
beta_hat <- coef(fit)  # Estimated beta_1^* and beta_2^*

# Calculate the finite sample density
density_result <- calculate_density(beta_1, beta_2, beta_hat, T, sigma0, N)

# Output the result
print(density_result)
