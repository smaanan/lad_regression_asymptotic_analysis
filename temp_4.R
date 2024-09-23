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


# Define Z_T function
Z_T <- function(delta, t1, t2, e, T) {
  Z <- sum(sapply(1:T, function(t) {
    if (t != t1 && t != t2) {
      # Adjusted to include both components (t2 - t) and (t - t1)
      return(sign(e[t] - (delta[1] + t * delta[2])) / (t2 - t1) * c(t2 - t, t - t1))
    }
    return(c(0, 0))  # Return zero vector if t is t1 or t2
  }))
  return(Z)
}


# Function to calculate density
calculate_density <- function(T, beta_1, beta_2, sigma0) {
  # Generate Laplace noise
  e <- rlaplace(T, scale = sigma0)
  
  # Construct response variable
  y_t <- beta_1 + (1:T) * beta_2 + e
  
  # Fit LAD model
  fit <- rq(y_t ~ I(1:T), tau = 0.5)
  beta_hat <- coef(fit)
  
  # Calculate delta
  delta <- sqrt(T) * (beta_hat - c(beta_1, beta_2))
  
  # Initialize density values
  density_vals <- numeric()  # Initialize as empty vector
  
  # Calculate the density
  for (t1 in 1:(T-1)) {
    for (t2 in (t1+1):T) {
      # Calculate X(t1, t2)
      X_val <- abs(1 + t1 * beta_2)
      
      # Calculate joint densities
      f_t1 <- flaplace((1/sqrt(T)) * X_val, sigma0)
      f_t2 <- flaplace((1/sqrt(T)) * X_val, sigma0)
      
      # Calculate Z_T
      Z_val <- Z_T(delta, t1, t2, e, T)
      
      # Update density_vals
      # For testing, use TRUE instead of the condition
      if (TRUE) {
        density_vals <- c(density_vals, (X_val * f_t1 * f_t2) / T)
      }
    }
  }
  
  # Normalize the density values
  if (length(density_vals) > 0) {
    density_vals <- density_vals / sum(density_vals, na.rm = TRUE)  # Normalize
  }
  
  return(density_vals)
}

# Set parameters
beta_1 <- 1
beta_2 <- 2
sigma0 <- 1  # Scale parameter
T <- 10

# Run density calculation
density_result <- calculate_density(T, beta_1, beta_2, sigma0)

# Check for NaN values in density_result
if (any(is.nan(density_result))) {
  stop("Density result contains NaN values.")
}

# Print the density result
print(density_result)

# Plot the density result
if (length(density_result) > 0) {
  plot(density(density_result), main = expression(paste("Density of ", T^{1/2}, "(", beta^"*"-beta,")")), 
       xlab = "Value", ylab = "Density")
} else {
  print("Density result is empty.")
}
