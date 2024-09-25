set.seed(123)

# Load necessary libraries
library(quantreg)
library(ggplot2)
library(reshape2)
library(parallel)  # Load parallel library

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

# Function to calculate density for specific beta values
calculate_density_for_pair <- function(beta_1, beta_2, beta_hat, T, sigma0, N) {
  density_val_sum <- 0
  
  delta <- sqrt(T) * (beta_hat - c(beta_1, beta_2))  # Use your beta_hat from the LAD regression
  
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
        density_val_sum <- density_val_sum + density_val
      }
    }
  }
  
  return(density_val_sum)
}

# Main density calculation grid function using parallel processing
calculate_density_grid <- function(beta_1_range, beta_2_range, beta_hat, T, sigma0, N) {
  density_grid <- matrix(0, nrow = length(beta_1_range), ncol = length(beta_2_range))  # Initialize density matrix
  
  # Create a list of pairs of beta values
  beta_pairs <- expand.grid(beta_1 = beta_1_range, beta_2 = beta_2_range)
  
  # Use mclapply to compute densities in parallel
  density_values <- mclapply(1:nrow(beta_pairs), function(i) {
    beta_1 <- beta_pairs$beta_1[i]
    beta_2 <- beta_pairs$beta_2[i]
    calculate_density_for_pair(beta_1, beta_2, beta_hat, T, sigma0, N)
  }, mc.cores = detectCores() - 1)  # Use available cores
  
  # Fill the density grid with the results
  density_grid <- matrix(unlist(density_values), nrow = length(beta_1_range), ncol = length(beta_2_range), byrow = TRUE)
  
  return(density_grid)
}

# Parameters
T <- 10  # Sample size
sigma0 <- 1  # Noise scale (Laplace noise)
N <- 250  # Number of Monte Carlo samples for estimating the probability

# Simulate observations (y_t)
e <- rlaplace(T, scale = sigma0)  # Generate Laplace-distributed noise
beta_1_true <- 1  # True beta_1
beta_2_true <- 2  # True beta_2
y_t <- beta_1_true + (1:T) * beta_2_true + e  # Observations

# Fit LAD (L1) regression to estimate beta^*
fit <- rq(y_t ~ I(1:T))
beta_hat <- coef(fit)  # Estimated beta_1^* and beta_2^*

# Define ranges for beta_1 and beta_2
beta_1_range <- seq(0, 2, length.out=100) # seq(0, 3, length.out = 100)  # Adjust the range as needed
beta_2_range <- seq(1, 3, length.out=100) #seq(0, 3, length.out = 100)  # Adjust the range as needed

# Calculate the density grid
density_grid <- calculate_density_grid(beta_1_range, beta_2_range, beta_hat, T, sigma0, N)

# Convert density grid to a data frame for ggplot
density_df <- as.data.frame(as.table(density_grid))
colnames(density_df) <- c("Beta1", "Beta2", "Density")
# 
# # Create the contour plot
# ggplot(density_df, aes(x = Beta1, y = Beta2, z = Density)) +
#   geom_contour_filled() +
#   labs(title = "Density Contour Plot", x = "Beta 1", y = "Beta 2") +
#   theme_minimal()

persp(x = beta_1_range, y = beta_2_range, z = density_grid,
      xlab = "Beta 1", ylab = "Beta 2", zlab = "Delta",
      main = expression(paste("Density of ", delta,"=", T^{1/2}, "(", beta^"*"-beta,")")), 
      col = "white", shade = .2, theta = 45, cex.axis=0.8, d=2, lwd=0.3, contour=list(z="bottom"),
      phi = 25, ticktype = "detailed", expand = 0.5, border = "forestgreen")



# Find the index of the maximum value in the density_grid
max_index <- which(density_grid == max(density_grid), arr.ind = TRUE)

# Extract the corresponding beta_1 and beta_2 values
beta_1_max <- beta_1_range[max_index[1]]
beta_2_max <- beta_2_range[max_index[2]]

# Print the results
cat("Beta_1 corresponding to max density:", beta_1_max, "\n")
cat("Beta_2 corresponding to max density:", beta_2_max, "\n")
