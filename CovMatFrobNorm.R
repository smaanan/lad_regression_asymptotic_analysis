# Load necessary libraries
library(quantreg)
library(ggplot2)

# Function to simulate LAD regression and compute Delta
simulate_lad_delta <- function(T, beta_true, N, sigma0) {
  deltas <- matrix(NA, N, 2)  # To store delta values
  
  for (i in 1:N) {
    # Simulate noise and observations
    e <- rlaplace(T, scale = sigma0)
    y <- beta_true[1] + (1:T) * beta_true[2] + e
    
    # Fit LAD regression
    fit <- rq(y ~ I(1:T))
    beta_hat <- coef(fit)
    
    # Corrected: Compute Delta = T^{-1/2} (beta_hat - beta_true)
    delta <- (beta_hat - beta_true) / sqrt(T)
    deltas[i, ] <- delta
  }
  
  return(deltas)
}

# Parameters
beta_true <- c(1, 2)  # True beta values
N <- 1000  # Number of simulations for each T
sigma0 <- 1  # Noise scale

# Simulate for different values of T
sample_sizes <- c(10, 50, 100, 500, 1000)
delta_results <- list()

for (T in sample_sizes) {
  deltas <- simulate_lad_delta(T, beta_true, N, sigma0)
  delta_results[[as.character(T)]] <- deltas
}


# Compute covariance matrices for each T
cov_matrices <- list()

for (T in sample_sizes) {
  deltas <- delta_results[[as.character(T)]]
  cov_matrices[[as.character(T)]] <- cov(deltas)
}

# Print covariance matrices for different sample sizes
cov_matrices


# Function to compute the matrix Q
compute_Q <- function(T) {
  Q11 <- 1
  Q12 <- (T + 1) / 2
  Q22 <- (T * (T + 1) * (2 * T + 1)) / (6 * T)
  Q <- matrix(c(Q11, Q12, Q12, Q22), 2, 2)
  return(Q)
}

# Compute theoretical covariance matrix for each T
theoretical_cov_matrices <- list()

for (T in sample_sizes) {
  Q <- compute_Q(T)  # Compute Q for the given T
  theoretical_cov_matrices[[as.character(T)]] <- solve(Q)  # Theoretical covariance matrix is Q^-1
}

# Print theoretical covariance matrices for different sample sizes
theoretical_cov_matrices



# Element-wise differences between empirical and theoretical covariance matrices
cov_differences <- list()

for (T in sample_sizes) {
  emp_cov <- cov_matrices[[as.character(T)]]
  theo_cov <- theoretical_cov_matrices[[as.character(T)]]
  
  # Compute the difference
  cov_diff <- emp_cov - theo_cov
  cov_differences[[as.character(T)]] <- cov_diff
}

# Print differences for each T
cov_differences



# Extract the differences and plot them
diff_11 <- sapply(sample_sizes, function(T) abs(cov_differences[[as.character(T)]][1, 1]))
diff_12 <- sapply(sample_sizes, function(T) abs(cov_differences[[as.character(T)]][1, 2]))
diff_22 <- sapply(sample_sizes, function(T) abs(cov_differences[[as.character(T)]][2, 2]))

# Plot the absolute differences
plot(sample_sizes, diff_11, type = "b", col = "red", pch = 19, ylim = c(0, max(diff_11, diff_12, diff_22)),
     xlab = "Sample Size (T)", ylab = "Absolute Difference", main = "Convergence of Covariance Elements")
lines(sample_sizes, diff_12, type = "b", col = "blue", pch = 19)
lines(sample_sizes, diff_22, type = "b", col = "green", pch = 19)
legend("topright", legend = c("Cov(Delta_1, Delta_1)", "Cov(Delta_1, Delta_2)", "Cov(Delta_2, Delta_2)"),
       col = c("red", "blue", "green"), pch = 19)




# Function to compute the Frobenius norm
frobenius_norm <- function(mat) {
  return(sqrt(sum(mat^2)))
}

# Compute the Frobenius norm of the differences
frobenius_differences <- sapply(sample_sizes, function(T) {
  emp_cov <- cov_matrices[[as.character(T)]]
  theo_cov <- theoretical_cov_matrices[[as.character(T)]]
  
  # Frobenius norm of the difference
  frobenius_norm(emp_cov - theo_cov)
})

# Print the Frobenius norms
frobenius_differences

# Plot the Frobenius norm differences
plot(sample_sizes, frobenius_differences, type = "b", col = "purple", pch = 19, 
     xlab = expression(paste("Sample Size ",T)), ylab = "Frobenius Norm of Difference", 
     main = expression(paste("Frobenius Norm of (", Sigma^"e"-Sigma^"t",")")))

# Compute relative errors
relative_errors <- list()

for (T in sample_sizes) {
  emp_cov <- cov_matrices[[as.character(T)]]
  theo_cov <- theoretical_cov_matrices[[as.character(T)]]
  
  # Avoid division by zero
  relative_error <- abs(emp_cov - theo_cov) / abs(theo_cov + 1e-8)
  relative_errors[[as.character(T)]] <- relative_error
}

# Print relative errors for each T
relative_errors



library(ggplot2)
library(dplyr)

# Create a combined data frame with a column for sample sizes
combined_df <- do.call(rbind, lapply(sample_sizes, function(T) {
  deltas <- delta_results[[as.character(T)]]
  data.frame(Delta_1 = deltas[, 1], Delta_2 = deltas[, 2], T = as.factor(T))
}))

# Plot the marginal density of Delta_1 for all sample sizes
p1 <- ggplot(combined_df, aes(x = Delta_1)) +
  geom_histogram(aes(y = ..density..), bins = 30, fill = "skyblue", color = "black", alpha = 0.7) +
  geom_density(color = "red", lwd = 1.2) +
  facet_wrap(~T, ncol = 3, scales = "free") +  # Arrange plots side by side for each T
  labs(title = expression(paste("Marginal Density of ", Delta[1], " for Different Sample Sizes")), x = expression(Delta[1]), y = "Density") +
  theme_bw()

# Plot the marginal density of Delta_2 for all sample sizes
p2 <- ggplot(combined_df, aes(x = Delta_2)) +
  geom_histogram(aes(y = ..density..), bins = 30, fill = "skyblue", color = "black", alpha = 0.7) +
  geom_density(color = "red", lwd = 1.2) +
  facet_wrap(~T, ncol = 3, scales = "free") +  # Arrange plots side by side for each T
  labs(title = expression(paste("Marginal Density of ", Delta[2], " for Different Sample Sizes")), x = expression(Delta[2]), y = "Density") +
  theme_bw()

# Print the plots
print(p1)
print(p2)

