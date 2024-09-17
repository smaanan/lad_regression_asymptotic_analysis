# Set seed for reproducibility
set.seed(123)

# Define parameters
T <- 100
a0 <- 1
b0 <- 2
psi0 <- 0.5
sigma0 <- 1

# Function to generate Laplace-distributed noise
rlaplace <- function(n, scale) {
  return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
}

# Simulate data with Gaussian noise
simulate_data_gaussian <- function(T, a0, b0, psi0, sigma0) {
  e <- rnorm(T, mean = 0, sd = sigma0)
  y <- numeric(T)
  y[1] <- e[1]
  for (t in 2:T) {
    y[t] <- a0 + b0 * t + psi0 * y[t-1] + e[t]
  }
  return(y)
}

# Simulate data with Laplace noise
simulate_data_laplace <- function(T, a0, b0, psi0, sigma0) {
  e <- rlaplace(T, scale = sigma0)  # Generate Laplace noise
  epsilon <- rlaplace(T - 1, scale = sigma0)
  y <- numeric(T)
  e <- numeric(T)
  e[1] <- rlaplace(1, scale = sigma0)
  y[1] <- a0 + b0 * 1 + e[1]
  for (t in 2:T) {
    e[t] <- psi0 * e[t-1] + epsilon[t-1]
    y[t] <- a0 + b0 * t + e[t]
  }
  return(y)
}

# Gaussian objective function (L2 norm)
objective_gaussian <- function(params, y) {
  a <- params[1]
  b <- params[2]
  psi <- params[3]
  
  residuals <- y[2:T] - a - b * (2:T) - psi * (y[1:(T-1)] - a - b * (1:(T-1)))
  sum(residuals^2) / T  # L2 norm
}

# Laplace objective function (L1 norm)
objective_laplace <- function(params, y) {
  a <- params[1]
  b <- params[2]
  psi <- params[3]
  
  residuals <- y[2:T] - a - b * (2:T) - psi * (y[1:(T-1)] - a - b * (1:(T-1)))
  sum(abs(residuals)) / T  # L1 norm
}

# Solve for a, b given psi (same for both models)
solve_ab_psi <- function(psi, y) {
  T <- length(y)
  X <- matrix(0, nrow = T-1, ncol = 2)
  X[,1] <- 1
  X[,2] <- 2:T
  Y <- y[2:T] - psi * y[1:(T-1)]
  beta <- solve(t(X) %*% X) %*% t(X) %*% Y
  return(list(a = beta[1], b = beta[2]))
}

# Function to compute f(psi) for Gaussian (L2 norm)
f_psi_gaussian <- function(psi, y) {
  ab <- solve_ab_psi(psi, y)
  params <- c(ab$a, ab$b, psi)
  return(objective_gaussian(params, y))
}

# Function to compute f(psi) for Laplace (L1 norm)
f_psi_laplace <- function(psi, y) {
  ab <- solve_ab_psi(psi, y)
  params <- c(ab$a, ab$b, psi)
  return(objective_laplace(params, y))
}

# Generate psi values and compute f(psi) for Gaussian
psi_values <- seq(-1, 1, by = 0.01)
y_gaussian <- simulate_data_gaussian(T, a0, b0, psi0, sigma0)
f_values_gaussian <- sapply(psi_values, function(psi) f_psi_gaussian(psi, y_gaussian))

# Generate psi values and compute f(psi) for Laplace
y_laplace <- simulate_data_laplace(T, a0, b0, psi0, sigma0)
f_values_laplace <- sapply(psi_values, function(psi) f_psi_laplace(psi, y_laplace))

# Plot both Gaussian (L2) and Laplace (L1) objective functions
df <- data.frame(psi = psi_values, f_gaussian = f_values_gaussian, f_laplace = f_values_laplace)

library(ggplot2)
p <- ggplot(df) +
  geom_line(aes(x = psi, y = f_gaussian, color = 'Gaussian (L2 norm)')) +
  geom_line(aes(x = psi, y = f_laplace, color = 'Laplace (L1 norm)')) +
  labs(x = "psi", y = "Objective function f(psi)", title = "Comparison of Gaussian (L2) and Laplace (L1) Models") +
  theme_minimal() +
  theme(legend.position = "bottom")

# Print the plot
print(p)

# Find the minimum psi and corresponding f for Gaussian and Laplace
min_index_gaussian <- which.min(f_values_gaussian)
min_psi_gaussian <- psi_values[min_index_gaussian]
min_f_gaussian <- f_values_gaussian[min_index_gaussian]

min_index_laplace <- which.min(f_values_laplace)
min_psi_laplace <- psi_values[min_index_laplace]
min_f_laplace <- f_values_laplace[min_index_laplace]

cat("Gaussian (L2 norm) - Minimum f(psi):", min_f_gaussian, "at psi =", min_psi_gaussian, "\n")
cat("Laplace (L1 norm) - Minimum f(psi):", min_f_laplace, "at psi =", min_psi_laplace, "\n")



################################################################################
############## ADD CODE FOR LAPLACE ############################################
################################################################################
############# REPLACE LATER ####################################################

# Install and load required package
# install.packages("rmutil")
library(rmutil)

# Simulate data with Laplace noise
simulate_data_laplace <- function(T, a0, b0, psi0, sigma0) {
  e <- rlaplace(T, m = 0, s = sigma0)  # Generate Laplace noise
  y <- numeric(T)
  y[1] <- e[1]
  for (t in 2:T) {
    y[t] <- a0 + b0 * t + psi0 * y[t-1] + e[t]
  }
  return(y)
}

# Define L2 (least squares) and L1 (absolute residuals) objective functions
objective_function_l2 <- function(a, b, psi, y) {
  residuals <- y[2:length(y)] - a - b * (2:length(y)) - psi * y[1:(length(y)-1)]
  return(sum(residuals^2))
}

objective_function_l1 <- function(a, b, psi, y) {
  residuals <- y[2:length(y)] - a - b * (2:length(y)) - psi * y[1:(length(y)-1)]
  return(sum(abs(residuals)))
}

# Solve for a and b given psi
solve_ab_given_psi <- function(psi, y) {
  T <- length(y)
  X <- cbind(1, 2:T)
  Y <- y[2:T] - psi * y[1:(T-1)]
  beta <- solve(t(X) %*% X) %*% t(X) %*% Y
  return(list(a = beta[1], b = beta[2]))
}

# Compute objective function for given psi (Gaussian and Laplace)
compute_f_psi <- function(psi, y, objective_func) {
  ab <- solve_ab_given_psi(psi, y)
  return(objective_func(ab$a, ab$b, psi, y))
}

# Generate psi values and compute objective functions
psi_values <- seq(-1, 1, by = 0.01)

# Simulate data
y_gaussian <- simulate_data_gaussian(T, a0, b0, psi0, sigma0)
y_laplace <- simulate_data_laplace(T, a0, b0, psi0, sigma0)

# Compute objective function values
f_values_gaussian <- sapply(psi_values, function(psi) compute_f_psi(psi, y_gaussian, objective_function_l2))
f_values_laplace <- sapply(psi_values, function(psi) compute_f_psi(psi, y_laplace, objective_function_l1))

# Create a data frame for plotting
df <- data.frame(psi = psi_values, 
                 f_gaussian = f_values_gaussian, 
                 f_laplace = f_values_laplace)
# Use this instead of simulate_data_gaussian
y_laplace <- simulate_data_laplace(T, a0, b0, psi0, sigma0)


# Objective function using l1-norm (sum of absolute residuals)
f_objective_l1 <- function(a, b, psi, y) {
  T <- length(y)
  sum_abs_res <- 0
  for (t in 2:T) {
    res <- y[t] - a - b * t - psi * y[t-1]
    sum_abs_res <- sum_abs_res + abs(res)
  }
  return(sum_abs_res)
}

# Function to compute f(psi) using l1-norm
f_psi_l1 <- function(psi, y) {
  ab <- solve_ab_psi(psi, y)
  return(f_objective_l1(ab$a, ab$b, psi, y))
}

# Generate psi values and compute f(psi) using Laplace noise and l1-norm
f_values_l1 <- sapply(psi_values, function(psi) f_psi_l1(psi, y_laplace))

# Plot f(psi)
df_l1 <- data.frame(psi = psi_values, f = f_values_l1)
p_l1 <- ggplot(df_l1, aes(x = psi, y = f)) +
  geom_line() +
  labs(x = "psi", y = "f(psi)", title = "Objective Function (l1-norm) vs psi") +
  theme_minimal()

# Print the plot
print(p_l1)

# Find the minimum value of f(psi) and corresponding psi
min_index_l1 <- which.min(f_values_l1)
min_psi_l1 <- psi_values[min_index_l1]
min_f_l1 <- f_values_l1[min_index_l1]

cat("Minimum f(psi) with Laplace noise and l1-norm:", min_f_l1, "at psi =", min_psi_l1, "\n")
