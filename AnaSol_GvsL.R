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

