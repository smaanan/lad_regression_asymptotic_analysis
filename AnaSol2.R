# Load required libraries
library(ggplot2)

# Set seed for reproducibility
set.seed(123)

# Define parameters
T <- 100
a0 <- 1
b0 <- 2
psi0 <- 0.5
sigma0 <- 1

# Simulate data
simulate_data_gaussian <- function(T, a0, b0, psi0, sigma0) {
  e <- rnorm(T, 0, sigma0)
  y <- numeric(T)
  y[1] <- e[1]
  for (t in 2:T) {
    y[t] <- a0 + b0 * t + psi0 * y[t-1] + e[t]
  }
  return(y)
}

y <- simulate_data_gaussian(T, a0, b0, psi0, sigma0)

# Define objective function
f_objective <- function(a, b, psi, y) {
  T <- length(y)
  sum_sq_res <- 0
  for (t in 2:T) {
    res <- y[t] - a - b * t - psi * y[t-1]
    sum_sq_res <- sum_sq_res + res^2
  }
  return(sum_sq_res)
}

# Solve for a and b given psi
solve_ab_psi <- function(psi, y) {
  T <- length(y)
  X <- matrix(0, nrow = T-1, ncol = 2)
  X[,1] <- 1
  X[,2] <- 2:T
  Y <- y[2:T] - psi * y[1:(T-1)]
  beta <- solve(t(X) %*% X) %*% t(X) %*% Y
  return(list(a = beta[1], b = beta[2]))
}

# Function to compute f(psi)
f_psi <- function(psi, y) {
  ab <- solve_ab_psi(psi, y)
  return(f_objective(ab$a, ab$b, psi, y))
}

# Generate psi values and compute f(psi)
psi_values <- seq(0, 0.99, by = 0.01)
f_values <- sapply(psi_values, function(psi) f_psi(psi, y))

# Plot f(psi)
df <- data.frame(psi = psi_values, f = f_values)
p <- ggplot(df, aes(x = psi, y = f)) +
  geom_line() +
  labs(x = "psi", y = "f(psi)", title = "Objective Function vs psi") +
  theme_minimal()

# Print the plot
print(p)

# Find the minimum value of f(psi) and corresponding psi
min_index <- which.min(f_values)
min_psi <- psi_values[min_index]
min_f <- f_values[min_index]

cat("Minimum f(psi):", min_f, "at psi =", min_psi, "\
")

# Print the first few values of f(psi) for inspection
head(data.frame(psi = psi_values, f = f_values), 10)
