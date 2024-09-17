# Load required libraries
library(ggplot2)

# Set seed for reproducibility
set.seed(123)

# Simulate data function
simulate_data_gaussian <- function(T, a0, b0, psi0, sigma0) {
  e <- rnorm(T, 0, sigma0)
  y <- numeric(T)
  y[1] <- e[1]
  for (t in 2:T) {
    y[t] <- a0 + b0 * t + psi0 * y[t-1] + e[t]
  }
  return(y)
}

# Objective function f(a,b,psi)
f_objective <- function(a, b, psi, y) {
  T <- length(y)
  sum_sq_res <- 0
  for (t in 2:T) {
    res <- y[t] - a - b * t - psi * y[t-1]
    sum_sq_res <- sum_sq_res + res^2
  }
  return(sum_sq_res)
}

# Analytical solution for a and b in terms of psi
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

# Set up parameters
T <- 100
a0 <- 1
b0 <- 2
sigma0 <- 1

# Define different psi0 values for the experiment
psi0_values <- c(-0.5, 0.2, 0.5)

# Initialize an empty list to store results and minimum points
results <- data.frame()
min_points <- data.frame()

# Loop through each psi0 value
for (psi0 in psi0_values) {
  # Simulate data for each psi0
  y <- simulate_data_gaussian(T, a0, b0, psi0, sigma0)
  
  # Generate psi values and compute f(psi)
  psi_values <- seq(-1, 1, by = 0.01)
  f_values <- sapply(psi_values, function(psi) f_psi(psi, y))
  
  # Take the log of f(psi) to avoid issues with log(0)
  log_f_values <- log(f_values + 1e-10)  # Adding a small constant to avoid log(0)
  
  # Store the results in a data frame
  temp_df <- data.frame(psi = psi_values, log_f = log_f_values, psi0 = as.factor(psi0))
  results <- rbind(results, temp_df)
  
  # Find the minimum value of f(psi) and corresponding psi
  min_index <- which.min(f_values)
  min_psi <- psi_values[min_index]
  min_f <- log_f_values[min_index]
  
  # Store the minimum points in a separate data frame
  min_points <- rbind(min_points, data.frame(psi = min_psi, log_f = min_f, psi0 = as.factor(psi0)))
}

# Plot all results for different psi0 values (log(f(psi))) with minimum points highlighted
ggplot(results, aes(x = psi, y = log_f, color = psi0)) +
  geom_line() +
  geom_point(data = min_points, aes(x = psi, y = log_f, color = psi0), size = 3) +  # Add dots at the minimum points
  labs(x = "Psi", y = "Log f(Psi)", title = "Objective function for different values of Psi") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5),
        legend.position = "bottom") +
  scale_color_discrete(name = expression(psi[0])) # Proper label for psi0
