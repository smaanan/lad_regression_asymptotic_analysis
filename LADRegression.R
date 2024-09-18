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

# Simulate data with Laplace noise
simulate_data_laplace <- function(T, a0, b0, psi0, sigma0) {
  e <- rlaplace(T, scale = sigma0)  # Generate Laplace noise
  y <- numeric(T)
  y[1] <- e[1]  # Set initial value
  for (t in 2:T) {
    y[t] <- a0 + b0 * t + psi0 * y[t-1] + e[t]
  }
  return(y)
}

# Generate the data
set.seed(123)  # Set seed for reproducibility
y_data <- simulate_data_laplace(T, a0, b0, psi0, sigma0)

# Define the LAD objective function for given parameters
LAD_objective <- function(params, y, a0, b0, psi) {
  m <- params[1]
  b <- params[2]
  T <- length(y)
  sum(abs(y[2:T] - (a0 + b0 * (2:T) + psi * y[1:(T-1)] + m * (2:T - psi * (1:(T-1))) + b)))
}

# Function to find the best psi
find_best_psi <- function(psi_vals, y, a0, b0) {
  results <- sapply(psi_vals, function(psi) {
    result <- optim(par = initial_params, fn = LAD_objective, y = y, a0 = a0, b0 = b0, psi = psi, method = "BFGS")
    result$value
  })
  best_psi <- psi_vals[which.min(results)]
  return(list(best_psi = best_psi, results = results))
}

# Initial guess for m, b
initial_params <- c(m = 0, b = 0)

# Generate a grid of possible psi values
psi_vals <- seq(-0.9, 0.9, length.out = 1000)

# Find the best psi and obtain results for plotting
best_psi_info <- find_best_psi(psi_vals, y_data, a0, b0)
best_psi <- best_psi_info$best_psi
objective_values <- best_psi_info$results

# Plot the objective function vs psi
plot(psi_vals, objective_values, type = "l",
     main = "LAD Objective Function vs Psi",
     xlab = expression(psi),
     ylab = "LAD Objective Value",
     col = "blue", lwd = 2)
abline(v = best_psi, col = "red", lty = 2)  # Mark the best psi

# Print the best psi
print(paste("Best psi:", best_psi))

# Final optimization to get m and b for the best psi
final_result <- optim(par = initial_params, fn = LAD_objective, y = y_data, a0 = a0, b0 = b0, psi = best_psi, method = "BFGS")

# Extract the estimated parameters
estimated_m <- final_result$par[1]
estimated_b <- final_result$par[2]

# Print the estimated parameters
print(paste("Estimated m:", estimated_m))
print(paste("Estimated b:", estimated_b))

