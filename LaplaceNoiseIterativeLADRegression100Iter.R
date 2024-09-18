# Load necessary libraries
library(ggplot2)

# Function to generate Laplace noise data
simulate_data_laplace <- function(T, a0, b0, psi0, sigma0) {
  rlaplace <- function(n, scale) {
    return(rexp(n, rate = 1/scale) - rexp(n, rate = 1/scale))
  }
  
  e <- rlaplace(T, scale = sigma0)  # Generate Laplace noise
  y <- numeric(T)
  y[1] <- e[1]
  for (t in 2:T) {
    y[t] <- a0 + b0 * t + psi0 * y[t-1] + e[t]
  }
  return(y)
}

# Define objective functions for iterative estimation
objective_a <- function(a, y, b, psi) {
  residuals <- y[2:length(y)] - (a + b * (2:length(y)) + psi * (y[1:(length(y)-1)] - a - b * (1:(length(y)-1))))
  return(sum(abs(residuals)) / (length(y) - 1))
}

objective_b <- function(b, y, a, psi) {
  residuals <- y[2:length(y)] - (a + b * (2:length(y)) + psi * (y[1:(length(y)-1)] - a - b * (1:(length(y)-1))))
  return(sum(abs(residuals)) / (length(y) - 1))
}

objective_psi <- function(psi, y, a, b) {
  residuals <- y[2:length(y)] - (a + b * (2:length(y)) + psi * (y[1:(length(y)-1)] - a - b * (1:(length(y)-1))))
  return(sum(abs(residuals)) / (length(y) - 1))
}

# Define the iterative method for parameter estimation with neutral initialization
iterative_estimation <- function(y, max_iter = 100, tol = 1e-6) {
  T <- length(y)
  
  # Initialize parameters with neutral values
  a_init <- 0
  b_init <- 0
  psi_init <- 0
  
  # Initialize parameters
  a <- a_init
  b <- b_init
  psi <- psi_init
  
  for (i in 1:max_iter) {
    # Optimize a
    a_new <- optimize(function(a) objective_a(a, y, b, psi), interval = c(-10, 10))$minimum
    
    # Optimize b
    b_new <- optimize(function(b) objective_b(b, y, a_new, psi), interval = c(-10, 10))$minimum
    
    # Optimize psi
    psi_new <- optimize(function(psi) objective_psi(psi, y, a_new, b_new), interval = c(-1, 1))$minimum
    
    # Check for convergence
    if (abs(a_new - a) < tol && abs(b_new - b) < tol && abs(psi_new - psi) < tol) {
      break
    }
    
    # Update parameters
    a <- a_new
    b <- b_new
    psi <- psi_new
  }
  
  return(psi)
}

# Define the LAD objective function for given parameters
LAD_objective <- function(params, y, a0, b0, psi) {
  m <- params[1]
  b <- params[2]
  T <- length(y)
  sum(abs(y[2:T] - (a0 + b0 * (2:T) + psi * y[1:(T-1)] + m * (2:T - psi * (1:(T-1))) + b)))
}

# Define the LAD estimation function to return psi
LAD_estimation <- function(y, a0, b0) {
  # Initialize parameters with neutral values
  psi_init <- 0
  
  # Optimize m and b while keeping psi fixed
  fit <- optim(c(0, 0), function(params) LAD_objective(params, y, a0, b0, psi_init), method = "L-BFGS-B")
  
  # Extract the optimized parameters m and b
  m_opt <- fit$par[1]
  b_opt <- fit$par[2]
  
  # Define a new objective function for psi
  psi_objective <- function(psi, y, a0, b0, m, b) {
    sum(abs(y[2:length(y)] - (a0 + b0 * (2:length(y)) + psi * y[1:(length(y)-1)] + m * (2:length(y) - psi * (1:(length(y)-1))) + b)))
  }
  
  # Optimize psi using the best estimates of m and b
  psi_fit <- optimize(function(psi) psi_objective(psi, y, a0, b0, m_opt, b_opt), interval = c(-1, 1))$minimum
  
  return(psi_fit)
}

# Parameters
T <- 100
a0 <- 1
b0 <- 2
psi0 <- 0.5
sigma0 <- 1
n_sim <- 100

# Store results
iterative_results <- numeric(n_sim)
LAD_results <- numeric(n_sim)

# Perform simulations
for (i in 1:n_sim) {
  y <- simulate_data_laplace(T, a0, b0, psi0, sigma0)
  
  # Iterative method
  iterative_results[i] <- iterative_estimation(y)
  
  # LAD method using grid search
  psi_vals <- seq(-0.9, 0.9, length.out = 1000)
  find_best_psi <- function(psi_vals, y, a0, b0) {
    results <- sapply(psi_vals, function(psi) {
      result <- optim(par = c(m = 0, b = 0), fn = LAD_objective, y = y, a0 = a0, b0 = b0, psi = psi, method = "BFGS")
      result$value
    })
    best_psi <- psi_vals[which.min(results)]
    return(list(best_psi = best_psi, results = results))
  }
  
  best_psi_info <- find_best_psi(psi_vals, y, a0, b0)
  LAD_results[i] <- best_psi_info$best_psi
}

# Set up the plotting area
par(mfrow=c(1, 2))  # 1 row, 2 columns


hist(iterative_results, xlab = expression(hat(psi)), ylab = "Frequency", main = paste("Iterative Method\nMean = ", round(mean(iterative_results),3)), col="lightblue")
abline(v=mean(iterative_results), col="blue", lwd=2, lty=2)
abline(v=psi0, col="red", lwd=2, lty=2)
hist(LAD_results, xlab = expression(hat(psi)), ylab = "Frequency", main = paste("LAD Method\nMean = ", round(mean(LAD_results),3)),col = "lightblue")
abline(v=mean(LAD_results), col="blue", lwd=2, lty=2)
abline(v=psi0, col="red", lwd=2, lty=2)
# Add legend
legend("right", legend=c("Mean Estimate", "True Psi"), 
       col=c("blue", "red"), lty=2, lwd=2)

