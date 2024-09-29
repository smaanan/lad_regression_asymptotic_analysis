library(quantreg)  # For LAD regression
library(MASS)      # For kde2d()
library(plot3D)    # For 3D plotting

# Parameters
set.seed(123)
n_simulations <- 1000   # Number of simulations for each sample size
sample_sizes <- c(10, 50, 100, 500, 1000)  # Different values of n
gamma <- 0.5  # Example value for t^gamma
beta_true <- c(1, 2)  # True values of beta
f_0 <- 1  # Assumed f(0) = 1 for simplicity (can be adapted based on noise distribution)

# Function to calculate the matrix square root using eigenvalue decomposition
# matrix_sqrt <- function(A) {
#   eig <- eigen(A)
#   V <- eig$vectors
#   D <- diag(sqrt(eig$values))
#   return(V %*% D %*% t(V))
# }

matrix_sqrt <- function(A) {
  eig <- eigen(A)
  if (any(eig$values < 0)) {
    stop("Matrix is not positive definite.")
  }
  V <- eig$vectors
  D <- diag(sqrt(eig$values))
  return(V %*% D %*% t(V))
}


# Ensure Laplace noise generator is defined if not already present
rlaplace <- function(n, scale = 1) {
  rexp(n, rate = 1 / scale) - rexp(n, rate = 1 / scale)
}

# Ensure appropriate value for f_0
f_0 <- 0.5  # Since for Laplace noise, f(0) = 1/2

# Function to generate LAD estimates and compute Delta
simulate_delta <- function(n, beta_true, gamma, f_0) {
  deltas <- matrix(NA, nrow = n_simulations, ncol = 2)
  
  for (i in 1:n_simulations) {
    t <- 1:n
    x_t1 <- t^gamma  # Or log(t), depending on the model
    X <- cbind(1, x_t1)  # Design matrix (1, x_t1)
    
    # Generate noise (Laplace noise)
    epsilon <- rlaplace(n, scale = 1)  # Laplace-distributed noise
    
    # Response variable
    y <- X %*% beta_true + epsilon
    
    # LAD regression
    lad_fit <- rq(y ~ x_t1, tau = 0.5)  # Least Absolute Deviations regression
    beta_hat <- coef(lad_fit)  # Estimated beta values
    
    # Calculate C_n (covariance matrix)
    C_n <- t(X) %*% X  # Sum of x_t' x_t
    
    # Calculate the square root of C_n
    C_n_sqrt <- matrix_sqrt(C_n)
    
    # Calculate Delta = 2 f(0) C_n^{-1/2} (beta^* - beta_true)
    delta <- 2 * f_0 * solve(C_n_sqrt) %*% (beta_hat - beta_true)
    
    deltas[i, ] <- delta
  }
  
  return(deltas)
}

# Store delta results for each sample size
delta_results <- list()

# Run simulations for each sample size
for (n in sample_sizes) {
  deltas_n <- simulate_delta(n, beta_true, gamma, f_0)
  delta_results[[as.character(n)]] <- deltas_n
}

# # Load necessary library
library(plot3D)
# library(MASS)  # For kde2d function

# Assuming delta_results and sample_sizes are already defined
par(mfrow=c(2, 3))  # Set up plotting layout

for (n in sample_sizes) {
  deltas_n <- delta_results[[as.character(n)]]
  
  # Kernel density estimate
  density_3d <- kde2d(deltas_n[,1], deltas_n[,2], n = 50)
  
  # Create a grid for the x and y values
  x_seq <- seq(min(deltas_n[,1]) - 1, max(deltas_n[,1]) + 1, length.out = 50)
  y_seq <- seq(min(deltas_n[,2]) - 1, max(deltas_n[,2]) + 1, length.out = 50)
  
  # Use persp3D to create the 3D surface plot
  persp3D(x = x_seq, 
          y = y_seq, 
          z = density_3d$z, 
          xlab = "Beta 1", 
          ylab = "Beta 2", 
          zlab = "Delta",
          main = paste("T =", n),
          col = 'forestgreen', 
          contour = list(side = c("zmax", "z"), col = 'grey40'),
          phi = 25, 
          theta = 110, 
          d = 2, 
          box = TRUE, 
          facets = FALSE, 
          lwd = 0.3,
          expand = 0.5)
}
