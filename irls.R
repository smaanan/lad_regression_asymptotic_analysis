# IRLS-based LAD Regression
irls_lad <- function(X, y, tol = 1e-6, max_iter = 1000) {
  n <- nrow(X)
  m <- ncol(X)
  
  # Ensure y is a column vector
  y <- as.matrix(y)
  
  # Initialize beta and weights
  beta_hat <- matrix(0, m, 1)
  weights <- matrix(1, n, 1)
  
  for (i in 1:max_iter) {
    # Construct the diagonal weight matrix W
    W <- diag(as.vector(weights))
    
    # Solve the weighted least squares problem: beta = (X'WX)^-1 X'Wy
    XtWX <- t(X) %*% W %*% X  # X'WX
    XtWy <- t(X) %*% W %*% y  # X'Wy
    beta_new <- solve(XtWX, XtWy)
    
    # Update residuals
    residuals <- y - X %*% beta_new
    
    # Update weights (avoid division by zero)
    new_weights <- 1 / pmax(abs(residuals), tol)
    
    # Check for convergence
    if (max(abs(beta_new - beta_hat)) < tol) {
      beta_hat <- beta_new
      break
    }
    
    # Update beta and weights
    beta_hat <- beta_new
    weights <- new_weights
  }
  
  return(beta_hat)
}

# Example usage
set.seed(123)
T <- 100
X <- cbind(1, 1:T)  # Adding an intercept
beta_true <- c(1, 2)
y <- beta_true[1] + beta_true[2] * (1:T) + rlaplace(T, scale = 1)

# Apply the IRLS method for LAD regression
beta_hat <- irls_lad(X, y)
print(beta_hat)

