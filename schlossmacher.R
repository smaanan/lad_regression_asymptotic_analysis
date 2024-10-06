schlossmacher <- function(x, y, tol = 1e-6, max_iter = 1000) {
  # x: Predictor variable(s), including the intercept (if needed)
  # y: Response variable
  n <- length(y)
  
  # Initial equal weights
  w <- rep(1, n)
  
  # Iterate
  for (iter in 1:max_iter) {
    # Weighted least squares solution
    model <- lm(y ~ x, weights = w)
    beta_old <- coef(model)
    
    # Calculate residuals
    res <- abs(residuals(model))
    
    # Update weights
    w_new <- 1 / (res + tol)  # Adding tol to avoid division by zero
    
    # Check for convergence
    if (max(abs(w_new - w)) < tol) {
      break
    }
    
    # Update weights
    w <- w_new
  }
  
  return(list(coefficients = beta_old, iterations = iter, residuals = res))
}

# Example usage:
set.seed(123)
T <- 100
x <- 1:T
beta_true <- c(1, 2)
y <- beta_true[1] + beta_true[2] * x + rlaplace(T, scale = 1)

# Applying Schlossmacher algorithm
result <- schlossmacher(x, y)
result$coefficients