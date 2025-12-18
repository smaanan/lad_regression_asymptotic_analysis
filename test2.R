## =========================================================
## Numerical check of A2 and A3 for degree-1 time spline
## =========================================================

library(matrixStats)

T_grid <- c(200, 500, 1000, 2000, 5000)
tau <- 10  # fixed time knot

A3_vals <- numeric(length(T_grid))
A2_mats <- vector("list", length(T_grid))

for (k in seq_along(T_grid)) {
  
  T <- T_grid[k]
  t <- 1:T
  
  X <- cbind(
    rep(1, T),              # intercept
    t,                      # linear trend
    pmax(t - tau, 0)        # spline kink
  )
  
  Delta_inv <- diag(1 / sqrt(T), 3)
  
  X_normed <- X %*% Delta_inv
  A3_vals[k] <- max(sqrt(rowSums(X_normed^2)))
  
  A2_mats[[k]] <- Delta_inv %*% crossprod(X) %*% Delta_inv
}

A3_vals
A2_mats
