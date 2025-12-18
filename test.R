## =========================================================
## Numerical check of A2 and A3 for degree-1 spline regressors
## =========================================================

library(matrixStats)

tau <- 0.5

T_grid <- c(200, 500, 1000, 2000, 5000)

A3_vals <- numeric(length(T_grid))
A2_mats <- vector("list", length(T_grid))

for (k in seq_along(T_grid)) {
  
  T <- T_grid[k]
  t <- 1:T
  u <- t / T
  
  X <- cbind(
    (u - tau) * (u <= tau),                 # x1
    rep(1, T),                              # x2
    tau * (u <= tau) + u * (u > tau)        # x3
  )
  
  Delta_inv <- diag(1 / sqrt(T), 3)
  
  X_normed <- X %*% Delta_inv
  A3_vals[k] <- max(sqrt(rowSums(X_normed^2)))
  
  A2_mats[[k]] <- Delta_inv %*% crossprod(X) %*% Delta_inv
}

A3_vals
A2_mats
