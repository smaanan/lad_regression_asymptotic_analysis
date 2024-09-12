solve_ab_matrix_inverse <- function(psi, y, T) {
  A <- matrix(0, nrow = 2, ncol = 2)
  b_vec <- numeric(2)
  
  for (t in 2:T) {
    A[1, 1] <- A[1, 1] + 1 + psi^2
    A[1, 2] <- A[1, 2] + t + psi * (t - 1)
    A[2, 1] <- A[2, 1] + t + psi * (t - 1)
    A[2, 2] <- A[2, 2] + t^2 + (t - 1)^2
    
    b_vec[1] <- b_vec[1] + y[t] + psi * y[t-1]
    b_vec[2] <- b_vec[2] + t * y[t] + (t - 1) * psi * y[t-1]
  }
  
  solution <- solve(A, b_vec)
  return(solution)
}

solve_ab_qr <- function(psi, y, T) {
  A <- matrix(0, nrow = 2, ncol = 2)
  b_vec <- numeric(2)
  
  for (t in 2:T) {
    A[1, 1] <- A[1, 1] + 1 + psi^2
    A[1, 2] <- A[1, 2] + t + psi * (t - 1)
    A[2, 1] <- A[2, 1] + t + psi * (t - 1)
    A[2, 2] <- A[2, 2] + t^2 + (t - 1)^2
    
    b_vec[1] <- b_vec[1] + y[t] + psi * y[t-1]
    b_vec[2] <- b_vec[2] + t * y[t] + (t - 1) * psi * y[t-1]
  }
  
  qr_decomp <- qr(A)
  solution <- qr.coef(qr_decomp, b_vec)
  return(solution)
}

solve_ab_least_squares <- function(psi, y, T) {
  A <- matrix(0, nrow = 2, ncol = 2)
  b_vec <- numeric(2)
  
  for (t in 2:T) {
    A[1, 1] <- A[1, 1] + 1 + psi^2
    A[1, 2] <- A[1, 2] + t + psi * (t - 1)
    A[2, 1] <- A[2, 1] + t + psi * (t - 1)
    A[2, 2] <- A[2, 2] + t^2 + (t - 1)^2
    
    b_vec[1] <- b_vec[1] + y[t] + psi * y[t-1]
    b_vec[2] <- b_vec[2] + t * y[t] + (t - 1) * psi * y[t-1]
  }
  
  solution <- lm(b_vec ~ A - 1)$coefficients
  return(solution)
}

solve_ab_optimization <- function(psi, y, T) {
  objective_function <- function(params) {
    a <- params[1]
    b <- params[2]
    residuals <- y[2:T] - a - b * (2:T) - psi * (y[1:(T-1)] - a - b * (1:(T-1)))
    return(sum(residuals^2) / T)
  }
  
  result <- optim(c(0, 0), objective_function)
  return(result$par)
}

psi_range <- seq(-1, 1, length.out = 100)

# Compute f(psi) using the estimated a and b
compute_f_psi <- function(psi, y, T, method) {
  if (method == "matrix_inverse") {
    sol <- solve_ab_matrix_inverse(psi, y, T)
  } else if (method == "qr") {
    sol <- solve_ab_qr(psi, y, T)
  } else if (method == "least_squares") {
    sol <- solve_ab_least_squares(psi, y, T)
  } else if (method == "optimization") {
    sol <- solve_ab_optimization(psi, y, T)
  } else {
    stop("Unknown method")
  }
  
  a <- sol[1]
  b <- sol[2]
  
  # Compute residuals and objective function value
  residuals <- y[2:T] - a - b * (2:T) - psi * (y[1:(T-1)] - a - b * (1:(T-1)))
  f_value <- sum(residuals^2) / T
  return(f_value)
}

# Initialize storage for f(psi) values
f_values <- matrix(nrow = length(psi_range), ncol = 4)
colnames(f_values) <- c("Matrix Inverse", "QR Decomposition", "Least Squares", "Optimization")

# Compute f(psi) for each method
for (i in 1:length(psi_range)) {
  psi <- psi_range[i]
  
  f_matrix_inverse <- compute_f_psi(psi, y, T, "matrix_inverse")
  f_qr <- compute_f_psi(psi, y, T, "qr")
  f_least_squares <- compute_f_psi(psi, y, T, "least_squares")
  f_optimization <- compute_f_psi(psi, y, T, "optimization")
  
  f_values[i, "Matrix Inverse"] <- f_matrix_inverse
  f_values[i, "QR Decomposition"] <- f_qr
  f_values[i, "Least Squares"] <- f_least_squares
  f_values[i, "Optimization"] <- f_optimization
}

# Convert to data frame for plotting
f_values_df <- as.data.frame(f_values)
f_values_df$psi <- psi_range

library(ggplot2)

ggplot(f_values_df, aes(x = psi)) +
  geom_line(aes(y = `Matrix Inverse`, color = "Matrix Inverse")) +
  geom_line(aes(y = `QR Decomposition`, color = "QR Decomposition")) +
  geom_line(aes(y = `Least Squares`, color = "Least Squares")) +
  geom_line(aes(y = `Optimization`, color = "Optimization")) +
  labs(title = "Objective Function Values vs. psi",
       x = expression(psi),
       y = expression(f(psi))) +
  theme_minimal() +
  theme(legend.title = element_blank())
