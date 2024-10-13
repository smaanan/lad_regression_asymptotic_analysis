# Define a function to calculate the necessary sums and the matrix
calculate_matrix_inverse <- function(T) {
  
  # Calculate the sums of powers of t
  sum_1 <- T
  sum_t <- T * (T + 1) / 2
  sum_t2 <- T * (T + 1) * (2 * T + 1) / 6
  sum_t3 <- (T^2 * (T + 1)^2) / 4
  sum_t4 <- T * (T + 1) * (2 * T + 1) * (3 * T^2 + 3 * T - 1) / 30
  
  # Construct the matrix X'X
  XtX <- matrix(c(
    sum_1, sum_t, sum_t2,
    sum_t, sum_t2, sum_t3,
    sum_t2, sum_t3, sum_t4
  ), nrow = 3, byrow = TRUE)
  
  # Calculate the inverse
  XtX_inv <- solve(XtX)
  
  return(list(XtX = XtX, XtX_inv = XtX_inv))
}

# Test the function with a sample T value
T <- 100  # You can adjust T for different sample sizes
result <- calculate_matrix_inverse(T)

# Print the resulting matrix and its inverse
print("Matrix X'X:")
print(result$XtX)

print("Inverse of X'X:")
print(result$XtX_inv)
