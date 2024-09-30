# Load necessary libraries
library(Matrix)

# Function to calculate the supremum
check_supremum <- function(T) {
  # Calculate C_n
  C_n <- matrix(0, 2, 2)
  C_n[1, 1] <- T
  C_n[1, 2] <- C_n[2, 1] <- (T * (T + 1)) / 2
  C_n[2, 2] <- (T * (T + 1) * (2 * T + 1)) / 6
  
  # Inverse of C_n
  C_n_inv <- solve(C_n)
  
  # Calculate the supremum for each t
  supremum_values <- numeric(T)
  for (t in 1:T) {
    v <- c(1, t)  # (1, t)'
    supremum_values[t] <- sqrt(t(v) %*% C_n_inv %*% v)  # L2 norm
  }
  
  # Return the maximum value
  return(max(supremum_values))
}

# Test for increasing values of T
T_values <- c(10, 50, 100, 500, 1000)
supremum_results <- sapply(T_values, check_supremum)

# Print the supremum results
print(supremum_results)

# Plotting the supremum results
plot(T_values, supremum_results, type = "b", col = "blue", pch = 19, 
     xlab = "Sample size (T)", ylab = expression(paste("Supremum of ", l[2], "-norm")),
     main = expression(paste("Behavior of supremum of ", l[2], "-norm as T increases")))









