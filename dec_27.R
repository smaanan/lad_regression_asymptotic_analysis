# ================================================
# Correct sigma_j calculation
# ================================================

tau <- 0.5  # median
f0  <- 0.5  # Laplace density at 0

get_sigma_j_corrected <- function(j, p) {
  H <- matrix(0, p + 1, p + 1)
  for (i in 0:p) {
    for (k in 0:p) {
      H[i + 1, k + 1] <- 1 / (i + k + 1)
    }
  }
  H_inv <- solve(H)
  diag_element <- H_inv[j + 1, j + 1]
  sigma_j_sq <- (tau * (1 - tau) / f0^2) * diag_element
  sqrt(sigma_j_sq)
}


# ================================================
# Thresholds n1 and n2
# ================================================

compute_thresholds <- function(j, sigma_j, delta, epsilon) {
  n1 <- (1 / (1 - delta))^(1 / (j/2 + 1/4))
  n2 <- (1.96 * sigma_j / epsilon)^(1 / (j + 1/2))
  
  c(n1 = n1, n2 = n2)
}

# ================================================
# Numerical illustration for p = 0, 1, 2
# ================================================

delta   <- 0.5
epsilon <- 0.1
j <- 0

results <- data.frame()

for (p in 0:2) {
  sigma_j <- get_sigma_j_corrected(j = j, p = p)
  thr <- compute_thresholds(j, sigma_j, delta, epsilon)
  
  results <- rbind(
    results,
    data.frame(
      p = p,
      j = j,
      sigma_j = round(sigma_j, 4),
      n1 = round(thr["n1"], 2),
      n2 = round(thr["n2"], 2)
    )
  )
}

cat("\n=== Regime thresholds using true sigma_j ===\n")
print(results)
