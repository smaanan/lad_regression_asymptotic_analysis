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
  
  alpha_mid <- j/2 + 1/4
  
  # Scale-free n1 (current definition)
  n1_free <- (1 / (1 - delta))^(1 / alpha_mid)
  
  # Scale-dependent n1 (colleague's suggestion)
  A <- 1.96 * sigma_j
  
  if (A > 1) {
    rhs <- A^(1 - delta)
  } else {
    rhs <- A^(1 / (1 - delta))
  }
  
  n1_scale <- (A / rhs)^(1 / alpha_mid)
  
  # Upper threshold unchanged
  n2 <- (A / epsilon)^(1 / (j + 1/2))
  
  c(n1_free = n1_free, n1_scale = n1_scale, n2 = n2)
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
      n1_free  = round(thr["n1_free"], 2),
      n1_scale = round(thr["n1_scale"], 2),
      n2 = round(thr["n2"], 2)
    )
  )
}

cat("\n=== Regime thresholds: scale-free vs scale-dependent n1 ===\n")
print(results)
