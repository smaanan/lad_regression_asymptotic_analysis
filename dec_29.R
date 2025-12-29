# ================================================
# Parameters
# ================================================

tau <- 0.5
f0  <- 0.5
j   <- 0

delta_grid <- c(0.1, 0.25, 0.5)

# ================================================
# sigma_j calculation
# ================================================

get_sigma_j <- function(j, p) {
  H <- matrix(0, p + 1, p + 1)
  for (i in 0:p) {
    for (k in 0:p) {
      H[i + 1, k + 1] <- 1 / (i + k + 1)
    }
  }
  H_inv <- solve(H)
  sigma_sq <- (tau * (1 - tau) / f0^2) * H_inv[j + 1, j + 1]
  sqrt(sigma_sq)
}

# ================================================
# Thresholds n1 and n2
# ================================================

compute_thresholds <- function(sigma_j, j, delta) {
  
  alpha_mid <- j/2 + 1/4
  A <- 1.96 * sigma_j
  
  # ---- n1 ----
  if (A > 1) {
    n1 <- A^(delta / alpha_mid)
  } else {
    n1 <- A^((1 / (1 - delta) - 1) / alpha_mid)
  }
  
  # ---- n2 ----
  denom <- alpha_mid - (j + 1/2) / (1 - delta)
  if (denom <= 0) {
    n2 <- NA
  } else {
    n2 <- A^(1 / denom)
  }
  
  c(n1 = n1, n2 = n2)
}

# ================================================
# Run experiment
# ================================================

results <- data.frame()

for (p in 0:2) {
  
  sigma_j <- get_sigma_j(j, p)
  A <- 1.96 * sigma_j
  
  for (delta in delta_grid) {
    
    thr <- compute_thresholds(sigma_j, j, delta)
    
    results <- rbind(
      results,
      data.frame(
        p = p,
        sigma_j = round(sigma_j, 4),
        A = round(A, 4),
        delta = delta,
        n1 = round(thr["n1"], 2),
        n2 = round(thr["n2"], 2),
        coherent = ifelse(!is.na(thr["n2"]) && thr["n1"] < thr["n2"], "yes", "no")
      )
    )
  }
}

cat("\n=== Coherence check for n1(delta,sigma_j) and n2(delta,sigma_j) ===\n")
print(results)
