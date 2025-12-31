# ============================================================
# Parameters (numerical illustration)
# ============================================================

tau <- 0.5
j   <- 0
p   <- 0                   # fixed polynomial order for illustration

# Plug-in estimate of f(0)
# In empirical applications, this is obtained from residuals
# via kernel density estimation; here we fix a representative value
f0_hat <- 0.5

# delta values near 1 (as required by theory)
delta1_grid <- seq(0.90, 0.99, by = 0.01)   # lower-bound exponents
delta2_grid <- c(1.01, 1.05, 1.10)          # upper-bound exponents

# small deviation from canonical rate
epsilon <- 0.1

# ============================================================
# Estimated sigma_j (plug-in form)
# ============================================================

get_sigma_j <- function(j, p, tau, f0_hat) {
  H <- matrix(0, p + 1, p + 1)
  for (i in 0:p) {
    for (k in 0:p) {
      H[i + 1, k + 1] <- 1 / (i + k + 1)
    }
  }
  H_inv <- solve(H)
  sigma_sq <- (tau * (1 - tau) / f0_hat^2) * H_inv[j + 1, j + 1]
  sqrt(sigma_sq)
}

sigma_j_hat <- get_sigma_j(j, p, tau, f0_hat)
A <- 1.96 * sigma_j_hat

# ============================================================
# Dominance-equation boundaries n1 and n2
# ============================================================

df <- data.frame()

for (d2 in delta2_grid) {
  for (d1 in delta1_grid) {
    
    # lower boundary (alpha ≈ 0)
    n1 <- exp((1 - d1) * log(A) / epsilon)
    
    # upper boundary (alpha ≈ j + 1/2)
    n2 <- exp((d2 - 1) * log(A) / epsilon)
    
    df <- rbind(df, data.frame(
      delta1  = d1,
      delta2  = factor(d2),
      log_n1  = log(n1),
      log_n2  = log(n2),
      log_gap = log(n2) - log(n1)
    ))
  }
}

# ============================================================
# Plot: size of finite-sample transition region (EPS)
# ============================================================

postscript("finite_sample_transition_zone.eps", 
           width = 6, height = 4,
           horizontal = FALSE, onefile = FALSE, paper = "special", family = "Helvetica")

delta2_vals <- levels(df$delta2)
# cols <- seq_along(delta2_vals)
cols <- c("red", "blue", "black")
y_lim <- range(df$log_gap)

plot(
  df$delta1[df$delta2 == delta2_vals[1]],
  df$log_gap[df$delta2 == delta2_vals[1]],
  type = "l", lwd = 2, col = cols[1],
  ylim = y_lim,
  xlab = expression(delta[1]),
  ylab = expression(log(n[2]/n[1])),
  main = "Size of the finite-sample transition zone"
)

for (i in 2:length(delta2_vals)) {
  idx <- df$delta2 == delta2_vals[i]
  lines(df$delta1[idx], df$log_gap[idx], lwd = 2, col = cols[i])
}

grid()

legend(
  "topleft",
  legend = sapply(delta2_vals, function(d) bquote(delta[2] == .(d))),
  col = cols,
  lwd = 2,
  bty = "o",
  bg = "white"
)

dev.off()
