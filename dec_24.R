# ================================================
# Experiments for Coverage-Width Trade-off Analysis
# ================================================

# Set parameters
sigma_j <- 1          # Assume sigma_j = 1 for simplicity
j <- 0                # For intercept term (j=0 => j+1/2 = 0.5)
epsilon <- 0.1        # Target half-width

# ================================================
# EXPERIMENT 1: Width vs alpha at fixed n_CLT
# ================================================

# Step 1: Compute n_CLT from classical CLT (alpha = j+1/2)
alpha_classical <- j + 0.5
n_CLT <- (1.96 * sigma_j / epsilon)^(1/alpha_classical)

cat("Fixed epsilon =", epsilon, "\n")
cat("Classical CLT rate: alpha =", alpha_classical, "\n")
cat("Required sample size (n_CLT) =", round(n_CLT), "\n")

# Step 2: Create sequence of alpha values
alpha_vals <- seq(0.05, alpha_classical, length.out = 200)

# Step 3: Compute interval width at n_CLT for each alpha
width_at_n_CLT <- 1.96 * sigma_j / (n_CLT^alpha_vals)

# ================================================
# EXPERIMENT 2: Width vs n for fixed alpha values
# ================================================

# Define alpha values to compare
alpha_to_test <- c(0.3, 0.4, 0.5)

# Create sequence of n values
n_vals <- seq(100, 10000, length.out = 100)

# Precompute widths
width_mat <- sapply(alpha_to_test, function(a) 1.96 * sigma_j / (n_vals^a))

# ================================================
# Side-by-side EPS: width vs alpha & width vs n
# ================================================

postscript("coverage_width_sidebyside.eps", width = 10, height = 5, horizontal = FALSE, onefile = FALSE, paper = "special")

par(mfrow = c(1, 2), mar = c(5, 5, 4, 2))  # side-by-side, adjust margins

# -------- Plot 1: Width vs alpha --------
ylim1 <- range(c(width_at_n_CLT, epsilon * 1.3))
plot(
  alpha_vals, width_at_n_CLT,
  type = "l",
  lwd  = 2,
  col  = "blue",
  ylim = ylim1,
  xlab = expression(paste("Relaxation parameter ", alpha)),
  ylab = expression(1.96 * sigma[j] / n[CLT]^alpha),
  main = expression(paste("Width vs. ", alpha, " (fixed ", n[CLT], ")"))
)
grid()
abline(h = epsilon, lty = 2, col = "darkgreen")
points(alpha_classical, epsilon, pch = 16, col = "red", cex = 1.3)
legend(
  "topright",
  legend = expression(
    1.96 * sigma[j] / n[CLT]^alpha,
    alpha == j + 1/2
  ),
  col = c("blue", "red"),
  lwd = c(2, NA),
  pch = c(NA, 16),
  bty = "o",
  bg = "white"
)

# -------- Plot 2: Width vs n --------
cols <- c("blue", "red", "black")
xlim2 <- range(n_vals)
ylim2 <- range(c(width_mat, epsilon))

plot(
  n_vals, width_mat[, 1],
  type = "n",
  log = "x",
  xlim = xlim2,
  ylim = ylim2,
  xlab = "Sample size n",
  ylab = expression(1.96 * sigma[j] / n^alpha),
  main = expression(paste("Width vs. Sample Size"))
)
grid()
for (i in seq_along(alpha_to_test)) {
  lines(n_vals, width_mat[, i], lwd = 2, col = cols[i])
}
abline(h = epsilon, lty = 2, col = "darkgreen")
legend(
  "topright",
  legend = lapply(alpha_to_test, function(a) bquote(alpha == .(a))),
  col = cols,
  lwd = 2,
  bty = "o",
  bg = "white"
)

dev.off()

# ================================================
# Additional analysis: Find n required for different alpha
# ================================================

cat("\n=== Additional Analysis ===\n")
cat("Sample size required to achieve epsilon =", epsilon, "\n")
cat("for different alpha values:\n\n")

for (alpha in alpha_to_test) {
  n_required <- (1.96 * sigma_j / epsilon)^(1/alpha)
  cat(sprintf("alpha = %.1f: n_required = %8.0f (ratio to n_CLT = %.2f)\n", 
              alpha, n_required, n_required/n_CLT))
}

# ================================================
# Create a table for manuscript reference
# ================================================

results_table <- data.frame(
  alpha = alpha_to_test,
  n_required = sapply(alpha_to_test, function(a) (1.96 * sigma_j / epsilon)^(1/a)),
  width_at_n_CLT = sapply(alpha_to_test, function(a) 1.96 * sigma_j / (n_CLT^a))
)

cat("\n=== Results Table ===\n")
print(round(results_table, 2))

# ================================================
# Output summary
# ================================================

cat("\n=== Summary ===\n")
cat("1. At fixed n_CLT =", round(n_CLT), ", decreasing alpha increases interval width.\n")
cat("2. For fixed alpha, width decreases with n at rate n^{-alpha}.\n")
cat("3. To achieve the same width epsilon, smaller alpha requires larger sample size.\n")

