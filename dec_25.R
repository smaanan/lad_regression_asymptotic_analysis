# ================================================
# Correct sigma_j calculation
# ================================================

tau <- 0.5  # median
f0  <- 0.5  # Laplace density at 0

get_sigma_j_corrected <- function(j, p = 2) {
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

j <- 0
p <- 0

sigma_j <- get_sigma_j_corrected(j, p)

k_values <- 1:2
alpha_max <- 0.5

# --------------------------------
# Function to find admissible pairs
# --------------------------------
find_pairs <- function(k, n_range = 10^(1:6)) {
  target <- 10^k * 1.96 * sigma_j
  out <- data.frame()
  
  for (n in n_range) {
    alpha <- log(target) / log(n)
    
    if (alpha > 0 && alpha <= alpha_max) {
      out <- rbind(out, data.frame(
        k = k,
        n = n,
        alpha = round(alpha, 3),
        width = round(1.96 * sigma_j / n^alpha, 4),
        check = round(n^alpha, 2)
      ))
    }
  }
  out
}

# --------------------------------
# Compute all pairs
# --------------------------------
all_pairs <- do.call(rbind, lapply(k_values, find_pairs))

cat("\n=== (n, alpha) pairs ===\n")
print(all_pairs)

# --------------------------------
# Plot: full curves n -> alpha (no clipping)
# --------------------------------
n_seq <- seq(100, 100000, length.out = 500)

alpha_list <- lapply(k_values, function(k) {
  log(10^k * 1.96 * sigma_j) / log(n_seq)
})
alpha_mat <- do.call(cbind, alpha_list)

ymin <- min(alpha_mat, na.rm = TRUE)
ymax <- max(alpha_mat, na.rm = TRUE)

# png("test.png", width = 900, height = 600, res = 120)
postscript("test.pes", width = 6, height = 4,
           horizontal = FALSE, onefile = FALSE, paper = "special", family = "Helvetica")

par(mfrow = c(1, 1))
plot(
  NA,
  xlim = range(n_seq),
  ylim = c(ymin, ymax),
  log = "x",
  xlab = "Sample size n",
  ylab = expression(alpha),
  main = expression(paste("Solutions of ", n^alpha == 10^k * 1.96 * sigma[j]))
)
grid()

cols <- c("blue", "red")
for (i in seq_along(k_values)) {
  lines(n_seq, alpha_mat[, i], lwd = 2, col = cols[i])
}

# Mark admissible (n, alpha) pairs
# points(all_pairs$n, all_pairs$alpha, pch = 19, col = cols[all_pairs$k])

# text(
#   all_pairs$n,
#   all_pairs$alpha,
#   labels = paste0("n=", all_pairs$n, "\nα=", all_pairs$alpha),
#   pos = 3,                # above the point
#   cex = 0.7,
#   col = cols[all_pairs$k]
# )

legend(
  "topright",
  legend = paste("k =", k_values),
  col = cols,
  lwd = 2,
  pch = 19,
  bty = "o",
  bg = "white"
)

dev.off()
# --------------------------------
# Summary table for manuscript
# --------------------------------
cat("\n=== Summary Table for Manuscript ===\n")
print(all_pairs[, c("k", "n", "alpha", "width")])

write.csv(all_pairs, "n_alpha_pairs.csv", row.names = FALSE)
