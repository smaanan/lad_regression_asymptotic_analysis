# # ============================================================
# # Parameters
# # ============================================================
# 
# tau <- 0.5
# f0  <- 0.5
# j   <- 0                   # derivative order
# 
# # grids
# delta1_grid  <- c(0.9, 0.95, 0.99)     # for n1  (contraction)
# delta2_grid  <- c(1.05, 1.1, 1.2)      # for n2  (dominance)
# epsilon_grid <- c(0.05, 0.1, 0.2)
# 
# 
# # ============================================================
# # sigma_j calculation
# # ============================================================
# 
# get_sigma_j <- function(j, p) {
#   H <- matrix(0, p + 1, p + 1)
#   for (i in 0:p) {
#     for (k in 0:p) {
#       H[i + 1, k + 1] <- 1 / (i + k + 1)
#     }
#   }
#   H_inv <- solve(H)
#   sigma_sq <- (tau * (1 - tau) / f0^2) * H_inv[j + 1, j + 1]
#   sqrt(sigma_sq)
# }
# 
# # ============================================================
# # n1 and n2 from implicit alpha definitions
# # ============================================================
# 
# compute_n1_n2 <- function(sigma_j, j, delta1, delta2, epsilon) {
#   
#   A <- 1.96 * sigma_j
#   
#   # ---------- n1: alpha near 0 ----------
#   # alpha = epsilon
#   # ln(n1) = (1 - delta1) * ln(A) / epsilon
#   ln_n1 <- (1 - delta1) * log(A) / epsilon
#   n1 <- if (ln_n1 > 0) exp(ln_n1) else NA
#   
#   # ---------- n2: alpha near j + 1/2 ----------
#   # alpha = j + 1/2 - epsilon
#   # ln(n2) = (delta2 - 1) * ln(A) / epsilon
#   ln_n2 <- (delta2 - 1) * log(A) / epsilon
#   n2 <- if (ln_n2 > 0) exp(ln_n2) else NA
#   
#   c(n1 = n1, n2 = n2)
# }
# 
# 
# # ============================================================
# # Run experiment
# # ============================================================
# 
# results <- data.frame()
# 
# for (p in 0:2) {
#   
#   sigma_j <- get_sigma_j(j, p)
#   A <- 1.96 * sigma_j
#   
#   for (delta1 in delta1_grid) {
#     for (delta2 in delta2_grid) {
#       for (epsilon in epsilon_grid) {
#         
#         thr <- compute_n1_n2(sigma_j, j, delta1, delta2, epsilon)
#         
#         results <- rbind(
#           results,
#           data.frame(
#             p = p,
#             sigma_j = round(sigma_j, 4),
#             A = round(A, 4),
#             delta1 = delta1,
#             delta2 = delta2,
#             epsilon = epsilon,
#             n1 = ifelse(is.na(thr["n1"]), NA, round(thr["n1"], 2)),
#             n2 = ifelse(is.na(thr["n2"]), NA, round(thr["n2"], 2)),
#             coherent = ifelse(
#               !is.na(thr["n1"]) && !is.na(thr["n2"]) && thr["n1"] < thr["n2"],
#               "yes", "no"
#             )
#           )
#         )
#       }
#     }
#   }
# }
# 
# cat("\n=== (delta1 < 1, delta2 > 1) experiment for n1 and n2 ===\n")
# print(results)



# ============================================================
# Parameters
# ============================================================

tau <- 0.5
f0  <- 0.5
j   <- 0                   # derivative order
p   <- 0                   # fixed p for plotting

# grids
delta1_grid  <- seq(0.85, 0.99, by = 0.01)   # for n1 (contraction)
delta2_grid  <- c(1.05, 1.1, 1.2)           # for n2 (dominance)
epsilon      <- 0.1                           # fixed epsilon

# ============================================================
# sigma_j calculation
# ============================================================

get_sigma_j <- function(j, p) {
  H <- matrix(0, p + 1, p + 1)
  for (i in 0:p) for (k in 0:p) H[i + 1, k + 1] <- 1 / (i + k + 1)
  H_inv <- solve(H)
  sigma_sq <- (tau * (1 - tau) / f0^2) * H_inv[j + 1, j + 1]
  sqrt(sigma_sq)
}

sigma_j <- get_sigma_j(j, p)
A <- 1.96 * sigma_j

# ============================================================
# Compute n1, n2, log_gap for all delta1/delta2 combinations
# ============================================================

df <- data.frame()

for (d2 in delta2_grid) {
  for (d1 in delta1_grid) {
    n1 <- exp((1 - d1) * log(A) / epsilon)
    n2 <- exp((d2 - 1) * log(A) / epsilon)
    df <- rbind(df, data.frame(
      delta1 = d1,
      log_n1 = log(n1),
      log_n2 = log(n2),
      delta2 = factor(d2)
    ))
  }
}

# compute log-gap
df$log_gap <- df$log_n2 - df$log_n1

# ============================================================
# Base R plot
# ============================================================

# identify unique delta2 values and set y-axis limits
delta2_vals <- sort(unique(df$delta2))
y_range <- range(df$log_gap, na.rm = TRUE)
line_cols <- 1:length(delta2_vals)

# ============================================================
# Save plot as PNG
# ============================================================

png(filename = "moderate_sample_regime.png", width = 800, height = 600, res = 120)

# plot first line
plot(
  df$delta1[df$delta2 == delta2_vals[1]],
  df$log_gap[df$delta2 == delta2_vals[1]],
  type = "l", lwd = 2,
  xlab = expression(delta[1]),
  ylab = expression(log(n[2]/n[1])),
  main = "Size of the moderate-sample regime",
  ylim = y_range,
  col = line_cols[1]
)

# add remaining lines
for (i in 2:length(delta2_vals)) {
  idx <- df$delta2 == delta2_vals[i]
  lines(df$delta1[idx], df$log_gap[idx], lwd = 2, col = line_cols[i])
}

grid()

# legend with delta2 as a symbol
legend(
  "topleft",
  legend = sapply(delta2_vals_num, function(d) bquote(delta[2] == .(d))),
  col = line_cols,
  lwd = 2,
  bty = "o"
)

dev.off()  # finalize and save the PNG file
