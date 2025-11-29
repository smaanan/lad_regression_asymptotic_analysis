# ============================================================
# Required libraries
# ============================================================
library(quantreg)

# ============================================================
# 1. Custom skew-normal generator (no packages needed)
# ============================================================

generate_skewnormal <- function(n, alpha = 5) {
  # alpha controls skewness: alpha > 0 => right-skewed
  delta <- alpha / sqrt(1 + alpha^2)
  U <- rnorm(n)
  V <- rnorm(n)
  X <- delta * abs(U) + sqrt(1 - delta^2) * V
  return(X)
}

# Optional: enforce median zero
center_to_median <- function(x) x - median(x)

# ============================================================
# 2. TRUE noise distributions
# ============================================================

generate_noise_true <- function(n, type) {
  raw <- switch(
    type,
    "Laplace" = rexp(n, rate = 1) - rexp(n, rate = 1),
    "Gaussian" = rnorm(n),
    "Cauchy" = rcauchy(n, scale = 1),
    "Skewed" = generate_skewnormal(n, alpha = 5),
    stop("Unknown true distribution")
  )
  return(center_to_median(raw))  # ensure median zero
}

true_distributions <- c("Laplace", "Gaussian", "Cauchy", "Skewed")

# ============================================================
# 3. ASSUMED distributions: sparsity index f(0)
# ============================================================

f0_assumed <- function(dist) {
  switch(dist,
         "Laplace" = 1/2,
         "Gaussian" = dnorm(0, sd = 1),
         "Cauchy" = dcauchy(0, scale = 1),
         stop("Unknown assumed distribution")
  )
}

assumed_distributions <- c("Laplace", "Gaussian", "Cauchy")

# ============================================================
# 4. Model: y_t = beta0 + e_t
# ============================================================

beta0 <- 2
tau_values <- c(0.25, 0.50, 0.75)
alpha_values <- c(0.5, 0.4, 0.3)
T_values <- c(100, 200, 500, 1000, 2000)
# T_values <- c(200, 1000, 5000)
num_sim <- 1000

# ============================================================
# 5. Function: compute coverage for one simulation run
# ============================================================

compute_coverage <- function(y, tau, alphas, f0) {
  
  # tau-quantile estimator of intercept
  beta_hat <- rq(y ~ 1, tau = tau)$coefficients[1]
  
  # asymptotic sd: depends on tau and assumed f(0)
  sigma <- sqrt(tau * (1 - tau)) / f0
  
  sapply(alphas, function(alpha) {
    margin <- 1.96 * sigma / length(y)^alpha
    lower <- beta_hat - margin
    upper <- beta_hat + margin
    return(beta0 >= lower && beta0 <= upper)
  })
}

# ============================================================
# 6. MAIN SIMULATION LOOP
# ============================================================

results <- data.frame()

cat("Starting robustness simulations...\n")

for (true_dist in true_distributions) {
  for (assumed_dist in assumed_distributions) {
    
    f0_val <- f0_assumed(assumed_dist)
    
    for (tau in tau_values) {
      for (T in T_values) {
        
        cat("  True:", true_dist,
            "Assumed:", assumed_dist,
            "tau:", tau,
            "T:", T, "\n")
        
        cover_mat <- replicate(num_sim, {
          
          # Generate true noise and data
          e <- generate_noise_true(T, true_dist)
          y <- beta0 + e
          
          compute_coverage(y,
                           tau = tau,
                           alphas = alpha_values,
                           f0 = f0_val)
        })
        
        cover_rates <- rowMeans(cover_mat)
        
        temp <- data.frame(
          TrueDist = true_dist,
          AssumedDist = assumed_dist,
          Tau = tau,
          T = T,
          Alpha = alpha_values,
          Coverage = cover_rates
        )
        
        results <- rbind(results, temp)
      }
    }
  }
}

cat("Simulation completed.\n")

# ============================================================
# Save results
# ============================================================
write.csv(results, "robustness_results.csv", row.names = FALSE)

# ============================================================
# Load results
# ============================================================
results <- read.csv("robustness_results.csv")

# Set consistent factor order
results$TrueDist    <- factor(results$TrueDist,
                              levels = c("Laplace", "Gaussian", "Cauchy", "Skewed"))
results$AssumedDist <- factor(results$AssumedDist,
                              levels = c("Laplace", "Gaussian", "Cauchy"))
results$Alpha       <- factor(results$Alpha,
                              levels = c(0.5, 0.4, 0.3))

true_vals     <- levels(results$TrueDist)
assumed_vals  <- levels(results$AssumedDist)
alpha_vals    <- sort(unique(results$Alpha))
tau_vals      <- sort(unique(results$Tau))

# Aesthetics
col_alpha  <- c("blue", "red", "darkgreen")
lty_assumed <- c(1, 2, 3)

# ============================================================
# Output as EPS
# ============================================================
postscript("robustness_plots_by_tau.eps",
           width = 10, height = 8,
           horizontal = FALSE,
           onefile = FALSE,
           paper = "special")

par(mfrow = c(length(tau_vals), length(true_vals)),
    # mar = c(4, 3, 2.5, 1),
    # oma = c(0, 4, 2, 0), 
    mar = c(4, 2, 1.1, 1), 
    oma = c(0, 4, 2, 0))    # reserve space for unified labels

for (row in seq_along(tau_vals)) {
  tau <- tau_vals[row]
  
  for (col in seq_along(true_vals)) {
    true_dist <- true_vals[col]
    
    sub <- subset(results, TrueDist == true_dist & Tau == tau)
    
    # ---- Dynamic y-limits ----
    y_min_raw <- min(sub$Coverage)
    y_max_raw <- max(sub$Coverage)
    
    if (y_max_raw == 0) {
      y_range <- c(0, 0.05)
    } else {
      y_min <- if (y_min_raw <= 0.01) 0 else max(0, y_min_raw - 0.05 * y_min_raw)
      buffer <- max(0.005, 0.05 * y_max_raw)
      y_max <- min(1, y_max_raw + buffer)
      y_range <- c(y_min, y_max)
    }
    
    # ---- Base plot ----
    plot(NA, NA,
         xlim = range(T_values),
         ylim = y_range,
         log = "x",
         # xlab = if (row == length(tau_vals)) "T" else "",
         xlab = "T",
         # ylab = if (col == 1) bquote(tau == .(tau)) else "",
         ylab = "",
         main = if (row == 1) paste("True:", true_dist) else "")
    
    grid(col = "lightgray", lty = "dotted")
    
    # ---- Draw curves ----
    for (assumed_dist in assumed_vals) {
      subA <- subset(sub, AssumedDist == assumed_dist)
      
      for (alpha in alpha_vals) {
        subB <- subset(subA, Alpha == alpha)
        if (nrow(subB) == 0) next
        
        ord <- order(subB$T)
        
        lines(subB$T[ord], subB$Coverage[ord],
              col = col_alpha[match(alpha, alpha_vals)],
              lty = lty_assumed[match(assumed_dist, assumed_vals)],
              type = "b", cex = 1, pch = 20)
      }
    }
    
    # ---- Legend only in top row, last column or first column? ----
    if (row == 1 && col == 1) {
      legend("topright",
             legend = c(
               lapply(alpha_vals, function(a) bquote(alpha == .(a))),
               paste("Assumed:", assumed_vals)
             ),
             col = c(col_alpha, rep("black", length(lty_assumed))),
             lty = c(rep(1, length(alpha_vals)), lty_assumed),
             bty = "o", cex = 0.9, bg = "white")
    }
    
    if (col == 1) {
      mtext(bquote(tau == .(tau)), side = 2, line = 2, at = mean(y_range), las = 0, cex = 0.8)
    }
  }
}

# ----- Unified Y-axis label -----
mtext("Coverage", side = 2, line = 2, outer = TRUE)

dev.off()
