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
T_values <- c(200, 1000, 5000)
num_sim <- 500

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
col_alpha  <- c("blue", "red", "darkgreen")[match(alpha_vals, alpha_vals)]
lty_assumed <- c("solid", "dashed", "dotted")[match(assumed_vals, assumed_vals)]

# map taus to pch
pch_tau <- c("0.25"=19, "0.5"=17, "0.75"=15)

png("robustness_plots_by_tau.png", width=1600, height=1200, res=140)
par(mfrow = c(length(tau_vals), length(true_vals)),
    mar = c(4.5,4.5,3.5,1))

for (tau in tau_vals) {
  for (true_dist in true_vals) {
    
    sub <- subset(results, TrueDist == true_dist & Tau == tau)
    
    # dynamic y-limits
    y_min <- min(sub$Coverage)
    y_max <- max(sub$Coverage)
    y_range <- range(y_min, y_max)
    
    plot(
      NA, NA, 
      xlim = range(T_values),
      ylim = y_range,
      log = "x",
      xlab = "T", 
      ylab = "Coverage",
      main = paste("True:", true_dist, "| tau =", tau)
    )
    
    grid(col = "lightgray", lty = "dotted")
    abline(h = 0.95, col = "gray30", lty = 2)
    
    # Draw curves for each assumed distribution and alpha
    for (assumed_dist in assumed_vals) {
      subA <- subset(sub, AssumedDist == assumed_dist)
      
      for (alpha in alpha_vals) {
        subB <- subset(subA, Alpha == alpha)
        
        if (nrow(subB) == 0) 
          next
        
        ord <- order(subB$T)
        
        lines(
          subB$T[ord],
          subB$Coverage[ord],
          col = col_alpha[match(alpha, alpha_vals)],
          lty = lty_assumed[match(assumed_dist, assumed_vals)],
          type = "b",
          pch = pch_tau[as.character(tau)],
          cex = 1
        )
      }
    }
  }
}

# Add legends outside plotting area
par(xpd = TRUE)

legend("bottom", inset = -0.15, horiz = TRUE,
       legend = paste("alpha =", alpha_vals),
       col = col_alpha, lty = 1, pch = NA, bty = "n", title = "Scaling exponent α")

legend("bottom", inset = -0.24, horiz = TRUE,
       legend = paste("Assumed:", assumed_vals),
       col = "black", lty = lty_assumed, pch = NA, bty = "n",
       title = "Assumed distribution")

dev.off()
