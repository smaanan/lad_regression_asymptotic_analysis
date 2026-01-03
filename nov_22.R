# ============================================================
# Required libraries
# ============================================================
library(quantreg)

set.seed(123)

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

# ============================================================
# 2. TRUE noise distributions
# ============================================================

# Function to compute τ-th quantile for each distribution
compute_quantile_true <- function(dist, tau) {
  if (dist == "Laplace") {
    # Standard Laplace: quantile function
    if (tau < 0.5) {
      return(log(2 * tau))
    } else {
      return(-log(2 * (1 - tau)))
    }
  } else if (dist == "Gaussian") {
    return(qnorm(tau))
  } else if (dist == "Cauchy") {
    return(tan(pi * (tau - 0.5)))
  } else if (dist == "Skewed") {
    # Pre-compute skew-normal quantiles from large sample
    set.seed(123)
    n_large <- 1e6
    skew_sample <- generate_skewnormal(n_large, alpha = 5)
    return(quantile(skew_sample, probs = tau))
  }
}

# Updated noise generation with τ-specific centering
generate_noise_true <- function(n, type, tau) {
  raw <- switch(
    type,
    "Laplace" = rexp(n, rate = 1) - rexp(n, rate = 1),
    "Gaussian" = rnorm(n),
    "Cauchy" = rcauchy(n, scale = 1),
    "Skewed" = generate_skewnormal(n, alpha = 5),
    stop("Unknown true distribution")
  )
  # Center so that τ-th quantile is exactly 0
  q_tau <- compute_quantile_true(type, tau)
  return(raw - q_tau)
}

true_distributions <- c("Laplace", "Gaussian", "Cauchy", "Skewed")

# ============================================================
# 3. ASSUMED distributions: sparsity index f(0)
# ============================================================

# Correct: f(0) should be density at τ-th quantile of assumed distribution
f0_assumed <- function(dist, tau) {
  if (dist == "Laplace") {
    # Density at τ-th quantile of standard Laplace
    x <- compute_quantile_true("Laplace", tau)
    return(0.5 * exp(-abs(x)))
  } else if (dist == "Gaussian") {
    # Density at τ-th quantile of standard normal
    return(dnorm(qnorm(tau)))
  } else if (dist == "Cauchy") {
    # Density at τ-th quantile of standard Cauchy
    x <- tan(pi * (tau - 0.5))
    return(1/(pi * (1 + x^2)))
  } else {
    stop("Unknown assumed distribution")
  }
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
    
    for (tau in tau_values) {
      
      # Get τ-specific f(0) value
      f0_val <- f0_assumed(assumed_dist, tau)
      
      for (T in T_values) {
        
        cat("  True:", true_dist,
            "Assumed:", assumed_dist,
            "tau:", tau,
            "T:", T, "\n")
        
        cover_mat <- replicate(num_sim, {
          
          # Generate true noise and data - NOW PASSING tau
          e <- generate_noise_true(T, true_dist, tau)
          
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
# alpha_vals    <- sort(unique(results$Alpha))
alpha_vals    <- levels(results$Alpha)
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
    mar = c(4, 2, 3, 1), 
    oma = c(0, 4, 1, 0))    # reserve space for unified labels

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
         xlab = "T",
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
              type = "b", cex = 1, pch = 20, lwd=1)
      }
    }
    
    # ---- Legend only in top row, last column or first column? ----
    if (row == 1 && col == 4) {
      legend("bottomright",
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


############################################################
## =========================================================
## NEW (2025): Sparsity / Density-Ratio Diagnostic
## =========================================================
##
## Purpose:
##   Explain the coverage behavior observed above by
##   isolating the role of f(0) under distributional
##   misspecification across quantiles τ.
##
## Relation to previous experiment:
##   - No simulations
##   - Deterministic quantities only
##   - Uses the same distributions and τ values
##
## Status:
##   Added in response to methodological discussion
##   on sparsity effects in LAD / quantile inference.
##
############################################################


## =========================================================
## A. Density at quantile: f(F^{-1}(τ))
## =========================================================

compute_true_f0 <- function(dist, tau) {
  if (dist == "Laplace") {
    return(min(tau, 1 - tau))
  } else if (dist == "Gaussian") {
    return(dnorm(qnorm(tau)))
  } else if (dist == "Cauchy") {
    x <- tan(pi * (tau - 0.5))
    return(1 / (pi * (1 + x^2)))
  } else if (dist == "Skewed") {
    # Get τ-th quantile from theoretical computation
    q_tau <- compute_quantile_true("Skewed", tau)
    # Estimate density at that quantile using kernel density
    set.seed(123)
    n_large <- 1e6
    skew_sample <- generate_skewnormal(n_large, alpha = 5)
    # No need to center - we want density at q_tau
    h <- bw.SJ(skew_sample)
    kde <- bkde(skew_sample, bandwidth = h)
    return(approx(kde$x, kde$y, xout = q_tau)$y)
  }
}

## =========================================================
## B. Deterministic density-ratio table (no simulation)
## =========================================================

library(KernSmooth)

density_ratios <- expand.grid(
  TrueDist    = true_distributions,
  AssumedDist = assumed_distributions,
  Tau         = tau_values
)

density_ratios$f_true <- mapply(
  compute_true_f0,
  density_ratios$TrueDist,
  density_ratios$Tau
)

density_ratios$f_assumed <- mapply(
  function(d, t) if (d %in% c("Laplace", "Gaussian", "Cauchy")) f0_assumed(d, t) else NA,
  density_ratios$AssumedDist,
  density_ratios$Tau
)

density_ratios$R <- (density_ratios$f_assumed^2) /
  (density_ratios$f_true^2)


## =========================================================
## C. Sparsity-ratio diagnostic plot
## =========================================================
##
## Interpretation:
##   R > 1  : assumed model understates sparsity
##   R < 1  : assumed model overstates sparsity
##   R = 1  : correctly specified
##

setEPS()
postscript(file = "sparsity_ratio_diagnostic.eps", width = 10, height = 4, 
           horizontal = FALSE, onefile = FALSE, paper = "special", family = "Helvetica")

## ================================
## Setup
## ================================
taus          <- sort(unique(density_ratios$Tau))
true_dists    <- levels(density_ratios$TrueDist)
assumed_dists <- levels(density_ratios$AssumedDist)

n_col <- length(taus)

cols <- c("black", "red", "blue", "darkgreen")
names(cols) <- true_dists

par(mfrow = c(1, n_col))

for (j in seq_along(taus)) {
  
  sub_tau <- subset(density_ratios, Tau == taus[j])
  
  ## X positions
  x_pos <- match(sub_tau$AssumedDist, assumed_dists)
  
  ## Subplot-specific y-limits
  ylim_tau <- range(sub_tau$R, finite = TRUE)
  
  plot(
    NA, NA,
    xlim = c(0.95, length(assumed_dists) + 0.05),
    ylim = ylim_tau,
    log  = "y",
    xaxt = "n",
    xlab = "Assumed distribution",
    ylab = expression(R == f[assumed](0)^2 / f[true](0)^2),
    main = bquote(tau == .(taus[j])),
    cex.lab=0.88,
    panel.first = {
      abline(v = seq_along(assumed_dists), col = "gray", lty = "dotted", lwd = 0.8)
      abline(h = axTicks(2), col = "gray", lty = "dotted", lwd = 0.8)
    }
  )
  
  axis(1, at = seq_along(assumed_dists), labels = assumed_dists)
  
  ## Reference line R = 1
  abline(h = 1, lty = 2, lwd = 1)
  
  for (td in true_dists) {
    
    idx <- sub_tau$TrueDist == td
    
    if (sum(idx) > 1) {
      
      ord <- order(x_pos[idx])
      
      lines(
        x = x_pos[idx][ord],
        y = sub_tau$R[idx][ord],
        col = cols[td],
        lwd = 1
      )
    }
  }
  
  
  ## Points
  points(
    x = x_pos,
    y = sub_tau$R,
    pch = 19,
    col = cols[sub_tau$TrueDist],
    cex = 1.5
  )
  
  if (j == 2) {
    legend(
      "topright",
      legend = true_dists,
      col    = cols[true_dists],
      pch    = 19,
      lty    = 1,
      lwd    = 1,
      bty    = "o",
      title  = "True distribution",
      bg     = "white",
      cex    = 0.9
    )
  }
}

dev.off()
