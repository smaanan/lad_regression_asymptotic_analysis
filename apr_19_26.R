# ==============================
# Section 3.5 Simulation (CORRECTED)
# Polynomial Quantile Regression
# Includes classical baseline
# ==============================

library(quantreg)
library(KernSmooth)
library(sn)

set.seed(123)

# ------------------------------
# True parameters
# ------------------------------
beta0 <- 2
beta1 <- 0.1
beta2 <- 0.01

# ------------------------------
# Settings
# ------------------------------
tau_values <- c(0.25, 0.5, 0.75)

# IMPORTANT: coefficient-specific alpha grids
alpha_beta1 <- c(1.5, 1.4, 1.3, 1.2)   # classical = 1.5
alpha_beta2 <- c(2.5, 2.4, 2.3, 2.2)   # classical = 2.5

noise_types <- c("Laplace", "Gaussian", "Cauchy", "SkewNormal")

T_values <- c(100, 500, 1000, 5000, 10000, 50000, 100000)

n_sim <- 500   # increase to 1000 if time allows

# ------------------------------
# Hilbert matrix (p = 2)
# ------------------------------
H3 <- matrix(0, 3, 3)
for(i in 1:3){
  for(j in 1:3){
    H3[i,j] <- 1 / (i + j - 1)
  }
}
H3_inv <- solve(H3)

# ------------------------------
# Noise generator
# ------------------------------
generate_noise <- function(n, type = "Laplace") {
  switch(type,
         "Laplace"    = rexp(n) - rexp(n),
         "Gaussian"   = rnorm(n),
         "Cauchy"     = rcauchy(n),
         "SkewNormal" = rsn(n, xi = 0, omega = 1, alpha = 5))
}

# ------------------------------
# KDE estimate of f(0)
# ------------------------------
estimate_f0 <- function(residuals) {
  h <- bw.SJ(residuals)
  kde <- bkde(residuals, bandwidth = h)
  f0 <- approx(kde$x, kde$y, xout = 0)$y
  
  if (is.na(f0) || f0 < 1e-10) {
    f0 <- 1 / (length(residuals) * h)
  }
  return(f0)
}

# ------------------------------
# Delta_n^{-1}
# ------------------------------
get_Dinv <- function(n) {
  diag(c(n^(-1/2), n^(-3/2), n^(-5/2)))
}

# ------------------------------
# Storage
# ------------------------------
results <- data.frame()

cat("Starting Section 3.5 simulations (corrected)...\n")

# ------------------------------
# Main loop
# ------------------------------
for (tau in tau_values) {
  
  cat("Tau =", tau, "\n")
  
  for (noise_type in noise_types) {
    
    cat("  Noise:", noise_type, "\n")
    
    for (T in T_values) {
      
      cover_beta1 <- matrix(0, n_sim, length(alpha_beta1))
      cover_beta2 <- matrix(0, n_sim, length(alpha_beta2))
      
      for (sim in 1:n_sim) {
        
        # ----------------------
        # Data generation
        # ----------------------
        t <- 1:T
        noise <- generate_noise(T, noise_type)
        
        y <- beta0 + beta1 * t + beta2 * t^2 + noise
        
        # ----------------------
        # Quantile regression
        # ----------------------
        fit <- rq(y ~ t + I(t^2), tau = tau)
        coef_hat <- coef(fit)
        
        b1_hat <- coef_hat[2]
        b2_hat <- coef_hat[3]
        
        # ----------------------
        # Residuals
        # ----------------------
        residuals <- y - (coef_hat[1] + b1_hat * t + b2_hat * t^2)
        
        # ----------------------
        # Sparsity estimation
        # ----------------------
        f0_hat <- estimate_f0(residuals)
        
        # ----------------------
        # Covariance matrix
        # ----------------------
        Dinv <- get_Dinv(T)
        Sigma <- (tau * (1 - tau) / f0_hat^2) * Dinv %*% H3_inv %*% Dinv
        
        se_beta1 <- sqrt(Sigma[2,2])
        se_beta2 <- sqrt(Sigma[3,3])
        
        # ----------------------
        # Confidence intervals
        # ----------------------
        
        # ---- beta1 ----
        for (j in seq_along(alpha_beta1)) {
          alpha <- alpha_beta1[j]
          
          margin1 <- 1.96 * se_beta1 * T^(1.5 - alpha)
          
          cover_beta1[sim, j] <- as.numeric(
            beta1 >= b1_hat - margin1 & beta1 <= b1_hat + margin1
          )
        }
        
        # ---- beta2 ----
        for (j in seq_along(alpha_beta2)) {
          alpha <- alpha_beta2[j]
          
          margin2 <- 1.96 * se_beta2 * T^(2.5 - alpha)
          
          cover_beta2[sim, j] <- as.numeric(
            beta2 >= b2_hat - margin2 & beta2 <= b2_hat + margin2
          )
        }
      }
      
      # ----------------------
      # Store results
      # ----------------------
      
      # beta1
      for (j in seq_along(alpha_beta1)) {
        results <- rbind(results, data.frame(
          Tau = tau,
          Noise = noise_type,
          T = T,
          Alpha = alpha_beta1[j],
          Beta = "beta1",
          Coverage = mean(cover_beta1[,j])
        ))
      }
      
      # beta2
      for (j in seq_along(alpha_beta2)) {
        results <- rbind(results, data.frame(
          Tau = tau,
          Noise = noise_type,
          T = T,
          Alpha = alpha_beta2[j],
          Beta = "beta2",
          Coverage = mean(cover_beta2[,j])
        ))
      }
    }
  }
}

# ------------------------------
# Save results
# ------------------------------
write.csv(results, "coverage_polynomial_section35_corrected.csv", row.names = FALSE)

cat("Simulation completed.\n")

# ------------------------------
# Plotting: beta1 (aligned with original layout)
# ------------------------------
setEPS()
postscript("coverage_beta1.eps",
           width = 9, height = 8,
           family = "Helvetica")

par(mfrow = c(length(tau_values), length(noise_types)),
    mar = c(2, 2, 2, 1),
    oma = c(4, 4, 3, 1),
    cex = 0.75)

for (tau in tau_values) {
  for (noise in noise_types) {
    
    data_sub <- subset(results,
                       Tau == tau & Noise == noise & Beta == "beta1")
    
    plot(
      x = data_sub$T[data_sub$Alpha == 1.5],
      y = data_sub$Coverage[data_sub$Alpha == 1.5],
      type = "b", pch = 19, col = "blue", lty = 1,
      xlab = "", ylab = "",
      main = bquote(.(noise) * ", " * tau == .(tau)),
      ylim = c(0.7, 1.001),
      log = "x"
    )
    
    grid(col = "gray", lty = "dotted")
    
    line_types <- c(2, 3, 4)
    point_types <- c(17, 18, 15)
    
    for (i in 2:length(alpha_beta1)) {
      alpha <- alpha_beta1[i]
      
      lines(
        x = data_sub$T[data_sub$Alpha == alpha],
        y = data_sub$Coverage[data_sub$Alpha == alpha],
        type = "b",
        pch = point_types[i - 1],
        col = "red",
        lty = line_types[i - 1]
      )
    }
    
    abline(h = 0.95, col = "black", lty = 2)
    
    legend(
      "bottomright",
      legend = c(expression(alpha == 1.5),
                 expression(alpha == 1.4),
                 expression(alpha == 1.3),
                 expression(alpha == 1.2)),
      col = c("blue", rep("red", 3)),
      lty = c(1, line_types),
      pch = c(19, point_types),
      cex = 0.6,
      bg = "white"
    )
  }
}

mtext("Sample Size (T)", side = 1, outer = TRUE, line = 2.5)
mtext("Empirical Coverage Probability", side = 2, outer = TRUE, line = 2.5)

dev.off()



# ------------------------------
# Plotting: beta2 (aligned with original layout)
# ------------------------------
setEPS()
postscript("coverage_beta2.eps",
           width = 9, height = 8,
           family = "Helvetica")

par(mfrow = c(length(tau_values), length(noise_types)),
    mar = c(2, 2, 2, 1),
    oma = c(4, 4, 3, 1),
    cex = 0.75)

for (tau in tau_values) {
  for (noise in noise_types) {
    
    data_sub <- subset(results,
                       Tau == tau & Noise == noise & Beta == "beta2")
    
    plot(
      x = data_sub$T[data_sub$Alpha == 2.5],
      y = data_sub$Coverage[data_sub$Alpha == 2.5],
      type = "b", pch = 19, col = "blue", lty = 1,
      xlab = "", ylab = "",
      main = bquote(.(noise) * ", " * tau == .(tau)),
      ylim = c(0.7, 1.001),
      log = "x"
    )
    
    grid(col = "gray", lty = "dotted")
    
    line_types <- c(2, 3, 4)
    point_types <- c(17, 18, 15)
    
    for (i in 2:length(alpha_beta2)) {
      alpha <- alpha_beta2[i]
      
      lines(
        x = data_sub$T[data_sub$Alpha == alpha],
        y = data_sub$Coverage[data_sub$Alpha == alpha],
        type = "b",
        pch = point_types[i - 1],
        col = "red",
        lty = line_types[i - 1]
      )
    }
    
    abline(h = 0.95, col = "black", lty = 2)
    
    legend(
      "bottomright",
      legend = c(expression(alpha == 2.5),
                 expression(alpha == 2.4),
                 expression(alpha == 2.3),
                 expression(alpha == 2.2)),
      col = c("blue", rep("red", 3)),
      lty = c(1, line_types),
      pch = c(19, point_types),
      cex = 0.6,
      bg = "white"
    )
  }
}

mtext("Sample Size (T)", side = 1, outer = TRUE, line = 2.5)
mtext("Empirical Coverage Probability", side = 2, outer = TRUE, line = 2.5)

dev.off()