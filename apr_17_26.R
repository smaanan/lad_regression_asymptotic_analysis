# ==============================
# Quantile Regression Simulation
# Correct asymptotic variance
# + Skew-Normal distribution
# ==============================

# Required libraries
library(quantreg)
library(sn)   # For skew-normal

# Reproducibility
set.seed(123)

# ------------------------------
# Noise generator
# ------------------------------
generate_noise <- function(n, scale = 1, type = "Laplace") {
  switch(type,
         "Laplace" = rexp(n, rate = 1 / scale) - rexp(n, rate = 1 / scale),
         "Gaussian" = rnorm(n, mean = 0, sd = scale),
         "Cauchy" = rcauchy(n, location = 0, scale = scale),
         "SkewNormal" = rsn(n, xi = 0, omega = scale, alpha = 5),  # skewed
         stop("Unsupported noise type"))
}

# ------------------------------
# True quantile of noise
# ------------------------------
true_noise_quantile <- function(tau, type = "Laplace", scale = 1) {
  switch(type,
         "Laplace" = {
           if (tau < 0.5) {
             scale * log(2 * tau)
           } else {
             -scale * log(2 * (1 - tau))
           }
         },
         "Gaussian" = qnorm(tau, mean = 0, sd = scale),
         "Cauchy" = qcauchy(tau, location = 0, scale = scale),
         "SkewNormal" = qsn(tau, xi = 0, omega = scale, alpha = 5),
         stop("Unsupported noise type"))
}

# ------------------------------
# Density at τ-quantile
# ------------------------------
density_at_quantile <- function(tau, type = "Laplace", scale = 1) {
  q <- true_noise_quantile(tau, type, scale)
  
  switch(type,
         "Laplace" = 0.5 / scale * exp(-abs(q) / scale),
         "Gaussian" = dnorm(q, mean = 0, sd = scale),
         "Cauchy" = dcauchy(q, location = 0, scale = scale),
         "SkewNormal" = dsn(q, xi = 0, omega = scale, alpha = 5),
         stop("Unsupported noise type"))
}

# ------------------------------
# Correct asymptotic sigma
# ------------------------------
true_sigma_tau <- function(tau, type = "Laplace", scale = 1) {
  fq <- density_at_quantile(tau, type, scale)
  sqrt(tau * (1 - tau)) / fq
}

# ------------------------------
# Data generation
# ------------------------------
generate_data_model1 <- function(T, beta0, noise) {
  data.frame(y = beta0 + noise[1:T])
}

# ------------------------------
# Quantile estimator
# ------------------------------
compute_beta_hat_tau <- function(data, tau) {
  as.numeric(quantile(data$y, probs = tau, type = 7))
}

# ------------------------------
# Confidence intervals
# ------------------------------
compute_confidence_intervals <- function(beta_hat, T, sigma, alpha_values) {
  intervals <- lapply(alpha_values, function(alpha) {
    margin <- 1.96 * sigma / T^alpha
    c(lower = beta_hat - margin, upper = beta_hat + margin)
  })
  names(intervals) <- paste0("alpha_", alpha_values)
  intervals
}

# ------------------------------
# Experiment parameters
# ------------------------------
beta0 <- 2
alpha_values <- c(0.5, 0.4, 0.3, 0.2)
tau_values <- c(0.25, 0.5, 0.75)

# Added SkewNormal
noise_types <- c("Laplace", "Gaussian", "Cauchy", "SkewNormal")

T_values <- c(100, 500, 1000, 5000, 10000, 50000, 100000, 500000)
num_simulations <- 1000

# ------------------------------
# Storage
# ------------------------------
results <- data.frame()

# ------------------------------
# Simulation
# ------------------------------
cat("Starting simulations...\n")

for (tau in tau_values) {
  
  cat("Processing tau =", tau, "\n")
  
  for (noise_type in noise_types) {
    
    cat("  Noise type:", noise_type, "\n")
    
    # TRUE sigma
    sigma_true <- true_sigma_tau(tau, type = noise_type, scale = 1)
    
    # TRUE quantile of model
    true_q <- beta0 + true_noise_quantile(tau, type = noise_type, scale = 1)
    
    for (T in T_values) {
      
      coverage <- sapply(alpha_values, function(alpha) {
        
        covered <- replicate(num_simulations, {
          
          noise <- generate_noise(T, scale = 1, type = noise_type)
          data <- generate_data_model1(T, beta0, noise)
          
          beta_hat <- compute_beta_hat_tau(data, tau)
          
          interval <- compute_confidence_intervals(
            beta_hat, T, sigma_true, c(alpha)
          )[[1]]
          
          true_q >= interval["lower"] && true_q <= interval["upper"]
        })
        
        mean(covered)
      })
      
      results <- rbind(results, data.frame(
        Tau = tau,
        Noise_Type = noise_type,
        T = T,
        Alpha = alpha_values,
        Coverage = coverage
      ))
    }
  }
}

# ------------------------------
# Plotting
# ------------------------------
setEPS()
postscript("coverage_experiment_multi_tau_skewnormal.eps",
           width = 9, height = 8)

# png("coverage_experiment_multi_tau_skewnormal.png",
#     width = 2100, height = 1800, res = 300)

# Layout and margins
par(mfrow = c(length(tau_values), length(noise_types)),
    mar = c(2, 2, 2, 1),     # tighter inner margins
    oma = c(4, 4, 3, 1),     # outer margins for shared labels
    cex = 0.75)

for (tau in tau_values) {
  
  for (noise_type in noise_types) {
    
    noise_data <- subset(results,
                         Noise_Type == noise_type & Tau == tau)
    
    plot(
      x = noise_data$T[noise_data$Alpha == 0.5],
      y = noise_data$Coverage[noise_data$Alpha == 0.5],
      type = "b", pch = 19, col = "blue", lty = 1,
      xlab = "",
      ylab = "",
      main = bquote(.(noise_type) * ", " * tau == .(tau)),
      ylim = c(0.7, 1.001),
      log = "x"
    )
    
    grid(col = "gray", lty = "dotted", lwd = 0.8)
    
    line_types <- c(2, 3, 4)
    point_types <- c(17, 18, 15)
    
    for (i in 2:length(alpha_values)) {
      lines(
        x = noise_data$T[noise_data$Alpha == alpha_values[i]],
        y = noise_data$Coverage[noise_data$Alpha == alpha_values[i]],
        type = "b",
        pch = point_types[i - 1],
        col = "red",
        lty = line_types[i - 1]
      )
    }
    
    abline(h = 0.95, col = "black", lty = 2)
    
    legend(
      "bottomright",
      legend = c(expression(alpha == 0.5),
                 expression(alpha == 0.4),
                 expression(alpha == 0.3),
                 expression(alpha == 0.2)),
      col = c("blue", rep("red", 3)),
      lty = c(1, line_types),
      pch = c(19, point_types),
      bg = "white",
      cex = 0.8
    )
  }
}

# Global axis labels
mtext("Sample Size (T)", side = 1, outer = TRUE, line = 2)
mtext("Empirical Coverage Probability", side = 2, outer = TRUE, line = 2)


dev.off()

cat("Simulation and plotting completed.\n")
