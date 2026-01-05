# =====================================================================
# Global Temperature Trend Analysis (Median Quantile, τ = 0.5)
# Experiments:
#   1. Noise-specific confidence intervals (Laplace, Gaussian, Cauchy)
#   2. Kernel-based confidence intervals
# =====================================================================

library(quantreg)
library(dplyr)
library(pracma)
library(KernSmooth)

# ---------------------------------------------------------------------
# 0. Data preparation (shared by both experiments)
# ---------------------------------------------------------------------
temp_data <- data.frame(
  Year = tempAnomaly$Year,
  Anomaly = tempAnomaly$Anomaly
) %>% 
  mutate(
    t = Year - min(Year) + 1,
    t_sq = t^2
  )

T_length <- nrow(temp_data)
scaling_factors <- c(T_length^(1/2), T_length^(3/2), T_length^(5/2))
H_inv <- solve(hilbert(3))   # Asymptotic Hilbert inverse for {1, t, t^2}

# ---------------------------------------------------------------------
# 1. LAD estimation (shared)
# ---------------------------------------------------------------------
lad_model <- rq(Anomaly ~ t + t_sq, tau = 0.5, data = temp_data, method = "fn")
beta_hat <- coef(lad_model)

cat("\n===============================================================\n")
cat("             LAD ESTIMATION COMPLETE (τ = 0.5)\n")
cat("===============================================================\n")
print(beta_hat)

# =====================================================================
# Experiment 1 — Noise-specific confidence intervals
# =====================================================================

noise_types <- list(
  Laplace = list(f0 = 1/2,        label = "Laplace"),
  Gaussian = list(f0 = dnorm(0),  label = "Gaussian"),
  Cauchy = list(f0 = dcauchy(0),  label = "Cauchy")
)

noise_results <- lapply(noise_types, function(noise) {
  omega2 <- 1 / (4 * noise$f0^2)   # τ(1−τ)=0.25 for τ=0.5
  Sigma_beta <- omega2 * diag(1/scaling_factors) %*% H_inv %*% diag(1/scaling_factors)
  se <- sqrt(diag(Sigma_beta))
  
  data.frame(
    Parameter = c("Intercept", "t", "t^2"),
    Estimate = beta_hat,
    CI_Lower = beta_hat - 1.96*se,
    CI_Upper = beta_hat + 1.96*se,
    Noise = noise$label
  )
}) %>% bind_rows()

cat("\n===============================================================\n")
cat("    EXPERIMENT 1: Noise-specific Confidence Intervals\n")
cat("===============================================================\n")
print(noise_results, row.names = FALSE)

# --- Prediction grid (shared with experiment 2)
pred_years <- seq(min(temp_data$Year), max(temp_data$Year))
pred_t <- pred_years - min(temp_data$Year) + 1
X_pred <- cbind(1, pred_t, pred_t^2)

# --- Plot noise-specific CIs
png("temperature_anomaly_noise_specific.png", width = 900, height = 600, res = 120)

plot(temp_data$Year, temp_data$Anomaly,
     main = "Temperature Anomalies (1850–2025)\nLAD Fit with Noise-Specific CIs",
     xlab = "Year", ylab = "Temperature Anomaly (°C)",
     pch = 19, col = "grey60", cex = 0.7)

line_styles <- c(Laplace = "dashed", Gaussian = "dotted", Cauchy = "dotdash")
line_colors <- c(Laplace = "blue", Gaussian = "darkgreen", Cauchy = "red")

for (noise_name in names(noise_types)) {
  f0 <- noise_types[[noise_name]]$f0
  omega2 <- 1/(4 * f0^2)
  Sigma_beta <- omega2 * diag(1/scaling_factors) %*% H_inv %*% diag(1/scaling_factors)
  
  pred_se <- sqrt(diag(X_pred %*% Sigma_beta %*% t(X_pred)))
  y_fit <- X_pred %*% beta_hat
  
  lines(pred_years, y_fit - 1.96*pred_se, col = line_colors[noise_name],
        lty = line_styles[noise_name], lwd = 1.5)
  lines(pred_years, y_fit + 1.96*pred_se, col = line_colors[noise_name],
        lty = line_styles[noise_name], lwd = 1.5)
}

# LAD fit
lines(pred_years, X_pred %*% beta_hat, col = "darkorange", lwd = 2.5)

legend("topleft", 
       legend = c("Observations", "Median fit", 
                  "Laplace", "Gaussian", "Cauchy"),
       col = c("grey60", "darkorange", line_colors),
       pch = c(19, NA, NA, NA, NA),
       lty = c(NA, 1, 2, 3, 4),
       lwd = c(NA, 2.5, rep(1.5, 3)))

dev.off()

# =====================================================================
# Experiment 2 — Kernel-based sparsity estimation
# =====================================================================

residuals <- resid(lad_model)
h <- bw.SJ(residuals)
kde <- bkde(residuals, bandwidth = h)
f0_est <- approx(kde$x, kde$y, xout = 0)$y

omega2_kernel <- 1/(4 * f0_est^2)
Sigma_kernel <- omega2_kernel * diag(1/scaling_factors) %*% H_inv %*% diag(1/scaling_factors)
se_kernel <- sqrt(diag(Sigma_kernel))

kernel_results <- data.frame(
  Parameter = c("Intercept", "t", "t^2"),
  Estimate = beta_hat,
  CI_Lower = beta_hat - 1.96*se_kernel,
  CI_Upper = beta_hat + 1.96*se_kernel,
  Method = "Kernel"
)

cat("\n===============================================================\n")
cat("      EXPERIMENT 2: Kernel-based Confidence Intervals\n")
cat("===============================================================\n")
print(kernel_results, row.names = FALSE)

# --- Kernel CI plot
# png("temperature_anomaly_kernel.png", width = 900, height = 600, res = 120)
# 
# plot(temp_data$Year, temp_data$Anomaly,
#      main = "Temperature Anomalies (1850–2025)\nKernel-based 95% Confidence Band",
#      xlab = "Year", ylab = "Temperature Anomaly (°C)",
#      pch = 19, col = "grey60", cex = 0.7)
# 
# pred_se_kernel <- sqrt(diag(X_pred %*% Sigma_kernel %*% t(X_pred)))
# y_fit <- X_pred %*% beta_hat
# 
# polygon(c(pred_years, rev(pred_years)),
#         c(y_fit - 1.96*pred_se_kernel, rev(y_fit + 1.96*pred_se_kernel)),
#         col = rgb(0, 0, 1, 0.2), border = NA)
# 
# lines(pred_years, y_fit, col = "darkorange", lwd = 2.5)
# 
# legend("topleft", legend = c("Observations", "Median fit", "Kernel CI"),
#        col = c("grey60", "darkorange", rgb(0,0,1,0.2)),
#        pch = c(19, NA, 15), lty = c(NA, 1, NA))
# 
# dev.off()

# --- Kernel CI plot (EPS version with line CIs)
setEPS()
postscript("temperature_anomaly_kernel.eps", width = 7.5, height = 5)

plot(temp_data$Year, temp_data$Anomaly,
     main = "Temperature Anomalies (1850–2025)\n95% Confidence Interval",
     xlab = "Year", ylab = "Temperature Anomaly (Celsius)",
     pch = 19, col = "grey60", cex = 0.7)

grid()
# Compute upper/lower bands
pred_se_kernel <- sqrt(diag(X_pred %*% Sigma_kernel %*% t(X_pred)))
y_fit <- X_pred %*% beta_hat
y_lower <- y_fit - 1.96 * pred_se_kernel
y_upper <- y_fit + 1.96 * pred_se_kernel

# Confidence interval **lines instead of polygon**
lines(pred_years, y_lower, col = "blue", lwd = 1.5, lty = 2)
lines(pred_years, y_upper, col = "blue", lwd = 1.5, lty = 2)

# Fitted line
lines(pred_years, y_fit, col = "darkorange", lwd = 2.5)

legend("topleft",
       legend = c("Observations", "Median fit", "95% CI"),
       col = c("grey60", "darkorange", "blue"),
       pch = c(19, NA, NA),
       lty = c(NA, 1, 2),
       lwd = c(NA, 2.5, 1.5))

dev.off()

# Jan 5, 2026 : n_1 and n_2 code


# After running your temperature analysis
sigma_0 <- se_kernel[1] * sqrt(T_length)  # σ₀ = se * √n
# Or from the Hilbert structure:
sigma_0 <- sqrt((0.25/(f0_est^2)) * H_inv[1,1])
# 1.96*sigma_0 is what appears in your dominance equations
critical_value <- 1.96 * sigma_0

# Parameters
eta <- 0.01
delta1 <- 0.98  # since 1.96*sigma_0 > 1
delta2 <- 1.1  # since 1.96*sigma_0 > 1
CV <- 1.96 * sigma_0  # critical value

# Compute boundaries
n1 <- exp((1 - delta1)/eta * log(CV))
n2 <- exp((delta2 - 1)/eta * log(CV))

cat(sprintf("n1 = %.2f, n2 = %.2f\n", n1, n2))

# Additional diagnostic
sigma_0
f0_est