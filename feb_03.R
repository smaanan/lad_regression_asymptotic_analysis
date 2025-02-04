# ------------------------------------------------------------
# Robust Analysis of Weekly Influenza Cases using LAD Regression
# ------------------------------------------------------------
library(quantreg)
library(readr)
library(dplyr)

# ------------------------------------------------------------
# Load and Prepare Weekly Influenza Data
# ------------------------------------------------------------
# Assuming flu_data is already loaded and contains 'A (H1N1)pdm09' counts
flu_weekly_global <- flu_data %>%
  group_by(`Year-week (ISO 8601 calendar)`) %>%
  summarise(total_H1N1 = sum(`A (H1N1)pdm09`, na.rm = TRUE)) %>%
  arrange(`Year-week (ISO 8601 calendar)`)

cases <- flu_weekly_global$total_H1N1
weeks <- 1:length(cases)

# Data quality check
if (any(cases <= 0)) stop("Data contains invalid non-positive values for log transformation")

# ------------------------------------------------------------
# LAD Polynomial Regression Model
# ------------------------------------------------------------
log_cases <- log(cases)
t <- weeks
t2 <- t^2

lad_model <- rq(log_cases ~ t + t2, tau = 0.5)
beta_hat <- coef(lad_model)
cat("LAD Coefficient Estimates:\n")
print(beta_hat)

# ------------------------------------------------------------
# Theoretical Asymptotic Variance Calculation
# ------------------------------------------------------------
# Hilbert matrix infrastructure

H_inv <- solve(hilbert(length(beta_hat)))


# Residual analysis
residuals <- log_cases - predict(lad_model)
f0 <- density(residuals, kernel = "gaussian", from = 0, to = 0)$y[1]
omega2 <- 1/(4*f0^2)

# Multiscale variance components
T_length <- length(cases)
scaling_factors <- c(T_length^(1/2), T_length^(3/2), T_length^(5/2))
Sigma_beta <- omega2 * diag(1/scaling_factors) %*% H_inv %*% diag(1/scaling_factors)

# ------------------------------------------------------------
# Delta Method Implementation
# ------------------------------------------------------------
# Parameter transformations
a <- exp(beta_hat[1] + beta_hat[2]^2/(4*beta_hat[3]))
l <- -beta_hat[2]/(2*beta_hat[3])
s2 <- -1/beta_hat[3]

# Gradient calculations
grad_a <- c(a, 
            a*beta_hat[2]/(2*beta_hat[3]), 
            -a*beta_hat[2]^2/(4*beta_hat[3]^2))

grad_l <- c(0,
            -1/(2*beta_hat[3]),
            beta_hat[2]/(2*beta_hat[3]^2))

grad_s2 <- c(0, 0, 1/beta_hat[3]^2)

# Variance propagation
var_a <- t(grad_a) %*% Sigma_beta %*% grad_a
var_l <- t(grad_l) %*% Sigma_beta %*% grad_l
var_s2 <- t(grad_s2) %*% Sigma_beta %*% grad_s2

# Confidence intervals
ci_a <- a + c(-1.96, 1.96)*sqrt(c(var_a))
ci_l <- l + c(-1.96, 1.96)*sqrt(c(var_l))
ci_s2 <- s2 + c(-1.96, 1.96)*sqrt(c(var_s2))

# ------------------------------------------------------------
# Model Validation Against Observed Data
# ------------------------------------------------------------
observed_max <- max(cases)
observed_peak_week <- which.max(cases)

cat("\nModel Validation Results:\n")
cat(sprintf("Observed maximum: %d cases at week %d\n", observed_max, observed_peak_week))
cat(sprintf("Modeled maximum (a): %.1f [%.1f, %.1f]\n", a, ci_a[1], ci_a[2]))
cat(sprintf("Modeled peak week (l): %.1f [%.1f, %.1f]\n", l, ci_l[1], ci_l[2]))
cat(sprintf("Coverage status: %s (magnitude), %s (timing)\n",
            ifelse(observed_max >= ci_a[1] & observed_max <= ci_a[2], "YES", "NO"),
            ifelse(observed_peak_week >= ci_l[1] & observed_peak_week <= ci_l[2], "YES", "NO")))

# ------------------------------------------------------------
# Noise-Specific Confidence Intervals
# ------------------------------------------------------------
compute_noise_specific_CIs <- function(f0) {
  omega2 <- 1/(4*f0^2)
  Sigma_beta <- omega2 * diag(1/scaling_factors) %*% H_inv %*% diag(1/scaling_factors)
  
  var_a <- t(grad_a) %*% Sigma_beta %*% grad_a
  var_l <- t(grad_l) %*% Sigma_beta %*% grad_l
  var_s2 <- t(grad_s2) %*% Sigma_beta %*% grad_s2
  
  list(
    a_ci = a + c(-1.96, 1.96)*sqrt(var_a),
    l_ci = l + c(-1.96, 1.96)*sqrt(var_l),
    s2_ci = s2 + c(-1.96, 1.96)*sqrt(var_s2)
  )
}

noise_types <- list(
  Laplace = list(f0 = 1/2),
  Gaussian = list(f0 = 1/sqrt(2*pi)),
  Cauchy = list(f0 = 1/pi)
)

cat("\nNoise-Adjusted Confidence Intervals:\n")
for (noise_name in names(noise_types)) {
  cis <- compute_noise_specific_CIs(noise_types[[noise_name]]$f0)
  cat(sprintf("\n%s Noise:\n", noise_name))
  cat(sprintf("a: [%.1f, %.1f]\n", cis$a_ci[1], cis$a_ci[2]))
  cat(sprintf("l: [%.1f, %.1f]\n", cis$l_ci[1], cis$l_ci[2]))
  cat(sprintf("s²: [%.1f, %.1f]\n", cis$s2_ci[1], cis$s2_ci[2]))
}

# ------------------------------------------------------------
# Diagnostic Visualization
# ------------------------------------------------------------
png("flu_analysis_results.png", width = 1200, height = 800, res = 150)
par(mfrow = c(2,2))

# Raw data and fit
plot(weeks, cases, type = "l", col = "blue", 
     main = "Weekly H1N1 Cases with LAD Fit",
     xlab = "Week", ylab = "Case Count")
lines(weeks, exp(predict(lad_model)), col = "red", lwd = 2)
legend("topright", legend = c("Observed", "LAD Fit"), 
       col = c("blue", "red"), lty = 1)

# Residual diagnostics
plot(residuals, main = "Residual Analysis", 
     ylab = "Residuals", pch = 20, col = "darkgray")
abline(h = 0, col = "red", lty = 2)

# Parameter uncertainty
barplot(c(a, l, s2), names.arg = c("Height (a)", "Location (l)", "Scale (s²)"),
        main = "Parameter Estimates with 95% CIs", ylim = c(0, max(ci_a, ci_l, ci_s2)*1.1))
arrows(0.7, ci_a[1], 0.7, ci_a[2], angle = 90, code = 3, length = 0.1)
arrows(1.9, ci_l[1], 1.9, ci_l[2], angle = 90, code = 3, length = 0.1)
arrows(3.1, ci_s2[1], 3.1, ci_s2[2], angle = 90, code = 3, length = 0.1)

# Noise comparison
plot(1, type = "n", xlim = c(0.5, 3.5), ylim = range(c(ci_a, ci_l, ci_s2)),
     main = "Parameter Uncertainty by Noise Type", xaxt = "n",
     xlab = "", ylab = "95% CI Range")
axis(1, at = 1:3, labels = c("Height (a)", "Location (l)", "Scale (s²)"))
for (i in seq_along(noise_types)) {
  cis <- compute_noise_specific_CIs(noise_types[[i]]$f0)
  segments(1 + (i-1)*0.2, cis$a_ci[1], 1 + (i-1)*0.2, cis$a_ci[2], col = i, lwd = 2)
  segments(2 + (i-1)*0.2, cis$l_ci[1], 2 + (i-1)*0.2, cis$l_ci[2], col = i, lwd = 2)
  segments(3 + (i-1)*0.2, cis$s2_ci[1], 3 + (i-1)*0.2, cis$s2_ci[2], col = i, lwd = 2)
}
legend("topright", legend = names(noise_types), col = 1:3, lwd = 2)

dev.off()


# ------------------------------------------------------------
# Plot with Confidence Intervals for Predicted Values
# ------------------------------------------------------------

# Compute predicted values and their standard errors
predicted_log <- predict(lad_model)
grad_pred <- cbind(1, t, t2)  # Gradient of the linear predictor
var_pred <- diag(grad_pred %*% Sigma_beta %*% t(grad_pred))
se_pred <- sqrt(var_pred)

# Compute confidence intervals for the predicted values
ci_pred_lower <- predicted_log - 1.96 * se_pred
ci_pred_upper <- predicted_log + 1.96 * se_pred

# Back-transform to original scale
predicted <- exp(predicted_log)
ci_lower <- exp(ci_pred_lower)
ci_upper <- exp(ci_pred_upper)

png("plot_with_ci.png", width = 600, height = 400, res = 120)
# Plot observed data, fitted curve, and confidence bands
plot(weeks, cases, type = "l", col = "blue", 
     main = "Weekly Flu vs LAD Fit and 95% CI",
     xlab = "Week", ylab = "Case Count", ylim = range(c(cases, ci_upper)))
lines(weeks, predicted, col = "red", lwd = 2)
polygon(c(weeks, rev(weeks)), c(ci_lower, rev(ci_upper)), 
        col = rgb(1, 0, 0, 0.2), border = NA)
legend("topright", legend = c("Observed", "LAD Fit", "95% CI"), 
       col = c("blue", "red", rgb(1, 0, 0, 0.2)), lty = c(1, 1, 1), lwd = c(1, 2, 10))
dev.off()

