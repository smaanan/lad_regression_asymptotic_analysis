# ------------------------------------------------------------
# Process Weekly Flu Data and Compute z(t)
# ------------------------------------------------------------
# Assume flu_weekly_global$total_H1N1 contains the weekly flu cases
cases <- flu_weekly_global$total_H1N1
weeks <- 1:length(cases)

# Ensure all cases are positive for the transformation
if (any(cases <= 0)) {
  stop("The data contains zero or negative values, which are invalid for this transformation.")
}

# Compute z(t) as the ratio of y(t) to the maximum y(s) for s <= t
z <- cases / cummax(cases)

# Plot the transformed series
plot(weeks, z, type = "l", col = "blue",
     main = "Transformed Flu Data: z(t) = y(t)/max(y(s): s ≤ t)",
     xlab = "Week", ylab = "z(t)")

# ------------------------------------------------------------
# Apply LAD Regression to the Transformed Data
# ------------------------------------------------------------
# Log-transform z(t) (since z(t) is in (0,1], the log will be negative)
log_z <- log(z)

# Create polynomial regressors (t and t^2)
t <- weeks
t2 <- t^2

# Fit the LAD model on the log-transformed z(t)
lad_model_z <- rq(log_z ~ t + t2, tau = 0.5)
print(summary(lad_model_z))

# Extract coefficients for the z(t) model
beta_hat_z <- coef(lad_model_z)
beta0_z <- beta_hat_z[1]
beta1_z <- beta_hat_z[2]
beta2_z <- beta_hat_z[3]

# Compute bootstrap standard errors for the z(t) model
lad_summary_z <- summary(lad_model_z, se = "boot", R = 1000)
beta_hat_z <- lad_summary_z$coefficients[, 1]
std_errors_z <- lad_summary_z$coefficients[, 2]

# Compute 95% confidence intervals for the LAD coefficients (for z(t) model)
ci_z_lower <- beta_hat_z - 1.96 * std_errors_z
ci_z_upper <- beta_hat_z + 1.96 * std_errors_z
ci_z <- cbind(ci_z_lower, ci_z_upper)

# Back-transform to original parameters for z(t):
#   a_z = exp(beta0_z + beta1_z^2/(4*beta2_z))
#   l_z = -beta1_z/(2*beta2_z)
#   s2_z = -1/beta2_z
a_hat_z <- exp(beta_hat_z[1] + (beta_hat_z[2]^2) / (4 * beta_hat_z[3]))
l_hat_z <- -beta_hat_z[2] / (2 * beta_hat_z[3])
s2_hat_z <- -1 / beta_hat_z[3]

# Compute confidence intervals for a, l, and s^2 using the z(t) model
a_ci_lower_z <- exp(ci_z_lower[1] + (ci_z_lower[2]^2) / (4 * ci_z_lower[3]))
a_ci_upper_z <- exp(ci_z_upper[1] + (ci_z_upper[2]^2) / (4 * ci_z_upper[3]))
l_ci_lower_z <- -ci_z_upper[2] / (2 * ci_z_upper[3])
l_ci_upper_z <- -ci_z_lower[2] / (2 * ci_z_lower[3])
s2_ci_lower_z <- -1 / ci_z_upper[3]
s2_ci_upper_z <- -1 / ci_z_lower[3]

# Print the results for the z(t) model
cat("Transformed Flu Data Model Estimated Parameters and 95% Confidence Intervals:\n")
cat(sprintf("a: %.3f (95%% CI: [%.3f, %.3f])\n", a_hat_z, a_ci_lower_z, a_ci_upper_z))
cat(sprintf("l: %.3f (95%% CI: [%.3f, %.3f])\n", l_hat_z, l_ci_lower_z, l_ci_upper_z))
cat(sprintf("s^2: %.3f (95%% CI: [%.3f, %.3f])\n", s2_hat_z, s2_ci_lower_z, s2_ci_upper_z))

# Compute fitted values for the LAD model on log(z)
fitted_log_z <- beta_hat_z[1] + beta_hat_z[2] * t + beta_hat_z[3] * t2
ylim_vals <- range(c(log_z, fitted_log_z))

# ---------------------------
# Save LAD Fit on Log-Transformed z(t) Plot as PNG
# ---------------------------
png("LAD_fit_log_z.png", width = 800, height = 600, res = 120)
plot(weeks, log_z, type = "l", col = "blue", 
     main = "LAD Fit on Log-Transformed z(t)",
     xlab = "Week", ylab = "log(z(t))", ylim = ylim_vals)
lines(weeks, fitted_log_z, col = "red", lwd = 2)
legend("topright", legend = c("Observed log(z(t))", "LAD Fit"), 
       col = c("blue", "red"), lty = 1)
dev.off()
