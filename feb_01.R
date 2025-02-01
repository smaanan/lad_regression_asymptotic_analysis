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

# Optionally, extract coefficients and compute bootstrap standard errors, etc.
beta_hat_z <- coef(lad_model_z)
beta0_z <- beta_hat_z[1]
beta1_z <- beta_hat_z[2]
beta2_z <- beta_hat_z[3]

# Compute y-axis limits based on observed and fitted values
ylim_vals <- range(c(log_z, fitted_log_z))

# ---------------------------
# Save LAD Fit on Log-Transformed z(t) Plot as PNG
# ---------------------------
png("LAD_fit_log_z.png", width = 800, height = 600, res = 120)
# Assume 'log_z' and 'fitted_log_z' are already defined and 'ylim_vals' computed as follows:
# ylim_vals <- range(c(log_z, fitted_log_z))
plot(weeks, log_z, type = "l", col = "blue", 
     main = "LAD Fit on Log-Transformed z(t)",
     xlab = "Week", ylab = "log(z(t))", ylim = ylim_vals)
lines(weeks, fitted_log_z, col = "red", lwd = 2)
legend("topright", legend = c("Observed log(z(t))", "LAD Fit"), 
       col = c("blue", "red"), lty = 1)
dev.off()
