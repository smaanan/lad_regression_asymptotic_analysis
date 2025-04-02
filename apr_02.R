# ------------------------------------------------------------
# Revised Code: Noise-Specific Confidence Intervals
# ------------------------------------------------------------
library(quantreg)
library(dplyr)
library(pracma)

# ---- Data Preparation (Unchanged) ----
temp_data <- data.frame(
  Year = tempAnomaly$Year,
  Anomaly = tempAnomaly$Anomaly
) %>% 
  mutate(
    t = Year - min(Year) + 1,  # Time index starting at 1 (1850 = t=1)
    t_sq = t^2
  )

# ---- Median Regression (τ = 0.5) ----
lad_model <- rq(Anomaly ~ t + t_sq, tau = 0.5, data = temp_data, method = 'fn')
beta_hat <- coef(lad_model)

# ---- Theoretical Setup ----
T_length <- nrow(temp_data)
scaling_factors <- c(T_length^(1/2), T_length^(3/2), T_length^(5/2))
H_inv <- solve(hilbert(3))  # For intercept + t + t²

# Noise-specific densities at median (F^{-1}(0.5))
noise_types <- list(
  Laplace = list(
    f0 = 1/2,  # Laplace density at median (0)
    label = "Laplace"
  ),
  Gaussian = list(
    f0 = dnorm(0),  # Gaussian density at median (0)
    label = "Gaussian"
  ),
  Cauchy = list(
    f0 = dcauchy(0),  # Cauchy density at median (0)
    label = "Cauchy"
  )
)

# ---- Compute CIs for Each Noise Type ----
results <- lapply(noise_types, function(noise) {
  # Asymptotic variance adjustment
  omega2 <- 1 / (4 * noise$f0^2)
  Sigma_beta <- omega2 * diag(1/scaling_factors) %*% H_inv %*% diag(1/scaling_factors)
  
  # Standard errors and CIs
  se <- sqrt(diag(Sigma_beta))
  data.frame(
    Parameter = c("Intercept", "t", "t²"),
    Estimate = beta_hat,
    CI_Lower = beta_hat - 1.96 * se,
    CI_Upper = beta_hat + 1.96 * se,
    Noise = noise$label
  )
}) %>% bind_rows()

# ---- Print Results ----
cat("Noise-Specific Confidence Intervals:\n")
print(results, row.names = FALSE)

# ------------------------------------------------------------
# Base R Plot with Confidence Lines
# ------------------------------------------------------------

png("temperature_anomaly.png", width = 900, height = 600, res = 120)

# Scatter plot of observations
plot(temp_data$Year, temp_data$Anomaly,
     main = "Global Temperature Anomalies (1850-2025)\nLAD Fit with 95% Confidence Lines",
     xlab = "Year", ylab = "Temperature Anomaly (°C)",
     pch = 19, col = "grey60", cex = 0.7,
     ylim = range(temp_data$Anomaly) * 1)


# Generate predictions across full time range
pred_years <- seq(min(temp_data$Year), max(temp_data$Year))
pred_t <- pred_years - min(temp_data$Year) + 1
X_pred <- cbind(1, pred_t, pred_t^2)  # Model matrix for predictions

# Define line styles
line_styles <- c(Laplace = "dashed", 
                 Gaussian = "dotted", 
                 Cauchy = "dotdash")
line_colors <- c(Laplace = "blue", 
                 Gaussian = "darkgreen", 
                 Cauchy = "red")

# Plot confidence lines for each noise type
for(noise_name in names(noise_types)) {
  # Get noise-specific covariance matrix
  noise <- noise_types[[noise_name]]
  omega2 <- 1/(4 * noise$f0^2)
  Sigma_beta <- omega2 * diag(1/scaling_factors) %*% H_inv %*% diag(1/scaling_factors)
  
  # Calculate prediction variance
  pred_var <- diag(X_pred %*% Sigma_beta %*% t(X_pred))
  pred_se <- sqrt(pred_var)
  
  # Confidence limits
  y_fit <- X_pred %*% beta_hat
  y_lower <- y_fit - 1.96 * pred_se
  y_upper <- y_fit + 1.96 * pred_se
  
  # Plot upper and lower bounds
  lines(pred_years, y_lower, 
        col = line_colors[noise_name], lty = line_styles[noise_name], lwd = 1.5)
  lines(pred_years, y_upper, 
        col = line_colors[noise_name], lty = line_styles[noise_name], lwd = 1.5)
}

# Add LAD fit line
lines(pred_years, X_pred %*% beta_hat,
      col = "darkorange", lwd = 2.5)

grid()

# Add legend
legend("topleft", 
       legend = c("Observations", "Median fit", 
                  "Laplace c.i.", "Gaussian c.i.", "Cauchy c.i."),
       col = c("grey60", "darkorange", line_colors),
       pch = c(19, NA, NA, NA, NA),
       lty = c(NA, 1, 2, 3, 4),
       lwd = c(NA, 2.5, rep(1.5, 3)),
       pt.cex = c(0.7, NA, NA, NA, NA),
       bg = "white", ncol = 1, bty = "o")

dev.off()
