library(quantreg)

# Set seed for reproducibility
set.seed(123)

# Fit the different models
fit_poly0 <- rq(Anomaly ~ 1, data = TempAnom)  # Constant (t^0)
fit_poly1 <- rq(Anomaly ~ poly(Year, 1), data = TempAnom)  # Linear (t)
fit_poly2 <- rq(Anomaly ~ poly(Year, 2), data = TempAnom)  # Quadratic (t^2)
fit_poly3 <- rq(Anomaly ~ poly(Year, 3), data = TempAnom)  # Cubic (t^3)
fit_poly4 <- rq(Anomaly ~ poly(Year, 4), data = TempAnom)  # 4th-order polynomial (t^4)
fit_gamma <- rq(Anomaly ~ I(Year^(1/2)), data = TempAnom)  # Gamma (t^(1/2))

# Calculate the sum of absolute residuals (m_k) for each model
m_0 <- sum(abs(TempAnom$Anomaly - predict(fit_poly0, newdata = TempAnom)))
m_1 <- sum(abs(TempAnom$Anomaly - predict(fit_poly1, newdata = TempAnom)))
m_2 <- sum(abs(TempAnom$Anomaly - predict(fit_poly2, newdata = TempAnom)))
m_3 <- sum(abs(TempAnom$Anomaly - predict(fit_poly3, newdata = TempAnom)))
m_4 <- sum(abs(TempAnom$Anomaly - predict(fit_poly4, newdata = TempAnom)))

# Create a data frame to store the results for m_k
residuals_results <- data.frame(
  Model = c("Constant (t^0)", "Linear (t)", "Quadratic (t^2)", "Cubic (t^3)", "4th-order (t^4)"),
  m_k = c(m_0, m_1, m_2, m_3, m_4)
)

# Print the results for m_k
print(residuals_results)

# Plot all the models along with observed data
png("TempAnom_all_models_with_poly4.png", width = 800, height = 600, res = 120)
plot(TempAnom$Year, TempAnom$Anomaly, type = "l", main = "Yearly Global Temperature Anomaly", 
     xlab = "Year", ylab = "Temperature Anomaly", lwd = 2, lty = 4, col = "gray")

# Add lines for each model
lines(TempAnom$Year, predict(fit_gamma, newdata = TempAnom), col = "green", lwd = 2, lty = 4)
lines(TempAnom$Year, predict(fit_poly1, newdata = TempAnom), col = "red", lwd = 2, lty = 4)
lines(TempAnom$Year, predict(fit_poly2, newdata = TempAnom), col = "blue", lwd = 2, lty = 4)
lines(TempAnom$Year, predict(fit_poly3, newdata = TempAnom), col = "black", lwd = 2, lty = 4)
lines(TempAnom$Year, predict(fit_poly4, newdata = TempAnom), col = "purple", lwd = 2, lty = 4)

grid()

# Add legend with full model expressions
legend("topleft", legend = c(expression(paste(beta[0], " + ", beta[1], " ", t^{1/2})),
                             expression(paste(beta[0], " + ", beta[1], " ", t)),
                             expression(paste(beta[0], " + ", beta[1], " ", t, " + ", beta[2], " ", t^2)),
                             expression(paste(beta[0], " + ", beta[1], " ", t, " + ", beta[2], " ", t^2, " + ", beta[3], " ", t^3)),
                             expression(paste(beta[0], " + ", beta[1], " ", t, " + ", beta[2], " ", t^2, " + ", beta[3], " ", t^3, " + ", beta[4], " ", t^4))),
       col = c("green", "red", "blue", "black", "purple"), lwd = 2, lty = 4)

dev.off()

# Print sum of absolute residuals for comparison
print("Sum of Absolute Residuals (m_k) for each model:")
print(residuals_results)

# Line plot of the sum of absolute residuals (m_k) for each model using base R
png("Residuals_comparison_line_plot.png", width = 800, height = 600, res = 120)
plot(residuals_results$m_k, type = "o", pch = 19, col = "blue", xaxt = "n", 
     main = "Sum of Absolute Residuals for Each Model", 
     xlab = "Model", ylab = "Sum of Absolute Residuals (m_k)")

# Add x-axis labels manually
axis(1, at = 1:5, labels = expression(t^0, t^1, t^2, t^3, t^4))

grid()
dev.off()



# Compare models using AIC
aic_poly0 <- AIC.rq(fit_poly0)
aic_poly1 <- AIC.rq(fit_poly1)
aic_poly2 <- AIC.rq(fit_poly2)
aic_poly3 <- AIC.rq(fit_poly3)
aic_poly4 <- AIC.rq(fit_poly4)
aic_gamma <- AIC.rq(fit_gamma)

# Display AIC values for comparison
aic_results <- data.frame(
  Model = c("Gamma (t^(1/2))", "Linear (t)", "Quadratic (t^2)", "Cubic (t^3)", "4th-order (t^4)"),
  AIC = c(aic_gamma, aic_poly1, aic_poly2, aic_poly3, aic_poly4)
)

print(aic_results)



# Manually calculate BIC for each model
calculate_bic <- function(fit, n) {
  k <- length(coef(fit))  # Number of parameters
  logLik <- -sum(abs(residuals(fit)))  # Negative of the sum of absolute residuals (approximates log-likelihood)
  bic <- -2 * logLik + k * log(n)
  return(bic)
}

calculate_bic <- function(fit, n) {
  k <- length(coef(fit))  # Number of parameters
  residuals_abs <- abs(residuals(fit))
  b <- median(residuals_abs)  # Estimation of the scale parameter for Laplace
  logLik <- -sum(residuals_abs / b) - n * log(2 * b)  # Adjusted log-likelihood
  bic <- -2 * logLik + k * log(n)
  return(bic)
}

# Number of observations
n <- nrow(TempAnom)

# Calculate BIC for each model
bic_poly0 <- calculate_bic(fit_poly0, n)
bic_poly1 <- calculate_bic(fit_poly1, n)
bic_poly2 <- calculate_bic(fit_poly2, n)
bic_poly3 <- calculate_bic(fit_poly3, n)
bic_poly4 <- calculate_bic(fit_poly4, n)
bic_gamma <- calculate_bic(fit_gamma, n)

# Display AIC and BIC values for comparison
comparison_results <- data.frame(
  Model = c("Gamma (t^(1/2))", "Linear (t)", "Quadratic (t^2)", "Cubic (t^3)", "4th-order (t^4)"),
  AIC = c(aic_gamma, aic_poly1, aic_poly2, aic_poly3, aic_poly4),
  BIC = c(bic_gamma, bic_poly1, bic_poly2, bic_poly3, bic_poly4)
)

print(comparison_results)
