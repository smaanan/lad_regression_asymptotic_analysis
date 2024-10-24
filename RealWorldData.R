library(quantreg)

# Set seed for reproducibility
set.seed(123)

# Fit the different models
fit_poly1 <- rq(Anomaly ~ poly(Year, 1), data = TempAnom)  # Linear (t)
fit_poly2 <- rq(Anomaly ~ poly(Year, 2), data = TempAnom)  # Quadratic (t^2)
fit_poly3 <- rq(Anomaly ~ poly(Year, 3), data = TempAnom)  # Cubic (t^3)
fit_gamma <- rq(Anomaly ~ I(Year^(1/2)), data = TempAnom)  # Gamma (1, t^(1/2))

# Plot all the models along with observed data
png("TempAnom_all_models.png", width = 800, height = 600, res = 120)
plot(TempAnom$Year, TempAnom$Anomaly, type = "l", main = "Yearly Global Temperature Anomaly", 
     xlab = "Year", ylab = "Temperature Anomaly", lwd = 2, lty=4, col = "gray")

# Add lines for each model
lines(TempAnom$Year, predict(fit_gamma, newdata = data.frame(Year=TempAnom$Year)), col = "green", lwd = 2, lty = 4)
lines(TempAnom$Year, predict(fit_poly1, newdata = data.frame(Year=TempAnom$Year)), col = "red", lwd = 2, lty = 4)
lines(TempAnom$Year, predict(fit_poly2, newdata = data.frame(Year=TempAnom$Year)), col = "blue", lwd = 2, lty = 4)
lines(TempAnom$Year, predict(fit_poly3, newdata = data.frame(Year=TempAnom$Year)), col = "black", lwd = 2, lty = 4)
grid()
# Add legend with full model expressions
legend("topleft", legend = c(expression(paste(beta[0], " + ", beta[1], " ", t^{1/2})),
                             expression(paste(beta[0], " + ", beta[1], " ", t)),
                             expression(paste(beta[0], " + ", beta[1], " ", t, " + ", beta[2], " ", t^2)),
                             expression(paste(beta[0], " + ", beta[1], " ", t, " + ", beta[2], " ", t^2, " + ", beta[3], " ", t^3))),
       col = c("green", "red", "blue", "black"), lwd = 2, lty = 4)

dev.off()

# Compare models using AIC
aic_poly1 <- AIC.rq(fit_poly1)
aic_poly2 <- AIC.rq(fit_poly2)
aic_poly3 <- AIC.rq(fit_poly3)
aic_gamma <- AIC.rq(fit_gamma)

# Display AIC values for comparison
aic_results <- data.frame(
  Model = c("Gamma (t^(1/2))", "Linear (t)", "Quadratic (t^2)", "Cubic (t^3)"),
  AIC = c(aic_gamma, aic_poly1, aic_poly2, aic_poly3)
)

print(aic_results)

# Find the model with the lowest AIC
best_model <- aic_results[which.min(aic_results$AIC), ]
print(paste("The best model is:", best_model$Model, "with AIC:", best_model$AIC))
