# Load necessary libraries
library(quantreg)  # For LAD regression with rq()
library(dplyr)     # For data manipulation

# Load your dataset (replace 'TempAnom.csv' with your actual file path if needed)
# TempAnom <- read.csv("TempAnom.csv")  # Uncomment and modify if loading from a file

# Fit polynomial models of orders 1 to 4
poly_models <- list(
  Poly_Order_1 = rq(Anomaly ~ poly(Year, 1), data = TempAnom),
  Poly_Order_2 = rq(Anomaly ~ poly(Year, 2), data = TempAnom),
  Poly_Order_3 = rq(Anomaly ~ poly(Year, 3), data = TempAnom),
  Poly_Order_4 = rq(Anomaly ~ poly(Year, 4), data = TempAnom)
)

# Fit the AR model with automatic order selection via AIC
ar_model <- ar(TempAnom$Anomaly, aic = TRUE)

# Prepare residuals data frame and align AR residuals correctly
residuals_df <- TempAnom %>%
  select(Year, Anomaly) %>%
  mutate(
    Poly_Res1 = residuals(poly_models[["Poly_Order_1"]]),
    Poly_Res2 = residuals(poly_models[["Poly_Order_2"]]),
    Poly_Res3 = residuals(poly_models[["Poly_Order_3"]]),
    Poly_Res4 = residuals(poly_models[["Poly_Order_4"]]),
    AR_Res = c(rep(NA, length(ar_model$ar)), ar_model$resid[1:(nrow(TempAnom) - length(ar_model$ar))])  # Offset AR residuals
  )

# Summarize residuals for comparison (MAE and Variance)
# summary_residuals <- residuals_df %>%
#   summarize(
#     Poly_Order_1_MAE = mean(abs(Poly_Res1), na.rm = TRUE),
#     Poly_Order_2_MAE = mean(abs(Poly_Res2), na.rm = TRUE),
#     Poly_Order_3_MAE = mean(abs(Poly_Res3), na.rm = TRUE),
#     Poly_Order_4_MAE = mean(abs(Poly_Res4), na.rm = TRUE),
#     AR_MAE = mean(abs(AR_Res), na.rm = TRUE),
#     Poly_Order_1_Var = var(Poly_Res1, na.rm = TRUE),
#     Poly_Order_2_Var = var(Poly_Res2, na.rm = TRUE),
#     Poly_Order_3_Var = var(Poly_Res3, na.rm = TRUE),
#     Poly_Order_4_Var = var(Poly_Res4, na.rm = TRUE),
#     AR_Var = var(AR_Res, na.rm = TRUE)
#   )
# print(summary_residuals)

# Additional Measures
summary_residuals <- residuals_df %>%
  summarize(
    Poly_Order_1_MAE = mean(abs(Poly_Res1), na.rm = TRUE),
    Poly_Order_2_MAE = mean(abs(Poly_Res2), na.rm = TRUE),
    Poly_Order_3_MAE = mean(abs(Poly_Res3), na.rm = TRUE),
    Poly_Order_4_MAE = mean(abs(Poly_Res4), na.rm = TRUE),
    AR_MAE = mean(abs(AR_Res), na.rm = TRUE),
    
    Poly_Order_1_MSE = mean(Poly_Res1^2, na.rm = TRUE),
    Poly_Order_2_MSE = mean(Poly_Res2^2, na.rm = TRUE),
    Poly_Order_3_MSE = mean(Poly_Res3^2, na.rm = TRUE),
    Poly_Order_4_MSE = mean(Poly_Res4^2, na.rm = TRUE),
    AR_MSE = mean(AR_Res^2, na.rm = TRUE),
    
    Poly_Order_1_RMSD = sqrt(mean(Poly_Res1^2, na.rm = TRUE)),
    Poly_Order_2_RMSD = sqrt(mean(Poly_Res2^2, na.rm = TRUE)),
    Poly_Order_3_RMSD = sqrt(mean(Poly_Res3^2, na.rm = TRUE)),
    Poly_Order_4_RMSD = sqrt(mean(Poly_Res4^2, na.rm = TRUE)),
    AR_RMSD = sqrt(mean(AR_Res^2, na.rm = TRUE)),
    
    Poly_Order_1_R2 = 1 - sum(Poly_Res1^2, na.rm = TRUE) / sum((TempAnom$Anomaly - mean(TempAnom$Anomaly))^2),
    Poly_Order_2_R2 = 1 - sum(Poly_Res2^2, na.rm = TRUE) / sum((TempAnom$Anomaly - mean(TempAnom$Anomaly))^2),
    Poly_Order_3_R2 = 1 - sum(Poly_Res3^2, na.rm = TRUE) / sum((TempAnom$Anomaly - mean(TempAnom$Anomaly))^2),
    Poly_Order_4_R2 = 1 - sum(Poly_Res4^2, na.rm = TRUE) / sum((TempAnom$Anomaly - mean(TempAnom$Anomaly))^2),
    AR_R2 = 1 - sum(AR_Res^2, na.rm = TRUE) / sum((TempAnom$Anomaly - mean(TempAnom$Anomaly))^2)
  )

# Print summary of residuals for all measures
print(summary_residuals)

# Plot original observations and fitted lines for each model
# plot(TempAnom$Year, TempAnom$Anomaly, type = "b", col = "black", pch = 16,
#      main = "Global Temperature Anomaly with Polynomial and AR Model Fits",
#      xlab = "Year", ylab = "Temperature Anomaly")

# Add fitted lines for each polynomial model
# lines(TempAnom$Year, fitted(poly_models[["Poly_Order_1"]]), col = "blue", lwd = 2, lty = 1)
# lines(TempAnom$Year, fitted(poly_models[["Poly_Order_2"]]), col = "green", lwd = 2, lty = 2)
# lines(TempAnom$Year, fitted(poly_models[["Poly_Order_3"]]), col = "purple", lwd = 2, lty = 3)
# lines(TempAnom$Year, fitted(poly_models[["Poly_Order_4"]]), col = "orange", lwd = 2, lty = 4)

# Add AR model fitted values
# ar_fitted <- TempAnom$Anomaly - residuals_df$AR_Res
# lines(TempAnom$Year, ar_fitted, col = "red", lwd = 2, lty = 5)

# Add legend for fitted lines
# legend("topright", legend = c("Observed", "Poly Order 1", "Poly Order 2", 
#                               "Poly Order 3", "Poly Order 4", "AR Model"),
#        col = c("black", "blue", "green", "purple", "orange", "red"),
#        lty = c(1, 1, 2, 3, 4, 5), lwd = 2)

# Plot residuals for each model
# par(mfrow = c(2, 1))  # Divide plotting area into 2 rows, 1 column
# 
# plot(TempAnom$Year, residuals_df$Poly_Res1, type = "l", col = "blue", lwd = 1,
#      main = "Residuals of Polynomial and AR Models", xlab = "Year", ylab = "Residuals")
# lines(TempAnom$Year, residuals_df$Poly_Res2, col = "green", lwd = 1, lty = 2)
# lines(TempAnom$Year, residuals_df$Poly_Res3, col = "purple", lwd = 1, lty = 3)
# lines(TempAnom$Year, residuals_df$Poly_Res4, col = "orange", lwd = 1, lty = 4)
# lines(TempAnom$Year, residuals_df$AR_Res, col = "red", lwd = 1, lty = 5)

# Add legend for residuals plot
# legend("topright", legend = c("Poly Order 1", "Poly Order 2", "Poly Order 3", "Poly Order 4", "AR Model"),
#        col = c("blue", "green", "purple", "orange", "red"), lty = c(1, 2, 3, 4, 5), lwd = 1)


# Plot original observations and fitted lines for each model
png("Temperature_Anomaly_Fits.png", width = 900, height = 600, res = 120)
plot(TempAnom$Year, TempAnom$Anomaly, type = "l", col = "black", pch = 20, lty = 1,
     # main = "Global Temperature Anomaly with Polynomial and AR Model Fits",
     xlab = "Year", ylab = "Temperature Anomaly")
grid()  # Add grid

# Define lighter colors for other models and distinct colors for observed, Poly 2, and AR
observed_col <- "black"
poly1_col <- "gray60"
poly2_col <- "gray80"  # Clearer color for Poly Order 2
poly3_col <- "forestgreen"
poly4_col <- "blue"
ar_col <- "red"      # Clearer color for AR model

# Add fitted lines for each polynomial model with adjusted colors and line width of 1
lines(TempAnom$Year, fitted(poly_models[["Poly_Order_1"]]), col = poly1_col, lwd = 1, lty = 2)
lines(TempAnom$Year, fitted(poly_models[["Poly_Order_2"]]), col = poly2_col, lwd = 1, lty = 3)
lines(TempAnom$Year, fitted(poly_models[["Poly_Order_3"]]), col = poly3_col, lwd = 2, lty = 4)
lines(TempAnom$Year, fitted(poly_models[["Poly_Order_4"]]), col = poly4_col, lwd = 2, lty = 5)

# Add AR model fitted values with a unique style and clear color
ar_fitted <- TempAnom$Anomaly - residuals_df$AR_Res
lines(TempAnom$Year, ar_fitted, col = ar_col, lwd = 1, lty = 6)

# Add legend with full model expressions and adjusted location to "topleft"
legend("topleft", legend = c(expression(paste("Observed Data")),
                             expression(paste(beta[0], " + ", beta[1], " ", t)),
                             expression(paste(beta[0], " + ", beta[1], " ", t, " + ", beta[2], " ", t^2)),
                             expression(paste(beta[0], " + ", beta[1], " ", t, " + ", beta[2], " ", t^2, " + ", beta[3], " ", t^3)),
                             expression(paste(beta[0], " + ", beta[1], " ", t, " + ", beta[2], " ", t^2, " + ", beta[3], " ", t^3, " + ", beta[4], " ", t^4)),
                             expression(AR(1))),
       col = c(observed_col, poly1_col, poly2_col, poly3_col, poly4_col, ar_col),
       lty = c(1, 2, 3, 4, 5, 6), pch = c(NA, NA, NA, NA, NA, NA), lwd = c(1,1,1,2,2,1))
dev.off()


# Plot residuals for each model with adjusted styles for consistency
png("Temperature_Anomaly_Residuals.png", width = 1200, height = 800, res = 120)
plot(TempAnom$Year, residuals_df$Poly_Res1, type = "l", col = "gray60", lwd = 1, lty = 2,
     main = "Residuals of Polynomial and AR Models", xlab = "Year", ylab = "Residuals")
grid()  # Add grid

# Add lines for each model with distinct colors, line types, and consistent widths
lines(TempAnom$Year, residuals_df$Poly_Res2, col = "blue", lwd = 2, lty = 3)
lines(TempAnom$Year, residuals_df$Poly_Res3, col = "forestgreen", lwd = 2, lty = 4)
lines(TempAnom$Year, residuals_df$Poly_Res4, col = "gray80", lwd = 1, lty = 5)
lines(TempAnom$Year, residuals_df$AR_Res, col = "red", lwd = 1, lty = 6)

# Add legend for residuals plot with mathematical model expressions
legend("topleft", legend = c(expression(paste(beta[0], " + ", beta[1], " ", t)),
                              expression(paste(beta[0], " + ", beta[1], " ", t, " + ", beta[2], " ", t^2)),
                              expression(paste(beta[0], " + ", beta[1], " ", t, " + ", beta[2], " ", t^2, " + ", beta[3], " ", t^3)),
                              expression(paste(beta[0], " + ", beta[1], " ", t, " + ", beta[2], " ", t^2, " + ", beta[3], " ", t^3, " + ", beta[4], " ", t^4)),
                              expression(AR(1))),
       col = c("gray60", "blue", "forestgreen", "gray80", "red"), lty = c(2, 3, 4, 5, 6), lwd = c(1, 2, 2, 1, 1))
dev.off()

print(t(summary_residuals))
