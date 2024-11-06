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
summary_residuals <- residuals_df %>%
  summarize(
    Poly_Order_1_MAE = mean(abs(Poly_Res1), na.rm = TRUE),
    Poly_Order_2_MAE = mean(abs(Poly_Res2), na.rm = TRUE),
    Poly_Order_3_MAE = mean(abs(Poly_Res3), na.rm = TRUE),
    Poly_Order_4_MAE = mean(abs(Poly_Res4), na.rm = TRUE),
    AR_MAE = mean(abs(AR_Res), na.rm = TRUE),
    Poly_Order_1_Var = var(Poly_Res1, na.rm = TRUE),
    Poly_Order_2_Var = var(Poly_Res2, na.rm = TRUE),
    Poly_Order_3_Var = var(Poly_Res3, na.rm = TRUE),
    Poly_Order_4_Var = var(Poly_Res4, na.rm = TRUE),
    AR_Var = var(AR_Res, na.rm = TRUE)
  )
print(summary_residuals)

# Plot original observations and fitted lines for each model
plot(TempAnom$Year, TempAnom$Anomaly, type = "b", col = "black", pch = 16,
     main = "Global Temperature Anomaly with Polynomial and AR Model Fits",
     xlab = "Year", ylab = "Temperature Anomaly")

# Add fitted lines for each polynomial model
lines(TempAnom$Year, fitted(poly_models[["Poly_Order_1"]]), col = "blue", lwd = 2, lty = 1)
lines(TempAnom$Year, fitted(poly_models[["Poly_Order_2"]]), col = "green", lwd = 2, lty = 2)
lines(TempAnom$Year, fitted(poly_models[["Poly_Order_3"]]), col = "purple", lwd = 2, lty = 3)
lines(TempAnom$Year, fitted(poly_models[["Poly_Order_4"]]), col = "orange", lwd = 2, lty = 4)

# Add AR model fitted values
ar_fitted <- TempAnom$Anomaly - residuals_df$AR_Res
lines(TempAnom$Year, ar_fitted, col = "red", lwd = 2, lty = 5)

# Add legend for fitted lines
legend("topright", legend = c("Observed", "Poly Order 1", "Poly Order 2", 
                              "Poly Order 3", "Poly Order 4", "AR Model"),
       col = c("black", "blue", "green", "purple", "orange", "red"),
       lty = c(1, 1, 2, 3, 4, 5), lwd = 2)

# Plot residuals for each model
par(mfrow = c(2, 1))  # Divide plotting area into 2 rows, 1 column

plot(TempAnom$Year, residuals_df$Poly_Res1, type = "l", col = "blue", lwd = 1,
     main = "Residuals of Polynomial and AR Models", xlab = "Year", ylab = "Residuals")
lines(TempAnom$Year, residuals_df$Poly_Res2, col = "green", lwd = 1, lty = 2)
lines(TempAnom$Year, residuals_df$Poly_Res3, col = "purple", lwd = 1, lty = 3)
lines(TempAnom$Year, residuals_df$Poly_Res4, col = "orange", lwd = 1, lty = 4)
lines(TempAnom$Year, residuals_df$AR_Res, col = "red", lwd = 1, lty = 5)

# Add legend for residuals plot
legend("topright", legend = c("Poly Order 1", "Poly Order 2", "Poly Order 3", "Poly Order 4", "AR Model"),
       col = c("blue", "green", "purple", "orange", "red"), lty = c(1, 2, 3, 4, 5), lwd = 1)
