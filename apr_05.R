library(dplyr)
library(lubridate)
library(tsibble)
library(readr)
library(ggplot2)
library(pracma)
library(forecast)
library(quantreg)

# ------------------------------------------------------------
# 1. Data Import and Preprocessing
# ------------------------------------------------------------
river_tsibble <- read_delim("river_discharge.txt", delim = ";", skip = 36, trim_ws = TRUE) %>%
  select(-`hh:mm`) %>%
  rename(Date = `YYYY-MM-DD`) %>%
  as_tsibble(index = Date) %>%
  filter(Date >= as.Date("2000-01-01"), Date < as.Date("2020-03-01"))

# ------------------------------------------------------------
# 2. Time Series Decomposition for River Discharge Data
# ------------------------------------------------------------
# Convert the river discharge data into an msts object.
# Here we assume the time series starts in 2000.
ts_msts <- msts(river_tsibble$Value, seasonal.periods = c(365.25), start = 2000)

# Decompose the time series using mstl.
decomp_msts <- mstl(ts_msts)

# Create a decomposition plot with enhanced formatting.
png("river_series_decomposition.png", width = 900, height = 600, res = 120)
autoplot(decomp_msts) + 
  ggtitle("River Discharge Decomposition") + 
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_x_continuous(name = "Year", 
                     breaks = seq(2000, 2020, by = 5))  # Adjust breaks as needed
dev.off()

# # Decompose
# dcmp <- AutoSTR(ts_msts)
# 
# png("river_series_decomposition.png", width = 900, height = 600, res = 120)
# plot(
#   components(dcmp),
#   nc = 1,
#   # cex.lab = 0.8,
#   main = "River Discharge Decomposition"
# )
# dev.off()

# ------------------------------------------------------------
# 3. Prepare Data for Regression
# ------------------------------------------------------------
river_data <- river_tsibble %>%
  mutate(t = as.numeric(Date - min(Date)) + 1,
         t_sq = t^2)

# ------------------------------------------------------------
# 4. Compute and Orthogonalize Fourier Terms for Yearly Seasonality
# ------------------------------------------------------------
# Compute Fourier terms for yearly seasonality with K = 1
fourier_terms <- forecast::fourier(ts(river_data$Value, frequency = 365.25), K = 1)

# Orthogonalize each Fourier term with respect to t and t_sq
fourier_residuals <- apply(fourier_terms, 2, function(col) {
  lm(col ~ t + t_sq, data = river_data)$residuals
})
# Convert the residuals matrix to a data frame and rename columns
fourier_resid_df <- as.data.frame(fourier_residuals)
colnames(fourier_resid_df) <- c("yearly_sin", "yearly_cos")

# Bind the orthogonalized Fourier terms to the data
river_data <- bind_cols(river_data, fourier_resid_df)

# ------------------------------------------------------------
# 5. Fit the Quantile Regression Model (tau = 0.05)
# ------------------------------------------------------------
qr_low <- rq(Value ~ t + t_sq + yearly_sin + yearly_cos, tau = 0.05, data = river_data, method = "fn")
summary(qr_low)

# ------------------------------------------------------------
# 6. Calculate Turning Point
# ------------------------------------------------------------
calculate_turning_point <- function(model, data) {
  beta1 <- coef(model)["t"]
  beta2 <- coef(model)["t_sq"]
  turning_day <- round(-beta1 / (2 * beta2))
  turning_date <- data$Date[turning_day]
  
  list(
    turning_day = turning_day,
    turning_date = turning_date,
    formula = paste0("t = -β1/(2β2) = -", round(beta1, 2), "/(2*", round(beta2, 4), ")")
  )
}

turning_point <- calculate_turning_point(qr_low, river_data)
cat("Turning point calculation:\n")
cat(turning_point$formula, "\n")
cat("Estimated turning point at day", turning_point$turning_day, "\n")
cat("Corresponding date:", as.character(turning_point$turning_date), "\n")

# ------------------------------------------------------------
# 7. Hilbert-Based Confidence Intervals
# ------------------------------------------------------------
compute_hilbert_cis <- function(model, data, tau = 0.05) {
  beta_poly <- coef(model)[c("(Intercept)", "t", "t_sq")]
  n <- nrow(data)
  scaling_factors <- c(n^(1/2), n^(3/2), n^(5/2))
  
  H3 <- hilb(3)
  H3_inv <- solve(H3)
  
  noise_params <- list(
    Laplace = list(f0 = (1/2) * exp(-abs(VGAM::qlaplace(tau))), name = "Laplace"),
    Gaussian = list(f0 = dnorm(qnorm(tau)), name = "Gaussian"),
    Cauchy  = list(f0 = dcauchy(qcauchy(tau)), name = "Cauchy")
  )
  
  results <- lapply(noise_params, function(np) {
    omega2 <- (tau * (1 - tau)) / (np$f0^2)
    Sigma <- omega2 * diag(1 / scaling_factors) %*% H3_inv %*% diag(1 / scaling_factors)
    se <- sqrt(diag(Sigma))
    data.frame(
      Parameter = c("Intercept", "t", "t^2"),
      Estimate = beta_poly,
      CI_Lower = beta_poly - 1.96 * se,
      CI_Upper = beta_poly + 1.96 * se,
      Noise = np$name
    )
  }) %>% bind_rows()
  
  return(results)
}

hilbert_cis <- compute_hilbert_cis(qr_low, river_data, tau = 0.05)
print(hilbert_cis)

# ------------------------------------------------------------
# 8. Prediction and Plotting
# ------------------------------------------------------------
predicted_values <- predict(qr_low, newdata = river_data)
yrange <- range(c(river_data$Value, predicted_values), na.rm = TRUE)

# Calculate the turning point date (mid-2007)
png("fit_line_plot.png", width = 900, height = 600, res = 120)
plot(river_data$Date, river_data$Value, type = "l", col = "gray", lwd = 2,
     xlab = "Date", ylab = "Discharge Value",
     main = "River Discharge with Quantile Regression Fit (tau = 0.05)",
     ylim = yrange)
lines(river_data$Date, predicted_values, col = "red", lwd = 2)

# Add vertical line for the turning point
abline(v = turning_point$turning_date, lty = 2, col = "blue", lwd = 2)

grid()
legend("topright", 
       legend = c("Observed", "Fitted Line", "Turning Point"),
       col = c("gray", "red", "blue"), 
       lty = c(1, 1, 2), 
       lwd = c(2, 2, 2))
dev.off()