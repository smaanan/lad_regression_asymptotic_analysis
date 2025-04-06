
file.exists("river_discharge.txt")

# Load necessary libraries
library(dplyr)
library(lubridate)
library(tsibble)  # For time series conversion, if desired
library(readr)
library(ggplot2)
library(pracma)
library(forecast)
library(quantreg)


# Read the data (already done in your case)
river_discharge <- read_delim("river_discharge.txt", 
                              delim = ";", 
                              escape_double = FALSE, 
                              trim_ws = TRUE, 
                              skip = 36)

# Remove the 'hh:mm' column
river_discharge <- river_discharge %>% select(-`hh:mm`)

# Check the first few rows
head(river_discharge)

river_tsibble <- river_discharge %>% 
  rename(Date = `YYYY-MM-DD`) %>% 
  as_tsibble(index = Date)

ggplot(river_tsibble, aes(x = Date, y = Value)) +
  geom_line(color = "blue") +
  ggtitle("River Discharge Time Series") +
  xlab("Date") +
  ylab("Discharge Value") +
  theme_minimal()


river_tsibble_2000 <- river_tsibble %>% 
  filter(Date >= as.Date("2000-01-01"))

ggplot(river_tsibble_2000, aes(x = Date, y = Value)) +
  geom_line(color = "blue") +
  ggtitle("River Discharge Time Series (From 2000)") +
  xlab("Date") +
  ylab("Discharge Value") +
  theme_minimal()


# Find rows where Value is NA or negative
problematic_rows <- river_tsibble_2000 %>% 
  filter(is.na(Value) | Value < 0)

river_tsibble_truncated <- river_tsibble_2000 %>% 
  filter(Date < as.Date("2020-03-01"))

ts_msts <- msts(river_tsibble_truncated$Value, seasonal.periods = c(365.25))
decomp_msts <- mstl(ts_msts)
autoplot(decomp_msts)

river_data <- river_tsibble_truncated %>%
  mutate(t = as.numeric(Date - min(Date)) + 1,  # t in days
         t_sq = t^2)


fourier_terms <- forecast::fourier(ts(river_data$Value, frequency = 365.25), K = 1)
river_data <- bind_cols(river_data, as.data.frame(fourier_terms))

qr_high <- rq(Value ~ t + t_sq + `S1-365` + `C1-365`, tau = 0.05, data = river_data, method = 'fn')
summary(qr_high)

compute_hilbert_cis <- function(model, data, tau = 0.05) {
  # Extract polynomial coefficients (intercept, t, t_sq)
  beta_poly <- coef(model)[c("(Intercept)", "t", "t_sq")]
  
  n <- nrow(data)
  # Polynomial order (quadratic: p=2)
  p <- 2
  # Scaling matrix Δ_n = diag(n^(1/2), n^(3/2), n^(5/2))
  scaling_factors <- c(n^(1/2), n^(3/2), n^(5/2))
  
  # Hilbert matrix H3 (order p+1=3)
  H3 <- hilb(3)
  H3_inv <- solve(H3)
  
  # Define noise-specific density at τ=0.05
  noise_params <- list(
    Laplace = list(
      f0 = (1/2) * exp(-abs(VGAM::qlaplace(tau))),  # Requires VGAM package
      name = "Laplace"
    ),
    Gaussian = list(
      f0 = dnorm(qnorm(tau)),
      name = "Gaussian"
    ),
    Cauchy = list(
      f0 = dcauchy(qcauchy(tau)),
      name = "Cauchy"
    )
  )
  
  # Compute CIs for each noise type
  results <- lapply(noise_params, function(np) {
    omega2 <- (tau * (1 - tau)) / (np$f0^2)
    Sigma <- omega2 * diag(1 / scaling_factors) %*% H3_inv %*% diag(1 / scaling_factors)
    se <- sqrt(diag(Sigma))
    data.frame(
      Parameter = c("Intercept", "t", "t_sq"),
      Estimate = beta_poly,
      CI_Lower = beta_poly - 1.96 * se,
      CI_Upper = beta_poly + 1.96 * se,
      Noise = np$name
    )
  }) %>% bind_rows()
  
  return(results)
}

# Compute noise-specific CIs
hilbert_cis <- compute_hilbert_cis(qr_high, river_data, tau = 0.05)

# Print results
print(hilbert_cis)

# Generate predictions from the model
predicted_values <- predict(qr_high, newdata = river_data)

# Calculate y-range from both observed and predicted values
all_values <- c(river_data$Value, predicted_values)
yrange <- range(all_values, na.rm = TRUE)

# Create a base R plot with the specified ylim
png("fit_line_plot.png", width = 900, height = 600, res = 120)
plot(river_data$Date, river_data$Value, type = "l", col = "gray", lwd = 2,
     xlab = "Date", ylab = "Discharge Value",
     main = "River Discharge with Quantile Regression Fit (tau = 0.05)",
     ylim = yrange)
lines(river_data$Date, predicted_values, col = "red", lwd = 2)
grid()
legend("topright", legend = c("Observed", "Fitted Line"),
       col = c("gray", "red"), lty = c(1, 1), lwd = c(2, 2))
dev.off()























