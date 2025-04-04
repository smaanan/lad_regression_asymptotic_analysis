# Load required packages
library(dplyr)
library(lubridate)
library(forecast)
library(quantreg)
library(ggplot2)

# 1. Data Preprocessing ------------------------------------------------------
process_hourly_data <- function(data) {
  data %>%
    mutate(DateTime = dmy_hm(DateUTC, tz = "UTC")) %>%
    select(CountryCode, DateTime, Value) %>%
    filter(CountryCode == "ES")  # Keep only Spain
}

# Process and combine all years
combined_data <- bind_rows(
  process_hourly_data(hourly_load_22),
  process_hourly_data(hourly_load_23),
  process_hourly_data(hourly_load_24)
) %>% arrange(DateTime)

# 2. Create Daily Data --------------------------------------------------------
create_daily_data <- function(country_data) {
  country_data %>%
    mutate(Date = as.Date(DateTime)) %>%
    group_by(Date) %>%  # Removed CountryCode grouping since we're only using ES
    summarise(Daily_Load = mean(Value), .groups = "drop") %>%
    arrange(Date)
}

# Create Spain daily dataset
spain_daily <- combined_data %>% create_daily_data()

# 3. Time Series Decomposition ------------------------------------------------
decompose_daily <- function(daily_data) {
  msts_data <- msts(daily_data$Daily_Load, seasonal.periods = c(7, 365.25))
  mstl(msts_data)
}

# Decompose Spain data
spain_decomp <- decompose_daily(spain_daily)

# Plot decomposition
png("series_decompostion.png", width = 900, height = 600, res = 120)
autoplot(spain_decomp) + ggtitle("Spain Daily Load Decomposition") + theme_bw()
dev.off()

# 4. Quantile Regression Model ------------------------------------------------
fit_qr_model <- function(daily_data) {
  daily_data %>%
    mutate(
      t = row_number(),
      weekly_fourier = fourier(ts(Daily_Load, frequency = 7), K = 1),
      yearly_fourier = fourier(ts(Daily_Load, frequency = 365.25), K = 2)
    ) %>%
    rq(Daily_Load ~ t + I(t^2) + weekly_fourier + yearly_fourier,
       data = ., tau = 0.95)
}

# Fit model for Spain
spain_model <- fit_qr_model(spain_daily)

# 5. Calculate Turning Point --------------------------------------------------
calculate_turning_point <- function(model, daily_data) {
  # Extract coefficients
  beta1 <- coef(model)["t"]
  beta2 <- coef(model)["I(t^2)"]
  
  # Calculate turning point
  turning_day <- round(-beta1 / (2 * beta2))
  
  # Get corresponding date
  turning_date <- daily_data$Date[turning_day]
  
  list(
    turning_day = turning_day,
    turning_date = turning_date,
    formula = paste0("t = -β1/(2β2) = -", round(beta1, 2), "/(2*", round(beta2, 4), ")")
  )
}

# Get turning point results
turning_point <- calculate_turning_point(spain_model, spain_daily)

# Show results
cat("Turning point calculation:\n")
cat(turning_point$formula, "\n")
cat("Estimated turning point at day", turning_point$turning_day, "\n")
cat("Corresponding date:", as.character(turning_point$turning_date), "\n")

# Show model summary
summary(spain_model)