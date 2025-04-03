# Load required packages
library(dplyr)
library(lubridate)
library(ggplot2)
library(forecast)
library(quantreg)

# 1. Data Preprocessing ------------------------------------------------------
process_hourly_data <- function(data) {
  data %>%
    mutate(DateTime = dmy_hm(DateUTC, tz = "UTC")) %>%
    select(CountryCode, DateTime, Value) %>%
    filter(CountryCode %in% c("ES", "FR"))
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
    group_by(CountryCode, Date) %>%
    summarise(Daily_Load = mean(Value), .groups = "drop") %>%
    arrange(Date)
}

# Split into country-specific datasets
spain_daily <- combined_data %>% 
  filter(CountryCode == "ES") %>% 
  create_daily_data()

france_daily <- combined_data %>% 
  filter(CountryCode == "FR") %>% 
  create_daily_data()

# 3. Time Series Decomposition ------------------------------------------------
decompose_daily <- function(daily_data) {
  msts_data <- msts(daily_data$Daily_Load, seasonal.periods = c(7, 365.25))
  mstl(msts_data)
}

# Decompose both countries
spain_decomp <- decompose_daily(spain_daily)
france_decomp <- decompose_daily(france_daily)

# Plot decomposition
autoplot(spain_decomp) + ggtitle("Spain Daily Load Decomposition")
autoplot(france_decomp) + ggtitle("France Daily Load Decomposition")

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

# Fit models for both countries
spain_model <- fit_qr_model(spain_daily)
france_model <- fit_qr_model(france_daily)

# Show model summaries
summary(spain_model)
summary(france_model)

