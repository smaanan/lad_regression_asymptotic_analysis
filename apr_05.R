
file.exists("river_discharge.txt")

# Load necessary libraries
library(dplyr)
library(lubridate)
library(tsibble)  # For time series conversion, if desired
library(readr)
library(ggplot2)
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
         t_sq = t^2,
         t_cb = t^3)


fourier_terms <- forecast::fourier(ts(river_data$Value, frequency = 365.25), K = 1)
river_data <- bind_cols(river_data, as.data.frame(fourier_terms))

qr_high <- rq(Value ~ t + t_sq + t_cb + `S1-365` + `C1-365`, tau = 0.05, data = river_data, method = 'fn')
summary(qr_high)
