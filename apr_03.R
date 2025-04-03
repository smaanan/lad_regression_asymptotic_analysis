# Load necessary libraries
library(dplyr)
library(lubridate)

# Process each year's data and combine
process_data <- function(data) {
  data %>%
    mutate(DateTime = dmy_hm(DateUTC, tz = "UTC")) %>%
    select(CountryCode, DateTime, Value) %>%
    filter(CountryCode %in% c("ES", "PT"))
}

# Apply processing to each dataset
hourly_load_22_processed <- process_data(hourly_load_22)
hourly_load_23_processed <- process_data(hourly_load_23)
hourly_load_24_processed <- process_data(hourly_load_24)

# Combine all years into one dataset
combined_data <- bind_rows(
  hourly_load_22_processed,
  hourly_load_23_processed,
  hourly_load_24_processed
) %>%
  arrange(DateTime)  # Ensure chronological order

# Split into Spain and Portugal datasets
spain_data <- combined_data %>%
  filter(CountryCode == "ES") %>%
  select(DateTime, Load_Value = Value)

portugal_data <- combined_data %>%
  filter(CountryCode == "PT") %>%
  select(DateTime, Load_Value = Value)

# View the resulting datasets
head(spain_data)
head(portugal_data)



