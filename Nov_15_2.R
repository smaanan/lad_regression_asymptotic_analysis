library(quantreg)
library(fredr)
library(dplyr)
library(MASS)

# Set FRED API key
fredr_set_key("810f2834f1b9b1d78f69693cc6507dcc")

# Function to get series IDs based on multiple keyword searches and quarterly frequency
get_series_ids <- function(search_texts = c("price", "income", "employment")) {
  series_ids <- list()
  
  for (text in search_texts) {
    search_results <- fredr_series_search_text(search_text = text, limit = 1000) %>%
      filter(frequency_short == "Q") %>%  # Filter for quarterly frequency
      pull(id)
    series_ids <- append(series_ids, search_results)
  }
  
  unique(series_ids)
}

# Function to download and prepare FRED series data
download_fred_series <- function(series_id) {
  fredr(series_id = series_id) %>%
    filter(!is.na(value)) %>%
    mutate(qrt = 1:n()) %>%
    rename(series_value = value)
}

# Function to fit LAD models and find the best polynomial degree
fit_and_select_model <- function(data, max_p = 4) {
  fit_models <- lapply(1:max_p, function(p) {
    fit <- rq(series_value ~ qrt, data = data, tau = 0.5, method = "fn")
    aic <- AIC.rq(fit)
    list(fit = fit, aic = aic, p = p)
  })
  best_model <- fit_models[[which.min(sapply(fit_models, function(m) m$aic))]]
  list(best_p = best_model$p, model = best_model$fit)
}

# Function to test if residuals follow a Laplace distribution
is_laplace_residuals <- function(model) {
  residuals <- resid(model)
  
  # Estimate location and scale parameters for Laplace distribution
  location <- median(residuals)
  scale <- mean(abs(residuals - location))
  
  # Use KS test to compare residuals against Laplace distribution
  laplace_cdf <- function(x) {
    0.5 * exp((x - location) / scale) * (x <= location) +
      (1 - 0.5 * exp(-(x - location) / scale)) * (x > location)
  }
  test <- ks.test(residuals, laplace_cdf)
  test$p.value > 0.05  # Return TRUE if p-value indicates no significant difference
}


# Get series IDs for specified keywords with quarterly frequency
series_ids <- get_series_ids()
results <- list()

# Loop through series IDs to find those with p = 1 and Laplace-distributed residuals
for (series_id in series_ids) {
  series_data <- download_fred_series(series_id)
  best_fit <- fit_and_select_model(series_data)
  
  # Store if best_p is 1 and residuals follow a Laplace distribution
  if (best_fit$best_p == 1 && is_laplace_residuals(best_fit$model)) {
    # Retrieve series metadata (title or name)
    series_info <- fredr_series(series_id = series_id)
    series_title <- series_info$title  # Get the series title
    
    results[[series_id]] <- list(
      title = series_title,
      model = best_fit$model,
      data_length = nrow(series_data)
    )
  }
}

# Sort results by data length from longest to shortest
sorted_results <- results[order(sapply(results, function(x) x$data_length), decreasing = TRUE)]

# Display sorted series
# if (length(sorted_results) > 0) {
#   cat("Sorted series with optimal p = 1 and Laplace-distributed residuals:\n")
#   print(names(sorted_results))
# } else {
#   cat("No suitable series found.\n")
# }

# Display sorted series with titles
if (length(sorted_results) > 0) {
  cat("Sorted series with optimal p = 1 and Laplace-distributed residuals:\n")
  for (id in names(sorted_results)) {
    cat("Series ID:", id, "\nTitle:", sorted_results[[id]]$title, "\nData Length:", sorted_results[[id]]$data_length, "\n\n")
  }
} else {
  cat("No suitable series found.\n")
}
