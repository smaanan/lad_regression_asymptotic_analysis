detect_seasonality <- function(time_series, top_frequencies = 3, sampling_rate = 1) {
  # Ensure time_series is numeric
  if (!is.numeric(time_series)) {
    stop("Input time series must be numeric.")
  }
  
  # Length of the time series
  n <- length(time_series)
  
  # Compute FFT and amplitudes (ignore DC component)
  fft_result <- fft(time_series)
  amplitude <- Mod(fft_result)[2:(n / 2)]  # Exclude 0Hz (DC) and Nyquist
  
  # Find top 'c' dominant frequencies
  dominant_freq_indices <- order(amplitude, decreasing = TRUE)[1:top_frequencies]
  dominant_freq <- dominant_freq_indices / n  # Normalized frequencies
  
  # Convert frequencies to periods (in units of time determined by sampling_rate)
  dominant_periods <- 1 / (dominant_freq * sampling_rate)
  dominant_periods <- round(dominant_periods, 1)  # Optional: Round for interpretability
  
  # Print the detected periods
  cat("Detected periods (in time units):", dominant_periods, "\n")
  
  # Return the detected periods for further use
  return(dominant_periods)
}

detect_seasonality(spain_daily$Daily_Load)

detect_seasonality(river_data$Value)
