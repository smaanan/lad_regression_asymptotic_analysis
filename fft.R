# ------------------------------------------------------------
# 1. Compute FFT and Extract Dominant Frequencies
# ------------------------------------------------------------
river_ts <- river_data$Value  # Your time series data
n <- length(river_ts)

# Compute FFT and amplitudes (ignore DC component)
fft_result <- fft(river_ts)
amplitude <- Mod(fft_result)[2:(n/2)]  # Exclude 0Hz (DC) and Nyquist

# Find top 'c' dominant frequencies
c <- 3  # Adjust based on domain knowledge or scree plot
dominant_freq_indices <- order(amplitude, decreasing = TRUE)[1:c]
dominant_freq <- dominant_freq_indices / n  # Normalized frequencies

# Convert frequencies to periods (in days)
sampling_rate <- 1  # Daily data
dominant_periods <- 1 / dominant_freq  # Periods in days
dominant_periods <- round(dominant_periods, 1)  # Optional: Round for interpretability

print(paste("Detected periods (days):", dominant_periods))