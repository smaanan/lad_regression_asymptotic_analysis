# Parameters
selected_Ts <- c(20, 30, 50)  # Example T values for visualization
pdf_results <- list()

for (noise in noise_types) {
  pdf_results[[noise]] <- list()
  f0 <- f0_values[noise]
  
  for (T in sample_sizes) {
    z_vals <- compute_scaled_variable(T, beta_true, noise, f0)
    # Kernel density estimate for empirical PDF
    empirical_pdf <- density(z_vals, kernel = "gaussian", bw = "nrd0")
    theoretical_pdf <- function(x) dnorm(x, mean = 0, sd = sqrt(sigma_squared))
    
    pdf_results[[noise]][[as.character(T)]] <- list(
      T = T,
      Empirical_PDF = empirical_pdf,
      Theoretical_PDF = theoretical_pdf
    )
  }
}

# Visualization with Histograms, Empirical PDF, and Theoretical PDF
png("Empirical_vs_Theoretical_PDFs_with_Histograms.png", width = 1200, height = 900, res = 120)
par(mfrow = c(length(noise_types), length(selected_Ts)), mar = c(4, 4, 2, 1))

for (noise in noise_types) {
  for (T in selected_Ts) {
    empirical_pdf <- pdf_results[[noise]][[as.character(T)]]$Empirical_PDF
    theoretical_pdf <- pdf_results[[noise]][[as.character(T)]]$Theoretical_PDF
    
    # Histogram data
    z_vals <- compute_scaled_variable(T, beta_true, noise, f0_values[noise])
    hist_bins <- hist(z_vals, breaks = "FD", plot = FALSE)  # "FD" for Freedman-Diaconis rule
    
    x_vals <- seq(min(empirical_pdf$x), max(empirical_pdf$x), length.out = 100)
    theoretical_vals <- theoretical_pdf(x_vals)
    
    # Plot
    plot(hist_bins$mids, hist_bins$density, type = "n", 
         main = paste(str_to_title(noise), "| T =", T),
         xlab = expression(Scaled~Variable~(Z[T])), ylab = "Density",
         xlim = range(c(hist_bins$mids, x_vals)), 
         ylim = range(c(hist_bins$density, empirical_pdf$y, theoretical_vals)))
    
    # Add histogram
    hist(z_vals, breaks = "FD", probability = TRUE, col = rgb(0.8, 0.8, 0.8, 0.5), border = "gray50", add = TRUE)
    
    # Add empirical PDF
    lines(empirical_pdf, col = "blue", lwd = 2)
    
    # Add theoretical PDF
    lines(x_vals, theoretical_vals, col = "red", lwd = 2, lty = 2)
    
    # Add legend to the first plot in each row
    if (T == selected_Ts[1]) {
      legend("topleft", legend = c("Empirical PDF", "Theoretical PDF"),
             col = c("blue", "red"), lty = c(1, 2), bty = "n")
    }
  }
}

# Reset plot layout
par(mfrow = c(1, 1))
dev.off()



















