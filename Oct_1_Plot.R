# Calculate absolute differences from expected values
abs_diff_11 <- abs(cov_diag_11 - 4)  # Absolute difference from 4 for Cov_11
abs_diff_22 <- abs(cov_diag_22 - 0)  # Absolute difference from 0 for Cov_22
abs_diff_off_diag <- abs(cov_off_diag - 0)  # Absolute difference from 0 for Cov_12

png("plots_side_by_side150x600.png", width = 1200, height = 600, res = 150)
# Set up a 1x3 grid for side-by-side plots
par(mfrow = c(1, 3))

# Plot 1: Absolute difference for Cov_11
plot(sample_sizes, abs_diff_11, type = "b", col = "black", pch = 19, lwd = 2, bg = "gray", lty = 2,
     xlab = "Sample Size (T)", ylab = "Absolute Difference", 
     main = expression(paste("|",C[11]-4,"|")),
     ylim = c(0, max(abs_diff_11)))
grid()
# Plot 2: Absolute difference for Cov_22
plot(sample_sizes, abs_diff_22, type = "b", col = "black", pch = 19, lwd = 2, bg = "gray", lty = 2,
     xlab = "Sample Size (T)", ylab = "Absolute Difference", 
     main = expression(paste("|",C[22]-0,"|")),
     ylim = c(0, max(abs_diff_22)))
grid()
# Plot 3: Absolute difference for Cov_12 (off-diagonal)
plot(sample_sizes, abs_diff_off_diag, type = "b", col = "black", pch = 19, lwd = 2, bg = "gray", lty = 2,
     xlab = "Sample Size (T)", ylab = "Absolute Difference", 
     main = expression(paste("|",C[12]-0,"|")),
     ylim = c(0, max(abs_diff_off_diag)))
grid()
# Reset plotting layout
par(mfrow = c(1, 1))
dev.off()
