# Combine results into a single data frame
results$Variance_Type <- "Normal"
new_results$Variance_Type <- "Reduced"

combined_results <- rbind(results, new_results)

# Plot results for both variance types
png("supremum_signed_diff_combined_comparison.png", width = 1200, height = 500, res = 120)
par(mfrow = c(1, 3), mar = c(5, 5, 4, 2) + 0.1)  # 1x3 layout

for (noise_type in noise_types) {
  noise_data <- subset(combined_results, Noise_Type == noise_type)
  
  # Separate normal and reduced variance
  normal_data <- subset(noise_data, Variance_Type == "Normal")
  reduced_data <- subset(noise_data, Variance_Type == "Reduced")
  
  plot(normal_data$T_c, normal_data$Supremum_Signed_Diff, type = "b",
       xlab = expression(T[c]), 
       ylab = expression(sup ~ max ~ sqrt(T) * (hat(beta)[0] - beta[0])),
       main = paste(noise_type, "Noise"),
       col = "blue", pch = 19, lwd = 1,
       ylim = range(combined_results$Supremum_Signed_Diff))
  
  lines(reduced_data$T_c, reduced_data$Supremum_Signed_Diff, type = "b",
        col = "red", pch = 19, lwd = 1, lty = 1)
  
  # Add grid
  grid(col = "gray", lty = "dotted", lwd = 0.8)
  
  legend_position <- ifelse(noise_type == "Cauchy", "right", "topright")
  
  # Add legend
  legend(legend_position, legend = c("Normal Variance", "Reduced Variance"), 
         col = c("blue", "red"), lty = c(1, 1), pch = c(19, 19), bty = "o")
}

dev.off()
cat("Plots saved as 'supremum_signed_diff_combined_comparison.png'.\n")
