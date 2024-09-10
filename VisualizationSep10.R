library(ggplot2)
library(dplyr)

# Define true values
true_values <- c(a = 1, b = 2, psi = 0.5, sigma = 1)

# Function to calculate errors
calculate_errors <- function(estimates_array, true_values) {
  errors_df <- as.data.frame.table(estimates_array, responseName = "Estimate")
  colnames(errors_df) <- c("T_index", "Parameter", "Simulation", "Estimate")
  errors_df$Error <- errors_df$Estimate - true_values[errors_df$Parameter]
  errors_df
}

# Calculate errors for each dataset
errors_optim_gaussian <- calculate_errors(all_estimates_optim_gaussian, true_values)
errors_iterative_gaussian <- calculate_errors(all_estimates_iterative_gaussian, true_values)
errors_optim_laplace <- calculate_errors(all_estimates_optim_laplace, true_values)
errors_iterative_laplace <- calculate_errors(all_estimates_iterative_laplace, true_values)

# Add Method and Noise columns
errors_optim_gaussian$Method <- "Optim"
errors_optim_gaussian$Noise <- "Gaussian"
errors_iterative_gaussian$Method <- "Iterative"
errors_iterative_gaussian$Noise <- "Gaussian"
errors_optim_laplace$Method <- "Optim"
errors_optim_laplace$Noise <- "Laplace"
errors_iterative_laplace$Method <- "Iterative"
errors_iterative_laplace$Noise <- "Laplace"

# Combine into one data frame
errors_df <- rbind(errors_optim_gaussian, errors_iterative_gaussian, errors_optim_laplace, errors_iterative_laplace)

# Calculate absolute mean errors
mean_errors_df <- errors_df %>%
  group_by(T_index, Parameter, Method, Noise) %>%
  summarise(Mean_Error = mean(abs(Error)), .groups = 'drop') %>%
  mutate(T = factor(T_values[T_index], levels = T_values))


# Calculate absolute mean errors for Iterative method
mean_errors_iterative_df <- mean_errors_df %>%
  filter(Method == "Iterative") %>%
  mutate(Noise = factor(Noise, levels = c("Gaussian", "Laplace"))) # Order the noise types


# Updated ggplot code
ggplot(mean_errors_iterative_df, aes(x = T, y = Mean_Error, fill = Noise, col = Noise)) +
  geom_bar(stat = "identity", position = "dodge", color = "black", width = 0.7) +
  facet_wrap(~ Parameter, scales = "free_y", 
             labeller = as_labeller(c("a" = expression(a), 
                                      "b" = expression(b), 
                                      "psi" = expression(psi), 
                                      "sigma" = expression(sigma)))) +
  labs(title = "Mean Estimation Errors vs. Sample Size - Iterative Method",
       x = "Sample Size (T)", y = "Mean Absolute Error") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom",
    legend.title = element_blank(),
    strip.text = element_text(size = 12),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),  # Center the title
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) +
  scale_fill_manual(values = c("gray40", "gray80")) +  # Fill colors in shades of gray
  scale_color_manual(values = c("gray60", "gray90"))   # Outline colors in distinct grays

# Calculate absolute mean errors for Optim method
mean_errors_optim_df <- mean_errors_df %>%
  filter(Method == "Optim") %>%
  mutate(Noise = factor(Noise, levels = c("Gaussian", "Laplace"))) # Order the noise types

# Create grouped bar plots for mean errors, Optim method
ggplot(mean_errors_optim_df, aes(x = T, y = Mean_Error, fill = Noise)) +
  geom_bar(stat = "identity", position = "dodge") +
  facet_wrap(~ Parameter, scales = "free_y", labeller = as_labeller(c("1" = "a", "2" = "b", "3" = "psi", "4" = "sigma"))) +
  labs(title = "Mean Estimation Errors vs. Sample Size (T) - Optim Method",
       x = "Sample Size (T)", y = "Mean Absolute Error (Estimate - True Value)") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
