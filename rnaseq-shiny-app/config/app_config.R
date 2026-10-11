# This file contains the configuration settings for the Shiny application.

# Default parameters for the application
default_params <- list(
  fold_change = 2,
  p_value = 0.05,
  pca_color_palette = "Set1",
  ggplot_theme = theme_minimal(),
  plot_width = 800,
  plot_height = 600
)

# Available ggplot2 themes
available_themes <- c("theme_minimal", "theme_classic", "theme_light", "theme_dark")

# Function to validate user inputs
validate_inputs <- function(fold_change, p_value) {
  if (fold_change <= 0) {
    stop("Fold change must be greater than 0.")
  }
  if (p_value <= 0 || p_value >= 1) {
    stop("P-value must be between 0 and 1.")
  }
}

# Function to get the current configuration
get_app_config <- function() {
  return(list(
    default_params = default_params,
    available_themes = available_themes
  ))
}