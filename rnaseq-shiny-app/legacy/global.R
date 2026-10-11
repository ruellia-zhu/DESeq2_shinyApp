library(shiny)
library(DESeq2)
library(ggplot2)
library(readr)
library(dplyr)
library(tidyr)
library(purrr)

# Global variables and settings
options(shiny.maxRequestSize = 30 * 1024^2)  # Set max upload size to 30MB

# Load custom functions
source("R/data_processing.R")
source("R/deseq2_analysis.R")
source("R/plotting_functions.R")
source("R/utils.R")

# Define color palette for plots
color_palette <- c("CK" = "blue", "T" = "red")

# Default parameters for DESeq2 analysis
default_fc_threshold <- 2
default_pvalue_threshold <- 0.05

# Predefined ggplot2 themes
ggplot_themes <- list(
  theme_minimal = theme_minimal(),
  theme_classic = theme_classic(),
  theme_light = theme_light()
)