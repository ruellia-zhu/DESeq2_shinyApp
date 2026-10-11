# utils.R

# This file contains utility functions that may be used for data processing and other helper functionalities in the RNA-seq Shiny application.

# Function to check if a required package is installed and load it
check_and_load_package <- function(package_name) {
  if (!requireNamespace(package_name, quietly = TRUE)) {
    install.packages(package_name)
  }
  library(package_name, character.only = TRUE)
}

# Function to save a plot to a specified file
save_plot <- function(plot, filename, width = 10, height = 8, dpi = 300) {
  ggsave(filename, plot = plot, width = width, height = height, dpi = dpi)
}

# Function to create a color palette
create_color_palette <- function(n) {
  return(RColorBrewer::brewer.pal(n, "Set1"))
}

# Function to validate input for DESeq2 analysis
validate_deseq2_input <- function(counts, group_col) {
  if (is.null(counts) || nrow(counts) == 0) {
    stop("Counts data is empty.")
  }
  if (!group_col %in% colnames(counts)) {
    stop("Group column not found in counts data.")
  }
}

# Function to generate a summary of the analysis results
generate_summary <- function(results) {
  summary_df <- data.frame(
    Gene = rownames(results),
    Log2FoldChange = results$log2FoldChange,
    PValue = results$pvalue,
    AdjustedPValue = results$padj
  )
  return(summary_df)
}