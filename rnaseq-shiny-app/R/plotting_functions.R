# R/plotting_functions.R

library(ggplot2)
library(DESeq2)

# Function to generate PCA plot
generate_pca_plot <- function(counts_data, group, point_size = 3, color_palette = "Set1", theme_choice = theme_minimal()) {
  pca_result <- prcomp(t(counts_data), scale. = TRUE)
  pca_data <- as.data.frame(pca_result$x)
  pca_data$group <- group
  
  pca_plot <- ggplot(pca_data, aes_string(x = "PC1", y = "PC2", color = "group")) +
    geom_point(size = point_size) +
    scale_color_brewer(palette = color_palette) +
    labs(title = "PCA Plot", x = "Principal Component 1", y = "Principal Component 2") +
    theme_choice
  
  return(pca_plot)
}

# Function to generate volcano plot
generate_volcano_plot <- function(results, fold_change_threshold = 2, pvalue_threshold = 0.05, color_palette = c("blue", "red")) {
  results$significant <- ifelse(results$padj < pvalue_threshold & abs(results$log2FoldChange) > log2(fold_change_threshold), "Significant", "Not Significant")
  
  volcano_plot <- ggplot(results, aes(x = log2FoldChange, y = -log10(padj), color = significant)) +
    geom_point(alpha = 0.5) +
    scale_color_manual(values = color_palette) +
    labs(title = "Volcano Plot", x = "Log2 Fold Change", y = "-Log10 Adjusted P-value") +
    theme_minimal()
  
  return(volcano_plot)
}

# Function to save plots
save_plot <- function(plot, filename, width = 8, height = 6, dpi = 300) {
  ggsave(filename, plot = plot, width = width, height = height, dpi = dpi)
}