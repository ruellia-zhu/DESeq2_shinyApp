# R/deseq2_analysis.R

library(DESeq2)

# Function to perform DESeq2 analysis
run_deseq2_analysis <- function(counts, col_data, fold_change = 2, p_value = 0.05) {
  # Create DESeq2 dataset
  dds <- DESeqDataSetFromMatrix(countData = counts,
                                colData = col_data,
                                design = ~ condition)
  
  # Run the DESeq2 analysis
  dds <- DESeq(dds)
  
  # Get results
  res <- results(dds)
  
  # Filter results based on user-defined thresholds
  res_filtered <- res[which(abs(res$log2FoldChange) >= log2(fold_change) & res$padj < p_value), ]
  
  # Return the results
  return(as.data.frame(res_filtered))
}

# Function to prepare colData for DESeq2
prepare_col_data <- function(sample_info) {
  col_data <- data.frame(row.names = sample_info$sample,
                         condition = factor(sample_info$condition))
  return(col_data)
}