# This file contains test functions to validate the functionality of the RNA-seq Shiny app.

library(testthat)
library(DESeq2)
library(ggplot2)

# Test function for reading counts data
test_that("Counts data is read correctly", {
  counts_data <- read.csv("data/example_data.csv", row.names = 1)
  expect_true(is.data.frame(counts_data))
  expect_true(all(c("gene_id", "count") %in% colnames(counts_data)))
})

# Test function for DESeq2 analysis
test_that("DESeq2 analysis runs without errors", {
  counts_data <- read.csv("data/example_data.csv", row.names = 1)
  col_data <- data.frame(condition = factor(c("CK", "T")), row.names = colnames(counts_data))
  dds <- DESeqDataSetFromMatrix(countData = counts_data, colData = col_data, design = ~ condition)
  expect_silent(dds <- DESeq(dds))
})

# Test function for PCA plot generation
test_that("PCA plot is generated correctly", {
  counts_data <- read.csv("data/example_data.csv", row.names = 1)
  col_data <- data.frame(condition = factor(c("CK", "T")), row.names = colnames(counts_data))
  dds <- DESeqDataSetFromMatrix(countData = counts_data, colData = col_data, design = ~ condition)
  dds <- DESeq(dds)
  rld <- rlog(dds)
  pca_data <- plotPCA(rld, intgroup = "condition", returnData = TRUE)
  expect_true(is.data.frame(pca_data))
  expect_true(all(c("PC1", "PC2") %in% colnames(pca_data)))
})

# Test function for volcano plot generation
test_that("Volcano plot is generated correctly", {
  counts_data <- read.csv("data/example_data.csv", row.names = 1)
  col_data <- data.frame(condition = factor(c("CK", "T")), row.names = colnames(counts_data))
  dds <- DESeqDataSetFromMatrix(countData = counts_data, colData = col_data, design = ~ condition)
  dds <- DESeq(dds)
  res <- results(dds)
  expect_true(is.data.frame(res))
  expect_true("log2FoldChange" %in% colnames(res))
  expect_true("padj" %in% colnames(res))
})

# Additional tests can be added here for other functionalities as needed.