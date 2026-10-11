# R/data_processing.R

library(readr)
library(dplyr)

# 读取counts文件并进行预处理
read_counts_file <- function(file_path) {
  counts_data <- read_csv(file_path)
  
  # 检查数据的基本结构
  if (!"gene_id" %in% colnames(counts_data)) {
    stop("counts文件必须包含'gene_id'列")
  }
  
  # 转换为数据框并设置基因ID为行名
  counts_data <- as.data.frame(counts_data)
  rownames(counts_data) <- counts_data$gene_id
  counts_data$gene_id <- NULL
  
  return(counts_data)
}

# 根据用户设定的分组信息处理数据
process_grouping <- function(counts_data, group_col) {
  if (!group_col %in% colnames(counts_data)) {
    stop("指定的分组列不存在于数据中")
  }
  
  # 提取分组信息
  group_info <- counts_data[[group_col]]
  counts_data <- counts_data %>% select(-all_of(group_col))
  
  return(list(counts = counts_data, groups = group_info))
}