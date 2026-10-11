# DESeq2 Shiny App

用于 RNA-seq count 矩阵的交互式差异表达分析。当前主版本为 [`DESeq2_shinyApp_v1.2.r`](DESeq2_shinyApp_v1.2.r)。

## 功能

- CSV count 矩阵导入、预览与基因筛选。
- 样品分组及 DESeq2 差异表达分析。
- PCA 和火山图展示。
- 差异表达结果 CSV 与图形下载。

## 运行

在 R 中安装所需依赖：

```r
install.packages(c(
  "shiny", "shinydashboard", "shinyWidgets", "DT", "plotly", "ggplot2",
  "dplyr", "readr", "viridis", "RColorBrewer", "pheatmap", "ggrepel",
  "colourpicker", "rlang"
))
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install("DESeq2")
```

将工作目录设置为本仓库目录，然后运行：

```r
shiny::runApp("DESeq2_shinyApp_v1.2.r")
```

CSV 第一列为唯一的基因 ID，其余列为样品 count 值。请使用 count 矩阵，不要使用 TPM 或 FPKM。

## 文件说明

- `DESeq2_shinyApp_v1.2.r`：当前单文件应用。
- `DESeq2_shinyApp_v1.1.r`：历史单文件版本。
- `rnaseq-shiny-app/`：历史模块化实现，尚存在入口连接问题，当前请使用 v1.2。
- 根目录的更新说明及修复说明：历史开发记录。
- `DESeq2差异分析shinyApp演示.mp4`：演示视频。

## 当前状态

本次上传保留现有业务实现。2026-10-11 检查确认仍存在结果失效处理、阈值与分类同步、奇数样品数 PCA、PCA 下载对象及输入校验方面的问题，后续修复应另行提交。
