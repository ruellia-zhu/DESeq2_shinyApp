# DESeq2 Shiny App

用于 RNA-seq count 矩阵的交互式差异表达分析。当前主版本为 **v1.3.0**：[`DESeq2_shinyApp_v1.3.0.r`](DESeq2_shinyApp_v1.3.0.r)。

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
  "dplyr", "readr", "RColorBrewer", "ggrepel",
  "colourpicker", "rlang"
))
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install("DESeq2")
```

将工作目录设置为本仓库目录，然后运行：

```r
shiny::runApp(".")
# 或直接运行单文件：
shiny::runApp("DESeq2_shinyApp_v1.3.0.r")
# 历史目录兼容入口也启动同一版本：
shiny::runApp("rnaseq-shiny-app")
```

CSV 第一列为唯一的基因 ID，其余列为样品 count 值。请使用 count 矩阵，不要使用 TPM 或 FPKM。

空文件、重复或缺失的 ID/列名、非数值、NA、负数、Inf 均拒绝导入。导入失败时仍使用此前已确认的数据，概览显示当前生效的文件名。

Salmon/Kallisto 非负小数 Counts 可以导入。App 会提示小数值数量，DESeq2 分析时使用 R 的 `round()` 取整；数据筛选和 PCA 保留原始数值。取整后全零的样品或不满足建模要求的分组会给出错误提示。

修改 FC、P 值类型或阈值会直接更新分类、摘要、表格、火山图和下载 CSV，无需重新拟合 DESeq2。重新确认数据、修改分组或应用/重置筛选会清除旧分析结果，需要重新运行分析。

图形宽高表示导出像素。PNG/TIFF 保留 300 dpi，PDF 使用相同物理尺寸（像素数 ÷ 300 英寸）。例如 1200×800 px 对应 4×2.667 英寸。PDF 使用 R 的 Cairo 设备以保留中文标签；运行环境需要支持 `capabilities("cairo")`。Windows PDF 使用微软雅黑，其他系统需安装可供 Cairo 使用的中文字体。

## 文件说明

- `DESeq2_shinyApp_v1.3.0.r`：当前单文件应用；`app.R` 为目录启动入口。
- `local_archive/legacy_v1.1_v1.2/`：本机保存旧版脚本及对应历史说明，已忽略，不上传到仓库。
- `rnaseq-shiny-app/`：兼容启动入口，复用 v1.3.0；旧 UI/Server 存放于 `legacy/`，旧模块保留为历史代码。
- `DESeq2差异分析shinyApp演示.mp4`：演示视频。

## 验证

服务端回归（需要 `testthat`）：

```r
source("tests/regression_v130.R")
```

验证包括输入边界、奇数/偶数样品 PCA、结果失效、实时阈值分类、真实 DESeq2 分析及三个启动入口。若本地归档中存在 v1.2 脚本，还会在相同环境下对照新旧统计结果；没有归档的新克隆仓库也可运行当前版本回归。可通过环境变量 `DESEQ2_V12_BASELINE` 指定其他旧版脚本路径。

真实浏览器回归需要 Playwright 和本机 Edge，执行 `node tests/browser_v130.cjs`。可通过 `RSCRIPT_BIN`、`R_TEST_LIBRARY`、`PLAYWRIGHT_MODULE` 指定现有工具路径；本项目的验证使用 Windows R 4.4.2 和既有 R 库。

导出校验执行 `python tests/verify_exports.py`，需要 Pillow 和 PyMuPDF，检查 PNG/TIFF 像素、PDF 页面尺寸及中文文字。验证输出保存在本地 `validation/v1.3.0/`，不提交到 Git。

本次修复不改变 DESeq2 设计（T 对比 CK）和既有 PCA 预处理方法。详细变更见 [更新日志](CHANGELOG.md)。
