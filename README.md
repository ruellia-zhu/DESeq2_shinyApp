# DESeq2 Shiny App

用于 RNA-seq count 矩阵的交互式差异表达分析。当前主版本为 **v1.4.0**：[`DESeq2_shinyApp_v1.4.0.r`](DESeq2_shinyApp_v1.4.0.r)。

## 功能

- CSV count 矩阵上传即自动校验并导入，支持单行宽表预览与基因筛选。
- 暖米色护眼宽屏界面搭配流萤绿主题与固定底栏（实时显示 App 与当前 `DESeq2` 版本号），绘图画布保持纯白导出视角。
- 样品分组（建议每组至少 3 个生物学重复）及 DESeq2 差异表达分析（带分阶段实时进度条、FC 阈值选择说明、默认展开字段说明）。
- Count 矩阵预览、PCA 质控分析（支持选择高表达 TOP 基因数与配色方案）与高度自定义火山图。
- 图表与数据表一键全屏放大，差异表达结果 CSV 与 300 DPI PNG/TIFF、PDF（矢量图）下载。

## 运行

在 R 中安装所需依赖：

```r
install.packages(c(
  "shiny", "bslib", "DT", "ggplot2",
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
shiny::runApp("DESeq2_shinyApp_v1.4.0.r")
```

交互式环境（如 RStudio）直接运行时，默认在系统外部浏览器宽屏打开（命令行/测试环境可通过环境变量 `SHINY_NO_BROWSER=1` 或 `launch.browser = FALSE` 关闭自动打开浏览器）。

CSV 第一列为唯一的基因 ID，其余列为样品 count 值。请使用 count 矩阵，不要使用 TPM 或 FPKM。

空文件、重复或缺失的 ID/列名、非数值、NA、负数、Inf 均拒绝导入。导入失败时仍使用此前已成功加载的数据，概览显示当前生效的文件名。

Salmon/Kallisto 非负小数 Counts 可以导入。App 会提示小数值数量，DESeq2 分析时使用 R 的 `round()` 取整；数据筛选和 PCA 保留原始数值。取整后全零的样品或不满足建模要求的分组会给出错误提示。

修改 FC、P 值或 Q 值阈值、P 值类型会直接更新分类、摘要、表格、火山图和下载 CSV，无需重新拟合 DESeq2。重新上传有效数据、修改分组或应用/重置筛选会清除旧分析结果，需要重新运行分析。

图形宽高表示导出像素。PNG/TIFF 保留 300 dpi，PDF 矢量图使用相同物理尺寸（像素数 ÷ 300 英寸）。例如 1200×800 px 对应 4×2.667 英寸。PDF 使用 R 的 Cairo 设备以保留中文标签；运行环境需要支持 `capabilities("cairo")`。Windows PDF 使用微软雅黑，其他系统需安装可供 Cairo 使用的中文字体。

## 文件说明

- `DESeq2_shinyApp_v1.4.0.r`：当前单文件应用；`app.R` 为目录启动入口。
- `local_archive/`：本机保存旧版脚本（v1.1/v1.2/v1.3.0）及旧版演示视频，已忽略，不上传到仓库。
- `DESeq2差异分析shinyApp演示.mp4`：v1.4.0 全流程操作演示视频。

## 验证

服务端回归（需要 `testthat`）：

```r
source("tests/regression_v140.R")
```

验证包括输入边界、奇数/偶数样品及不同 TOP 基因数/配色 PCA、结果失效、实时阈值分类、真实 DESeq2 分析及两个启动入口。若本地归档中存在 v1.3.0 脚本，还会在相同环境下对照新旧统计结果；没有归档的新克隆仓库也可运行当前版本回归。可通过环境变量 `DESEQ2_BASELINE` 指定其他旧版脚本路径。

真实浏览器回归需要 Playwright 和本机 Edge，执行 `node tests/browser_v140.cjs`。可通过 `RSCRIPT_BIN`、`R_TEST_LIBRARY`、`PLAYWRIGHT_MODULE` 指定现有工具路径；本项目的验证使用 Windows R 4.4.2 和既有 R 库。

导出校验执行 `python tests/verify_exports.py`，需要 Pillow 和 PyMuPDF，检查 PNG/TIFF 像素、PDF 页面尺寸及中文文字。验证输出保存在本地 `validation/v1.4.0/`，不提交到 Git。

本次升级不改变 DESeq2 设计（T 对比 CK）和既有统计/PCA 核心算法。详细变更见 [更新日志](CHANGELOG.md)。
