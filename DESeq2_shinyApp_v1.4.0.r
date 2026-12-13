# DESeq2自助分析平台
# version 1.4.0
# last update: 2026-12-11
# Author: Yuntao Zhu
# 作者：朱云涛
# v1.4.0：升级为 bslib 现代科研宽屏工作台（方案A），默认外部宽屏浏览器打开；
#         优化预览/PCA顺序与TOP基因数选择、3重复分组建议、DESeq2多阶段进度条及卡片全屏放大
# v1.3.0：修复状态失效、实时分类、奇数样品PCA、导出及输入校验；统一入口
# v1.2：修改了火山图在p值出现极小值（1e-300）情况下y轴范围异常的现象

library(shiny)
library(bslib)
library(DT)
library(ggplot2)
library(DESeq2)
library(dplyr)
library(readr)
library(RColorBrewer)
library(ggrepel)
library(colourpicker)
library(rlang)  # 添加rlang库以支持!!sym()


APP_VERSION <- "1.4.0"
if (packageVersion("bslib") < "0.5.0") {
  stop(sprintf(
    "DESeq2 Shiny App v%s 需要 bslib >= 0.5.0（当前版本：%s），请运行 install.packages('bslib') 升级。",
    APP_VERSION, as.character(packageVersion("bslib"))
  ), call. = FALSE)
}
DESEQ2_VERSION <- as.character(packageVersion("DESeq2"))
EXPORT_DPI <- 300
options(shiny.maxRequestSize = 100 * 1024^2)

# Keep IDs and headers intact until validation; readr's automatic name repair
# would otherwise hide duplicate sample names and numeric-looking gene IDs.
read_count_matrix <- function(path) {
  df <- suppressWarnings(read_csv(path, col_types = cols(.default = col_character()),
                 name_repair = "minimal", show_col_types = FALSE, progress = FALSE))
  if (ncol(df) < 2 || nrow(df) == 0) stop("文件必须包含基因ID、样品列和至少一行数据")
  if (nrow(problems(df)) > 0) stop("CSV结构错误，请检查行列数量和引号")
  headers <- names(df)
  if (anyNA(headers) || any(trimws(headers) == "") || anyDuplicated(headers)) {
    stop("列名不能为空或重复，请检查基因ID列和样品名")
  }
  ids <- df[[1]]
  if (anyNA(ids) || any(trimws(ids) == "") || anyDuplicated(ids)) {
    stop("基因ID不能缺失、为空或重复")
  }
  counts <- as.data.frame(lapply(df[-1], function(x) {
    suppressWarnings(parse_double(x, na = c("", "NA")))
  }), check.names = FALSE)
  names(counts) <- headers[-1]
  rownames(counts) <- ids
  bad <- which(!is.finite(as.matrix(counts)) | as.matrix(counts) < 0, arr.ind = TRUE)
  if (nrow(bad) > 0) {
    examples <- head(bad, 5)
    positions <- paste(paste0(ids[examples[, 1]], " / ", names(counts)[examples[, 2]]), collapse = "; ")
    stop(paste0("Counts必须为非负有限数值，不能包含NA、Inf或非数值。错误位置：", positions))
  }
  list(counts = counts, fractional_cells = sum(as.matrix(counts) != round(as.matrix(counts))))
}

validate_thresholds <- function(fc, pval, ptype) {
  if (length(fc) != 1 || !is.finite(fc) || fc < 1) stop("FC阈值必须是大于等于1的有限数值")
  if (length(pval) != 1 || !is.finite(pval) || pval <= 0 || pval >= 1) stop("P值阈值必须在0和1之间")
  if (length(ptype) != 1 || !ptype %in% c("padj", "pvalue")) stop("请选择有效的P值类型")
  invisible(TRUE)
}

classify_results <- function(raw_result, fc, pval, ptype) {
  validate_thresholds(fc, pval, ptype)
  df <- raw_result
  df$Regulation <- "NS"
  valid <- is.finite(df$log2FoldChange) & is.finite(df[[ptype]]) & df[[ptype]] < pval
  df$Regulation[valid & df$log2FoldChange > 0 & df$log2FoldChange >= log2(fc)] <- "Up"
  df$Regulation[valid & df$log2FoldChange < 0 & df$log2FoldChange <= -log2(fc)] <- "Down"
  df <- df[, c("Gene_ID", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj", "Regulation")]
  df[order(df[[ptype]], na.last = TRUE), , drop = FALSE]
}

prepare_deseq_input <- function(counts, groups) {
  if (nrow(counts) == 0) stop("当前筛选后没有基因，请降低筛选条件或恢复原始数据")
  if (is.null(groups) || nrow(groups) < 2 || anyDuplicated(groups$Sample) ||
      anyNA(groups$Sample) || !all(groups$Sample %in% names(counts)) ||
      anyNA(groups$Group) || !setequal(unique(groups$Group), c("CK", "T"))) {
    stop("分组无效，请重新确认当前数据中的CK和T样品")
  }
  m <- as.matrix(counts[, groups$Sample, drop = FALSE])
  if (any(!is.finite(m)) || any(m < 0)) stop("分析输入包含非法Counts，请重新导入数据")
  rounded_cells <- sum(m != round(m))
  m <- round(m)
  if (any(m > .Machine$integer.max)) stop("Counts超过DESeq2支持的整数范围")
  zero_samples <- colnames(m)[colSums(m) == 0]
  if (length(zero_samples)) stop(paste("取整后表达量全为0的样品：", paste(zero_samples, collapse = ", ")))
  if (ncol(m) <= 2) stop("两个组各仅1个样品无法估计离散度，请增加生物学重复")
  col_data <- data.frame(Sample = groups$Sample, Group = factor(groups$Group, levels = c("CK", "T")),
                         row.names = groups$Sample)
  list(counts = m, col_data = col_data, rounded_cells = rounded_cells)
}

compute_pca <- function(counts, top_n = 2000) {
  if (length(top_n) != 1 || is.na(top_n)) {
    stop("PCA TOP 基因数必须为不小于 50 的整数或 'all'")
  }
  if (is.character(top_n)) {
    top_str <- trimws(tolower(top_n))
    if (top_str == "all") {
      top_n <- Inf
    } else {
      parsed_top <- suppressWarnings(as.numeric(top_str))
      if (!is.finite(parsed_top)) stop("PCA TOP 基因数必须为不小于 50 的整数或 'all'")
      top_n <- parsed_top
    }
  }
  if (!is.numeric(top_n) || is.na(top_n) || top_n <= 0 ||
      (is.finite(top_n) && (top_n < 50 || top_n != round(top_n)))) {
    stop("PCA TOP 基因数必须为不小于 50 的整数或 'all'")
  }

  m <- as.matrix(counts)
  m <- m[rowSums(m) > 0, , drop = FALSE]
  if (nrow(m) < 50) stop("PCA需要至少50个非零基因，请检查数据或筛选条件")
  m <- m[, colSums(m) > 0, drop = FALSE]
  if (ncol(m) < 2) stop("PCA需要至少2个非零样品")
  if (is.finite(top_n) && nrow(m) > top_n) {
    m <- m[order(rowMeans(m), decreasing = TRUE)[seq_len(top_n)], , drop = FALSE]
  }
  log_counts <- log2(m + 0.1)
  log_counts <- log_counts[is.finite(rowSums(log_counts)), , drop = FALSE]
  gene_vars <- apply(log_counts, 1, var, na.rm = TRUE)
  log_counts <- log_counts[is.finite(gene_vars) & gene_vars > 1e-10, , drop = FALSE]
  if (nrow(log_counts) < 10) stop("PCA有效变异基因不足10个，数据可能为常数或筛选过度")
  scaled <- scale(t(log_counts))
  pca <- if (any(!is.finite(scaled))) prcomp(t(log_counts), scale. = FALSE, center = TRUE) else
    prcomp(scaled, scale. = FALSE, center = FALSE)
  list(scores = data.frame(Sample = rownames(pca$x), PC1 = pca$x[, 1], PC2 = pca$x[, 2]),
       variance = round(100 * summary(pca)$importance[2, 1:2], 1), genes = nrow(log_counts))
}

export_plot <- function(plot, file, width_px, height_px, device) {
  dims <- c(width_px, height_px)
  if (length(dims) != 2 || any(!is.finite(dims)) || any(dims < 400 | dims > 8000) || any(dims != round(dims))) {
    stop("图形宽高必须为400到8000之间的整数像素")
  }
  args <- list(filename = file, plot = plot, width = width_px / EXPORT_DPI,
               height = height_px / EXPORT_DPI, units = "in", dpi = EXPORT_DPI,
               device = device, bg = "white")
  if (device == "tiff") args$compression <- "lzw"
  if (device == "pdf") {
    if (!capabilities("cairo")) stop("当前R环境不支持Cairo PDF，无法保证中文标签正确导出")
    args$device <- grDevices::cairo_pdf
    # Windows Cairo does not fall back from Arial to a CJK font for missing glyphs.
    if (.Platform$OS.type == "windows") args$family <- "Microsoft YaHei"
  }
  do.call(ggsave, args)
}

app_theme <- bs_theme(
  version = 5,
  bg = "#F5F2EB",
  fg = "#2C2A26",
  primary = "#568C87",
  secondary = "#5C564E",
  success = "#568C87",
  info = "#616C8C",
  warning = "#C27803",
  danger = "#D95F18",
  base_font = "Microsoft YaHei, -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif",
  "body-bg" = "#F5F2EB",
  "navbar-bg" = "#FAF8F4",
  "card-bg" = "#FAF8F4",
  "card-cap-bg" = "#FAF8F4",
  "card-border-color" = "#E2DDD3",
  "card-border-radius" = "0.75rem",
  "input-bg" = "#FCFBF8",
  "input-border-color" = "#D6D0C4",
  "accordion-bg" = "#FAF8F4",
  "accordion-button-bg" = "#FAF8F4",
  "accordion-button-active-bg" = "#EFECE4",
  "accordion-button-active-color" = "#3F6D68"
)

page_navbar_compat <- function(..., use_navbar_options = exists("navbar_options", where = asNamespace("bslib"), mode = "function")) {
  args <- list(...)
  if (isTRUE(use_navbar_options)) {
    args$navbar_options <- bslib::navbar_options(bg = "#FAF8F4", theme = "light", underline = FALSE)
  } else {
    args$bg <- "#FAF8F4"
    args$inverse <- FALSE
    if ("underline" %in% names(formals(bslib::page_navbar))) {
      args$underline <- FALSE
    }
  }
  do.call(bslib::page_navbar, args)
}

navset_card_compat <- if (exists("navset_card_underline", where = asNamespace("bslib"), mode = "function")) {
  bslib::navset_card_underline
} else {
  bslib::navset_card_tab
}

plot_output_compat <- function(outputId, width = "auto", height = "auto") {
  args <- list(outputId = outputId, width = width, height = height)
  if ("fill" %in% names(formals(shiny::plotOutput))) {
    args$fill <- FALSE
  }
  do.call(shiny::plotOutput, args)
}

# 定义UI（方案 A：现代研究分析平台）
ui <- page_navbar_compat(
  id = "main_nav",
  title = div(
    class = "brand-title-block",
    div("DESeq2差异分析", class = "brand-title-main"),
    div("Differential Expression", class = "brand-title-sub")
  ),
  window_title = paste0("DESeq2差异分析 v", APP_VERSION),
  theme = app_theme,
  fillable = FALSE,
  fluid = TRUE,

  header = tagList(
    tags$head(
      tags$style(HTML("
        body {
          background-color: #F5F2EB;
          color: #2C2A26;
          min-height: 100vh;
          padding-bottom: 54px;
        }
        .navbar {
          background-color: #FAF8F4 !important;
          border-bottom: 1px solid #E2DDD3 !important;
          box-shadow: 0 1px 3px rgba(44, 42, 38, 0.05);
          padding-top: 0.45rem;
          padding-bottom: 0.45rem;
        }
        .navbar-brand {
          display: flex;
          align-items: center;
          margin-right: 1.5rem;
          padding-top: 0;
          padding-bottom: 0;
        }
        .brand-title-block {
          display: flex;
          flex-direction: column;
          justify-content: center;
        }
        .brand-title-main {
          font-size: 16px;
          font-weight: 700;
          color: #2C2A26;
          line-height: 1.2;
        }
        .brand-title-sub {
          font-size: 11px;
          color: #6B655C;
          letter-spacing: 0.2px;
          line-height: 1.2;
          margin-top: 2px;
        }
        .navbar-nav .nav-link {
          border-radius: 0.5rem;
          padding: 0.42rem 0.85rem !important;
          margin: 0 2px;
          font-weight: 500;
          font-size: 0.9rem;
          color: #5C564E !important;
          transition: background-color 0.15s ease, color 0.15s ease;
        }
        .navbar-nav .nav-link:hover {
          background-color: #EFECE4;
          color: #2C2A26 !important;
        }
        .navbar-nav .nav-link.active {
          background-color: #568C87 !important;
          color: #FAF8F4 !important;
          box-shadow: 0 1px 3px rgba(86, 140, 135, 0.30);
        }
        .status-pill {
          display: inline-flex;
          align-items: center;
          gap: 5px;
          padding: 0.28rem 0.65rem;
          border-radius: 999px;
          font-size: 12px;
          font-weight: 500;
          border: 1px solid #DFD9CE;
          background: #F2EFE7;
          color: #4A463F;
        }
        .status-pill-teal {
          background: #EBF3F2;
          border-color: #BFD7D4;
          color: #3F6D68;
        }
        .status-pill-up {
          background: #FBEAE8;
          border-color: #EFC6C2;
          color: #C83E37;
        }
        .status-pill-down {
          background: #E8F1FA;
          border-color: #C3D9F0;
          color: #2563EB;
        }
        .card {
          background-color: #FAF8F4;
          box-shadow: 0 1px 3px rgba(44, 42, 38, 0.05);
          border-color: #E2DDD3;
        }
        .card-header {
          background-color: #FAF8F4;
          border-bottom: 1px solid #EAE5DB;
          font-weight: 600;
          color: #2C2A26;
        }
        .bslib-sidebar-layout {
          border-radius: 0.75rem;
          border: 1px solid #E2DDD3;
          background-color: #F5F2EB;
        }
        .bslib-sidebar-layout > .sidebar {
          background-color: #FAF8F4;
          border-right: 1px solid #E2DDD3;
        }
        .bslib-sidebar-layout > .sidebar .sidebar-content {
          overflow-x: visible;
        }
        .bslib-sidebar-layout > .main {
          background-color: #F5F2EB;
          padding: 1rem;
        }
        .workbench-page {
          padding: 1rem 1.25rem 1.25rem 1.25rem;
        }
        .callout-tip {
          background-color: #EBF3F2;
          border: 1px solid #C5DCD9;
          border-left: 4px solid #568C87;
          border-radius: 0.5rem;
          padding: 0.75rem 0.9rem;
          font-size: 13px;
          color: #2E524E;
        }
        .callout-warn {
          background-color: #FAF1DF;
          border: 1px solid #EBD5AD;
          border-left: 4px solid #C27803;
          border-radius: 0.5rem;
          padding: 0.75rem 0.9rem;
          font-size: 13px;
          color: #6B4208;
        }
        .callout-muted {
          background-color: #F2EFE7;
          border: 1px solid #DFD9CE;
          border-radius: 0.5rem;
          padding: 0.75rem 0.9rem;
          font-size: 12.5px;
          color: #5C564E;
        }
        .kpi-card {
          background: #FAF8F4;
          border: 1px solid #E2DDD3;
          border-radius: 0.75rem;
          padding: 0.85rem 1rem;
          box-shadow: 0 1px 2px rgba(44, 42, 38, 0.04);
        }
        .kpi-label {
          font-size: 12px;
          color: #6B655C;
          margin-bottom: 0.25rem;
        }
        .kpi-value {
          font-size: 1.35rem;
          font-weight: 700;
          line-height: 1.2;
          font-variant-numeric: tabular-nums;
          color: #2C2A26;
        }
        .plot-stage {
          overflow: auto;
          display: flex;
          justify-content: center;
          align-items: flex-start;
          min-height: 460px;
          background-color: #FFFFFF !important;
          border-radius: 0.5rem;
          padding: 0.75rem;
        }
        .plot-stage .shiny-plot-output {
          flex: 0 0 auto !important;
          width: auto !important;
          height: auto !important;
          max-width: 100%;
        }
        .plot-stage .shiny-plot-output img {
          display: block;
          max-width: 100% !important;
          width: auto !important;
          height: auto !important;
          object-fit: contain;
        }
        .empty-state-box {
          min-height: 360px;
          display: flex;
          flex-direction: column;
          align-items: center;
          justify-content: center;
          text-align: center;
          color: #6B655C;
          padding: 2rem;
          border: 1.5px dashed #CFC9BC;
          border-radius: 0.75rem;
          background: #F2EFE7;
        }
        pre.shiny-text-output {
          background-color: #F2EFE7;
          border: 1px solid #DFD9CE;
          border-radius: 0.5rem;
          padding: 0.75rem;
          font-size: 12.5px;
          color: #2C2A26;
          white-space: pre-wrap;
        }
        .form-control, .form-select, .selectize-input {
          background-color: #FCFBF8 !important;
          border-color: #D6D0C4 !important;
          color: #2C2A26 !important;
        }
        .selectize-dropdown {
          background-color: #FCFBF8 !important;
          border-color: #D6D0C4 !important;
          color: #2C2A26 !important;
        }
        table.dataTable {
          background-color: #FAF8F4 !important;
          color: #2C2A26 !important;
        }
        table.dataTable thead th,
        table.dataTable tbody td {
          white-space: nowrap;
        }
        table.dataTable thead th {
          background-color: #EFECE4 !important;
          color: #2C2A26 !important;
          border-bottom-color: #D6D0C4 !important;
          min-width: 96px;
          padding-left: 12px !important;
          padding-right: 26px !important;
        }
        table.dataTable tbody tr {
          background-color: #FAF8F4 !important;
        }
        table.dataTable.stripe tbody tr.odd,
        table.dataTable.display tbody tr.odd {
          background-color: #F4F1EA !important;
        }
        table.dataTable.hover tbody tr:hover,
        table.dataTable.display tbody tr:hover {
          background-color: #EAE5DA !important;
        }
        .dataTables_wrapper .dataTables_filter input,
        .dataTables_wrapper .dataTables_length select {
          background-color: #FCFBF8 !important;
          border: 1px solid #D6D0C4 !important;
          border-radius: 0.375rem;
          color: #2C2A26 !important;
          padding: 0.25rem 0.5rem;
        }
        .dataTables_wrapper .dataTables_length select {
          padding-right: 1.75rem !important;
          min-width: 4.5rem;
        }
        .accordion-item, .accordion-button, .accordion-body {
          background-color: #FAF8F4;
          color: #2C2A26;
          border-color: #E2DDD3;
        }
        .accordion-button:not(.collapsed) {
          background-color: #EFECE4;
          color: #3F6D68;
        }
        /* Prominent bottom-right progress bar & notifications above fixed footer */
        #shiny-notification-panel {
          top: auto;
          bottom: 56px;
          right: 24px;
          width: auto;
          max-width: 480px;
          z-index: 2000;
        }
        .shiny-notification:has(.progress) {
          min-width: 420px;
          background: #FAF8F4;
          border: 2px solid #568C87;
          border-radius: 0.75rem;
          box-shadow: 0 12px 30px rgba(44, 42, 38, 0.16);
          padding: 1rem 1.15rem;
          opacity: 1;
        }
        .shiny-progress-notification .progress {
          height: 12px;
          border-radius: 999px;
          background-color: #E2DDD3;
          margin-top: 8px;
          margin-bottom: 8px;
        }
        .progress-bar,
        .shiny-progress-notification .progress-bar {
          background-color: #568C87 !important;
          background-image: linear-gradient(45deg, rgba(250,248,244,.25) 25%, transparent 25%, transparent 50%, rgba(250,248,244,.25) 50%, rgba(250,248,244,.25) 75%, transparent 75%, transparent);
          background-size: 1rem 1rem;
          transition: width 0.25s ease;
        }
        .shiny-progress-notification .progress-text {
          font-size: 14px;
          color: #2C2A26;
        }
        .shiny-progress-notification .progress-message {
          font-weight: 700;
          color: #3F6D68;
          display: block;
          margin-bottom: 2px;
        }
        .shiny-progress-notification .progress-detail {
          font-size: 13px;
          color: #5C564E;
        }
        .slim-footer {
          position: fixed;
          bottom: 0;
          left: 0;
          right: 0;
          z-index: 1030;
          background-color: #FAF8F4;
          border-top: 1px solid #E2DDD3;
          padding: 0.55rem 1.5rem;
          font-size: 12px;
          color: #6B655C;
          box-shadow: 0 -1px 4px rgba(44, 42, 38, 0.04);
        }
        .slim-footer a {
          color: #467772;
          text-decoration: none;
        }
        .slim-footer a:hover {
          text-decoration: underline;
        }
        .minicolors-panel {
          z-index: 1080 !important;
        }
        .btn-primary, .btn-success {
          background-color: #568C87 !important;
          border-color: #568C87 !important;
          color: #FAF8F4 !important;
        }
        .btn-primary:hover, .btn-primary:focus, .btn-primary:active,
        .btn-success:hover, .btn-success:focus, .btn-success:active {
          background-color: #467772 !important;
          border-color: #467772 !important;
          color: #FAF8F4 !important;
        }
        .btn-outline-primary {
          color: #467772 !important;
          border-color: #568C87 !important;
        }
        .btn-outline-primary:hover, .btn-outline-primary:focus {
          background-color: #568C87 !important;
          border-color: #568C87 !important;
          color: #FAF8F4 !important;
        }
        .page-item.active .page-link {
          background-color: #568C87 !important;
          border-color: #568C87 !important;
          color: #FAF8F4 !important;
        }
        .shiny-input-container .input-group .btn-file,
        .btn-file {
          background-color: #568C87 !important;
          border-color: #568C87 !important;
          color: #FAF8F4 !important;
          font-weight: 500;
        }
        .shiny-input-container .input-group .btn-file:hover,
        .shiny-input-container .input-group .btn-file:focus,
        .shiny-input-container .input-group .btn-file:active,
        .btn-file:hover, .btn-file:focus, .btn-file:active {
          background-color: #467772 !important;
          border-color: #467772 !important;
          color: #FAF8F4 !important;
        }
      ")),
      tags$script(HTML("
        Shiny.addCustomMessageHandler('toggleRunBtn', function(msg) {
          var btn = document.getElementById('run_deseq');
          if (!btn) return;
          if (msg.disabled) {
            btn.disabled = true;
            btn.dataset.origHtml = btn.innerHTML;
            btn.innerHTML = '<i class=\"fa fa-spinner fa-spin\"></i> DESeq2 计算中...';
          } else {
            btn.disabled = false;
            if (btn.dataset.origHtml) btn.innerHTML = btn.dataset.origHtml;
          }
        });
      "))
    )
  ),

  footer = tags$footer(
    class = "slim-footer",
    div(
      class = "d-flex flex-wrap justify-content-between align-items-center gap-2",
      span("DESeq2差异分析平台 | 作者：朱云涛（北京林业大学园林学院）"),
      span(
        "邮箱：",
        tags$a("yuntaozhu1997@gmail.com", href = "mailto:yuntaozhu1997@gmail.com"),
        "  |  ",
        span(paste0("App v", APP_VERSION, " · DESeq2 v", DESEQ2_VERSION), class = "app-version-badge"),
        "  |  最后更新: 2026-12-11"
      )
    )
  ),

  # 1. 数据导入
  nav_panel(
    title = "1. 数据导入",
    value = "data_import",
    icon = icon("upload"),
    div(
      class = "workbench-page",
      layout_columns(
        col_widths = c(4, 8),
        card(
          card_header("上传 Count 矩阵文件"),
          card_body(
            class = "d-flex flex-column justify-content-between gap-3",
            div(
              fileInput(
                "count_file",
                "上传Count矩阵文件 (CSV格式)，看清楚了是Counts！不是TPM或FPKM！",
                accept = c(".csv"),
                width = "100%"
              ),
              div(
                class = "callout-tip mb-3",
                p("支持最大100MB的文件上传", class = "mb-1 fw-semibold"),
                p("如果是我的配套Salmon分析的结果，文件一般为【salmon_count_matrix.csv】", class = "mb-1"),
                p("如果是我的配套Kallisto分析的结果，文件一般为【estCounts.csv】", class = "mb-0")
              ),
              div(
                class = "callout-muted",
                tags$div("输入矩阵格式要求：", class = "fw-semibold text-dark mb-1"),
                tags$ul(
                  class = "mb-0 ps-3",
                  tags$li("第 1 列为唯一基因 ID，其余列为各样品的 Count 数值。"),
                  tags$li("支持 Salmon/Kallisto 输出的非负小数 Counts（DESeq2 分析时自动 round() 取整）。"),
                  tags$li("空文件、重复/缺失列名或 ID、NA、负数及非数值单元格将被拒绝。")
                )
              )
            ),
            uiOutput("import_status_banner")
          )
        ),
        card(
          full_screen = TRUE,
          card_header(
            class = "d-flex justify-content-between align-items-center",
            span("文件预览"),
            textOutput("uploaded_filename", inline = TRUE)
          ),
          card_body(
            conditionalPanel(
              condition = "output.data_loaded === 'true'",
              DT::dataTableOutput("file_preview")
            ),
            conditionalPanel(
              condition = "output.data_loaded !== 'true'",
              div(
                class = "empty-state-box",
                icon("file-csv", class = "fa-3x mb-3 text-secondary"),
                h5("尚未加载 Count 矩阵文件", class = "text-dark mb-1"),
                p("请在左侧上传 CSV 格式的原始 Counts 文件，校验通过后将自动完成导入并展示预览。", class = "mb-0")
              )
            )
          )
        )
      )
    )
  ),

  # 2. 数据预览与PCA（Count 矩阵表在前，PCA 在后）
  nav_panel(
    title = "2. 数据预览与PCA",
    value = "data_preview",
    icon = icon("table"),
    div(
      class = "workbench-page",
      conditionalPanel(
        condition = "output.data_loaded === 'true'",
        layout_sidebar(
          sidebar = sidebar(
            width = 330,
            open = "desktop",
            h6("Count 矩阵概览", class = "fw-bold mb-2"),
            verbatimTextOutput("data_summary"),
            hr(class = "my-2"),
            h6("数据清洗选项", class = "fw-bold mb-2"),
            checkboxInput("enable_filtering", "启用数据清洗", value = FALSE),
            conditionalPanel(
              condition = "input.enable_filtering",
              div(
                class = "callout-muted mb-2",
                checkboxInput("filter_zero_genes", "排除表达量全部为0的基因", value = TRUE),
                checkboxInput("filter_low_expression", "只保留在指定比例样品中表达量>0的基因", value = FALSE),
                conditionalPanel(
                  condition = "input.filter_low_expression",
                  numericInput("min_sample_percent", "最小样品比例 (%)", value = 50, min = 1, max = 100, step = 1)
                ),
                checkboxInput("filter_by_total", "只保留表达量总和前N的基因", value = FALSE),
                conditionalPanel(
                  condition = "input.filter_by_total",
                  numericInput("top_genes_by_total", "保留基因数量", value = 10000, min = 100, max = 50000, step = 100)
                ),
                checkboxInput("filter_by_mean", "只保留平均表达量大于阈值的基因", value = FALSE),
                conditionalPanel(
                  condition = "input.filter_by_mean",
                  numericInput("min_mean_expression", "最小平均表达量", value = 1, min = 0.1, max = 100, step = 0.1)
                ),
                div(
                  class = "d-flex gap-2 mt-2",
                  actionButton("apply_filtering", "应用筛选条件", class = "btn btn-primary btn-sm flex-fill"),
                  actionButton("reset_filtering", "重置为原始数据", class = "btn btn-outline-secondary btn-sm flex-fill")
                )
              )
            ),
            hr(class = "my-2"),
            h6("PCA 分析与绘图参数", class = "fw-bold mb-2"),
            selectInput(
              "pca_top_genes",
              "PCA 使用的高表达 TOP 基因数",
              choices = list(
                "Top 500（极速）" = "500",
                "Top 1000（快速）" = "1000",
                "Top 2000（默认推荐）" = "2000",
                "Top 5000" = "5000",
                "Top 10000（较慢）" = "10000",
                "全部基因（基因多时极慢，不推荐）" = "all"
              ),
              selected = "2000"
            ),
            div(
              class = "callout-warn mb-2",
              "提示：PCA 默认按平均表达量取前 2000 个基因计算。基因数量选得太多会需要很长时间运算，而且大量低表达或无变化基因对样品整体聚类区分没有必要，一般保持默认 2000（或 500–5000）即可。"
            ),
            layout_columns(
              col_widths = c(6, 6),
              numericInput("pca_width", "图片宽度 (px)", value = 800, min = 400, max = 8000),
              numericInput("pca_height", "图片高度 (px)", value = 800, min = 400, max = 8000)
            ),
            selectInput("pca_theme", "ggplot2主题",
                        choices = list(
                          "theme_minimal" = "minimal",
                          "theme_classic" = "classic",
                          "theme_bw" = "bw",
                          "theme_gray" = "gray",
                          "theme_light" = "light",
                          "theme_dark" = "dark",
                          "theme_void" = "void"
                        ), selected = "minimal"),
            selectInput("pca_colors", "颜色配色",
                        choices = list(
                          "Set1" = "Set1",
                          "Set2" = "Set2",
                          "Dark2" = "Dark2",
                          "Paired" = "Paired",
                          "viridis" = "viridis",
                          "plasma" = "plasma",
                          "inferno" = "inferno"
                        ), selected = "Set1"),
            h6("下载 PCA 图 (PNG 300 DPI / PDF 矢量图)", class = "fw-bold mb-2 mt-2"),
            layout_columns(
              col_widths = c(6, 6),
              downloadButton("download_pca", "PNG", class = "btn btn-primary btn-sm w-100"),
              downloadButton("download_pca_pdf", "PDF (矢量)", class = "btn btn-outline-secondary btn-sm w-100")
            )
          ),
          navset_card_compat(
            id = "preview_tabs",
            full_screen = TRUE,
            nav_panel(
              title = "Count 矩阵表",
              value = "preview_table",
              icon = icon("table"),
              div(class = "pt-2", DT::dataTableOutput("count_table"))
            ),
            nav_panel(
              title = "PCA 质控图",
              value = "preview_pca",
              icon = icon("circle-dot"),
              div(class = "plot-stage pt-2", style = "flex: 0 0 auto;",
                  plot_output_compat("pca_plot", width = "auto", height = "auto"))
            )
          )
        )
      ),
      conditionalPanel(
        condition = "output.data_loaded !== 'true'",
        card(
          card_body(
            div(
              class = "empty-state-box",
              icon("circle-exclamation", class = "fa-3x mb-3 text-danger"),
              h4("请先导入数据", class = "text-danger mb-1"),
              p("请先前往「1. 数据导入」页面上传并确认 Count 矩阵文件。", class = "mb-0")
            )
          )
        )
      )
    )
  ),

  # 3. 样品分组
  nav_panel(
    title = "3. 样品分组",
    value = "sample_grouping",
    icon = icon("users"),
    div(
      class = "workbench-page",
      conditionalPanel(
        condition = "output.data_loaded === 'true'",
        layout_columns(
          col_widths = c(5, 7),
          card(
            card_header("样品分组设置"),
            card_body(
              class = "d-flex flex-column justify-content-between gap-3",
              div(
                h5("请选择要分析的样品并分组：", class = "fw-bold mb-1"),
                p("从所有样品中选择一部分进行差异分析,分为对照组(CK)和实验组(T)", class = "text-muted mb-2"),
                div(
                  class = "callout-tip mb-3",
                  "建议：每组建议至少 3 个生物学重复，以保证离散度估计和统计检验的可靠性。"
                ),
                div(
                  class = "mb-3",
                  tags$label("对照组样品选择 (CK):", class = "form-label fw-semibold", style = "color: #DB5F19;"),
                  selectizeInput("ck_samples",
                                 label = NULL,
                                 choices = NULL,
                                 multiple = TRUE,
                                 width = "100%",
                                 options = list(placeholder = "选择对照组样品"))
                ),
                div(
                  class = "mb-2",
                  tags$label("实验组样品选择 (T):", class = "form-label fw-semibold", style = "color: #467772;"),
                  selectizeInput("t_samples",
                                 label = NULL,
                                 choices = NULL,
                                 multiple = TRUE,
                                 width = "100%",
                                 options = list(placeholder = "选择实验组样品"))
                )
              ),
              div(
                class = "d-flex gap-2 pt-2 border-top",
                actionButton("confirm_groups", "确认分组设置",
                             icon = icon("check"),
                             class = "btn btn-primary btn-lg flex-fill"),
                actionButton("reset_groups", "重置分组",
                             icon = icon("rotate-left"),
                             class = "btn btn-outline-secondary")
              )
            )
          ),
          card(
            full_screen = TRUE,
            card_header("分组预览 (T 对比 CK)"),
            card_body(
              conditionalPanel(
                condition = "output.groups_set === 'true'",
                DT::dataTableOutput("group_preview")
              ),
              conditionalPanel(
                condition = "output.groups_set !== 'true'",
                div(
                  class = "empty-state-box",
                  icon("users", class = "fa-3x mb-3 text-secondary"),
                  h5("尚未确认样品分组", class = "text-dark mb-1"),
                  p("请在左侧分别选择对照组(CK)与实验组(T)样品后，点击「确认分组设置」。", class = "mb-0")
                )
              )
            )
          )
        )
      ),
      conditionalPanel(
        condition = "output.data_loaded !== 'true'",
        card(
          card_body(
            div(
              class = "empty-state-box",
              icon("circle-exclamation", class = "fa-3x mb-3 text-danger"),
              h4("请先导入数据", class = "text-danger mb-1"),
              p("请先前往「1. 数据导入」页面上传并确认 Count 矩阵文件。", class = "mb-0")
            )
          )
        )
      )
    )
  ),

  # 4. 差异分析
  nav_panel(
    title = "4. 差异分析",
    value = "deseq_analysis",
    icon = icon("chart-line"),
    div(
      class = "workbench-page",
      layout_sidebar(
        sidebar = sidebar(
          width = 320,
          open = "desktop",
          h6("DESeq2 差异分析参数", class = "fw-bold mb-2"),
          conditionalPanel(
            condition = "output.groups_set === 'true'",
            numericInput("fc_threshold", "Fold Change阈值", value = 2, min = 1, max = 10, step = 0.5),
            div(
              class = "callout-tip mb-3",
              tags$strong("FC 阈值怎么选？", class = "d-block mb-1"),
              "默认选 2（表达变化达 2 倍及以上）。若样本重复性较好，可略微降低阈值（如 FC ≥ 1.5）以发现更多潜在差异基因；若样本重复性较差或组内波动较大，则应适当提高阈值以减少假阳性。FC 越高，筛选越严格，得到的差异基因数量越少；反之亦然。"
            ),
            selectInput("pvalue_type", "P值类型",
                        choices = list(
                          "调整后P值 (padj/FDR/Q值)" = "padj",
                          "原始P值 (pvalue)" = "pvalue"
                        ), selected = "padj"),
            numericInput("pval_threshold", "P值或Q值阈值", value = 0.05, min = 0.001, max = 0.1, step = 0.01),
            actionButton("run_deseq", "运行DESeq2分析",
                         icon = icon("play"),
                         class = "btn btn-primary btn-lg w-100 mt-2"),
            conditionalPanel(
              condition = "output.deseq_done === 'true'",
              hr(class = "my-3"),
              div(class = "text-success fw-semibold mb-2", icon("circle-check"), " 分析完成！"),
              downloadButton("download_results", "下载差异分析结果", class = "btn btn-outline-primary w-100"),
              div(
                class = "callout-tip mt-3",
                "修改 FC、P 值类型或阈值会直接实时更新统计、表格、火山图和下载 CSV，无需重跑 DESeq2。"
              )
            )
          ),
          conditionalPanel(
            condition = "output.groups_set !== 'true'",
            div(
              class = "callout-warn",
              tags$strong("请先设置样品分组", class = "d-block text-danger mb-1"),
              "完成第 3 步样品分组后，此处将显示 DESeq2 运行参数。"
            )
          )
        ),
        div(
          class = "d-flex flex-column gap-3",
          uiOutput("deseq_kpi_cards"),
          card(
            card_header("差异表达基因统计摘要"),
            card_body(
              verbatimTextOutput("deseq_summary")
            )
          ),
          conditionalPanel(
            condition = "output.deseq_done === 'true'",
            card(
              full_screen = TRUE,
              card_header(
                class = "d-flex flex-wrap justify-content-between align-items-center gap-2",
                span("差异分析结果表格"),
                span("提示：点击基因名称可选择/取消火山图标签（最多50个）", class = "text-muted fw-normal", style = "font-size: 12px;")
              ),
              card_body(
                div(id = "table-loading", style = "display: none; text-align: center; padding: 20px;",
                    tags$i(class = "fa fa-spinner fa-spin fa-2x"),
                    p("正在加载表格数据，请稍候...", style = "margin-top: 10px; color: #666;")),
                DT::dataTableOutput("deseq_results")
              )
            )
          ),
          accordion(
            id = "help_accordion",
            open = "表格列名含义说明",
            accordion_panel(
              title = "表格列名含义说明",
              icon = icon("circle-info"),
              div(
                style = "font-size: 14px; line-height: 1.6;",
                h5("DESeq2差异分析结果表格字段说明：", style = "color: #2c3e50; margin-bottom: 15px;"),
                tags$table(
                  class = "table table-striped table-hover",
                  style = "margin-bottom: 20px;",
                  tags$thead(
                    tags$tr(
                      tags$th("列名", style = "background-color: #568C87; color: #FAF8F4; width: 15%;"),
                      tags$th("含义（中文解释）", style = "background-color: #568C87; color: #FAF8F4; width: 85%;")
                    )
                  ),
                  tags$tbody(
                    tags$tr(
                      tags$td(tags$code("Gene_ID"), style = "font-weight: bold;"),
                      tags$td("基因或转录本的ID（例如转录组组装结果中的Unigene或Contig名称）")
                    ),
                    tags$tr(
                      tags$td(tags$code("baseMean"), style = "font-weight: bold;"),
                      tags$td("该基因在所有样本中的", tags$strong("平均表达量（非标准化）"), "，即所有样本中normalized count的平均值（非对数）")
                    ),
                    tags$tr(
                      tags$td(tags$code("log2FoldChange"), style = "font-weight: bold;"),
                      tags$td("", tags$strong("对数2变换的表达倍数变化"), "，即实验组相对于对照组的表达变化：", tags$br(),
                              "> 0 表示上调，< 0 表示下调。例如 -4 表示表达量减少了 2", tags$sup("4"), " = 16 倍")
                    ),
                    tags$tr(
                      tags$td(tags$code("lfcSE"), style = "font-weight: bold;"),
                      tags$td("log2FoldChange 的标准误（Standard Error），用于计算统计检验值")
                    ),
                    tags$tr(
                      tags$td(tags$code("stat"), style = "font-weight: bold;"),
                      tags$td("Wald统计量，计算方式为 log2FoldChange / lfcSE，用于判断表达变化是否显著")
                    ),
                    tags$tr(
                      tags$td(tags$code("pvalue"), style = "font-weight: bold;"),
                      tags$td("差异表达的原始 p 值，未经过多重假设检验校正")
                    ),
                    tags$tr(
                      tags$td(tags$code("padj"), style = "font-weight: bold;"),
                      tags$td("", tags$strong("调整后的 p 值（FDR）"), "，使用 Benjamini-Hochberg 方法校正后的结果，用于控制假阳性率。通常认为 padj < 0.05 表示显著差异表达")
                    ),
                    tags$tr(
                      tags$td(tags$code("Regulation"), style = "font-weight: bold;"),
                      tags$td("表示该基因在实验组中是", tags$strong("上调 (Up)"), "还是", tags$strong("下调 (Down)"), "，一般根据 log2FoldChange 的正负值判断")
                    )
                  )
                ),
                div(
                  style = "background-color: #EBF3F2; border-left: 4px solid #568C87; padding: 10px; margin-top: 15px;",
                  h6("🔍 使用提示：", style = "color: #3F6D68; margin-bottom: 8px;"),
                  tags$ul(
                    style = "margin-bottom: 5px; color: #2C2A26;",
                    tags$li("点击表格中的基因名称可以选择/取消该基因在火山图中的标签显示"),
                    tags$li("表格支持排序功能，点击列名可以按照该列进行升序/降序排列"),
                    tags$li("使用表格上方的搜索框可以快速查找特定基因"),
                    tags$li("padj 值越小表示差异表达越显著，log2FoldChange 绝对值越大表示表达变化越明显")
                  )
                )
              )
            )
          )
        )
      )
    )
  ),

  # 5. 火山图
  nav_panel(
    title = "5. 火山图",
    value = "visualization",
    icon = icon("chart-bar"),
    div(
      class = "workbench-page",
      conditionalPanel(
        condition = "output.deseq_done === 'true'",
        layout_sidebar(
          sidebar = sidebar(
            width = 350,
            open = "desktop",
            h6("火山图参数", class = "fw-bold mb-2"),
            accordion(
              id = "volcano_param_accordion",
              open = c("尺寸与主题", "颜色与图例", "基因标签"),
              multiple = TRUE,
              accordion_panel(
                title = "尺寸与主题",
                layout_columns(
                  col_widths = c(6, 6),
                  numericInput("volcano_width", "图片宽度 (px)", value = 1200, min = 400, max = 8000),
                  numericInput("volcano_height", "图片高度 (px)", value = 800, min = 400, max = 8000)
                ),
                textInput("volcano_title", "火山图标题", value = "火山图 (Volcano Plot)"),
                selectInput("volcano_theme", "ggplot2主题",
                            choices = list(
                              "theme_minimal" = "minimal",
                              "theme_classic" = "classic",
                              "theme_bw" = "bw",
                              "theme_gray" = "gray",
                              "theme_light" = "light",
                              "theme_dark" = "dark"
                            ), selected = "minimal")
              ),
              accordion_panel(
                title = "颜色与图例",
                colourpicker::colourInput("up_color", "上调基因颜色", value = "#e74c3c"),
                colourpicker::colourInput("down_color", "下调基因颜色", value = "#3498db"),
                colourpicker::colourInput("ns_color", "非显著基因颜色", value = "#95a5a6"),
                numericInput("point_size", "点大小", value = 1, min = 0.1, max = 10, step = 0.1),
                checkboxInput("show_threshold_labels", "显示阈值标签", value = TRUE),
                textInput("legend_title", "图例标题", value = "调控方向"),
                selectInput("legend_position", "图例位置",
                            choices = list(
                              "底部" = "bottom",
                              "顶部" = "top",
                              "左侧" = "left",
                              "右侧" = "right",
                              "无图例" = "none"
                            ), selected = "bottom")
              ),
              accordion_panel(
                title = "基因标签",
                checkboxInput("show_labels", "显示TOP基因标签", value = FALSE),
                conditionalPanel(
                  condition = "input.show_labels",
                  numericInput("top_genes", "标签基因数量", value = 10, min = 1, max = 100)
                ),
                checkboxInput("show_custom_labels", "显示自选基因标签", value = FALSE),
                conditionalPanel(
                  condition = "input.show_custom_labels",
                  colourpicker::colourInput("custom_label_color", "自选基因标签颜色", value = "#ff6b6b"),
                  h6("基因搜索和选择:", class = "mt-2 mb-1"),
                  div(
                    class = "callout-muted",
                    textInput("gene_search", "搜索基因 (支持部分匹配):",
                              placeholder = "输入基因名称进行搜索"),
                    uiOutput("gene_search_results"),
                    hr(class = "my-2"),
                    h6("已选择的基因:", class = "mb-1"),
                    uiOutput("selected_genes_display"),
                    actionButton("clear_selected_genes", "清空选择",
                                 class = "btn btn-outline-secondary btn-sm mt-2")
                  )
                )
              )
            ),
            hr(class = "my-2"),
            h6("下载选项 (PNG/TIFF 300 DPI · PDF 矢量图)", class = "fw-bold mb-2"),
            layout_columns(
              col_widths = c(4, 4, 4),
              downloadButton("download_volcano_png", "PNG", class = "btn btn-primary btn-sm w-100"),
              downloadButton("download_volcano_tiff", "TIFF", class = "btn btn-outline-secondary btn-sm w-100"),
              downloadButton("download_volcano_pdf", "PDF (矢量)", class = "btn btn-outline-secondary btn-sm w-100")
            )
          ),
          card(
            full_screen = TRUE,
            card_header(
              class = "d-flex flex-wrap justify-content-between align-items-center gap-2",
              span("火山图实时画布（可折叠左侧参数栏，或点击右下角全屏放大）"),
              uiOutput("volcano_header_badge")
            ),
            card_body(
              fillable = FALSE,
              class = "plot-stage",
              plot_output_compat("volcano_plot", width = "auto", height = "auto")
            )
          )
        )
      ),
      conditionalPanel(
        condition = "output.deseq_done !== 'true'",
        card(
          card_body(
            div(
              class = "empty-state-box",
              icon("chart-bar", class = "fa-3x mb-3 text-danger"),
              h4("请先完成差异分析", class = "text-danger mb-1"),
              p("请先完成第 1–4 步并运行 DESeq2 分析，随后即可在此高度自定义并导出火山图。", class = "mb-0")
            )
          )
        )
      )
    )
  ),

  nav_spacer(),
  nav_item(uiOutput("navbar_status"))
)

# 定义Server
server <- function(input, output, session) {
  values <- reactiveValues(
    count_data = NULL, original_count_data = NULL, sample_groups = NULL,
    raw_deseq_result = NULL, analysis_metadata = NULL, pca_data = NULL,
    pca_error = "请先导入数据", data_filename = NULL,
    import_error = NULL, import_fractional_cells = 0,
    selected_genes_for_label = character(0)
  )

  invalidate_analysis <- function(clear_groups = FALSE) {
    values$raw_deseq_result <- NULL
    values$analysis_metadata <- NULL
    values$selected_genes_for_label <- character(0)
    if (clear_groups) {
      values$sample_groups <- NULL
      updateSelectizeInput(session, "ck_samples", selected = character(0))
      updateSelectizeInput(session, "t_samples", selected = character(0))
    }
  }

  deseq_result <- reactive({
    if (is.null(values$raw_deseq_result)) return(NULL)
    validation_error <- tryCatch({
      validate_thresholds(input$fc_threshold, input$pval_threshold, input$pvalue_type)
      NULL
    }, error = function(e) conditionMessage(e))
    shiny::validate(shiny::need(is.null(validation_error), validation_error))
    classify_results(values$raw_deseq_result, input$fc_threshold, input$pval_threshold, input$pvalue_type)
  })

  # 顶部状态徽章
  output$navbar_status <- renderUI({
    file_pill <- if (is.null(values$data_filename)) {
      span(class = "status-pill", "未导入数据")
    } else {
      span(class = "status-pill status-pill-teal", paste0("● ", values$data_filename))
    }

    group_pill <- if (is.null(values$sample_groups)) {
      NULL
    } else {
      n_ck <- sum(values$sample_groups$Group == "CK")
      n_t <- sum(values$sample_groups$Group == "T")
      span(class = "status-pill", paste0("T(", n_t, ") vs CK(", n_ck, ")"))
    }

    deg_pills <- if (is.null(deseq_result())) {
      NULL
    } else {
      df <- deseq_result()
      tagList(
        span(class = "status-pill status-pill-up", paste0("↑ ", sum(df$Regulation == "Up"))),
        span(class = "status-pill status-pill-down", paste0("↓ ", sum(df$Regulation == "Down")))
      )
    }

    div(class = "d-flex flex-wrap align-items-center gap-2", file_pill, group_pill, deg_pills)
  })

  # 差异分析 KPI 指标卡
  output$deseq_kpi_cards <- renderUI({
    df <- deseq_result()
    if (is.null(df)) return(NULL)
    groups <- values$analysis_metadata$sample_groups
    total <- nrow(df)
    n_up <- sum(df$Regulation == "Up")
    n_down <- sum(df$Regulation == "Down")
    n_ck <- sum(groups$Group == "CK")
    n_t <- sum(groups$Group == "T")
    layout_columns(
      col_widths = c(3, 3, 3, 3),
      div(class = "kpi-card",
          div(class = "kpi-label", "参与分析基因数"),
          div(class = "kpi-value text-dark", format(total, big.mark = ","))),
      div(class = "kpi-card", style = "border-color: #fecaca;",
          div(class = "kpi-label text-danger", "显著上调 (Up)"),
          div(class = "kpi-value text-danger", format(n_up, big.mark = ","))),
      div(class = "kpi-card", style = "border-color: #bfdbfe;",
          div(class = "kpi-label text-primary", "显著下调 (Down)"),
          div(class = "kpi-value", style = "color: #2563eb;", format(n_down, big.mark = ","))),
      div(class = "kpi-card", style = "border-color: #BFD7D4;",
          div(class = "kpi-label", "当前对比分组"),
          div(class = "kpi-value", style = "color: #3F6D68; font-size: 1.05rem; padding-top: 4px;",
              paste0("T(", n_t, ") vs CK(", n_ck, ")")))
    )
  })

  output$volcano_header_badge <- renderUI({
    req(deseq_result())
    span(
      class = "status-pill status-pill-teal",
      paste0("FC ≥ ", input$fc_threshold, " · ", input$pvalue_type, " < ", input$pval_threshold)
    )
  })

  # 文件上传即自动校验并导入（无需二次点击确认）
  output$file_uploaded <- renderText({
    if (!is.null(values$original_count_data)) "true" else "false"
  })
  outputOptions(output, 'file_uploaded', suspendWhenHidden = FALSE)

  output$uploaded_filename <- renderText({
    if (is.null(values$data_filename)) return("等待上传")
    paste("当前已加载文件:", values$data_filename)
  })

  output$import_status_banner <- renderUI({
    if (!is.null(values$import_error)) {
      return(div(class = "callout-warn border-danger text-danger", values$import_error))
    }
    if (is.null(values$original_count_data)) return(NULL)
    msg <- paste0(
      "已自动加载：", values$data_filename,
      "（", nrow(values$original_count_data), " 个基因 × ", ncol(values$original_count_data), " 个样品）"
    )
    if (isTRUE(values$import_fractional_cells > 0)) {
      msg <- paste0(msg, "；含 ", values$import_fractional_cells, " 个小数 Counts（DESeq2 分析时自动 round() 取整）。")
    }
    div(class = "callout-tip", icon("circle-check"), " ", msg)
  })

  # 文件预览 - 直接展示已校验通过的原始矩阵，并保证列宽充足
  output$file_preview <- DT::renderDataTable({
    req(values$original_count_data)
    df <- cbind(Gene_ID = rownames(values$original_count_data), values$original_count_data)
    DT::datatable(df,
                  options = list(scrollX = TRUE, pageLength = 10, autoWidth = FALSE),
                  rownames = FALSE)
  })

  # Import is transactional: rejected files do not replace confirmed data.
  observeEvent(input$count_file, {
    req(input$count_file)
    tryCatch({
      imported <- read_count_matrix(input$count_file$datapath)
      invalidate_analysis(clear_groups = TRUE)
      values$count_data <- imported$counts
      values$original_count_data <- imported$counts
      values$data_filename <- input$count_file$name
      values$import_error <- NULL
      values$import_fractional_cells <- imported$fractional_cells
      sample_names <- colnames(imported$counts)
      updateSelectizeInput(session, "ck_samples", choices = sample_names, selected = character(0), server = FALSE)
      updateSelectizeInput(session, "t_samples", choices = sample_names, selected = character(0), server = FALSE)
      if (imported$fractional_cells > 0) {
        showNotification(paste0("导入成功：含", imported$fractional_cells,
          "个小数Counts，DESeq2分析时将使用round()取整；筛选和PCA保留原始数值。"), duration = 10)
      } else showNotification("数据已自动校验并导入成功！", type = "message", duration = 3)
    }, error = function(e) {
      retained <- if (is.null(values$data_filename)) "尚无已确认数据" else paste("仍使用已确认数据：", values$data_filename)
      err_msg <- paste("数据导入失败：", conditionMessage(e), retained)
      values$import_error <- err_msg
      showNotification(err_msg, type = "error", duration = 10)
    })
  })

  # 数据加载状态
  output$data_loaded <- renderText({
    if (!is.null(values$count_data)) "true" else "false"
  })
  outputOptions(output, 'data_loaded', suspendWhenHidden = FALSE)

  # 数据概览 - 添加数据质量信息
  output$data_summary <- renderText({
    req(values$count_data)

    total_genes <- nrow(values$count_data)
    total_samples <- ncol(values$count_data)
    zero_genes <- sum(rowSums(values$count_data, na.rm = TRUE) == 0)
    na_genes <- sum(apply(values$count_data, 1, function(x) any(is.na(x))))
    zero_samples <- sum(colSums(values$count_data, na.rm = TRUE) == 0)

    paste(
      "当前已确认文件:", values$data_filename, "\n",
      "基因数量:", total_genes, "\n",
      "样品数量:", total_samples, "\n",
      "全零基因:", zero_genes, paste0("(", if (total_genes > 0) round(zero_genes/total_genes*100, 1) else 0, "%)"), "\n",
      "包含NA的基因:", na_genes, paste0("(", if (total_genes > 0) round(na_genes/total_genes*100, 1) else 0, "%)"), "\n",
      "全零样品:", zero_samples, "\n",
      "样品名称:", paste(colnames(values$count_data), collapse = ", ")
    )
  })

  # 显示count表格 - 显示完整数据
  output$count_table <- DT::renderDataTable({
    req(values$count_data)
    df <- cbind(Gene_ID = rownames(values$count_data), values$count_data)
    DT::datatable(df, options = list(scrollX = TRUE, pageLength = 15, autoWidth = FALSE), rownames = FALSE)
  })

  # 数据清洗功能
  observeEvent(input$apply_filtering, {
    req(values$original_count_data)

    withProgress(message = "正在应用数据清洗条件...", value = 0, {
      tryCatch({
        filtered_data <- values$original_count_data
        incProgress(0.2, detail = "开始筛选...")

        filter_log <- c()
        original_genes <- nrow(filtered_data)

        if (input$filter_zero_genes) {
          incProgress(0.1, detail = "排除全零基因...")
          row_sums <- rowSums(filtered_data, na.rm = TRUE)
          filtered_data <- filtered_data[row_sums > 0, , drop = FALSE]
          filter_log <- c(filter_log, paste("排除全零基因：", original_genes - nrow(filtered_data), "个"))
        }

        if (input$filter_low_expression) {
          incProgress(0.2, detail = "样品表达量筛选...")
          before_filter <- nrow(filtered_data)
          min_samples <- ceiling(ncol(filtered_data) * input$min_sample_percent / 100)
          expressed_samples <- rowSums(filtered_data > 0, na.rm = TRUE)
          filtered_data <- filtered_data[expressed_samples >= min_samples, , drop = FALSE]
          filter_log <- c(filter_log, paste("样品表达量筛选：排除", before_filter - nrow(filtered_data), "个基因"))
        }

        if (input$filter_by_total) {
          incProgress(0.2, detail = "表达量总和筛选...")
          before_filter <- nrow(filtered_data)
          if (nrow(filtered_data) > input$top_genes_by_total) {
            row_sums <- rowSums(filtered_data, na.rm = TRUE)
            top_genes_idx <- order(row_sums, decreasing = TRUE)[1:input$top_genes_by_total]
            filtered_data <- filtered_data[top_genes_idx, , drop = FALSE]
            filter_log <- c(filter_log, paste("表达量总和筛选：保留前", input$top_genes_by_total, "个基因"))
          }
        }

        if (input$filter_by_mean) {
          incProgress(0.2, detail = "平均表达量筛选...")
          before_filter <- nrow(filtered_data)
          row_means <- rowMeans(filtered_data, na.rm = TRUE)
          filtered_data <- filtered_data[row_means >= input$min_mean_expression, , drop = FALSE]
          filter_log <- c(filter_log, paste("平均表达量筛选：排除", before_filter - nrow(filtered_data), "个基因"))
        }

        invalidate_analysis()
        values$count_data <- filtered_data

        incProgress(1, detail = "完成!")

        final_genes <- nrow(filtered_data)
        if (final_genes == 0) showNotification("筛选后没有基因，旧分析结果已清除，请降低筛选条件或恢复原始数据", type = "warning", duration = 8)
        filter_summary <- paste(c(
          paste("筛选完成! 原始基因数:", original_genes),
          paste("筛选后基因数:", final_genes),
          paste("保留比例:", round(final_genes/original_genes*100, 1), "%"),
          filter_log
        ), collapse = "\n")

        showNotification(filter_summary, type = "message", duration = 5)

      }, error = function(e) {
        showNotification(paste("数据筛选失败：", e$message), type = "error", duration = 5)
      })
    })
  })

  # 重置为原始数据
  observeEvent(input$reset_filtering, {
    req(values$original_count_data)
    invalidate_analysis()
    values$count_data <- values$original_count_data
    showNotification("已重置为原始数据", type = "message", duration = 3)
  })

  # PCA 计算（响应 count_data 或 TOP 基因数变化）
  observeEvent(list(values$count_data, input$pca_top_genes), {
    if (is.null(values$count_data)) {
      values$pca_data <- NULL
      values$pca_error <- "请先导入数据"
      return()
    }
    values$pca_data <- NULL
    values$pca_error <- NULL
    top_n <- input$pca_top_genes %||% "2000"
    withProgress(message = "正在计算 PCA...", value = 0.25, {
      tryCatch({
        setProgress(0.5, detail = paste0("选取高表达基因 (TOP: ", top_n, ")..."))
        values$pca_data <- compute_pca(values$count_data, top_n = top_n)
        setProgress(1, detail = "PCA 计算完成")
      }, error = function(e) values$pca_error <- conditionMessage(e))
    })
  })

  pca_plot_object <- reactive({
    shiny::validate(shiny::need(!is.null(values$pca_data), values$pca_error %||% "PCA尚未完成"))
    scores <- values$pca_data$scores
    pal <- input$pca_colors %||% "Set1"
    has_groups <- !is.null(values$sample_groups) && nrow(values$sample_groups) > 0
    if (has_groups) {
      grp_map <- setNames(values$sample_groups$Group, values$sample_groups$Sample)
      scores$ColorGroup <- unname(grp_map[scores$Sample])
      scores$ColorGroup[is.na(scores$ColorGroup)] <- "未分组"
      scores$ColorGroup <- factor(scores$ColorGroup,
                                  levels = intersect(c("CK", "T", "未分组"), unique(scores$ColorGroup)))
    } else {
      scores$ColorGroup <- factor(scores$Sample, levels = scores$Sample)
    }

    n_levels <- nlevels(scores$ColorGroup)
    color_scale <- if (pal %in% c("viridis", "plasma", "inferno")) {
      scale_color_viridis_d(option = pal)
    } else {
      max_n <- switch(pal, Set1 = 9, Set2 = 8, Dark2 = 8, Paired = 12, 8)
      base_cols <- RColorBrewer::brewer.pal(max(3, min(n_levels, max_n)), pal)
      cols <- if (n_levels <= length(base_cols)) base_cols[seq_len(n_levels)] else grDevices::colorRampPalette(base_cols)(n_levels)
      scale_color_manual(values = cols)
    }

    p <- ggplot(scores, aes(x = PC1, y = PC2, color = ColorGroup)) +
      geom_point(size = 3, alpha = 0.88, show.legend = has_groups) +
      geom_text_repel(aes(label = Sample), size = 3.5, show.legend = FALSE) +
      color_scale +
      labs(
        x = paste0("PC1 (", values$pca_data$variance[1], "%)"),
        y = paste0("PC2 (", values$pca_data$variance[2], "%)"),
        title = "PCA分析",
        subtitle = paste0("使用高表达基因数: ", values$pca_data$genes),
        color = "分组"
      )
    theme_fun <- switch(input$pca_theme, minimal = theme_minimal, classic = theme_classic,
      bw = theme_bw, gray = theme_gray, light = theme_light, dark = theme_dark, void = theme_void)
    req(theme_fun)
    p + theme_fun() +
      theme(
        plot.title = element_text(hjust = 0.5, size = 15, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, size = 11, color = "#475569"),
        legend.position = if (has_groups) "bottom" else "none"
      )
  })

  output$pca_plot <- renderPlot({
    pca_plot_object()
  }, width = function() input$pca_width, height = function() input$pca_height, bg = "white")

  output$download_pca <- downloadHandler(
    filename = function() paste0("PCA_plot_v", APP_VERSION, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".png"),
    content = function(file) {
      req(values$pca_data)
      export_plot(pca_plot_object(), file, input$pca_width, input$pca_height, "png")
    }
  )

  output$download_pca_pdf <- downloadHandler(
    filename = function() paste0("PCA_plot_v", APP_VERSION, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".pdf"),
    content = function(file) {
      req(values$pca_data)
      export_plot(pca_plot_object(), file, input$pca_width, input$pca_height, "pdf")
    }
  )

  # 重置分组按钮
  observeEvent(input$reset_groups, {
    invalidate_analysis(clear_groups = TRUE)
    updateSelectizeInput(session, "ck_samples", selected = character(0))
    updateSelectizeInput(session, "t_samples", selected = character(0))
    showNotification("分组已重置", type = "message", duration = 3)
  })

  # 确认分组设置 - 使用selectizeInput
  observeEvent(input$confirm_groups, {
    req(values$count_data)

    ck_samples <- input$ck_samples
    t_samples <- input$t_samples

    if (is.null(ck_samples) || length(ck_samples) == 0) {
      showNotification("请至少选择一个对照组(CK)样品", type = "error", duration = 5)
      return()
    }

    if (is.null(t_samples) || length(t_samples) == 0) {
      showNotification("请至少选择一个实验组(T)样品", type = "error", duration = 5)
      return()
    }

    overlap_samples <- intersect(ck_samples, t_samples)
    if (length(overlap_samples) > 0) {
      showNotification(paste("以下样品不能同时属于两个组：", paste(overlap_samples, collapse = ", ")),
                       type = "error", duration = 5)
      return()
    }

    selected_samples <- c(ck_samples, t_samples)
    groups <- c(rep("CK", length(ck_samples)), rep("T", length(t_samples)))

    sample_info <- data.frame(
      Sample = selected_samples,
      Group = groups,
      stringsAsFactors = FALSE
    )

    if (!all(selected_samples %in% names(values$count_data))) {
      showNotification("分组含有当前数据中不存在的样品，请重新选择", type = "error")
      return()
    }
    invalidate_analysis()
    values$sample_groups <- sample_info
    showNotification(paste("分组设置成功！选择了", length(selected_samples), "个样品进行分析",
                           "（对照组:", length(ck_samples), "个,实验组:", length(t_samples), "个）"),
                     type = "message", duration = 3)
  })

  # 分组设置状态
  output$groups_set <- renderText({
    if (!is.null(values$sample_groups)) "true" else "false"
  })
  outputOptions(output, 'groups_set', suspendWhenHidden = FALSE)

  # 分组预览
  output$group_preview <- DT::renderDataTable({
    req(values$sample_groups)
    DT::datatable(values$sample_groups, options = list(pageLength = 10), rownames = FALSE)
  })

  # 运行 DESeq2 分析（分阶段实时进度条）
  observeEvent(input$run_deseq, {
    invalidate_analysis()
    req(values$count_data, values$sample_groups)
    session$sendCustomMessage("toggleRunBtn", list(disabled = TRUE))
    on.exit(session$sendCustomMessage("toggleRunBtn", list(disabled = FALSE)), add = TRUE)

    withProgress(message = "DESeq2 差异分析进行中", value = 0.05, {
      tryCatch({
        setProgress(0.08, detail = "校验阈值与输入数据...")
        validate_thresholds(input$fc_threshold, input$pval_threshold, input$pvalue_type)
        prepared <- prepare_deseq_input(values$count_data, values$sample_groups)

        setProgress(0.18, detail = "构建 DESeqDataSet 对象...")
        dds <- DESeqDataSetFromMatrix(countData = prepared$counts, colData = prepared$col_data, design = ~ Group)

        setProgress(0.28, detail = "开始拟合 DESeq2 负二项分布模型...")
        dds <- withCallingHandlers(
          DESeq(dds),
          message = function(m) {
            txt <- conditionMessage(m)
            if (grepl("estimating size factors", txt, ignore.case = TRUE)) {
              setProgress(0.35, detail = "步骤 1/5：估算文库大小因子 (Size Factors)...")
            } else if (grepl("estimating dispersions", txt, ignore.case = TRUE)) {
              setProgress(0.48, detail = "步骤 2/5：开始估算基因离散度...")
            } else if (grepl("gene-wise dispersion estimates", txt, ignore.case = TRUE)) {
              setProgress(0.58, detail = "步骤 3/5：计算单基因离散度...")
            } else if (grepl("mean-dispersion relationship", txt, ignore.case = TRUE)) {
              setProgress(0.68, detail = "步骤 3/5：拟合均值-离散度关系...")
            } else if (grepl("final dispersion estimates", txt, ignore.case = TRUE)) {
              setProgress(0.78, detail = "步骤 4/5：收敛最终离散度估计...")
            } else if (grepl("fitting model and testing", txt, ignore.case = TRUE)) {
              setProgress(0.88, detail = "步骤 5/5：拟合模型并执行 Wald 检验...")
            } else if (grepl("replacing outliers", txt, ignore.case = TRUE)) {
              setProgress(0.93, detail = "替换异常离群值并重新检验...")
            }
          }
        )

        setProgress(0.95, detail = "整理差异表达结果与阈值分类...")
        res <- results(dds, contrast = c("Group", "T", "CK"))
        raw_result <- as.data.frame(res)
        raw_result$Gene_ID <- rownames(raw_result)
        values$analysis_metadata <- list(sample_groups = values$sample_groups,
          filename = values$data_filename, rounded_cells = prepared$rounded_cells,
          analyzed_at = Sys.time(), deseq2_version = as.character(packageVersion("DESeq2")))
        values$raw_deseq_result <- raw_result
        setProgress(1, detail = "分析完成!")
        showNotification("DESeq2分析完成！修改阈值可直接更新结果，无需重新分析。", type = "message", duration = 5)
      }, error = function(e) {
        invalidate_analysis()
        showNotification(paste("DESeq2分析失败：", conditionMessage(e)), type = "error", duration = 8)
      })
    })
  })

  # DESeq2完成状态
  output$deseq_done <- renderText({
    if (!is.null(values$raw_deseq_result)) "true" else "false"
  })
  outputOptions(output, 'deseq_done', suspendWhenHidden = FALSE)

  output$deseq_summary <- renderText({
    df <- deseq_result()
    if (is.null(df)) return("请先完成差异分析")
    metadata <- values$analysis_metadata
    groups <- metadata$sample_groups
    total <- nrow(df)
    n <- vapply(c("Up", "Down", "NS"), function(direction) sum(df$Regulation == direction), integer(1))
    paste(
      "=== DESeq2差异分析摘要 ===",
      paste("App版本：", APP_VERSION, "| DESeq2版本：", metadata$deseq2_version),
      paste("分析文件：", metadata$filename),
      paste("对照组(CK):", paste(groups$Sample[groups$Group == "CK"], collapse = ", ")),
      paste("实验组(T):", paste(groups$Sample[groups$Group == "T"], collapse = ", ")),
      paste("参与分析的基因数:", total),
      paste("显著上调基因:", n[["Up"]], paste0("(", round(n[["Up"]] / total * 100, 2), "%)")),
      paste("显著下调基因:", n[["Down"]], paste0("(", round(n[["Down"]] / total * 100, 2), "%)")),
      paste("非显著差异基因:", n[["NS"]], paste0("(", round(n[["NS"]] / total * 100, 2), "%)")),
      paste("统计值缺失的基因数:", sum(!is.finite(df[[input$pvalue_type]])), "（兼容归入NS，不代表已通过统计检验）"),
      paste("分析输入取整单元格数:", metadata$rounded_cells),
      paste("阈值设置: FC ≥", input$fc_threshold, "|", input$pvalue_type, "<", input$pval_threshold),
      sep = "\n"
    )
  })

  # 创建格式化后的数据用于表格显示
  formatted_deseq_data <- reactive({
    req(deseq_result())

    df <- deseq_result()
    df$baseMean <- round(df$baseMean, 2)
    df$log2FoldChange <- round(df$log2FoldChange, 3)
    df$lfcSE <- round(df$lfcSE, 3)
    df$stat <- round(df$stat, 3)
    df$pvalue <- formatC(df$pvalue, format = "e", digits = 3)
    df$padj <- formatC(df$padj, format = "e", digits = 3)

    return(df)
  })

  # DESeq2结果表格 - 优化渲染性能
  output$deseq_results <- DT::renderDataTable({
    req(formatted_deseq_data())

    df <- formatted_deseq_data()

    dt <- DT::datatable(df,
                        options = list(
                          scrollX = TRUE,
                          pageLength = 15,
                          lengthMenu = c(10, 15, 25, 50, 100),
                          processing = TRUE,
                          deferRender = TRUE,
                          scroller = FALSE,
                          dom = 'lfrtip',
                          columnDefs = list(
                            list(className = 'dt-center', targets = c(2,3,4,5,6,7)),
                            list(width = '80px', targets = c(1,2,3,4,5,6,7)),
                            list(width = '120px', targets = 0)
                          )
                        ),
                        selection = 'none',
                        class = 'cell-border stripe hover',
                        rownames = FALSE)

    dt <- dt %>%
      DT::formatStyle('Regulation',
                      backgroundColor = DT::styleEqual(c('Up', 'Down', 'NS'),
                                                       c('#FBEAE8', '#E8F1FA', '#EFECE4')),
                      fontWeight = DT::styleEqual(c('Up', 'Down'), c('bold', 'bold')))

    if (length(values$selected_genes_for_label) > 0) {
      dt <- dt %>%
        DT::formatStyle('Gene_ID',
                        cursor = 'pointer',
                        backgroundColor = DT::styleEqual(values$selected_genes_for_label,
                                                         rep('#fff3cd', length(values$selected_genes_for_label))))
    } else {
      dt <- dt %>%
        DT::formatStyle('Gene_ID', cursor = 'pointer')
    }

    return(dt)
  })

  # 基因搜索结果
  output$gene_search_results <- renderUI({
    req(deseq_result(), input$gene_search)

    search_term <- trimws(input$gene_search)
    if (search_term == "" || nchar(search_term) < 2) {
      return(p("请输入至少2个字符进行搜索", style = "color: #666; font-size: 12px;"))
    }

    gene_ids <- deseq_result()$Gene_ID
    matching_indices <- grep(search_term, gene_ids, ignore.case = TRUE, fixed = FALSE)
    matching_genes <- gene_ids[matching_indices]

    if (length(matching_genes) == 0) {
      return(p("未找到匹配的基因", style = "color: #888; font-size: 12px;"))
    }

    max_display <- 15
    if (length(matching_genes) > max_display) {
      matching_genes <- matching_genes[1:max_display]
      warning_text <- p(paste("找到", length(matching_indices), "个匹配，仅显示前", max_display, "个"),
                        style = "color: #dc2626; font-size: 12px;")
    } else {
      warning_text <- NULL
    }

    gene_buttons <- lapply(matching_genes, function(gene_id) {
      is_selected <- gene_id %in% values$selected_genes_for_label
      button_class <- if (is_selected) "btn btn-success btn-sm" else "btn btn-outline-primary btn-sm"
      button_style <- "margin: 2px; padding: 2px 8px; font-size: 12px;"

      actionButton(
        inputId = paste0("select_gene_", gsub("[^A-Za-z0-9]", "_", gene_id)),
        label = gene_id,
        class = button_class,
        style = button_style,
        onclick = paste0("Shiny.setInputValue('gene_toggle', '", gene_id, "', {priority: 'event'});")
      )
    })

    div(
      warning_text,
      div(gene_buttons, style = "max-height: 120px; overflow-y: auto; padding: 4px;")
    )
  })

  # 处理基因选择/取消
  observeEvent(input$gene_toggle, {
    gene_id <- input$gene_toggle

    if (gene_id %in% values$selected_genes_for_label) {
      values$selected_genes_for_label <- setdiff(values$selected_genes_for_label, gene_id)
      showNotification(paste("已取消选择:", gene_id), type = "message", duration = 1)
    } else {
      if (length(values$selected_genes_for_label) < 50) {
        values$selected_genes_for_label <- c(values$selected_genes_for_label, gene_id)
        showNotification(paste("已选择:", gene_id), type = "message", duration = 1)
      } else {
        showNotification("最多只能选择50个基因进行标记", type = "warning", duration = 3)
      }
    }
  })

  # 显示已选择的基因
  output$selected_genes_display <- renderUI({
    if (length(values$selected_genes_for_label) == 0) {
      return(p("暂无选择", style = "color: #888; font-style: italic; font-size: 12px;"))
    }

    gene_tags <- lapply(values$selected_genes_for_label, function(gene_id) {
      div(
        style = "display: inline-flex; align-items: center; margin: 2px; padding: 3px 8px; background-color: #d1fae5; border: 1px solid #a7f3d0; border-radius: 4px; font-size: 12px;",
        span(gene_id, style = "margin-right: 4px;"),
        actionButton(
          inputId = paste0("remove_gene_", gsub("[^A-Za-z0-9]", "_", gene_id)),
          label = "×",
          class = "btn btn-sm",
          style = "padding: 0 4px; margin-left: 2px; background: none; border: none; color: #991b1b; line-height: 1;",
          onclick = paste0("Shiny.setInputValue('gene_remove', '", gene_id, "', {priority: 'event'});")
        )
      )
    })

    div(
      p(paste("已选择", length(values$selected_genes_for_label), "个基因:"),
        style = "margin-bottom: 6px; font-weight: bold; font-size: 12px;"),
      div(gene_tags, style = "max-height: 100px; overflow-y: auto;")
    )
  })

  # 处理基因移除
  observeEvent(input$gene_remove, {
    gene_id <- input$gene_remove
    values$selected_genes_for_label <- setdiff(values$selected_genes_for_label, gene_id)
    showNotification(paste("已移除:", gene_id), type = "message", duration = 1)
  })

  # 表格中基因ID的点击事件
  observeEvent(input$deseq_results_cell_clicked, {
    cell_info <- input$deseq_results_cell_clicked

    tryCatch({
      if (!is.null(cell_info$value) && cell_info$col == 0) {
        gene_id <- cell_info$value

        if (gene_id %in% values$selected_genes_for_label) {
          values$selected_genes_for_label <- setdiff(values$selected_genes_for_label, gene_id)
          showNotification(paste("已取消选择基因:", gene_id), type = "message", duration = 1)
        } else {
          if (length(values$selected_genes_for_label) < 50) {
            values$selected_genes_for_label <- c(values$selected_genes_for_label, gene_id)
            showNotification(paste("已选择基因:", gene_id), type = "message", duration = 1)
          } else {
            showNotification("最多只能选择50个基因进行标记", type = "warning", duration = 3)
          }
        }
      }
    }, error = function(e) {
      showNotification("基因选择操作失败", type = "error", duration = 2)
    })
  })

  # 清空选择按钮
  observeEvent(input$clear_selected_genes, {
    values$selected_genes_for_label <- character(0)
    showNotification("已清空所有选择的基因", type = "message", duration = 2)
  })

  # 下载DESeq2结果
  output$download_results <- downloadHandler(
    filename = function() {
      timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
      paste0("DESeq2_results_v", APP_VERSION, "_", timestamp, ".csv")
    },
    content = function(file) {
      req(deseq_result())
      write_csv(deseq_result(), file)
    }
  )

  # Pure reactive plot shared by preview and all downloads.
  volcano_plot_object <- reactive({
    req(deseq_result())
    df <- deseq_result()

    safe_neg_log10 <- function(p_values) {
      p_values <- suppressWarnings(as.numeric(p_values))
      p_values[!is.na(p_values) & p_values <= 0] <- .Machine$double.xmin
      -log10(p_values)
    }

    df$neg_log10_padj <- safe_neg_log10(df$padj)
    df$neg_log10_pval <- safe_neg_log10(df$pvalue)
    threshold_val <- safe_neg_log10(input$pval_threshold)

    if (input$pvalue_type == "pvalue") {
      y_col <- "neg_log10_pval"
      y_label <- "-log10(P-value)"
    } else {
      y_col <- "neg_log10_padj"
      y_label <- "-log10(adjusted P-value)"
    }

    df <- df[!is.na(df[[y_col]]) & is.finite(df[[y_col]]) &
               !is.na(df$log2FoldChange) & is.finite(df$log2FoldChange), ]
    if (nrow(df) == 0) {
      stop("没有可用于绘制火山图的有效p值数据")
    }

    label_padding_ratio <- if (isTRUE(input$show_labels) ||
                               (isTRUE(input$show_custom_labels) &&
                                length(values$selected_genes_for_label) > 0)) 0.15 else 0.08
    y_max <- max(c(df[[y_col]], threshold_val), na.rm = TRUE)
    if (!is.finite(y_max) || y_max <= 0) y_max <- 1
    y_padding <- max(y_max * label_padding_ratio, 2)
    y_upper <- y_max + y_padding

    colors <- c("Up" = input$up_color, "Down" = input$down_color, "NS" = input$ns_color)

    p <- ggplot(df, aes_string(x = "log2FoldChange", y = y_col, color = "Regulation")) +
      geom_point(size = input$point_size, alpha = 0.6) +
      scale_color_manual(values = colors) +
      labs(
        x = "log2(Fold Change)",
        y = y_label,
        title = input$volcano_title,
        color = input$legend_title
      ) +
      geom_vline(xintercept = c(-log2(input$fc_threshold), log2(input$fc_threshold)),
                 linetype = "dashed", color = "gray50") +
      geom_hline(yintercept = threshold_val,
                 linetype = "dashed", color = "gray50") +
      scale_y_continuous(expand = expansion(mult = c(0.02, 0))) +
      coord_cartesian(ylim = c(0, y_upper), clip = "off")

    if (input$show_threshold_labels) {
      max_x <- max(c(abs(df$log2FoldChange), log2(input$fc_threshold)), na.rm = TRUE)
      if (!is.finite(max_x) || max_x <= 0) max_x <- log2(input$fc_threshold)
      fc_label_y <- y_max + y_padding * 0.45

      p <- p +
        annotate("text", x = log2(input$fc_threshold), y = fc_label_y,
                 label = paste("FC =", input$fc_threshold), hjust = 1, size = 3, color = "gray30") +
        annotate("text", x = -log2(input$fc_threshold), y = fc_label_y,
                 label = paste("FC =", round(1/input$fc_threshold, 2)), hjust = 0, size = 3, color = "gray30") +
        annotate("text", x = max_x * 0.95, y = threshold_val,
                 label = paste(if (input$pvalue_type == "padj") "padj" else "pvalue", "=", input$pval_threshold),
                 hjust = 1, vjust = -0.5, size = 3, color = "gray30")
    }

    if (input$show_labels) {
      sort_column <- if (input$pvalue_type == "padj") "padj" else "pvalue"
      top_genes <- df %>%
        dplyr::filter(Regulation != "NS") %>%
        dplyr::arrange(!!rlang::sym(sort_column)) %>%
        head(input$top_genes)

      if (nrow(top_genes) > 0) {
        p <- p + geom_text_repel(
          data = top_genes,
          aes_string(label = "Gene_ID"),
          size = 3,
          max.overlaps = 20,
          box.padding = 0.3,
          point.padding = 0.3,
          segment.color = "black",
          segment.size = 0.5,
          show.legend = FALSE,
          ylim = c(0, y_upper)
        )
      }
    }

    if (input$show_custom_labels && length(values$selected_genes_for_label) > 0) {
      custom_genes_list <- values$selected_genes_for_label
      custom_genes_data <- df %>%
        dplyr::filter(Gene_ID %in% custom_genes_list)

      if (nrow(custom_genes_data) > 0) {
        p <- p + geom_point(
          data = custom_genes_data,
          aes_string(x = "log2FoldChange", y = y_col),
          color = input$custom_label_color,
          size = input$point_size + 0.5,
          alpha = 0.9,
          inherit.aes = FALSE
        )

        p <- p + geom_text_repel(
          data = custom_genes_data,
          aes_string(x = "log2FoldChange", y = y_col, label = "Gene_ID"),
          size = 3.5,
          max.overlaps = 50,
          box.padding = 0.5,
          point.padding = 0.5,
          segment.color = input$custom_label_color,
          segment.size = 0.8,
          fontface = "bold",
          color = input$custom_label_color,
          show.legend = FALSE,
          inherit.aes = FALSE,
          ylim = c(0, y_upper)
        )
      }
    }

    if (input$volcano_theme == "minimal") p <- p + theme_minimal()
    else if (input$volcano_theme == "classic") p <- p + theme_classic()
    else if (input$volcano_theme == "bw") p <- p + theme_bw()
    else if (input$volcano_theme == "gray") p <- p + theme_gray()
    else if (input$volcano_theme == "light") p <- p + theme_light()
    else if (input$volcano_theme == "dark") p <- p + theme_dark()

    p <- p + theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      legend.title = element_text(size = 12, face = "bold"),
      legend.text = element_text(size = 10),
      axis.title = element_text(size = 12, face = "bold"),
      axis.text = element_text(size = 10),
      legend.position = input$legend_position,
      plot.margin = margin(t = 20, r = 20, b = 10, l = 10)
    )

    p
  })

  output$volcano_plot <- renderPlot({
    volcano_plot_object()
  }, width = function() input$volcano_width, height = function() input$volcano_height, bg = "white")

  for (plot_format in c("png", "tiff", "pdf")) local({
    device <- plot_format
    output[[paste0("download_volcano_", device)]] <- downloadHandler(
      filename = function() paste0("Volcano_plot_v", APP_VERSION, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".", device),
      content = function(file) {
        req(deseq_result())
        export_plot(volcano_plot_object(), file, input$volcano_width, input$volcano_height, device)
      }
    )
  })
}

# 交互模式默认在系统浏览器中宽屏打开，命令行或无头测试保持默认不弹窗
app_options <- if (interactive() && !identical(Sys.getenv("SHINY_NO_BROWSER"), "1")) {
  list(launch.browser = utils::browseURL)
} else {
  list()
}
shinyApp(ui = ui, server = server, options = app_options)
