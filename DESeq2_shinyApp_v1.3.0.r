# DESeq2自助分析平台
# version 1.3.0
# last update: 2026-10-12
# Author: Yuntao Zhu
# 作者：朱云涛
# v1.3.0：修复状态失效、实时分类、奇数样品PCA、导出及输入校验；统一入口
# v1.2：修改了火山图在p值出现极小值（1e-300）情况下y轴范围异常的现象

library(shiny)
library(shinydashboard)
library(shinyWidgets)
library(DT)
library(plotly)
library(ggplot2)
library(DESeq2)
library(dplyr)
library(readr)
library(RColorBrewer)
library(ggrepel)
library(colourpicker)
library(rlang)  # 添加rlang库以支持!!sym()


APP_VERSION <- "1.3.0"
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

compute_pca <- function(counts) {
  m <- as.matrix(counts)
  m <- m[rowSums(m) > 0, , drop = FALSE]
  if (nrow(m) < 50) stop("PCA需要至少50个非零基因，请检查数据或筛选条件")
  m <- m[, colSums(m) > 0, drop = FALSE]
  if (ncol(m) < 2) stop("PCA需要至少2个非零样品")
  if (nrow(m) > 2000) m <- m[order(rowMeans(m), decreasing = TRUE)[seq_len(2000)], , drop = FALSE]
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
               height = height_px / EXPORT_DPI, units = "in", dpi = EXPORT_DPI, device = device)
  if (device == "tiff") args$compression <- "lzw"
  if (device == "pdf") {
    if (!capabilities("cairo")) stop("当前R环境不支持Cairo PDF，无法保证中文标签正确导出")
    args$device <- grDevices::cairo_pdf
    # Windows Cairo does not fall back from Arial to a CJK font for missing glyphs.
    if (.Platform$OS.type == "windows") args$family <- "Microsoft YaHei"
  }
  do.call(ggsave, args)
}

# 定义UI
ui <- dashboardPage(
  dashboardHeader(title = "DESeq2 v1.3.0"),

  dashboardSidebar(
    sidebarMenu(
      menuItem("数据导入", tabName = "data_import", icon = icon("upload")),
      menuItem("数据预览", tabName = "data_preview", icon = icon("table")),
      menuItem("样品分组", tabName = "sample_grouping", icon = icon("users")),
      menuItem("差异分析", tabName = "deseq_analysis", icon = icon("chart-line")),
      menuItem("结果可视化", tabName = "visualization", icon = icon("chart-bar")),
      menuItem("其他图表", tabName = "other_plots", icon = icon("palette"))
    )
  ),

  dashboardBody(
    tags$head(
      tags$style(HTML("
        .content-wrapper, .right-side {
          background-color: #f4f4f4;
        }
        .box {
          border-radius: 5px;
        }
        .btn-download {
          margin: 10px 5px;
        }
      "))
    ),

    tabItems(
      # 数据导入页面
      tabItem(tabName = "data_import",
              fluidRow(
                box(
                  title = "数据导入", status = "primary", solidHeader = TRUE, width = 12,
                  fileInput("count_file", "上传Count矩阵文件 (CSV格式)，看清楚了是Counts！不是TPM或FPKM！",
                            accept = c(".csv")),
                  p("支持最大100MB的文件上传", style = "color: #558E88; font-size: 12px; margin-top: -10px;"),
                  p("如果是我的配套Salmon分析的结果，文件一般为【salmon_count_matrix.csv】", style = "color: #558E88; font-size: 12px; margin-top: -10px;"),
                  p("如果是我的配套Kallisto分析的结果，文件一般为【estCounts.csv】", style = "color: #558E88; font-size: 12px; margin-top: -10px;"),

                  conditionalPanel(
                    condition = "output.file_uploaded === 'true'",
                    hr(),
                    h4("文件预览："),
                    textOutput("uploaded_filename"),
                    DT::dataTableOutput("file_preview"),
                    br(),
                    actionButton("confirm_data", "确认导入数据",
                                 class = "btn btn-success btn-lg")
                  )
                )
              )
      ),

      # 数据预览页面
      tabItem(tabName = "data_preview",
              fluidRow(
                box(
                  title = "数据预览", status = "primary", solidHeader = TRUE, width = 12,
                  conditionalPanel(
                    condition = "output.data_loaded === 'true'",
                    h4("Count矩阵概览："),
                    verbatimTextOutput("data_summary"),
                    br(),

                    # 数据清洗选项
                    div(
                      style = "background-color: #f8f9fa; border: 1px solid #dee2e6; border-radius: 5px; padding: 15px; margin-bottom: 20px;",
                      h5("数据清洗选项", style = "color: #495057; margin-bottom: 15px;"),
                      checkboxInput("enable_filtering", "启用数据清洗", value = FALSE),

                      conditionalPanel(
                        condition = "input.enable_filtering",
                        div(
                          style = "margin-left: 20px; background-color: white; padding: 10px; border-radius: 3px;",
                          checkboxInput("filter_zero_genes", "排除表达量全部为0的基因", value = TRUE),

                          div(
                            style = "margin: 10px 0;",
                            checkboxInput("filter_low_expression", "只保留在指定比例样品中表达量>0的基因", value = FALSE),
                            conditionalPanel(
                              condition = "input.filter_low_expression",
                              div(
                                style = "margin-left: 20px;",
                                numericInput("min_sample_percent", "最小样品比例 (%)", value = 50, min = 1, max = 100, step = 1)
                              )
                            )
                          ),

                          div(
                            style = "margin: 10px 0;",
                            checkboxInput("filter_by_total", "只保留表达量总和前N的基因", value = FALSE),
                            conditionalPanel(
                              condition = "input.filter_by_total",
                              div(
                                style = "margin-left: 20px;",
                                numericInput("top_genes_by_total", "保留基因数量", value = 10000, min = 100, max = 50000, step = 100)
                              )
                            )
                          ),

                          div(
                            style = "margin: 10px 0;",
                            checkboxInput("filter_by_mean", "只保留平均表达量大于阈值的基因", value = FALSE),
                            conditionalPanel(
                              condition = "input.filter_by_mean",
                              div(
                                style = "margin-left: 20px;",
                                numericInput("min_mean_expression", "最小平均表达量", value = 1, min = 0.1, max = 100, step = 0.1)
                              )
                            )
                          ),

                          br(),
                          actionButton("apply_filtering", "应用筛选条件", class = "btn btn-primary"),
                          actionButton("reset_filtering", "重置为原始数据", class = "btn btn-secondary", style = "margin-left: 10px;")
                        )
                      )
                    ),

                    DT::dataTableOutput("count_table")
                  ),
                  conditionalPanel(
                    condition = "output.data_loaded !== 'true'",
                    h4("请先导入数据", style = "color: #dd4b39;")
                  )
                )
              ),

              fluidRow(
                box(
                  title = "PCA分析", status = "info", solidHeader = TRUE, width = 12,
                  conditionalPanel(
                    condition = "output.data_loaded === 'true'",
                    fluidRow(
                      column(3,
                             h5("图形参数设置："),
                             numericInput("pca_width", "图片宽度 (px)", value = 800, min = 400, max = 8000),
                             numericInput("pca_height", "图片高度 (px)", value = 800, min = 400, max = 8000),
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
                             downloadButton("download_pca", "下载PCA图", class = "btn-download")
                      ),
                      column(9,
                             plotOutput("pca_plot", height = "auto")
                      )
                    )
                  )
                )
              )
      ),

      # 样品分组页面
      tabItem(tabName = "sample_grouping",
              fluidRow(
                box(
                  title = "样品分组设置", status = "warning", solidHeader = TRUE, width = 12,
                  conditionalPanel(
                    condition = "output.data_loaded === 'true'",
                    h4("请选择要分析的样品并分组："),
                    p("从所有样品中选择一部分进行差异分析,分为对照组(CK)和实验组(T)", style = "color: #666;"),
                    hr(),

                    # 样品分组选择
                    fluidRow(
                      column(4,
                             h5("对照组样品选择:", style = "color: #DB5F19;"),
                             selectizeInput("ck_samples",
                                            label = NULL,
                                            choices = NULL,
                                            multiple = TRUE,
                                            options = list(placeholder = "选择对照组样品"))
                      ),
                      column(4,
                             h5("实验组样品选择:", style = "color: #558E88;"),
                             selectizeInput("t_samples",
                                            label = NULL,
                                            choices = NULL,
                                            multiple = TRUE,
                                            options = list(placeholder = "选择实验组样品"))
                      ),
                      column(4,
                             h5("操作:", style = "color: #2c3e50;"),
                             br(),
                             actionButton("confirm_groups", "确认分组设置",
                                          class = "btn btn-warning btn-lg"),
                             br(), br(),
                             actionButton("reset_groups", "重置分组",
                                          class = "btn btn-secondary")
                      )
                    ),

                    br(),
                    conditionalPanel(
                      condition = "output.groups_set === 'true'",
                      hr(),
                      h4("分组预览："),
                      DT::dataTableOutput("group_preview")
                    )
                  ),
                  conditionalPanel(
                    condition = "output.data_loaded !== 'true'",
                    h4("请先导入数据", style = "color: #dd4b39;")
                  )
                )
              )
      ),

      # 差异分析页面
      tabItem(tabName = "deseq_analysis",
              fluidRow(
                box(
                  title = "DESeq2差异分析参数", status = "success", solidHeader = TRUE, width = 4,
                  conditionalPanel(
                    condition = "output.groups_set === 'true'",
                    numericInput("fc_threshold", "Fold Change阈值", value = 2, min = 1, max = 10, step = 0.5),
                    selectInput("pvalue_type", "P值类型",
                                choices = list(
                                  "调整后P值 (padj/FDR)" = "padj",
                                  "原始P值 (pvalue)" = "pvalue"
                                ), selected = "padj"),
                    numericInput("pval_threshold", "P值阈值", value = 0.05, min = 0.001, max = 0.1, step = 0.01),
                    br(),
                    actionButton("run_deseq", "运行DESeq2分析",
                                 class = "btn btn-success btn-lg"),
                    br(), br(),
                    conditionalPanel(
                      condition = "output.deseq_done === 'true'",
                      h5("分析完成！"),
                      downloadButton("download_results", "下载差异分析结果", class = "btn-download")
                    )
                  ),
                  conditionalPanel(
                    condition = "output.groups_set !== 'true'",
                    h4("请先设置样品分组", style = "color: #dd4b39;")
                  )
                ),

                box(
                  title = "差异分析结果", status = "success", solidHeader = TRUE, width = 8,
                  h4("差异表达基因统计："),
                  verbatimTextOutput("deseq_summary"),
                  br(),
                  conditionalPanel(
                    condition = "output.deseq_done === 'true'",
                    h4("结果表格："),
                    p("提示：点击基因名称可选择/取消火山图标签（最多50个）", style = "color: #666; font-size: 12px;"),
                    div(id = "table-loading", style = "display: none; text-align: center; padding: 20px;",
                        tags$i(class = "fa fa-spinner fa-spin fa-2x"),
                        p("正在加载表格数据，请稍候...", style = "margin-top: 10px; color: #666;")),
                    DT::dataTableOutput("deseq_results")
                  )
                )
              ),

              # 帮助文档
              fluidRow(
                box(
                  title = "表格列名含义说明", status = "info", solidHeader = TRUE, width = 12, collapsible = TRUE, collapsed = TRUE,
                  div(
                    style = "font-size: 14px; line-height: 1.6;",
                    h5("DESeq2差异分析结果表格字段说明：", style = "color: #2c3e50; margin-bottom: 15px;"),

                    tags$table(
                      class = "table table-striped table-hover",
                      style = "margin-bottom: 20px;",
                      tags$thead(
                        tags$tr(
                          tags$th("列名", style = "background-color: #3498db; color: white; width: 15%;"),
                          tags$th("含义（中文解释）", style = "background-color: #3498db; color: white; width: 85%;")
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
                      style = "background-color: #e8f4fd; border-left: 4px solid #2196F3; padding: 10px; margin-top: 15px;",
                      h6("🔍 使用提示：", style = "color: #1976D2; margin-bottom: 8px;"),
                      tags$ul(
                        style = "margin-bottom: 5px; color: #333;",
                        tags$li("点击表格中的基因名称可以选择/取消该基因在火山图中的标签显示"),
                        tags$li("表格支持排序功能，点击列名可以按照该列进行升序/降序排列"),
                        tags$li("使用表格上方的搜索框可以快速查找特定基因"),
                        tags$li("padj 值越小表示差异表达越显著，log2FoldChange 绝对值越大表示表达变化越明显")
                      )
                    )
                  )
                )
              )
      ),

      # 结果可视化页面
      tabItem(tabName = "visualization",
              fluidRow(
                box(
                  title = "火山图", status = "info", solidHeader = TRUE, width = 12,
                  conditionalPanel(
                    condition = "output.deseq_done === 'true'",
                    fluidRow(
                      column(3,
                             h5("火山图参数："),
                             numericInput("volcano_width", "图片宽度 (px)", value = 1200, min = 400, max = 8000),
                             numericInput("volcano_height", "图片高度 (px)", value = 800, min = 400, max = 8000),
                             textInput("volcano_title", "火山图标题", value = "火山图 (Volcano Plot)"),
                             selectInput("volcano_theme", "ggplot2主题",
                                         choices = list(
                                           "theme_minimal" = "minimal",
                                           "theme_classic" = "classic",
                                           "theme_bw" = "bw",
                                           "theme_gray" = "gray",
                                           "theme_light" = "light",
                                           "theme_dark" = "dark"
                                         ), selected = "minimal"),
                             colourInput("up_color", "上调基因颜色", value = "#e74c3c"),
                             colourInput("down_color", "下调基因颜色", value = "#3498db"),
                             colourInput("ns_color", "非显著基因颜色", value = "#95a5a6"),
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
                                         ), selected = "bottom"),
                             checkboxInput("show_labels", "显示TOP基因标签", value = FALSE),
                             conditionalPanel(
                               condition = "input.show_labels",
                               numericInput("top_genes", "标签基因数量", value = 10, min = 1, max = 100)
                             ),
                             br(),
                             checkboxInput("show_custom_labels", "显示自选基因标签", value = FALSE),
                             conditionalPanel(
                               condition = "input.show_custom_labels",
                               colourInput("custom_label_color", "自选基因标签颜色", value = "#ff6b6b"),
                               h6("基因搜索和选择:"),
                               wellPanel(
                                 style = "background-color: #f8f9fa; padding: 10px;",
                                 textInput("gene_search", "搜索基因 (支持部分匹配):",
                                           placeholder = "输入基因名称进行搜索"),
                                 uiOutput("gene_search_results"),
                                 hr(),
                                 h6("已选择的基因:"),
                                 uiOutput("selected_genes_display"),
                                 br(),
                                 actionButton("clear_selected_genes", "清空选择",
                                              class = "btn btn-secondary btn-sm")
                               )
                             ),
                             h6("下载选项:"),
                             fluidRow(
                               column(4, downloadButton("download_volcano_png", "PNG", class = "btn-download btn-sm")),
                               column(4, downloadButton("download_volcano_tiff", "TIFF", class = "btn-download btn-sm")),
                               column(4, downloadButton("download_volcano_pdf", "PDF", class = "btn-download btn-sm"))
                             )
                      ),
                      column(9,
                             plotOutput("volcano_plot", height = "auto")
                      )
                    )
                  ),
                  conditionalPanel(
                    condition = "output.deseq_done !== 'true'",
                    h4("请先完成差异分析", style = "color: #dd4b39;")
                  )
                )
              )
      ),

      # 其他图表页面
      tabItem(tabName = "other_plots",
              fluidRow(
                box(
                  title = "其他可视化选项", status = "primary", solidHeader = TRUE, width = 12,
                  h4("功能开发中..."),
                  p("后续将添加：（真的会添加吗？）"),
                  tags$ul(
                    tags$li("热图 (Heatmap)"),
                    tags$li("MA图"),
                    tags$li("基因表达箱线图"),
                    tags$li("GO/KEGG富集分析图"),
                    tags$li("韦恩图"),
                    tags$li("聚类树状图")
                  )
                )
              )
      )
    ),

    # 页脚信息
    tags$footer(
      style = "
        background-color: #2c3e50;
        color: white;
        text-align: center;
        padding: 20px;
        margin-top: 30px;
        border-top: 3px solid #3498db;
      ",
      div(
        style = "max-width: 1200px; margin: 0 auto;",
        h5("DESeq2差异分析平台", style = "margin-bottom: 10px; color: #ecf0f1;"),
        p(
          style = "margin-bottom: 8px; font-size: 14px; color: #bdc3c7;",
          "作者：朱云涛 | 北京林业大学园林学院"
        ),
        p(
          style = "margin-bottom: 8px; font-size: 14px; color: #bdc3c7;",
          "邮箱：",
          tags$a("yuntaozhu1997@gmail.com",
                 href = "mailto:yuntaozhu1997@gmail.com",
                 style = "color: #3498db; text-decoration: none;")
        ),
        p(
          style = "margin-bottom: 0; font-size: 12px; color: #95a5a6;",
          paste("© 2025 DESeq2 Shiny App | 版本 1.3.0 | 最后更新:2026-10-12")
        )
      )
    )
  )
)

# 定义Server
server <- function(input, output, session) {
  values <- reactiveValues(
    count_data = NULL, original_count_data = NULL, sample_groups = NULL,
    raw_deseq_result = NULL, analysis_metadata = NULL, pca_data = NULL,
    pca_error = "请先导入数据", data_filename = NULL,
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
    validate(need(is.null(validation_error), validation_error))
    classify_results(values$raw_deseq_result, input$fc_threshold, input$pval_threshold, input$pvalue_type)
  })

  # 文件上传检测
  output$file_uploaded <- renderText({
    if (!is.null(input$count_file)) "true" else "false"
  })
  outputOptions(output, 'file_uploaded', suspendWhenHidden = FALSE)

  output$uploaded_filename <- renderText({
    req(input$count_file)
    paste("待确认文件:", input$count_file$name)
  })

  # 文件预览 - 显示所有列
  output$file_preview <- DT::renderDataTable({
    req(input$count_file)
    df <- read_csv(input$count_file$datapath, show_col_types = FALSE)
    # 显示所有列，不限制列数
    DT::datatable(df,
                  options = list(scrollX = TRUE, pageLength = 10,
                                 autoWidth = TRUE,
                                 columnDefs = list(list(width = '100px', targets = "_all"))))
  })

  # Import is transactional: rejected files do not replace confirmed data.
  observeEvent(input$confirm_data, {
    req(input$count_file)
    tryCatch({
      imported <- read_count_matrix(input$count_file$datapath)
      invalidate_analysis(clear_groups = TRUE)
      values$count_data <- imported$counts
      values$original_count_data <- imported$counts
      values$data_filename <- input$count_file$name
      if (imported$fractional_cells > 0) {
        showNotification(paste0("导入成功：含", imported$fractional_cells,
          "个小数Counts，DESeq2分析时将使用round()取整；筛选和PCA保留原始数值。"), duration = 10)
      } else showNotification("数据导入成功！", type = "message", duration = 3)
    }, error = function(e) {
      retained <- if (is.null(values$data_filename)) "尚无已确认数据" else paste("仍使用已确认数据：", values$data_filename)
      showNotification(paste("数据导入失败：", conditionMessage(e), retained), type = "error", duration = 10)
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

    # 计算数据质量指标
    total_genes <- nrow(values$count_data)
    total_samples <- ncol(values$count_data)

    # 统计全零基因
    zero_genes <- sum(rowSums(values$count_data, na.rm = TRUE) == 0)

    # 统计包含NA的基因
    na_genes <- sum(apply(values$count_data, 1, function(x) any(is.na(x))))

    # 统计全零样品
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
    DT::datatable(df, options = list(scrollX = TRUE, pageLength = 15))
  })

  # 数据清洗功能
  observeEvent(input$apply_filtering, {
    req(values$original_count_data)

    withProgress(message = "正在应用数据清洗条件...", value = 0, {
      tryCatch({
        filtered_data <- values$original_count_data
        incProgress(0.2, detail = "开始筛选...")

        # 记录筛选步骤
        filter_log <- c()
        original_genes <- nrow(filtered_data)

        # 1. 排除全零基因
        if (input$filter_zero_genes) {
          incProgress(0.1, detail = "排除全零基因...")
          row_sums <- rowSums(filtered_data, na.rm = TRUE)
          filtered_data <- filtered_data[row_sums > 0, , drop = FALSE]
          filter_log <- c(filter_log, paste("排除全零基因：", original_genes - nrow(filtered_data), "个"))
        }

        # 2. 样品表达量筛选
        if (input$filter_low_expression) {
          incProgress(0.2, detail = "样品表达量筛选...")
          before_filter <- nrow(filtered_data)
          min_samples <- ceiling(ncol(filtered_data) * input$min_sample_percent / 100)
          expressed_samples <- rowSums(filtered_data > 0, na.rm = TRUE)
          filtered_data <- filtered_data[expressed_samples >= min_samples, , drop = FALSE]
          filter_log <- c(filter_log, paste("样品表达量筛选：排除", before_filter - nrow(filtered_data), "个基因"))
        }

        # 3. 表达量总和筛选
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

        # 4. 平均表达量筛选
        if (input$filter_by_mean) {
          incProgress(0.2, detail = "平均表达量筛选...")
          before_filter <- nrow(filtered_data)
          row_means <- rowMeans(filtered_data, na.rm = TRUE)
          filtered_data <- filtered_data[row_means >= input$min_mean_expression, , drop = FALSE]
          filter_log <- c(filter_log, paste("平均表达量筛选：排除", before_filter - nrow(filtered_data), "个基因"))
        }

        # 更新数据
        invalidate_analysis()
        values$count_data <- filtered_data

        incProgress(1, detail = "完成!")

        # 显示筛选结果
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

  observeEvent(values$count_data, {
    values$pca_data <- NULL
    values$pca_error <- NULL
    tryCatch({
      values$pca_data <- compute_pca(values$count_data)
    }, error = function(e) values$pca_error <- conditionMessage(e))
  })

  # 更新样品选择的选项
  observe({
    req(values$count_data)

    sample_names <- colnames(values$count_data)

    # 更新选择框的选项
    updateSelectizeInput(session, "ck_samples",
                         choices = sample_names,
                         server = TRUE)

    updateSelectizeInput(session, "t_samples",
                         choices = sample_names,
                         server = TRUE)
  })

  pca_plot_object <- reactive({
    validate(need(!is.null(values$pca_data), values$pca_error %||% "PCA尚未完成"))
    p <- ggplot(values$pca_data$scores, aes(x = PC1, y = PC2)) +
      geom_point(size = 3, alpha = 0.8) + geom_text_repel(aes(label = Sample), size = 3) +
      labs(x = paste0("PC1 (", values$pca_data$variance[1], "%)"),
           y = paste0("PC2 (", values$pca_data$variance[2], "%)"), title = "PCA分析")
    theme_fun <- switch(input$pca_theme, minimal = theme_minimal, classic = theme_classic,
      bw = theme_bw, gray = theme_gray, light = theme_light, dark = theme_dark, void = theme_void)
    req(theme_fun)
    p + theme_fun()
  })

  output$pca_plot <- renderPlot({
    pca_plot_object()
  }, width = function() input$pca_width, height = function() input$pca_height)

  output$download_pca <- downloadHandler(
    filename = function() paste0("PCA_plot_v", APP_VERSION, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".png"),
    content = function(file) {
      req(values$pca_data)
      export_plot(pca_plot_object(), file, input$pca_width, input$pca_height, "png")
    }
  )

  # 动态生成分组设置UI（已移除，使用selectizeInput）

  # 重置分组按钮
  observeEvent(input$reset_groups, {
    invalidate_analysis(clear_groups = TRUE)

    # 清空选择框
    updateSelectizeInput(session, "ck_samples", selected = character(0))
    updateSelectizeInput(session, "t_samples", selected = character(0))

    showNotification("分组已重置", type = "message", duration = 3)
  })

  # 确认分组设置 - 使用selectizeInput
  observeEvent(input$confirm_groups, {
    req(values$count_data)

    ck_samples <- input$ck_samples
    t_samples <- input$t_samples

    # 验证分组设置
    if (is.null(ck_samples) || length(ck_samples) == 0) {
      showNotification("请至少选择一个对照组(CK)样品",
                       type = "error", duration = 5)
      return()
    }

    if (is.null(t_samples) || length(t_samples) == 0) {
      showNotification("请至少选择一个实验组(T)样品",
                       type = "error", duration = 5)
      return()
    }

    # 检查是否有重叠的样品
    overlap_samples <- intersect(ck_samples, t_samples)
    if (length(overlap_samples) > 0) {
      showNotification(paste("以下样品不能同时属于两个组：", paste(overlap_samples, collapse = ", ")),
                       type = "error", duration = 5)
      return()
    }

    # 创建分组信息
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
    DT::datatable(values$sample_groups, options = list(pageLength = 10))
  })

  observeEvent(input$run_deseq, {
    invalidate_analysis()
    req(values$count_data, values$sample_groups)
    withProgress(message = "正在运行DESeq2分析...", value = 0, {
      tryCatch({
        validate_thresholds(input$fc_threshold, input$pval_threshold, input$pvalue_type)
        prepared <- prepare_deseq_input(values$count_data, values$sample_groups)
        incProgress(0.2, detail = "准备数据...")
        dds <- DESeqDataSetFromMatrix(countData = prepared$counts, colData = prepared$col_data, design = ~ Group)
        incProgress(0.3, detail = "运行差异分析...")
        dds <- DESeq(dds)
        res <- results(dds, contrast = c("Group", "T", "CK"))
        raw_result <- as.data.frame(res)
        raw_result$Gene_ID <- rownames(raw_result)
        values$analysis_metadata <- list(sample_groups = values$sample_groups,
          filename = values$data_filename, rounded_cells = prepared$rounded_cells,
          analyzed_at = Sys.time(), deseq2_version = as.character(packageVersion("DESeq2")))
        values$raw_deseq_result <- raw_result
        incProgress(1, detail = "完成!")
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
    # 只在数据更新时进行一次格式化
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

    # 创建基础数据表，启用服务器端处理以提高性能
    dt <- DT::datatable(df,
                        options = list(
                          scrollX = TRUE,
                          pageLength = 15,
                          lengthMenu = c(10, 15, 25, 50, 100),
                          processing = TRUE,
                          deferRender = TRUE,  # 延迟渲染以提高性能
                          scroller = FALSE,    # 禁用滚动器以减少渲染负担
                          dom = 'Blfrtip',     # 添加长度选择器
                          columnDefs = list(
                            list(className = 'dt-center', targets = c(2,3,4,5,6,7)),  # 数值列居中
                            list(width = '80px', targets = c(1,2,3,4,5,6,7)),        # 设置列宽
                            list(width = '120px', targets = 0)                        # Gene_ID列稍宽
                          )
                        ),
                        selection = 'none',
                        class = 'cell-border stripe hover',
                        rownames = FALSE)

    # 添加行样式 - 简化样式计算
    dt <- dt %>%
      DT::formatStyle('Regulation',
                      backgroundColor = DT::styleEqual(c('Up', 'Down', 'NS'),
                                                       c('#ffebee', '#e3f2fd', '#f5f5f5')),
                      fontWeight = DT::styleEqual(c('Up', 'Down'), c('bold', 'bold')))

    # 只有在有选择基因时才添加基因ID样式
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

  # 基因搜索结果 - 优化搜索性能
  output$gene_search_results <- renderUI({
    req(deseq_result(), input$gene_search)

    search_term <- trimws(input$gene_search)
    if (search_term == "" || nchar(search_term) < 2) {
      return(p("请输入至少2个字符进行搜索", style = "color: #666;"))
    }

    # 使用更高效的搜索方法
    gene_ids <- deseq_result()$Gene_ID
    matching_indices <- grep(search_term, gene_ids, ignore.case = TRUE, fixed = FALSE)
    matching_genes <- gene_ids[matching_indices]

    if (length(matching_genes) == 0) {
      return(p("未找到匹配的基因", style = "color: #888;"))
    }

    # 限制显示结果数量以提高性能
    max_display <- 15  # 减少显示数量以提高性能
    if (length(matching_genes) > max_display) {
      matching_genes <- matching_genes[1:max_display]
      warning_text <- p(paste("找到", length(matching_indices), "个匹配，仅显示前", max_display, "个"),
                        style = "color: #ff6b6b; font-size: 12px;")
    } else {
      warning_text <- NULL
    }

    # 创建可点击的基因列表 - 优化渲染
    gene_buttons <- lapply(matching_genes, function(gene_id) {
      is_selected <- gene_id %in% values$selected_genes_for_label
      button_class <- if(is_selected) "btn btn-success btn-xs" else "btn btn-outline-primary btn-xs"
      button_style <- "margin: 2px; padding: 2px 6px; font-size: 11px;"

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
      div(gene_buttons, style = "max-height: 120px; overflow-y: auto; padding: 5px;")
    )
  })

  # 处理基因选择/取消 - 优化表格更新
  observeEvent(input$gene_toggle, {
    gene_id <- input$gene_toggle

    if (gene_id %in% values$selected_genes_for_label) {
      # 取消选择
      values$selected_genes_for_label <- setdiff(values$selected_genes_for_label, gene_id)
      showNotification(paste("已取消选择:", gene_id), type = "message", duration = 1)
    } else {
      # 添加选择
      values$selected_genes_for_label <- c(values$selected_genes_for_label, gene_id)
      showNotification(paste("已选择:", gene_id), type = "message", duration = 1)
    }

  })

  # 显示已选择的基因
  output$selected_genes_display <- renderUI({
    if (length(values$selected_genes_for_label) == 0) {
      return(p("暂无选择", style = "color: #888; font-style: italic;"))
    }

    # 创建已选择基因的显示，带删除按钮
    gene_tags <- lapply(values$selected_genes_for_label, function(gene_id) {
      div(
        style = "display: inline-block; margin: 2px; padding: 4px 8px; background-color: #d4edda; border: 1px solid #c3e6cb; border-radius: 4px;",
        span(gene_id, style = "margin-right: 5px;"),
        actionButton(
          inputId = paste0("remove_gene_", gsub("[^A-Za-z0-9]", "_", gene_id)),
          label = "×",
          class = "btn btn-xs",
          style = "padding: 0px 4px; margin-left: 5px; background: none; border: none; color: #721c24;",
          onclick = paste0("Shiny.setInputValue('gene_remove', '", gene_id, "', {priority: 'event'});")
        )
      )
    })

    div(
      p(paste("已选择", length(values$selected_genes_for_label), "个基因:"),
        style = "margin-bottom: 8px; font-weight: bold;"),
      div(gene_tags, style = "max-height: 100px; overflow-y: auto;")
    )
  })

  # 处理基因移除
  observeEvent(input$gene_remove, {
    gene_id <- input$gene_remove
    values$selected_genes_for_label <- setdiff(values$selected_genes_for_label, gene_id)
    showNotification(paste("已移除:", gene_id), type = "message", duration = 1)
  })

  # 保留表格点击功能 - 处理表格中基因ID的点击事件，优化响应
  observeEvent(input$deseq_results_cell_clicked, {
    cell_info <- input$deseq_results_cell_clicked

    # 添加错误处理和性能优化
    tryCatch({
      if (!is.null(cell_info$value) && cell_info$col == 0) {  # 如果点击的是Gene_ID列
        gene_id <- cell_info$value

        if (gene_id %in% values$selected_genes_for_label) {
          # 如果已选择，则取消选择
          values$selected_genes_for_label <- setdiff(values$selected_genes_for_label, gene_id)
          showNotification(paste("已取消选择基因:", gene_id), type = "message", duration = 1)
        } else {
          # 如果未选择，则添加到选择中，限制最大选择数量以保持性能
          if (length(values$selected_genes_for_label) < 50) {  # 限制最大50个选择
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

  # 下载DESeq2结果 - 使用日期时间命名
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

      # 准备数据：避免极小p值或0导致Inf，从而破坏火山图坐标范围
      safe_neg_log10 <- function(p_values) {
        p_values <- suppressWarnings(as.numeric(p_values))
        p_values[!is.na(p_values) & p_values <= 0] <- .Machine$double.xmin
        -log10(p_values)
      }

      df$neg_log10_padj <- safe_neg_log10(df$padj)
      df$neg_log10_pval <- safe_neg_log10(df$pvalue)
      threshold_val <- safe_neg_log10(input$pval_threshold)

      # 根据p值类型选择合适的列进行显示
      if (input$pvalue_type == "pvalue") {
        y_col <- "neg_log10_pval"
        y_label <- "-log10(P-value)"
      } else {
        y_col <- "neg_log10_padj"
        y_label <- "-log10(adjusted P-value)"
      }

      # 移除当前绘图所需列中的NA/非有限值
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

      # 设置颜色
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

      # 添加坐标轴标注（可选）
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
                   label = paste(if(input$pvalue_type == "padj") "padj" else "pvalue", "=", input$pval_threshold),
                   hjust = 1, vjust = -0.5, size = 3, color = "gray30")
      }

      # 添加基因标签
      if (input$show_labels) {
        # 选择top基因进行标签 - 根据p值类型选择排序依据
        sort_column <- if(input$pvalue_type == "padj") "padj" else "pvalue"
        top_genes <- df %>%
          filter(Regulation != "NS") %>%
          arrange(!!sym(sort_column)) %>%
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

      # 添加自选基因标签
      if (input$show_custom_labels && length(values$selected_genes_for_label) > 0) {
        custom_genes_list <- values$selected_genes_for_label
        custom_genes_data <- df %>%
          filter(Gene_ID %in% custom_genes_list)

        if (nrow(custom_genes_data) > 0) {
          # 先添加高亮的自选基因点
          p <- p + geom_point(
            data = custom_genes_data,
            aes_string(x = "log2FoldChange", y = y_col),
            color = input$custom_label_color,
            size = input$point_size + 0.5,
            alpha = 0.9,
            inherit.aes = FALSE
          )

          # 再添加标签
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

      # 应用主题
      if (input$volcano_theme == "minimal") p <- p + theme_minimal()
      else if (input$volcano_theme == "classic") p <- p + theme_classic()
      else if (input$volcano_theme == "bw") p <- p + theme_bw()
      else if (input$volcano_theme == "gray") p <- p + theme_gray()
      else if (input$volcano_theme == "light") p <- p + theme_light()
      else if (input$volcano_theme == "dark") p <- p + theme_dark()

      # 增加图例和标题的样式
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
  }, width = function() input$volcano_width, height = function() input$volcano_height)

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

# 运行应用
shinyApp(ui = ui, server = server)
