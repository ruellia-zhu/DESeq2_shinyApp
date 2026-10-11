library(shiny)
library(DESeq2)
library(ggplot2)
library(dplyr)
library(readr)

# DESeq2模块
deseq2_module_ui <- function(id) {
  ns <- NS(id)
  tagList(
    sidebarPanel(
      fileInput(ns("counts_file"), "上传Counts文件", accept = c(".csv")),
      selectInput(ns("group_col"), "选择分组列", choices = NULL),
      numericInput(ns("fold_change"), "Fold Change阈值", value = 2, min = 0),
      numericInput(ns("p_value"), "调整后的p值阈值", value = 0.05, min = 0, max = 1),
      actionButton(ns("run_analysis"), "运行DESeq2分析")
    ),
    mainPanel(
      tableOutput(ns("results_table")),
      downloadButton(ns("download_results"), "下载结果"),
      plotOutput(ns("volcano_plot")),
      downloadButton(ns("download_volcano"), "下载火山图")
    )
  )
}

deseq2_module_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    counts_data <- reactive({
      req(input$counts_file)
      read_csv(input$counts_file$datapath)
    })
    
    observe({
      req(counts_data())
      updateSelectInput(session, "group_col", choices = colnames(counts_data()))
    })
    
    analysis_results <- eventReactive(input$run_analysis, {
      req(counts_data(), input$group_col)
      dds <- DESeqDataSetFromMatrix(counts = as.matrix(counts_data()[, -which(names(counts_data()) == input$group_col)]),
                                     colData = data.frame(condition = counts_data()[[input$group_col]]),
                                     design = ~ condition)
      dds <- DESeq(dds)
      results <- results(dds)
      results_df <- as.data.frame(results)
      results_df <- results_df %>%
        filter(abs(log2FoldChange) >= input$fold_change & padj < input$p_value)
      return(results_df)
    })
    
    output$results_table <- renderTable({
      req(analysis_results())
      analysis_results()
    })
    
    output$download_results <- downloadHandler(
      filename = function() {
        paste("DESeq2_results_", Sys.Date(), ".csv", sep = "")
      },
      content = function(file) {
        write.csv(analysis_results(), file, row.names = TRUE)
      }
    )
    
    output$volcano_plot <- renderPlot({
      req(analysis_results())
      ggplot(analysis_results(), aes(x = log2FoldChange, y = -log10(padj))) +
        geom_point(aes(color = padj < input$p_value), alpha = 0.5) +
        scale_color_manual(values = c("grey", "red")) +
        labs(title = "火山图", x = "log2 Fold Change", y = "-log10(padj)") +
        theme_minimal()
    })
    
    output$download_volcano <- downloadHandler(
      filename = function() {
        paste("volcano_plot_", Sys.Date(), ".png", sep = "")
      },
      content = function(file) {
        ggsave(file, plot = last_plot(), device = "png")
      }
    )
  })
}