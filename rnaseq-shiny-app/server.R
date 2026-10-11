library(shiny)
library(DESeq2)
library(ggplot2)
library(readr)
library(dplyr)
library(tidyr)

source("R/data_processing.R")
source("R/deseq2_analysis.R")
source("R/plotting_functions.R")
source("R/utils.R")

shinyServer(function(input, output, session) {
  
  # 读取counts文件
  counts_data <- reactive({
    req(input$counts_file)
    read_counts(input$counts_file$datapath)
  })
  
  # PCA模块
  output$pca_plot <- renderPlot({
    req(counts_data())
    pca_results <- perform_pca(counts_data())
    plot_pca(pca_results, input$pca_color, input$pca_theme)
  })
  
  # DESeq2分析
  deseq_results <- reactive({
    req(counts_data())
    perform_deseq2_analysis(counts_data(), input$group_col, input$fold_change, input$p_value)
  })
  
  # 显示DESeq2结果
  output$deseq_table <- renderTable({
    req(deseq_results())
    deseq_results()
  })
  
  # 下载DESeq2结果
  output$download_deseq <- downloadHandler(
    filename = function() {
      paste("deseq2_results_", Sys.Date(), ".csv", sep = "")
    },
    content = function(file) {
      write.csv(deseq_results(), file, row.names = FALSE)
    }
  )
  
  # 火山图
  output$volcano_plot <- renderPlot({
    req(deseq_results())
    plot_volcano(deseq_results(), input$volcano_color, input$volcano_theme)
  })
  
  # 下载火山图
  output$download_volcano <- downloadHandler(
    filename = function() {
      paste("volcano_plot_", Sys.Date(), ".png", sep = "")
    },
    content = function(file) {
      ggsave(file, plot = last_plot(), device = "png", width = input$plot_width, height = input$plot_height)
    }
  )
  
  # 预留其他作图接口
  # output$other_plot <- renderPlot({
  #   # 其他作图逻辑
  # })
})