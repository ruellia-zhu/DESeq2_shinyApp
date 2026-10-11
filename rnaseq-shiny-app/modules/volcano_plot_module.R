library(shiny)
library(ggplot2)

volcanoPlotModuleUI <- function(id) {
  ns <- NS(id)
  tagList(
    sidebarPanel(
      numericInput(ns("fc_threshold"), "Fold Change Threshold:", value = 2, min = 0, step = 0.1),
      numericInput(ns("pval_threshold"), "Adjusted p-value Threshold:", value = 0.05, min = 0, step = 0.01),
      selectInput(ns("color_scheme"), "Color Scheme:", choices = c("Default", "Red-Blue", "Green-Orange")),
      selectInput(ns("ggtheme"), "GGPlot2 Theme:", choices = c("theme_gray", "theme_bw", "theme_minimal")),
      downloadButton(ns("download_volcano"), "Download Volcano Plot")
    ),
    mainPanel(
      plotOutput(ns("volcano_plot"))
    )
  )
}

volcanoPlotModule <- function(input, output, session, results_data) {
  output$volcano_plot <- renderPlot({
    req(results_data())
    
    data <- results_data()
    data$significant <- with(data, ifelse(padj < input$pval_threshold & abs(log2FoldChange) > input$fc_threshold, "Yes", "No"))
    
    ggplot(data, aes(x = log2FoldChange, y = -log10(padj), color = significant)) +
      geom_point(alpha = 0.6) +
      scale_color_manual(values = if (input$color_scheme == "Default") {
        c("No" = "grey", "Yes" = "red")
      } else if (input$color_scheme == "Red-Blue") {
        c("No" = "blue", "Yes" = "red")
      } else {
        c("No" = "orange", "Yes" = "green")
      }) +
      labs(title = "Volcano Plot", x = "Log2 Fold Change", y = "-Log10 Adjusted p-value") +
      do.call(input$ggtheme, list())
  })
  
  output$download_volcano <- downloadHandler(
    filename = function() {
      paste("volcano_plot", Sys.Date(), ".png", sep = "")
    },
    content = function(file) {
      png(file, width = 800, height = 600)
      print(output$volcano_plot())
      dev.off()
    }
  )
}