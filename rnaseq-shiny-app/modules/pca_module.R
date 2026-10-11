library(shiny)
library(ggplot2)
library(DESeq2)

# PCA Module UI
pca_module_ui <- function(id) {
  ns <- NS(id)
  tagList(
    sidebarPanel(
      fileInput(ns("counts_file"), "Upload Counts File", 
                accept = c(".csv")),
      selectInput(ns("group_col"), "Select Group Column", choices = NULL),
      actionButton(ns("run_pca"), "Run PCA"),
      downloadButton(ns("download_pca_plot"), "Download PCA Plot"),
      numericInput(ns("plot_width"), "Plot Width", value = 800),
      numericInput(ns("plot_height"), "Plot Height", value = 600),
      selectInput(ns("color_palette"), "Color Palette", 
                  choices = c("Default", "Dark2", "Set1")),
      selectInput(ns("ggplot_theme"), "GGPlot2 Theme", 
                  choices = c("theme_gray", "theme_minimal", "theme_classic"))
    ),
    mainPanel(
      tableOutput(ns("pca_table")),
      plotOutput(ns("pca_plot"))
    )
  )
}

# PCA Module Server
pca_module_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    
    counts_data <- reactive({
      req(input$counts_file)
      read.csv(input$counts_file$datapath, row.names = 1)
    })
    
    observe({
      req(counts_data())
      updateSelectInput(session, "group_col", 
                        choices = colnames(counts_data()))
    })
    
    pca_results <- eventReactive(input$run_pca, {
      req(input$group_col)
      dds <- DESeqDataSetFromMatrix(countData = counts_data(),
                                    colData = data.frame(condition = counts_data()[, input$group_col]),
                                    design = ~ condition)
      dds <- DESeq(dds)
      rlog_data <- rlog(dds)
      pca <- prcomp(t(assay(rlog_data)), center = TRUE, scale. = TRUE)
      pca
    })
    
    output$pca_table <- renderTable({
      req(pca_results())
      pca_data <- as.data.frame(pca_results()$x)
      pca_data$Sample <- rownames(pca_data)
      pca_data
    })
    
    output$pca_plot <- renderPlot({
      req(pca_results())
      pca_data <- as.data.frame(pca_results()$x)
      pca_data$Sample <- rownames(pca_data)
      ggplot(pca_data, aes_string(x = "PC1", y = "PC2", color = "Sample")) +
        geom_point(size = 3) +
        theme_get() +
        theme_minimal() +
        labs(title = "PCA Plot") +
        theme(plot.title = element_text(hjust = 0.5)) +
        scale_color_manual(values = if (input$color_palette == "Default") {
          NULL
        } else {
          scales::brewer_pal(palette = input$color_palette)(length(unique(pca_data$Sample)))
        })
    })
    
    output$download_pca_plot <- downloadHandler(
      filename = function() {
        paste("pca_plot", Sys.Date(), ".png", sep = "")
      },
      content = function(file) {
        png(file, width = input$plot_width, height = input$plot_height)
        print(output$pca_plot())
        dev.off()
      }
    )
  })
}