library(shiny)
library(DT)

data_input_module_ui <- function(id) {
  ns <- NS(id)
  tagList(
    sidebarPanel(
      fileInput(ns("counts_file"), "Upload Counts File", 
                accept = c(".csv")),
      actionButton(ns("load_data"), "Load Data"),
      hr(),
      h4("Plot Options"),
      numericInput(ns("plot_width"), "Plot Width", value = 800),
      numericInput(ns("plot_height"), "Plot Height", value = 600),
      selectInput(ns("color_palette"), "Color Palette", 
                  choices = c("Default", "Dark2", "Set1")),
      selectInput(ns("ggplot_theme"), "GGPlot2 Theme", 
                  choices = c("theme_gray", "theme_minimal", "theme_classic"))
    ),
    mainPanel(
      DTOutput(ns("counts_table")),
      plotOutput(ns("pca_plot")),
      downloadButton(ns("download_counts"), "Download Counts Table"),
      downloadButton(ns("download_pca"), "Download PCA Plot")
    )
  )
}

data_input_module_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    counts_data <- reactiveVal(NULL)

    observeEvent(input$load_data, {
      req(input$counts_file)
      counts <- read.csv(input$counts_file$datapath)
      counts_data(counts)
    })

    output$counts_table <- renderDT({
      req(counts_data())
      datatable(counts_data())
    })

    output$pca_plot <- renderPlot({
      req(counts_data())
      # PCA plotting logic goes here
    })

    output$download_counts <- downloadHandler(
      filename = function() {
        paste("counts_data", Sys.Date(), ".csv", sep = "")
      },
      content = function(file) {
        write.csv(counts_data(), file, row.names = FALSE)
      }
    )

    output$download_pca <- downloadHandler(
      filename = function() {
        paste("pca_plot", Sys.Date(), ".png", sep = "")
      },
      content = function(file) {
        png(file, width = input$plot_width, height = input$plot_height)
        # PCA plotting logic goes here
        dev.off()
      }
    )
  })
}