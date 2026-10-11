library(shiny)
library(shinyjs)
library(DT)
library(ggplot2)
library(DESeq2)

# Source modules
source("modules/data_input_module.R")
source("modules/pca_module.R")
source("modules/deseq2_module.R")
source("modules/volcano_plot_module.R")
source("modules/plotting_options_module.R")

# Load global configurations
source("config/app_config.R")

# Define UI
ui <- fluidPage(
  useShinyjs(),
  titlePanel("RNA-seq Analysis Shiny App"),
  
  sidebarLayout(
    sidebarPanel(
      dataInputModuleUI("data_input"),
      plottingOptionsModuleUI("plotting_options"),
      actionButton("run_analysis", "Run DESeq2 Analysis"),
      downloadButton("download_results", "Download Results")
    ),
    
    mainPanel(
      tabsetPanel(
        tabPanel("PCA Plot", pcaModuleUI("pca")),
        tabPanel("DESeq2 Results", DTOutput("deseq2_results")),
        tabPanel("Volcano Plot", volcanoPlotModuleUI("volcano_plot"))
      )
    )
  )
)

# Define server logic
server <- function(input, output, session) {
  data <- dataInputModuleServer("data_input")
  pcaResults <- pcaModuleServer("pca", data)
  deseq2Results <- deseq2ModuleServer("deseq2", data)
  volcanoPlotModuleServer("volcano_plot", deseq2Results)
  
  observeEvent(input$run_analysis, {
    req(data())
    req(input$plotting_options)
    
    # Run DESeq2 analysis
    deseq2Results$run(input$plotting_options)
    
    # Update results table
    output$deseq2_results <- renderDT({
      deseq2Results$getResults()
    })
  })
  
  output$download_results <- downloadHandler(
    filename = function() {
      paste("DESeq2_results_", Sys.Date(), ".csv", sep = "")
    },
    content = function(file) {
      write.csv(deseq2Results$getResults(), file, row.names = FALSE)
    }
  )
}

# Run the application 
shinyApp(ui = ui, server = server)