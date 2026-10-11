library(shiny)
library(shinydashboard)
library(DT)

dashboardPage(
  dashboardHeader(title = "RNA-seq Analysis"),
  
  dashboardSidebar(
    sidebarMenu(
      menuItem("Data Input", tabName = "data_input", icon = icon("upload")),
      menuItem("PCA Plot", tabName = "pca_plot", icon = icon("chart-bar")),
      menuItem("DESeq2 Analysis", tabName = "deseq2_analysis", icon = icon("chart-line")),
      menuItem("Volcano Plot", tabName = "volcano_plot", icon = icon("fire")),
      menuItem("Settings", tabName = "settings", icon = icon("cog"))
    )
  ),
  
  dashboardBody(
    tabItems(
      tabItem(tabName = "data_input",
              fluidRow(
                box(title = "Upload Counts File", status = "primary", solidHeader = TRUE,
                    fileInput("counts_file", "Choose counts file", accept = c(".csv")),
                    actionButton("load_data", "Load Data"),
                    DTOutput("counts_table")
                )
              )
      ),
      
      tabItem(tabName = "pca_plot",
              fluidRow(
                box(title = "PCA Plot", status = "primary", solidHeader = TRUE,
                    plotOutput("pca_plot"),
                    downloadButton("download_pca", "Download PCA Plot"),
                    uiOutput("pca_options")
                )
              )
      ),
      
      tabItem(tabName = "deseq2_analysis",
              fluidRow(
                box(title = "DESeq2 Analysis", status = "primary", solidHeader = TRUE,
                    numericInput("fold_change", "Fold Change", value = 2, min = 1),
                    numericInput("p_value", "Adjusted p-value", value = 0.05, min = 0, max = 1),
                    actionButton("run_deseq2", "Run DESeq2"),
                    DTOutput("deseq2_results"),
                    downloadButton("download_deseq2", "Download DESeq2 Results")
                )
              )
      ),
      
      tabItem(tabName = "volcano_plot",
              fluidRow(
                box(title = "Volcano Plot", status = "primary", solidHeader = TRUE,
                    plotOutput("volcano_plot"),
                    downloadButton("download_volcano", "Download Volcano Plot")
                )
              )
      ),
      
      tabItem(tabName = "settings",
              fluidRow(
                box(title = "Plotting Options", status = "primary", solidHeader = TRUE,
                    uiOutput("plotting_options")
                )
              )
      )
    )
  )
)