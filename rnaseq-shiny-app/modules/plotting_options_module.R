library(shiny)

plotting_options_module_ui <- function(id) {
  ns <- NS(id)
  tagList(
    h3("Plotting Options"),
    sidebarPanel(
      numericInput(ns("plot_width"), "Plot Width (in pixels)", value = 800, min = 100),
      numericInput(ns("plot_height"), "Plot Height (in pixels)", value = 600, min = 100),
      selectInput(ns("aspect_ratio"), "Aspect Ratio", choices = c("1:1", "16:9", "4:3"), selected = "16:9"),
      selectInput(ns("color_palette"), "Color Palette", choices = c("Default", "Dark2", "Set1", "Set2")),
      selectInput(ns("ggplot_theme"), "GGPlot2 Theme", choices = c("theme_gray", "theme_bw", "theme_minimal", "theme_classic")),
      actionButton(ns("apply_options"), "Apply Options")
    )
  )
}

plotting_options_module_server <- function(id, plot_output) {
  moduleServer(id, function(input, output, session) {
    observeEvent(input$apply_options, {
      plot_output$width <- input$plot_width
      plot_output$height <- input$plot_height
      plot_output$aspect_ratio <- input$aspect_ratio
      plot_output$color_palette <- input$color_palette
      plot_output$ggplot_theme <- input$ggplot_theme
    })
  })
}