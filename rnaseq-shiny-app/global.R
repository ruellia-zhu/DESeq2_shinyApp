# Load the canonical implementation for Shiny's legacy ui.R/server.R loader.
.compat_app_env <- new.env(parent = globalenv())
source(file.path("..", "DESeq2_shinyApp_v1.3.0.r"), local = .compat_app_env)
