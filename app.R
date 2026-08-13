# ══════════════════════════════════════════════════════════════════════════════
# Spatial Transcriptomics Viewer
# ══════════════════════════════════════════════════════════════════════════════
#
# PURPOSE
#   Interactive Shiny app for exploring single-cell spatial transcriptomics
#   data. Given a flat data frame (parquet or RDS) in which every row is a
#   cell, the app renders two side-by-side WebGL scatter plots — one focused
#   on cell-type identity, one on gene expression — overlaid on the tissue
#   coordinate space.
#
# INPUT DATA FORMAT
#   The input file must be a data frame with the following columns:
#     • sample            — sample / slide identifier
#     • cell_type         — annotated cell-type label
#     • CenterX_global_px — x coordinate in global pixel space
#     • CenterY_global_px — y coordinate in global pixel space
#     • <gene symbols>    — remaining columns are treated as gene expression
#                           values (e.g. normalised SCT counts)
#
# CONTROLS  (three cascading selectors)
#   1. Sample ID   — filters all cells to the chosen tissue section
#   2. Cell Type   — selects which cell type to highlight in the left plot
#   3. Gene        — selects which gene drives colouring in both plots
#
# PLOTS
#   Left  — Cell-type highlight
#     · All cells not belonging to the selected cell type are shown in grey.
#     · Cells of the selected type are plotted on top, coloured by the
#       expression of the selected gene (viridis colour scale), so you can
#       simultaneously see where the cell type localises and how much of the
#       gene it expresses.
#
#   Right — Gene expression (all cells)
#     · Every cell in the sample is coloured by the expression of the selected
#       gene, giving a tissue-wide view of the
#       gene's spatial distribution.
#
# INTERACTIVITY
#   Both plots are rendered with WebGL (via plotly + toWebGL()) for smooth
#   performance even with hundreds of thousands of cells. Users can:
#     • Scroll to zoom in / out
#     • Click-drag to pan
#     • Hover for a tooltip showing cell type and gene expression value
#     • Double-click to reset to the full tissue view
#
# USAGE
#   shiny::runApp("./app.R")
#
# ══════════════════════════════════════════════════════════════════════════════

library(shiny)
library(ggplot2)
library(dplyr)
library(plotly)

# Known metadata columns — everything else is treated as a gene
METADATA_COLS <- c(
  "cell_type", "CenterX_global_px", "CenterY_global_px", "sample"
)

# Default RDS path (relative to spatial_app/ which is Shiny's working directory).
DEFAULT_RDS_PATH <- "data/normalised_cell_gene_expr_df.parquet"

# ── UI ────────────────────────────────────────────────────────────────────────

ui <- fluidPage(
  
  tags$head(
    tags$style(HTML("
      body { font-family: 'Helvetica Neue', Arial, sans-serif; background: #f8f9fa; }
      .title-panel { padding: 16px 0 8px; }
      .title-panel h2 { font-size: 1.5rem; font-weight: 600; color: #2c3e50; }
      .control-card {
        background: #ffffff;
        border: 1px solid #dee2e6;
        border-radius: 8px;
        padding: 16px 20px 8px;
        margin-bottom: 16px;
      }
      .plot-card {
        background: #ffffff;
        border: 1px solid #dee2e6;
        border-radius: 8px;
        padding: 12px;
      }
      .section-label {
        font-size: 0.75rem;
        font-weight: 600;
        text-transform: uppercase;
        letter-spacing: 0.05em;
        color: #6c757d;
        margin-bottom: 6px;
      }
      .shiny-input-container { margin-bottom: 8px; }
      hr { border-color: #dee2e6; margin: 12px 0; }
      .app-summary {
        background: #eef2f7;
        border-left: 4px solid #4a90d9;
        border-radius: 0 6px 6px 0;
        padding: 14px 18px;
        margin-bottom: 16px;
        font-size: 1rem;
        color: #3d4a5c;
        line-height: 1.75;
      }
      .app-summary p { margin-bottom: 0.6em; }
      .app-summary p:last-child { margin-bottom: 0; }
      .app-authors {
        margin-top: 10px;
        font-size: 0.88rem;
        color: #5a6a7e;
      }
      .app-date {
        margin-top: 4px;
        font-size: 0.85rem;
        color: #8a97a8;
      }
      .selector-hint {
        font-size: 0.78rem;
        color: #8a97a8;
        margin-top: -4px;
        margin-bottom: 6px;
      }
    "))
  ),
  
  div(class = "title-panel",
      fluidRow(
        column(12, h2("Spatial Transcriptomics Viewer"))
      )
  ),
  
  div(class = "app-summary",
      p(
        "This app enables interactive exploration of CosMx targeted-panel spatial transcriptomics",
        "data generated in collaboration with ONJ. By default, it loads a flat data frame",
        "(3,130,868 \u00d7 1,068) in which each row represents a single cell, with columns containing",
        "the sample ID, annotated cell type, sample-specific spatial coordinates, and per-sample",
        "SCTransform-normalised gene expression values."
      ),
      p(
        "Users can select a", tags$b("sample"), "to subset the data, then choose a",
        tags$b("cell type"), "and a", tags$b("gene"), "of interest to generate two side-by-side",
        "spatial maps. The", tags$b("left panel"), "highlights the selected cell type \u2014 with",
        "those cells coloured according to the expression of the chosen gene \u2014 revealing both",
        "the spatial localisation of the population and its gene expression pattern. The",
        tags$b("right panel"), "displays", tags$em("all"), "cells coloured by the same gene\u2019s",
        "expression, providing a tissue-wide view of its spatial distribution across all cell types."
      ),
      p(
        "Both visualisations are fully interactive and support zooming, panning, cropping, and",
        "high-resolution screenshots."
      ),
      div(class = "app-authors",
          tags$b("Authors: "),
          "Mengyuan Shen (",
          tags$a("shen.m@wehi.edu.au", href = "mailto:shen.m@wehi.edu.au"),
          "), Stefano Mangiola"
      ),
      div(class = "app-date",
          tags$b("Published: "),
          format(Sys.Date(), "%B %d, %Y")
      )
  ),
  
  # ── File path ────────────────────────────────────────────────────────────────
  div(class = "control-card",
      p(class = "section-label", "Data"),
      fluidRow(
        column(8,
               textInput(
                 "rds_path",
                 label       = "Input file path",
                 value       = DEFAULT_RDS_PATH,
                 placeholder = "data/normalised_cell_gene_expr_df.parquet",
                 width       = "100%"
               )
        ),
        column(2,
               br(),
               actionButton(
                 "load_btn", "Load",
                 class = "btn-primary",
                 style = "margin-top: 2px; width: 100%;"
               )
        ),
        column(2,
               br(),
               uiOutput("load_status")
        )
      )
  ),
  
  # ── Row 1: Sample selector ───────────────────────────────────────────────────
  div(class = "control-card",
      p(class = "section-label", "Sample"),
      fluidRow(
        column(4,
               selectizeInput(
                 "sample_id", label = "Sample ID",
                 choices = character(0),
                 options = list(placeholder = "Search sample\u2026"),
                 width   = "100%"
               )
        )
      )
  ),
  
  # ── Row 2: Cell type (left) + Gene (both) ───────────────────────────────────
  div(class = "control-card",
      p(class = "section-label", "Layer"),
      fluidRow(
        column(6,
               selectizeInput(
                 "cell_type", label = "Cell Type",
                 choices = character(0),
                 options = list(placeholder = "Search cell type\u2026"),
                 width   = "100%"
               )
        ),
        column(6,
               selectizeInput(
                 "gene", label = "Gene",
                 choices  = character(0),
                 options  = list(placeholder = "Search gene\u2026"),
                 width    = "100%"
               )
        )
      )
  ),
  
  # ── Plots ────────────────────────────────────────────────────────────────────
  fluidRow(
    column(6,
           div(class = "plot-card",
               plotlyOutput("cell_type_plot", height = "520px")
           )
    ),
    column(6,
           div(class = "plot-card",
               plotlyOutput("gene_plot", height = "520px")
           )
    )
  ),
  
  br()
)

# ── Server ────────────────────────────────────────────────────────────────────

server <- function(input, output, session) {
  
  # Load parquet from disk path when Load button is clicked
  data_raw <- eventReactive(input$load_btn, {
    path <- trimws(input$rds_path)
    validate(need(nzchar(path), "Please enter a file path."))
    validate(need(file.exists(path), paste0("File not found:\n", path)))
    withProgress(message = "Loading parquet\u2026", value = 0.3, {
      df <- arrow::read_parquet(path)
      setProgress(1)
      df
    })
  }, ignoreNULL = FALSE)
  
  # Status badge next to the Load button
  output$load_status <- renderUI({
    df <- data_raw()
    if (is.null(df)) return(NULL)
    n <- format(nrow(df), big.mark = ",")
    tags$span(
      style = "color:#198754; font-size:0.85rem; line-height:2.6;",
      paste0("\u2713 ", n, " cells")
    )
  })
  
  # Populate selectors once data is loaded
  observe({
    df <- req(data_raw())
    
    samples    <- sort(unique(df$sample))
    cell_types <- c("\u2014 All cells \u2014", sort(unique(df$cell_type)))
    gene_cols  <- setdiff(names(df), c(METADATA_COLS, ".cell"))
    
    updateSelectizeInput(session, "sample_id", choices = samples,    selected = samples[1],             server = TRUE)
    updateSelectizeInput(session, "cell_type", choices = cell_types, selected = "\u2014 All cells \u2014", server = TRUE)
    updateSelectizeInput(session, "gene",      choices = gene_cols,  selected = gene_cols[1],            server = TRUE)
  })
  
  # Subset to selected sample
  data_sample <- reactive({
    df <- req(data_raw())
    req(input$sample_id)
    filter(df, sample == input$sample_id)
  })
  
  # ── Cell-type highlight plot ─────────────────────────────────────────────────
  # "— All cells —": all cells coloured by gene (same as right panel)
  # specific cell type: that type coloured by gene (viridis), others grey
  output$cell_type_plot <- renderPlotly({
    df       <- req(data_sample())
    ct_sel   <- req(input$cell_type)
    gene_sel <- req(input$gene)
    
    validate(
      need(gene_sel %in% names(df), "Selected gene not found in data."),
      need(
        ct_sel != "\u2014 All cells \u2014",
        "Select a cell type above to generate this plot."
      )
    )
    
    {
      validate(need(ct_sel %in% df$cell_type, "Selected cell type not present in this sample."))
      
      df_other     <- filter(df, cell_type != ct_sel)
      df_highlight <- filter(df, cell_type == ct_sel) |> arrange(.data[[gene_sel]])
      
      p <- ggplot(df, aes(x = CenterX_global_px, y = CenterY_global_px)) +
        geom_point(
          data  = df_other,
          aes(text = paste0("Cell type: ", cell_type)),
          color = "grey85", size = 0.2, alpha = 0.5
        ) +
        geom_point(
          data = df_highlight,
          aes(color = .data[[gene_sel]],
              text  = paste0("Cell type: ", cell_type,
                             "<br>", gene_sel, ": ", round(.data[[gene_sel]], 3))),
          size = 0.3
        ) +
        scale_color_viridis_c(option = "viridis") +
        scale_y_reverse() +
        theme_void(base_size = 13) +
        labs(
          title = paste0(ct_sel, "  \u2014  ", input$sample_id),
          color = gene_sel
        ) +
        theme(
          plot.title   = element_text(size = 11, face = "bold", margin = margin(b = 6)),
          legend.title = element_text(size = 9),
          legend.text  = element_text(size = 8)
        )
    }
    
    ggplotly(p, tooltip = "text") |>
      toWebGL() |>
      layout(yaxis = list(scaleanchor = "x", scaleratio = 1)) |>
      config(
        scrollZoom = TRUE,
        displayModeBar  = TRUE,
        modeBarButtonsToRemove = c(
          "sendDataToCloud", "select2d", "lasso2d",
          "autoScale2d", "hoverClosestCartesian", "hoverCompareCartesian"
        ),
        displaylogo = FALSE
      )
  })
  
  # ── Gene-expression plot ─────────────────────────────────────────────────────
  # All cells coloured by chosen gene expression (lightgrey → blue → darkred)
  output$gene_plot <- renderPlotly({
    df       <- req(data_sample())
    gene_sel <- req(input$gene)
    
    validate(
      need(gene_sel %in% names(df), "Selected gene not found in data.")
    )
    
    p <- arrange(df, .data[[gene_sel]]) |>
      ggplot(aes(
        x     = CenterX_global_px,
        y     = CenterY_global_px,
        color = .data[[gene_sel]],
        text  = paste0("Cell type: ", cell_type,
                       "<br>", gene_sel, ": ",
                       round(.data[[gene_sel]], 3))
      )) +
      geom_point(size = 0.2) +
      scale_color_gradientn(colors = c("lightgrey", "blue", "darkred")) +
      scale_y_reverse() +
      theme_void(base_size = 13) +
      labs(
        title = paste0(gene_sel, "  \u2014  ", input$sample_id),
        color = gene_sel
      ) +
      theme(
        plot.title   = element_text(size = 11, face = "bold", margin = margin(b = 6)),
        legend.title = element_text(size = 9),
        legend.text  = element_text(size = 8)
      )
    
    ggplotly(p, tooltip = "text") |>
      toWebGL() |>
      layout(
        yaxis = list(scaleanchor = "x", scaleratio = 1)
      ) |>
      config(
        scrollZoom = TRUE,
        displayModeBar  = TRUE,
        modeBarButtonsToRemove = c(
          "sendDataToCloud", "select2d", "lasso2d",
          "autoScale2d", "hoverClosestCartesian", "hoverCompareCartesian"
        ),
        displaylogo = FALSE
      )
  })
}

shinyApp(ui = ui, server = server)

# shiny::runApp("./app.R")