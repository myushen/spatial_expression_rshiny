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
#   2. Cell Type(s) — one or more cell types to highlight in the left plot
#   3. Gene        — selects which gene drives colouring in the right plot
#
# PLOTS
#   Left  — Cell-type map (independent of the selected gene)
#     · "— All cells —" / empty: every cell is coloured by its annotated cell
#       type (CELL_COLORS palette), showing where each cell type is located.
#     · One or more cell types: those cells are shown in their palette colours
#       on top of all other cells in grey.
#
#   Right — Gene expression (all cells)
#     · Every cell in the sample is coloured by the expression of the selected
#       gene (lightgrey → blue → darkred), giving a tissue-wide view of the
#       gene's spatial distribution.
#
# INTERACTIVITY
#   Both plots are rendered with WebGL (via plotly + toWebGL()) for smooth
#   performance even with hundreds of thousands of cells. Users can:
#     • Scroll to zoom in / out
#     • Click-drag to pan (box-zoom via the modebar Zoom tool)
#     • Hover for a tooltip showing cell type and gene expression value
#     • Double-click to reset to the full tissue view
#     • Left-panel legend: click a cell type to hide / show it; double-click
#       to isolate it (double-click again to restore all)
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

ALL_CELLS <- "\u2014 All cells \u2014"

# Cell types missing from this palette are drawn in UNMAPPED_COLOR
UNMAPPED_COLOR <- "grey40"

# One hue family per lineage; subtypes within a lineage are shades of that hue
CELL_COLORS <- c(
  # === EPITHELIAL / TUMOUR — reds ===
  "Basal epithelial / tumour cells"            = "#99000D",
  "Basal-EMT tumour cells"                     = "#CB181D",
  "Proliferating epithelial / tumour cells"    = "#EF3B2C",
  "Squamous / transitional epithelial cells"   = "#FC7B6B",
  "Stem-like tumour cells"                     = "#5C0010",
  
  # === T CELLS / NK — blues ===
  "CD8+ T cells / NK cells"                   = "#1565C0",
  "Mixed T cell / myeloid niche"              = "#4F9BE8",
  "TLS-associated niche"                       = "#08306B",
  "\u03b3\u03b4 T cells"                       = "#90C4F0",
  
  # === B CELLS — purples ===
  "Na\u00efve / GC / regulatory B cells"       = "#4A148C",
  "Na\u00efve / transitional B cells"          = "#A56CD6",
  
  # === PLASMA CELLS — teals / cyans ===
  "Plasma cells (IgA+)"                        = "#004D40",
  "Plasma cells (IgG+)"                        = "#00897B",
  "Plasma cells (IgG/IgA high expressors)"     = "#4DB6AC",
  "Plasma cells (IgG/IgK)"                     = "#00838F",
  "Plasma cells (mixed isotype IgA/IgG)"       = "#26C6DA",
  "Plasma cells (transitional / IgD+IgM+)"    = "#A0E4EC",
  
  # === MYELOID / MACROPHAGES — oranges / browns ===
  "LAMs"                                       = "#A63603",
  "LAMP3+ migratory DCs"                       = "#FDAE6B",
  "Macrophages / TAMs"                         = "#E6550D",
  "Neutrophils / TANs"                         = "#FD8D3C",
  "TAMs"                                       = "#6B2A00",
  
  # === MAST CELLS — magentas ===
  "Mast cells"                                 = "#AD1457",
  "Mast cells (activated)"                     = "#F06EAA",
  
  # === FIBROBLASTS / STROMAL — greens ===
  "iCAFs"                                      = "#2E7D32",
  "Lipid-rich stromal fibroblasts / perivascular cells" = "#9CCC65",
  "myCAFs"                                     = "#0B3D12",
  "Smooth muscle cells / myofibroblasts"       = "#5DBB63",
  
  # === VASCULAR — yellows / golds ===
  "Endothelial cells"                          = "#B8860B",
  "Tumour-associated pericytes"                = "#FFD600"
)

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
        "spatial maps. The", tags$b("left panel"), "shows cell types only: with",
        tags$em("All cells"), "selected, every cell is coloured by its cell type, revealing where",
        "each population is located across the tissue; selecting one or more cell types highlights",
        "those populations against all other cells in grey. The",
        tags$b("right panel"), "displays", tags$em("all"), "cells coloured by the same gene\u2019s",
        "expression, providing a tissue-wide view of its spatial distribution across all cell types."
      ),
      p(
        "Both visualisations are fully interactive and support zooming, panning, cropping, and",
        "high-resolution screenshots, enabling smooth exploration even for datasets containing",
        "large numbers of cells. Scroll to zoom in and out, click-drag to pan, and",
        "double-click the plot to reset the view. In the left panel legend,", tags$b("click"),
        "a cell type to hide or show it, and", tags$b("double-click"), "a cell type to show it",
        "alone (double-click again to restore all cell types)."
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
                 "cell_type", label = "Cell Type(s)",
                 choices  = character(0),
                 multiple = TRUE,
                 options  = list(placeholder = "Search cell types\u2026", plugins = list("remove_button")),
                 width    = "100%"
               ),
               p(class = "selector-hint",
                 "Select one or more cell types to highlight; leave empty or choose \u201cAll cells\u201d to colour every cell by type.")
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
    cell_types <- c(ALL_CELLS, sort(unique(df$cell_type)))
    gene_cols  <- setdiff(names(df), c(METADATA_COLS, ".cell"))
    
    updateSelectizeInput(session, "sample_id", choices = samples,    selected = samples[1],   server = TRUE)
    updateSelectizeInput(session, "cell_type", choices = cell_types, selected = ALL_CELLS)
    updateSelectizeInput(session, "gene",      choices = gene_cols,  selected = gene_cols[1], server = TRUE)
  })
  
  # "All cells" and specific cell types are mutually exclusive: whichever was
  # added most recently wins
  prev_cell_type <- reactiveVal(ALL_CELLS)
  observeEvent(input$cell_type, {
    sel <- input$cell_type
    if (ALL_CELLS %in% sel && length(sel) > 1) {
      sel <- if (ALL_CELLS %in% prev_cell_type()) setdiff(sel, ALL_CELLS) else ALL_CELLS
      updateSelectizeInput(session, "cell_type", selected = sel)
    }
    prev_cell_type(sel)
  }, ignoreNULL = FALSE)
  
  # Subset to selected sample
  data_sample <- reactive({
    df <- req(data_raw())
    req(input$sample_id)
    filter(df, sample == input$sample_id)
  })
  
  # ── Cell-type highlight plot ─────────────────────────────────────────────────
  # No selection / "— All cells —": every cell coloured by its cell type
  # one or more cell types: those types in their palette colours, others grey
  output$cell_type_plot <- renderPlotly({
    df     <- req(data_sample())
    ct_sel <- setdiff(input$cell_type, ALL_CELLS)
    
    plot_theme <- theme_void(base_size = 13) +
      theme(
        plot.title   = element_text(size = 11, face = "bold", margin = margin(b = 6)),
        legend.title = element_text(size = 9),
        legend.text  = element_text(size = 8)
      )
    
    # Legend follows CELL_COLORS order; types missing from the palette go last
    present      <- unique(as.character(df$cell_type))
    unmapped     <- sort(setdiff(present, names(CELL_COLORS)))
    level_order  <- c(intersect(names(CELL_COLORS), present), unmapped)
    level_colors <- c(CELL_COLORS, setNames(rep(UNMAPPED_COLOR, length(unmapped)), unmapped))
    df$cell_type <- factor(df$cell_type, levels = level_order)
    
    color_scale <- scale_color_manual(values = level_colors, breaks = level_order)
    
    if (length(ct_sel) == 0) {
      p <- ggplot(df, aes(
        x     = CenterX_global_px,
        y     = CenterY_global_px,
        color = cell_type,
        text  = paste0("Cell type: ", cell_type)
      )) +
        geom_point(size = 0.2) +
        color_scale +
        scale_y_reverse() +
        guides(color = guide_legend(override.aes = list(size = 2))) +
        labs(
          title = paste0("All cell types  \u2014  ", input$sample_id),
          color = "Cell type"
        ) +
        plot_theme
    } else {
      validate(need(
        any(ct_sel %in% df$cell_type),
        "None of the selected cell types are present in this sample."
      ))
      
      df_other     <- filter(df, !cell_type %in% ct_sel)
      df_highlight <- filter(df, cell_type %in% ct_sel)
      
      title <- if (length(ct_sel) == 1) ct_sel else paste0(length(ct_sel), " cell types")
      
      p <- ggplot(df, aes(x = CenterX_global_px, y = CenterY_global_px)) +
        geom_point(
          data  = df_other,
          aes(text = paste0("Cell type: ", cell_type)),
          color = "grey85", size = 0.2, alpha = 0.5
        ) +
        geom_point(
          data  = df_highlight,
          aes(color = cell_type, text = paste0("Cell type: ", cell_type)),
          size  = 0.3
        ) +
        color_scale +
        scale_y_reverse() +
        guides(color = guide_legend(override.aes = list(size = 2))) +
        labs(
          title = paste0(title, "  \u2014  ", input$sample_id),
          color = "Cell type"
        ) +
        plot_theme
    }
    
    ggplotly(p, tooltip = "text") |>
      toWebGL() |>
      layout(
        dragmode = "pan",
        yaxis    = list(scaleanchor = "x", scaleratio = 1)
      ) |>
      config(
        scrollZoom      = TRUE,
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
        dragmode = "pan",
        yaxis    = list(scaleanchor = "x", scaleratio = 1)
      ) |>
      config(
        scrollZoom      = TRUE,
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