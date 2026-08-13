# spatial_expression_rshiny

Spatial Transcriptomics Viewer — an interactive R/Shiny app for exploring per-cell spatial transcriptomics data (CosMx targeted-panel). The app displays two side-by-side WebGL scatterplots: one highlighting a selected cell type (coloured by expression of a chosen gene) and the other showing tissue-wide spatial expression for the same gene.

## Features
- Load a flat per-cell table (parquet).
- Filter by sample/slide.
- Highlight a selected cell type and colour by gene expression.
- Tissue-wide gene expression map.
- WebGL rendering (plotly::toWebGL) for interactive performance with large cell counts.
- Hover tooltips, zoom, pan, and high-resolution screenshot capability.
- 
## Requirements
- R (>= 4.0 recommended)
- R packages:
  - shiny
  - ggplot2
  - dplyr
  - plotly
  - arrow
  - viridis

Install required packages in R:
```r
install.packages(c("shiny", "ggplot2", "dplyr", "plotly", "viridis", "arrow"))
```
Note: `arrow` sometimes requires system-level libraries; follow Arrow R package installation instructions for your OS.

## Input data format
The app expects a flat table (each row = single cell). Supported file types: parquet (preferred via arrow) or RDS. The table must include the following columns:

- `sample` — sample / slide identifier
- `cell_type` — annotated cell-type label
- `CenterX_global_px` — x coordinate in global pixel space
- `CenterY_global_px` — y coordinate in global pixel space
- `<gene symbols>` — remaining columns are treated as gene expression values (e.g., SCTransform-normalised counts)

The default path used by the app is `data/normalised_cell_gene_expr_df.parquet` (relative to the app working directory). You can change the path in the UI and click Load.

## (optional) Example: create a minimal test parquet
If you have existing parquet file, skip this section.
```r
library(arrow)

df <- data.frame(
  sample = rep("S1", 1000),
  cell_type = sample(c("T cell", "B cell", "Macrophage"), 1000, replace = TRUE),
  CenterX_global_px = runif(1000, 0, 1000),
  CenterY_global_px = runif(1000, 0, 1000),
  GENE_A = rnorm(1000, 0, 1),
  GENE_B = rpois(1000, 2)
)

dir.create("data", showWarnings = FALSE)
write_parquet(df, "data/normalised_cell_gene_expr_df.parquet")
```

## Run the app
From the repository root:
```bash
R -e "shiny::runApp('app.R')"
```
or open `app.R` in RStudio and click "Run App".

Use the UI:
1. Enter the input file path (or leave default) and click Load.
2. Select a Sample ID to subset the data.
3. Choose a Cell Type (left panel) and a Gene (both panels).
4. Interact with plots: zoom, pan, hover; double-click to reset.

## Notes & troubleshooting
- Large datasets (millions of rows) are supported via WebGL rendering, but memory usage depends on the available R session memory. For very large files consider running the app on a machine with sufficient RAM or pre-filtering by sample before loading.
- If `arrow::read_parquet()` fails, ensure you have the Arrow C++ libraries and the R arrow package installed correctly for your platform.

## Files
- `app.R` — Main Shiny app (single-file). Contains UI and server logic: data loading, selectors, and plotting.
- `README.md` — this file.
