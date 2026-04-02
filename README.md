# DGE-viz

Upload your DGE (differential gene expression) table to the shiny app, visualize the gene expression (MA plots, volcano plot), and select your gene set. Then export the genes from the table of selected genes.

## Run locally

This repository uses `renv` for reproducible package versions (see `renv.lock`).

### Option A: One command

From the project root:

`Rscript run_local.R`

Optional: specify a port:

`Rscript run_local.R 3838`

### Option B: Manual

In an R session from the project root:

`renv::restore()`

Then:

`shiny::runApp()`
