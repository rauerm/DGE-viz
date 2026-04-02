#!/usr/bin/env Rscript

# One-command local launcher for the DGE-viz Shiny app.
# - Uses renv if available / configured (this repo sources renv/activate.R via .Rprofile).
# - Restores packages from renv.lock (non-interactive).

args <- commandArgs(trailingOnly = TRUE)
port <- NA_integer_
if (length(args) > 0) {
  port <- suppressWarnings(as.integer(args[[1]]))
}

if (requireNamespace("renv", quietly = TRUE) && file.exists("renv.lock")) {
  message("[run_local] Restoring packages via renv...")
  try(renv::restore(prompt = FALSE), silent = TRUE)
}

message("[run_local] Starting Shiny app...")
if (is.na(port)) {
  shiny::runApp(".", launch.browser = TRUE)
} else {
  shiny::runApp(".", launch.browser = TRUE, port = port)
}
