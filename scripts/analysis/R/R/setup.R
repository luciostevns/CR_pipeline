# Shared libraries and paths for both reports.
library(tidyverse)

base_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
while (!file.exists(file.path(base_dir, "config", "config.yaml")) ||
       !dir.exists(file.path(base_dir, "src", "crossreactivity"))) {
  parent <- dirname(base_dir)
  if (identical(parent, base_dir)) stop("Open the document from within CR_pipeline.")
  base_dir <- parent
}
analysis_dir <- file.path(base_dir, "scripts", "analysis", "R")
path_data <- file.path(base_dir, "data")
path_intermediate <- file.path(path_data, "intermediate")
path_processed <- file.path(path_data, "processed")
path_figures <- file.path(base_dir, "results", "figures")
path_main <- file.path(path_figures, "main")
path_supplementary <- file.path(path_figures, "supplementary")

source(file.path(analysis_dir, "R", "prepare_data.R"), local = TRUE)
