library(patchwork)

for (folder in c(path_main, path_supplementary)) {
  if (!dir.exists(folder) && !dir.create(folder, recursive = TRUE)) stop(folder)
}

theme_analysis <- theme_minimal() +
  theme(panel.grid = element_blank(), axis.line = element_line(color = "black"))

save_figure <- function(plot, filename, width, height, folder = path_main) {
  ggsave(
    file.path(folder, filename), plot = plot,
    width = width, height = height, units = "mm", dpi = 600
  )
}
