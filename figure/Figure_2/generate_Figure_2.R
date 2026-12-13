# Run with Rscript figure/Figure_2/generate_Figure_2.R.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_path <- sub("^--file=", "", file_arg[1])
figure_dir <- dirname(normalizePath(gsub("~+~", " ", script_path, fixed = TRUE),
                                    mustWork = TRUE))

maps <- lapply(file.path(figure_dir, "panels", c(
  "Physaria_globosa_outgroup_map.png",
  "P_globosa_water_overlay_scatterpie_K09_hfp.png"
)), magick::image_read)
sizes <- lapply(maps, magick::image_info)
width <- max(vapply(sizes, function(size) size$width, numeric(1)))
heights <- vapply(sizes, function(size) round(width * size$height / size$width),
                  numeric(1))

panels <- lapply(maps, function(map) cowplot::ggdraw() + cowplot::draw_image(map))
combine_maps <- function(panels) {
  cowplot::plot_grid(
    plotlist = panels, ncol = 1, nrow = 2, rel_heights = heights,
    labels = c("A", "B"), label_x = 0.043, label_y = 0.995,
    hjust = 0, vjust = 1, label_size = 17
  )
}

dpi <- 900
output <- file.path(figure_dir, "Figure_2.png")
ggplot2::ggsave(output, combine_maps(panels), device = ragg::agg_png, units = "px",
                width = width, height = sum(heights), dpi = dpi, bg = "white")
message("Wrote ", output)

pdf_output <- file.path(figure_dir, "Figure_2.pdf")
pdf_temp <- tempfile(fileext = ".pdf")
grDevices::cairo_pdf(pdf_temp, width = width / dpi, height = sum(heights) / dpi)
old_options <- options(physaria.figure_2_vector = TRUE, physaria.structure_map_k = 9L)
tryCatch({
  load_map <- function(name) {
    path <- file.path(figure_dir, "scripts", name)
    map_env <- new.env()
    map_env$commandArgs <- function(...) paste0("--file=", path)
    sys.source(path, envir = map_env)
    map_env
  }
  outgroup <- load_map("Physaria_globosa_outgroup_map.R")
  ancestry <- load_map("plot_P_globosa_water_overlay_scatterpie_K02_K08_hfp.R")
  print(combine_maps(list(outgroup$map_layout, ancestry$p)), newpage = FALSE)
}, finally = {
  options(old_options)
  invisible(dev.off())
})
if (!file.copy(pdf_temp, pdf_output, overwrite = TRUE)) {
  stop("Could not copy the rendered PDF to ", pdf_output)
}
unlink(pdf_temp)
message("Wrote ", pdf_output)
