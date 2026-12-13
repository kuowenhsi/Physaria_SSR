# Run with Rscript figure/Figure_3/generate_Figure_3.R.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_path <- sub("^--file=", "", file_arg[1])
figure_dir <- dirname(normalizePath(gsub("~+~", " ", script_path, fixed = TRUE),
                                    mustWork = TRUE))

files <- c(
  "Figure_3B_PCA_18_markers_without_EX_01.png",
  "Figure_3C_pairwise_FST_GSTprime_18_markers_without_EX_01.png",
  "STRUCTURE_K02_K03_K04_K05_K07_K09_K11_individual_top1_combined_relabeled_without_EX_01_TR.png"
)
panels <- lapply(file.path(figure_dir, "panels", files), magick::image_read)
sizes <- do.call(rbind, lapply(panels, magick::image_info))

# Preserve each source image's pixel dimensions and reserve room for labels.
gap <- 30
label_band <- 150
top_height <- max(sizes$height[1:2])
width <- max(sum(sizes$width[1:2]) + gap, sizes$width[3])
height <- top_height + sizes$height[3] + 2 * label_band
left <- c(0, sizes$width[1] + gap, (width - sizes$width[3]) / 2)
top <- c(label_band, label_band, top_height + 2 * label_band)

combine_panels <- function(panels, draw_panel) {
  figure <- cowplot::ggdraw()
  for (i in seq_along(panels)) {
    figure <- figure +
      draw_panel(
        panels[[i]], x = left[i] / width, y = 1 - (top[i] + sizes$height[i]) / height,
        width = sizes$width[i] / width, height = sizes$height[i] / height
      ) +
      cowplot::draw_label(
        LETTERS[i], x = (left[i] + 42) / width, y = 1 - (top[i] - label_band / 2) / height,
        hjust = 0, fontface = "bold", size = 14
      )
  }
  figure
}

output <- file.path(figure_dir, "Figure_3.png")
dpi <- 600
ggplot2::ggsave(output, combine_panels(panels, cowplot::draw_image), device = ragg::agg_png, units = "px",
                width = width, height = height, dpi = dpi, bg = "white")
message("Wrote ", output)

load_plot <- function(name, object) {
  path <- file.path(figure_dir, "scripts", name)
  plot_env <- new.env(parent = globalenv())
  plot_env$commandArgs <- function(...) paste0("--file=", path)
  sys.source(path, envir = plot_env)
  plot_env[[object]]
}

old_options <- options(physaria.figure_3_build_only = TRUE)
vector_panels <- tryCatch(list(
  load_plot("plot_Figure_3B_18_markers.R", "figure"),
  load_plot("plot_Table_5_18_markers.R", "plot") +
    ggplot2::guides(fill = ggplot2::guide_colourbar(display = "rectangles")),
  load_plot("plot_STRUCTURE_K02_K05_individual_top1_combined_relabeled_without_EX_01.R",
            "figure_3_structure")
), finally = options(old_options))

pdf_output <- file.path(figure_dir, "Figure_3.pdf")
pdf_temp <- tempfile(fileext = ".pdf")
ggplot2::ggsave(pdf_temp, combine_panels(vector_panels, cowplot::draw_plot),
                device = grDevices::cairo_pdf, units = "in",
                width = width / dpi, height = height / dpi, bg = "white")
if (!file.copy(pdf_temp, pdf_output, overwrite = TRUE)) {
  stop("Could not copy the rendered PDF to ", pdf_output)
}
unlink(pdf_temp)
message("Wrote ", pdf_output)
