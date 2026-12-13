# Run with Rscript figure/Figure_1/generate_Figure_1.R.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_path <- sub("^--file=", "", file_arg[1])
figure_dir <- dirname(normalizePath(gsub("~+~", " ", script_path, fixed = TRUE),
                                    mustWork = TRUE))
project_dir <- normalizePath(file.path(figure_dir, "..", ".."), mustWork = TRUE)

photo <- magick::image_read(file.path(project_dir, "photo", "PXL_20210518_124213650.jpg"))
photo <- magick::image_rotate(photo, 90)
tree_prefix <- file.path(
  figure_dir,
  "Physaria_globosa_and_Outgroup_population_nei_da_filtered_18_loci_NJ_TX_01_bootstrap"
)
tree <- magick::image_read(paste0(tree_prefix, ".png"))
photo_size <- magick::image_info(photo)
tree_size <- magick::image_info(tree)

# Match the tree's pixel height and preserve both panels' aspect ratios.
height <- tree_size$height
photo_width <- round(height * photo_size$width / photo_size$height)
width <- photo_width + tree_size$width
split <- photo_width / width

panel_labels <- list(
  ggplot2::annotate("rect", xmin = 0.007, xmax = 0.029,
                    ymin = 0.947, ymax = 0.989, fill = "white"),
  cowplot::draw_label("A", x = 0.012, y = 0.98, hjust = 0, vjust = 1,
                      fontface = "bold", size = 17),
  cowplot::draw_label("B", x = split + 0.012, y = 0.98, hjust = 0, vjust = 1,
                      fontface = "bold", size = 17)
)

combined <- cowplot::ggdraw() +
  cowplot::draw_image(photo, width = split, height = 1) +
  cowplot::draw_image(tree, x = split, width = 1 - split, height = 1) +
  panel_labels

png_dpi <- 900
output <- file.path(figure_dir, "Figure_1.png")
ggplot2::ggsave(output, combined, device = ragg::agg_png, units = "px",
                width = width, height = height, dpi = png_dpi, bg = "white")
message("Wrote ", output, " (", width, " × ", height, " px)")

# Place the photo at 600 pixels per inch of its final PDF panel.
photo_dpi <- 600
pdf_photo <- magick::image_resize(photo, sprintf("%dx%d!",
  round(photo_width / png_dpi * photo_dpi),
  round(height / png_dpi * photo_dpi)
))
pdf_overlay <- cowplot::ggdraw() +
  cowplot::draw_image(pdf_photo, width = split, height = 1) +
  panel_labels

# Render the saved phylo tree directly on the PDF device to retain editable text
# and vector branches. Overlay the photo and panel labels on the same page.
source(file.path(figure_dir, "plot_nj_tree_panels.R"))
bootstrap_tree <- readRDS(paste0(tree_prefix, ".rds"))
pdf_output <- file.path(figure_dir, "Figure_1.pdf")
pdf_temp <- tempfile(fileext = ".pdf")
grDevices::pdf(pdf_temp, width = width / png_dpi, height = height / png_dpi)
tryCatch({
  par(fig = c(split, 1, 0, 1), mar = c(0.5, 1, 0.5, 0.5))
  plot_bootstrap_tree(bootstrap_tree)
  print(pdf_overlay, newpage = FALSE)
}, finally = invisible(dev.off()))
if (!file.copy(pdf_temp, pdf_output, overwrite = TRUE)) {
  stop("Could not copy the rendered PDF to ", pdf_output)
}
unlink(pdf_temp)
message("Wrote ", pdf_output)
