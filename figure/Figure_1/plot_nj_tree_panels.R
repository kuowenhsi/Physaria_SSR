plot_labeled_tree <- function(tree) {
  label_cex <- 1.05
  label_gap <- 0.012
  # Let ape reserve room for the full labels, then draw mixed-font text.
  ape::plot.phylo(tree, cex = label_cex, font = 1, tip.color = "transparent",
       edge.color = "transparent",
       label.offset = label_gap, underscore = TRUE)
  coords <- get("last_plot.phylo", envir = ape::.PlotPhyloEnv)
  labels <- as.expression(lapply(tree$tip.label, function(label) {
    if (!startsWith(label, "P. ")) return(label)
    species <- sub("^(P\\. [a-z]+) .*$", "\\1", label)
    population_id <- substring(label, nchar(species) + 1L)
    bquote(italic(.(species)) * plain(.(population_id)))
  }))
  tips <- seq_len(ape::Ntip(tree))
  # Reserve space using the rendered labels rather than the longer plain strings.
  label_fraction <- strwidth(labels, units = "inches", cex = label_cex) / par("pin")[1L]
  right_limit <- max((coords$xx[tips] + label_gap) / (1 - label_fraction)) * 1.025
  par(new = TRUE)
  ape::plot.phylo(tree, cex = label_cex, font = 1, show.tip.label = FALSE,
       x.lim = c(0, right_limit), y.lim = c(0.8, ape::Ntip(tree) + 0.2))
  coords <- get("last_plot.phylo", envir = ape::.PlotPhyloEnv)
  text(coords$xx[tips] + label_gap, coords$yy[tips], labels,
       adj = c(0, 0.5), cex = label_cex, col = "black")
}

plot_bootstrap_tree <- function(tree) {
  plot_labeled_tree(tree)
  # Place support labels beside their nodes, separating overlapping text boxes.
  coords <- get("last_plot.phylo", envir = ape::.PlotPhyloEnv)
  labels <- tree$node.label
  labeled <- which(!is.na(labels) & nzchar(labels))
  nodes <- ape::Ntip(tree) + labeled
  labels <- labels[labeled]
  label_cex <- 0.95
  widths <- strwidth(labels, cex = label_cex)
  heights <- strheight(labels, cex = label_cex)
  x <- coords$xx[nodes] - 0.15 * widths
  y <- coords$yy[nodes] + 0.75 * heights
  original_y <- y
  for (iteration in seq_len(if (length(nodes) >= 2L) 100L else 0L)) {
    moved <- FALSE
    for (i in seq_len(length(nodes) - 1L)) {
      for (j in seq.int(i + 1L, length(nodes))) {
        horizontal_overlap <- x[i] > x[j] - widths[j] && x[j] > x[i] - widths[i]
        gap <- 0.7 * (heights[i] + heights[j])
        if (horizontal_overlap && abs(y[i] - y[j]) < gap) {
          direction <- if (original_y[i] >= original_y[j]) 1 else -1
          shift <- (gap - abs(y[i] - y[j])) / 2 + 1e-6
          y[i] <- y[i] + direction * shift
          y[j] <- y[j] - direction * shift
          moved <- TRUE
        }
      }
    }
    if (!moved) break
  }
  # Manual placements: right of the node and centered at its exact height.
  right_centered <- labels %in% c("70.4", "52.7", "53.7", "84.7", "62.5")
  x[right_centered] <- coords$xx[nodes[right_centered]] + 0.004
  y[right_centered] <- coords$yy[nodes[right_centered]]
  shifted <- !right_centered & abs(y - original_y) > 0.1 * heights
  segments(coords$xx[nodes[shifted]], coords$yy[nodes[shifted]],
           x[shifted], y[shifted], col = "grey55", lwd = 0.6)
  text(x[!right_centered], y[!right_centered], labels[!right_centered],
       adj = c(1, 0.5), cex = label_cex)
  text(x[right_centered], y[right_centered], labels[right_centered],
       adj = c(0, 0.5), cex = label_cex)
  ape::add.scale.bar()
}
