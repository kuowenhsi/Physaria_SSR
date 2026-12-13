# Figure 3B. Individual PCA and population centroids, following plot_PG_All_pca_dapc.R.
library(dplyr)
library(ggplot2)

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_path <- gsub("~+~", " ", sub("^--file=", "", script_arg), fixed = TRUE)
root <- normalizePath(file.path(dirname(script_path), "..", "..", ".."), mustWork = TRUE)
input <- file.path(root, "data", "microsatellite", "Physaria_globosa_with_all_18_markers_named.txt")
markers <- scan(input, what = character(), nlines = 1, quiet = TRUE)
raw <- read.table(input, skip = 1, header = FALSE)
stopifnot(length(markers) == 18L, !anyDuplicated(markers), ncol(raw) == 3L + 2L * length(markers))

population <- sub("_[^_]+$", "", raw[[1]])
keep <- population != "EX_01"
stopifnot(any(!keep))
raw <- raw[keep, , drop = FALSE]
population <- population[keep]
region <- sub("_.*", "", population)
# The reference figure uses gray crosses for the transplanted populations.
metadata <- data.frame(sample = raw[[1]], population = population, population_label = population,
                       species = "P. globosa", state = ifelse(region == "TR", "EX-S", region))
stopifnot(!anyDuplicated(metadata$sample))

loci <- setNames(vector("list", length(markers)), markers)
for (i in seq_along(markers)) {
  a <- raw[[2L * i + 2L]]
  b <- raw[[2L * i + 3L]]
  loci[[i]] <- ifelse(a <= 0 | b <= 0, NA_character_, paste(a, b, sep = "/"))
}

build_genind <- function(parsed_tbl) {
  adegenet::df2genind(
    parsed_tbl$loci,
    sep = "/",
    ploidy = 2,
    ind.names = parsed_tbl$metadata$sample,
    pop = parsed_tbl$metadata$population,
    NA.char = "NA",
    type = "codom"
  )
}

run_pca <- function(genind_obj, metadata) {
  geno_tab <- adegenet::tab(genind_obj, NA.method = "mean")
  pca_obj <- prcomp(geno_tab, center = TRUE, scale. = FALSE)

  explained <- (pca_obj$sdev^2) / sum(pca_obj$sdev^2)

  ind_scores <- as_tibble(pca_obj$x[, 1:2, drop = FALSE]) %>%
    setNames(c("Axis1", "Axis2")) %>%
    bind_cols(metadata)

  pop_scores <- ind_scores %>%
    group_by(population, population_label, species, state) %>%
    summarise(
      Axis1 = mean(Axis1),
      Axis2 = mean(Axis2),
      n = n(),
      .groups = "drop"
    )

  list(
    ind_scores = ind_scores,
    pop_scores = pop_scores,
    explained = explained
  )
}


state_colors <- c(
  "IN" = "#1b9e77",
  "KY" = "#d95f02",
  "EX-S" = "#7f7f7f",
  "TNE" = "#7570b3",
  "TNW" = "#e7298a",
  "Unknown" = "#666666"
)


plot_individual_ordination_with_population_overlay_statecolor <- function(scores, pop_scores, method, axis_labels, subtitle) {
  ggplot(scores, aes(x = Axis1, y = Axis2)) +
    geom_point(
      data = scores %>% filter(state != "EX-S"),
      aes(color = state),
      size = 1.6,
      alpha = 0.25
    ) +
    geom_point(
      data = scores %>% filter(state == "EX-S"),
      aes(color = state),
      shape = 4,
      size = 1.9,
      stroke = 0.55,
      alpha = 0.25
    ) +
    geom_point(
      data = pop_scores,
      aes(x = Axis1, y = Axis2, fill = state),
      inherit.aes = FALSE,
      shape = 21,
      color = "black",
      stroke = 0.35,
      alpha = 0.98,
      size = 3.2
    ) +
    ggrepel::geom_text_repel(
      data = pop_scores,
      aes(x = Axis1, y = Axis2, label = population_label, color = state),
      inherit.aes = FALSE,
      size = 3.1,
      fontface = "bold",
      max.overlaps = 50,
      seed = 42
    ) +
    scale_color_manual(values = state_colors, drop = FALSE) +
    scale_fill_manual(values = state_colors, drop = FALSE, guide = "none") +
    labs(
      title = NULL,
      subtitle = NULL,
      x = axis_labels[1],
      y = axis_labels[2],
      color = "State"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "none")
}


genotypes <- build_genind(list(loci = as.data.frame(loci), metadata = metadata))
stopifnot(identical(adegenet::indNames(genotypes), metadata$sample),
          adegenet::nLoc(genotypes) == length(markers))
pca <- run_pca(genotypes, metadata)
axis_labels <- sprintf("PC%d (%.1f%%)", 1:2, 100 * pca$explained[1:2])
figure <- plot_individual_ordination_with_population_overlay_statecolor(
  pca$ind_scores, pca$pop_scores, method = "PCA", axis_labels = axis_labels, subtitle = NULL
)
output <- file.path(root, "figure", "Figure_3", "panels", "Figure_3B_PCA_18_markers_without_EX_01.png")
if (!isTRUE(getOption("physaria.figure_3_build_only"))) {
  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  ggsave(output, figure, width = 3.5, height = 3.5, units = "in", dpi = 600)
  message(sprintf("%d individuals, %d populations. %s", nrow(metadata), nrow(pca$pop_scores),
                  paste(axis_labels, collapse = ", ")))
}
