# Regenerate the three top-run panels and both sets of per-K replicate figures.
args <- commandArgs(FALSE)
script <- sub("^--file=", "", grep("^--file=", args, value = TRUE)[1])
root <- normalizePath(file.path(dirname(gsub("~+~", " ", script, fixed = TRUE)), "../../.."))
batch_name <- "batch_c2jjru_l"
batch <- file.path(root, "results", "structure_batches", batch_name)
out <- file.path(root, "figure", "Figure_3", "supporting", "STRUCTURE_individual_allK")
geno <- read.table(file.path(batch, "genotypes.txt"), skip = 1, stringsAsFactors = FALSE)
ids <- geno[[1]]
pop <- sub("_[0-9]+$", "", ids)
metadata <- read.csv(file.path(root, "data/metadata/Physaria_globosa_population_counts_from_individuals_relabeled.csv"))
idx <- match(pop, metadata$Wen_Label)
stopifnot(!anyNA(idx), !anyDuplicated(ids))
region <- sub("_.*", "", pop)
visible <- which(pop != "EX_01")
ord <- visible[order(factor(region[visible], levels = unique(region[visible])),
                     metadata$canonical_population_code[idx[visible]], -visible)]
library(tidyverse)
samples <- tibble(sample_id = ids, population_label = pop,
                  population = sub("_.*", "", metadata$canonical_population_code[idx]),
                  sample_order = seq_along(ids), state = region)
palette <- c(ggokabeito::scale_fill_okabe_ito()$palette(8),
             "#882255", "#44AA99", "#332288", "#AA4499", "#999933")

read_q <- function(path, k) {
  lines <- readLines(path, warn = FALSE)
  i <- match("Inferred ancestry of individuals:", trimws(lines))
  rows <- lines[i + 1L + seq_along(ids)]
  left <- read.table(text = sub(":.*", "", rows))
  q <- as.matrix(read.table(text = sub("^[^:]*:", "", rows)))
  stopifnot(identical(left[[1]], seq_along(ids)), identical(left[[2]], ids),
            identical(left[[4]], geno[[2]]), ncol(q) == k, all(is.finite(q)),
            all(q >= 0), all(abs(rowSums(q) - 1) <= k * 0.0005 + 1e-8))
  q / rowSums(q)
}

align <- function(reference, q) {
  if (ncol(q) == 1L) return(q)
  sim <- suppressWarnings(cor(reference, q))
  sim[is.na(sim)] <- -1
  matches <- as.integer(clue::solve_LSAP(sim - min(sim), maximum = TRUE))
  q[, c(matches, setdiff(seq_len(ncol(q)), matches)), drop = FALSE]
}

build_ancestry_plot <- function(avg_tbl_list, k_values, row_labels) {
  max_k <- max(k_values)
  cluster_cols <- paste0("cluster_", seq_len(max_k))

  population_levels <- avg_tbl_list[[1]] %>%
    mutate(
      state = factor(state, levels = unique(state)),
      population_number = readr::parse_number(population)
    ) %>%
    distinct(state, population_number, population_label) %>%
    arrange(state, population_number) %>%
    pull(population_label)

  long_tbl <- purrr::pmap_dfr(list(avg_tbl_list, k_values, row_labels), function(avg_tbl, k, label) {
    current_cluster_cols <- paste0("cluster_", seq_len(k))

    avg_tbl %>%
      mutate(
        state = factor(state, levels = unique(state)),
        population_number = readr::parse_number(population)
      ) %>%
      arrange(state, population_number, sample_order) %>%
      mutate(
        population_label = factor(
          population_label,
          levels = population_levels,
          labels = str_split_i(population_levels, "_", 2)
        ),
        sample_id = factor(sample_id, levels = rev(sample_id)),
        K = factor(label, levels = row_labels)
      ) %>%
      pivot_longer(
        cols = all_of(current_cluster_cols),
        names_to = "cluster",
        values_to = "membership"
      )
  }) %>%
    mutate(
      cluster = factor(cluster, levels = cluster_cols)
    )

  ggplot(long_tbl, aes(x = sample_id, y = membership, fill = cluster)) +
    geom_col(width = 1, color = NA, show.legend = FALSE) +
    ggh4x::facet_nested(
      cols = vars(state, population_label),
      rows = vars(K),
      scales = "free_x",
      space = "free_x"
    ) +
    ggokabeito::scale_fill_okabe_ito(name = "Cluster", drop = FALSE) +
    scale_y_continuous(
      limits = c(0, 1.001),
      breaks = seq(0.2, 1, by = 0.2),
      expand = c(0, 0)
    ) +
    labs(
      x = NULL,
      y = "Mean ancestry composition"
    ) +
    theme_bw(base_size = 8) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.y.left = element_text(size = 7),
      legend.position = "right",
      plot.title = element_text(face = "bold"),
      panel.spacing.x = grid::unit(0.05, "lines"),
      panel.spacing.y = grid::unit(0.15, "lines"),
      strip.placement = "outside",
      strip.text.x.top = element_text(angle = 0)
    )
}

ancestry_panel <- function(panels, labels, title) {
  ks <- vapply(panels, ncol, integer(1))
  tables <- lapply(panels, function(q) {
    colnames(q) <- paste0("cluster_", seq_len(ncol(q)))
    bind_cols(samples, as_tibble(q))[visible, ]
  })
  p <- build_ancestry_plot(tables, ks, labels) + labs(y = "Ancestry composition")
  if (nzchar(title)) {
    p <- p + labs(title = title)
    if (max(ks) > 8L) p <- p + scale_fill_manual(values = grDevices::hcl.colors(max(ks), "Dark 3"))
  } else if (max(ks) > 5L) {
    p <- p + scale_fill_manual(values = palette)
  }
  p
}

draw <- function(path, panels, labels, title, width, height, dpi) {
  ggsave(path, ancestry_panel(panels, labels, title),
         width = width, height = height, dpi = dpi, limitsize = FALSE)
}

build_only <- isTRUE(getOption("physaria.figure_3_build_only"))
replicate_types <- if (build_only) "top10_likelihood" else c("selected", "top10_likelihood")
top <- list()
for (type in replicate_types) {
  is_top <- type == "top10_likelihood"
  input <- file.path(batch, "unique_seeds", if (is_top) "Top10_Likelihood_rep" else "Highest_Likelihood_rep")
  manifest <- read.csv(file.path(input, "selected_files.csv"))
  stopifnot(!anyDuplicated(manifest$File), identical(sort(unique(manifest$K)), 1:13))
  folder <- file.path(out, paste(type, batch_name, "by_replicate", sep = "_"))
  if (!build_only) dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  for (k in 1:13) {
    runs <- subset(manifest, K == k)
    if (is_top) stopifnot(nrow(runs) == 10L)
    files <- file.path(input, runs$File)
    if (build_only) files <- files[1L]
    panels <- lapply(files, read_q, k = k)
    reference <- panels[[1]]
    if (is_top && k >= 2L) {
      # Preserve matched colors as K increases, assigning the new color last.
      if (k > 2L) {
        previous <- top[[k - 1L]]
        sim <- cor(previous[ord, ], reference[ord, ])
        sim[is.na(sim)] <- -1
        matched <- as.integer(clue::solve_LSAP(sim - min(sim), maximum = TRUE))
        reference <- reference[, c(matched, setdiff(seq_len(k), matched)), drop = FALSE]
      }
      top[[k]] <- reference
    }
    if (build_only) next
    panels <- lapply(panels, function(q) align(reference, q))
    height <- max(2.3, 0.6 + 0.75 * nrow(runs))
    draw(file.path(folder, sprintf("STRUCTURE_K%02d_%s_replicates.png", k, type)),
         panels, runs$Replicate, sprintf("K = %d | %s", k,
         if (is_top) "Top 10 by likelihood" else "Selected replicates"), 10, height, 300)
  }
}

figure_3_k <- c(2:5, 7, 9, 11)
if (build_only) {
  figure_3_structure <- ancestry_panel(top[figure_3_k], paste("K =", figure_3_k), "")
} else {
  for (ks in list(2:5, 2:13, figure_3_k)) {
    tag <- if (all(diff(ks) == 1L)) range(ks) else ks
    filename <- paste0("STRUCTURE_", paste(sprintf("K%02d", tag), collapse = "_"),
                       "_individual_top1_combined_relabeled_without_EX_01_TR.png")
    output_dir <- if (identical(ks, figure_3_k)) file.path(root, "figure", "Figure_3", "panels") else out
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    draw(file.path(output_dir, filename), top[ks], paste("K =", ks), "",
         7.25, switch(as.character(length(ks)), "4" = 4, "12" = 11, "7" = 5.5), 600)
  }
}
