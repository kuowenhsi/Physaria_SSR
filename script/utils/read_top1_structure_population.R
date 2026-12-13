top1_cluster_labels <- function(k, previous, current) {
  if (k <= 5L) return(list(1:2, c(1, 2, 3), c(2, 3, 4, 1), c(4, 3, 1, 2, 5))[[k - 1L]])
  previous_cols <- paste0("cluster_", seq_len(k - 1L))
  current_cols <- paste0("cluster_", seq_len(k))
  similarity <- suppressWarnings(cor(previous[, previous_cols, drop = FALSE],
                                      current[, current_cols, drop = FALSE]))
  similarity[is.na(similarity)] <- -1
  matched <- as.integer(clue::solve_LSAP(similarity - min(similarity), maximum = TRUE))
  labels <- rep(k, k)
  labels[matched] <- seq_len(k - 1L)
  labels
}

top1_cluster_colors <- function() {
  c(ggokabeito::scale_fill_okabe_ito()$palette(8),
    "#882255", "#44AA99", "#332288", "#AA4499", "#999933")
}

read_top1_structure_population <- function(repo_root, k, wen_lookup) {
  batches <- file.path(repo_root, "results", "structure_batches")
  selected_dir <- file.path(batches, "combined_bofx_k7r_b408r7gc", "Top10_Likelihood_rep")
  manifest <- readr::read_csv(file.path(selected_dir, "selected_files.csv"), show_col_types = FALSE)
  genotypes <- readLines(file.path(batches, "batch_bofx_k7r", "genotypes.txt"), warn = FALSE)
  samples <- stringr::str_extract(trimws(genotypes[-1L]), "^\\S+")
  pop <- stringr::str_extract(samples, "Pg[0-9]+")
  labels <- apply_wen_label_from_pg(pop, wen_lookup)
  stopifnot(!anyNA(labels), all(labels %in% wen_lookup$wen_label))

  previous <- NULL
  # Match colors on the same plotted individuals as the combined ancestry figure.
  visible <- pop != "Pg355"
  for (current_k in seq.int(min(k, 5L), k)) {
    selected <- manifest[manifest$K == current_k, ]
    stopifnot(nrow(selected) == 10L)
    final <- readLines(file.path(selected_dir, selected$File[1L]), warn = FALSE)
    start <- match("Inferred ancestry of individuals:", trimws(final))
    rows <- final[start + 1L + seq_along(samples)]
    fields <- strsplit(trimws(sub(":.*$", "", rows)), "\\s+")
    index <- as.integer(vapply(fields, `[[`, "", 1L))
    printed_ids <- vapply(fields, `[[`, "", 2L)
    stopifnot(identical(index, seq_along(samples)), all(startsWith(samples, printed_ids)))
    q <- do.call(rbind, strsplit(trimws(sub("^[^:]+:", "", rows)), "\\s+"))
    stopifnot(ncol(q) == current_k)
    q <- matrix(as.numeric(q), ncol = current_k)
    totals <- rowSums(q)
    stopifnot(all(is.finite(q)), all(totals > 0))
    q <- q / totals
    colnames(q) <- paste0("cluster_", seq_len(current_k))
    order <- top1_cluster_labels(current_k, previous, q[visible, , drop = FALSE])
    colnames(q) <- paste0("cluster_", order)
    previous <- q[visible, , drop = FALSE]
  }
  message("K = ", k, ": mapping top replicate ", selected$Replicate[1L])
  tibble::add_column(tibble::as_tibble(q), population_label = labels, .before = 1) %>%
    dplyr::group_by(population_label) %>%
    dplyr::summarise(dplyr::across(dplyr::starts_with("cluster_"), mean), .groups = "drop")
}
