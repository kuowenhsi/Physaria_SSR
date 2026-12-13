default_structure_pie_offsets <- tibble::tribble(
  ~population_code, ~dx, ~dy,
  "Pgl346_IN", -50000, -10000,
  "Pgl347_KY", -40000, 10000,
  "Pgl348_EXS", 55789.7, 35000,
  "Pgl349_KY", -115000, 50000,
  "Pgl350_KY", -80000, -45000,
  "Pgl351_KY", -25000, -60000,
  "Pgl352_KY", -40000, -90000.0,
  "Pgl353_EXS", 30000, -70000,
  "Pgl354_KY", 50000, -40000,
  "Pgl355_EXS", 50002.7, 20208.8,
  "Pgl356_TNE", 130000, -15000,
  "Pgl357_TNE", -8000, -61579.9,
  "Pgl358_TNW", 107868.5, 50000,
  "Pgl359_TNW", -50000, -40000,
  "Pgl360_TNW", 81983.0, 90000,
  "Pgl361_TNW", 50000, 60000,
  "Pgl362_TNW", -8547.2, 60000
)

structure_pie_offset_file <- function(repo_root) {
  file.path(repo_root, "data", "geospatial", "P_globosa_map", "structure_pie_offsets.csv")
}

read_structure_pie_offsets <- function(path) {
  defaults <- default_structure_pie_offsets
  if (!file.exists(path)) return(defaults)
  saved <- readr::read_csv(path, col_types = "cdd", show_col_types = FALSE)
  if (!identical(names(saved), names(defaults)) || anyDuplicated(saved$population_code) ||
      !setequal(saved$population_code, defaults$population_code) ||
      any(!is.finite(saved$dx) | !is.finite(saved$dy))) {
    stop("Invalid pie offsets in ", path)
  }
  saved[match(defaults$population_code, saved$population_code), ]
}

label_structure_pies <- function(points) {
  points %>%
    dplyr::filter(population_code != "Pgl355_EXS") %>%
    dplyr::mutate(point_id = dplyr::case_when(
      population_code == "Pgl348_EXS" ~ "TR_01",
      population_code == "Pgl353_EXS" ~ "TR_02",
      TRUE ~ point_id
    ))
}

structure_pie_sample_labels <- function(points) {
  ggplot2::geom_text(
    data = points,
    ggplot2::aes(x = X_offset, y = Y_offset + pie_radius * 1.15, label = paste0("n=", n_samples)),
    vjust = 0,
    size = 3.2
  )
}

structure_pie_fill_scale <- function(cluster_cols) {
  k <- length(cluster_cols)
  title <- sprintf("STRUCTURE K = %d", k)
  labels <- paste("Cluster", seq_len(k))
  ggplot2::scale_fill_manual(
    values = stats::setNames(top1_cluster_colors()[seq_len(k)], cluster_cols),
    breaks = cluster_cols, labels = labels, name = title
  )
}
