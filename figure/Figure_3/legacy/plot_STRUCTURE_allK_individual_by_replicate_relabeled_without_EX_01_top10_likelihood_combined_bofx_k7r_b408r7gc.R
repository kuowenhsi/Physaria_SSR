args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) > 0) {
  script_path <- gsub("~+~", " ", sub("^--file=", "", file_arg[1]), fixed = TRUE)
  dirname(normalizePath(script_path, mustWork = TRUE))
} else {
  getwd()
}

repo_root <- normalizePath(file.path(script_dir, "..", "..", ".."), mustWork = TRUE)
source_script <- file.path(
  repo_root,
  "figure",
  "Figure_3",
  "legacy",
  "plot_STRUCTURE_allK_individual.R"
)

batch_dir <- file.path(repo_root, "results", "structure_batches", "batch_bofx_k7r")
selected_dir <- file.path(repo_root, "results", "structure_batches",
                          "combined_bofx_k7r_b408r7gc", "Top10_Likelihood_rep")
batch_sample_file <- file.path(batch_dir, "genotypes.txt")

replace_line <- function(lines, old, new) {
  matches <- which(trimws(lines) == old)
  if (length(matches) != 1L) {
    stop("Expected one matching line in the shared script: ", old)
  }
  append(lines[-matches], new, after = matches - 1L)
}

# Reuse the plotting and alignment functions for the combined figure only.
script_lines <- readLines(source_script, warn = FALSE)
section_end <- match("########", trimws(script_lines))
script_lines <- script_lines[seq_len(section_end - 1L)]
script_lines <- script_lines[!startsWith(script_lines, "setwd(")]
script_lines <- replace_line(
  script_lines,
  'repo_root <- normalizePath(file.path(script_dir, "..", "..", ".."))',
  'repo_root <- get("repo_root", envir = .GlobalEnv)'
)
script_lines <- replace_line(
  script_lines,
  'structure_dir <- file.path(repo_root, "results", "structureHarvester")',
  'structure_dir <- file.path(selected_dir, "harvester")'
)
script_lines <- replace_line(
  script_lines,
  'sample_file <- file.path(repo_root, "data", "PG_All_structure.txt")',
  'sample_file <- batch_sample_file'
)
script_lines <- replace_line(
  script_lines, "for (k in 1:5) {", "for (k in integer(0)) {"
)
sample_pop_codes <- read.table(
  batch_sample_file, skip = 1L,
  colClasses = c("NULL", "integer", rep("NULL", 37L))
)[[1L]]

count_batch_runs <- function(ind_tbl, sample_meta, k) {
  n_samples <- nrow(sample_meta)
  n_runs <- nrow(ind_tbl) %/% n_samples
  if (n_runs < 1L || nrow(ind_tbl) != n_samples * n_runs ||
      !identical(ind_tbl$individual_index, rep(seq_len(n_samples), n_runs)) ||
      !identical(ind_tbl$pop_code, rep(sample_pop_codes, n_runs))) {
    stop("K", k, ".indfile does not match complete runs in batch genotype order.")
  }
  message("K = ", k, ": found ", n_runs, " runs of ", n_samples, " samples")
  n_runs
}

Sys.setenv(
  PHYSARIA_WEN_LABEL_FILE = file.path(
    repo_root,
    "data",
    "metadata",
    "Physaria_globosa_population_counts_from_individuals_relabeled.csv"
  )
)

# Reuse the shared layout with replicate rows at a fixed K.
combined_start <- match("k_values_combined <- 2:5", trimws(script_lines))
script_lines <- script_lines[seq_len(combined_start - 1L)]
script_lines <- replace_line(
  script_lines,
  "build_multi_k_barplot <- function(avg_tbl_list, k_values) {",
  "build_replicate_barplot <- function(avg_tbl_list, k, run_ids) {"
)
script_lines <- replace_line(script_lines, "max_k <- max(k_values)", "max_k <- k")
script_lines <- replace_line(
  script_lines,
  "long_tbl <- purrr::map2_dfr(avg_tbl_list, k_values, function(avg_tbl, k) {",
  "long_tbl <- purrr::map2_dfr(avg_tbl_list, run_ids, function(avg_tbl, run_id) {"
)
script_lines <- replace_line(
  script_lines,
  'K = factor(paste0("K = ", k), levels = paste0("K = ", k_values))',
  "Replicate = factor(run_id, levels = run_ids)"
)
script_lines <- replace_line(script_lines, "rows = vars(K),", "rows = vars(Replicate),")
eval(parse(text = script_lines))

manifest <- read_csv(file.path(selected_dir, "selected_files.csv"), show_col_types = FALSE)
summary_lines <- readLines(file.path(structure_dir, "summary.txt"), warn = FALSE)
stopifnot(!anyDuplicated(manifest$File), identical(sort(unique(as.integer(manifest$K))), 1:13))
run_dir <- file.path(output_dir, "top10_likelihood_combined_bofx_k7r_b408r7gc_by_replicate")
dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
n_samples <- nrow(sample_meta)
cluster_order <- list(`3` = c(1, 3, 2), `4` = c(4, 1, 3, 2), `5` = c(1, 5, 4, 3, 2))

for (k in 1:13) {
  selected <- manifest[manifest$K == k, ]
  pattern <- sprintf("^[AB]_K%02d_run[0-9]+_f\\t", k)
  files <- sub("\\t.*$", "", grep(pattern, summary_lines, value = TRUE))
  stopifnot(length(files) == nrow(selected), setequal(files, selected$File))

  ind_tbl <- read_indfile(file.path(structure_dir, sprintf("K%d.indfile", k)), k)
  stopifnot(count_batch_runs(ind_tbl, sample_meta, k) == length(files))
  labels <- cluster_order[[as.character(k)]]
  if (is.null(labels)) labels <- seq_len(k)
  cluster_cols <- paste0("cluster_", seq_len(k))

  get_q <- function(file) {
    rows <- (match(file, files) - 1L) * n_samples + seq_len(n_samples)
    as.matrix(ind_tbl[rows, cluster_cols])
  }
  ref <- get_q(selected$File[1L])
  run_tables <- map(selected$File, function(file) {
    q <- get_q(file)
    if (k > 1L && file != selected$File[1L]) {
      similarity <- suppressWarnings(cor(ref, q))
      similarity[is.na(similarity)] <- -1
      perm <- solve_LSAP(similarity - min(similarity) + 1e-9, maximum = TRUE)
      q <- q[, perm, drop = FALSE]
    }
    q <- q / rowSums(q)
    colnames(q) <- paste0("cluster_", labels)
    bind_cols(sample_meta, as_tibble(q)) %>% filter(population_label != "EX_01")
  })

  p <- build_replicate_barplot(run_tables, k, selected$Replicate) +
    labs(title = sprintf("K = %d | Top 10 by likelihood", k), y = "Ancestry composition")
  if (k > 8L) {
    p <- p + scale_fill_manual(values = grDevices::hcl.colors(k, "Dark 3"))
  }
  ggsave(file.path(run_dir, sprintf("STRUCTURE_K%02d_top10_likelihood_replicates.png", k)),
         plot = p, width = 10, height = max(2.3, 0.6 + 0.75 * nrow(selected)), dpi = 300)
}
