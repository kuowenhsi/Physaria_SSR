# Run from the project root: Rscript figure/Figure_3/legacy/plot_outgroup_allele_ranges.R
# Optional arguments: outgroup STRUCTURE file, output PNG path, PG STRUCTURE file.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 3L) {
  stop("Usage: Rscript plot_outgroup_allele_ranges.R [outgroup.txt] [output.png] [PG.txt]",
       call. = FALSE)
}

input <- if (length(args) >= 1L) args[1L] else
  file.path("data", "microsatellite", "Outgroup_data_journal.pone.0247586.s007.txt")
output <- if (length(args) >= 2L) args[2L] else
  file.path("figure", "Figure_3", "supporting", "allele_ranges", "combined_microsatellite_allele_ranges.png")
pg_input <- if (length(args) >= 3L) args[3L] else
  file.path("data", "PG_All_structure.txt")

read_locus_ranges <- function(path) {
  lines <- trimws(readLines(path))
  lines <- lines[nzchar(lines)]
  if (length(lines) < 2L) {
    stop("Expected a locus header and at least one individual.", call. = FALSE)
  }

  fields <- strsplit(lines, "[[:space:]]+")
  loci <- fields[[1L]]
  if (anyDuplicated(loci) || any(!grepl("^[0-9]+[A-Za-z]*$", loci))) {
    stop(sprintf("Expected unique locus IDs with a numeric part in %s.", path),
         call. = FALSE)
  }
  individuals <- fields[-1L]
  expected_columns <- 3L + 2L * length(loci)
  bad_rows <- which(lengths(individuals) != expected_columns)
  if (length(bad_rows)) {
    stop(sprintf("Expected %d columns for individual row %d.",
                 expected_columns, bad_rows[1L]), call. = FALSE)
  }

  # Remove individual ID, population, and USEPOPINFO before parsing allele sizes.
  allele_tokens <- do.call(rbind, individuals)[, -(1:3), drop = FALSE]
  alleles <- matrix(suppressWarnings(as.numeric(allele_tokens)),
                    nrow = nrow(allele_tokens))
  if (any(!is.finite(alleles) | (alleles != -9 &
                                (alleles <= 0 | alleles != floor(alleles))))) {
    stop("Alleles must be positive integer lengths or -9.", call. = FALSE)
  }
  alleles[alleles == -9] <- NA_real_

  limits <- vapply(seq_along(loci), function(locus) {
    columns <- c(2L * locus - 1L, 2L * locus)
    observed <- alleles[, columns]
    if (all(is.na(observed))) return(c(NA_real_, NA_real_))
    range(observed, na.rm = TRUE)
  }, numeric(2L))
  colnames(limits) <- loci
  list(limits = limits, individuals = length(individuals))
}

datasets <- lapply(c(input, pg_input), read_locus_ranges)
source_limits <- do.call(cbind, lapply(datasets, `[[`, "limits"))
marker_names <- c(
  `8` = "pf008", `26` = "pf026", `33` = "pf033", `33a` = "pf033",
  `37` = "pf037", `58` = "pf058", `79` = "pf079", `82` = "pf082",
  `88` = "pf088", `93` = "pf093", `122` = "pf122",
  `2` = "pg002", `4` = "pg004", `12` = "pg012", `13` = "pg013",
  `23` = "pg023", `24` = "pg024", `29` = "pg029", `30` = "pg030",
  `33b` = "pg033", `39` = "pg039"
)
source_ids <- colnames(source_limits)
source_names <- unname(marker_names[source_ids])
source_names[is.na(source_names)] <- source_ids[is.na(source_names)]
loci <- unique(source_names)
marker_numbers <- as.numeric(sub("^[A-Za-z]+", "", sub("[A-Za-z]+$", "", loci)))
loci <- loci[order(marker_numbers, loci, method = "radix")]
marker_labels <- loci
unprefixed <- grepl("^[0-9]+$", loci)
marker_labels[unprefixed] <- sprintf("pf%03d", as.integer(loci[unprefixed]))

# Pool observed ranges across files using the table's marker names.
limits <- vapply(loci, function(locus) {
  observed <- source_limits[, source_names == locus]
  if (all(is.na(observed))) return(c(NA_real_, NA_real_))
  range(observed, na.rm = TRUE)
}, numeric(2L))

has_data <- !is.na(limits[1L, ])
y <- rev(seq_along(loci))
x_limits <- if (any(has_data)) extendrange(limits[, has_data], f = 0.08) else c(0, 1)
if (diff(x_limits) == 0) x_limits <- x_limits + c(-1, 1)

dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
png(output, width = 8, height = max(4, 1.6 + 0.25 * length(loci)),
    units = "in", res = 300)
tryCatch({
  par(mar = c(4.5, 5.5, 2.8, 1), las = 1)
  plot(NA, xlim = x_limits, ylim = c(0.5, length(loci) + 0.5),
       xlab = "Allele length (bp)", ylab = "Locus", yaxt = "n", xaxt = "n",
       main = "Outgroup and PG microsatellite allele ranges", bty = "l")
  if (any(has_data)) axis(1)
  axis(2, at = y, labels = marker_labels, tick = FALSE)
  abline(h = y, col = "grey92")
  segments(limits[1L, has_data], y[has_data],
           limits[2L, has_data], y[has_data], col = "#176A72", lwd = 2)
  points(c(limits[1L, has_data], limits[2L, has_data]), rep(y[has_data], 2L),
         pch = 19, col = "#176A72", cex = 0.7)
  if (any(!has_data)) {
    text(mean(x_limits), y[!has_data], "No observed alleles", col = "grey40", cex = 0.8)
  }
}, finally = invisible(dev.off()))

message(sprintf("Plotted %d loci across %d individuals to %s",
                length(loci), sum(vapply(datasets, `[[`, integer(1), "individuals")),
                output))
