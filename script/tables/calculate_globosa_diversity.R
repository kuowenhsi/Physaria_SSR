# From the project root: Rscript script/tables/calculate_globosa_diversity.R
input <- file.path("data", "microsatellite", "Physaria_globosa_structure_named.txt")
output <- file.path("results", "Physaria_globosa_population_diversity.csv")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0L) output <- args[1L]

lines <- trimws(readLines(input))
fields <- strsplit(lines[nzchar(lines)], "[[:space:]]+")
loci <- fields[[1L]]
stopifnot(!anyDuplicated(loci), all(lengths(fields[-1L]) == 3L + 2L * length(loci)))
rows <- do.call(rbind, fields[-1L])
population <- sub("_[0-9]+$", "", rows[, 1L])
stopifnot(!anyDuplicated(rows[, 1L]),
          nrow(unique(cbind(population, rows[, 2L]))) == length(unique(rows[, 2L])),
          length(unique(population)) == length(unique(rows[, 2L])))
groups <- split(seq_len(nrow(rows)), population)
alleles <- rows[, -(1:3), drop = FALSE]
missing <- alleles == "-9"
alleles[missing] <- NA_character_
pairs <- lapply(seq_along(loci), function(j) alleles[, c(2L * j - 1L, 2L * j)])

# Count copies from complete diploid genotypes for diversity statistics.
counts <- lapply(pairs, function(pair) {
  levels <- sort(unique(as.vector(pair[complete.cases(pair), , drop = FALSE])))
  vapply(groups, function(i) {
    genotypes <- pair[i, , drop = FALSE]
    copies <- genotypes[complete.cases(genotypes), , drop = FALSE]
    tabulate(match(as.vector(copies), levels), nbins = length(levels))
  }, integer(length(levels)))
})
g <- min(vapply(counts, function(x) min(colSums(x)), numeric(1)))
if (g < 2L) stop("At least one complete genotype per population and locus is needed for rarefaction.")

stats <- lapply(seq_along(groups), function(k) {
  i <- groups[[k]]
  per_locus <- vapply(seq_along(loci), function(j) {
    x <- counts[[j]][, k]
    total <- sum(x)
    pair <- pairs[[j]][i, , drop = FALSE]
    pair <- pair[complete.cases(pair), , drop = FALSE]
    ho <- mean(pair[, 1L] != pair[, 2L])
    # Nei (1987) within-population diversity using n complete diploid genotypes.
    n <- nrow(pair)
    gene_diversity <- 1 - sum((x / total)^2)
    he <- if (n > 1L) n / (n - 1) * (gene_diversity - ho / total) else NA_real_

    # Identity-based AMOVA within this population, summed over allele indicators.
    # With two copies per individual, the among-individual component is
    # (MS_among - MS_within) / 2, and the within-individual component is MS_within.
    ms_within <- ho
    ms_among <- if (n > 1L) n * (2 * gene_diversity - ho) / (n - 1) else NA_real_
    vc_among <- (ms_among - ms_within) / 2
    private <- sum(x > 0 & rowSums(counts[[j]] > 0) == 1L)
    richness <- sum(-expm1(lchoose(total - x[x > 0], g) - lchoose(total, g)))
    c(A = sum(x > 0), HO = ho, HE = he, AP = private, AR = richness,
      VC_among = vc_among, VC_within = ms_within)
  }, numeric(7L))
  m <- rowMeans(per_locus)
  valid_he <- !is.na(per_locus["HE", ])
  he <- mean(per_locus["HE", valid_he])
  ho_for_fis <- mean(per_locus["HO", valid_he])
  vc_among <- sum(per_locus["VC_among", valid_he])
  vc_total <- vc_among + sum(per_locus["VC_within", valid_he])
  n_missing <- sum(missing[i, , drop = FALSE])
  n_entries <- length(i) * ncol(alleles)
  data.frame(Population = names(groups)[k], n = length(i),
             Missing_allele_entries = n_missing, Allele_entries = n_entries,
             Missing_pct = 100 * n_missing / n_entries,
             A = m[["A"]], HO = m[["HO"]], HE = he,
             FIS_GIS_Nei = if (is.finite(he) && he > 0) 1 - ho_for_fis / he else NA_real_,
             FIS_AMOVA_WC84 = if (vc_total > 0) vc_among / vc_total else NA_real_,
             AP = sum(per_locus["AP", ]), AR = m[["AR"]], AR_gene_copies = g)
})
summary <- do.call(rbind, stats)
# Reserved for estimates from a fresh INEST fit of this dataset.
summary$N <- NA_real_
summary$b <- NA_real_
summary$FB <- NA_real_

dir.create(dirname(output), showWarnings = FALSE, recursive = TRUE)
write.csv(summary, output, row.names = FALSE, na = "")
cat(sprintf("Wrote %d populations to %s\n", nrow(summary), output))
cat(sprintf("Missing overall: %.4f%%. Mean population missingness: %.4f%%. AR depth: %d gene copies.\n",
            100 * sum(missing) / length(missing), mean(summary$Missing_pct), g))
