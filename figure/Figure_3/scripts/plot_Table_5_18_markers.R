# Figure 3C compares the 16 P. globosa populations at 18 microsatellite loci.
# The upper triangle shows Weir-Cockerham FST. The lower triangle shows
# Nei's population-number-corrected GST, labeled G'st (Nei) in GenoDive.
# Blank diagonal cells represent self-pairs. The companion CSVs report
# the pairwise estimates, GST locus counts, and per-locus diversity components.
# Run with Rscript figure/Figure_3/scripts/plot_Table_5_18_markers.R.
library(tidyverse)
if (!requireNamespace("hierfstat", quietly = TRUE)) {
  stop("Install hierfstat first: install.packages(\"hierfstat\")")
}

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_path <- gsub("~+~", " ", sub("^--file=", "", script_arg), fixed = TRUE)
script_dir <- dirname(normalizePath(script_path, mustWork = TRUE))
root <- normalizePath(file.path(script_dir, "..", "..", ".."))
# The input has one row per sample and two adjacent allele columns per locus.
# The population code is the sample ID with the final numeric suffix removed.
input <- file.path(root, "data", "microsatellite",
                   "Physaria_globosa_with_all_18_markers_named.txt")
markers <- scan(input, what = character(), nlines = 1, quiet = TRUE)
samples <- read.table(input, skip = 1, na.strings = c("-9", "0"))
stopifnot(length(markers) == 18L, !anyDuplicated(markers),
          ncol(samples) == 3L + 2L * length(markers),
          all(grepl("^[A-Z]+_[0-9]+_[0-9]+$", samples[[1]])))
population <- sub("_[0-9]+$", "", samples[[1]])
keep <- population != "EX_01"
alleles <- samples[keep, -(1:3), drop = FALSE]
names(alleles) <- paste0("allele_", seq_len(ncol(alleles)))
alleles$canonical_population_code <- population[keep]

# Import only these function definitions, skipping the legacy file's data
# loading and output loop. Only population ordering and plotting are shared.
required <- c("order_wen_labels", "tidy_pairwise_table",
              "build_heatmap")
helpers <- new.env()
for (expr in parse(file.path(script_dir, "..", "legacy", "plot_Table_5_heatmap.R"))) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      as.character(expr[[2]]) %in% required) {
    eval(expr, helpers)
  }
}
stopifnot(all(required %in% ls(helpers)))
pops <- helpers$order_wen_labels(unique(population[keep]))
# Omit the entire diploid genotype at a locus when either allele is missing.
a <- as.matrix(alleles[, seq(1, 2 * length(markers), 2)])
b <- as.matrix(alleles[, seq(2, 2 * length(markers), 2)])
missing <- is.na(a) | is.na(b)
a[missing] <- b[missing] <- NA
stopifnot(all(a > 0 & a < 1000, na.rm = TRUE),
          all(b > 0 & b < 1000, na.rm = TRUE))
# hierfstat expects integer population codes followed by one genotype
# column per locus. Use three digits per allele to encode each diploid call.
genotypes <- data.frame(population = match(population[keep], pops), a * 1000 + b)
names(genotypes) <- c("population", markers)

# FST (upper triangle). Weir & Cockerham (1984), doi:10.1111/j.1558-5646.1984.tb05657.x.
# hierfstat estimates theta for each pair as sum(A) / [sum(A) + sum(B) + sum(C)],
# where A, B, and C are the variance components among populations, among
# individuals within populations, and within individuals. The sums are over
# alleles and loci. All 18 markers are supplied to hierfstat.
calculate_pairwise_fst <- function(genotypes) {
  hierfstat::pairwise.WCfst(genotypes, diploid = TRUE)
}

fst <- calculate_pairwise_fst(genotypes)

# GST (lower triangle). Nei (1987), Molecular Evolutionary Genetics, pp. 164–165.
# See Meirmans & Hedrick (2011), doi:10.1111/j.1755-0998.2010.02927.x.
# hierfstat::basic.stats estimates Hs (within-population gene diversity)
# and Ht (total gene diversity), weighting the two populations equally and
# correcting for finite sample sizes using observed heterozygosity.
# The population-number correction is Dstp = k/(k-1) * (Ht-Hs), with k = 2,
# and Htp = Hs + Dstp. The multilocus estimate is sum(Dstp) / sum(Htp),
# equivalent to basic.stats()$overall["Fstp"].
# A shared fixed locus contributes zeros to both sums. Its individual ratio
# is undefined, but the multilocus ratio exists when the total Htp is positive.
calculate_pairwise_gst <- function(genotypes, pair, pair_names) {
  pair_genotypes <- genotypes[genotypes$population %in% pair, , drop = FALSE]
  counts <- rowsum(1L * !is.na(pair_genotypes[-1]), pair_genotypes$population)
  # The diploid sample-size correction requires N > 1, where N is the harmonic
  # mean of the sample sizes. Require data in both populations and N > 1.
  loci <- colnames(counts)[colSums(counts > 0L) == 2L & colSums(counts) > 2L]
  if (!length(loci)) {
    stop("No loci with enough scored genotypes for GST in ",
         paste(pair_names, collapse = " / "))
  }
  stats <- hierfstat::basic.stats(pair_genotypes[c("population", loci)],
                                diploid = TRUE, digits = 16)
  # basic.stats duplicates the input locus internally when given just one.
  components <- head(stats$perloc, length(loci))
  stopifnot(nrow(components) == length(loci),
            all(is.finite(components$Dstp)), all(is.finite(components$Htp)))
  total_htp <- sum(components$Htp)
  list(
    gst = if (total_htp > 0) sum(components$Dstp) / total_htp else NA_real_,
    per_locus = data.frame(
      locus = loci, population1 = pair_names[1], population2 = pair_names[2],
      Hs = components$Hs, Ht = components$Ht,
      Dstp = components$Dstp, Htp = components$Htp,
      GST_Nei_corrected = ifelse(components$Htp > 0, components$Fstp, NA_real_)
    )
  )
}

pairs <- combn(seq_along(pops), 2, simplify = FALSE)
pair_indices <- do.call(rbind, pairs)
estimates <- lapply(pairs, function(pair) {
  pair_names <- pops[pair]
  gst <- calculate_pairwise_gst(genotypes, pair, pair_names)
  list(
    summary = data.frame(
      population_1 = pair_names[1], population_2 = pair_names[2],
      FST_WC84 = fst[as.character(pair[1]), as.character(pair[2])],
      GST_Nei_corrected = gst$gst,
      GST_loci_used = nrow(gst$per_locus)
    ),
    per_locus = gst$per_locus
  )
})
pairwise <- bind_rows(lapply(estimates, `[[`, "summary"))
gst_loci <- bind_rows(lapply(estimates, `[[`, "per_locus"))
stopifnot(nrow(pairwise) == choose(length(pops), 2),
          all(is.finite(pairwise$FST_WC84)))
values <- matrix(NA_real_, length(pops), length(pops), dimnames = list(pops, pops))
values[pair_indices] <- pairwise$FST_WC84
values[pair_indices[, 2:1]] <- pairwise$GST_Nei_corrected
long <- helpers$tidy_pairwise_table(as_tibble(values, rownames = "population"))
plot <- helpers$build_heatmap(long, fill_option = "cividis") +
  labs(title = expression("Upper:" ~ F[ST] ~~ "|" ~~ "Lower:" ~ G[ST]^minute))
# Keep the legacy filename for existing manuscript references.
output <- file.path(root, "figure", "Figure_3", "panels", "Figure_3C_pairwise_FST_GSTprime_18_markers_without_EX_01.png")
if (!isTRUE(getOption("physaria.figure_3_build_only"))) {
  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  support_dir <- file.path(root, "figure", "Figure_3", "supporting", "heatmap")
  dir.create(support_dir, recursive = TRUE, showWarnings = FALSE)
  support_file <- file.path(support_dir, basename(output))
  write_csv(gst_loci, sub("\\.png$", "_GST_per_locus.csv", support_file))
  write_csv(pairwise, sub("\\.png$", ".csv", support_file))
  writeLines(c("The upper triangle shows Weir-Cockerham FST (1984) from hierfstat::pairwise.WCfst().",
               "The lower triangle shows Nei's corrected GST (1987), the estimator described for GenoDive's G'st (Nei).",
               "Diversity components come from hierfstat::basic.stats(). Multilocus GST is sum(Dstp) / sum(Htp).",
               "The panel contains 18 loci and excludes EX_01 and incomplete diploid genotypes.",
               "Each GST pair uses loci scored in both populations with a harmonic mean sample size above one.",
               "Loci fixed for the same allele contribute zero to both sums and have undefined per-locus GST.",
               paste("The number of loci per GST pair ranged from",
                     min(pairwise$GST_loci_used), "to", max(pairwise$GST_loci_used)),
               paste("hierfstat version:", packageVersion("hierfstat"))),
             sub("\\.png$", "_methods.txt", support_file))
  ggsave(output, plot, width = 3.7, height = 3.5, dpi = 600)
  message(sum(!keep), " EX_01 samples excluded; ", sum(keep), " samples, ",
          length(pops), " populations, ", nrow(long), " plotted cells. Saved ", output)
}
