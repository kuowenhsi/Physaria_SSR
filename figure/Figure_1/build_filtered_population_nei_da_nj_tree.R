# Calculate population-level Nei's D_A distances and build an NJ tree rooted at TX_01.
# Run from the Physaria_SSR project root with the ape package installed.
#
# Examples (PowerShell):
#   Rscript figure/Figure_1/build_filtered_population_nei_da_nj_tree.R
#   Rscript figure/Figure_1/build_filtered_population_nei_da_nj_tree.R --all-18
#   Rscript figure/Figure_1/build_filtered_population_nei_da_nj_tree.R --all-18 "data/microsatellite/Physaria_spp_with_all_18_markers_named.txt" "results/my_da_run"
#
# The optional positional arguments are the input file and then the output prefix.
# Input is a whitespace-delimited STRUCTURE file: one locus-name header followed
# by one row per individual with three metadata fields and two alleles per locus.
# The population is the sample ID without its final numeric suffix (IN_01_01
# becomes IN_01). Apply the population exclusions before estimating frequencies.
# At each locus, omit a genotype if either allele is -9.
#
# The default run uses eight cross-species loci for every population pair.
# With --all-18, use the 18 P. globosa markers and average each pair over loci
# scored in both populations. The default 18-marker output prefix
# ends in "_18_loci" so the two runs can coexist. Rerunning the same prefix
# overwrites that run's files.
#
# Outputs under figure/Figure_1/ by default (suffixes appended to the output prefix):
#   _distance.csv                 population-by-population D_A matrix
#   _loci_used.csv                locus counts by pair (--all-18 only)
#   _NJ_TX_01.{nwk,png}           rooted tree and plot
#   _NJ_TX_01_bootstrap.{nwk,png,rds} rooted tree and plot with support percentages
library(ape)

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_path <- sub("^--file=", "", file_arg[1])
script_dir <- dirname(normalizePath(gsub("~+~", " ", script_path, fixed = TRUE),
                                    mustWork = TRUE))
source(file.path(script_dir, "plot_nj_tree_panels.R"))

args <- commandArgs(trailingOnly = TRUE)
all_18 <- "--all-18" %in% args
args <- args[args != "--all-18"]
if (length(args) > 2L) {
  stop("Usage: Rscript build_filtered_population_nei_da_nj_tree.R [--all-18] [input_file] [output_prefix]")
}
input <- if (length(args) >= 1L) args[1L] else file.path(
  "data", "microsatellite", "Physaria_spp_with_all_18_markers_named.txt"
)
output_prefix <- if (length(args) == 2L) args[2L] else file.path(
  "figure", "Figure_1", paste0("Physaria_globosa_and_Outgroup_population_nei_da_filtered",
                    if (all_18) "_18_loci" else "")
)

lines <- trimws(readLines(input))
fields <- strsplit(lines[nzchar(lines)], "[[:space:]]+")
if (length(fields) < 2L) stop("Expected a locus header and individual genotype rows.")
loci <- fields[[1L]]
if (anyDuplicated(loci) || any(lengths(fields[-1L]) != 3L + 2L * length(loci))) {
  stop("Expected unique locus names and three metadata columns plus two alleles per locus.")
}

rows <- do.call(rbind, fields[-1L])
sample_id <- rows[, 1L]
if (anyDuplicated(sample_id) || any(!grepl("^.+_[0-9]+$", sample_id))) {
  stop("Expected unique sample IDs ending in an underscore and an individual number.")
}
# Numeric STRUCTURE codes are reused across species. Group by the sample ID prefix.
population <- sub("_[0-9]+$", "", sample_id)
exclude <- c("EX_01", "EX_02", "EX_03", "AR_04", "AR_05", "AR_06", "TR_01", "TR_02")
keep_mo <- c("MO_06", "MO_10", "MO_11")
keep <- !population %in% exclude & (!startsWith(population, "MO_") | population %in% keep_mo)
rows <- rows[keep, , drop = FALSE]
population <- population[keep]

population_ids <- sort(unique(population))
if (length(population_ids) < 2L) stop("Expected at least two populations.")

allele_fields <- rows[, -(1:3), drop = FALSE]
if (any(!grepl("^(-9|[0-9]+)$", allele_fields))) {
  stop("Expected integer allele sizes and -9 for missing alleles.")
}
alleles <- matrix(as.integer(allele_fields), nrow = nrow(rows))
if (anyNA(alleles) || any(alleles == 0L)) stop("Allele sizes must be positive integers or -9.")

shared_panel <- c("pf008", "pf026", "pf033", "pf037", "pf079", "pf082", "pf088", "pf122")
panel <- if (all_18) c(shared_panel, "pg002", "pg004", "pg012", "pg013", "pg023",
                        "pg024", "pg029", "pg030", "pg033", "pg039") else shared_panel
if (!all(panel %in% loci)) stop("The input is missing loci from the selected panel.")
# Nei et al. (1983): one minus the mean allele-frequency overlap across loci.
# Taking square roots of frequencies makes each overlap a dot product.
# With no shared alleles the overlap is zero and D_A is 1. Nei's standard
# genetic distance uses a logarithm and can be infinite in that situation.
locus_overlap <- lapply(match(panel, loci), function(locus) {
  genotype <- alleles[, c(2L * locus - 1L, 2L * locus), drop = FALSE]
  complete <- rowSums(genotype == -9L) == 0L
  counts <- table(
    factor(rep(population[complete], times = 2L), levels = population_ids),
    as.vector(genotype[complete, , drop = FALSE])
  )
  totals <- rowSums(counts)
  if (!all_18 && any(totals == 0L)) {
    stop("No complete genotype at ", loci[locus], " for ",
         paste(population_ids[totals == 0L], collapse = ", "), ".")
  }
  tcrossprod(sqrt(counts / totals))
})
locus_available <- lapply(locus_overlap, is.finite)
# Missing population-locus combinations contribute to neither the sum nor the divisor.
locus_overlap <- lapply(locus_overlap, function(overlap) {
  overlap[!is.finite(overlap)] <- 0
  overlap
})
count_loci <- function(locus_indices) Reduce(`+`, locus_available[locus_indices])
da_distance <- function(locus_indices) {
  counts <- count_loci(locus_indices)
  if (any(counts == 0L)) stop("At least one population pair has no usable loci.")
  distance <- 1 - Reduce(`+`, locus_overlap[locus_indices]) / counts
  distance <- pmax(distance, 0)
  diag(distance) <- 0
  distance
}
locus_indices <- seq_along(panel)
distance <- da_distance(locus_indices)

dir.create(dirname(output_prefix), recursive = TRUE, showWarnings = FALSE)
write_matrix <- function(x, suffix) {
  path <- paste0(output_prefix, suffix, ".csv")
  write.csv(data.frame(population = rownames(x), x, check.names = FALSE),
            path, row.names = FALSE)
  message("Wrote ", path)
}
write_matrix(distance, "_distance")
if (all_18) write_matrix(count_loci(locus_indices), "_loci_used")
message(sprintf("Processed %d individuals from %d populations across %d loci.",
                nrow(rows), length(population_ids), length(panel)))

outgroup <- "TX_01"
if (!outgroup %in% population_ids) stop("Expected TX_01 in the filtered data.")
tree_prefix <- paste0(output_prefix, "_NJ_TX_01")
rooted_nj <- function(distance) {
  ladderize(root(nj(as.dist(distance)), outgroup = outgroup, resolve.root = TRUE))
}
tree <- rooted_nj(distance)
message(sum(tree$edge.length < 0), " negative NJ branch lengths.")

# Use population IDs for rooting and bootstrap matching, then label tree outputs.
label_tree <- function(tree) {
  tips <- tree$tip.label
  tips <- sub("^AR_([0-9]+)$", "P. ouachitensis AR_\\1", tips)
  tips <- sub("^MO_([0-9]+)$", "P. filiformis MO_\\1", tips)
  tips[tips == outgroup] <- "P. gracilis TX_01"
  tree$tip.label <- tips
  tree
}
display_tree <- label_tree(tree)
write.tree(display_tree, file = paste0(tree_prefix, ".nwk"))

png(paste0(tree_prefix, ".png"), width = 6, height = 8, units = "in", res = 300)
par(mar = c(0.5, 1, 0.5, 0.5))
plot_labeled_tree(display_tree)
add.scale.bar()
invisible(dev.off())

# Resample whole loci with replacement, keeping the allele frequencies fixed
# within each locus. Recalculate distances and rebuild the rooted NJ tree each
# time. Support is the percentage of replicates that recovered a reference clade.
set.seed(20261130L)
replicates <- 1000L
# boot.phylo expects taxa in rows. Each column encodes one whole locus.
locus_data <- matrix(rep(locus_indices, each = Ntip(tree)), nrow = Ntip(tree),
                     dimnames = list(tree$tip.label, panel))
support_count <- boot.phylo(
  tree, locus_data,
  function(sampled_loci) {
    indices <- sampled_loci[1L, ]
    # Redraw if any population pair lacks a scored locus in the resample.
    while (all_18 && any(count_loci(indices) == 0L)) {
      indices <- sample(locus_indices, replace = TRUE)
    }
    rooted_nj(da_distance(indices))
  },
  B = replicates, quiet = TRUE, rooted = TRUE, jumble = FALSE
)
support_pct <- 100 * support_count / replicates
internal_nodes <- Ntip(tree) + seq_len(tree$Nnode)
# The root and the split imposed by TX_01 have no informative support values.
root_node <- setdiff(tree$edge[, 1L], tree$edge[, 2L])
root_children <- tree$edge[tree$edge[, 1L] == root_node, 2L]
informative <- !internal_nodes %in% c(root_node, root_children)
bootstrap_tree <- display_tree
bootstrap_tree$node.label <- ifelse(informative, as.character(support_pct), "")
bootstrap_prefix <- paste0(tree_prefix, "_bootstrap")
write.tree(bootstrap_tree, file = paste0(bootstrap_prefix, ".nwk"))
# Preserve the original tip labels and plotting order for the vector panel.
saveRDS(bootstrap_tree, file = paste0(bootstrap_prefix, ".rds"))

png(paste0(bootstrap_prefix, ".png"), width = 7, height = 8, units = "in", res = 900)
par(mar = c(0.5, 1, 0.5, 0.5))
plot_bootstrap_tree(bootstrap_tree)
invisible(dev.off())
message("Wrote bootstrap tree with ", replicates, " locus resamples.")



