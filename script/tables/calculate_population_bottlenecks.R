# From the project root: Rscript script/tables/calculate_population_bottlenecks.R
# IAM for heterozygosity excess and strict SMM for M-ratio deficiency.
set.seed(20261125)
depth <- 60000L
input <- "data/microsatellite/Physaria_globosa_and_Outgroup_structure_named.txt"
fields <- strsplit(trimws(readLines(input)), "[[:space:]]+")
loci <- fields[[1L]]
stopifnot(!anyDuplicated(loci), all(lengths(fields[-1L]) == 3L + 2L * length(loci)))
rows <- do.call(rbind, fields[-1L])
stopifnot(!anyDuplicated(rows[, 1L]))
population <- sub("_[0-9]+$", "", rows[, 1L])
populations <- read.csv("results/Physaria_globosa_population_diversity.csv")
stopifnot(!anyDuplicated(populations$Population),
          all(populations$n == as.integer(table(population)[populations$Population])))
motifs <- read.csv("data/tables/Table_2.csv", skip = 4L, check.names = FALSE)
repeat_size <- setNames(nchar(sub(" .*", "", motifs[["Repeat Motif"]])), motifs[["Locus name"]])

observed <- do.call(rbind, lapply(populations$Population, function(pop) {
  do.call(rbind, lapply(seq_along(loci), function(j) {
    pair <- matrix(as.integer(rows[population == pop, (2L + 2L*j):(3L + 2L*j)]), ncol = 2L)
    copies <- as.vector(pair[rowSums(pair == -9L) == 0L, , drop = FALSE])
    n <- length(copies)
    freq <- table(copies)
    k <- length(freq)
    unit <- unname(repeat_size[loci[j]])
    reason <- if (k < 2L) "fewer_than_two_alleles" else if (is.na(unit)) {
      "repeat_size_unavailable"
    } else if (length(unique(copies %% unit)) != 1L) "off_repeat_grid" else "eligible"
    data.frame(Population = pop, Locus = loci[j], Gene_copies = n, Alleles = k,
      Repeat_bp = unit, M_status = reason,
      H = if (n > 1L) n / (n - 1) * (1 - sum((freq/n)^2)) else NA_real_,
      M = if (reason == "eligible") k / (diff(range(copies))/unit + 1) else NA_real_)
  }))
}))

# Simulate the ranked genealogy forward. At each split both children inherit
# the parent's state. Each waiting interval has the Kingman rate choose(k, 2).
# Branch mutation rate is theta/2 in coalescent units. Independent Poisson
# counts of upward and downward steps give the exact SMM displacement.
simulate <- function(n, replicates) {
  theta <- exp(runif(replicates, log(0.01), log(100)))
  states <- matrix(0L, nrow = replicates, ncol = n)
  indices <- seq_len(replicates)
  for (k in seq.int(2L, n)) {
    parent <- sample.int(k - 1L, replicates, replace = TRUE)
    states[, k] <- states[cbind(indices, parent)]
    rate <- theta * rexp(replicates, rate = choose(k, 2L)) / 4
    change <- rpois(replicates * k, rate) - rpois(replicates * k, rate)
    states[, seq_len(k)] <- states[, seq_len(k)] + matrix(change, nrow = replicates)
  }
  t(apply(states, 1L, function(x) {
    shifted <- x - min(x) + 1L
    counts <- tabulate(shifted)
    c(sum(counts > 0L), max(shifted))
  }))
}

observed$M_null_draws <- NA_integer_
observed$M_eq <- observed$M_sd <- NA_real_
eligible <- which(observed$M_status == "eligible")
for (n in sort(unique(observed$Gene_copies[eligible]))) {
  draws <- simulate(n, depth)
  rows_n <- eligible[observed$Gene_copies[eligible] == n]
  for (k in unique(observed$Alleles[rows_n])) {
    i <- rows_n[observed$Alleles[rows_n] == k]
    conditional <- k / draws[draws[, 1L] == k, 2L]
    observed$M_null_draws[i] <- length(conditional)
    if (length(conditional) < 200L) {
      observed$M_status[i] <- "insufficient_null_draws"
      next
    }


    observed$M_eq[i] <- mean(conditional)
    observed$M_sd[i] <- sd(conditional)
  }
}

# Exact conditional IAM moments under the Ewens sampling formula. Given
# n and k, the theta term cancels. A uniform permutation conditioned on
# k cycles therefore gives the same allele count distribution.
# Recursively add one observation as either a singleton (one choice) or
# insert it into an existing cycle (n-1 choices). Track the first two
# moments of S = sum of squared allele counts and E[sum of cubed counts].
iam_moments <- function(n_max) {
  mass <- first <- second <- cubes <- matrix(0, n_max + 1L, n_max + 1L)
  mass[1L, 1L] <- 1
  for (n in seq_len(n_max)) {
    for (k in seq_len(n)) {
      new <- mass[n, k] / n
      insert <- (n - 1) * mass[n, k + 1L] / n
      total <- new + insert
      if (total == 0) next
      mass[n + 1L, k + 1L] <- total
      a <- first[n, k]
      b <- second[n, k]
      c3 <- cubes[n, k]
      numerator <- c(new * (a + 1), new * (b + 2*a + 1), new * (c3 + 1))
      if (insert > 0) {
        a <- first[n, k + 1L]
        b <- second[n, k + 1L]
        c3 <- cubes[n, k + 1L]
        previous <- n - 1
        # Insertion chooses a cycle of size x with probability x/(n-1).
        numerator <- numerator + insert * c(
          a + 2*a/previous + 1,
          b + 4*b/previous + 2*a + 4*c3/previous + 4*a/previous + 1,
          c3 + 3*c3/previous + 3*a/previous + 1)
      }
      first[n + 1L, k + 1L] <- numerator[1L]/total
      second[n + 1L, k + 1L] <- numerator[2L]/total
      cubes[n + 1L, k + 1L] <- numerator[3L]/total
    }
  }
  list(first = first, variance = pmax(second - first^2, 0))
}

iam <- iam_moments(max(observed$Gene_copies))
# At n=4, k=2, the partitions (3,1) and (2,2) have weights 8 and 3.
stopifnot(abs(iam$first[5, 3] - 104/11) < 1e-12,
          abs(iam$variance[5, 3] - 96/121) < 1e-12)
observed$H_status <- ifelse(observed$Alleles < 2L, "fewer_than_two_alleles", "eligible")
observed$H_eq <- observed$H_sd <- NA_real_
eligible_h <- which(observed$H_status == "eligible")
n <- observed$Gene_copies[eligible_h]
k <- observed$Alleles[eligible_h]
where <- cbind(n + 1L, k + 1L)
observed$H_eq[eligible_h] <- n/(n - 1) * (1 - iam$first[where]/n^2)
observed$H_sd[eligible_h] <- sqrt(iam$variance[where])/(n*(n - 1))
observed$H_sd[eligible_h[n == k]] <- 0
observed$H_status[eligible_h[observed$H_sd[eligible_h] == 0]] <- "zero_null_variance"
# Exact one-sided sign permutations of the Wilcoxon ranks, including ties.
signed_rank_p <- function(delta) {
  delta <- delta[delta != 0]
  if (!length(delta)) return(1)
  ranks <- 2L * rank(abs(delta))
  distribution <- 1
  for (r in ranks) distribution <- (c(distribution, rep(0, r)) +
    c(rep(0, r), distribution)) / 2
  sum(distribution[seq.int(1 + sum(ranks[delta > 0]), length(distribution))])
}

test_statistic <- function(delta, sigma) {
  valid <- is.finite(delta) & is.finite(sigma) & sigma > 0
  n <- sum(valid)
  if (n < 5L) return(c(Loci = n, Z = NA, Z_p = NA, Wilcoxon_p = NA))
  d <- delta[valid]
  z <- sum(d / sigma[valid]) / sqrt(n)
  c(Loci = n, Z = z, Z_p = pnorm(z, lower.tail = FALSE), Wilcoxon_p = signed_rank_p(d))
}

results <- do.call(rbind, lapply(populations$Population, function(pop) {
  x <- observed[observed$Population == pop, ]
  h <- test_statistic(x$H - x$H_eq, x$H_sd)
  m <- test_statistic(x$M_eq - x$M, x$M_sd)
  p <- c(h[c("Z_p", "Wilcoxon_p")], m[c("Z_p", "Wilcoxon_p")])
  significant <- if (anyNA(p)) NA_integer_ else sum(p < 0.01)
  data.frame(Population = pop, H_loci = h[1L], H_Z = h[2L], H_Z_p = p[1L],
    H_Wilcoxon_p = p[2L], M_loci = m[1L], M_deficiency_Z = m[2L], M_Z_p = p[3L],
    M_Wilcoxon_p = p[4L], Significant_tests = significant,
    Bottleneck_3_of_4 = significant >= 3L, row.names = NULL)
}))
stopifnot(nrow(results) == nrow(populations), all(results$H_loci <= length(loci)),
          signed_rank_p(1:5) == 1/32, signed_rank_p(-(1:5)) == 1)
write.csv(results, "results/Physaria_population_bottlenecks_R.csv", row.names = FALSE, na = "")
write.csv(observed, "results/Physaria_population_bottlenecks_R_loci.csv", row.names = FALSE, na = "")
print(results, row.names = FALSE)


# Display rounded values in HTML. The CSV retains full precision.
format_cell <- function(x) {
  if (is.na(x)) return("&mdash;")
  if (is.logical(x)) return(if (x) "Yes" else "No")
  if (is.numeric(x)) return(format(x, digits = 4, trim = TRUE))
  x
}
header <- c("Population", "Loci", "Z", "Z p", "Wilcoxon p",
  "Loci", "Z", "Z p", "Wilcoxon p", "Tests with p &lt; 0.01", "Meets criterion")
cells <- function(values, tag) paste0("<", tag, ">", values, "</", tag, ">", collapse = "")
table_rows <- vapply(seq_len(nrow(results)), function(i) {
  x <- results[i, ]
  style <- if (isTRUE(x$Bottleneck_3_of_4)) ' class="meets"' else ""
  values <- vapply(x, format_cell, character(1))
  p_columns <- c(4L, 5L, 8L, 9L)
  marked <- p_columns[which(unlist(x[p_columns]) < 0.01)]
  td <- rep("<td>", length(values))
  td[marked] <- '<td class="significant">'
  paste0("<tr", style, ">", paste0(td, values, "</td>", collapse = ""), "</tr>")
}, character(1))
html <- c("<!doctype html>",
  '<html lang="en"><head><meta charset="UTF-8"><title>Physaria population bottleneck tests</title>',
  "<style>body{font:15px/1.5 system-ui,sans-serif;margin:2rem;color:#20252a}table{border-collapse:collapse;font-variant-numeric:tabular-nums}th,td{padding:.4rem .65rem;border-bottom:1px solid #d7dde2;text-align:right;white-space:nowrap}th{background:#edf1f4}th:first-child,td:first-child{text-align:left}tr.meets{background:#e5f2e9}td.significant{color:#a40000;font-weight:700}section{max-width:90ch}li{margin:.45rem 0}.table-wrap{overflow-x:auto}</style></head><body>",
  "<h1>Physaria population bottleneck tests</h1>",
  '<div class="table-wrap"><table><thead><tr><th></th><th colspan="4" scope="colgroup">Heterozygosity excess (IAM)</th><th colspan="4" scope="colgroup">M-ratio deficiency (SMM)</th><th colspan="2" scope="colgroup">Classification</th></tr>',
  paste0("<tr>", cells(header, "th"), "</tr></thead><tbody>"),
  table_rows, "</tbody></table></div>",
  '<section aria-label="Table footnotes"><h2>Table footnotes</h2><ol>',
  "<li>The 24 populations are those in the population diversity table. Alleles came from the combined STRUCTURE file. At each locus, only complete diploid genotypes were used. The symbol <em>n</em> denotes scored gene copies and <em>k</em> denotes distinct observed alleles.</li>",
  "<li><strong>Heterozygosity excess (IAM).</strong> Observed gene diversity was calculated as <em>n</em>/(<em>n</em>&minus;1) times one minus the sum of squared allele frequencies. Excess is observed diversity minus its equilibrium mean. The exact infinite-alleles equilibrium mean and variance were calculated from the Ewens sampling distribution conditional on <em>n</em> and <em>k</em>. Repeat lengths and allele-size spacing were unnecessary. Monomorphic loci and loci with zero conditional variance were excluded.</li>",
  "<li><strong>M-ratio deficiency (SMM).</strong> The observed M-ratio is <em>k</em> divided by one plus the allele-size span in repeat units. Deficiency is the equilibrium mean minus the observed M-ratio. The null used 60,000 coalescent draws per sample size under a strict stepwise model with equally likely gains and losses of one repeat. The simulation drew &theta; from a log-uniform distribution between 0.01 and 100, used seed 20261125, and retained draws matching <em>k</em>. Each locus required at least 200 matching draws, nonzero null variance, a documented repeat size from Table 2, and polymorphic allele sizes on that repeat grid.</li>",
  "<li><strong>Tests.</strong> Positive differences point in the bottleneck direction. The Z-test sums locus differences standardized by their equilibrium standard deviations and divides by the square root of the locus count. The Wilcoxon test uses a one-sided signed-rank permutation of the unstandardized differences, with zero differences omitted from its ranks. Each metric requires at least five eligible loci. The loci columns show the number eligible for that metric.</li>",
  "<li><strong>Classification.</strong> A population meets the criterion when at least three of the four one-sided, unadjusted p-values are strictly below 0.01. Classification requires all four p-values. The tests share genotype data, so the three-of-four criterion is a decision rule. Red p-values are significant at the 0.01 threshold. Displayed p-values are rounded. Classification uses full precision.</li>",
  "</ol></section></body></html>")
html_path <- "results/Physaria_population_bottlenecks_R.html"
writeLines(html, html_path, useBytes = TRUE)
stopifnot(identical(readLines(html_path), html))

