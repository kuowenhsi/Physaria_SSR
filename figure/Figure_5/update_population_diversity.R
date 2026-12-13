# Run from the project root: Rscript figure/Figure_5/update_population_diversity.R
folder <- "data/microsatellite"
bottleneck_dir <- file.path(folder, "inest_by_population")
result <- "results/Physaria_globosa_population_diversity"
read_panel <- function(file) {
  fields <- strsplit(trimws(readLines(file.path(folder, file))), "[[:space:]]+")
  markers <- fields[[1]]
  stopifnot(length(markers) == 18L, !anyDuplicated(markers),
            all(lengths(fields[-1]) == 3L + 2L * length(markers)))
  rows <- do.call(rbind, fields[-1])
  stopifnot(!anyDuplicated(rows[, 1]))
  population <- sub("_[0-9]+$", "", rows[, 1])
  list(markers = markers, rows = rows[population != "EX_01", , drop = FALSE])
}

diversity <- function(panel, depth) {
  markers <- panel$markers
  rows <- panel$rows
  pop <- sub("_[0-9]+$", "", rows[, 1])
  groups <- split(seq_along(pop), pop)
  alleles <- rows[, -(1:3), drop = FALSE]
  complete <- lapply(seq_along(markers), function(j) {
    pair <- alleles[, 2*j + c(-1, 0), drop = FALSE]
    lapply(groups, function(i) {
      x <- pair[i, , drop = FALSE]
      x[rowSums(x == "-9") == 0, , drop = FALSE]
    })
  })
  rows_out <- lapply(names(groups), function(population) {
    scores <- vapply(complete, function(locus) {
      pair <- locus[[population]]
      counts <- table(pair)
      n <- nrow(pair)
      ho <- mean(pair[, 1] != pair[, 2])
      he <- n / (n - 1) * (1 - sum((counts / (2*n))^2) - ho / (2*n))
      private <- sum(!names(counts) %in% unlist(locus[names(locus) != population]))
      ar <- if (2*n >= depth) sum(-expm1(lchoose(2*n - counts, depth) - lchoose(2*n, depth))) else NA_real_
      c(A = if (n > 0) length(counts) else NA_real_, HO = ho, HE = he, AP = private, AR = ar)
    }, numeric(5))
    i <- groups[[population]]
    missing <- sum(alleles[i, , drop = FALSE] == "-9")
    total <- length(i) * ncol(alleles)
    data.frame(Population = population, n = length(i), Missing_allele_entries = missing,
               Allele_entries = total, Missing_pct = 100 * missing / total,
               A = mean(scores["A", ], na.rm = TRUE), HO = mean(scores["HO", ], na.rm = TRUE),
               HE = mean(scores["HE", ], na.rm = TRUE),
               FIS_GIS_Nei = 1 - mean(scores["HO", !is.na(scores["HE", ])]) / mean(scores["HE", ], na.rm = TRUE),
               AP_all = sum(scores["AP", ]),
               AR_all = mean(scores["AR", ], na.rm = TRUE))
  })
  do.call(rbind, rows_out)
}

all_panel <- read_panel("Physaria_spp_with_all_18_markers_named.txt")
globosa_panel <- read_panel("Physaria_globosa_with_all_18_markers_named.txt")
idx <- match(globosa_panel$rows[, 1], all_panel$rows[, 1])
stopifnot(identical(all_panel$markers, globosa_panel$markers), !anyNA(idx),
          all(all_panel$rows[idx, -(2:3)] == globosa_panel$rows[, -(2:3)]))
summary <- diversity(all_panel, depth = 8L)
globosa <- diversity(globosa_panel, depth = 14L)
idx <- match(summary$Population, globosa$Population)
outgroups <- summary$Population[is.na(idx)]
summary$AP_globosa <- globosa$AP_all[idx]
summary$AR_globosa <- globosa$AR_all[idx]
summary <- summary[order(is.na(idx), summary$Population), ]
summary <- summary[, c("Population", "n", "Missing_allele_entries", "Allele_entries",
                       "Missing_pct", "A", "HO", "HE", "FIS_GIS_Nei",
                       "AP_globosa", "AP_all", "AR_all", "AR_globosa")]

traces <- list.files(bottleneck_dir, "_nfb[.]hyp$", full.names = TRUE)
posterior <- function(pop) {
  path <- traces[startsWith(basename(traces), paste0(pop, "_INEST_"))]
  if (!length(path)) return(c(q_null = NA_real_, b_dropout = NA_real_, F_IS_prime = NA_real_))
  stopifnot(length(path) == 1L)
  draws <- function(ext) {
    x <- read.delim(sub("hyp$", ext, path), check.names = FALSE)
    stopifnot(max(x[[1]]) == 5000000L)
    x[x[[1]] > 500000L, -1L, drop = FALSE]
  }
  p <- draws("pjk")
  c(q_null = mean(as.matrix(p[, grepl(",0]$", names(p)), drop = FALSE])),
    b_dropout = mean(as.matrix(draws("bj"))), F_IS_prime = mean(draws("hyp")$MeanF))
}
summary <- cbind(summary, t(vapply(summary$Population, posterior, numeric(3))))

tests <- read.csv("results/bottleneck_smm_all_1M/tests.csv")
stopifnot(!anyDuplicated(tests[c("population", "test")]),
          all(tests$population %in% summary$Population), all(tests$accepted == 1e6))
for (test in c("He", "MR")) {
  selected <- tests[tests$test == test, ]
  prefix <- if (test == "He") "He_excess" else "M_deficit"
  idx <- match(summary$Population, selected$population)
  summary[[paste0(prefix, "_Sr")]] <- selected$Sr[idx]
  summary[[paste0(prefix, "_p_exact")]] <- selected$rank_exact_p[idx]
}
rownames(summary) <- NULL

columns <- names(summary)
richness_labels <- c(AR_all = "AR_all (8 copies)", AR_globosa = "AR_globosa (14 copies)")
headers <- columns
headers[match(names(richness_labels), columns)] <- richness_labels
diversity_labels <- c(
HO = "H<sub>O</sub>",
  HE = "H<sub>E</sub>",
  FIS_GIS_Nei = "F<sub>IS</sub> (Nei)",
  AP_all = "A<sub>P, all</sub>",
  AR_all = "A<sub>R, all</sub> (8 copies)",
  AP_globosa = "A<sub>P, globosa</sub>",
  AR_globosa = "A<sub>R, globosa</sub> (14 copies)"
)
headers[match(names(diversity_labels), columns)] <- diversity_labels
headers[match(c("q_null", "b_dropout", "F_IS_prime", "He_excess_Sr",
                "He_excess_p_exact", "M_deficit_Sr", "M_deficit_p_exact"), columns)] <-
  c("<i>q</i><sub>null</sub>", "<i>b</i>", "<i>F</i><sub>IS</sub>&prime;",
    "Heterozygosity excess <i>S</i><sub>r</sub>", "Heterozygosity excess <i>p</i>",
    "M-ratio deficiency <i>S</i><sub>r</sub>", "M-ratio deficiency <i>p</i>")
notes <- c(
  Population = "Population code obtained by removing the final numeric suffix from each individual ID.",
  n = "Number of sampled individuals in the population, including individuals with missing genotypes.",
  Missing_allele_entries = "Number of allele copies coded as missing (&minus;9), counted separately at each locus.",
  Allele_entries = "Total possible allele entries across the 18 loci (individuals &times; 18 loci &times; 2 copies).",
  Missing_pct = "Percentage of possible allele entries coded as missing (100 &times; Missing_allele_entries / Allele_entries).",
  A = "Mean number of distinct alleles per locus, giving equal weight to each locus with at least one complete diploid genotype.",
  HO = "Observed heterozygosity. At each scored locus, the fraction of individuals with two different alleles is calculated, then averaged across loci.",
  HE = "Expected heterozygosity estimated from allele frequencies with Nei&rsquo;s finite-sample correction, averaged across loci with at least two complete genotypes.",
  FIS_GIS_Nei = "Within-population inbreeding coefficient, <i>F</i><sub>IS</sub> = 1 &minus; H&#772;<sub>O</sub> / H&#772;<sub>E</sub>, where H&#772;<sub>O</sub> and H&#772;<sub>E</sub> are the mean observed and Nei-corrected expected heterozygosities across the same eligible loci.",
  AP_globosa = "Total number of locus-specific alleles observed only in this population among the 16 <i>P. globosa</i> populations. Applies only to <i>P. globosa</i>.",
  AP_all = "Total number of locus-specific alleles observed only in this population among all 23 populations, including outgroups.",
  AR_all = "Expected number of distinct alleles in 8 copies sampled without replacement, averaged over loci with at least 8 scored copies in the population.",
  AR_globosa = "Expected number of distinct alleles in 14 copies sampled without replacement, averaged over loci with at least 14 scored copies in the population. Applies only to <i>P. globosa</i>.",
  q_null = "INEst posterior mean null-allele frequency, averaged over fitted loci and retained draws.",
  b_dropout = "INEst posterior mean probability of genotyping failure, averaged over fitted loci and retained draws.",
  F_IS_prime = "INEst posterior mean of the population&rsquo;s mean individual inbreeding coefficient under the full model, which accounts for null alleles and genotyping failure.",
  He_excess_Sr = "Sum of signed ranks of locus differences in gene diversity (observed minus the simulated equilibrium mean). Positive values indicate a tendency toward excess.",
  He_excess_p_exact = "Exact p-value from a one-sided Wilcoxon signed-rank test for higher heterozygosity than expected at equilibrium.",
  M_deficit_Sr = "Sum of signed ranks of locus differences in M-ratio (observed minus the simulated equilibrium mean). Negative values indicate a tendency toward deficiency.",
  M_deficit_p_exact = "Exact p-value from a one-sided Wilcoxon signed-rank test for a lower M-ratio than expected at equilibrium."
)
stopifnot(identical(names(notes), columns))
note_ids <- paste0("note-", columns)
linked_headers <- sprintf('%s<sup><a href="#%s" aria-label="Footnote %d">%d</a></sup>',
                          headers, note_ids, seq_along(columns), seq_along(columns))
footnotes <- c("<h2>Column footnotes</h2><ol>",
               sprintf('<li id="%s"><strong>%s.</strong> %s</li>', note_ids, headers, notes),
               "</ol>")
p_cutoff <- 0.1
format_cell <- function(value, column) {
  if (is.na(value)) return("&mdash;")
  if (grepl("_p_exact$", column)) {
    label <- sprintf("%.4f", value)
    if (value < p_cutoff) label <- paste0('<span class="significant-p">', label, "</span>")
    return(label)
  }
  if (is.numeric(value)) return(format(signif(value, 4), trim = TRUE, scientific = FALSE))
  value
}
body <- vapply(seq_len(nrow(summary)), function(i) {
  cells <- vapply(columns, function(column) format_cell(summary[[column]][i], column), "")
  p <- unlist(summary[i, c("He_excess_p_exact", "M_deficit_p_exact")])
  row_tag <- if (!anyNA(p) && all(p < p_cutoff)) '<tr class="both-low">' else "<tr>"
  paste0(row_tag, "<td>", paste(cells, collapse = "</td><td>"), "</td></tr>")
}, "")
methods <- c(
  "<h2>Methods and reproducibility</h2>",
  "<p><strong>Genotypes and missing data.</strong> Use the one-row-per-individual files <code>data/microsatellite/Physaria_globosa_with_all_18_markers_named.txt</code> (18 loci) and <code>data/microsatellite/Physaria_spp_with_all_18_markers_named.txt</code> (18 loci, including the globosa individuals). The population ID is the individual ID with its final underscore and numeric suffix removed. EX_01 is excluded from both reference panels. The outgroup comparison uses AR_01, AR_02, AR_03, MO_06, MO_10, MO_11, and TX_01. <i>n</i> counts individuals. Allele entries are 2 &times; loci &times; individuals. Count each entry coded &minus;9 as missing and divide by total entries, multiplying by 100 for Missing_pct. For diversity statistics, omit an individual at a locus if either allele copy is missing.</p>",
  "<p><strong>Diversity and within-population inbreeding.</strong> At each locus, let <i>m</i> be the number of complete diploid genotypes and <i>p</i><sub>i</sub> the frequency of allele <i>i</i> among their 2<i>m</i> gene copies. A is the unweighted mean of the observed allele counts across loci with at least one complete genotype. Locus H<sub>O</sub> is the fraction of complete genotypes that are heterozygous. Locus H<sub>E</sub> uses the Nei correction <i>m</i>/(<i>m</i>&minus;1) &times; [1 &minus; &sum;<i>p</i><sub>i</sub><sup>2</sup> &minus; H<sub>O</sub>/(2<i>m</i>)]. HO and HE are unweighted means over loci with at least one and at least two complete genotypes, respectively. FIS_GIS_Nei is 1 &minus; mean H<sub>O</sub>/mean H<sub>E</sub> across loci with at least two complete genotypes. AP_globosa uses all 18 microsatellite markers in the <i>P. globosa</i> panel. It sums locus-specific alleles present in the focal population and absent from all other populations in the 16-population <i>P. globosa</i> panel. AP_globosa is missing for outgroups.</p>",
  "<p><strong>Allelic richness.</strong> For each population, rarefy complete diploid genotypes without replacement to <i>d</i> = 8 allele copies for A<sub>R, all</sub> or 14 for A<sub>R, globosa</sub>. Average equally across loci with at least <i>d</i> scored copies. With <i>C</i> scored copies and <i>c</i><sub>i</sub> copies of allele <i>i</i>, expected richness at a locus is the sum over alleles of [1 &minus; choose(<i>C</i>&minus;<i>c</i><sub>i</sub>, <i>d</i>)/choose(<i>C</i>, <i>d</i>)]. A<sub>P, all</sub> counts alleles observed only in the focal population across the full 18-locus panel. Missing genotypes limit detection of alleles in other populations.</p>",
  "<p><strong>Bayesian INEst estimates.</strong> Use the saved INEst 2.3 population-specific full individual inbreeding model (<code>nfb</code>) traces under <code>data/microsatellite/inest_by_population</code>. The chains reached 5,000,000 iterations. Discard the first 500,000 iterations as burn-in. Summarize only saved draws with iteration &gt; 500,000. Average null allele frequencies <code>p[j,0]</code> from <code>.pjk</code> and genotyping failure probabilities <code>b[j]</code> from <code>.bj</code> over the loci present in their respective traces and over retained draws. These give <i>q</i><sub>null</sub> and <i>b</i>, respectively. <i>F</i><sub>IS</sub>&prime; is the retained mean of <code>MeanF</code> from <code>.hyp</code>, the mean of the fitted population distribution of individual inbreeding coefficients.</p>",
  "<p><strong>Bottleneck tests.</strong> Population results come from <code>results/bottleneck_smm_all_1M/tests.csv</code>. The stepwise mutation model used 1,000,000 accepted simulations per informative locus. The table reports the signed-rank statistic (Sr) and exact one-sided p-value (rank_exact_p), including equality in the upper tail for heterozygosity excess and lower tail for M-ratio deficiency. Missing tests and INEst fits are shown as dashes.</p>",
  "<p><strong>Recreate the table.</strong> From the project root, run <code>Rscript figure/Figure_5/update_population_diversity.R</code>. The script reads the genotype files, saved INEst traces, and bottleneck test results and writes this HTML and the companion CSV. A dash in HTML or blank in CSV indicates a missing estimate.</p>"
)
# Rebuild the Table 3 panel layout from the same unrounded rows used for the table.
library(ggplot2)
plot_data <- summary
area <- sub("_.*", "", plot_data$Population)
species_by_area <- c(AR = "P. ouachitensis", MO = "P. filiformis", TX = "P. gracilis")
plot_data$species <- ifelse(plot_data$Population %in% outgroups, species_by_area[area], "P. globosa")
plot_data$area <- area
# Compare population-level richness at the common rarefaction depth (8 copies).
# Welch tests allow unequal variances; populations are the replicate units.
richness_species <- c("P. globosa", "P. filiformis", "P. ouachitensis")
richness_values <- setNames(lapply(richness_species, function(sp) {
  x <- plot_data$AR_all[plot_data$species == sp]
  x[is.finite(x)]
}), richness_species)
stopifnot(all(lengths(richness_values) >= 2L))
richness_tests <- do.call(rbind, lapply(richness_species[-1], function(sp) {
  x <- richness_values[["P. globosa"]]
  y <- richness_values[[sp]]
  test <- t.test(x, y, alternative = "two.sided", var.equal = FALSE, conf.level = 0.95)
  data.frame(comparison = paste("P. globosa vs", sp),
             n_globosa = length(x), n_outgroup = length(y),
             mean_globosa = mean(x), mean_outgroup = mean(y),
             mean_difference = mean(x) - mean(y),
             t = unname(test$statistic), df = unname(test$parameter),
             p = test$p.value, CI95_lower = test$conf.int[1], CI95_upper = test$conf.int[2])
}))
richness_tests$p_Holm <- p.adjust(richness_tests$p, method = "holm")
write.csv(richness_tests, paste0(result, "_AR_all_t_tests.csv"), row.names = FALSE)
richness_descriptions <- vapply(richness_species, function(sp) {
  x <- richness_values[[sp]]
  sprintf("<i>%s</i> (n = %d, mean = %.2f, range = %.2f&ndash;%.2f)",
          sp, length(x), mean(x), min(x), max(x))
}, "")
richness_test_rows <- vapply(seq_len(nrow(richness_tests)), function(i) {
  z <- richness_tests[i, ]
  sprintf(paste0("<tr><td><i>%s</i></td><td>%.3f</td><td>%.3f</td>",
                 "<td>%.4g</td><td>%.4g</td><td>%.3f</td><td>[%.3f, %.3f]</td></tr>"),
          z$comparison, z$t, z$df, z$p, z$p_Holm,
          z$mean_difference, z$CI95_lower, z$CI95_upper)
}, "")
richness_result <- c(
  "<h2>Allelic richness comparisons among species</h2>",
  paste0("<p>Population A<sub>R, all</sub> rarefied to 8 allele copies: ",
         paste(richness_descriptions, collapse = "; "), ".</p>"),
  paste0("<p>Two-sided Welch two-sample t tests compare <i>P. globosa</i> with each outgroup, ",
         "using unrounded population means as independent replicates and allowing unequal variances. ",
         "Holm-adjusted p-values account for these two comparisons. Differences are <i>P. globosa</i> minus the outgroup; ",
         "95% confidence intervals are individual, unadjusted intervals. ",
         "Inference assumes independent populations and approximately normal sampling distributions of the means; ",
         "each outgroup has only three sampled populations.</p>"),
  "<div class='table-wrap'><table><thead><tr><th>Comparison</th><th>t</th><th>df</th><th>p (two-sided)</th><th>p (Holm)</th><th>Mean difference</th><th>95% CI</th></tr></thead><tbody>",
  richness_test_rows, "</tbody></table></div>",
  "<p>Full-precision test results are saved in <code>Physaria_globosa_population_diversity_AR_all_t_tests.csv</code>.</p>")
focal <- subset(plot_data, species == "P. globosa")
focal$highlight <- with(focal, !is.na(He_excess_p_exact) & !is.na(M_deficit_p_exact) &
                         He_excess_p_exact < p_cutoff & M_deficit_p_exact < p_cutoff)
species_colors <- c("P. globosa" = "#1f78b4", "P. ouachitensis" = "#e31a1c",
                    "P. filiformis" = "#33a02c", "P. gracilis" = "#ff7f00")
area_colors <- c(IN = "#1b9e77", KY = "#d95f02", TR = "#666666", TNE = "#7570b3", TNW = "#e7298a")
panel_theme <- theme_bw(base_size = 10) + theme(aspect.ratio = 1, panel.grid.minor = element_blank(),
                                                 legend.position = "none")
labels_for <- function(data) {
  ggrepel::geom_text_repel(data = data, aes(label = Population), seed = 42,
                           size = 2.7, max.overlaps = Inf, show.legend = FALSE)
}
all_points <- list(geom_point(size = 2.5), labels_for(subset(plot_data, Population %in% outgroups)),
                   scale_colour_manual(values = species_colors, name = NULL), panel_theme)
equality <- geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55")
het_axes <- labs(x = expression("Expected heterozygosity"~(H[E])),
                 y = expression("Observed heterozygosity"~(H[O])))
panel_a <- ggplot(plot_data, aes(AR_all, AP_all, colour = species)) + all_points +
  labs(x = expression("Allelic richness"~A["R, all"]~"(8 copies)"),
       y = expression("Private alleles"~(A["P, all"]))) +
  guides(colour = guide_legend(title = "Species", direction = "vertical", ncol = 1)) +
  theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98),
        legend.justification.inside = c(0, 1), legend.key.height = grid::unit(0.52, "cm"),
        legend.text = element_text(size = 8, face = "italic"))
panel_b <- ggplot(plot_data, aes(HE, HO, colour = species)) + equality + all_points + het_axes
panel_c <- ggplot(focal, aes(AR_globosa, AP_globosa, colour = area)) +
  geom_point(size = 2.5) + labels_for(focal) + scale_colour_manual(values = area_colors, name = NULL) +
  labs(x = expression("Allelic richness"~A["R, globosa"]~"(14 copies)"),
       y = expression("Private alleles"~(A["P, globosa"]))) + panel_theme
panel_d <- ggplot(focal, aes(HE, HO)) + equality +
  geom_point(aes(fill = F_IS_prime), shape = 21, size = 3) +
  ggrepel::geom_text_repel(aes(label = Population, colour = highlight, size = highlight,
                               fontface = ifelse(highlight, "bold", "plain")),
                           seed = 42, max.overlaps = Inf, show.legend = FALSE) +
  scale_colour_manual(values = c("FALSE" = "black", "TRUE" = "#95001c"), guide = "none") +
  scale_size_manual(values = c("FALSE" = 2.7, "TRUE" = 3.1), guide = "none") +
  scale_fill_gradient(low = "#fddbc7", high = "#b2182b",
                                                name = expression(F[IS]^minute)) +
  het_axes + panel_theme +
  guides(fill = guide_colourbar(direction = "vertical", display = "rectangles")) +
  theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98),
        legend.justification.inside = c(0, 1),
        legend.key.height = grid::unit(0.75, "cm"), legend.key.width = grid::unit(0.28, "cm"))
panels <- cowplot::plot_grid(panel_c, panel_d, panel_a, panel_b, labels = LETTERS[1:4],
                             ncol = 2, align = "hv", axis = "tblr")
panel_file <- file.path("figure", "Figure_5", "Figure_5_population_microsatellite_diversity.png")
ggsave(panel_file, panels, width = 8, height = 8, dpi = 900, bg = "white")
pdf_output <- paste0(tools::file_path_sans_ext(panel_file), ".pdf")
pdf_temp <- tempfile(fileext = ".pdf")
ggsave(pdf_temp, panels, device = grDevices::cairo_pdf, width = 8, height = 8,
       bg = "white")
if (!file.copy(pdf_temp, pdf_output, overwrite = TRUE)) {
  stop("Could not copy the rendered PDF to ", pdf_output)
}
unlink(pdf_temp)
panel_image <- base64enc::dataURI(file = panel_file, mime = "image/png")
four_panel_figure <- c(
  "<h2>Population diversity across all species and within <i>P. globosa</i></h2>",
  '<figure style="margin:0">',
  sprintf('<img src="%s" style="width:100%%;height:auto" alt="Four scatterplots comparing population allelic richness, private alleles and heterozygosity.">', panel_image),
  sprintf(paste0("<figcaption><strong>Figure 3. Population-level microsatellite diversity.</strong> ",
                 "Each point represents one population. <strong>(A)</strong> Private-allele count versus allelic richness within the %d <i>P. globosa</i> populations. ",
                 "Private alleles are defined within this species, richness is rarefied to 14 copies, and colours identify population groups by code prefix. ",
                 "<strong>(B)</strong> Observed versus expected heterozygosity within <i>P. globosa</i>. Point fill gives the Bayesian INEst ",
                 "inbreeding estimate (<i>F</i><sub>IS</sub>&prime;). Bold red labels identify populations with exact ",
                 "<i>p</i> &lt; 0.1 for both heterozygosity excess and M-ratio deficiency. ",
                 "<strong>(C)</strong> The vertical axis counts alleles found only in that population ",
                 "among the %d populations studied. The horizontal axis shows allelic richness: the average number of distinct alleles ",
                 "expected when 8 allele copies are sampled per locus. ",
                 "<strong>(D)</strong> Observed versus expected heterozygosity for the same populations. Colours in C and D identify species. ",
                 "Dashed lines in B and D mark equality between observed and expected heterozygosity.</figcaption></figure>"),
          nrow(focal), nrow(plot_data)))
names(summary)[match(names(richness_labels), names(summary))] <- richness_labels
write.csv(summary, paste0(result, ".csv"), row.names = FALSE, na = "")
fis <- globosa$FIS_GIS_Nei
fis <- fis[is.finite(fis)]
fis_test <- wilcox.test(fis, mu = 0, alternative = "greater", exact = TRUE)
fis_result <- sprintf("<p>Across %d <i>Physaria globosa</i> populations, %d had positive Nei <i>F</i><sub>IS</sub> estimates. An exact one-sided Wilcoxon signed-rank test against zero (alternative greater than zero) gave <i>W</i><sub>+</sub> = %g and <i>p</i> = %.3g.</p>",
                      length(fis), sum(fis > 0), unname(fis_test$statistic), fis_test$p.value)

source("script/tables/population_estimate_figure.R")
estimate_figure <- population_estimate_figure(plot_data, focal, fis_test)

sort_controls <- readLines("script/tables/population_table_sort.html", encoding = "UTF-8")

writeLines(c(
  '<!doctype html><html lang="en"><head><meta charset="UTF-8"><title>Physaria population diversity</title>',
  '<style>body{font:15px/1.5 system-ui,sans-serif;margin:2rem;color:#20252a}.table-wrap{overflow-x:auto}table{border-collapse:collapse;font-variant-numeric:tabular-nums}th,td{padding:.35rem .6rem;border-bottom:1px solid #d7dde2;text-align:right;white-space:nowrap}th{background:#edf1f4}th:first-child,td:first-child{text-align:left}section{max-width:92ch}.significant-p{color:#95001c;font-weight:700}.both-low td{background-color:#ffd6d6}</style></head><body>',
  '<h1>Physaria population diversity</h1>',
  '<p>Bottleneck columns report the one-sided Wilcoxon signed-rank statistic and exact p-value. Exact p-values below 0.1 appear in bold red. A red row indicates that both exact p-values are below 0.1.</p>',
  '<div class="table-wrap"><table><thead>',
  paste0("<tr><th scope='col'>", paste(linked_headers, collapse = "</th><th scope='col'>"), "</th></tr>"),
  "</thead><tbody>", body, "</tbody></table></div><section>", fis_result, richness_result, estimate_figure, footnotes, four_panel_figure, methods, "</section>", sort_controls, "</body></html>"
), paste0(result, ".html"))












