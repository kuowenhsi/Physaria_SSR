# Run from the project root with Rscript figure/Figure_4/native_ibd.R
library(ggplot2)
meta <- read.csv("data/tables/Table_1_Wen_label.csv", skip = 4)
meta <- subset(meta, Species.name == "P. globosa" &
                 !Population.code %in% c("TR_01", "TR_02", "EX_01"))
ids <- meta$Population.code
input <- "data/microsatellite/Physaria_spp_with_all_18_markers_named.txt"
loci <- scan(input, what = "", nlines = 1, quiet = TRUE)
raw <- read.table(input, skip = 1)
pop <- match(sub("_[0-9]+$", "", raw[[1]]), meta$STRUCTURE.population.ID)
g <- as.matrix(raw[!is.na(pop), -(1:3)])
pop <- pop[!is.na(pop)]
stopifnot(length(loci) == 18, ncol(g) == 2 * length(loci),
          all(tabulate(pop, length(ids)) > 0), !anyDuplicated(raw[[1]]),
          !anyNA(meta[c("Lat", "Long")]))
g[g == -9] <- NA
a <- g[, seq(1, ncol(g), 2)]
b <- g[, seq(2, ncol(g), 2)]
missing <- is.na(a) | is.na(b)
a[missing] <- b[missing] <- NA
stopifnot(all(g > 0 & g < 1000, na.rm = TRUE))
geno <- data.frame(pop, a * 1000 + b)
names(geno) <- c("population", loci)
fst <- hierfstat::pairwise.WCfst(geno)
pairs <- t(combn(seq_along(ids), 2))
i <- pairs[, 1]
j <- pairs[, 2]
rad <- pi / 180
h <- sin((meta$Lat[i] - meta$Lat[j]) * rad / 2)^2 +
  cos(meta$Lat[i] * rad) * cos(meta$Lat[j] * rad) *
  sin((meta$Long[i] - meta$Long[j]) * rad / 2)^2
# Nei's uncorrected GST: equal population weights, ratio of sums across loci.
within <- total <- overlap <- numeric(length(i))
for (k in seq_along(loci)) {
  counts <- table(factor(rep(pop, 2), levels = seq_along(ids)), c(a[, k], b[, k]))
  stopifnot(all(rowSums(counts) > 0))
  freq <- counts / rowSums(counts)
  p <- freq[i, , drop = FALSE]
  q <- freq[j, , drop = FALSE]
  within <- within + 1 - (rowSums(p^2) + rowSums(q^2)) / 2
  total <- total + 1 - rowSums(((p + q) / 2)^2)
  overlap <- overlap + rowSums(sqrt(p * q))
}
distances <- data.frame(pop1 = ids[i], pop2 = ids[j], km = 12742.0176 * asin(sqrt(h)),
                        Fst = fst[cbind(as.character(i), as.character(j))],
                        Gst = 1 - within / total, DA = 1 - overlap / length(loci))
stopifnot(all(is.finite(as.matrix(distances[, 3:6]))))
out <- "figure/Figure_4"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(distances, file.path(out, "pairwise.csv"), row.names = FALSE)
mat <- function(x) {
  m <- matrix(0, length(ids), length(ids), dimnames = list(ids, ids))
  m[pairs] <- x
  as.dist(m + t(m))
}
metrics <- c("Fst", "Gst", "DA")
set.seed(2026)
tests <- do.call(rbind, lapply(metrics, function(metric) {
  fit <- vegan::mantel(mat(distances[[metric]]), mat(distances$km), permutations = 9999)
  data.frame(metric, r = unname(fit$statistic), p = fit$signif)
}))
write.csv(tests, file.path(out, "mantel.csv"), row.names = FALSE)
long <- reshape(distances, varying = metrics, v.names = "value", timevar = "metric",
                times = metrics, direction = "long")
long$metric <- factor(long$metric, levels = metrics,
                      labels = c("Weir-Cockerham F[ST]", "Nei G[ST]", "Nei D[A]"))
levels(long$metric) <- c("'Weir-Cockerham'~F[ST]", "'Nei'~G[ST]", "'Nei'~D[A]")
plot <- ggplot(long, aes(km, value)) +
  geom_point(colour = "#205a66", alpha = 0.65, size = 1.7) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "#ad502b", linewidth = 0.75) +
  facet_wrap(~metric, scales = "free_y", labeller = label_parsed) +
  labs(x = "Great-circle distance (km)", y = "Pairwise genetic estimate") +
  theme_bw(base_size = 12) + theme(panel.grid.minor = element_blank())
ggsave(file.path(out, "native_ibd.png"), plot, width = 10, height = 3.8, dpi = 320)
print(tests)
