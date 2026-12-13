# Run from the project root after native_ibd.R.
library(ggplot2)
out <- "figure/Figure_4"
pairs <- read.csv(file.path(out, "pairwise.csv"))
pairs$ln_km <- log(pairs$km)
pairs$linearized_fst <- pairs$Fst / (1 - pairs$Fst)
stopifnot(nrow(pairs) == 91, all(is.finite(pairs$ln_km)),
          all(is.finite(pairs$linearized_fst)))
ids <- sort(unique(c(pairs$pop1, pairs$pop2)))
pair_matrix <- function(values) {
  m <- matrix(NA_real_, length(ids), length(ids), dimnames = list(ids, ids))
  m[cbind(pairs$pop1, pairs$pop2)] <- values
  m[cbind(pairs$pop2, pairs$pop1)] <- values
  diag(m) <- 0
  stopifnot(!anyNA(m))
  as.dist(m)
}
set.seed(2026)
permutations <- permute::shuffleSet(length(ids), nset = 1000)
genetic <- pair_matrix(pairs$linearized_fst)
make_panel <- function(distance, x_label) {
  test <- vegan::mantel(genetic, pair_matrix(distance), method = "pearson",
                        permutations = permutations)
  stopifnot(length(test$perm) == 1000)
  label <- sprintf("Mantel r = %.3f, p = %.4f", test$statistic, test$signif)
  message(x_label, "   ", label)
  d <- data.frame(distance, linearized_fst = pairs$linearized_fst)
  lm_fit <- lm(linearized_fst ~ distance, data = d)
  loess_fit <- loess(linearized_fst ~ distance, data = d, span = 0.75, degree = 2)
  grid <- data.frame(distance = seq(min(distance), max(distance), length.out = 150))
  pred <- predict(lm_fit, newdata = grid, se.fit = TRUE)
  grid$estimate <- pred$fit
  grid$lower <- pred$fit - pred$se.fit
  grid$upper <- pred$fit + pred$se.fit
  grid$loess_estimate <- predict(loess_fit, newdata = grid)
  ggplot(d, aes(distance, linearized_fst)) +
    geom_ribbon(data = grid, aes(x = distance, ymin = lower, ymax = upper),
                inherit.aes = FALSE, fill = "#a24a28", alpha = 0.20) +
    geom_point(size = 2.2, alpha = 0.68, colour = "#245e69") +
    geom_line(data = grid, aes(y = estimate, colour = "Linear model", linetype = "Linear model"),
              linewidth = 0.85) +
    geom_line(data = grid, aes(y = loess_estimate, colour = "LOESS", linetype = "LOESS"),
              linewidth = 0.85) +
    scale_colour_manual(NULL, values = c("Linear model" = "#a24a28", "LOESS" = "#514287"),
                        breaks = c("Linear model", "LOESS")) +
    scale_linetype_manual(NULL, values = c("Linear model" = "solid", "LOESS" = "dashed"),
                          breaks = c("Linear model", "LOESS")) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.06, vjust = 1.45, label = label, size = 4) +
    labs(x = x_label, y = expression("Pairwise " * F[ST] / (1 - F[ST]))) +
    theme_bw(base_size = 13) +
    theme(plot.margin = margin(16, 9, 6, 12))
}
linear <- make_panel(pairs$km, "Great-circle distance (km)")
logged <- make_panel(pairs$ln_km, "Natural log of great-circle distance (km)")
limits <- range(ggplot_build(linear)$layout$panel_scales_y[[1]]$range$range,
                ggplot_build(logged)$layout$panel_scales_y[[1]]$range$range)
figure <- cowplot::plot_grid(
  linear + coord_cartesian(ylim = limits) + theme(legend.position = "none"),
  logged + coord_cartesian(ylim = limits) + theme(
    legend.position = "inside",
    legend.position.inside = c(0.017, 0.935),
    legend.justification.inside = c(0, 1),
    legend.direction = "vertical",
    legend.key.width = grid::unit(2, "lines"),
    legend.margin = margin(0),
    legend.background = element_blank(),
    legend.key = element_blank()
  ),
  labels = c("A", "B"), align = "hv", axis = "tblr", nrow = 1
)
ggsave(file.path(out, "Figure_4.png"), figure,
       width = 11, height = 4.8, dpi = 320, bg = "white")

pdf_output <- file.path(out, "Figure_4.pdf")
pdf_temp <- tempfile(fileext = ".pdf")
ggsave(pdf_temp, figure, device = grDevices::cairo_pdf,
       width = 11, height = 4.8, bg = "white")
if (!file.copy(pdf_temp, pdf_output, overwrite = TRUE)) {
  stop("Could not copy the rendered PDF to ", pdf_output)
}
unlink(pdf_temp)
