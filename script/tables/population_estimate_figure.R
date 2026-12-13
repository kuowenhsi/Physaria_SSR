population_estimate_figure <- function(plot_data, focal, fis_test) {
  path <- tempfile(fileext = ".png")
  on.exit(unlink(path))
  png(path, width = 12, height = 9, units = "in", res = 160, bg = "white")
  layout(matrix(c(1, 1, 1, 2, 3, 4), 2, byrow = TRUE), heights = c(1, 2.1))
  blue <- "#176785"
  orange <- "#AA4B1D"
  ink <- "#243945"
  par(family = "sans", las = 1, col.axis = ink, col.lab = ink, fg = ink,
      mgp = c(2, .55, 0), tcl = -.22, xaxs = "i", yaxs = "i")
  spp <- c("P. globosa", "P. filiformis", "P. gracilis", "P. ouachitensis")
  groups <- lapply(spp, function(s) subset(plot_data, species == s))
  par(mar = c(2.6, 9, 3.5, 2))
  plot.new()
  plot.window(c(.1, .75), c(.5, 4.5))
  title(main = "Heterozygosity across species", adj = 0, line = 2)
  mtext("Lines span population minima and maxima. Symbols mark species means.", side = 3, adj = 0, line = .65)
  axis(1, seq(.1, .7, .1))
  axis(2, 4:1, sprintf("%s  (%d)", spp, vapply(groups, nrow, integer(1))), tick = FALSE, font = 3)
  for (i in seq_along(groups)) {
    for (j in 1:2) {
      x <- groups[[i]][[c("HO", "HE")[j]]]
      y <- 5 - i + c(.13, -.13)[j]
      col <- c(blue, orange)[j]
      segments(min(x), y, max(x), y, col = col, lwd = 2)
      points(mean(x), y, pch = c(16, 17)[j], col = col, cex = 1.2)
    }
  }
  legend("topright", legend = c(expression(H[O]), expression(H[E])), horiz = TRUE,
         col = c(blue, orange), pch = c(16, 17), bty = "n")
  pos <- rev(seq_len(nrow(focal)))
  population_axis <- function(limits, ticks, heading, labels = FALSE) {
    plot.new()
    plot.window(limits, range(pos) + c(-.6, .6))
    abline(h = pos, col = "#E2E7E9")
    axis(1, ticks)
    if (labels) axis(2, pos, focal$Population, tick = FALSE, cex.axis = .83)
    title(main = heading, adj = 0, cex.main = 1.12, line = 2.5)
  }
  key <- function(labels, symbols, colors) {
    legend("topleft", inset = c(0, -.085), xpd = NA, legend = labels, pch = symbols,
           col = colors, bty = "n", horiz = TRUE, cex = .85)
  }
  par(mar = c(3, 5.2, 4.5, 1.1))
  population_axis(c(.29, .66), seq(.3, .6, .1), "Heterozygosity", TRUE)
  abline(v = c(mean(focal$HO), mean(focal$HE)), col = c(blue, orange), lty = 2)
  segments(focal$HO, pos, focal$HE, pos, col = "#87989D", lwd = 1.5)
  points(focal$HO, pos, pch = 16, col = blue)
  points(focal$HE, pos, pch = 17, col = orange)
  key(c(expression(H[O]), expression(H[E])), c(16, 17), c(blue, orange))
  par(mar = c(3, 1.3, 4.5, 1.3))
  population_axis(c(-.008, .24), seq(0, .2, .05), "Inbreeding coefficients")
  abline(v = c(0, .10), col = "#78868A", lty = c(1, 3))
  segments(focal$FIS_GIS_Nei, pos, focal$F_IS_prime, pos, col = "#87989D")
  points(focal$FIS_GIS_Nei, pos, pch = 1, col = blue)
  points(focal$F_IS_prime, pos, pch = 18, col = orange, cex = 1.2)
  key(c(expression(F[IS]~"(Nei)"), expression(F[IS]^minute~"(INEst)")), c(1, 18), c(blue, orange))
  population_axis(c(0, .112), seq(0, .10, .025), "Null allele frequency")
  abline(v = mean(focal$q_null), lty = 2, col = blue)
  points(focal$q_null, pos, pch = 16, col = blue)
  key(expression(q[null]), 16, blue)
  dev.off()
  img <- base64enc::dataURI(file = path, mime = "image/png")
  c('<h2 id="population-estimates">Heterozygosity, inbreeding and null alleles</h2>',
    '<figure style="margin:0">',
    sprintf('<img src="%s" style="width:100%%;height:auto" alt="Species ranges and means above aligned plots of observed and expected heterozygosity, Nei and INEst inbreeding coefficients, and null allele frequency for each focal population.">', img),
    '<figcaption>Species sample sizes are in parentheses. The single <i>P. gracilis</i> population falls within the <i>P. globosa</i> range for observed heterozygosity and above its range for expected heterozygosity. Below, each row follows one <i>P. globosa</i> population across all three plots.',
    sprintf('Dashed lines mark population means for H<sub>O</sub> (%.3f), H<sub>E</sub> (%.3f), and <i>q</i><sub>null</sub> (%.5f).', mean(focal$HO), mean(focal$HE), mean(focal$q_null)),
    sprintf('The inbreeding coefficient F<sub>IS</sub> (Nei) (mean = %.3f, range = %.3f&ndash;%.3f) exceeded zero across populations (exact one-sided signed-rank test against zero, <i>W</i><sub>+</sub> = %g, <i>p</i> = %.3g).', mean(focal$FIS_GIS_Nei), min(focal$FIS_GIS_Nei), max(focal$FIS_GIS_Nei), unname(fis_test$statistic), fis_test$p.value),
    sprintf('INEst estimates of <i>F</i><sub>IS</sub>&prime; (mean = %.3f, range = %.3f&ndash;%.3f) exceeded the dotted 0.10 line in these populations: %s. Null allele frequency <i>q</i><sub>null</sub> (mean = %.5f, range = %.5f&ndash;%.4f).</figcaption></figure>',
            mean(focal$F_IS_prime), min(focal$F_IS_prime), max(focal$F_IS_prime),
            paste(with(subset(focal, F_IS_prime > .10), sprintf("%s (%.3f)", Population, F_IS_prime)), collapse = ", "),
            mean(focal$q_null), min(focal$q_null), max(focal$q_null)))
}
