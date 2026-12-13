# Figure 3

- [Figure_3.pdf](Figure_3.pdf) and [Figure_3.png](Figure_3.png) are the combined figure.
- [panels](panels/) contains the PCA (A), pairwise differentiation heatmap (B), and STRUCTURE barplots (C) used for the combined PNG.
- [scripts](scripts/) contains the current panel generators.
- [supporting](supporting/) contains the heatmap tables and methods, [alternate STRUCTURE plots and replicate series](supporting/STRUCTURE_individual_allK/), and allele-range plots. The [STRUCTURE diagnostics and reports](../../results/structure/) are stored with the analysis results.
- [legacy](legacy/) contains earlier scripts, including plotting helpers used by the current heatmap.

Run `Rscript figure/Figure_3/generate_Figure_3.R` from the project root. The PNG uses the images in `panels/`. The PDF renders all three panels directly from R as vector graphics.
