# Manuscript figures

Run these commands from the project root.

| Folder | Contents | Main scripts |
| --- | --- | --- |
| [Figure_1](Figure_1/) | Population neighbor-joining tree, distance matrix, and bootstrap support | `Rscript figure/Figure_1/build_filtered_population_nei_da_nj_tree.R --all-18` followed by `Rscript figure/Figure_1/generate_Figure_1.R` |
| [Figure_2](Figure_2/) | Combined outgroup and K=9 human-footprint maps, plus supporting maps | `Rscript figure/Figure_2/generate_Figure_2.R` |
| [Figure_3](Figure_3/) | Combined PCA, pairwise differentiation heatmap, and STRUCTURE barplots | `Rscript figure/Figure_3/generate_Figure_3.R` |
| [Figure_4](Figure_4/) | Isolation by distance, pairwise distances, and Mantel tests | `Rscript figure/Figure_4/native_ibd.R` followed by `Rscript figure/Figure_4/plot_native_ibd_linearized.R` |
| [Figure_5](Figure_5/) | Four-panel population-level microsatellite diversity plot | `Rscript figure/Figure_5/update_population_diversity.R` |

The Figure 5 PNG was extracted from the plot labeled Figure 3 in the [population diversity report](../results/Physaria_globosa_population_diversity.html). The regeneration script writes the PNG here and updates the report and its CSV tables in `results/`.

For earlier Figure 3 analyses and their input requirements, see the [legacy plotting scripts](Figure_3/legacy/).
