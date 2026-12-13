# Table and INEst Reports

- [Bottleneck SMM](bottleneck_smm_all_1M.html) summarizes the [population and locus results](../bottleneck_smm_all_1M/) from one million accepted simulations per informative locus.
- [Species missingness](Physaria_spp_missingness.html) summarizes missing genotypes from the 18-marker panel.
- [Population INEst](plot_INEst_by_population.html) summarizes the population-specific fits. The pooled and earlier INEst reports are stored alongside it.
- [Table 3 summary](plot_Table_3_summary.html) and [Table 5 heatmap](plot_Table_5_heatmap.html) use manuscript CSV inputs under `data/tables/`. The rendered reports are available here, and regeneration requires those inputs.

To regenerate a report, render the matching `.Rmd` file with `rmarkdown::render()`. Some historical INEst reports require saved inputs that are absent from the current data directory.
