# STRUCTURE individual figures

Run `Rscript figure/Figure_3/scripts/plot_STRUCTURE_K02_K05_individual_top1_combined_relabeled_without_EX_01.R` from the repository root to regenerate the three top-run figures and both per-replicate series for `batch_c2jjru_l`.

The manuscript panel is written to `../../panels/`; the other combinations and replicate series are written here.

The script reads the unique-seed selection manifests and their STRUCTURE final files. Each panel shows 325 individuals after excluding the 24 EX_01 individuals. The top-run panels use the first (highest-ranked) replicate per K in the top-ten manifest. Cluster colors in these panels are matched across adjacent K values by ancestry correlation. The [earlier top-ten replicate series](top10_likelihood_combined_bofx_k7r_b408r7gc_by_replicate/) is retained here. The [STRUCTURE diagnostics](../../../../results/structure/) describe the current run selection.
