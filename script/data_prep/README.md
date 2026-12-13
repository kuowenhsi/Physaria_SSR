# Data Preparation Scripts

- [build_individual_metadata_crosswalk.R](build_individual_metadata_crosswalk.R) builds metadata from manuscript tables, coordinates, and historical genotype inputs. The historical `PG_All.csv` and `PG_All_structure.txt` inputs are absent from the current data directory.
- [create_relabelled_population_code_duplicates.R](create_relabelled_population_code_duplicates.R) writes relabeled metadata and Table 4.
- [convert_globosa_to_arlequin.R](convert_globosa_to_arlequin.R) converts STRUCTURE-format genotypes to Arlequin and geographic-coordinate files.
- [bottleneck_smm.py](bottleneck_smm.py) runs the independent SMM analysis. Its default output directory is `results/bottleneck_smm_python/`. The saved million-simulation results are in [results/bottleneck_smm_all_1M/](../../results/bottleneck_smm_all_1M/).
- [run_inest_bottleneck.py](run_inest_bottleneck.py) and [check_bottleneck_smm.py](check_bottleneck_smm.py) support the INEst bottleneck workflow and comparison.
