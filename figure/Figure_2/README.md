# Figure 2

- The combined manuscript figure is available as [PDF](Figure_2.pdf) and [PNG](Figure_2.png).
- [panels](panels/) contains the outgroup map (A) and the K=9 human-footprint map (B) used for the combined PNG.
- [scripts](scripts/) contains the individual map generators and the ancestry-pie editor. See the [map workflow notes](../../script/maps/README.md) for input locations and the raster preparation scripts.
- [maps/ancestry](maps/ancestry/) contains the other STRUCTURE maps, with and without the human-footprint overlay.
- [maps/range](maps/range/) contains species range maps, interactive HTML, and their local browser assets.
- [maps/reference](maps/reference/) receives optional Table 1 maps, water overlays, and map layers.

Run `Rscript figure/Figure_2/generate_Figure_2.R` from the project root to regenerate the combined files. The PDF builds each panel directly from its R map script.

To refresh the individual panel PNGs, run `Rscript figure/Figure_2/scripts/Physaria_globosa_outgroup_map.R` and `Rscript figure/Figure_2/scripts/plot_P_globosa_water_overlay_scatterpie_K02_K08_hfp.R`. The latter writes K=9 to `panels/` and the other K values to `maps/ancestry/`.
