# Map Workflows

The [Figure 2 scripts](../../figure/Figure_2/scripts/) use [local shapefiles](../../data/geospatial/P_globosa_map/), [Natural Earth layers](../../data/geospatial/natural_earth_10m/), and the [human-footprint crop](../../data/geospatial/hfp/).

[crop_hfp_usa.py](../crop_hfp_usa.py) crops the source raster tiles to the U.S. extent. It expects the external tile directory configured in `SOURCE_DIR`. [crop_hfp_pglobosa_overlay_extent.py](../crop_hfp_pglobosa_overlay_extent.py) crops that intermediate raster to the *P. globosa* map extent using `data/tables/Table_1.csv`, which is absent from this checkout.
