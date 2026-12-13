# Data Folder

- Table and mapping workflows expect manuscript CSV inputs under `data/tables/`. That directory is absent from this checkout.
- [metadata/](metadata/) contains lookup tables and crosswalks. [metadata/source/](metadata/source/) contains the coordinate inputs used to build the crosswalks.
- [microsatellite/](microsatellite/) contains genotype matrices and the population-level INEst inputs and saved traces.
- [geospatial/](geospatial/) contains [local map layers](geospatial/P_globosa_map/), [extracted Natural Earth 10m layers](geospatial/natural_earth_10m/), and the [human-footprint raster](geospatial/hfp/). Each shapefile is stored with its companion files.
- [samova/](samova/) contains the SAMOVA scripts, their ARP and GEO inputs, and the successful run bundle used to build the AMOVA report.
- [legacy/](legacy/) contains previously collected or generated material with no current script dependency, including raw microsatellite traces, older table exports, GIS archives, and earlier SAMOVA files. The folder is ignored by Git.
