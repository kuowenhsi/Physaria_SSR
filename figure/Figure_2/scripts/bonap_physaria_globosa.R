# Run from the project root: Rscript figure/Figure_2/scripts/bonap_physaria_globosa.R
# Install once: install.packages(c("sf","tigris","ggplot2","ggiraph","htmlwidgets"))
# The first run downloads US Census cartographic boundaries.
library(sf)
library(ggplot2)
library(ggiraph)
options(tigris_use_cache = TRUE)

# Yellow county fills transcribed by aligning county polygons with the
# BONAP raster dated November 2, 2014 and comparing interior pixel colors.
# https://bonap.net/MapGallery/County/Physaria%20globosa.png
rare <- c(
  "18129",                                      # Indiana
  "21005","21017","21021","21049","21067","21073","21079",
  "21113","21151","21167","21197","21209","21237","21239", # Kentucky
  "39001",                                      # Ohio
  "47021","47037","47043","47087","47119","47125",
  "47149","47159","47169","47175"                # Tennessee
)

counties <- tigris::counties(cb = TRUE, resolution = "20m", year = 2023)
counties <- counties[as.integer(counties$STATEFP) <= 56 &
                       !counties$STATEFP %in% c("02","15"), ]
stopifnot(!anyDuplicated(counties$GEOID), all(rare %in% counties$GEOID))
counties <- st_transform(counties, 5070)
labels <- c("County mapped as present and rare", "State record only at this location",
            "Outside mapped states")
colors <- setNames(c("#FFFF00", "#008000", "#AD8E00"), labels)
counties$status <- labels[3]
counties$status[counties$STATEFP %in% substr(rare, 1, 2)] <- labels[2]
counties$status[counties$GEOID %in% rare] <- labels[1]
counties$tip <- with(counties, paste0(NAMELSAD, ", ", STUSPS, " (", GEOID, ")\n", status))
states <- tigris::states(cb = TRUE, resolution = "20m", year = 2023)
states <- st_transform(states[states$STATEFP %in% counties$STATEFP, ], 5070)

map <- ggplot(counties) +
  geom_sf_interactive(aes(fill = status, tooltip = tip, data_id = GEOID),
                      colour = "#424242", linewidth = 0.07) +
  geom_sf(data = states, fill = NA, colour = "black", linewidth = 0.2) +
  scale_fill_manual(NULL, values = colors, breaks = labels) +
  coord_sf(datum = NA) +
  labs(title = expression(italic(Physaria~globosa)), subtitle = "County distribution in the BONAP atlas",
       caption = "Distribution: BONAP, November 2, 2014.   Boundaries: U.S. Census Bureau, 2023.") +
  theme_void(base_size = 11) +
  theme(legend.position = "bottom", panel.background = element_rect(fill = "#99CCFF", colour = NA),
        plot.margin = margin(12, 12, 12, 12))

widget <- girafe(ggobj = map, width_svg = 12, height_svg = 8,
                 options = list(opts_zoom(max = 20), opts_hover(css = "stroke:#181818;stroke-width:1px;")))
dir.create(file.path("figure", "Figure_2", "maps", "range"), recursive = TRUE, showWarnings = FALSE)
stem <- file.path("figure", "Figure_2", "maps", "range", "bonap_physaria_globosa")
ggsave(paste0(stem, ".png"), map, width = 12, height = 8, dpi = 300, bg = "white")
htmlwidgets::saveWidget(widget, paste0(stem, ".html"), selfcontained = FALSE)
if (interactive()) print(widget)
