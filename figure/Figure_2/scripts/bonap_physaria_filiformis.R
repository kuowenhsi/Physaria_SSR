# Run from the project root: Rscript figure/Figure_2/scripts/bonap_physaria_filiformis.R
# Install once: install.packages(c("sf","tigris","ggplot2","ggiraph","htmlwidgets"))
# The first run downloads US Census cartographic boundaries.
library(sf)
library(ggplot2)
library(ggiraph)
options(tigris_use_cache = TRUE)

# County FIPS codes transcribed by matching polygon interiors to the
# November 2, 2014 BONAP raster. State backgrounds are recorded separately.
# https://bonap.net/MapGallery/County/Physaria%20filiformis.png
# Garland (05051) and Hot Spring (05059) are assigned to P. ouachitensis
# following the county treatment supplied for this manuscript.
mapped_states <- c("05", "29")
records <- list(
  "County present (rare in state)" = c(
    "05065", "05135", "05143", "29043", "29057", "29077",
    "29097", "29109", "29213"
  )
)

counties <- tigris::counties(cb = TRUE, resolution = "20m", year = 2023)
counties <- counties[as.integer(counties$STATEFP) <= 56 &
                       !counties$STATEFP %in% c("02","15"), ]
ids <- unlist(records, use.names = FALSE)
stopifnot(!anyDuplicated(ids), all(ids %in% counties$GEOID),
          all(substr(ids, 1, 2) %in% mapped_states))
counties <- st_transform(counties, 5070)
colors <- c(
  "County present (rare in state)" = "#FFFF00",
  "State record only" = "#008000",
  "Unreported state" = "#AD8E00"
)
labels <- names(colors)
counties$status <- ifelse(counties$STATEFP %in% mapped_states,
                          "State record only", "Unreported state")
for (status in names(records)) {
  counties$status[counties$GEOID %in% records[[status]]] <- status
}
counties$tip <- with(counties, paste0(NAMELSAD, ", ", STUSPS, " (", GEOID, ")\n", status))
states <- tigris::states(cb = TRUE, resolution = "20m", year = 2023)
states <- st_transform(states[states$STATEFP %in% counties$STATEFP, ], 5070)

map <- ggplot(counties) +
  geom_sf_interactive(aes(fill = status, tooltip = tip, data_id = GEOID),
                      colour = "#424242", linewidth = 0.07) +
  geom_sf(data = states, fill = NA, colour = "black", linewidth = 0.2) +
  scale_fill_manual(NULL, values = colors, breaks = labels,
                    guide = guide_legend(nrow = 2, byrow = TRUE)) +
  coord_sf(datum = NA) +
  labs(title = expression(italic(Physaria~filiformis)), subtitle = "County distribution revised for the manuscript",
       caption = "Adapted from BONAP (2014). Garland and Hot Spring counties reassigned to P. ouachitensis.   Boundaries: U.S. Census Bureau, 2023.") +
  theme_void(base_size = 11) +
  theme(legend.position = "bottom", panel.background = element_rect(fill = "#99CCFF", colour = NA),
        plot.margin = margin(12, 12, 12, 12))

widget <- girafe(ggobj = map, width_svg = 12, height_svg = 8,
                 options = list(opts_zoom(max = 20), opts_hover(css = "stroke:#181818;stroke-width:1px;")))
dir.create(file.path("figure", "Figure_2", "maps", "range"), recursive = TRUE, showWarnings = FALSE)
stem <- file.path("figure", "Figure_2", "maps", "range", "bonap_physaria_filiformis")
ggsave(paste0(stem, ".png"), map, width = 12, height = 8, dpi = 300, bg = "white")
htmlwidgets::saveWidget(widget, paste0(stem, ".html"), selfcontained = FALSE)
if (interactive()) print(widget)
