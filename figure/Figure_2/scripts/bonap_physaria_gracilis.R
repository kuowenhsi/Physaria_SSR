# Run from the project root: Rscript figure/Figure_2/scripts/bonap_physaria_gracilis.R
# Install once: install.packages(c("sf","tigris","ggplot2","ggiraph","htmlwidgets"))
# The first run downloads US Census cartographic boundaries.
library(sf)
library(ggplot2)
library(ggiraph)
options(tigris_use_cache = TRUE)

# County FIPS codes transcribed by matching polygon interiors to the
# November 2, 2014 BONAP raster. State backgrounds are recorded separately.
# https://bonap.net/MapGallery/County/Physaria%20gracilis.png
mapped_states <- c("01", "05", "17", "19", "20", "22", "28", "29", "31", "40", "47", "48")
records <- list(
  "County present" = c(
    "20011", "20031", "20049", "20059", "20073", "20099", "20125", "20133",
    "20207", "20209", "40005", "40009", "40011", "40013", "40015", "40019",
    "40021", "40023", "40029", "40031", "40043", "40049", "40051", "40057",
    "40065", "40069", "40083", "40085", "40089", "40095", "40099", "40105",
    "40109", "40117", "40123", "40131", "40141", "40143", "40147", "40151",
    "40153", "48015", "48021", "48027", "48035", "48039", "48049", "48051",
    "48053", "48055", "48081", "48083", "48085", "48091", "48097", "48105",
    "48109", "48113", "48119", "48121", "48139", "48145", "48147", "48163",
    "48171", "48181", "48185", "48187", "48193", "48201", "48209", "48213",
    "48217", "48221", "48231", "48251", "48257", "48277", "48281", "48287",
    "48289", "48293", "48307", "48309", "48325", "48331", "48333", "48339",
    "48349", "48367", "48387", "48389", "48395", "48397", "48411", "48439",
    "48451", "48453", "48465", "48471", "48477", "48491"
  ),
  "County present (rare in state)" = c(
    "05019", "05061", "05081", "19101", "28017", "28081", "28087", "28103",
    "31025", "47037", "47157"
  ),
  "County present (adventive in state)" = c(
    "17031", "17149", "29017", "29095", "29097"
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
  "County present" = "#00FF00",
  "County present (rare in state)" = "#FFFF00",
  "County present (adventive in state)" = "#00DD91",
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
  labs(title = expression(italic(Physaria~gracilis)), subtitle = "County distribution in the BONAP atlas",
       caption = "Distribution: BONAP, November 2, 2014.   Boundaries: U.S. Census Bureau, 2023.") +
  theme_void(base_size = 11) +
  theme(legend.position = "bottom", panel.background = element_rect(fill = "#99CCFF", colour = NA),
        plot.margin = margin(12, 12, 12, 12))

widget <- girafe(ggobj = map, width_svg = 12, height_svg = 8,
                 options = list(opts_zoom(max = 20), opts_hover(css = "stroke:#181818;stroke-width:1px;")))
dir.create(file.path("figure", "Figure_2", "maps", "range"), recursive = TRUE, showWarnings = FALSE)
stem <- file.path("figure", "Figure_2", "maps", "range", "bonap_physaria_gracilis")
ggsave(paste0(stem, ".png"), map, width = 12, height = 8, dpi = 300, bg = "white")
htmlwidgets::saveWidget(widget, paste0(stem, ".html"), selfcontained = FALSE)
if (interactive()) print(widget)
