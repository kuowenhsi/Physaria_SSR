library(tidyverse)
library(sf)
library(ggspatial)

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg) > 0) {
  script_path <- sub("^--file=", "", file_arg[1])
  script_path <- gsub("~\\+~", " ", script_path, fixed = FALSE)
  dirname(normalizePath(script_path))
} else {
  getwd()
}
repo_root <- normalizePath(file.path(script_dir, "..", "..", ".."))

input_file <- file.path(repo_root, "data", "tables", "Table_1.csv")
largewater_file <- file.path(repo_root, "data", "geospatial", "P_globosa_map", "P_glob_largewater.shp")
smallwater_file <- file.path(repo_root, "data", "geospatial", "P_globosa_map", "P_glob_smallwater.shp")
figure_width <- 10
figure_height <- 8

read_table_1 <- function(path) {
  raw_lines <- readr::read_lines(path)
  data_lines <- raw_lines[!str_detect(raw_lines, '^"?#') & raw_lines != ""]

  readr::read_csv(I(data_lines), show_col_types = FALSE) %>%
    rename(
      population_code = `Population code`,
      species_name = `Species name`,
      ecoregion = Ecoregion,
      lat_raw = Lat,
      long_raw = Long,
      n_samples = `Number of samples`
    ) %>%
    mutate(
      species_name = str_replace_all(species_name, "[“”]", ""),
      species_name = str_squish(species_name),
      lat = readr::parse_number(as.character(lat_raw)),
      long = readr::parse_number(as.character(long_raw)),
      n_samples = readr::parse_number(as.character(n_samples))
    ) %>%
    filter(!is.na(lat), !is.na(long))
}

compute_map_extent <- function(tbl) {
  tbl <- tbl %>% filter(species_name == "P. globosa")
  site_sf <- st_as_sf(tbl, coords = c("long", "lat"), crs = 4326, remove = FALSE)
  site_sf_3857 <- st_transform(site_sf, 3857)
  bbox <- st_bbox(site_sf_3857)
  x_span <- bbox$xmax - bbox$xmin
  y_span <- bbox$ymax - bbox$ymin
  x_pad <- x_span * 0.10 + x_span * 0.14
  y_pad <- y_span * 0.10 + y_span * 0.16
  st_bbox(c(
    xmin = as.numeric(bbox["xmin"]) - as.numeric(x_pad),
    ymin = as.numeric(bbox["ymin"]) - as.numeric(y_pad),
    xmax = as.numeric(bbox["xmax"]) + as.numeric(x_pad),
    ymax = as.numeric(bbox["ymax"]) + as.numeric(y_pad)
  ), crs = st_crs(site_sf_3857))
}

tbl <- read_table_1(input_file)
old_extent <- st_as_sfc(compute_map_extent(tbl))
print(st_bbox(st_transform(old_extent, 4326)), digits = 10)

species_shapes <- c("P. globosa" = 21, "P. ouachitensis" = 24,
                    "P. filiformis" = 22, "P. gracilis" = 23)
species_colors <- c("P. globosa" = "#7852B3", "P. ouachitensis" = "#E69F00",
                    "P. filiformis" = "#009E73", "P. gracilis" = "#CC79A7")
sites <- tbl %>%
  filter(species_name %in% names(species_shapes)) %>%
  st_as_sf(coords = c("long", "lat"), crs = 4326) %>%
  st_transform(3857)
states <- st_read(file.path(repo_root, "data", "geospatial", "P_globosa_map", "USA_adm1.shp"),
                  quiet = TRUE) %>%
  filter(!NAME_1 %in% c("Alaska", "Hawaii")) %>%
  st_transform(3857)
bounds <- st_bbox(sites)
center <- c(mean(bounds[c("xmin", "xmax")]), mean(bounds[c("ymin", "ymax")]))
frame <- st_bbox(c(st_geometry(sites), old_extent))
half_width <- max(abs(frame[c("xmin", "xmax")] - center[1])) * 1.08
half_height <- max(abs(frame[c("ymin", "ymax")] - center[2])) * 1.08
xlim <- center[1] + c(-half_width, half_width)
ylim <- center[2] + c(-half_height, half_height)
labels <- states %>%
  filter(NAME_1 %in% state.name) %>%
  mutate(abbr = state.abb[match(NAME_1, state.name)]) %>%
  st_point_on_surface()
label_xy <- st_coordinates(labels)
st_geometry(labels)[labels$abbr == "KY"] <- st_sfc(st_point(c(
  label_xy[labels$abbr == "TN", "X"],
  mean(label_xy[labels$abbr %in% c("MO", "TN"), "Y"])
)), crs = st_crs(labels))

read_local_water <- function(path) {
  st_read(path, quiet = TRUE) %>%
    st_make_valid() %>%
    st_transform(3857) %>%
    st_intersection(old_extent)
}

river_layers <- c("ne_10m_rivers_lake_centerlines", "ne_10m_rivers_north_america")
lake_layers <- c("ne_10m_lakes", "ne_10m_lakes_north_america")
map_bounds <- st_bbox(c(xmin = xlim[1], ymin = ylim[1], xmax = xlim[2], ymax = ylim[2]),
                      crs = st_crs(sites))
read_regional_water <- function(layer, fields = character()) {
  path <- file.path(repo_root, "data", "geospatial", "natural_earth_10m", layer, paste0(layer, ".shp"))
  st_read(path, quiet = TRUE) %>%
    select(all_of(fields)) %>%
    st_transform(st_crs(sites)) %>%
    st_crop(map_bounds)
}
regional_rivers <- bind_rows(lapply(river_layers, read_regional_water, fields = "scalerank")) %>%
  mutate(line_width = case_when(scalerank <= 3 ~ 1.04, scalerank <= 6 ~ 0.38,
                                scalerank <= 9 ~ 0.22, TRUE ~ 0.13))
regional_lakes <- bind_rows(lapply(lake_layers, read_regional_water))
water_color <- "#4593bd"

distributions <- read_csv(file.path(repo_root, "results", "Physaria_county_distributions.csv"),
                          show_col_types = FALSE) %>%
  transmute(State, County, species_name = str_replace(Species, "^Physaria ", "P. ")) %>%
  distinct()
counties <- st_read(file.path(repo_root, "data", "geospatial", "P_globosa_map", "USA_adm2.shp"),
                    quiet = TRUE) %>%
  transmute(State = state.abb[match(NAME_1, state.name)], County = NAME_2) %>%
  inner_join(distributions, by = c("State", "County")) %>%
  st_transform(st_crs(sites))
stopifnot(nrow(counties) == nrow(distributions),
          all(distributions$species_name %in% names(species_colors)),
          nrow(anti_join(distributions, st_drop_geometry(counties),
                         by = c("State", "County", "species_name"))) == 0)

map <- ggplot() +
  geom_sf(data = states, fill = "grey92", color = "grey55", linewidth = 0.25) +
  geom_sf(data = counties, aes(fill = species_name), color = NA, alpha = 0.35,
          show.legend = FALSE) +
  geom_sf(data = regional_lakes, fill = water_color, color = NA) +
  geom_sf(data = read_local_water(largewater_file), fill = water_color,
          color = water_color, linewidth = 0.1) +
  geom_sf(data = read_local_water(smallwater_file), color = water_color, linewidth = 0.1) +
  geom_sf(data = regional_rivers, aes(linewidth = line_width), color = water_color) +
  scale_linewidth_identity() +
  geom_sf_text(data = labels, aes(label = abbr), color = "grey35", size = 3.2) +
  geom_sf(data = sites, aes(shape = species_name, fill = species_name),
          color = "black", size = 2.4, stroke = 0.35) +
  scale_shape_manual("Species", values = species_shapes, breaks = names(species_shapes)) +
  scale_fill_manual("Species", values = species_colors, breaks = names(species_shapes)) +
  geom_sf(data = old_extent, fill = NA, color = "red", linewidth = 0.8) +
  annotation_scale(location = "br", width_hint = 0.22) +
  coord_sf(crs = 3857, xlim = xlim, ylim = ylim, expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    legend.position = "inside",
    legend.position.inside = c(0, 0),
    legend.justification.inside = c(0, 0),
    legend.direction = "horizontal",
    legend.text = element_text(face = "italic")
  )

# Draw the frame last so the flush legend cannot mask its lower-left corner.
map_layout <- ggplotGrob(map + theme(panel.border = element_blank()))
panel <- subset(map_layout$layout, name == "panel")
map_layout <- gtable::gtable_add_grob(
  map_layout, grid::rectGrob(gp = grid::gpar(fill = NA, col = "grey20", lwd = 1)),
  t = panel$t, l = panel$l, b = panel$b, r = panel$r, z = Inf, clip = "off"
)
if (!isTRUE(getOption("physaria.figure_2_vector"))) {
  ggsave(file.path(repo_root, "figure", "Figure_2", "panels", "Physaria_globosa_outgroup_map.png"),
         plot = map_layout, width = figure_width, height = figure_height, dpi = 900, bg = "white")
}
