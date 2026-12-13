library(tidyverse)
library(sf)
library(rnaturalearth)
library(rnaturalearthdata)
library(ggspatial)
library(ggrepel)
library(scatterpie)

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
source(file.path(repo_root, "script", "utils", "utils_wen_labels.R"))
source(file.path(repo_root, "script", "utils", "read_top1_structure_population.R"), local = TRUE)
source(file.path(repo_root, "script", "utils", "structure_pie_layout.R"), local = TRUE)

input_file <- file.path(repo_root, "data", "tables", "Table_1.csv")
largewater_file <- file.path(repo_root, "data", "geospatial", "P_globosa_map", "P_glob_largewater.shp")
smallwater_file <- file.path(repo_root, "data", "geospatial", "P_globosa_map", "P_glob_smallwater.shp")
output_png <- file.path(repo_root, "figure", "Figure_2", "maps", "ancestry", "P_globosa_water_overlay_scatterpie_K3.png")
wen_lookup <- read_wen_label_lookup(repo_root)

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
structure_k3 <- read_top1_structure_population(repo_root, 3L, wen_lookup)
map_bbox <- compute_map_extent(tbl)
map_bbox_sfc <- st_as_sfc(map_bbox)

globosa_tbl <- tbl %>%
  filter(species_name == "P. globosa") %>%
  mutate(point_id = apply_wen_label_from_canonical(population_code, wen_lookup))

site_sf_3857 <- st_as_sf(globosa_tbl, coords = c("long", "lat"), crs = 4326, remove = FALSE) %>%
  st_transform(3857)

state_sf <- st_read(file.path(repo_root, "data", "geospatial", "P_globosa_map", "USA_adm1.shp"), quiet = TRUE) %>%
  mutate(postal = recode(NAME_1, Illinois = "IL", Indiana = "IN", Kentucky = "KY", Tennessee = "TN")) %>%
  filter(postal %in% c("IN", "KY", "TN", "IL")) %>%
  mutate(
    state_fill = recode(
      postal,
      "IL" = "#f2f2f2",
      "IN" = "#e6e6e6",
      "KY" = "#d9d9d9",
      "TN" = "#cccccc"
    )
  ) %>%
  st_transform(3857) %>%
  st_intersection(map_bbox_sfc)

state_labels <- tibble(
  label = c("Illinois", "Indiana", "Kentucky", "Tennessee"),
  long = c(-88.5, -86.2, -86, -86.75),
  lat = c(38.35, 38.4, 37.25, 35.75),
  angle = c(70, 0, 0, 0)
) %>%
  st_as_sf(coords = c("long", "lat"), crs = 4326) %>%
  st_transform(3857) %>%
  cbind(st_coordinates(.)) %>%
  as_tibble()

largewater_sf <- st_read(largewater_file, quiet = TRUE) %>%
  st_make_valid() %>%
  st_transform(3857) %>%
  st_intersection(map_bbox_sfc)

smallwater_sf <- st_read(smallwater_file, quiet = TRUE) %>%
  st_make_valid() %>%
  st_transform(3857) %>%
  st_intersection(map_bbox_sfc)

point_xy <- site_sf_3857 %>%
  cbind(st_coordinates(.)) %>%
  st_drop_geometry() %>%
  as_tibble() %>%
  left_join(read_structure_pie_offsets(structure_pie_offset_file(repo_root)),
            by = "population_code", relationship = "one-to-one") %>%
  left_join(structure_k3, by = c("point_id" = "population_label")) %>%
  mutate(
    X_offset = X + dx,
    Y_offset = Y + dy
  )

if (any(is.na(point_xy$dx) | is.na(point_xy$dy))) {
  stop("offset_tbl is missing dx/dy values for one or more points.")
}

if (any(is.na(point_xy$cluster_1) | is.na(point_xy$cluster_2) | is.na(point_xy$cluster_3))) {
  stop("K = 3 STRUCTURE values are missing for one or more Wen labels.")
}

base_pie_radius <- min(
  as.numeric(map_bbox["xmax"] - map_bbox["xmin"]),
  as.numeric(map_bbox["ymax"] - map_bbox["ymin"])
) * 0.028

point_xy <- point_xy %>%
  mutate(
    pie_radius = scales::rescale(
      n_samples,
      to = c(base_pie_radius * 0.9, base_pie_radius * 1.7)
    )
  )

point_xy <- label_structure_pies(point_xy)

p <- ggplot() +
  geom_sf(
    data = state_sf,
    aes(fill = state_fill),
    color = NA
  ) +
  geom_sf(
    data = largewater_sf,
    fill = "#1f78b4",
    color = "#1f78b4",
    linewidth = 0.25,
    alpha = 1
  ) +
  geom_sf(
    data = smallwater_sf,
    color = "#1f78b4",
    linewidth = 0.45,
    alpha = 1,
    lineend = "round"
  ) +
  geom_text(
    data = state_labels,
    aes(x = X, y = Y, label = label, angle = angle),
    inherit.aes = FALSE,
    size = 5.2,
    color = "#4d4d4d",
    fontface = "bold",
    family = "sans"
  ) +
  scale_fill_identity() +
  ggnewscale::new_scale_fill() +
  geom_segment(
    data = point_xy,
    aes(x = X, y = Y, xend = X_offset, yend = Y_offset),
    color = "gray30",
    linewidth = 0.35,
    alpha = 0.9
  ) +
  geom_point(
    data = point_xy,
    aes(x = X, y = Y),
    color = "black",
    fill = "black",
    shape = 16,
    size = 1.7,
    stroke = 0
  ) +
  scatterpie::geom_scatterpie(
    data = point_xy,
    aes(x = X_offset, y = Y_offset, r = pie_radius),
    cols = c("cluster_1", "cluster_2", "cluster_3"),
    color = "black",
    linewidth = 0.2,
    alpha = 1,
    show.legend = FALSE
  ) +
  geom_text(
    data = point_xy,
    aes(x = X_offset, y = Y_offset - pie_radius * 1.3, label = point_id),
    size = 3.4,
    fontface = "bold",
    show.legend = FALSE
  ) +
  structure_pie_sample_labels(point_xy) +
  structure_pie_fill_scale(paste0("cluster_", 1:3)) +
  annotation_scale(location = "br", width_hint = 0.22) +
  coord_sf(
    xlim = c(map_bbox["xmin"], map_bbox["xmax"]),
    ylim = c(map_bbox["ymin"], map_bbox["ymax"]),
    expand = FALSE,
    crs = 3857
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "#f2f2f2", color = NA),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    axis.text = element_text(size = 9, color = "gray25"),
    axis.ticks = element_line(color = "gray35", linewidth = 0.3),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 10)
  )

ggsave(output_png, plot = p, width = 10, height = 8, dpi = 900)
