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
wen_lookup <- read_wen_label_lookup(repo_root)
k_values <- getOption("physaria.structure_map_k", 2:13)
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

point_xy_base <- site_sf_3857 %>%
  cbind(st_coordinates(.)) %>%
  st_drop_geometry() %>%
  as_tibble()

offset_file <- structure_pie_offset_file(repo_root)
read_pie_offsets <- function(path = offset_file) read_structure_pie_offsets(path)

apply_pie_offsets <- function(offsets) {
  point_xy_base %>%
    left_join(offsets, by = "population_code", relationship = "one-to-one") %>%
    mutate(X_offset = X + dx, Y_offset = Y + dy)
}

base_pie_radius <- min(
  as.numeric(map_bbox["xmax"] - map_bbox["xmin"]),
  as.numeric(map_bbox["ymax"] - map_bbox["ymin"])
) * 0.028

structure_map_points <- function(k, offsets, structure_tbl) {
  cluster_cols <- paste0("cluster_", seq_len(k))

  point_xy <- apply_pie_offsets(offsets) %>%
    left_join(structure_tbl, by = c("point_id" = "population_label")) %>%
    mutate(
      pie_radius = scales::rescale(
        n_samples,
        to = c(base_pie_radius * 0.9, base_pie_radius * 1.7)
      )
    )

  if (any(!stats::complete.cases(point_xy[, cluster_cols, drop = FALSE]))) {
    stop(sprintf("K = %d STRUCTURE values are missing for one or more Wen labels.", k))
  }

  label_structure_pies(point_xy)
}

build_structure_map <- function(k, offsets, structure_tbl) {
  cluster_cols <- paste0("cluster_", seq_len(k))
  point_xy <- structure_map_points(k, offsets, structure_tbl)

  ggplot() +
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
      cols = cluster_cols,
      color = "black",
      linewidth = 0.2,
      alpha = 1,
      show.legend = FALSE
    ) +
    geom_text(
      data = point_xy,
      aes(x = X_offset, y = Y_offset - pie_radius * 1.3, label = point_id),
      fontface = "bold",
      show.legend = FALSE,
      size = 3.4
    ) +
    structure_pie_sample_labels(point_xy) +
    structure_pie_fill_scale(cluster_cols) +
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

}

if (!isTRUE(getOption("physaria.structure_pie_editor"))) {
  offsets <- read_pie_offsets()
  for (k in k_values) {
    structure_tbl <- read_top1_structure_population(repo_root, k, wen_lookup)
    ggsave(
      file.path(repo_root, "figure", "Figure_2", "maps", "ancestry", sprintf("P_globosa_water_overlay_scatterpie_K%02d.png", k)),
      plot = build_structure_map(k, offsets, structure_tbl),
      width = figure_width,
      height = figure_height,
      dpi = 900
    )
  }
}
