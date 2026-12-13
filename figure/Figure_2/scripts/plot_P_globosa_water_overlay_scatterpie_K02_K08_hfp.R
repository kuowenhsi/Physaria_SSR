library(tidyverse)
library(sf)
library(terra)
library(ggspatial)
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
hfp_states_file <- file.path(repo_root, "data", "geospatial", "P_globosa_map", "USA_adm1.shp")
hfp_file <- file.path(repo_root, "data", "geospatial", "hfp", "hfp_2020_100m_p_globosa_water_overlay_extent.tif")
wen_lookup <- read_wen_label_lookup(repo_root)
vector_map <- isTRUE(getOption("physaria.figure_2_vector"))
k_values <- getOption("physaria.structure_map_k", 2:13)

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
      species_name = str_replace_all(species_name, "[â€œâ€]", ""),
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

prepare_hfp_overlay <- function(path, map_bbox, aggregate_fact = 3, alpha = 0.6) {
  hfp <- terra::rast(path)
  terra::NAflag(hfp) <- 65535
  hfp[hfp > 50000] <- NA
  hfp <- hfp / 1000
  hfp_3857 <- terra::project(hfp, "EPSG:3857", method = "near")
  hfp_crop <- terra::crop(
    hfp_3857,
    terra::ext(
      as.numeric(map_bbox["xmin"]),
      as.numeric(map_bbox["xmax"]),
      as.numeric(map_bbox["ymin"]),
      as.numeric(map_bbox["ymax"])
    )
  )
  if (aggregate_fact > 1) {
    hfp_crop <- terra::aggregate(hfp_crop, fact = aggregate_fact, fun = mean, na.rm = TRUE)
  }

  hfp_df <- terra::as.data.frame(hfp_crop, xy = TRUE, na.rm = TRUE)
  names(hfp_df)[3] <- "hfp_score"
  hfp_df %>%
    mutate(alpha = alpha)
}

tbl <- read_table_1(input_file)
map_bbox <- compute_map_extent(tbl)
map_bbox_sfc <- st_as_sfc(map_bbox)
hfp_df <- prepare_hfp_overlay(hfp_file, map_bbox)
footprint_layer <- if (vector_map) {
  # Use filled rectangles for the existing raster grid, without resampling it.
  geom_tile(data = hfp_df, aes(x = x, y = y, fill = hfp_score, alpha = alpha))
} else {
  geom_raster(data = hfp_df, aes(x = x, y = y, fill = hfp_score, alpha = alpha))
}


globosa_tbl <- tbl %>%
  filter(species_name == "P. globosa") %>%
  mutate(point_id = apply_wen_label_from_canonical(population_code, wen_lookup))

site_sf_3857 <- st_as_sf(globosa_tbl, coords = c("long", "lat"), crs = 4326, remove = FALSE) %>%
  st_transform(3857)

state_sf <- st_read(hfp_states_file, quiet = TRUE) %>%
  filter(NAME_1 %in% c("Indiana", "Kentucky", "Tennessee", "Illinois")) %>%
  mutate(
    state_fill = recode(
      NAME_1,
      "Illinois" = "#f2f2f2",
      "Indiana" = "#e6e6e6",
      "Kentucky" = "#d9d9d9",
      "Tennessee" = "#cccccc"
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

major_city_labels <- tribble(
  ~NAMEASCII, ~long, ~lat,
  "Nashville", -86.7828, 36.1627,
  "Clarksville", -87.3595, 36.5298,
  "Evansville", -87.5558, 37.9716,
  "Louisville", -85.7585, 38.2527,
  "Lexington", -84.5037, 38.0406
) %>%
  st_as_sf(coords = c("long", "lat"), crs = 4326) %>%
  st_transform(3857)

major_city_labels <- major_city_labels[
  st_intersects(major_city_labels, map_bbox_sfc, sparse = FALSE)[, 1],
]

major_city_labels <- major_city_labels %>%
  cbind(st_coordinates(.)) %>%
  st_drop_geometry() %>%
  as_tibble() %>%
  transmute(
    label = NAMEASCII,
    X,
    Y,
    nudge_x = c(
      "Clarksville" = 0,
      "Evansville" = 0,
      "Louisville" = 0,
      "Lexington" = 0,
      "Nashville" = 0
    )[NAMEASCII],
    nudge_y = c(
      "Clarksville" = 10000,
      "Evansville" = 0,
      "Louisville" = 0,
      "Lexington" = 0,
      "Nashville" = -10000
    )[NAMEASCII]
  )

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
  as_tibble() %>%
  left_join(read_structure_pie_offsets(structure_pie_offset_file(repo_root)),
            by = "population_code", relationship = "one-to-one") %>%
  mutate(
    X_offset = X + dx,
    Y_offset = Y + dy
  )

if (any(is.na(point_xy_base$dx) | is.na(point_xy_base$dy))) {
  stop("offset_tbl is missing dx/dy values for one or more points.")
}

base_pie_radius <- min(
  as.numeric(map_bbox["xmax"] - map_bbox["xmin"]),
  as.numeric(map_bbox["ymax"] - map_bbox["ymin"])
) * 0.028

for (k in k_values) {

  structure_tbl <- read_top1_structure_population(repo_root, k, wen_lookup)
  cluster_cols <- paste0("cluster_", seq_len(k))

  point_xy <- point_xy_base %>%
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

  point_xy <- label_structure_pies(point_xy)

  p <- ggplot() +
    geom_sf(
      data = state_sf,
      fill = NA,
      color = "black"
    ) +
    scale_fill_identity() +
    ggnewscale::new_scale_fill() +
    footprint_layer +
    scale_alpha_identity() +
    scale_fill_gradientn(
      colours = c("#f7f3df", "#e7c86e", "#d88c3d", "#c2472b", "#7f0000"),
      values = scales::rescale(c(0, 5, 15, 30, 50)),
      limits = c(0, 50),
      name = "Human footprint",
      guide = guide_colourbar(position = "inside", direction = "horizontal",
                              display = if (vector_map) "rectangles" else "raster",
                              theme = theme(legend.title.position = "top")),
      oob = scales::squish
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
    geom_text(
      data = major_city_labels,
      aes(x = X + nudge_x, y = Y + nudge_y, label = label),
      inherit.aes = FALSE,
      size = 3.4,
      color = "#333333",
      fontface = "bold",
      family = "sans"
    ) +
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
    scale_y_continuous(breaks = function(limits) {
      ticks <- seq(-90, 90, by = 1)
      ticks[ticks >= min(limits) & ticks <= max(limits)]
    }, labels = function(latitude) sprintf("%.0f\u00b0N", latitude)) +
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
      legend.position.inside = c(0.985, 0.065),
      legend.justification.inside = c(1, 0),
      legend.box = "vertical",
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 9),
      axis.text = element_text(size = 9, color = "gray25"),
      axis.ticks = element_line(color = "gray35", linewidth = 0.3),
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(size = 10)
    )

  if (!vector_map) {
    figure_dir <- file.path(repo_root, "figure", "Figure_2")
    output_dir <- if (k == 9L) file.path(figure_dir, "panels") else
      file.path(figure_dir, "maps", "ancestry")
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    output_png <- file.path(
      output_dir, sprintf("P_globosa_water_overlay_scatterpie_K%02d_hfp.png", k)
    )
    temporary_png <- tempfile(tmpdir = dirname(output_png), fileext = ".png")
    ggsave(
      temporary_png,
      plot = p,
      width = 10,
      height = 8,
      dpi = 900
    )
    if (!file.exists(temporary_png) || !file.rename(temporary_png, output_png)) {
      stop("Could not update ", output_png, ". Rendered file: ", temporary_png)
    }
  }
}
