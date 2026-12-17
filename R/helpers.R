# helper functions

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(sf)
  library(spdep)
})

# small utilities
ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE)
  invisible(path)
}

save_table <- function(x, path, digits = 4) {
  ensure_dir(dirname(path))
  x <- as.data.frame(x)
  num <- vapply(x, is.numeric, logical(1))
  x[num] <- lapply(x[num], round, digits = digits)
  utils::write.csv(x, path, row.names = FALSE)
  invisible(x)
}

save_plot <- function(p, path, width = 8, height = 5.5, dpi = 200) {
  ensure_dir(dirname(path))
  ggsave(path, p, width = width, height = height, dpi = dpi, bg = "white")
  invisible(path)
}

say <- function(...) cat("\n==== ", ..., " ====\n", sep = "")

theme_paper <- function(base_size = 11) {
  theme_minimal(base_size = base_size) +
    theme(panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold"),
          legend.position = "bottom")
}

to_num <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "-", "W", "NA", "n/a")] <- NA
  x <- gsub(",", ".", x, fixed = TRUE)
  x <- sub("\\.$", "", x)
  suppressWarnings(as.numeric(x))
}

std_name <- function(x) {
  x <- tolower(trimws(x))
  x <- gsub("\\s+", " ", x)
  tools::toTitleCase(x)
}

# Papua Island panel
# West Papua districts before the 2022 split
WEST_PAPUA_DISTRICTS <- c(
  "Fakfak", "Kaimana", "Kota Sorong", "Manokwari", "Manokwari Selatan",
  "Maybrat", "Pegunungan Arfak", "Raja Ampat", "Sorong", "Sorong Selatan",
  "Tambrauw", "Teluk Bintuni", "Teluk Wondama")

read_papua_island <- function(path = "data/raw/Data_Pulau_Papua.xlsx") {
  raw <- read_excel(path, sheet = "DATA", col_types = "text")
  names(raw) <- c(
    "district", "year", "poverty_pct", "food_security_index",
    "life_expectancy", "grdp_billion_idr", "hdi", "literacy_rate",
    "mean_years_schooling", "jhs_schools", "jhs_teachers",
    "education_spending", "health_facilities", "health_workers",
    "budget_realisation", "clean_water_pct", "no_pln_electricity_pct",
    "hard_to_reach_villages", "unemployment_rate", "lfpr",
    "health_complaints_pct", "sanitation_pct", "min_wage",
    "pop_density", "gini", "life_expectancy_uhh", "farmer_tot")

  df <- raw |>
    filter(!is.na(district), grepl("^[0-9]{4}$", trimws(year))) |>
    mutate(district = std_name(district),
           year = as.integer(year)) |>
    mutate(across(-c(district, year), to_num))

  df <- df |>
    mutate(
      # data entry fixes
      sanitation_pct = ifelse(district == "Mappi" & year == 2023 &
                                sanitation_pct > 100, sanitation_pct / 100,
                              sanitation_pct),
      life_expectancy_uhh = ifelse(district == "Mamberamo Tengah" &
                                     year == 2021 & life_expectancy_uhh > 300,
                                   68.4, life_expectancy_uhh)
    )

  coords <- read_excel(path, sheet = "longlat") |>
    rename(district = 1, lon = 2, lat = 3) |>
    mutate(district = std_name(district))

  df |>
    left_join(coords, by = "district") |>
    mutate(province_2017 = ifelse(district %in% WEST_PAPUA_DISTRICTS,
                                  "Papua Barat", "Papua")) |>
    relocate(district, province_2017, year, lon, lat) |>
    arrange(district, year)
}

district_coords <- function(panel) {
  panel |> distinct(district, lon, lat) |> arrange(district)
}

# spatial weights
to_utm <- function(lon, lat) {
  pts <- st_as_sf(data.frame(lon = lon, lat = lat), coords = c("lon", "lat"),
                  crs = 4326)
  st_coordinates(st_transform(pts, 32753))
}

make_weights <- function(lon, lat, type = c("queen", "knn", "distance"),
                         k = 3, dist_km = 170, polygons = NULL,
                         queen_max_km = 300, style = "W") {
  type <- match.arg(type)
  xy <- to_utm(lon, lat)
  nb <- switch(
    type,
    # no polygons: Delaunay links <= queen_max_km
    queen = if (!is.null(polygons)) {
      poly2nb(polygons, queen = TRUE)
    } else {
      queen_proxy(xy, max_km = queen_max_km)
    },
    knn = knn2nb(knearneigh(xy, k = k)),
    distance = dnearneigh(xy, 0, dist_km * 1000)
  )
  nb2listw(nb, style = style, zero.policy = TRUE)
}

queen_proxy <- function(xy, max_km = 300) {
  nb <- suppressWarnings(tri2nb(xy))
  d <- nbdists(nb, xy)
  for (i in seq_along(nb)) {
    keep <- d[[i]] / 1000 <= max_km
    if (!any(keep)) keep <- d[[i]] == min(d[[i]])
    nb[[i]] <- nb[[i]][keep]
  }
  make.sym.nb(nb)
}

min_connect_km <- function(lon, lat) {
  xy <- to_utm(lon, lat)
  d <- as.matrix(dist(xy)) / 1000
  diag(d) <- Inf
  max(apply(d, 1, min))
}

moran_row <- function(x, listw, label = "") {
  m <- moran.test(x, listw, zero.policy = TRUE, randomisation = TRUE)
  data.frame(variable = label,
             moran_I = unname(m$estimate[1]),
             expected = unname(m$estimate[2]),
             z = unname(m$statistic),
             p_value = m$p.value)
}

# geographically weighted kernels
gw_kernel <- function(d, h, kernel = c("gaussian", "bisquare", "tricube",
                                       "exponential")) {
  kernel <- match.arg(kernel)
  switch(kernel,
         gaussian    = exp(-0.5 * (d / h)^2),
         exponential = exp(-d / h),
         bisquare    = ifelse(d < h, (1 - (d / h)^2)^2, 0),
         tricube     = ifelse(d < h, (1 - (d / h)^3)^3, 0))
}

# simple point maps
point_map <- function(df, value, title = NULL, label = FALSE,
                      palette = "viridis", discrete = FALSE) {
  p <- ggplot(df, aes(lon, lat, colour = .data[[value]])) +
    geom_point(size = 4) +
    coord_quickmap() +
    labs(x = "Longitude", y = "Latitude", colour = NULL, title = title) +
    theme_paper()
  if (discrete) {
    n_lev <- length(unique(df[[value]]))
    p <- if (n_lev <= 8) p + scale_colour_brewer(palette = "Set2") else
      p + scale_colour_manual(values = scales::hue_pal()(n_lev))
  } else {
    p <- p + scale_colour_viridis_c(option = "D")
  }
  if (label) p <- p + geom_text(aes(label = district), size = 2.4,
                                vjust = -1.1, colour = "grey30")
  p
}
