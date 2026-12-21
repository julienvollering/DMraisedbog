# Collate the Statsforvalteren mire-restoration register (exploratory) ####

# PURPOSE: Binds the paged GeoJSON downloads of the public restoration view layers
# (kart.statsforvalteren.no, snapshot 2026-12-21; see notebook.md 2026-11-19 and 2026-12-21)
# into one GeoPackage in EPSG:25833. Data used with Statsforvalteren's permission (JV).

library(sf)
library(dplyr)
library(purrr)

dir_raw <- "data/Statsforvalteren/myrrestaurering_20261221"
gpkg <- "data/Statsforvalteren/myrrestaurering_20261221.gpkg"
layers <- c(
  "prosjekt", "demninger", "grofter", "brytningsdeminger", "torvuttak",
  "reprofilering", "senkatjern", "grofteegenskaper"
)

if (file.exists(gpkg)) file.remove(gpkg)
for (l in layers) {
  pages <- list.files(dir_raw, paste0("^", l, "_\\d{3}\\.geojson$"), full.names = TRUE)
  # Attribute types differ between pages (a date column is numeric on some, text on
  # others), so bind as text and leave typing to the reader.
  x <- map(pages, ~ st_read(.x, quiet = TRUE) |> mutate(across(!geometry, as.character))) |>
    bind_rows()
  # ArcGIS writes outSR coordinates but GeoJSON readers assume WGS84: check the range
  # before trusting the declared CRS.
  bb <- st_bbox(x)
  if (bb["xmax"] > 1000) st_crs(x) <- 25833 else x <- st_transform(x, 25833)
  stopifnot(!anyDuplicated(x$objectid))
  x$objectid <- as.integer(x$objectid)
  st_write(x, gpkg, layer = l, quiet = TRUE)
  cat(l, nrow(x), "features\n")
}

# sessionInfo ####
sessionInfo()
