# Collate the mire-restoration and protected-area registers ####

# PURPOSE: Downloads a dated snapshot of two live registers and collates each into one
# GeoPackage in EPSG:25833, for pl2_restorationProtection.R:
#  - Statsforvalteren's mire-restoration register (public view layers behind the dashboard
#    "Myrrestaurering Innsyn Offentlig"): restoration projects and the actions mapped under
#    them. Used with Statsforvalteren's permission; the layers carry no licence (notebook
#    2026-11-19).
#  - Miljødirektoratet's protected areas (naturvernområder, Naturbase; NLOD 2.0), current
#    and proposed.
#
# REPORTED IN: Methods, "Restoration and protection of the mapped raised bogs"; S10 Table, through
# pl2_restorationProtection.R. History: plan_restorationProtection.md.
#
# Snapshot. RESTORATION_SNAPSHOT (R/config.R) names the date. The raw pages go to a folder
# named after it, and the download is skipped if that folder exists, so a rerun reproduces
# the same data without the network and a new date fetches a new snapshot. A download is
# written to a ".partial" folder and renamed only when every page has arrived, so an
# interrupted download is never mistaken for a snapshot.
#
# The registers are ArcGIS REST services that return at most 1,000 (Statsforvalteren) or
# 2,000 (Miljødirektoratet) features per request; pages are fetched in object-id order
# with resultOffset, as GeoJSON in EPSG:25833 (outSR), and checked against the layer's
# own feature count.

library(sf)
library(dplyr)
library(purrr)
library(httr2)

source("R/config.R")

SF_BASE <- "https://kart.statsforvalteren.no/server/rest/services/Hosted"
MD_BASE <- "https://kart.miljodirektoratet.no/arcgis/rest/services/vern/MapServer"

# Layers kept, by the name they get in the GeoPackage. Of the point service's layers, 8
# (ditch properties) and 9 (lowered tarns) are not restoration actions in the sense used
# here and are not downloaded.
RESTORATION_LAYERS <- c(
  prosjekt = paste0(SF_BASE, "/Myrrestaurering_punkt_visningslag_offentlig/FeatureServer/4"),
  demninger = paste0(SF_BASE, "/Myrrestaurering_punkt_visningslag_offentlig/FeatureServer/10"),
  grofter = paste0(SF_BASE, "/Myrrestaurering_linje_og_flate_visning/FeatureServer/13"),
  reprofilering = paste0(SF_BASE, "/Myrrestaurering_linje_og_flate_visning/FeatureServer/14"),
  brytningsdeminger = paste0(SF_BASE, "/Myrrestaurering_linje_og_flate_visning/FeatureServer/15"),
  torvuttak = paste0(SF_BASE, "/Myrrestaurering_linje_og_flate_visning/FeatureServer/19")
)
PROTECTION_LAYERS <- c(
  naturvern_omrade = paste0(MD_BASE, "/0"),
  foreslatt_naturvern_omrade = paste0(MD_BASE, "/4")
)

# Polygon layers with detailed boundaries come in smaller pages, which keeps each
# response well under the services' size limits.
PAGE_SIZE <- c(restoration = 1000L, protection = 500L)

SNAPSHOTS <- list(
  restoration = list(
    dir = file.path("data/Statsforvalteren", paste0("myrrestaurering_", RESTORATION_SNAPSHOT)),
    gpkg = file.path("data/Statsforvalteren", paste0("myrrestaurering_", RESTORATION_SNAPSHOT, ".gpkg")),
    layers = RESTORATION_LAYERS
  ),
  protection = list(
    dir = file.path("data/Miljodirektoratet", paste0("naturvern_", RESTORATION_SNAPSHOT)),
    gpkg = file.path("data/Miljodirektoratet", paste0("naturvern_", RESTORATION_SNAPSHOT, ".gpkg")),
    layers = PROTECTION_LAYERS
  )
)

record_settings(
  "R/pl0_collateRestorationProtection.R",
  RESTORATION_SNAPSHOT = RESTORATION_SNAPSHOT,
  restoration_layers = names(RESTORATION_LAYERS),
  protection_layers = names(PROTECTION_LAYERS)
)

## Download ####

arcgis_get <- function(url, ...) {
  request(url) |>
    req_url_query(...) |>
    req_retry(max_tries = 5) |>
    req_timeout(300) |>
    req_perform()
}

# All features of one layer, page by page, as files <name>_000.geojson, _001, ...
download_layer <- function(url, name, dir, page_size) {
  meta <- arcgis_get(url, f = "json") |> resp_body_json()
  oid <- keep(meta$fields, ~ .x$type == "esriFieldTypeOID")[[1]]$name
  n <- arcgis_get(paste0(url, "/query"), where = "1=1", returnCountOnly = "true", f = "json") |>
    resp_body_json() |>
    pluck("count")
  offsets <- seq(0L, max(n - 1L, 0L), by = page_size)
  for (i in seq_along(offsets)) {
    resp <- arcgis_get(
      paste0(url, "/query"),
      where = "1=1", outFields = "*", outSR = 25833, orderByFields = oid,
      resultOffset = offsets[i], resultRecordCount = page_size, f = "geojson"
    )
    writeBin(resp_body_raw(resp), file.path(dir, sprintf("%s_%03d.geojson", name, i - 1L)))
  }
  tibble(layer = name, url = url, features_reported = n, pages = length(offsets))
}

for (s in names(SNAPSHOTS)) {
  snap <- SNAPSHOTS[[s]]
  if (dir.exists(snap$dir)) {
    cat("Snapshot", snap$dir, "exists: not downloaded again\n")
    next
  }
  partial <- paste0(snap$dir, ".partial")
  unlink(partial, recursive = TRUE)
  dir.create(partial, recursive = TRUE)
  log <- imap(snap$layers, ~ download_layer(.x, .y, partial, PAGE_SIZE[[s]])) |>
    list_rbind() |>
    mutate(downloaded = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
  write.csv(log, file.path(partial, "download_log.csv"), row.names = FALSE)
  file.rename(partial, snap$dir)
  cat("Downloaded", snap$dir, "\n")
}

## Collate ####

# Attribute types differ between pages (a date is numeric on one page and text on the
# next), so every attribute is bound as text; pl2_restorationProtection.R types the few it
# uses. A feature with empty geometry cannot be placed and is dropped here, and counted.
read_layer <- function(dir, name) {
  pages <- list.files(dir, paste0("^", name, "_\\d{3}\\.geojson$"), full.names = TRUE)
  stopifnot(length(pages) > 0)
  x <- pages |>
    map(~ st_read(.x, quiet = TRUE) |> mutate(across(!geometry, as.character))) |>
    bind_rows()
  # The services write outSR coordinates, but a GeoJSON reader assumes WGS84 unless the
  # file declares otherwise (Miljødirektoratet's does, Statsforvalteren's does not), so
  # the coordinate range decides.
  if (st_bbox(x)[["xmax"]] > 1000) {
    x <- st_set_crs(x, 25833)
  } else {
    x <- st_transform(x, 25833)
  }
  x
}

counts <- list()
for (s in names(SNAPSHOTS)) {
  snap <- SNAPSHOTS[[s]]
  log_file <- file.path(snap$dir, "download_log.csv")
  reported <- if (file.exists(log_file)) read.csv(log_file) else NULL
  if (file.exists(snap$gpkg)) file.remove(snap$gpkg)
  for (l in names(snap$layers)) {
    x <- read_layer(snap$dir, l)
    # Feature ids are the services' object ids: a page overlap or a repeated page would
    # duplicate them.
    oid <- intersect(c("objectid", "OBJECTID"), names(x))[1]
    stopifnot(!anyDuplicated(x[[oid]]))
    if (!is.null(reported)) {
      stopifnot(nrow(x) == reported$features_reported[reported$layer == l])
    }
    empty <- st_is_empty(x)
    x <- x[!empty, ]
    if (s == "protection") x <- st_make_valid(x)
    st_write(x, snap$gpkg, layer = l, quiet = TRUE)
    counts[[l]] <- tibble(
      register = s, layer = l, features = nrow(x) + sum(empty),
      empty_geometry_dropped = sum(empty), written = nrow(x)
    )
  }
}
counts <- list_rbind(counts)
print(as.data.frame(counts), row.names = FALSE)

# sessionInfo ####
sessionInfo()
