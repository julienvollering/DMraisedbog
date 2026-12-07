# D1 check: habitat mix and EPM peat class inside presence-eligible Natura polygons (triage 2026-12-07). Run from repo root with Rscript --vanilla.
suppressMessages({library(sf); library(terra); library(dplyr)})
g <- "data/Natura2000_end2021_rev1_gpkg/Natura2000_end2021_rev1.gpkg"
sites <- st_read(g, "NaturaSite_polygon", quiet=TRUE)
hab <- st_read(g, "HABITATS", quiet=TRUE)
dom <- st_read("data/DMraisedbog.gpkg", "EU_domain", quiet=TRUE)
hp <- hab |> filter(HABITATCODE %in% c("7110","7120"), DATAQUALITY=="G", is.na(REPRESENTATIVITY)|REPRESENTATIVITY!="D")
sp <- sites |> semi_join(hp, by="SITECODE") |> st_cast("POLYGON", warn=FALSE) |> st_make_valid() |> st_filter(dom)
sp$area_km2 <- as.numeric(st_area(sp))/1e6
small <- filter(sp, area_km2<1)
cat("small parts:", nrow(small), " sites:", n_distinct(small$SITECODE), "\n")
print(summary(small$area_km2))
# reported cover of bog vs site area (site-level, all parts)
site_area <- sites |> filter(SITECODE %in% small$SITECODE) |> mutate(a=as.numeric(st_area(geom))/1e4) |> st_drop_geometry() |> select(SITECODE, a)
bogcov <- hp |> filter(SITECODE %in% small$SITECODE) |> group_by(SITECODE) |> summarise(bog_ha=sum(COVER_HA,na.rm=TRUE))
x <- left_join(site_area, bogcov, by="SITECODE") |> mutate(share=pmin(bog_ha/a,1.5))
cat("Reported 7110/7120 COVER_HA / site area:\n"); print(quantile(x$share, c(.1,.25,.5,.75,.9), na.rm=TRUE))
# co-listed habitats
oth <- hab |> filter(SITECODE %in% small$SITECODE, !HABITATCODE %in% c("7110","7120"))
cat("Sites with other habitats listed:", n_distinct(oth$SITECODE), "\n")
oth$grp <- substr(oth$HABITATCODE,1,1)
print(oth |> count(grp, sort=TRUE))
cat("Most common co-listed codes:\n"); print(head(count(oth, HABITATCODE, sort=TRUE), 15))
# EPM map_cat of cells whose centre falls in the small polygons
epm <- rast("output/pl0/epm_map_cat_250m.tif")
print(levels(epm)); 
v <- terra::extract(epm, vect(small), ID=FALSE, touches=FALSE)
cat("EPM categories of cell centres in small polygons:\n"); print(table(v[[1]], useNA="ifany"))
pt <- terra::extract(epm, vect(st_point_on_surface(small)), ID=FALSE)
cat("EPM at point_on_surface (current presence cell):\n"); print(table(pt[[1]], useNA="ifany"))
cat("Whole-site area (km2) of the 147 sites behind the small parts:\n"); print(quantile(x$a/100, c(.1,.25,.5,.75,.9,1)))
cat("Small parts belonging to sites >= 1 km2 in total:", sum(small$SITECODE %in% x$SITECODE[x$a/100>=1]), "\n")
