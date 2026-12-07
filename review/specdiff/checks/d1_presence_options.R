# D1/D10 check: presence counts under the part rule (current), the site rule, and site rule + EPM peat; threshold sweep (triage 2026-12-07). Run from repo root with Rscript --vanilla.
suppressMessages({library(sf); library(terra); library(dplyr)})
g <- "data/Natura2000_end2021_rev1_gpkg/Natura2000_end2021_rev1.gpkg"
sites <- st_read(g, "NaturaSite_polygon", quiet=TRUE)
hab <- st_read(g, "HABITATS", quiet=TRUE)
dom <- st_read("data/DMraisedbog.gpkg", "EU_domain", quiet=TRUE)
epm <- rast("output/pl0/epm_map_cat_250m.tif")
bio10 <- rast("output/predictors_global_5km_EUNorway_EPSG3035.tif")[["bio10"]]
hp <- hab |> filter(HABITATCODE %in% c("7110","7120"), DATAQUALITY=="G", is.na(REPRESENTATIVITY)|REPRESENTATIVITY!="D")
allparts <- sites |> semi_join(st_drop_geometry(hp), by="SITECODE") |> st_cast("POLYGON", warn=FALSE) |> st_make_valid()
allparts$part_km2 <- as.numeric(st_area(allparts))/1e6
site_area <- allparts |> st_drop_geometry() |> group_by(SITECODE) |> summarise(site_km2=sum(part_km2), n_parts=n())
parts <- allparts |> st_filter(dom) |> left_join(site_area, by="SITECODE")
cat("parts in domain:", nrow(parts), " sites:", n_distinct(parts$SITECODE), "
")
q11 <- st_read("data/EUNIS/Wetland_Plot.gpkg", "Wetland", quiet=TRUE) |> st_transform(3035) |> filter(HabitatCod=="Q11")

pt_cells <- function(p) unique(na.omit(cellFromXY(epm, st_coordinates(p))))
pos_cells <- function(polys) pt_cells(st_point_on_surface(st_geometry(polys)))
ctr_cells <- function(polys) { if (!nrow(polys)) return(integer(0)); unique(cells(epm, vect(polys))[, "cell"]) }
q11_cells <- function(polys) pt_cells(q11[polys, ])
summ <- function(label, cl) {
  cl <- unique(cl); m <- epm[cl][[1]]; b <- extract(bio10, xyFromCell(epm, cl))[[1]]
  q <- quantile(b, c(0,.5,1), na.rm=TRUE)
  data.frame(set=label, cells=length(cl), epm_nonpeat=sum(m==0,na.rm=T), epm_peat=sum(m==1,na.rm=T), epm_excl=sum(m==2,na.rm=T),
             bio10_min_med_max=sprintf("%.1f / %.1f / %.1f", q[1],q[2],q[3]))
}
rows <- list()
# Baseline: current code (part rule)
sm_p <- filter(parts, part_km2 < 1); lg_p <- filter(parts, part_km2 >= 1)
cat("BASELINE part rule: small parts", nrow(sm_p), "from", n_distinct(sm_p$SITECODE), "sites; Q11 points in large parts", nrow(q11[lg_p,]), "\n")
rows$b1 <- summ("baseline: small parts, 1 cell each", pos_cells(sm_p))
rows$b2 <- summ("baseline: Q11 in large parts", q11_cells(lg_p))
rows$b  <- summ("baseline TOTAL", c(pos_cells(sm_p), q11_cells(lg_p)))
# Option 1: site rule
sm_s <- filter(parts, site_km2 < 1); lg_s <- filter(parts, site_km2 >= 1)
cat("OPTION 1 site rule: small sites", n_distinct(sm_s$SITECODE), "(", nrow(sm_s), "parts ); large sites in domain", n_distinct(lg_s$SITECODE),
    "; with Q11", n_distinct(lg_s$SITECODE[lengths(st_intersects(lg_s, q11))>0]), "; Q11 points", nrow(q11[lg_s,]), "\n")
rows$o1a <- summ("opt1: small sites, 1 cell per part", pos_cells(sm_s))
rows$o1c <- summ("opt1: small sites, all centre cells", ctr_cells(sm_s))
rows$o1q <- summ("opt1: Q11 in large sites", q11_cells(lg_s))
rows$o1  <- summ("opt1 TOTAL (1 cell/part + Q11)", c(pos_cells(sm_s), q11_cells(lg_s)))
rows$o1x <- summ("opt1 TOTAL (centre cells + Q11)", c(ctr_cells(sm_s), q11_cells(lg_s)))
# Option 2: + EPM peat cells inside large sites
lg_ctr <- ctr_cells(lg_s); lg_peat <- lg_ctr[which(epm[lg_ctr][[1]]==1)]
nsites_peat <- sum(sapply(split(lg_s, lg_s$SITECODE), function(s) { c <- ctr_cells(s); any(epm[c][[1]]==1, na.rm=TRUE) }))
cat("OPTION 2: large sites with any EPM-peat cell:", nsites_peat, "of", n_distinct(lg_s$SITECODE), "; centre cells in large sites", length(lg_ctr), "\n")
rows$o2p <- summ("opt2: EPM-peat cells in large sites", lg_peat)
rows$o2  <- summ("opt2 TOTAL (opt1 1 cell/part + Q11 + EPM peat)", c(pos_cells(sm_s), q11_cells(lg_s), lg_peat))
# per-site cell distribution under opt2 EPM pinning
per_site <- sapply(split(lg_s, lg_s$SITECODE), function(s) { c <- ctr_cells(s); sum(epm[c][[1]]==1, na.rm=TRUE) })
cat("EPM-peat cells per large site:\n"); print(quantile(per_site, c(.25,.5,.75,.9,.99,1)))
cat("Share of opt2 EPM-peat cells in the top 10 sites:", round(sum(sort(per_site, TRUE)[1:10])/sum(per_site),2), "\n")
print(bind_rows(rows), row.names=FALSE)
cat("\n--- threshold sweep, site rule, all centre cells in small sites ---\n")
for (t in c(0.25, 0.5, 1)) {
  sm <- filter(parts, site_km2 < t); cl <- ctr_cells(sm); m <- epm[cl][[1]]
  cat(sprintf("t=%.2f: sites %d, cells %d, EPM non-peat %.0f%%\n", t, n_distinct(sm$SITECODE), length(cl), 100*mean(m==0, na.rm=TRUE)))
}
