# =============================================================================
# Alberta iNaturalist mammal sampling-effort surface (target group, beaver excluded)
# For Nicole's beaver RSF (megredgar/boreal-beaver-rsf)
#
# Output: kernel-smoothed iNat mammal effort (unique observer-days per km2) on a
# 1 km grid in EPSG:3400, at a few kernel bandwidths, plus the cleaned
# background points. Intended use: a log-effort covariate in the RSF GLMM
# (see the bottom of this script), 
# =============================================================================

library(rgbif)
library(dplyr)
library(sf)
library(terra)
library(canadamaps)

# ---- Settings ---------------------------------------------------------------
# Match these to the filters applied to Nicole's beaver (used) points.
# 2015-2025 brackets the 2020 land cover (NALCMS 2020 / SCANFI); the beaver
# points must be filtered to the same window.
YEAR_MIN   <- 2015
YEAR_MAX   <- 2025
MAX_UNCERT <- 1000                 # m; same coordinate-uncertainty cutoff as the beaver data
RES_M      <- 1000                 # grid resolution (m)
SIGMAS_M   <- c(2000, 5000, 10000) # Gaussian kernel SDs to compare (m)
CRS_AB     <- "EPSG:3400"          # Alberta 10-TM (Forest)
INAT_RG    <- "50c9509d-22c7-4a22-a47d-8c48425ef4a7"  # iNaturalist research-grade on GBIF
RAW_RDS    <- "bg_raw_alberta_mammals.rds"
KEY_TXT    <- "gbif_download_key.txt"

# GBIF credentials go in ~/.Renviron, NOT in this script (or the repo):
#   GBIF_USER=...
#   GBIF_PWD=...
#   GBIF_EMAIL=...
# usethis::edit_r_environ(), save, restart R. rgbif reads them automatically.

# ---- 1. Download (once) -----------------------------------------------------
# The existing bg_raw_alberta_mammals.rds is already 2015-2025, so it's reused.
# Run this once so the citation step finds its download key:
#   writeLines("0008681-261203113834103", KEY_TXT)
if (!file.exists(RAW_RDS)) {
  mammal_key <- name_backbone("Mammalia")$usageKey
  beaver_key <- name_backbone("Castor canadensis")$usageKey
  
  dl_key <- occ_download(
    pred("datasetKey", INAT_RG),
    pred("taxonKey", mammal_key),
    pred_not(pred("taxonKey", beaver_key)),
    pred("country", "CA"),
    pred("stateProvince", "Alberta"),
    pred("hasCoordinate", TRUE),
    pred("hasGeospatialIssue", FALSE),
    pred_gte("year", YEAR_MIN),
    pred_lte("year", YEAR_MAX),
    format = "SIMPLE_CSV"
  )
  occ_download_wait(dl_key)
  bg_raw <- occ_download_get(dl_key, overwrite = TRUE) |> occ_download_import()
  saveRDS(bg_raw, RAW_RDS)
  writeLines(as.character(dl_key), KEY_TXT)
}
bg_raw <- readRDS(RAW_RDS)

# Citation + DOI for the write-up (GBIF requires citing the download DOI)
if (file.exists(KEY_TXT)) print(gbif_citation(readLines(KEY_TXT)[1]))

# ---- 2. Clean (same rules as the beaver points) -----------------------------
bg_clean <- bg_raw |>
  mutate(across(c(decimalLatitude, decimalLongitude, coordinateUncertaintyInMeters),
                as.numeric)) |>
  filter(
    is.na(occurrenceStatus) | toupper(trimws(occurrenceStatus)) != "ABSENT",
    !is.na(decimalLatitude), !is.na(decimalLongitude),
    decimalLatitude != 0, decimalLongitude != 0,
    is.na(coordinateUncertaintyInMeters) | coordinateUncertaintyInMeters <= MAX_UNCERT
  ) |>
  mutate(
    gbif_id  = as.character(gbifID),
    obs_date = substr(as.character(eventDate), 1, 10),
    obs_date = coalesce(obs_date, paste0("nodate_", gbif_id)),
    observer = coalesce(na_if(trimws(recordedBy), ""), paste0("noobs_", gbif_id))
  )
# No exact-coordinate distinct() here: repeat visits to the same spot ARE effort.
# Duplicates are handled in step 4 by collapsing to observer-days per cell.

# ---- 3. Alberta boundary, project, clip -------------------------------------
ab_proj <- get_provinces(census_divisions[census_divisions$prname == "Alberta", ]) |>
  st_as_sf() |>
  vect() |>
  project(CRS_AB)

bg_proj <- vect(bg_clean, geom = c("decimalLongitude", "decimalLatitude"),
                crs = "EPSG:4326") |>
  project(CRS_AB)
bg_proj <- bg_proj[is.related(bg_proj, ab_proj, "intersects"), ]

# ---- 4. Effort unit = unique observer-days per 1 km cell --------------------
# Stops one prolific user (e.g. 300 photos of the same bison herd) from looking
# like 300 units of effort.
r_template   <- rast(ext(ab_proj), resolution = RES_M, crs = CRS_AB)
bg_proj$cell <- cellFromXY(r_template, crds(bg_proj))

od <- as.data.frame(bg_proj) |>
  filter(!is.na(cell)) |>
  distinct(observer, obs_date, cell)

r_count <- rast(r_template, vals = 0)
n_cell  <- dplyr::count(od, cell)
r_count[n_cell$cell] <- n_cell$n

# Diagnostics: how concentrated is effort among observers?
cat("Records:", nrow(bg_proj),
    "| Observer-days:", nrow(od),
    "| Observers:", n_distinct(od$observer), "\n")
od |>
  dplyr::count(observer, sort = TRUE, name = "observer_days") |>
  mutate(share = round(observer_days / sum(observer_days), 3)) |>
  head(10) |>
  print()

# ---- 5. Edge-corrected Gaussian smoothing ----------------------------------
# Dividing by the smoothed Alberta mask stops cells near the BC/SK/MT/NWT
# borders (Banff, Jasper, Waterton, Lloydminster) from being diluted by the
# zero-effort area outside the province.
ab_mask <- rasterize(ab_proj, r_template, field = 1, background = 0)

smooth_effort <- function(sigma_m) {
  w   <- focalMat(r_template, d = sigma_m, type = "Gauss")  # SD = sigma_m, reach = 3 * SD
  num <- focal(r_count * ab_mask, w = w, fun = "sum", na.rm = TRUE)
  den <- focal(ab_mask,           w = w, fun = "sum", na.rm = TRUE)
  out <- mask(num / den, ab_proj) / (RES_M / 1000)^2        # observer-days per km2
  names(out) <- "effort"
  out
}

for (s in SIGMAS_M) {
  writeRaster(smooth_effort(s),
              sprintf("ab_inat_mammal_effort_sigma%dkm_epsg3400.tif", s / 1000),
              overwrite = TRUE)
}

# Quick visual check (log scale so Edmonton/Calgary don't wash out the map)
eff5 <- rast("ab_inat_mammal_effort_sigma5km_epsg3400.tif")
plot(log10(eff5 + 1e-3),
     main = "iNat mammal effort, observer-days/km2 (log10, 5 km SD kernel)")
lines(ab_proj)

writeVector(bg_proj, "ab_inat_mammal_bg_points_epsg3400.gpkg", overwrite = TRUE)
getwd()
# =============================================================================
# For Nicole: using the surface in the RSF
# -----------------------------------------------------------------------------
# 1. Extract at every used AND unobserved point (like the other covariates),
#    or upload the .tif to GEE as an asset and extract alongside the rest:
#      eff <- rast("ab_inat_mammal_effort_sigma5km_epsg3400.tif")
#      pv  <- project(vect(pts, geom = c("lon", "lat"), crs = "EPSG:4326"), crs(eff))
#      pts$effort <- extract(eff, pv)[, 2]
#
# 2. Log-transform with a small floor (cells > ~3 SD from any record are 0),
#    then standardize with the training mean/SD like the other covariates:
#      v   <- values(eff, na.rm = TRUE)
#      eps <- min(v[v > 0]) / 2
#      pts$log_effort <- log(pts$effort + eps)
#
# 3. Add it as a fixed effect:
#      used ~ <habitat covariates> + log_effort + ecozone + (1 | block)
#    First check |r| against dist_developed and dist_roads. Then compare by AIC:
#    the three bandwidths, and effort vs. the distance proxies as the bias term.
#
# 4. Predict with log_effort held at ONE constant everywhere (e.g. 0 = training
#    mean on the standardized scale). For a relative-use map this only rescales
#    the surface, so what's left is the habitat signal. Use the same constant
#    for the EINP validation predictions.
# =============================================================================
