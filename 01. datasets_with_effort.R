#####2015-2025 data#####

##library##
library(dplyr)
library(lubridate)
library(sf)
library(terra)

beavers_AB <- read.csv(here("beavers_AB.csv"))

#######################1) data restriction##########################
inat_filtered <- beavers_AB |>
  mutate(observed =mdy(observed_on)) |>
  filter(observed >= ymd("2015-01-01"),
         observed <= ymd("2025-12-31"))

##100m buffer and controlling for same day observations##

##convert observations to spatial points##
inat_sf <- st_as_sf(
  inat_filtered,
  coords = c("longitude", "latitude"),
  crs = 4326,
  remove = FALSE
)

##project to metres##
inat_sf <- st_transform(inat_sf, 26912)

##thin observations to at least 100 m apart##
points <- st_geometry(inat_sf)

keep <- rep(FALSE, nrow(inat_sf))
selected <- integer(0)

for (i in seq_len(nrow(inat_sf))) {
  if (length(selected) == 0 ||
      all(as.numeric(st_distance(points[i], points[selected])) >= 100)) {
    keep[i] <- TRUE
    selected <- c(selected, i)
  }
}

inat_thinned <- inat_sf[keep, ]


##removing observations not in inat_thinned##
beavers_RSF <- read.csv(here("beaver_RSF_covariates (1).csv"))

beavers_RSF_filtered <- beavers_RSF |>
  filter(
    used == 0 | id %in% inat_thinned$id
  )

#######################2) extracting rasters##########################

effort_rasters <- list(
  effort1 = rast("ab_inat_mammal_effort_sigma1km_epsg3400.tif"),
  effort2 = rast("ab_inat_mammal_effort_sigma2km_epsg3400.tif"),
  effort5 = rast("ab_inat_mammal_effort_sigma5km_epsg3400.tif"),
  effort10 = rast("ab_inat_mammal_effort_sigma10km_epsg3400.tif")
)
##reprojecting used and available points##
points <- vect(
  beavers_RSF_filtered,
  geom = c("lon", "lat"),
  crs = "EPSG:4326"
)

points_3400 <- project(points, "EPSG:3400")

##extracting all three raster values##
beavers_effort <- beavers_RSF_filtered

for (nm in names(effort_rasters)) {
  
  extracted <- extract(
    effort_rasters[[nm]],
    points_3400
  )
  
  beavers_effort[[nm]] <- extracted[, 2]
}

##epsilon and log-transform##
get_epsilon <- function(r) {
  
  min_nonzero <- global(
    r,
    fun = function(x) {
      x <- x[is.finite(x) & x > 0]
      
      if (length(x) == 0) {
        NA_real_
      } else {
        min(x)
      }
    }
  )[1, 1]
  
  if (is.na(min_nonzero)) {
    stop("Raster contains no non-zero values.")
  }
  
  min_nonzero / 2
}

epsilons <- lapply(effort_rasters, get_epsilon)

epsilons

for (nm in names(effort_rasters)) {
  
  beavers_effort[[paste0(nm, "_log")]] <-
    log(beavers_effort[[nm]] + epsilons[[nm]])
}

##standardized##
for (nm in names(effort_rasters)) {
  
  log_var <- paste0(nm, "_log")
  z_var <- paste0(nm, "_z")
  
  effort_mean <- mean(beavers_effort[[log_var]], na.rm = TRUE)
  effort_sd <- sd(beavers_effort[[log_var]], na.rm = TRUE)
  
  beavers_effort[[z_var]] <-
    (beavers_effort[[log_var]] - effort_mean) / effort_sd
}

##making sure there are o missing effort values##
colSums(is.na(beavers_effort[
  c("effort1", "effort2", "effort5", "effort10")
]))

#######this is the final dataset for model building#####
dat <- beavers_effort

