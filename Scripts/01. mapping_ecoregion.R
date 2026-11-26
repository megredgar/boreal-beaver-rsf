##adding ecoregion

library(sf)
library(dplyr)
library(here)
library(terra)


used_available_covariates <- read.csv(here("covariates", "beaver_RSF_covariates.csv"))

covs <- c("dist_wetland","dist_water","dist_fen", "dist_bog", "dist_marsh",
          "dist_swamp", "dist_deciduous","dist_coniferous","dist_developed", "dist_roads")

used_available_covariates[covs] <- lapply(used_available_covariates[covs], log1p)
sc <- lapply(used_available_covariates[covs], \(x) c(mean = mean(x), sd = sd(x)))
used_available_covariates[covs] <- lapply(covs, \(v) (used_available_covariates[[v]] - sc[[v]][["mean"]]) / sc[[v]]["sd"])
saveRDS(sc, "scaling.rds")

##1. Loading shapefile
ecozones <- st_read(here("Ecozones", "ecozones.shp"))
ecozones_clean <- ecozones |>
  select(ECOZONE, ZONE_NAME)

##2 matching crs
points_sf <- st_as_sf(used_available_covariates, coords = c("lon", "lat"), crs = 4326, remove = FALSE)

# 3. Ensure both layers are in the same crs
if (st_crs(points_sf) != st_crs(ecozones_clean)) {
  points_sf <- st_transform(points_sf, st_crs(ecozones_clean))
}

# 4. Perform the spatial join
joined_points <- st_join(points_sf, ecozones_clean, join = st_intersects)

# 5. Convert back to a regular data frame for your GLM
used_available_covariates <- as.data.frame(joined_points) %>% select(-geometry)

# 6. Explicitly tell R it's a categorical factor variable
used_available_covariates$ZONE_NAME <- as.factor(used_available_covariates$ZONE_NAME)






