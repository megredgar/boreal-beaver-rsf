##adding ecoregion

library(sf)
library(dplyr)
library(here)
library(terra)



##1. Loading shapefile
ecozones <- st_read(here("Ecozones", "ecozones.shp"))
ecozones_clean <- ecozones |>
  select(ECOZONE, ZONE_NAME)

##2 matching crs
points_sf <- st_as_sf(dat, coords = c("lon", "lat"), crs = 4326, remove = FALSE)

# 3. Ensure both layers are in the same crs
if (st_crs(points_sf) != st_crs(ecozones_clean)) {
  points_sf <- st_transform(points_sf, st_crs(ecozones_clean))
}

# 4. Perform the spatial join
joined_points <- st_join(points_sf, ecozones_clean, join = st_intersects)

# 5. Convert back to a regular data frame for your GLM
dat <- as.data.frame(joined_points) %>% select(-geometry)

# 6. Explicitly tell R it's a categorical factor variable
dat$ZONE_NAME <- as.factor(dat$ZONE_NAME)







