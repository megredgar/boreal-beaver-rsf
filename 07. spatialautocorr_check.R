## moran's I test for spatial autocorrelation##

set.seed(6)

sample_dat <- dat_test

sample_dat <- sample_dat |>
  slice_sample(n = )


m_sample <- glmmTMB(used ~ dist_fen_z + dist_bog_z + dist_swamp_z + dist_marsh_z + dist_water_z +
                       dist_deciduous_z + dist_coniferous_z + dist_developed_z + dist_roads_z + dist_deciduous_z*dist_water_z
                     + ZONE_NAME + effort1_log + (1 | block),
                     family = binomial, data = sample_dat)

simulationOutput <- simulateResiduals(
  GLM6,
  n = 250
)


tiff(
  "DHARMa_spatial_residuals.tiff",
  width = 8,
  height = 6,
  units = "in",
  res = 600,
  compression = "lzw"
)

testSpatialAutocorrelation(
  simulationOutput,
  x = dat_test$lon,
  y = dat_test$lat,
)

####testing to see if this works####
library(DHARMa)

simulationOutput <- simulateResiduals(
  fittedModel = GLM6,
  n = 1000
)

model_data <- model.frame(GLM6)

idx <- match(
  rownames(model_data),
  rownames(dat_test)
)

stopifnot(!anyNA(idx))

model_coords <- dat_test[idx, c("lon", "lat")]

stopifnot(
  nrow(model_coords) == length(simulationOutput$scaledResiduals)
)

library(sf)
library(spdep)

# Convert coordinates to spatial points
coords_sf <- st_as_sf(
  model_coords,
  coords = c("lon", "lat"),
  crs = 4326
)

# Project to metres
coords_projected <- st_transform(coords_sf, 26912)

coords_matrix <- st_coordinates(coords_projected)

# Identify 8 nearest neighbours
knn <- knearneigh(coords_matrix, k = 12)

# Create neighbour list
neighbours <- knn2nb(knn)

# Create spatial weights
list_weights <- nb2listw(
  neighbours,
  style = "W",
  zero.policy = TRUE
)

moran_result <- moran.test(
  simulationOutput$scaledResiduals,
  list_weights,
  zero.policy = TRUE
)

moran_result
