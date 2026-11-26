## moran's I test for spatial autocorrelation##

set.seed(6)

sample_dat <- used_available_covariates |>
  slice_sample(n = 10000)

m_sample <- glm(
  used ~ dist_fen + dist_bog + dist_swamp + dist_marsh +
    dist_water + dist_deciduous + dist_coniferous +
    dist_developed + dist_roads + dist_water * dist_deciduous +
    Broad_region,
  family = binomial,
  data = sample_dat
)
simulationOutput <- simulateResiduals(
  m_sample,
  n = 250
)

dist_matrix <- distm(
  cbind(used_available_covariates$lon, used_available_covariates$lat),
  fun = distHaversine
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
  x = used_available_covariates$lon,
  y = used_available_covariates$lat,
  distMat = dist_matrix
)
