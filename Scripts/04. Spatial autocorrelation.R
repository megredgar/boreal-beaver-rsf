## moran's I test for spatial autocorrelation##

set.seed(6)

sample_dat <- used_available_covariates |>
  slice_sample(n = 5000)

m_sample <- glmmTMB(
  used ~ dist_fen + dist_bog + dist_swamp + dist_marsh +
    dist_water + dist_deciduous + dist_coniferous +
    dist_developed + dist_roads + (1|id),
  family = binomial,
  data = sample_dat
)
simulationOutput <- simulateResiduals(
  m_sample,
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
  x = sample_dat$lon,
  y = sample_dat$lat,
)
