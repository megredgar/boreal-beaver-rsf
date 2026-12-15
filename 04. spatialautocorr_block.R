# =============================================================================
# 03b. Spatial autocorrelation: diagnose first, then (maybe) a block random effect
# boreal-beaver-rsf
# levels are spatial blocks (grid cells).
# =============================================================================

library(dplyr)
library(sf)
library(glmmTMB)
library(DHARMa)
library(ncf)  # correlogram
library(here)


# ---- 0. Covariates: log-transform then scale (as stated in the Methods) -------
# Check that this isn't already done upstream; don't do it twice.
covs <- c("dist_fen", "dist_bog", "dist_swamp", "dist_marsh", "dist_water",
          "dist_deciduous", "dist_coniferous", "dist_developed", "dist_roads", "dist_wetland")

dat <- dat |>
  filter(if_all(all_of(covs), ~ !is.na(.x))) |>          # same rows in EVERY model,
  mutate(across(all_of(covs), ~ log(.x + 1),               # or the AIC values can't be compared
                .names = "{.col}_log")) |>
  mutate(across(ends_with("_log"), ~ as.numeric(scale(.x)),
                .names = "{sub('_log', '_z', .col)}"))

# Keep the training means/SDs (attr(scale(...)) values) to apply to the
# prediction rasters and the EINP validation points.

# ---- 1. Is the autocorrelation big enough to matter? ---------------------------
# Moran's I = 0.004 on n = 10,000 is "significant" only because n is huge.
# Check how residual autocorrelation changes with distance before changing the model.

m0 <- glm(used ~ dist_fen_z + dist_bog_z + dist_swamp_z + dist_marsh_z +
            dist_water_z * dist_deciduous_z + dist_coniferous_z +
            dist_developed_z + dist_roads_z + ZONE_NAME,
          family = binomial, data = dat)

# Project to metres (NAD83 / Alberta 10-TM Forest). Change lon/lat to your column names.
xy <- dat |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326) |>
  st_transform(3400) |>
  st_coordinates()
dat$x <- xy[, 1]
dat$y <- xy[, 2]

set.seed(888)
idx <- sample(nrow(dat), 5000)
res <- simulateResiduals(GLM6)
cg  <- correlog(dat$x[idx], dat$y[idx], residuals(res)[idx],
                increment = 2000, resamp = 0)   # 2 km distance classes
plot(cg$mean.of.class / 1000, cg$correlation, type = "b",
     xlab = "Distance (km)", ylab = "Moran's I of residuals", xlim = c(0, 100))
abline(h = 0, lty = 2)
# If I stays near 0 (say < 0.05) beyond the first couple of km, the autocorrelation
# is mostly a precision issue (SEs a bit too small), not a bias issue.

# ---- 2. Sensitivity: does heavier thinning change the coefficients? ------------
# 100 m is very small next to how iNat records cluster (trails, parks, river valleys).
thin_grid <- function(d, size_m) {
  d |>
    mutate(cell = paste(floor(x / size_m), floor(y / size_m))) |>
    group_by(used, cell) |>
    slice_sample(n = 1) |>       # one used and one available point per cell
    ungroup()
}
m_1km <- update(m0, data = thin_grid(dat, 1000))
m_5km <- update(m0, data = thin_grid(dat, 5000))
round(cbind(`100m` = coef(m0), `1km` = coef(m_1km), `5km` = coef(m_5km)), 3)
# If the signs and rough sizes hold up, that's a strong result to report.

# ---- 3. Block random intercept (the "random effect of location" ) -
block_km <- 10   # try 10, 25, 50; pick it from the correlogram range

dat_test <- dat |>
  filter(!ZONE_NAME %in% c("Boreal Shield", "Taiga Shield"))
dat_test <- dat_test |>
  mutate(block = factor(paste(floor(x / (block_km * 1000)),
                              floor(y / (block_km * 1000)))))
table(table(dat_test$block) > 1)   # most blocks must hold > 1 row

m_block <- glmmTMB(used ~ dist_fen_z + dist_bog_z + dist_swamp_z + dist_marsh_z + dist_wetland_z +
                     dist_water_z * dist_deciduous_z + dist_coniferous_z +
                     dist_developed_z + dist_roads_z + ZONE_NAME + (1 | block),
                   family = binomial, data = dat_test)
summary(m_block)
# Note: blocks sit inside ecozones, so the block intercepts compete with
# ZONE_NAME. Expect the ecozone SEs to grow, this is normallllll!


# Re-check residual autocorrelation on the block model
res_b   <- simulateResiduals(m_block)
res_sub <- recalculateResiduals(res_b, sel = idx)   # full n needs a 50k x 50k distance matrix
testSpatialAutocorrelation(res_sub, x = dat$x[idx], y = dat$y[idx])

# For the prediction map use the fixed effects only (re.form = NA); the
# intercept doesn't matter for a relative RSF.