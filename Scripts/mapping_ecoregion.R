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
ecoregions <- st_read(here("Ecoregions", "ecoregions.shp"))
ecoregions_clean <- ecoregions |>
  select(ECOREGION, REGION_NAM)

##2 matching crs
points_sf <- st_as_sf(used_available_covariates, coords = c("lon", "lat"), crs = 4326, remove = FALSE)

# 3. Ensure both layers are in the same crs
if (st_crs(points_sf) != st_crs(ecoregions_clean)) {
  points_sf <- st_transform(points_sf, st_crs(ecoregions_clean))
}

# 4. Perform the spatial join
joined_points <- st_join(points_sf, ecoregions_clean, join = st_intersects)

# 5. Convert back to a regular data frame for your GLM
used_available_covariates <- as.data.frame(joined_points) %>% select(-geometry)

# 6. Explicitly tell R it's a categorical factor variable
used_available_covariates$REGION_NAM <- as.factor(used_available_covariates$REGION_NAM)

#7. determining what ecoregion beavers most occur in based on unobserved points
##setting the infrastructure columns to 0 which is the average and removes the observer effects
newd <- used_available_covariates
newd$dist_developed <- 0
newd$dist_roads     <- 0

##creating broader ecoregion categories
used_available_covariates <- used_available_covariates |>
  mutate(
    ecoregion = case_when(
      REGION_NAM %in% c("Clear Hills Upland", "Western Alberta Upland", "Boreal Transition", "Mid-Boreal Uplands",
                        "Peace Lowland", "Slave River Lowland", "Wabasca Lowland", "Western Boreal") ~ "Boreal Plains",
      REGION_NAM %in% c("Aspen Parkland", "Cypress Upland", "Fescue Grassland", "Mixed Grassland",
                        "Moist Mixed Grassland") ~ "Prairies",
      REGION_NAM %in% c("Eastern Continental Ranges", "Northern Continental Divide", 
                        "Western Continental Ranges") ~ "Montane Cordillera",
      REGION_NAM %in% c("Hay River Lowland", "Northern Alberta Uplands") ~ "Taiga Plains",
      REGION_NAM %in% c("Athabasca Plain") ~ "Boreal Shield",
      REGION_NAM %in% c("Tazin Lake Upland") ~ "Taiga Shield"
      
    )
  )




