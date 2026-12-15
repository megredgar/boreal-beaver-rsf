## modelling

##installing packages
install.packages("glmmTMB")
install.packages("performance")
install.packages("bbmle")
install.packages("ggeffects")
install.packages("DHARMa")
install.packages("geosphere")
install.packages("MuMin")
##library

library(dplyr)
library(glmmTMB)
library(performance)
library(bbmle)
library(ggeffects)
library(ggplot2)
library(geosphere)
library(MuMIn)


##checking for collinearity
covs <- c("dist_water_z", "dist_wetland_z", "dist_deciduous_z",
          "dist_coniferous_z", "dist_developed_z", "dist_roads_z", 
          "dist_swamp_z", "dist_marsh_z", "dist_bog_z", "dist_fen_z", "effort1_log")
cor(dat_test[covs])


##determining best effort and biases##
glm1 <- glmmTMB(used ~ dist_fen_z + dist_bog_z + dist_swamp_z + dist_marsh_z + dist_water_z + dist_wetland_z +
                      dist_deciduous_z + dist_coniferous_z + dist_developed_z + dist_roads_z + dist_water_z * dist_deciduous_z
             + ZONE_NAME + (1 | block),
                    family = binomial, data = dat_test)

glm2 <- glmmTMB(used ~ dist_fen_z + dist_bog_z + dist_swamp_z + dist_marsh_z + dist_water_z + dist_wetland_z +
                  dist_deciduous_z + dist_coniferous_z + dist_developed_z + dist_roads_z + dist_water_z * dist_deciduous_z
                + ZONE_NAME + effort1_log + (1 | block),
                family = binomial, data = dat_test)

glm3 <- glmmTMB(used ~ dist_fen_z + dist_bog_z + dist_swamp_z + dist_marsh_z + dist_water_z + dist_wetland_z +
                  dist_deciduous_z + dist_coniferous_z + dist_developed_z + dist_roads_z + dist_water_z * dist_deciduous_z
                + ZONE_NAME + effort2_log + (1 | block),
                family = binomial, data = dat_test)

glm4 <- glmmTMB(used ~ dist_fen_z + dist_bog_z + dist_swamp_z + dist_marsh_z + dist_water_z + dist_wetland_z +
                  dist_deciduous_z + dist_coniferous_z + dist_developed_z + dist_roads_z + dist_water_z * dist_deciduous_z
                + ZONE_NAME + effort5_log + (1 | block),
                family = binomial, data = dat_test)

glm5 <- glmmTMB(used ~ dist_fen_z + dist_bog_z + dist_swamp_z + dist_marsh_z + dist_water_z + dist_wetland_z +
                  dist_deciduous_z + dist_coniferous_z + dist_developed_z + dist_roads_z + dist_water_z * dist_deciduous_z
                + ZONE_NAME + effort10_log + (1 | block),
                family = binomial, data = dat_test)

glm6 <- glmmTMB(used ~ dist_fen_z + dist_bog_z + dist_swamp_z + dist_marsh_z + dist_water_z + dist_wetland_z +
                  dist_deciduous_z + dist_coniferous_z + dist_water_z * dist_deciduous_z
                + ZONE_NAME + effort1_log + (1 | block),
                family = binomial, data = dat_test)

glm7 <- glmmTMB(used ~ dist_fen_z + dist_bog_z + dist_swamp_z + dist_marsh_z + dist_water_z + dist_wetland_z +
                  dist_deciduous_z + dist_coniferous_z + dist_developed_z + dist_roads_z + dist_water_z * dist_deciduous_z
                + ZONE_NAME + (1 | block),
                family = binomial, data = dat_test)

glm8 <- glmmTMB(used ~ dist_fen_z + dist_bog_z + dist_swamp_z + dist_marsh_z + dist_water_z + dist_wetland_z +
                  dist_deciduous_z + dist_coniferous_z + dist_roads_z + dist_water_z * dist_deciduous_z
                + ZONE_NAME + (1 | block),
                family = binomial, data = dat_test)

glm9 <- glmmTMB(used ~ dist_fen_z + dist_bog_z + dist_swamp_z + dist_marsh_z + dist_water_z + dist_wetland_z +
                  dist_deciduous_z + dist_coniferous_z + dist_developed_z + dist_water_z * dist_deciduous_z
                + ZONE_NAME + (1 | block),
                family = binomial, data = dat_test)

glm10 <- glmmTMB(used ~ dist_fen_z + dist_bog_z + dist_swamp_z + dist_marsh_z + dist_water_z + dist_wetland_z +
                  dist_deciduous_z + dist_coniferous_z + dist_roads_z + dist_water_z * dist_deciduous_z
                + ZONE_NAME + (1 | block) + effort1_log,
                family = binomial, data = dat_test)

glm11 <- glmmTMB(used ~ dist_fen_z + dist_bog_z + dist_swamp_z + dist_marsh_z + dist_water_z + dist_wetland_z +
                   dist_deciduous_z + dist_coniferous_z + dist_developed_z + dist_water_z * dist_deciduous_z
                 + ZONE_NAME + (1 | block) + effort1_log,
                 family = binomial, data = dat_test)


##build model selection table
models <- list(glm1 = glm1, glm2 = glm2, glm6 = glm6, glm7 = glm7, glm8 = glm8, 
               glm9 = glm9, glm10 = glm10, glm11 = glm11
               )

models1 <- list('Region' = GLM1, 'Developed + Roads' = GLM2, 'Water + Wetland Types' = GLM3, 'Water + Deciduous' = GLM4,
                'Water * Deciduous' = GLM5, GLM6 = GLM6)

aic_tab <- data.frame(
  Model = names(models1),
  K = sapply(models1, function(x) attr(logLik(x), "df")),
  AIC = sapply(models1, AIC)
)
# Rank models
aic_tab <- aic_tab[order(aic_tab$AIC), ]

# Delta AIC
aic_tab$Delta_AIC <- aic_tab$AIC - min(aic_tab$AIC)


# Akaike weights
aic_tab$Weight <- exp(-0.5 * aic_tab$Delta_AIC)
aic_tab$Weight <- aic_tab$Weight / sum(aic_tab$Weight)

# Cumulative weights
aic_tab$CumWt <- cumsum(aic_tab$Weight)

# Round for display
aic_tab$AIC <- round(aic_tab$AIC, 2)
aic_tab$Delta_AIC <- round(aic_tab$Delta_AIC, 2)
aic_tab$Weight <- round(aic_tab$Weight, 3)
aic_tab$CumWt <- round(aic_tab$CumWt, 3)

aic_tab


###models for hypotheses###
GLM1 <- glmmTMB(used ~ ZONE_NAME + effort1_log + (1 | block),
            family = binomial, data = dat_test)

GLM2 <- glmmTMB(used ~ dist_developed_z + dist_roads_z + effort1_log + (1 | block),
            family = binomial, data = dat_test)

GLM3 <-glmmTMB(used ~ dist_water_z + dist_fen_z + dist_bog_z + dist_marsh_z + dist_swamp_z
               + effort1_log + (1 | block),
           family = binomial, data = dat_test)

GLM4 <- glmmTMB(used ~ dist_water_z + dist_deciduous_z + effort1_log + (1 | block),
            family = binomial, data = dat_test)

GLM5 <- glmmTMB(used ~ dist_water_z * dist_deciduous_z + effort1_log + (1 | block),
            family = binomial, data = dat_test)

GLM6 <- glmmTMB(used ~ dist_fen_z + dist_bog_z + dist_swamp_z + dist_marsh_z + dist_water_z +
                  dist_deciduous_z + dist_coniferous_z + dist_developed_z + dist_roads_z + dist_deciduous_z*dist_water_z
                + ZONE_NAME + effort1_log + (1 | block),
                family = binomial, data = dat_test)           

AICtab(GLM1, GLM2, GLM3, GLM4, GLM5, GLM6)


##models for singular variables##
m_swamp <- glm(used ~ dist_swamp, binomial, data = used_available_covariates)
m_marsh <- glm(used ~ dist_marsh, binomial, data = used_available_covariates)
m_fen   <- glm(used ~ dist_fen, binomial, data = used_available_covariates)
m_bog   <- glm(used ~ dist_bog, binomial, data = used_available_covariates)
m_wet <- glm(used ~ dist_wetland, binomial, data = used_available_covariates)
m_null  <- glm(used ~ 1, binomial, data = used_available_covariates)
water_model <- glm(used ~ dist_water, binomial, data = used_available_covariates)
wetland_m <- glm(used ~ dist_wetland, binomial, data = used_available_covariates) 
d_conifer <- glm(used ~ dist_coniferous, binomial, data = used_available_covariates) 
d_decid <- glm(used ~ dist_deciduous, binomial, data = used_available_covariates)
d_devo <- glm(used ~ dist_developed, binomial, data = used_available_covariates)
d_roads <- glm(used ~ dist_roads, binomial, data = used_available_covariates)

AICtab(m_null, m_wet, m_swamp, m_marsh, m_fen, m_bog, wetland_m, d_conifer, d_decid, d_devo, d_roads, weights = TRUE)


