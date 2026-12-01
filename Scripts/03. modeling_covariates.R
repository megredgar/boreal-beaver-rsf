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


##creating unique id for used = 0
used_available_covariates <- used_available_covariates |>
  mutate(
    id = if_else(
      used == 0,
      paste0("available_", row_number()),
      as.character(id)
    )
  )

##checking for collinearity
cor(used_available_covariates[covs])


##candidate models##
glm1 <- glmmTMB(used ~ dist_fen + dist_bog + dist_swamp + dist_marsh + dist_water +
                      dist_deciduous + dist_coniferous + dist_developed + dist_roads + dist_water * dist_deciduous
             + (1|id),
                    family = binomial, data = used_available_covariates)
##fen
glm2 <- glmmTMB(used ~  dist_fen + dist_water +
                      dist_deciduous + dist_coniferous + dist_developed + dist_roads
              + (1|id),
                    family = binomial, data = used_available_covariates)
##swamp
glm3 <- glmmTMB(used ~  dist_swamp + dist_water +
                  dist_deciduous + dist_coniferous + dist_developed + dist_roads  
              + (1|id),
                family = binomial, data = used_available_covariates)
##marsh
glm4 <- glmmTMB(used ~  dist_marsh + dist_water +
                  dist_deciduous + dist_coniferous + dist_developed + dist_roads 
            + (1|id),
                family = binomial, data = used_available_covariates)
##bog
glm5 <- glmmTMB(used ~  dist_bog + dist_water +
                  dist_deciduous + dist_coniferous + dist_developed + dist_roads  
            + (1|id),
                family = binomial, data = used_available_covariates)
##no wetlands
glm6 <- glmmTMB(used ~  dist_water +
                  dist_deciduous + dist_coniferous + dist_developed + dist_roads  
            + (1|id),
                family = binomial, data = used_available_covariates)
##coniferous
glm7 <- glmmTMB(used ~ dist_fen + dist_bog + dist_swamp + dist_marsh + dist_water +
              + dist_coniferous + dist_developed + dist_roads + (1|id),
            family = binomial, data = used_available_covariates)
##deciduous
glm8 <- glmmTMB(used ~ dist_fen + dist_bog + dist_swamp + dist_marsh + dist_water +
              dist_deciduous + dist_developed + dist_roads + dist_water * dist_deciduous
            + (1|id),
            family = binomial, data = used_available_covariates)

##build model selection table
models <- list(glm1 = glm1, glm2 = glm2, glm3 = glm3, glm4 = glm4,
               glm5 = glm5, glm6 = glm6, glm7 = glm7, glm8 = glm8,
               glm9 = glm9)

models1 <- list('Region' = GLM1, 'Developed + Roads' = GLM2, 'Water + Wetland Types' = GLM3, 'Water + Deciduous' = GLM4,
                'Water * Deciduous' = GLM5, glm9 = glm9)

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

##analyzing candidate models##
summary(glm1)
confint(glm1)

##dropping interaction bc the CI includes 0
glm9 <- glmmTMB(used ~ dist_fen + dist_bog + dist_swamp + dist_marsh + dist_water +
                  dist_deciduous + dist_coniferous + dist_developed + dist_roads 
                + (1|id),
                family = binomial, data = used_available_covariates)

###models for hypotheses###
GLM1 <- glmmTMB(used ~ ZONE_NAME,
            family = binomial, data = used_available_covariates)
summary(GLM1)

GLM2 <- glmmTMB(used ~ dist_developed + dist_roads,
            family = binomial, data = used_available_covariates)
summary(GLM2)
GLM3 <-glmmTMB(used ~ dist_water + dist_fen + dist_bog + dist_marsh + dist_swamp
           ,
           family = binomial, data = used_available_covariates)

GLM4 <- glmmTMB(used ~ dist_water + dist_deciduous,
            family = binomial, data = used_available_covariates)
summary(GLM4)
GLM5 <- glmmTMB(used ~ dist_water * dist_deciduous,
            family = binomial, data = used_available_covariates)
summary(GLM5)

GLM6 <- glmmTMB(used ~ dist_fen + dist_bog + dist_swamp + dist_marsh + dist_water +
              dist_deciduous + dist_coniferous + dist_developed + dist_roads + 
              dist_water * dist_deciduous + ZONE_NAME,
            family = binomial, data = used_available_covariates)            

AICtab(GLM1, GLM2, GLM3, GLM4, GLM5, glm9)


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


