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
library(here)
library(dplyr)
library(glmmTMB)
library(performance)
library(bbmle)
library(ggeffects)
library(ggplot2)
library(DHARMa)
library(geosphere)
library(MuMIn)


##checking for collinearity
cor(used_available_covariates[covs])


##candidate models##
glm1 <- glm(used ~ dist_fen + dist_bog + dist_swamp + dist_marsh + dist_water +
                      dist_deciduous + dist_coniferous + dist_developed + dist_roads + ecoregion + dist_water * dist_deciduous,
                    family = binomial, data = used_available_covariates)
##fen
glm2 <- glm(used ~  dist_fen + dist_water +
                      dist_deciduous + dist_coniferous + dist_developed + dist_roads + 
              ecoregion ,
                    family = binomial, data = used_available_covariates)
##swamp
glm3 <- glm(used ~  dist_swamp + dist_water +
                  dist_deciduous + dist_coniferous + dist_developed + dist_roads + 
              ecoregion ,
                family = binomial, data = used_available_covariates)
##marsh
glm4 <- glm(used ~  dist_marsh + dist_water +
                  dist_deciduous + dist_coniferous + dist_developed + dist_roads + 
              ecoregion,
                family = binomial, data = used_available_covariates)
##bog
glm5 <- glm(used ~  dist_bog + dist_water +
                  dist_deciduous + dist_coniferous + dist_developed + dist_roads + 
              ecoregion ,
                family = binomial, data = used_available_covariates)
##no wetlands
glm6 <- glm(used ~  dist_water +
                  dist_deciduous + dist_coniferous + dist_developed + dist_roads + 
              ecoregion ,
                family = binomial, data = used_available_covariates)
##only fen##
glm7 <- glm(used ~ dist_fen + dist_water +
                   dist_deciduous + dist_coniferous + dist_developed + dist_roads + 
                   dist_water * dist_deciduous + ecoregion,
                 family = binomial, data = used_available_covariates)


##build model selection table
models <- list(glm1 = glm1, glm2 = glm2, glm3 = glm3, glm4 = glm4,
               glm5 = glm5, glm6 = glm6, glm7 = glm7, glm8 = glm8)

models1 <- list('Region' = GLM1, 'Developed + Roads' = GLM2, 'Water + Wetland Types' = GLM3, 'Water + Deciduous' = GLM4,
                'Water * Deciduous' = GLM5, 'Global' = GLM6, 'Best' = GLM7)

aic_tab <- data.frame(
  Model = names(models),
  K = sapply(models, function(x) attr(logLik(x), "df")),
  AIC = sapply(models, AIC)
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

summary(glm10)
confint(glm10)

###models for hypotheses###
GLM1 <- glm(used ~ Broad_region,
            family = binomial, data = used_available_covariates)
summary(GLM1)
GLM2 <- glm(used ~ dist_developed + dist_roads,
            family = binomial, data = used_available_covariates)
summary(GLM2)
GLM3 <-glm(used ~ dist_water + dist_fen + dist_bog + dist_marsh + dist_swamp,
           family = binomial, data = used_available_covariates)

GLM4 <- glm(used ~ dist_water + dist_deciduous,
            family = binomial, data = used_available_covariates)
summary(GLM4)
GLM5 <- glm(used ~ dist_water * dist_deciduous,
            family = binomial, data = used_available_covariates)
summary(GLM5)
GLM6 <- glm(used ~ dist_fen + dist_bog + dist_swamp + dist_marsh + dist_water +
                      dist_deciduous + dist_coniferous + dist_developed + dist_roads + Broad_region,
                    family = binomial, data = used_available_covariates)

GLM7 <- glm(used ~ dist_fen + dist_bog + dist_swamp + dist_marsh + dist_water +
              dist_deciduous + dist_coniferous + dist_developed + dist_roads + 
              dist_water * dist_deciduous + Broad_region ,
            family = binomial, data = used_available_covariates)            

AICtab(GLM1, GLM2, GLM3, GLM4, GLM5, GLM6, GLM7)


##models for singular variables##
m_swamp <- glm(used ~ dist_swamp, binomial, data = used_available_covariates)
m_marsh <- glm(used ~ dist_marsh, binomial, data = used_available_covariates)
m_fen   <- glm(used ~ dist_fen, binomial, data = used_available_covariates)
m_bog   <- glm(used ~ dist_bog, binomial, data = used_available_covariates)
m_wet <- glm(used ~ dist_wetland, binomial, data = used_available_covariates)
m_null  <- glm(used ~ 1, binomial, data = used_available_covariates)
water_model <- glm(used ~ dist_water, binomial, data = used_available_covariates)
wetland_m <- glm(used ~ dist_wetland, binomial, data = used_available_covariates) 

AICtab(m_null, m_wet, m_swamp, m_marsh, m_fen, m_bog, wetland_m, weights = TRUE)

#plot showing the relationship between distance to deciduous forest and distance to water 
predictions <- predict_response(
  dfw_model, 
  terms = c("dist_deciduous [all]", "dist_water [-1, 0, 2]")
)

# Plot the curves
plot(predictions) +
  labs(
    title = "Beaver Selection: Deciduous Forest Effect by Distance to Water",
    x = "Distance to Deciduous Forest (Log-Scaled)",
    y = "Probability of Selection",
    color = "Distance to Water"
  ) +
  theme_minimal()

