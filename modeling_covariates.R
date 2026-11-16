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
glm1 <- glmmTMB(used ~ dist_fen + dist_bog + dist_swamp + dist_marsh + dist_water +
                      dist_deciduous + dist_coniferous + dist_developed + dist_roads + 
                      (1|REGION_NAM) ,
                    family = binomial, data = used_available_covariates)

glm2 <- glmmTMB(used ~ dist_wetland + dist_water +
                      dist_deciduous + dist_coniferous + dist_developed + dist_roads + 
                      (1|REGION_NAM) ,
                    family = binomial, data = used_available_covariates)

glm3 <- glmmTMB(used ~  dist_fen + dist_water +
                      dist_deciduous + dist_coniferous + dist_developed + dist_roads + 
                      (1|REGION_NAM) ,
                    family = binomial, data = used_available_covariates)

glm4 <- glmmTMB(used ~  dist_swamp + dist_water +
                  dist_deciduous + dist_coniferous + dist_developed + dist_roads + 
                  (1|REGION_NAM) ,
                family = binomial, data = used_available_covariates)

glm5 <- glmmTMB(used ~  dist_marsh + dist_water +
                  dist_deciduous + dist_coniferous + dist_developed + dist_roads + 
                  (1|REGION_NAM) ,
                family = binomial, data = used_available_covariates)

glm6 <- glmmTMB(used ~  dist_bog + dist_water +
                  dist_deciduous + dist_coniferous + dist_developed + dist_roads + 
                  (1|REGION_NAM) ,
                family = binomial, data = used_available_covariates)

glm7 <- glmmTMB(used ~  dist_water +
                  dist_deciduous + dist_coniferous + dist_developed + dist_roads + 
                  (1|REGION_NAM) ,
                family = binomial, data = used_available_covariates)

glm8 <- glmmTMB(used ~ dist_fen + dist_bog + dist_swamp + dist_marsh + dist_water +
                  dist_deciduous + dist_coniferous + dist_developed + dist_roads + 
                  dist_wetland * dist_deciduous + (1|REGION_NAM) ,
                family = binomial, data = used_available_covariates)

glm9 <- glmmTMB(used ~ dist_fen + dist_bog + dist_swamp + dist_marsh + dist_water +
                  dist_deciduous + dist_coniferous + dist_developed + dist_roads + 
                  dist_wetland * dist_deciduous + dist_water * dist_deciduous + (1|REGION_NAM) ,
                family = binomial, data = used_available_covariates)

glm10 <- glmmTMB(used ~ dist_fen + dist_bog + dist_swamp + dist_marsh + dist_water +
                  dist_deciduous + dist_coniferous + dist_developed + dist_roads + 
                  dist_water * dist_deciduous + (1|REGION_NAM) ,
                family = binomial, data = used_available_covariates)

glm11 <- glmmTMB(used ~ dist_fen + dist_bog + dist_swamp + dist_marsh + dist_water +
                  dist_deciduous + dist_coniferous + dist_developed + dist_roads + 
                  dist_wetland * dist_deciduous + dist_water * dist_deciduous,
                family = binomial, data = used_available_covariates)

glm12 <- glmmTMB(used ~ dist_fen + dist_bog + dist_swamp + dist_marsh + dist_water +
                   dist_deciduous + dist_coniferous + dist_developed + dist_roads 
                  + dist_water * dist_deciduous,
                 family = binomial, data = used_available_covariates)

glm13 <- glmmTMB(used ~ dist_fen + dist_bog + dist_swamp + dist_marsh + dist_water +
                   dist_deciduous + dist_coniferous + dist_developed + dist_roads 
                 + dist_wetland * dist_deciduous,
                 family = binomial, data = used_available_covariates)

##build model selection table
models <- list(glm1 = glm1, glm2 = glm2, glm3 = glm3, glm4 = glm4,
               glm5 = glm5, glm6 = glm6, glm7 = glm7, glm8 = glm8,
               glm9 = glm9, glm10 = glm10, glm11 = glm11, glm12 = glm12,
               glm13 = glm13)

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

##1. global model
m_global <- glmmTMB(used ~ dist_wetland + dist_fen + dist_bog + dist_swamp + dist_marsh + dist_water +
                      dist_deciduous + dist_coniferous + dist_developed + dist_roads + 
                     (1|REGION_NAM) ,
                    family = binomial, data = used_available_covariates)

##global model without developed and roads
m_global_noinf <- glmmTMB(used ~ dist_wetland + dist_water +
                            dist_deciduous * dist_coniferous + (1|REGION_NAM),
                          family = binomial, data = used_available_covariates)

##2. infrastructure model
i_model <- glmmTMB(used ~ dist_developed + dist_roads + (1|REGION_NAM),
                   family = binomial, data = used_available_covariates)
summary(i_model)

##3. deciduous forest model
d_model <- glmmTMB(used ~ dist_deciduous +  (1|REGION_NAM),
                   family = binomial, data = used_available_covariates)
summary(d_model)


##4. dist to water and wetland
w_model <- glmmTMB(used ~ dist_water + dist_wetland + (1|REGION_NAM),
                   family = binomial, data = used_available_covariates)
summary(w_model)


##5. deciduous forest * water
dfw_model <- glmmTMB(used ~ dist_water*dist_deciduous + (1|REGION_NAM),
                     family = binomial, data = used_available_covariates)
summary(dfw_model)



##distance to wetland
wetland_m <- glmmTMB(used ~ dist_wetland + (1|REGION_NAM),
                     family = binomial, data = used_available_covariates)

##distance to wetland types
wetlandtypes_m <- glmmTMB(used ~ dist_fen + dist_bog + dist_marsh + dist_swamp + (1|REGION_NAM),
                          family = binomial, data = used_available_covariates)

bbmle::AICtab(wetland_m, wetlandtypes_m, weights = TRUE)

##distance to each wetland type 
m_swamp <- glmmTMB(used ~ dist_swamp + (1|REGION_NAM), binomial, data = used_available_covariates)
m_marsh <- glmmTMB(used ~ dist_marsh + (1|REGION_NAM), binomial, data = used_available_covariates)
m_fen   <- glmmTMB(used ~ dist_fen + (1|REGION_NAM), binomial, data = used_available_covariates)
m_bog   <- glmmTMB(used ~ dist_bog + (1|REGION_NAM), binomial, data = used_available_covariates)
m_wet <- glmmTMB(used ~ dist_wetland + (1|REGION_NAM), binomial, data = used_available_covariates)
m_null  <- glmmTMB(used ~ 1 + (1|REGION_NAM), binomial, data = used_available_covariates)
water_model <- glmmTMB(used ~ dist_water + (1|REGION_NAM), binomial, data = used_available_covariates)

AICtab(m_null, m_wet, m_swamp, m_marsh, m_fen, m_bog, water_model, weights = TRUE)

##testing whether water or wetland is overall more important
AICtab(water_model, wetland_m, weights = TRUE)

##global with wetland
m_globalwat <- glmmTMB(used ~ dist_water + dist_wetland + dist_deciduous + dist_coniferous + dist_developed
                       + dist_roads + (1|REGION_NAM),
                       family = binomial, data = used_available_covariates)
AICtab(m_global, m_globalwat)

##using dredge to find the best model##
# Prevent models from being fitted to different numbers of observations
options(na.action = "na.fail")

dredge_results <- dredge(
  m_global,
  rank = "AICc",
  fixed = "(Intercept)")

dredge_results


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

