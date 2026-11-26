####figures####

library(broom)
library(ggplot2)
library(dplyr)
library(GGally)

###forest plot for RSF coefficients###
coef_data <- tidy(GLM7, conf.int = TRUE) |>
  filter(term != "(Intercept)") |>
  filter(!grepl("Broad_region", term))

coef_data

rsf_coeff <- ggplot(coef_data, aes(x = estimate, y = reorder(term, estimate))) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_point(size = 3) +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high),
                 height = 0.2) +
  labs(
    x = "RSF coefficient estimate",
    y = "Environmental covariate"
  ) +
  theme_classic()
rsf_coeff

##saving in high res##
ggsave("rsf_coeff.png", plot = rsf_coeff, width = 8, height = 6, units = "in", dpi = 300)


#plot showing the relationship between distance to deciduous forest and distance to water 
predictions <- predict_response(
  GLM6, 
  terms = c("dist_deciduous [-1.3:1.7 by = 0.5", "dist_water [-1, 0, 1]")
)

# Plot the curves
waterdecid <- plot(predictions) +
  labs(
    title = NULL,
    x = "Distance to deciduous forest (log-transformed, standardized)",
    y = "Relative probability of selection (log scale)",
    color = "Distance to water (SD)"
  ) +
  scale_y_log10(
    breaks = c(0.0001, 0.0005, 0.001, 0.005, 0.01, 0.02),
    labels = scales::label_percent(accuracy = 0.1)
  ) +
  theme_minimal()

waterdecid

ggsave("waterdecid.png", plot = waterdecid, width = 8, height = 6, units = "in", dpi = 300)

coef_data2 <- tidy(GLM7, conf.int = TRUE) |>
  filter(term != "(Intercept)") |>
  filter(!grepl("^dist", term))

coef_data2 <- coef_data2 |>
  mutate(
    odds_ratio = exp(estimate),
    OR_lower = exp(conf.low),
    OR_upper = exp(conf.high)
    
    )
coef_data2

##correlogram
covs <- used_available_covariates |>
  select("dist_water", "dist_swamp", "dist_marsh", "dist_bog", "dist_fen",
          "dist_developed", "dist_roads", "dist_coniferous", "dist_deciduous", "dist_wetland")

covariates <- names(covs)

z_df <- used_available_covariates |>
  mutate(across(all_of(covariates),
                ~ as.numeric(scale(.x))))

TNR <- windowsFont("TT Times New Roman")
corr <- ggcorr(covs,
                      method = c("pairwise", "pearson"),
                      label = TRUE, label_size = 3, label_round = 2,
                      hjust = 0.9, layout.exp = 2,) +
  theme(
    text = element_text(family = "TNR"),
    plot.title = element_text(
      family = "TNR",
      hjust = 0.5,
      face = "bold")) 
corr

ggsave("corrplot.png", plot = corr, width = 8, height = 6, units = "in", dpi = 300)
