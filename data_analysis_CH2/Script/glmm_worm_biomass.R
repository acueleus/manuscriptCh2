## PACKAGES & DATA -------------------------------------------------------------

# Load data
worm <- read.csv("Input/worm_glmm.csv")
worm$legacy <- as.factor(worm$legacy)

# Install and load necessary packages
install.packages(c("tidyverse","ggrepel","fitdistrplus","lme4","lmerTest","MuMIn","performance","DHARMa","car"))
my_packages <- c("tidyverse","ggrepel","fitdistrplus","lme4","lmerTest","MuMIn","performance","DHARMa","car")
lapply(my_packages, require, character.only = TRUE)

# Breakdown of what each package was used for
  # tidyverse: passe-partout (data wrangling, ggplot2)
  # ggrepel: for jittered points in boxplots
  # fitdistrplus: to test fitness of various probability density functions to response variable
  # lme4: to carry out GLMM
  # lmerTest: extension to lme4 for testing significance
  # MuMIn: calculate pseudo-R2
  # performance: model diagnostics
  # DHARMa: model diagnostics
  # car: model diagnostics (Durbin-Watson autocorrelation test, Levene's Test, ANOVA)


## ANALYZING EARTHWORM BIOMASS -------------------------------------------------

# Exploring collinearity
lm1 <- lm(perc_OM ~ legacy, data = worm)
anova(lm1)

lm2 <- lm(perc_OM ~ soil_moist, data = worm)
anova(lm2) # tending towards significance (p = 0.08204)

ggplot(worm, aes(x = soil_moist, y = perc_OM)) +
  geom_point() +
  geom_smooth(method = "lm") + 
  theme_classic() +
  labs(y = "Organic matter (%)\n",
       x = "\nSoil moisture (VWC)",
       subtitle = "Marginally significant p-value = 0.08") +
  theme(axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none")
ggsave("collinearity.png", plot = last_plot(), units = "px", dpi = 450, path = "Figures")

# Setting model reference 
worm$legacy <- relevel(worm$legacy, ref = "forested") 
contrasts(worm$legacy)

# Fitting model
mod_biom <- lmer(worm_biom ~ legacy + soil_moist + (1|site_id), data = worm, REML = TRUE)

# Goodness-of-fit
r.squaredGLMM(mod_biom)
  # R2c = 0.5097794

# Summary of model statistics
summary(mod_biom)

# Test of effects: KR approximation
anova(mod_biom, type = 3, ddf = "Kenward-Roger")
  # Legacy is not significant (p = 0.46)
  # Soil moisture is marginally significant (p = 0.065)

# Checking for violated model assumptions
check_model(mod_biom)

# Simulating data
simul_output <- (simulateResiduals(fittedModel = mod_biom))
plot(simul_output) 

# Check for model independence
e <- resid(mod_biom)
durbinWatsonTest(e)
# 2.331773
acf(e)

# Graphing model predictions
worm$predict_biom <- predict(mod_biom, type = "response", newdata = worm)
worm$legacy <- factor(worm$legacy, levels = c("forested", "agricultural", "industrial"))

ggplot(worm, aes(x = legacy, y = predict_biom, fill = legacy)) +
  geom_boxplot() +
  geom_jitter(shape = 16, size = 1.5, position = position_jitter(0.2)) + 
  theme_minimal() +
  labs(y = expression(Predicted~fresh~biomass~(kg~m^-2)),
       x = "\nHistorical land-use") +
  theme(axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") +
  scale_x_discrete(labels = c("Forested","Agricultural","Industrial")) + 
  scale_fill_manual(values = c("forestgreen","goldenrod","blue")) 
ggsave("glmm_result1.png", plot = last_plot(), units = "px", dpi = 450, path = "Figures/glmm_worms/Biomass")

# Visualizing fixed effects
require(visreg)

legs <- c(
  `forested` = "Forested",
  `agricultural` = "Agriculture",
  `industrial` = "Industrial")

visreg(mod_biom, "soil_moist", by = "legacy", gg = TRUE) +
  theme_minimal() + 
  labs(y = expression(Fresh~biomass~(kg~m^-2)),
       x = "\nSoil moisture") +
  geom_point(aes(fill = legacy)) +
  theme(axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        strip.text = element_text(size = 18, color = "black"),
        legend.position = "none") +
  facet_wrap(legacy ~ ., labeller = as_labeller(legs)) 
ggsave("visreg_moist_contrast.png", plot = last_plot(), units = "px", dpi = 450, path = "Figures/glmm_worms/Biomass")
  # When other variables are held constant in model, soil moisture does not differ across historical land-use (since the trends are identical) 
  # But, there is an effect of soil moisture (directionality), and it is consistent across all historical land-uses, where:
  # increasing moisture means increasing wormy abundance (positive relationship)