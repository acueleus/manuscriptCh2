## DATA, PACKAGES, AND REFERENCE -----------------------------------------------

worm <- read.csv("Input/worm_glmm.csv")
worm$legacy <- as.factor(worm$legacy)

install.packages(c("tidyverse","ggrepel","lme4","lmerTest","performance","DHARMa","car"))
my_packages <- c("tidyverse","ggrepel","lme4","lmerTest","performance","DHARMa","car")
lapply(my_packages, require, character.only = TRUE)

# Breakdown of what each package was used for
  # tidyverse: passe-partout (data wrangling, ggplot2)
  # ggrepel: for jittered points in boxplots
  # ggcorrplot: to plot correlation matrix in ggplot
  # lme4: to carry out GLMM
  # lmerTest: extension to lme4 for testing significance
  # performance: model diagnostics
  # DHARMa: model diagnostics
  # car: model diagnostics (Durbin-Watson autocorrelation test, Levene's Test for homogeneity of residual variance)


## FITTING THE MODEL -----------------------------------------------------------

# Setting model reference 
worm$legacy <- relevel(worm$legacy, ref = "forested") 
contrasts(worm$legacy)

# Models
M0 <- glmer.nb(worm_abund ~ legacy + soil_moist + soil_ph + soil_temp + (1|site_id),
               data = worm, control = glmerControl(optimizer = "bobyqa"))

M1 <- glmer.nb(worm_abund ~ legacy + soil_moist + soil_ph + soil_temp + perc_OM + (1|site_id),
               data = worm, control = glmerControl(optimizer = "bobyqa")) # OM is collinear

M2 <- glmer.nb(worm_abund ~ legacy + soil_moist + soil_ph + soil_temp + perc_C + (1|site_id),
               data = worm, control = glmerControl(optimizer = "bobyqa"))

M3 <- glmer.nb(worm_abund ~ legacy + soil_moist + soil_ph + soil_temp + perc_N + (1|site_id),
               data = worm, control = glmerControl(optimizer = "bobyqa"))

M00 <- glmer.nb(worm_abund ~ legacy + soil_moist + soil_ph + soil_temp + perc_OM + perc_C + (1|site_id),
                data = worm, control = glmerControl(optimizer = "bobyqa")) # Error warning: "convergence code 1 from bobyqa: bobyqa -- maximum number of function evaluations exceeded"

## MODEL PERFORMANCE -----------------------------------------------------------

# Comparing model performances using Likelihood Ratio Test (LRT)
anova(M0, M1) # p = 0.0178 < alpha --> M1 does perform significantly better than M0
anova(M0, M2) # p = 0.3178 > alpha --> M2 does not perform significantly better than M0 
anova(M0, M3) # p = 0.3825 > alpha --> M3 does not perform significantly better than M0
anova(M0, M00) # p = 0.05951 > alpha --> M00 does not perform significantly better than M0

## GOODNESS-OF-FIT -------------------------------------------------------------

# A note on GOF metrics in NB:
  # Traditional goodness-of fit tests, e.g., R-squared, are only appropriate for binomial or Poisson GLMs when the variance is determined as a function of the mean
  # Since the negative binomial distribution has two parameters, a dispersion parameter as well as the mean, traditional goodness-of-fit test do not apply as the variance would be a function of these two parameters and not solely the mean
  # Zwilling (2013) in The Mathematica Journal lists typical alternatives: deviance and Pearson's Chi-square (dispersion) statistics, as well as the AIC and logLik of the model

# Extracting model deviance
dev <- deviance(M0)
  # Deviance can be interpreted as the difference between your model’s fit and the fit of a perfect model
  # This perfect model, known as the saturated model, is where the fitted responses (Y-hat) equal the observed responses (Y)
  # Deviance is a measure of goodness of fit in a similar way to the residual sum of squares, though generalized by the likelihood and its equivalence with the RSS in the linear model
  # From Hilbe (2011), chapter 5: "The idea is that a model with smaller deviance is preferred over a model with greater deviance"
  
# Extracting model degrees of freedom
df <- df.residual(M0)

# Chi-square Test
1-pchisq(dev, df) 
  # p-values less than 0.05 indicate that model predictions significantly differ from the observed counts, and thus likely a poor fit
  # p-value = 0.2739962 > alpha --> model is not a poor fit

# Extracting log-likelihood of model
logLik(M0) # -148.9155 


## MODEL SUMMARY AND SIGNIFICANCE ----------------------------------------------

# Summary of model statistics
summary(M0)
  # From Hilbe (2011): "For models that require a link function to establish a linear relationship between the fit and linear predictor, such as the log link for Poisson models, the change in y given a change in x is based on the link"
  # From Beaujean & Grant (2016): "A result of using the log-link function is that it forces the continuous predictor variables to have a non-linear relationship with the outcome"  
  # --> cannot readily interpret these coefficients; even if exponentiate them (the inverse of log), this doesn't fully solve interpretation difficulty

Anova(M0, type = "III")
  # Intercept significant, but unimportant in this context
    # Does not make biological sense for all X values = 0 when Y = 0 (ex: pH = 0)
  # Legacy marginally significant (p = 0.052)  
  # Soil moisture is significant (p = 0.00028)
  # Soil pH is significant (p = 0.037)


## MODEL DIAGNOSTICS -----------------------------------------------------------

# Checking for violated model assumptions
check_model(M0)

# Simulating data
simul_output <- (simulateResiduals(fittedModel = M0))
plot(simul_output) 

# Check overdispersion
check_overdispersion(M0)
  # p-value = 0.734, "No overdispersion detected"

# Check zero-inflation
check_zeroinflation(M0)
  # "Model is underfitting zeros (probable zero-inflation)"

# Check for model independence: hypothesis test (Durbin-Watson, autocorrelation in the residuals)
e <- resid(M0)
durbinWatsonTest(e)
  # 2.022571 --> no autocorrelation
acf(e)
  # Little hints of autocorrelation present

# Hypothesis testing for residual homoscedasticity
shapiro.test(residuals(M0))
  # p-value = 0.3678 > alpha --> fail to reject (assume residual normality)
leveneTest(residuals(M0) ~ worm$legacy) 
  # p-value = 0.3105 > alpha --> fail to reject (can assume residual homogeneity)


## VISUALIZING MODEL -----------------------------------------------------------

worm$predict_abund <- predict(M0, type = "response", newdata = worm)
worm$legacy <- factor(worm$legacy, levels = c("forested", "agricultural", "industrial"))

# Graphing model predictions
ggplot(worm, aes(x = legacy, y = predict_abund, fill = legacy)) +
  geom_boxplot() +
  geom_jitter(shape = 16, size = 1.5, position = position_jitter(0.2)) + 
  theme_classic() +
  labs(y = "Predicted abundance (indvs)\n",
       x = "\nHistorical land-use") +
  theme(axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        legend.position = "none") +
  scale_x_discrete(labels = c("Forested","Agricultural","Industrial")) + 
  scale_fill_manual(values = c("forestgreen","goldenrod","blue")) 
ggsave("glmm_result1.png", plot = last_plot(), units = "px", dpi = 450, path = "Figures")

# Visualizing fixed effects
require(visreg)

legs <- c(
  `forested` = "Forested",
  `agricultural` = "Agricultural",
  `industrial` = "Industrial")

visreg(M0, "soil_moist", by = "legacy", gg = TRUE) +
  theme_minimal() + 
  labs(y = "log(Abundance)\n",
       x = "\nSoil moisture") +
  geom_point(aes(fill = legacy)) +
  theme(axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        strip.text = element_text(size = 18, color = "black"),
        legend.position = "none") +
  facet_wrap(legacy ~ ., labeller = as_labeller(legs)) 
ggsave("visreg_moist_contrast.png", plot = last_plot(), units = "px", dpi = 450, path = "Figures/glmm_worms/Abundance")
  # When other variables are held constant in model, soil moisture does not differ across historical land-use (since the trends are identical) 
  # But, there is an effect of soil moisture (directionality), and it is consistent across all historical land-uses, where:
  # increasing moisture means increasing wormy abundance (positive relationship)

visreg(M0, "soil_ph", by = "legacy", gg = TRUE) +
  theme_minimal() + 
  labs(y = "log(Abundance)\n",
       x = "\nSoil pH") +
  geom_point(aes(fill = legacy)) +
  theme(axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        strip.text = element_text(size = 18, color = "black"),
        legend.position = "none") +
  facet_wrap(legacy ~ ., labeller = as_labeller(legs)) 
ggsave("visreg_ph_contrast.png", plot = last_plot(), units = "px", dpi = 450, path = "Figures/glmm_worms/Abundance")
  # When other variables are held constant in model, soil pH does not differ across historical land-use (since the trends are identical) 
  # But, there is an effect of soil pH (directionality), and it is consistent across all historical land-uses, where:
  # increasing pH means decreasing wormy abundance (negative relationship)

