## DATA AND PACKAGES -----------------------------------------------------------

worms <- read.csv("Input/worm_species_data.csv")

install.packages(c("tidyverse","ggrepel","iNEXT"))
my_packages <- c("tidyverse","ggrepel","iNEXT")
lapply(my_packages, require, character.only = TRUE)

# Breakdown of packages
  # tidyverse: data wrangling, ggplot2
  # ggrepel: jittered points in ggplot2
  # iNEXT: rarefaction/extrapolation of diversity metrics

## RAREFACTION -----------------------------------------------------------------

# Creating new column for site ID
worms <- worms %>%
  mutate(site_id = str_extract(complete_id, "[^-]+"), .before = "complete_id")

# Creating new column for plot ID
worms <- worms %>%
  mutate(plot_id = str_extract(complete_id, "\\b\\w+$"), .before = "complete_id")

# Creating community matrix of sites by species
worms_comm_matrix <- worms %>%
  group_by(legacy, sp_code) %>% 
  summarize(n = n() )%>%
  pivot_wider(names_from = legacy, values_from = n, values_fill = 0) %>%
  as.data.frame()

# Calling rownames in dataframe to species code and removing first column
rownames(worms_comm_matrix) <- worms_comm_matrix$sp_code
worms_comm_matrix <- worms_comm_matrix[,-1]

# Generate rarefaction/extrapolation with iNEXT
worms_re <- iNEXT(worms_comm_matrix, q = 0, datatype = "abundance")
  # The estimated asymptotes are calculated via the functions ChaoSpecies() for q = 0, ChaoEntropy() for q = 1 and EstSimpson() for q = 2
worms_re$DataInfo # Summarizes data information
worms_re$iNextEst # Shows diversity estimates along with related statistics for a series of rarefied and extrapolated samples
  # Methods (interpolated, observed, or extrapolated) depend on whether the size m is less than, equal to, or greater than the reference sample size
worms_re$AsyEst # Shows asymptotic diversity estimates along with related statistics

# Extract minimum sampling coverage
cov <- min(worms_re$DataInfo$SC)

# Estimate diversity metrics at lowest sampling coverage
div <- estimateD(worms_comm_matrix, datatype = "abundance", base = "coverage", level = cov, conf = 0.95)

# Reformat for easier interpretation
div_wide <- pivot_wider(div, id_cols = Assemblage, names_from = Order.q,
                     names_sep = ".", values_from = c(Method, SC, qD))
div_final <- div_wide %>%
  select(-c(Method.1, Method.2, SC.1, SC.2)) %>%
  rename(species = Assemblage,
         method = Method.0,
         min_samp_cov = SC.0,
         richness = qD.0,
         Shannon = qD.1,
         Simpson = qD.2)

# Saving output
write.csv(div_final,"Output/worms_biodiv_metrics.csv", row.names = FALSE) 

# Plotting estimated curves
ggiNEXT(worms_re, type = 1) # Sample‐size‐based R/E curves
ggiNEXT(worms_re, type = 2) # Sample completeness curve
ggiNEXT(worms_re, type = 3) # Coverage-based R/E curve

# Graphing sample-size-based R/E curves per species with individual scales
ggiNEXT(worms_re, type = 1, facet.var = "Assemblage") +
  facet_wrap(~ Assemblage, scales = "free") +
  labs(y = "Species diversity\n",
       x = "\nNumber of individuals") +
  theme_classic() +
  theme(legend.position = "none",
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.title.y = element_text(size = 14, face = "bold")) +
  scale_colour_manual(values = "blue")
ggsave("rarefac_extrap_curves_species.png", plot = last_plot(), units = "px", dpi = 450, path = "Figures/glmm_worms/Diversity")

# Drawing own sample-size-based R/E curves
df <- fortify(worms_re, type = 1) # Saving curve as dataframe
df.point <- df[which(df$Method == "Observed"),] # Creating object of observed points
df.line <- df[which(df$Method!= "Observed"),] # Creating object of every other point
df.line$Method <- factor(df.line$Method, c("Rarefaction", "Extrapolation")) # Making two linetypes into factor to distinguish rarefied from extrapolated parts

ggplot(df, aes(x = x, y = y, colour = Assemblage)) + 
  geom_point(size = 3, data = df.point) +
  geom_line(aes(linetype = Method), lwd = 1.5, data = df.line, show.legend = FALSE) +
  geom_ribbon(aes(ymin = y.lwr, ymax = y.upr), alpha = 0.1, show.legend = FALSE) +
  labs(colour = " ", 
       x = "\nNumber of individuals",
       y = "Species richness\n") +
  theme_minimal() + 
  theme(axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        legend.text = element_text(size = 14),
        legend.position = "top") +
  scale_colour_manual(values = c("goldenrod","forestgreen","blue"),
                      labels = c("Agricultural","Forested","Industrial")) 
ggsave("rarefac_extrap_curves.png", plot = last_plot(), units = "px", dpi = 450, path = "Figures/glmm_worms/Diversity")

# Visualizing differences in biodiversity metrics
wormy <- read.csv("Input/worms_graph_biodiv.csv")

# Rounding decimals of vector column
wormy$biodiv.3 <- round(wormy$biodiv, 3) 

wormy %>%
  ggplot(aes(x = biodiv_metric, y = biodiv, colour = legacy, group = legacy)) +
  geom_point(size = 2) +
  geom_text_repel(aes(label = biodiv.3), hjust = -1, vjust = -2.7) +
  geom_line(linewidth = 1) +
  labs(x = "\nBiodiversity metric",
       y = "Biodiversity value\n",
       colour = "Historical land-use") +
  theme_classic() +
  theme(axis.text.x = element_text(size = 10, face = "italic"),
        axis.text.y = element_text(size = 10),
        axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12)) + 
  scale_colour_manual(values = c("goldenrod","forestgreen","blue"),
                      labels = c("Agricultural","Forested","Industrial"))
ggsave("worm_biodiv_values_comparison.png", plot = last_plot(), units = "px", dpi = 450, path = "Figures/glmm_worms/Diversity")

