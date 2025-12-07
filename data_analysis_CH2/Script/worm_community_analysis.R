## DATA AND PACKAGES -----------------------------------------------------------

worms <- read.csv("Input/worm_species_data.csv")
worms_env <- read.csv("Input/worm_env_variables.csv")

install.packages(c("tidyverse","vegan","ggrepel"))
my_packages <- c("tidyverse","vegan","ggrepel")
lapply(my_packages, require, character.only = TRUE)

# Breakdown of packages
  # tidyverse: data wrangling, ggplot2
  # vegan: community analysis
  # ggrepel: text labels that don't overlap in ggplot2

## NMDS ORDINATION -------------------------------------------------------------

# Creating new column for site ID
worms <- worms %>%
  mutate(site_id = str_extract(complete_id, "[^-]+"), .before = "complete_id")

# Creating new column for plot ID
worms <- worms %>%
  mutate(plot_id = str_extract(complete_id, "\\b\\w+$"), .before = "complete_id")

# Creating community matrix of sites (rows) by species (columns)
worms_comm_matrix <- worms %>%
  group_by(site_id, sp_code) %>% 
  summarise(n = n() )%>%
  pivot_wider(names_from = sp_code, values_from = n, values_fill = 0) %>%
  as.data.frame()

# Calling rownames in dataframe to sites code and removing first column
rownames(worms_comm_matrix) <- worms_comm_matrix$site_id
worms_comm_matrix <- worms_comm_matrix[,-1]

# Set RNG
set.seed(123) # To obtain the same results each time NMDS is ran for plotting purposes since it involves iterative randomization

# Convert absolute abundances into relative abundances 
worms_comm_matrix <- decostand(worms_comm_matrix, method = "total")

# Create distance matrix
worms_comm_dist <- vegdist(worms_comm_matrix, method = "bray") 
  # The Bray-Curtis distance measure has an upper bound of 1 if two sample units do not share species; otherwise known as dissimilarity

# Transform distance matrix into csv
worms_comm_dist <- as.matrix(worms_comm_dist, labels = TRUE)
write.csv(worms_comm_dist, "Output/worms_comm_dist.csv")

# Load distance matrix
worms_comm_dist <- read.csv("Output/worms_comm_dist.csv")
worms_comm_dist <- worms_comm_dist[-1] # Removing first column of distance matrix

# Run NMDS
worms_comm_NMDS <- metaMDS(worms_comm_dist, k = 2, distance = "bray", wascores = TRUE)
  # An NMDS plots sample units in such a way that the distances among sample units in the ordination space 
  # are in the same rank order as the distances among sample units as measured by the original distance matrix.
  # So, it locates similar sample units near one another and dissimilar sample units far away from one another.
  # It does not seek to maximize the variability associated with individual axes of the ordination, as in the case of a PCoA

worms_comm_NMDS$stress # Indicates a sort of goodness-of-fit
  # Values approaching 0.3 indicate that the ordination is arbitrary
  # Values around or above 0.2 deemed suspect
  # Values equal to or below 0.1 are considered fair, while values equal to or below 0.05 indicate a good fit
  # Stress = 9.55e-05 --> may have insufficient data

# Shepard Plot
stressplot(worms_comm_NMDS) 
  # Shows scatter around the regression between the interpoint distances in the final 
  # configuration (i.e., the distances between each pair of communities) against their original dissimilarities. 
  # Large scatter around the line suggests that original dissimilarities are not well preserved in the reduced number of dimensions.

# Extracting point coordinates
NMDS_coords <- as.data.frame(worms_comm_NMDS$points)

# Calculating species scores
  # We can approximate the location at which each species is most abundant
  # To do so for a given species, we weight the coordinates of all plots by the abundance of that species.
  # The wascores argument already did this whilst generating the NMDS, so just need to call it
sp <- wascores(x = NMDS_coords, w = worms_comm_matrix, expand = TRUE)
sp_scores <- as.data.frame(sp)
sp_scores$sp <- row.names(sp_scores)

# Adding historical land-use to dataframe
NMDS_coords$site <- row.names(NMDS_coords)
NMDS_coords <- NMDS_coords %>%
  mutate(legacy = case_when(
    startsWith(site, "AGR") ~ "Agricultural",
    startsWith(site, "FOR") ~ "Forested",
    startsWith(site, "IND") ~ "Industrial"),
    .after = "site")

# Graphing
ggplot(data = NMDS_coords, aes(x = MDS1, y = MDS2), colour = legacy) +
  geom_point(aes(colour = legacy), size = 2) +
  #geom_text_repel(aes(colour = legacy, label = rownames(NMDS_coords)), max.overlaps = 25,fontface = "italic") +
  geom_point(data = sp_scores, aes(x = MDS1, y = MDS2), size = 2, colour = "magenta2") +
  #geom_text_repel(data = sp_scores, aes(label = rownames(sp_scores)), hjust = -0.7, vjust = -2.3, fontface = "bold") +
  stat_ellipse(aes(colour = legacy, fill = legacy), level = 0.95, geom = "polygon", alpha = 0.25, lwd = 1) +
  theme_minimal() +
  labs(y = "NMDS2", x = "NMDS1", colour = NULL, fill = NULL) + 
  theme(axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        legend.text = element_text(size = 14),
        legend.position = "bottom") + 
  scale_color_manual(values = c("goldenrod","green4","blue3"))
ggsave("nmds_plot.png", plot = last_plot(), units = "px", dpi = 450, path = "Figures/glmm_worms/diversity")

# Note on NMDS and explanatory variables
  # When overlaying explanatory variables onto an NMDS ordination, we are visualizing their relationship 
  # with the reduced dimensionality of the ordination space, not with the original distance matrix
  # In contrast, analytical techniques such as PERMANOVA quantify the relationship between explanatory variables and the distance matrix derived directly from the data


## PERMANOVA -------------------------------------------------------------------

# A word on this non-parametric multivariate test
  # H0: The centroids of the groups, as defined in the space of the chosen resemblance measure, are equivalent for all groups
  # A rejection of the null hypothesis means that either the centroid and/or the spread of the objects is different between the groups
  # If fail to reject, then "There are no differences in the composition and/or relative abundances of organisms of different species (variables) in samples from different groups or treatments“

worms_perma <- adonis2(worms_comm_dist ~ legacy + soil_ph + soil_temp + soil_moist, data = worms_env, method = "bray")
worms_perma
  # No significant value (p-value = 0.58), fail to reject null
  # --> Earthworm communities do not significantly differ in the centroid of their groups given historical land-use


## ANOSIM ----------------------------------------------------------------------

# Null hypothesis: the similarity between sites is greater than or equal to the similarity within each site
worms_ano <- anosim(worms_comm_dist, worms_env$legacy, distance = "bray", permutations = 999)
worms_ano
  # Significance (p-value) = 0.42 --> fail to reject; there is a statistically no significant difference in the earthworm communities between historical land-uses
  # R statistic = -0.003
  # An R value close to 1 suggests dissimilarity between groups while an R value close to 0 suggests an even distribution of high and low ranks within and between groups

