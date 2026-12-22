#
# Dissertation chapter 1 DATA PREPARATION
# Sabah multi-species occupancy model and correlation with dispersal and vision
# Feb 18 2025
#
# Will Brooks
####

setwd("~/Desktop/Dissertation/Analysis/Sabah_CH1")

# Clear environment, load packages, set up functions ----

rm(list = ls()) # clean environment

library(tidyverse)
library(vegan)
library(ggplot2)
library(patchwork)

lowercase_and_replace <- function(text) {
  text <- tolower(text)   # Convert the text to lowercase
  gsub(" ", "_", text)   # Replace spaces with underscores
}

# Load data ----

# avonet, elton, and ritland
avonet <- read.csv("Data/Raw_trait_data/AVONET3_BirdTree.csv")
elton <- read.csv("Data/Raw_trait_data/EltonTraits_guilds.csv")
cleary <- read.csv("Data/Raw_trait_data/Cleary_etal_trophic.csv")  %>%
  select(English.name,Guild)
eye <- read.csv("Data/Raw_trait_data/Ritland_eyes_raw_FINAL.csv") %>% 
  group_by(species_jetz) %>%
  reframe(CT = mean(CT),
          AD = mean(AD))
banding2023 <- read.csv("Data/Raw_trait_data/Borneo2023_banding.csv") 
banding2025 <- read.csv("Data/Raw_trait_data/Borneo2025_Banding_Datasheet.csv") 

# add pigot
# THIS IS A WORK IN PRogRESS I Just wANT to see trends
pigot <- read.csv("Data/Raw_trait_data/Pigot2020.csv")[,c(1,18)] %>%
  mutate(ForagingNiche = if_else(ForagingNiche == "Fugivore glean","Frugivore glean",ForagingNiche))
ausprey <- read.csv("Data/Raw_trait_data/Ausprey_opic.csv")
pigot <- left_join(pigot,ausprey, by = "ForagingNiche")

# Avonet and elton traits
sabah_name_conversion <- read.csv("~/Desktop/Dissertation/Analysis/Sabah_species_names_MASTER.csv") %>%
  filter(Latin_name_ebird_avonet != "NA") %>%
  mutate(Latin_name_arbimon = lowercase_and_replace(Latin_name_arbimon)) %>%
  distinct(Common_name, .keep_all = TRUE)

# Prepping trait data ----

# lm correcting for allometric relationship of tarsus length

# Also trying with my species
plot(log(Tarsus.Length) ~ log(Mass), data = avonet)

lm_tarsus <- lm(log(Tarsus.Length) ~ log(Mass), data = avonet)  
summary(lm_tarsus)

# Add residuals to species
tarsus_mass_resid <- cbind(
  avonet[,1],
  as.numeric(lm_tarsus$residuals)
) %>% #extract residuals to show eye size corrected for mass
  as.data.frame()

colnames(tarsus_mass_resid) <- c("Species3","Tarsus_resid")

# load in my eye measurements from each year 
banding2025_will <- rbind(
  subset(banding2025, Transect == "Soccer field"),
  subset(banding2025, Species %in% c("Black-and-Yellow Broadbill","Green Broadbill","White-bellied Erpornis","Blyth's Paradise Flycatcher","Black-crowned Pitta","Hooded Pitta","Malaysian Blue-banded Kingfisher","Red-bearded Bee-eater"))) %>%
  rbind(subset(banding2025, X. %in% c("823",as.character(552:565))))

eye2023 <- banding2023 %>%
  group_by(Species) %>%
  reframe(eye = mean(Eye_mm,na.rm = TRUE),
          var=var(Eye_mm,na.rm = TRUE)) %>%
  subset(eye != "NaN") 

eye2025 <- banding2025 %>%
  group_by(Species) %>%
  reframe(eye = mean(Eye_mm,na.rm = TRUE),
          var=var(Eye_mm,na.rm = TRUE)) %>%
  subset(eye != "NaN") 

eye_all <- select(banding2023,"Species","Eye_mm") %>%
  rbind(select(banding2025,"Species","Eye_mm")) %>%
  group_by(Species) %>%
  reframe(eye = mean(Eye_mm,na.rm = TRUE)) %>%
  subset(eye != "NaN") 

eye_will <- select(banding2023,"Species","Eye_mm") %>%
  rbind(select(banding2025_will,"Species","Eye_mm")) %>%
  group_by(Species) %>%
  reframe(eye = mean(Eye_mm,na.rm = TRUE),n = n()) %>%
  subset(eye != "NaN") 

year_comp <- full_join(eye2023,eye2025, by = "Species")

# compare all measurements between each year
plot(eye.x ~ eye.y,data=year_comp)
summary(lm(eye.x ~ eye.y,data=year_comp))
# similar but probably not similar enough

# compare variance
mean(eye2023$var,na.rm=TRUE)
mean(eye2025$var,na.rm=TRUE)

# Now try subsetting the data to be the ones that Will definitely measured
eye2025_will <- banding2025_will %>%
  group_by(Species) %>%
  reframe(eye = mean(Eye_mm,na.rm = TRUE)) %>%
  subset(eye != "NaN") 
  
year_comp_will <- full_join(eye2023,eye2025_will, by = "Species")
plot(eye.x ~ eye.y,data=year_comp_will)
summary(lm(eye.x ~ eye.y,data=year_comp_will))
# subsetting to just my measurements is no more similar to my 2023 measurements. Weird.
  

# Now lets see if including the 2025 measurements improves similarity to the ritland eyes
comparison2023 <- eye2023 %>%
  left_join(sabah_name_conversion, by = c("Species" = "Common_name")) %>%
  left_join(eye, by = "species_jetz")
comparison2023 <- comparison2023[!is.na(comparison2023$Latin_name_arbimon), ]

comparison2025 <- eye2025 %>%
  left_join(sabah_name_conversion, by = c("Species" = "Common_name")) %>%
  left_join(eye, by = "species_jetz")
comparison2025 <- comparison2025[!is.na(comparison2025$Latin_name_arbimon), ]

comparison_all <- eye_all %>%
  left_join(sabah_name_conversion, by = c("Species" = "Common_name")) %>%
  left_join(eye, by = "species_jetz")
comparison_all <- comparison_all[!is.na(comparison_all$Latin_name_arbimon), ]

comparison_will <- eye_will %>%
  left_join(sabah_name_conversion, by = c("Species" = "Common_name")) %>%
  left_join(eye, by = "species_jetz")
comparison_will <- comparison_will[!is.na(comparison_will$Latin_name_arbimon), ]

plot(AD ~ eye,comparison2023) # Great relationship
plot(AD ~ eye,comparison2025) # not great relationship
plot(AD ~ eye,comparison_all) # Ok relationship
plot(AD ~ eye,comparison_will) # Great relationship

eye_comparison_plot <- ggplot(comparison_will,aes(x=AD,y=eye)) +
  geom_point() +
  geom_smooth(method = "lm") +
  theme_test() +
  labs(x="Axial eye diameter (mm, Ausprey 2021)",y = "Eye diameter (mm, this study)")

ggsave("Figures/Supplemental/Eye_comparison.jpeg",
       device = "jpeg",
       width = 6,                     
       height = 5,                     
       dpi = 300                       
)

summary(lm(AD ~ eye,comparison2023))
summary(lm(AD ~ eye,comparison_will))

# use the best one
lm_myeye <- lm(AD ~ eye,comparison_will)
summary(lm_myeye)
abline(lm_myeye)

# Check if low n has larger resid from AD
plot(abs(resid(lm_myeye))~na.omit(comparison_will)$n)
# Eh, maybe, but not a huge effect
data.frame(resid(lm_myeye),na.omit(comparison_will)$Species,na.omit(comparison_will)$n)

eye_pred_df <- subset(comparison_will, is.na(AD)) %>% 
  as.data.frame()

# Predict new eye sizes based on my measurements
eye_pred_df$AD <- predict(lm_myeye, eye_pred_df) 

eye <- eye_pred_df %>% 
  select(species_jetz, CT, AD) %>%
  rbind(eye)

# correct for allometric scaling
# set up data
eye_avo <- left_join(eye,avonet, by = c("species_jetz" = "Species3")) 
eye_avo <- eye_avo[!(is.na(eye_avo$Mass)),]

# get mass-eye relationship
lm_em <- lm(log(AD) ~ log(Mass), data = eye_avo)  # fit lm on eye size and log mass
summary(lm_em)
plot(log(AD) ~ log(Mass), data = eye_avo)

eye_plot <- ggplot(eye_avo,aes(x=log(Mass),y=log(AD))) +
  geom_point(alpha=0.2) +
  geom_smooth(method = "lm") +
  theme_test() +
  labs(title = "A. Eye size", x="Mass (log g)",y = "Eye axial diameter (log mm)")

tarsus_plot <- ggplot(avonet,aes(x=log(Mass),y=log(Tarsus.Length))) +
  geom_point(alpha=0.2) +
  geom_smooth(method = "lm") +
  theme_test() +
  labs(title = "A. Tarsus length", x="Mass (log g)",y = "Eye axial diameter (log mm)")

# check if there is eye brightness mass relationship
plot(CT ~ log(Mass), data = eye_avo)

lm_CT <- lm(CT ~ log(Mass), data = eye_avo)  
summary(lm_CT)
abline(lm_CT)

# There is a very slight negative relationship but I don't think worth correcting for

# Also trying with my species
plot(CT ~ log(Mass), data = subset(eye_avo,species_jetz %in% sabah_name_conversion$species_jetz))

lm_CT <- lm(CT ~ log(Mass), data = subset(eye_avo,species_jetz %in% sabah_name_conversion$species_jetz))  
summary(lm_CT)
# Now a slight positive relationship, so I would say it is not notable enough to be important

# Add residuals to species
eye_mass_resid <- cbind(
  eye_avo[,1],
  lm_em$residuals
) %>% #extract residuals to show eye size corrected for mass
  as.data.frame()

colnames(eye_mass_resid) <- c("Species3","Eye_resid")
eye_mass_resid$Eye_resid <- as.numeric(eye_mass_resid$Eye_resid)

# Elton traits data manipulation ----

# Apply Shannon diversity calculation across each row of diet and forstrat
elton_diet <- select(elton, Diet.Inv, Diet.Vend, Diet.Vect, Diet.Vfish, Diet.Scav, Diet.Fruit, Diet.Nect, Diet.Seed, Diet.PlantO)

elton$diet_diversity <- lapply(1:nrow(elton_diet), function(i) {
  vegan::diversity(as.matrix(elton_diet[i, ]), index = "shannon")
}) %>% 
  unlist()

# Average stratum 
elton$strat_mean <- lapply(1:nrow(elton), function(i) {
  values <- c(1, 2, 3, 4)
  weights <- c(elton$ForStrat.ground[i], elton$ForStrat.understory[i], elton$ForStrat.midhigh[i],elton$ForStrat.canopy[i])
  weighted.mean(values, w = weights)
}) %>% 
  unlist()

elton$strat_class <- case_when(
  elton$ForStrat.ground + elton$ForStrat.understory > 65 ~ "low", 
  elton$ForStrat.midhigh + elton$ForStrat.canopy > 65 ~ "high",
  elton$ForStrat.ground + elton$ForStrat.understory < 65 & elton$ForStrat.midhigh + elton$ForStrat.canopy < 65 ~ "general"
)

# Create final trait dataset ----
  
traits <- right_join(avonet, sabah_name_conversion, 
                           by = c("Species3"="species_jetz")) %>%
  left_join(cleary, by = c("Common_name"="English.name")) %>%
  left_join(elton, by = c("Latin_name_elton"="Scientific")) %>%
  left_join(tarsus_mass_resid, by = "Species3") %>%
  left_join(eye_mass_resid, by = "Species3") %>%
  left_join(select(eye,species_jetz,CT), by = c("Species3"="species_jetz")) %>%
  mutate(Binomial = gsub(" ", "_", Species3)) %>%
  left_join(pigot, by = "Binomial") %>% # THIS IS A WORK IN PRogRESS I Just wANT to see trends
  mutate(log_Mass = log(Mass), 
         strat_niche = paste0(strat_class,Trophic.Niche)) %>%
  dplyr::select(Species3,Latin_name_arbimon,Order3,Common_name,
                Hand.Wing.Index,Mass,
                log_Mass,Tarsus_resid,Eye_resid,CT,
                diet_diversity,strat_mean,strat_class,
                ForagingNiche,opic,Guild,
                Habitat,Trophic.Level,Trophic.Niche,Primary.Lifestyle,strat_niche,
                Diet.Inv,Diet.Vend,Diet.Vect,Diet.Vfish,Diet.Vunk,Diet.Scav,Diet.Fruit,Diet.Nect,Diet.Seed,Diet.PlantO,Diet.5Cat,
                ForStrat.ground,ForStrat.understory,ForStrat.midhigh,ForStrat.canopy,ForStrat.aerial,
                Nocturnal) 

write.csv(traits,"Data/Sabah_traits.csv")

