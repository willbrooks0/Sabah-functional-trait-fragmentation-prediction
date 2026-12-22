#
# Dissertation chapter 1 ANALYSIS
# Sabah post hoc LMs looking at traits
# Jan 9 2026
#
# Will Brooks
####

setwd("~/Desktop/Dissertation/Analysis/Sabah_CH1/")

# Clear environment and load packages ----

rm(list = ls()) # clean environment

library(MCMCglmm)
library(ape)
library(phytools)
library(tidyverse)
library(ggplot2)

# Load data ----
load("Data/Sabah_occ_2026-03-06.RData")

# load latin name conversion
latin <- read.csv("~/Desktop/Dissertation/Analysis/Sabah_species_names_MASTER.csv") %>% unique()
latin$Latin.name2 <- tolower(sub(" ", "_", latin$Latin_name_arbimon))
latin$Latin.name2 <- sub(" ", "_", latin$Latin.name2)
latin$Latin.name2 <- sub(" ", "_", latin$Latin.name2)
latin$species_jetz <- sub(" ", "_", latin$species_jetz)

# load model output for full model
ms.res <- as.data.frame(out$beta.samples) 

# Data setup ---- 

# Select betas
betas_no_int <- ms.res[,-grep(":", colnames(ms.res))]

cover_betas <- betas_no_int[,grep("log\\(fragment_size\\)", colnames(betas_no_int))]
colnames(cover_betas) <- gsub("scale\\(log\\(fragment_size\\)\\)-", "", colnames(cover_betas))

quality_betas <- betas_no_int[,grep("quality_mask_100_buffer", colnames(betas_no_int))]
colnames(quality_betas) <- gsub("scale\\(quality_mask_100_buffer\\)-", "", colnames(quality_betas))

ed_betas <- betas_no_int[,grep("ed_100_buffer", colnames(betas_no_int))]
colnames(ed_betas) <- gsub("scale\\(ed_100_buffer\\)-", "", colnames(ed_betas))

# Generate new betas that are the response at low habitat quality (-1 sd)
int_betas <- ms.res[,grep(":", colnames(ms.res))]
dist_betas <- betas_no_int[,grep("dist_cont", colnames(betas_no_int))]
dist_low_betas <- dist_betas - int_betas
colnames(dist_low_betas) <- gsub("scale\\(dist_cont\\)-", "", colnames(dist_betas))

# Format data for models

cover_means <- colMeans(cover_betas) %>%
  as.data.frame() %>%
  rownames_to_column() %>%
  rename_with(.cols=2,~"cover_means")

quality_means <- colMeans(quality_betas) %>%
  as.data.frame() %>%
  rownames_to_column() %>%
  rename_with(.cols=2,~"quality_means")

ed_means <- colMeans(ed_betas) %>%
  as.data.frame() %>%
  rownames_to_column() %>%
  rename_with(.cols=2,~"ed_means")

dist_means <- colMeans(dist_low_betas) %>%
  as.data.frame() %>%
  rownames_to_column() %>%
  rename_with(.cols=2,~"dist_means")

combined_df <- cover_means %>% 
  merge(quality_means,by="rowname") %>%
  merge(ed_means,by="rowname") %>%
  merge(dist_means,by="rowname") %>%
  left_join(latin,by=c("rowname"="Latin.name2"))

# prepare data for mcmcglmm ----

# phylogenetic tree
treefile <- read.nexus("Data/tree-pruner-9d4bb29a-881b-49f7-9d0e-e1fee526d4b4/output.nex")
consensus <- consensus.edges(treefile, consensus.tree = consensus(treefile, p = 0.5))

consensus2 <- drop.tip(consensus, subset(combined_df,is.na(cover_means))$species_jetz)
consensus2$node.label <- NULL
consensus2 <- ape::root(
  consensus2,
  outgroup = c("Argusianus_argus"),
  resolve.root = TRUE
)
consensus_ultra <- chronos(consensus2, lambda = 0)

# Run models for light ----

K <- 500   # number of subsamples

# Subsample posterior distribution from ch 1
cover_samples <- cover_betas[sample(1:nrow(cover_betas), K), ]
quality_samples <- quality_betas[sample(1:nrow(quality_betas), K), ]
ed_samples <- ed_betas[sample(1:nrow(ed_betas), K), ]
dist_samples <- dist_low_betas[sample(1:nrow(dist_low_betas), K), ]

# Make covariate sets for different taxonomic groups

traits <- read.csv("Data/Sabah_traits.csv")

covs <- traits %>%
  right_join(combined_df,by=c("Latin_name_arbimon"="rowname")) %>%
  mutate(Eye_resid = as.numeric(Eye_resid)) %>%
  arrange(factor(Latin_name_arbimon, levels = 
                   colnames(quality_betas))) %>%
  subset(Nocturnal == 0)  

covs.pass <- covs %>% 
  subset(Order3 == "Passeriformes") 

consensus.pass <- keep.tip(consensus_ultra, covs.pass$species_jetz)

covs.eye <- covs %>% 
  subset(!(is.na(Eye_resid)))

consensus.eye <- keep.tip(consensus_ultra, covs.eye$species_jetz)

covs.pass.eye <- covs.pass %>% 
  subset(!(is.na(Eye_resid)))

consensus.pass.eye <- keep.tip(consensus_ultra, covs.pass.eye$species_jetz)

# Define some functions for post hoc LMs ----

# model fitting function

posthocLM_phylo <- function(betas, df, phylo, trait_list) {

  # Make inverse phylogenetic matrix 
  invA <- inverseA(phylo)
  
  # Set priors 
  prior <- list(
    G = list(G1 = list(V = 1, nu = 1)),   
    R = list(V = 1, nu = 1)               
  )
  
  # Run separate models with scaled covs if numeric
  modList <- list()
  
  for (trait in trait_list) { 
    
    if (!is.numeric(df[,trait])) { # determine if trait is numeric
      
      form <- as.formula(paste0("beta ~ ", trait)) # If not, make formula not scaled
      
    } else {
      
      form <- as.formula(paste0("beta ~ scale(", trait, ")")) # if it is, z scale it
      
    }
    
results_list <- list()

for (k in 1:K) {
  
  temp <- df
  temp$beta <- as.numeric(as.vector(betas[k, df$Latin_name_arbimon]))   # set response to the k-th posterior sample
  
  results_list[[k]] <- MCMCglmm(
    form,                        
    random = ~ species_jetz,           
    ginverse = list(species_jetz = invA$Ainv),
    data = temp,
    family = "gaussian",
    prior = prior,
    nitt = 13000,
    burnin = 3000,
    thin = 10
  )
}

results <- lapply(results_list, function(m) m$Sol)
results <- lapply(results, as.data.frame)
modList[[trait]] <- bind_rows(results)
  }
  
  # output model list
  modList
}

# define function that runs post hoc lms for supplied trait list
posthocLM_traits <- function(betas, species_set,trait_list) {
  
  # Run separate models with scaled covs if numeric
  modList <- list()
  
  for (trait in trait_list) { 
    
    if (!is.numeric(lm.data$covs[[trait]])) { # determine if trait is numeric
      
      form <- as.formula(paste0("~ ", trait)) # If not, make formula not scaled
      
    } else {
      
      form <- as.formula(paste0("~ scale(", trait, ")")) # if it is, z scale it
      
    }
    
    # run model with supplied formula
    modList[[trait]] <- postHocLM(formula = form,
                                  data = lm.data,
                                  verbose = FALSE,
                                  n.chains = 3)
  }
  
  # output model list
  modList
}

# define function that plots caterpillar plot for posthocLMs
posthocLM_coef_plot <- function(lm_out_list) {
  
  coeffs <- data.frame()
  
  for (lm in 1:length(lm_out_list)) {
    
    df <- as.data.frame(lm_out_list[[lm]])
    
    if (ncol(df) < 3) { # Run for continuous variables (less than two coefficients)
      df2 <- data.frame(
        var = names(lm_out_list)[lm],
        mean = mean(df[,2]),
        low95 = quantile(df[,2], probs = 0.025),
        low80 = quantile(df[,2], probs = 0.1),
        high80 = quantile(df[,2], probs = 0.9),
        high95 = quantile(df[,2], probs = 0.975)
      )
      coeffs <- rbind(coeffs,df2)
    } else { # Categorical have more than two
    df2 <- data.frame(
      var = colnames(df[,c(1:ncol(df))]),
      mean = c(mean(df[,1]),sapply(df[,1]+df[,2:ncol(df)],mean)),
      low95 = c(quantile(df[,1], probs = 0.025),sapply(df[,1] + df[,2:ncol(df)], quantile, probs = 0.025)),
      low80 = c(quantile(df[,1], probs = 0.1),sapply(df[,1] + df[,2:ncol(df)], quantile, probs = 0.25)),
      high80 = c(quantile(df[,1], probs = 0.9),sapply(df[,1] + df[,2:ncol(df)], quantile, probs = 0.75)),
      high95 = c(quantile(df[,1], probs = 0.975),sapply(df[,1] + df[,2:ncol(df)], quantile, probs = 0.975))
    )
    coeffs <- rbind(coeffs,df2)
    } 
  }   
  coeffs
}

# subtract estimates for categorical vars
posterior_contrast <- function(lm_out, col1, col2) {
  df <- as.data.frame(lm_out)
  df[,col1] - df[,col2]
}

# set trait list for non eye size dataset
traits_no_Ritland <- c("Tarsus_resid",
                       "Hand.Wing.Index",
                       "diet_diversity",
                       "Diet.Inv", # Possibly remove?
                       "log_Mass",
                       "Trophic.Niche",
                       "strat_class"
) # add tail length or bill length?

# Set up list of all betas for occupancy responses
betas <- list(cover = cover_samples, 
              dist = dist_samples, 
              ed = ed_samples, 
              quality = quality_samples)

# Post hoc LMs, all species ----

# Run for all traits, all species
lms_allsp_noeye_list <- list()

for (beta in names(betas)) {
  lms_allsp_noeye_list[[beta]] <- posthocLM_phylo(betas = betas[[beta]], # Run lms
                                                 df = covs,
                                                 phylo = consensus_ultra,
                                                 trait_list = traits_no_Ritland)
}
lms_allsp_noeye <- lapply(lms_allsp_noeye_list,posthocLM_coef_plot) %>%
  bind_rows(.id = "name")

# Run for eye size, all species
lms_allsp_eye_list <- list()

for (beta in names(betas)) {
  lms_allsp_eye_list[[beta]] <- posthocLM_phylo(betas = betas[[beta]], # Run lms
                                                 df = covs.eye,
                                                 phylo = consensus.eye,
                                                   trait_list = "Eye_resid")
}
lms_allsp_eye <- lapply(lms_allsp_eye_list,posthocLM_coef_plot) %>%
  bind_rows(.id = "name")

# Combine results
lms_allsp <- rbind(lms_allsp_noeye,lms_allsp_eye)
lms_allsp[c(6,20,34,48),2] <- "Trophic.NicheAquatic.predator" # Make sure to adjust this if the numer of traits are changed
lms_allsp[c(12,26,40,54),2] <- "strat_classgeneral" # Make sure to adjust this if the numer of traits are changed

# Post hoc LMs, Passeriformes ----

# Passeriformes, not eye size
lms_pass_noeye_list <- list()

for (beta in names(betas)) {
  lms_pass_noeye_list[[beta]] <- posthocLM_phylo(betas = betas[[beta]], # Run lms
                                                  df = covs.pass,
                                                  phylo = consensus.pass,
                                                   trait_list = traits_no_Ritland)
}
lms_pass_noeye <- lapply(lms_pass_noeye_list,posthocLM_coef_plot) %>%
  bind_rows(.id = "name")

# Eye size, passeriformes
lms_pass_eye_list <- list()

for (beta in names(betas)) {
  lms_pass_eye_list[[beta]] <- posthocLM_phylo(betas = betas[[beta]], # Run lms
                                                df = covs.pass.eye,
                                                phylo = consensus.pass.eye,
                                                 trait_list = "Eye_resid")
}
lms_pass_eye <- lapply(lms_pass_eye_list,posthocLM_coef_plot) %>%
  bind_rows(.id = "name")

# Combine results
lms_pass <- rbind(lms_pass_noeye,lms_pass_eye)
lms_pass[c(6,19,32,45),2] <- "Trophic.NicheAquatic.predator" # Make sure to adjust this if the numer of traits are changed
lms_pass[c(11,24,37,50),2] <- "strat_classgeneral" # Make sure to adjust this if the numer of traits are changed

# posterior contrast for categories ---- 

# Area and statum

all_contrast_area_strat <- posterior_contrast(lms_allsp_noeye_list$cover$strat_class,
                                              "strat_classhigh",
                                              "strat_classlow")
mean(all_contrast_area_strat)
quantile(all_contrast_area_strat,0.025)
quantile(all_contrast_area_strat,0.975)
quantile(all_contrast_area_strat,0.1)
quantile(all_contrast_area_strat,0.9)

pass_contrast_area_strat <- posterior_contrast(lms_pass_noeye_list$cover$strat_class,
                                               "strat_classhigh",
                                               "strat_classlow")
mean(pass_contrast_area_strat)
quantile(pass_contrast_area_strat,0.025)
quantile(pass_contrast_area_strat,0.1)
quantile(all_contrast_area_strat,0.9)

# Quality and stratum

all_contrast_acd_strat <- posterior_contrast(lms_allsp_noeye_list$quality$strat_class,
                                              "strat_classhigh",
                                              "strat_classlow")
mean(all_contrast_acd_strat)
quantile(all_contrast_acd_strat,0.025)
quantile(all_contrast_acd_strat,0.1)

pass_contrast_quality_strat <- posterior_contrast(lms_pass_noeye_list$quality$strat_class,
                   "strat_classhigh",
                   "strat_classlow")
mean(pass_contrast_quality_strat)
quantile(pass_contrast_quality_strat,0.025)
quantile(pass_contrast_quality_strat,0.1)
quantile(pass_contrast_quality_strat,0.9)

# Distance and strat

all_contrast_dist_strat <- posterior_contrast(lms_allsp_noeye_list$dist$strat_class,
                                               "strat_classhigh",
                                               "strat_classlow")
mean(all_contrast_dist_strat)
quantile(all_contrast_dist_strat,0.025)
quantile(all_contrast_dist_strat,0.1)

pass_contrast_dist_strat <- posterior_contrast(lms_pass_noeye_list$dist$strat_class,
                                                    "strat_classhigh",
                                                    "strat_classlow")
mean(pass_contrast_dist_strat)
quantile(pass_contrast_dist_strat,0.025)
quantile(pass_contrast_dist_strat,0.1)

# Trophic niche and area

all_contrast_area_trophic1 <- posterior_contrast(lms_allsp_noeye_list$cover$Trophic.Niche,
                                                  "Trophic.NicheFrugivore",
                                                  "Trophic.NicheOmnivore")
mean(all_contrast_area_trophic1)
quantile(all_contrast_area_trophic1,0.025)
quantile(all_contrast_area_trophic1,0.1)

all_contrast_area_trophic2 <- posterior_contrast(lms_allsp_noeye_list$cover$Trophic.Niche,
                                                 "Trophic.NicheFrugivore",
                                                 "Trophic.NicheVertivore")
mean(all_contrast_area_trophic2)
quantile(all_contrast_area_trophic2,0.025)
quantile(all_contrast_area_trophic2,0.1)

all_contrast_area_trophic3 <- posterior_contrast(lms_allsp_noeye_list$cover$Trophic.Niche,
                                                 "Trophic.NicheInvertivore",
                                                 "Trophic.NicheVertivore")
mean(all_contrast_area_trophic3)
quantile(all_contrast_area_trophic3,0.025)
quantile(all_contrast_area_trophic3,0.1)

all_contrast_area_trophic4 <- posterior_contrast(lms_allsp_noeye_list$cover$Trophic.Niche,
                                                 "Trophic.NicheInvertivore",
                                                 "Trophic.NicheOmnivore")
mean(all_contrast_area_trophic4)
quantile(all_contrast_area_trophic4,0.025)
quantile(all_contrast_area_trophic4,0.1)

pass_contrast_area_trophic1 <- posterior_contrast(lms_pass_noeye_list$cover$Trophic.Niche,
                                                 "Trophic.NicheInvertivore",
                                                 "Trophic.NicheOmnivore")
mean(pass_contrast_area_trophic1)
quantile(all_contrast_area_trophic3,0.025)
quantile(all_contrast_area_trophic3,0.1)

# Check trophic niche of all species to acd

all_contrast_acd_niche1 <- posterior_contrast(lms_allsp_noeye_list$quality$Trophic.Niche,
                                              "Trophic.NicheInvertivore",
                                              "Trophic.NicheVertivore")
mean(all_contrast_acd_niche1)
quantile(all_contrast_acd_niche1,0.025)
quantile(all_contrast_acd_niche1,0.1)

all_contrast_acd_niche2 <- posterior_contrast(lms_allsp_noeye_list$quality$Trophic.Niche,
                                             "Trophic.NicheInvertivore",
                                             "Trophic.NicheOmnivore")
mean(all_contrast_acd_niche2)
quantile(all_contrast_acd_niche2,0.025)
quantile(all_contrast_acd_niche2,0.1)

pass_contrast_acd_trophic1 <- posterior_contrast(lms_pass_noeye_list$quality$Trophic.Niche,
                                                  "Trophic.NicheInvertivore",
                                                  "Trophic.NicheOmnivore")
mean(pass_contrast_acd_trophic1)
quantile(pass_contrast_acd_trophic1,0.025)
quantile(pass_contrast_acd_trophic1,0.1)

# Save everything ----

save(lms_allsp_noeye_list,
     lms_allsp_eye_list,
     lms_pass_noeye_list,
     lms_pass_eye_list,
     lms_allsp,
     lms_pass,
     all_contrast_area_strat,
     pass_contrast_area_strat,
     pass_contrast_quality_strat,
     pass_contrast_dist_strat,
     all_contrast_area_trophic2,
     all_contrast_acd_niche2,
     file = "Data/Sabah_trait_lms_summary.RData")

