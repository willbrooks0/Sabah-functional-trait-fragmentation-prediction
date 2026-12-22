#
# Dissertation chapter 1 ANALYSIS
# Sabah multi-species occupancy model 
# Dec 8 2025
#
# Will Brooks
####

setwd("~/Desktop/Dissertation/Analysis/Sabah_CH1/")

# Clear environment and load packages ----

rm(list = ls()) # clean environment

library(spOccupancy)
library(tidyverse)
library(ggplot2)
library(GGally)
library(vegan)
library(patchwork)
library(viridis)
library(AICcmodavg)
library(gridExtra)

# Load data ----
load("Data/Sabah_occ_data_package.RData")

# Check colinearity of predictors
covs %>% 
  select(quality_mask_100_buffer,
         fragment_size,
         ed_100_buffer,
         dist_cont,
         tpi) %>% 
  mutate(fragment_size = log(fragment_size)) %>%
  ggpairs(columnLabels = c("ACD (100 m radii)", "Fragment area (log ha)", "Edge density (100 m radii)",  "Isolation (m)", "TPI"))

cor(covs$forestcover_1000_buffer,log(covs$fragment_size))

sabah_frag[["occ.covs"]]$frag_fact <- as.factor(sabah_frag[["occ.covs"]]$fragment_size)

ggsave("Figures/Supplemental/Corr_mat.jpeg",
       device = "jpeg",
       width = 8.2,                     
       height = 8,                     
       dpi = 300    )

sum(covs$fragment_size<10)
sum(covs$fragment_size<100) - sum(covs$fragment_size<10)
sum(covs$fragment_size<2700) - sum(covs$fragment_size<100)
sum(covs$fragment_size>2700)

# Set up multi-species occupancy models ----

# Set things up for all models

det.formula <- ~ scale(effort_AM) + scale(effort_PM) + effort_riverine

# Should be the best one
n.batch <- 400
batch.length <- 25
burn.in <- 5000
n.chains <- 1
n.thin <- 1

# Intercept-only model, but including two control variables, TPI and year
int_only <- spMsPGOcc(occ.formula = ~ scale(tpi) + as.character(year) + (1 | fragment_size) + (1 | transect), 
                    det.formula = det.formula, 
                    data = sabah_frag, 
                    n.batch = n.batch, 
                    batch.length = batch.length,
                    accept.rate = 0.43, 
                    cov.model = "exponential", 
                    NNGP = TRUE, 
                    n.neighbors = 5, 
                    n.burn = burn.in, 
                    n.thin = n.thin, 
                    n.chains = n.chains, 
                    verbose = TRUE, 
                    k.fold = 2,
                    n.omp.threads = 4,
                    k.fold.threads = 4)

# check trace files
plot(int_only$beta.comm.samples, density = FALSE) 

summary(int_only,level = "community")

# Set up list for model set
modList <- list()

modList[["Intercept only"]] <- int_only

modList[["full model - area and edge distance, interaction ACD"]] <- 
  update(int_only, occ.formula = ~ scale(quality_mask_100_buffer) * scale(dist_cont) + scale(dist_edge) + scale(log(fragment_size)) + scale(tpi) + as.character(year) + (1 | fragment_size) + (1 | transect))

modList[["full model - area and edge density, interaction ACD"]] <- 
  update(int_only, occ.formula = ~ scale(quality_mask_100_buffer) * scale(dist_cont) + scale(ed_100_buffer) + scale(log(fragment_size)) + scale(tpi) + as.character(year) + (1 | fragment_size) + (1 | transect))

modList[["full model - area and edge distance, no interaction"]] <- 
  update(int_only, occ.formula = ~ scale(quality_mask_100_buffer) + scale(dist_cont) + scale(dist_edge) + scale(log(fragment_size)) + scale(tpi) + as.character(year) + (1 | fragment_size) + (1 | transect))

modList[["full model - area and edge density, no interaction"]] <- 
  update(int_only, occ.formula = ~ scale(quality_mask_100_buffer) + scale(dist_cont) + scale(ed_100_buffer) + scale(log(fragment_size)) + scale(tpi) + as.character(year) + (1 | fragment_size) + (1 | transect))

modList[["partial model - area"]] <- 
  update(int_only, occ.formula = ~ scale(quality_mask_100_buffer) + scale(log(fragment_size)) + scale(tpi) + as.character(year) + (1 | fragment_size) + (1 | transect))

modList[["partial model - area + dist_edge"]] <- 
  update(int_only, occ.formula = ~ scale(quality_mask_100_buffer) + scale(log(fragment_size)) + scale(dist_edge) + scale(tpi) + as.character(year) + (1 | fragment_size) + (1 | transect))

modList[["partial model - area + ed_100_buffer"]] <- 
  update(int_only, occ.formula = ~ scale(quality_mask_100_buffer) + scale(log(fragment_size)) + scale(ed_100_buffer) + scale(tpi) + as.character(year) + (1 | fragment_size) + (1 | transect))

modList[["partial model - area + dist_edge"]] <- 
  update(int_only, occ.formula = ~ scale(quality_mask_100_buffer) + scale(log(fragment_size)) + scale(dist_edge) + scale(tpi) + as.character(year) + (1 | fragment_size) + (1 | transect))

modList[["partial model - area + dist_cont"]] <- 
  update(int_only, occ.formula = ~ scale(quality_mask_100_buffer) + scale(log(fragment_size)) + scale(dist_cont) + scale(tpi) + as.character(year) + (1 | fragment_size) + (1 | transect))

modList[["partial model - area + dist_cont + interaction"]] <- 
  update(int_only, occ.formula = ~ scale(quality_mask_100_buffer) * scale(dist_cont) + scale(log(fragment_size)) + scale(tpi) + as.character(year) + (1 | fragment_size) + (1 | transect))

# Sanity check: just ACD
modList[["sanity - ACD"]] <- 
  update(int_only, occ.formula = ~ scale(quality_mask_100_buffer) + (1 | fragment_size) + (1 | transect))

# Sanity check: just dist_cont
modList[["sanity - dist_cont"]] <- 
  update(int_only, occ.formula = ~ scale(dist_cont) + (1 | fragment_size) + (1 | transect))

# Sanity check: just dist_edge
modList[["sanity - dist_edge"]] <- 
  update(int_only, occ.formula = ~ scale(dist_edge) + (1 | fragment_size) + (1 | transect))

# Sanity check: just ed_100_buffer
modList[["sanity - ed_100_buffer"]] <- 
  update(int_only, occ.formula = ~ scale(ed_100_buffer) + (1 | fragment_size) + (1 | transect))

# Sanity check: just log(fragment_size)
modList[["sanity - log(fragment_size)"]] <- 
  update(int_only, occ.formula = ~ scale(log(fragment_size)) + (1 | fragment_size) + (1 | transect))

# Sanity check: just forestcover_1000_buffer
modList[["sanity - forestcover_1000_buffer"]] <- 
  update(int_only, occ.formula = ~ scale(forestcover_1000_buffer) + (1 | fragment_size) + (1 | transect))

# Sanity check: just tpi
modList[["sanity - tpi"]] <- 
  update(int_only, occ.formula = ~ scale(tpi) + (1 | fragment_size) + (1 | transect))

# Sanity check: just as.character(year)
# modList[["sanity - as.character(year)"]] <- 
#   update(int_only, occ.formula = ~ as.character(year) + (1 | transect))


# Look at results ----

# Check WAIC
waic_occ <- lapply(modList, waicOcc)

# Sort the list by WAIC
waic_occ_sort <- waic_occ[order(sapply(waic_occ, `[`, 3))]

waic_occ_sort <- lapply(waic_occ_sort, function(x) c(x, x[3] - waic_occ_sort[[1]][3]))
waic_occ_sort

# Re-run best model with multiple chains to ensure convergence, I'm leaving off the interaction for now due to difficulty in interpretation
n.chains <- 3
n.thin <- 4

out <- spMsPGOcc(occ.formula = ~ scale(quality_mask_100_buffer) * scale(dist_cont) + scale(ed_100_buffer) + scale(log(fragment_size)) + scale(tpi) + as.character(year) + (1 | fragment_size) + (1 | transect), 
                 det.formula = det.formula, 
                 data = sabah_frag, 
                 n.batch = n.batch, 
                 batch.length = batch.length,
                 accept.rate = 0.43, 
                 cov.model = "exponential", 
                 NNGP = TRUE, 
                 n.neighbors = 5, 
                 n.burn = burn.in, 
                 n.thin = n.thin, 
                 n.chains = n.chains, 
                 verbose = TRUE, 
                 k.fold = 2)

summary(out,level = "community")

# Posterior predictive check
ppc.ms <- ppcOcc(out, 'chi-squared', group = 1)
summary(ppc.ms)

# Check trace files for community
plot(out$beta.comm.samples, density = FALSE) # Occupancy parameters.

save(waic_occ_sort,
     out,
     # out.area,
     file = paste0("Data/Sabah_occ_",Sys.Date(),".RData"))
