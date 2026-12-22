#
# Dissertation chapter 1 ANALYSIS
# Sabah multi-species occupancy model and correlation with dispersal and vision
# Feb 24 2025
#
# Will Brooks
####

setwd("~/Desktop/Dissertation/Analysis/Sabah_CH1/")

# Clear environment and load packages ----

rm(list = ls()) # clean environment

library(spOccupancy)
library(tidyverse)
library(ggplot2)
library(ggtree)
library(ggtreeExtra)
library(ape)
library(phytools)
library(ggnewscale)
library(ggridges)


library(GGally)
library(vegan)
library(patchwork)
library(viridis)
library(AICcmodavg)
library(gridExtra)

# Load data ----
load("Data/Sabah_occ_data_package.RData")
load("Data/Sabah_occ_2026-09-17.RData")

# Write table ----

write.csv(t(as.data.frame(waic_occ_sort)), "Figures/Table1.csv")

# Set up plotting functions ----

# Define plotting function
plot_predict_comm <- function(input_dat, habitat, model_coef) {
  
  betas_no_int <- model_coef[,-grep(":", colnames(model_coef))]
  betas <- betas_no_int[,1]
  betas2 <- betas_no_int[,grep(habitat, colnames(betas_no_int))]
  
  hab = input_dat$occ.covs[,habitat]
  
  x_values <- seq(min(scale(hab)), 
                  max(scale(hab)), 
                  length.out = 1000)
  
  # Create a matrix to store the predictions
  posterior_predictions <- matrix(NA, nrow = length(x_values), ncol = length(betas2))
  
  # Fill the matrix with predictions
  for (i in 1:length(model_coef[,1])) {
    posterior_predictions[, i] <- betas[i] + betas2[i] * x_values
  }
  
  # Compute the mean, lower, and upper credible intervals
  mean_predictions <- apply(posterior_predictions, 1, mean)
  lower_ci <- apply(posterior_predictions, 1, quantile, probs = 0.025)
  upper_ci <- apply(posterior_predictions, 1, quantile, probs = 0.975)
  
  # Convert to probability scale
  mean_prob <- 1 / (1 + exp(-mean_predictions))
  lower_ci_prob <- 1 / (1 + exp(-lower_ci))
  upper_ci_prob <- 1 / (1 + exp(-upper_ci))
  
  # Create a data frame for ggplot
  prediction_df <- data.frame(
    x = x_values,
    mean = mean_prob,
    lower = lower_ci_prob,
    upper = upper_ci_prob
  )
  
  ggplot() +
    geom_line(data = prediction_df, mapping = aes(x = x * sd(hab) + mean(hab), 
                                                  y = mean), 
              color = "#3D914E", linewidth = 1) +
    geom_ribbon(data = prediction_df, mapping = aes(x = x * sd(hab) + mean(hab), 
                                                    ymin = lower, ymax = upper), 
                color = "#3D914E", fill = "#3D914E", linetype = "dashed", alpha = 0.3) +
    theme_test()
  
}

plot_predict_comm_log <- function(input_dat, habitat, model_coef) {
  
  betas_no_int <- model_coef[,-grep(":", colnames(model_coef))]
  betas <- betas_no_int[,1]
  betas2 <- betas_no_int[,grep(habitat, colnames(betas_no_int))]
  
  hab = log(input_dat$occ.covs[,habitat])
  
  x_values <- seq(min(scale(hab)), 
                  max(scale(hab)), 
                  length.out = 1000)
  
  # Create a matrix to store the predictions
  posterior_predictions <- matrix(NA, nrow = length(x_values), ncol = length(betas2))
  
  # Fill the matrix with predictions
  for (i in 1:length(model_coef[,1])) {
    posterior_predictions[, i] <- betas[i] + betas2[i] * x_values
  }
  
  # Compute the mean, lower, and upper credible intervals
  mean_predictions <- apply(posterior_predictions, 1, mean)
  lower_ci <- apply(posterior_predictions, 1, quantile, probs = 0.025)
  upper_ci <- apply(posterior_predictions, 1, quantile, probs = 0.975)
  
  # Convert to probability scale
  mean_prob <- 1 / (1 + exp(-mean_predictions))
  lower_ci_prob <- 1 / (1 + exp(-lower_ci))
  upper_ci_prob <- 1 / (1 + exp(-upper_ci))
  
  # Create a data frame for ggplot
  prediction_df <- data.frame(
    x = x_values,
    mean = mean_prob,
    lower = lower_ci_prob,
    upper = upper_ci_prob
  )
  
  ggplot() +
    geom_line(data = prediction_df, mapping = aes(x = x * sd(hab) + mean(hab), 
                                                  y = mean), 
              color = "#3D914E", linewidth = 1) +
    geom_ribbon(data = prediction_df, mapping = aes(x = x * sd(hab) + mean(hab), 
                                                    ymin = lower, ymax = upper), 
              color = "#3D914E", fill = "#3D914E", linetype = "dashed", alpha = 0.3) +
    theme_test()
  
}

plot_predict_sp <- function(array_sum, input_dat, species, habitat, model_coef) {
  
  betas_no_int <- model_coef[,-grep(":", colnames(model_coef))]
  betas <- betas_no_int[, grep(species, colnames(betas_no_int))]
  betas2 <- betas[,grep(habitat, colnames(betas))]
  
  freqs <- data.frame(
    present = array_sum[rownames(array_sum) == species,],
    hab = input_dat$occ.covs[,habitat]
  )
  
  freqs$present = if_else(freqs$present > 0,1,0)
  
  x_values <- seq(min(scale(freqs$hab)), 
                  max(scale(freqs$hab)), 
                  length.out = 1000)
  
  # Create a matrix to store the predictions
  posterior_predictions <- matrix(NA, nrow = length(x_values), ncol = length(betas2))
  
  # Fill the matrix with predictions
  for (i in 1:length(model_coef[,1])) {
    posterior_predictions[, i] <- betas[i,1] + betas2[i] * x_values
  }
  
  # Compute the mean, lower, and upper credible intervals
  mean_predictions <- apply(posterior_predictions, 1, mean)
  lower_ci <- apply(posterior_predictions, 1, quantile, probs = 0.025)
  upper_ci <- apply(posterior_predictions, 1, quantile, probs = 0.975)
  
  # Convert to probability scale
  mean_prob <- 1 / (1 + exp(-mean_predictions))
  lower_ci_prob <- 1 / (1 + exp(-lower_ci))
  upper_ci_prob <- 1 / (1 + exp(-upper_ci))
  
  # Create a data frame for ggplot
  prediction_df <- data.frame(
    x = x_values,
    mean = mean_prob,
    lower = lower_ci_prob,
    upper = upper_ci_prob
  )
  
  binned_freqs <- data.frame(cov = freqs$hab,
                             present = freqs$present) %>% 
    mutate(cutVol = 
             cut(cov, 4)) %>% # Cut into six bins
    group_by(cutVol) %>%
    summarize(cov = mean(cov),
              prop = mean(present)) 
  
  plot <- ggplot() +
    geom_point(mapping = aes(
      x = freqs$hab),
      y = freqs$present,
      alpha = 0.2) +
    geom_point(data = binned_freqs,
               mapping = aes(
                 x = cov,
                 y = prop
               ),
               size = 3,
               color = "darkblue") +
    geom_line(data = prediction_df, mapping = aes(x = x * sd(freqs$hab) + mean(freqs$hab), 
                                                  y = mean), color = "gray",alpha = 0.5) +
    geom_ribbon(data = prediction_df, mapping = aes(x = x * sd(freqs$hab) + mean(freqs$hab), 
                                                    ymin = lower, ymax = upper), 
                fill = "darkgray", alpha = 0.2) +
    theme_minimal() + 
    ylim(0, 1)
  plot
  
}

plot_predict_sp_log <- function(array_sum, input_dat, species, habitat, model_coef) {
  
  betas_no_int <- model_coef[,-grep(":", colnames(model_coef))]
  betas <- betas_no_int[, grep(species, colnames(betas_no_int))]
  betas2 <- betas[,grep(habitat, colnames(betas))]
  
  freqs <- data.frame(
    present = array_sum[rownames(array_sum) == species,],
    hab = log(input_dat$occ.covs[,habitat])
  )
  
  freqs$present = if_else(freqs$present > 0,1,0)
  
  x_values <- seq(min(scale(freqs$hab)), 
                  max(scale(freqs$hab)), 
                  length.out = 1000)
  
  # Create a matrix to store the predictions
  posterior_predictions <- matrix(NA, nrow = length(x_values), ncol = length(betas2))
  
  # Fill the matrix with predictions
  for (i in 1:length(model_coef[,1])) {
    posterior_predictions[, i] <- betas[i,1] + betas2[i] * x_values
  }
  
  # Compute the mean, lower, and upper credible intervals
  mean_predictions <- apply(posterior_predictions, 1, mean)
  lower_ci <- apply(posterior_predictions, 1, quantile, probs = 0.025)
  upper_ci <- apply(posterior_predictions, 1, quantile, probs = 0.975)
  
  # Convert to probability scale
  mean_prob <- 1 / (1 + exp(-mean_predictions))
  lower_ci_prob <- 1 / (1 + exp(-lower_ci))
  upper_ci_prob <- 1 / (1 + exp(-upper_ci))
  
  # Create a data frame for ggplot
  prediction_df <- data.frame(
    x = x_values,
    mean = mean_prob,
    lower = lower_ci_prob,
    upper = upper_ci_prob
  )
  
  binned_freqs <- data.frame(cov = freqs$hab,
                             present = freqs$present) %>% 
    mutate(cutVol = 
             cut(cov, 4)) %>% # Cut into four bins
    group_by(cutVol) %>%
    summarize(cov = mean(cov),
              prop = mean(present)) 
  
  plot <- ggplot() +
    geom_point(mapping = aes(
      x = freqs$hab),
      y = freqs$present,
      alpha = 0.2) +
    geom_point(data = binned_freqs,
               mapping = aes(
                 x = cov,
                 y = prop
               ),
               size = 3,
               color = "darkblue") +
    geom_line(data = prediction_df, mapping = aes(x = x * sd(freqs$hab) + mean(freqs$hab), 
                                                  y = mean), color = "gray",alpha = 0.5) +
    geom_ribbon(data = prediction_df, mapping = aes(x = x * sd(freqs$hab) + mean(freqs$hab), 
                                                    ymin = lower, ymax = upper), 
                fill = "darkgray", alpha = 0.2) +
    theme_minimal() + 
    ylim(0, 1)
  plot
  
}

# Forest plot community responses ----

ms.res.comm <- as.data.frame(out$beta.comm.samples)

# Remove interaction
betas_no_int <- ms.res.comm[,-grep(":", colnames(ms.res.comm))]
betas <- betas_no_int[,1]

acd_beta <- betas_no_int[,grep("quality_mask_100_buffer", colnames(betas_no_int))]
area_beta <- betas_no_int[,grep("fragment_size", colnames(betas_no_int))]
ed_beta <- betas_no_int[,grep("ed_100_buffer", colnames(betas_no_int))]
dist_beta <- betas_no_int[,grep("dist_cont", colnames(betas_no_int))]
int_beta <- ms.res.comm[,grep(":", colnames(ms.res.comm))]

plot.dat.forest <- 
  data.frame(ACD = acd_beta,
           Area = area_beta,
           Edge = ed_beta,
           Isol = dist_beta,
           Int = int_beta) %>%
  pivot_longer(1:5)

plot.dat.forest <- plot.dat.forest %>%
  mutate(
    name = factor(
      name,
      levels = c("Int", "Isol", "Edge", "ACD", "Area"),
      labels = c(
        "Interaction ACD X Isolation",
        "Isolation",
        "Edge density",
        "ACD",
        "Area"
      )
    )
  )

summary_dat <- plot.dat.forest %>%
  group_by(name) %>%
  summarise(
    estimate = median(value),
    lower = quantile(value, 0.025),
    upper = quantile(value, 0.975)
  )

model_coefs <- 
  ggplot(plot.dat.forest, aes(x = value, y = name, fill = name)) +
  
  geom_density_ridges(
    color = "grey40",
    alpha = 0.8,
    scale = 1.1,
    rel_min_height = 0.01
  ) +
  
  geom_errorbar(
    data = summary_dat,
    aes(
      x = estimate,
      xmin = lower,
      xmax = upper,
      y = name
    ),
    width = 0.15,
    linewidth = 0.8
  ) +
  
  geom_point(
    data = summary_dat,
    aes(x = estimate, y = name),
    size = 2
  ) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey50"
  ) +
  
  theme_classic() +
  labs(
    x = "Posterior estimate",
    y = NULL
  ) + 
  theme(legend.position = "none") + 
  scale_fill_viridis_d()

# Plot community responses ----

ms.res.comm <- as.data.frame(out$beta.comm.samples)

(acd.comm <- plot_predict_comm(sabah_frag, "quality_mask_100_buffer", ms.res.comm) +
  labs(title = "A. ACD",
       x = "ACD (Mg C/ha)",
       y = "Occupancy probability")
)

# Get marginal effects
pred40 <- mean(ms.res.comm$`(Intercept)`) + mean(ms.res.comm$`scale(quality_mask_100_buffer)`) * (40 - mean(sabah_frag$occ.covs$quality_mask_100_buffer))/ sd(sabah_frag$occ.covs$quality_mask_100_buffer)
pred100 <- mean(ms.res.comm$`(Intercept)`) + mean(ms.res.comm$`scale(quality_mask_100_buffer)`) * (100 - mean(sabah_frag$occ.covs$quality_mask_100_buffer))/ sd(sabah_frag$occ.covs$quality_mask_100_buffer)
prob40 <- 1 / (1 + exp(-pred40))
prob100 <- 1 / (1 + exp(-pred100))
(prob100 - prob40)/prob40


(area.comm <- plot_predict_comm_log(sabah_frag, "fragment_size", ms.res.comm) +
  labs(title = "B. Fragment size",
       x = "Fragment area (log hectares)",
       y = "Occupancy probability")
)

# Get marginal effects
pred10 <- mean(ms.res.comm$`(Intercept)`) + mean(ms.res.comm$`scale(log(fragment_size))`) * (log(10) - mean(log(sabah_frag$occ.covs$fragment_size)))/ sd(log(sabah_frag$occ.covs$fragment_size))
pred100 <- mean(ms.res.comm$`(Intercept)`) + mean(ms.res.comm$`scale(log(fragment_size))`) * (log(100) - mean(log(sabah_frag$occ.covs$fragment_size)))/ sd(log(sabah_frag$occ.covs$fragment_size))
prob10 <- 1 / (1 + exp(-pred10))
prob100 <- 1 / (1 + exp(-pred100))
(prob100 - prob10)/prob10

(edge.comm <- plot_predict_comm(sabah_frag, "ed_100_buffer", ms.res.comm) +
  labs(title = "C. Edge",
       x = "Edge density (m/ha)",
       y = "Occupancy probability")
)

# Get marginal effects
pred0 <- mean(ms.res.comm$`(Intercept)`) + mean(ms.res.comm$`scale(ed_100_buffer)`) * (0 - mean(sabah_frag$occ.covs$ed_100_buffer))/ sd(sabah_frag$occ.covs$ed_100_buffer)
pred100 <- mean(ms.res.comm$`(Intercept)`) + mean(ms.res.comm$`scale(ed_100_buffer)`) * (100 - mean(sabah_frag$occ.covs$ed_100_buffer))/ sd(sabah_frag$occ.covs$ed_100_buffer)
prob0 <- 1 / (1 + exp(-pred0))
prob100 <- 1 / (1 + exp(-pred100))
(prob100 - prob0)/prob0

# Plot interaction of distance
x_values <- expand_grid(
  quality_mask_100_buffer = c(-1,1),
  dist_cont = seq(min(scale(sabah_frag$occ.covs$dist_cont)), 
                  max(scale(sabah_frag$occ.covs$dist_cont)), 
                  length.out = 1000))

# Create a matrix to store the predictions
posterior_predictions_int <- matrix(NA, nrow = nrow(x_values), ncol = length(ms.res.comm[,1]))

# Fill the matrix with predictions
for (i in 1:length(ms.res.comm[,1])) {
  posterior_predictions_int[, i] <- ms.res.comm[i,1] + ms.res.comm[i,3] * x_values$dist_cont + ms.res.comm[i,8] * x_values$dist_cont * x_values$quality_mask_100_buffer 
}

# Compute the mean, lower, and upper credible intervals
mean_predictions <- apply(posterior_predictions_int, 1, mean)
lower_ci <- apply(posterior_predictions_int, 1, quantile, probs = 0.025)
upper_ci <- apply(posterior_predictions_int, 1, quantile, probs = 0.975)

# Convert to probability scale
mean_prob <- 1 / (1 + exp(-mean_predictions))
lower_ci_prob <- 1 / (1 + exp(-lower_ci))
upper_ci_prob <- 1 / (1 + exp(-upper_ci))

# Create a data frame for ggplot
prediction_df <- cbind(x_values,
data.frame(
  mean = mean_prob,
  lower = lower_ci_prob,
  upper = upper_ci_prob
)) %>%
  mutate(ACD = case_when(quality_mask_100_buffer == -1 ~ "-1 SD",
                         quality_mask_100_buffer == 1 ~ "+1 SD"))

(dist.comm <- ggplot() +
  geom_line(data = prediction_df, mapping = aes(x = dist_cont * sd(sabah_frag$occ.covs$dist_cont) + mean(sabah_frag$occ.covs$dist_cont), 
                                                y = mean, 
                                                color = ACD),
            linewidth = 1) +
  geom_ribbon(data = prediction_df, mapping = aes(x = dist_cont * sd(sabah_frag$occ.covs$dist_cont) + mean(sabah_frag$occ.covs$dist_cont), 
                                                  ymin = lower, ymax = upper, 
                                                  color = ACD,
                                                  fill = ACD), 
              alpha = 0.2,
              linetype = "dashed") +
  theme_test() +
  labs(title = "D. Isolation",
       x = "Distance to continous forest (m)",
       y = "Occupancy probability") +
    scale_fill_viridis_d() +
    scale_color_viridis_d() 
)

pred0 <- mean(ms.res.comm$`(Intercept)`) + mean(ms.res.comm$`scale(quality_mask_100_buffer)`) * -1 + mean(ms.res.comm$`scale(dist_cont)`) * (0 - mean(sabah_frag$occ.covs$dist_cont))/ sd(sabah_frag$occ.covs$dist_cont) + mean(ms.res.comm[,8]) * (0 - mean(sabah_frag$occ.covs$dist_cont))/ sd(sabah_frag$occ.covs$dist_cont) * -1 
pred5000  <- mean(ms.res.comm$`(Intercept)`) + mean(ms.res.comm$`scale(quality_mask_100_buffer)`) * -1 + mean(ms.res.comm$`scale(dist_cont)`) * (5000 - mean(sabah_frag$occ.covs$dist_cont))/ sd(sabah_frag$occ.covs$dist_cont) + mean(ms.res.comm[,8]) * (5000 - mean(sabah_frag$occ.covs$dist_cont))/ sd(sabah_frag$occ.covs$dist_cont) * -1
pred0 <- 1 / (1 + exp(-pred0))
pred5000 <- 1 / (1 + exp(-pred5000))
(pred5000 - pred0)/pred0

acd.comm + area.comm + edge.comm + dist.comm

ggsave("Figures/Figure3.jpeg",
       device = "jpeg",
       width = 7,                     
       height = 5,                     
       dpi = 300                       
)

# Plot species sensitivity ----

# load latin name conversion
latin <- read.csv("~/Desktop/Dissertation/Analysis/Sabah_species_names_MASTER.csv") %>% unique()
latin$Latin.name2 <- tolower(sub(" ", "_", latin$Latin_name_arbimon))
latin$Latin.name2 <- sub(" ", "_", latin$Latin.name2)
latin$Latin.name2 <- sub(" ", "_", latin$Latin.name2)

# load model output for full model
ms.res <- as.data.frame(out$beta.samples) 

ms.res.contrast <- ms.res %>%
  tidyr::gather() %>% 
  separate_wider_delim(key, delim = "-", names = c("var", "species"))

ms.res.contrast <- split(ms.res.contrast, f = ms.res.contrast$species)

ms.res.summary <- data.frame()

# to help remember the formula: y = b1  +  b2 * quality  +  b3 * edge  +  b4 * dist  +  b5 * area * dist

for(i in 1:length(ms.res.contrast)) {
  dat <- data.frame(
    Intercept = subset(ms.res.contrast[[i]],var == "(Intercept)")$value,
    quality = subset(ms.res.contrast[[i]],var == "scale(quality_mask_100_buffer)")$value,
    forestcover = subset(ms.res.contrast[[i]],var == "scale(log(fragment_size))")$value,
    edge = subset(ms.res.contrast[[i]],var == "scale(ed_100_buffer)")$value,
    dist = subset(ms.res.contrast[[i]],var == "scale(dist_cont)")$value,
    interaction = subset(ms.res.contrast[[i]],var == "scale(quality_mask_100_buffer):scale(dist_cont)")$value,
    dist_low = subset(ms.res.contrast[[i]],var == "scale(dist_cont)")$value - subset(ms.res.contrast[[i]],var == "scale(quality_mask_100_buffer):scale(dist_cont)")$value,
    dist_high = subset(ms.res.contrast[[i]],var == "scale(dist_cont)")$value + subset(ms.res.contrast[[i]],var == "scale(quality_mask_100_buffer):scale(dist_cont)")$value
  )
  ms.res.summary <- rbind(ms.res.summary,
    c(names(ms.res.contrast)[[i]],
  colMeans(dat),
  apply(dat, 2, quantile, probs = 0.025),
  apply(dat, 2, quantile, probs = 0.1),
  apply(dat, 2, quantile, probs = 0.9),
  apply(dat, 2, quantile, probs = 0.975)
  )
  )
  
  }

ms.res.summary <- cbind(
  ms.res.summary[,1], 
  mutate_all(ms.res.summary[,-1], function(x) as.numeric(as.character(x)))
)

colnames(ms.res.summary) <- c("species",
                    "Intercept_mean", "quality_mean", "forestcover_mean", "edge_mean","dist_mean","interaction_mean", "dist_low_mean", "dist_high_mean", 
                    "Intercept_lower", "quality_lower", "forestcover_lower", "edge_lower","dist_lower","interaction_lower", "dist_low_lower", "dist_high_lower", 
                    "Intercept_midlow", "quality_midlow", "forestcover_midlow", "edge_midlow","dist_midlow","interaction_midlow", "dist_low_midlow", "dist_high_midlow", 
                    "Intercept_midhigh", "quality_midhigh", "forestcover_midhigh", "edge_midhigh","dist_midhigh","interaction_midhigh", "dist_low_midhigh", "dist_high_midhigh", 
                    "Intercept_upper", "quality_upper", "forestcover_upper", "edge_upper","dist_upper","interaction_upper", "dist_low_upper", "dist_high_upper")

ms.res.summary <- ms.res.summary %>% 
  left_join(latin, by=c("species"="Latin.name2")) %>%
  mutate(sum = quality_mean + forestcover_mean - edge_mean - dist_high_mean - dist_low_mean,
    response_quality = case_when(quality_upper > 0 & quality_lower > 0 ~ "Prefers high",
                                 quality_lower < 0 & quality_midlow > 0 ~ "Weakly prefers high",
                                 quality_midhigh > 0 & quality_midlow < 0 ~ "Neutral",
                                 quality_midhigh < 0 & quality_upper > 0 ~ "Weakly prefers low",
                                 quality_upper < 0 & quality_lower < 0 ~ "Prefers low"),
    response_forestcover = case_when(forestcover_upper > 0 & forestcover_lower > 0 ~ "Prefers high",
                                     forestcover_lower < 0 & forestcover_midlow > 0 ~ "Weakly prefers high",
                                 forestcover_midhigh > 0 & forestcover_midlow < 0 ~ "Neutral",
                                 forestcover_midhigh < 0 & forestcover_upper > 0 ~ "Weakly prefers low",
                                 forestcover_upper < 0 & forestcover_lower < 0 ~ "Prefers low"),
    response_edge = case_when(edge_upper > 0 & edge_lower > 0 ~ "Prefers high",
                                   edge_lower < 0 & edge_midlow > 0 ~ "Weakly prefers high",
                                   edge_midhigh > 0 & edge_midlow < 0 ~ "Neutral",
                                   edge_midhigh < 0 & edge_upper > 0 ~ "Weakly prefers low",
                                   edge_upper < 0 & edge_lower < 0 ~ "Prefers low"),
    response_dist = case_when(dist_upper > 0 & dist_lower > 0 ~ "Prefers high",
                              dist_lower < 0 & dist_midlow > 0 ~ "Weakly prefers high",
                              dist_midhigh > 0 & dist_midlow < 0 ~ "Neutral",
                              dist_midhigh < 0 & dist_upper > 0 ~ "Weakly prefers low",
                              dist_upper < 0 & dist_lower < 0 ~ "Prefers low"),
    response_interaction = case_when(interaction_upper > 0 & interaction_lower > 0 ~ "Prefers high",
                                     interaction_lower < 0 & interaction_midlow > 0 ~ "Weakly prefers high",
                                     interaction_midhigh > 0 & interaction_midlow < 0 ~ "Neutral",
                                     interaction_midhigh < 0 & interaction_upper > 0 ~ "Weakly prefers low",
                                     interaction_upper < 0 & interaction_lower < 0 ~ "Prefers low"),
    response_dist_low = case_when(dist_low_upper > 0 & dist_low_lower > 0 ~ "Prefers high",
                                       dist_low_lower < 0 & dist_low_midlow > 0 ~ "Weakly prefers high",
                                       dist_low_midhigh > 0 & dist_low_midlow < 0 ~ "Neutral",
                                       dist_low_midhigh < 0 & dist_low_upper > 0 ~ "Weakly prefers low",
                                       dist_low_upper < 0 & dist_low_lower < 0 ~ "Prefers low"),
         response_dist_high = case_when(dist_high_upper > 0 & dist_high_lower > 0 ~ "Prefers high",
                                        dist_high_lower < 0 & dist_high_midlow > 0 ~ "Weakly prefers high",
                                        dist_high_midhigh > 0 & dist_high_midlow < 0 ~ "Neutral",
                                        dist_high_midhigh < 0 & dist_high_upper > 0 ~ "Weakly prefers low",
                                        dist_high_upper < 0 & dist_high_lower < 0 ~ "Prefers low")) 

ms.res.summary <- ms.res.summary %>% 
  arrange(sum) 

ms.res.summary$fill_color <- as.factor(seq_len(nrow(ms.res.summary)) %% 2)

# Plot responses
quality.plot <- ggplot(ms.res.summary, aes(x = quality_mean,y = reorder(Common_name, forestcover_mean))) +
  geom_tile(aes(y = Common_name, x = 0, fill = fill_color), 
            width = Inf, height = 1, alpha = 0.2) +
  scale_fill_manual(values = c("white", "gray70")) +  
  geom_vline(xintercept=0, linetype="dashed", 
             color = "black", size=0.5) + 
  geom_errorbar(aes(y = Common_name, 
                    xmin=quality_lower, 
                    xmax=quality_upper,
                    colour = response_quality), 
                linewidth = 0.7,
                width=0,
                position=position_dodge(0.05)) +
  geom_errorbar(aes(y = Common_name, 
                    xmin=quality_midlow, 
                    xmax=quality_midhigh,
                    colour = response_quality), 
                linewidth = 2,
                width=0,
                position=position_dodge(0.05)) +
  geom_point(aes(color = response_quality), 
             size = 3,
             pch = 19) +
  scale_color_manual(values = c("gray75","#3D914E","#414487FF","#AFC8B3","#A6A8C5")) + 
  labs(title = "\nACD", y = "", x = "beta (logit)") +
  theme_test()+
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.ticks.length = unit(0, "cm"),
        legend.position = "none",
        plot.margin = margin(5, -1, 5, 5))

quality.plot

forestcover.plot <- ggplot(ms.res.summary, aes(x = forestcover_mean,y = reorder(Common_name, forestcover_mean))) +
  geom_tile(aes(y = Common_name, x = 0, fill = fill_color), 
            width = Inf, height = 1, alpha = 0.2) +
  scale_fill_manual(values = c("white", "gray70")) +  
  geom_vline(xintercept=0, linetype="dashed", 
             color = "black", size=0.5) + 
  geom_errorbar(aes(y = Common_name, 
                    xmin=forestcover_lower, 
                    xmax=forestcover_upper,
                    colour = response_forestcover), 
                linewidth = 0.7,
                width=0,
                position=position_dodge(0.05)) +
  geom_errorbar(aes(y = Common_name, 
                    xmin=forestcover_midlow, 
                    xmax=forestcover_midhigh,
                    colour = response_forestcover), 
                linewidth = 2,
                width=0,
                position=position_dodge(0.05)) +
  geom_point(aes(color = response_forestcover), 
             size = 3,
             pch = 19) +
  scale_color_manual(values = c("gray75","#414487FF","#3D914E","#A6A8C5","#AFC8B3")) + 
  labs(title = "\nArea", y = "Species", x = "beta (logit)") +
  theme_test()+
  theme(legend.position = "none",
        plot.margin = margin(5, -1, 5, -1))

forestcover.plot

ed.plot <- ggplot(ms.res.summary, aes(x = edge_mean,y = reorder(Common_name, forestcover_mean))) +
  geom_tile(aes(y = Common_name, x = 0, fill = fill_color), 
            width = Inf, height = 1, alpha = 0.2) +
  scale_fill_manual(values = c("white", "gray70")) +  
  geom_vline(xintercept=0, linetype="dashed", 
             color = "black", size=0.5) + 
  geom_errorbar(aes(y = Common_name, 
                    xmin=edge_lower, 
                    xmax=edge_upper,
                    colour = response_edge), 
                linewidth = 0.7,
                width=0,
                position=position_dodge(0.05)) +
  geom_errorbar(aes(y = Common_name, 
                    xmin=edge_midlow, 
                    xmax=edge_midhigh,
                    colour = response_edge), 
                linewidth = 2,
                width=0,
                position=position_dodge(0.05)) +
  geom_point(aes(color = response_edge), 
             size = 3,
             pch = 19) +
  scale_color_manual(values = c("gray70","#414487FF","#A6A8C5","#AFC8B3")) + 
  labs(title = "\nEdge", y = "", x = "beta (logit)") +
  theme_test() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.ticks.length = unit(0, "cm"),
        legend.position = "none",
        plot.margin = margin(5, -1, 5, -1))

ed.plot

dist.low.plot <- ggplot(ms.res.summary, aes(x = dist_low_mean,y = reorder(Common_name, forestcover_mean))) +
  geom_tile(aes(y = Common_name, x = 0, fill = fill_color), 
            width = Inf, height = 1, alpha = 0.2) +
  scale_fill_manual(values = c("white", "gray70")) +  
  geom_vline(xintercept=0, linetype="dashed", 
             color = "black", size=0.5) + 
  geom_errorbar(aes(y = Common_name, 
                    xmin=dist_low_lower, 
                    xmax=dist_low_upper,
                    colour = response_dist_low), 
                linewidth = 0.7,
                width=0,
                position=position_dodge(0.05)) +
  geom_errorbar(aes(y = Common_name, 
                    xmin=dist_low_midlow, 
                    xmax=dist_low_midhigh,
                    colour = response_dist_low), 
                linewidth = 2,
                width=0,
                position=position_dodge(0.05)) +
  geom_point(aes(color = response_dist_low), 
             size = 3,
             pch = 19) +
  scale_color_manual(values = c("gray75","#3D914E","#AFC8B3")) + 
  labs(title = "Isolation \n(low ACD)", y = "", x = "beta (logit)") +
  theme_test() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.ticks.length = unit(0, "cm"),
        legend.position = "none",
        plot.margin = margin(5, -1, 5, -1))

dist.low.plot

dist.high.plot <- ggplot(ms.res.summary, aes(x = dist_high_mean,y = reorder(Common_name, forestcover_mean))) +
  geom_tile(aes(y = Common_name, x = 0, fill = fill_color), 
            width = Inf, height = 1, alpha = 0.2) +
  scale_fill_manual(values = c("white", "gray70")) +  
  geom_vline(xintercept=0, linetype="dashed", 
             color = "black", size=0.5) + 
  geom_errorbar(aes(y = Common_name, 
                    xmin=dist_high_lower, 
                    xmax=dist_high_upper,
                    colour = response_dist_high), 
                linewidth = 0.7,
                width=0,
                position=position_dodge(0.05)) +
  geom_errorbar(aes(y = Common_name, 
                    xmin=dist_high_midlow, 
                    xmax=dist_high_midhigh,
                    colour = response_dist_high), 
                linewidth = 2,
                width=0,
                position=position_dodge(0.05)) +
  geom_point(aes(color = response_dist_high), 
             size = 3,
             pch = 19) +
  scale_colour_manual(values = c("gray75","#A6A8C5","#AFC8B3")) + 
  labs(title = "Isolation \n(high ACD)", y = "", x = "beta (logit)") +
  theme_test() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.ticks.length = unit(0, "cm"),
        legend.position = "none",
        plot.margin = margin(5, -1, 5, -1)) 

dist.high.plot

# create dummy legend
dummy_data <- data.frame(
  Freq = c(1, 2, 3,4,5),
  y = c(1, 2, 3,4,5),
  Response = factor(c("Prefers high","Weakly prefers high","Neutral","Weakly prefers low","Prefers low"))
)

# Create a dummy plot
legend_plot <- ggplot(dummy_data, aes(x = "", y = Freq, color = Response)) +
  geom_point(size = 3) +
  geom_errorbar(xmin = 1,xmax = 2,linewidth = 2) +
  theme_void() +  
  scale_color_manual(values = c("gray75","#414487FF","#3D914E","#A6A8C5","#AFC8B3")) +
  theme(legend.position = "right")  

grid.arrange(ggplotGrob(legend_plot)$grobs[[which(sapply(ggplotGrob(legend_plot)$grobs, function(x) x$name) == "guide-box")]])


forestcover.plot + plot_spacer() + 
  ed.plot + plot_spacer() + 
  dist.low.plot + plot_spacer() + 
  dist.high.plot + plot_spacer() + 
  quality.plot +
  grid.arrange(ggplotGrob(legend_plot)$grobs[[which(sapply(ggplotGrob(legend_plot)$grobs, function(x) x$name) == "guide-box")]]) +
  plot_layout(nrow = 1,widths = c(5,-1.3,5,-1.3,5,-1.3,5,-1.3,5,6))

ggsave("Figures/Figure4a.jpeg",
       device = "jpeg",
       width = 9.5,                     # Set width (in inches)
       height = 12.5,                     # Set height (in inches)
       dpi = 300                       # Set DPI for raster formats
)

# PLot species sensitivity on phylogeny ----

ms.res.summary$species_jetz <- str_to_title(gsub(" ", "_", ms.res.summary$species_jetz))

# phylogenetic tree
treefile <- read.nexus("Data/tree-pruner-9d4bb29a-881b-49f7-9d0e-e1fee526d4b4/output.nex")
consensus <- consensus.edges(treefile, consensus.tree = consensus(treefile, p = 0.5))

consensus2 <- drop.tip(consensus, subset(ms.res.summary,is.na(forestcover_mean))$species_jetz)
consensus2$node.label <- NULL
consensus2 <- ape::root(
  consensus2,
  outgroup = c("Argusianus_argus"),
  resolve.root = TRUE
)
consensus_ultra <- chronos(consensus2, lambda = 0)

# Make tree plot

# set max value
max_val <- max(abs(ms.res.summary$forestcover_mean))

# set color pallettes
cols1 <- hcl.colors(101, "Blue-Red 3")
cols2 <- hcl.colors(101, "Purple-Green")
cols3 <- hcl.colors(101, "Blue-Yellow 2")
cols4 <- hcl.colors(101, "BrBG")

p <- ggtree(consensus_ultra)
p + 
  geom_fruit(
    data = ms.res.summary,
    geom = geom_col,
    mapping = aes(
      y = species_jetz,
      x = "forestcover_mean",
      fill = forestcover_mean
    ),
    width = 1,
    color = "black"
  ) +
  scale_fill_gradientn(
    colors = cols1,
    values = scales::rescale(c(-3, 0, 3)),
    limits = c(-3, 3),
    oob = scales::squish,
    name = "Area sensitivity"
  ) +
  
  new_scale_fill() + 
  
  geom_fruit(
    data = ms.res.summary,
    geom = geom_col,
    mapping = aes(
      y = species_jetz,
      x = "quality_mean",
      fill = quality_mean
    ),
    width = 1,
    color = "black"
  ) +
  scale_fill_gradientn(
    colors = cols2,
    values = scales::rescale(c(-3, 0, 3)),
    limits = c(-3, 3),
    oob = scales::squish,
    name = "Forest degradation sensitivity"
  ) +
  
  new_scale_fill() + 
  
  geom_fruit(
    data = ms.res.summary,
    geom = geom_col,
    mapping = aes(
      y = species_jetz,
      x = "edge_mean",
      fill = edge_mean
    ),
    width = 1,
    color = "black"
  ) +
  scale_fill_gradientn(
    colors = cols3,
    values = scales::rescale(c(-3, 0, 3)),
    limits = c(-3, 3),
    oob = scales::squish,
    name = "Edge density sensitivity"
  ) +
  
  new_scale_fill() + 
  
  geom_fruit(
    data = ms.res.summary,
    geom = geom_col,
    mapping = aes(
      y = species_jetz,
      x = "dist_low_mean",
      fill = dist_low_mean
    ),
    width = 1,
    color = "black"
  ) +
  scale_fill_gradientn(
    colors = cols4,
    values = scales::rescale(c(-3, 0, 3)),
    limits = c(-3, 3),
    oob = scales::squish,
    name = "Distance sensitivity"
  ) 

# OR
ms.res.summary$edge_mean_inv <- ms.res.summary$edge_mean
ms.res.summary$dist_low_mean_inv <- -ms.res.summary$dist_low_mean

ms.res.summary.plot.dat <- 
  ms.res.summary %>%
  select(species_jetz, forestcover_mean, quality_mean, edge_mean_inv, dist_low_mean_inv) %>%
  column_to_rownames("species_jetz")
colnames(ms.res.summary.plot.dat) <- c("Area", "ACD", "-Edge", "-Isol.")

common_names <- ms.res.summary$Common_name
names(common_names) <- ms.res.summary$species_jetz

p2 <- ggtree(consensus_ultra) 

p3 <- gheatmap(
  p2,
  data = ms.res.summary.plot.dat,
  offset = -0.05,
  width = 0.5,
  colnames = TRUE,
  colnames_angle = 45,
  colnames_offset_y = 3,
  colnames_offset_x = 0.02,
  colnames_position = "top"
) +
  geom_tiplab(
    size = 1.9,
    aes(label = common_names[label]),
    offset = 0.55
  ) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-max_val, max_val),
    oob = scales::squish,
    name = "Sensitivity"
  ) +
  coord_cartesian(clip = "off") +
  theme(
    legend.position = "bottom",
    plot.margin = margin(t = 10, r = 80, b = 30, l = 10)
  )

# Plot with ridgeline and phylogeny

((model_coefs / plot_spacer()) | p3) +
  plot_layout(widths = c(1, 2))

ggsave("Figures/Ridgeline_phylogeny.pdf",
       device = "pdf",
       width = 12,                     
       height = 9,                     
       dpi = 300                       
)

# Plot response curves for some species ----

array.sum <- apply(sabah_frag$y, c(1, 2), sum)

# Black crowned pitta 
bcpi.area <- plot_predict_sp_log(input_dat = sabah_frag,
                                 array_sum = array.sum,
  species = "erythropitta_ussheri",
                                 habitat = "fragment_size",
                model_coef = ms.res) +
  labs(x = "Frag. area (log)",y = "Occ. prob.")

bcpi.acd <- plot_predict_sp(input_dat = sabah_frag,
                            array_sum = array.sum,
                    species = "erythropitta_ussheri",
                    habitat = "quality_mask_100_buffer",
                    model_coef = ms.res)  +
  labs(x = "ACD",y = "Occ. prob.")

bcpi.dist <- plot_predict_sp(input_dat = sabah_frag,
                             array_sum = array.sum,
                             species = "erythropitta_ussheri",
               habitat =  "dist_cont",
               model_coef = ms.res)+
  labs(x = "Dist. to cont. forest (m)",y = "Occ. prob.")

bcpi.edge <- plot_predict_sp(input_dat = sabah_frag,
                             array_sum = array.sum,
                species = "erythropitta_ussheri",
                habitat = "ed_100_buffer",
                model_coef = ms.res) +
  labs(x = "Edge density",y = "Occ. prob.")

# rufous-tailed tailorbird

rtta.area <- plot_predict_sp_log(array.sum,
                                 sabah_frag,
                    "orthotomus_sericeus",
                    "fragment_size",
                    ms.res) +
  labs(x = "Frag. area (log)",y = "Occ. prob.")

rtta.acd <- plot_predict_sp(array.sum,
                            sabah_frag,
                "orthotomus_sericeus",
                "quality_mask_100_buffer",
                ms.res)  +
  labs(x = "ACD",y = "Occ. prob.")

rtta.dist <- plot_predict_sp(array.sum,
                             sabah_frag,
                "orthotomus_sericeus",
                "dist_cont",
                ms.res)+
  labs(x = "Dist. to cont. forest (m)",y = "Occ. prob.")

rtta.edge <- plot_predict_sp(array.sum,
                             sabah_frag,
                "orthotomus_sericeus",
                "ed_100_buffer",
                ms.res) +
  labs(x = "Edge density",y = "Occ. prob.")

# Moustached babbler
moba.area <- plot_predict_sp_log(array.sum,
                                 sabah_frag,
                    "malacopteron_magnirostre",
                    "fragment_size",
                    ms.res) +
  labs(x = "Frag. area (log)",y = "Occ. prob.")

moba.acd <- plot_predict_sp(array.sum,
                            sabah_frag,
                "malacopteron_magnirostre",
                "quality_mask_100_buffer",
                ms.res)  +
  labs(x = "ACD",y = "Occ. prob.")

moba.dist <- plot_predict_sp(array.sum,
                             sabah_frag,
                "malacopteron_magnirostre",
                "dist_cont",
                ms.res)+
  labs(x = "Dist. to cont. forest (m)",y = "Occ. prob.")

moba.edge <- plot_predict_sp(array.sum,
                             sabah_frag,
                "malacopteron_magnirostre",
                "ed_100_buffer",
                ms.res) +
  labs(x = "Edge density",y = "Occ. prob.")

moba.area + moba.acd +
  moba.dist + moba.edge +
  plot_spacer() + plot_spacer() + 
  bcpi.area + bcpi.acd +
  bcpi.dist + bcpi.edge +
  plot_spacer() + plot_spacer() + 
  rtta.area + rtta.acd +
  rtta.dist + rtta.edge +
  plot_layout(ncol = 2)

ggsave("Figures/Figure4b.jpeg",
       device = "jpeg",
       width = 4,                     
       height = 12.5,                     
       dpi = 300                       
)

# Add curves for each species ----

line_layers <- function(p) {
  Filter(function(l) inherits(l$geom, "GeomLine"), p$layers)
}


species_list <- as.list(rownames(array.sum)[c(1:19,21:118)])

quality_plot_list <- lapply(species_list,function(x){
  plot_predict_sp(array.sum,
                  sabah_frag,
                  x,
                  "quality_mask_100_buffer",
                  ms.res) 
})

area_plot_list <- lapply(species_list,function(x){
  plot_predict_sp_log(array.sum,
                      sabah_frag,
                      x,
                      "fragment_size",
                      ms.res) 
})

edge_plot_list <- lapply(species_list,function(x){
  plot_predict_sp(array.sum,
                  sabah_frag,
                  x,
                  "ed_100_buffer",
                  ms.res) 
}) 

area_curves <- unlist(lapply(area_plot_list, line_layers), recursive = FALSE)
quality_curves <- unlist(lapply(quality_plot_list, line_layers), recursive = FALSE)
edge_curves <- unlist(lapply(edge_plot_list, line_layers), recursive = FALSE)

area.comm2 <- area.comm
area.comm2$layers <- c(area_curves, area.comm$layers)

acd.comm2 <- acd.comm
acd.comm2$layers <- c(quality_curves, acd.comm$layers)

edge.comm2 <- edge.comm
edge.comm2$layers <- c(edge_curves, edge.comm$layers)

dist.comm2 <- dist.comm + ylim(0,1)

acd.comm2 + area.comm2  + edge.comm2 + dist.comm2

ggsave("Figures/Figure3_opt2.jpeg",
       device = "jpeg",
       width = 7,                     
       height = 6,                     
       dpi = 300                       
)
