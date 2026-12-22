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
library(GGally)
library(vegan)
library(patchwork)
library(viridis)
library(AICcmodavg)
library(gridExtra)

# Load data ----
load("Data/Sabah_occ_2025-12-09.RData")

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

# to help remember the formula: y = b1  +  b2 * quality  +  b3 * edge  +  b4 * dist  +  b5 * quality * dist

for(i in 1:length(ms.res.contrast)) {
  dat <- data.frame(
    Intercept = subset(ms.res.contrast[[i]],var == "(Intercept)")$value,
    quality = subset(ms.res.contrast[[i]],var == "scale(quality_mask_100_buffer)")$value,
    forestcover = subset(ms.res.contrast[[i]],var == "scale(log(fragment_size))")$value,
    edge = subset(ms.res.contrast[[i]],var == "scale(dist_edge)")$value,
    dist = subset(ms.res.contrast[[i]],var == "scale(dist_cont)")$value)
  ms.res.summary <- rbind(ms.res.summary,
    c(names(ms.res.contrast)[[i]],
  colMeans(dat),
  apply(dat, 2, quantile, probs = 0.025),
  apply(dat, 2, quantile, probs = 0.25),
  apply(dat, 2, quantile, probs = 0.75),
  apply(dat, 2, quantile, probs = 0.975)
  )
  )
  
  }

ms.res.summary <- cbind(
  ms.res.summary[,1], 
  mutate_all(ms.res.summary[,-1], function(x) as.numeric(as.character(x)))
)

colnames(ms.res.summary) <- c("species",
                    "Intercept_mean", "quality_mean", "forestcover_mean", "edge_mean", "dist_mean", 
                    "Intercept_lower", "quality_lower", "forestcover_lower", "edge_lower", "dist_lower",
                    "Intercept_midlow", "quality_midlow", "forestcover_midlow", "edge_midlow", "dist_midlow",
                    "Intercept_midhigh", "quality_midhigh", "forestcover_midhigh", "edge_midhigh", "dist_midhigh",
                    "Intercept_upper", "quality_upper", "forestcover_upper", "edge_upper", "dist_upper")

ms.res.summary <- ms.res.summary %>% 
  left_join(latin, by=c("species"="Latin.name2")) %>%
  mutate(sum = quality_mean + forestcover_mean - edge_mean - dist_mean,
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
                                       dist_upper < 0 & dist_lower < 0 ~ "Prefers low")) 

ms.res.summary <- ms.res.summary %>% 
  arrange(sum) 

ms.res.summary$fill_color <- as.factor(seq_len(nrow(ms.res.summary)) %% 2)

# Plot responses
quality.plot <- ggplot(ms.res.summary, aes(x = quality_mean,y = reorder(Common_name, sum))) +
  geom_tile(aes(y = Common_name, x = 0, fill = fill_color), 
            width = Inf, height = 1, alpha = 0.2) +
  scale_fill_manual(values = c("white", "gray70")) +  
  geom_vline(xintercept=0, linetype="dashed", 
             color = "black", size=0.5) + 
  geom_errorbar(aes(y = Common_name, 
                    xmin=quality_lower, 
                    xmax=quality_upper,
                    colour = response_quality), 
                linewidth = 0.5,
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
  scale_color_manual(values = c("gray75","#414487FF","#3D914E","#A6A8C5","#AFC8B3")) + 
  labs(title = "Forest quality", y = "Species", x = "beta (logit)") +
  theme_test()+
  theme(legend.position = "none",
        plot.margin = margin(5, 0, 5, 5))

quality.plot

forestcover.plot <- ggplot(ms.res.summary, aes(x = forestcover_mean,y = reorder(Common_name, sum))) +
  geom_tile(aes(y = Common_name, x = 0, fill = fill_color), 
            width = Inf, height = 1, alpha = 0.2) +
  scale_fill_manual(values = c("white", "gray70")) +  
  geom_vline(xintercept=0, linetype="dashed", 
             color = "black", size=0.5) + 
  geom_errorbar(aes(y = Common_name, 
                    xmin=forestcover_lower, 
                    xmax=forestcover_upper,
                    colour = response_forestcover), 
                linewidth = 0.5,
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
  labs(title = "Forest cover", y = "", x = "beta (logit)") +
  theme_test()+
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "none",
        plot.margin = margin(5, 0, 5, 5))

forestcover.plot

ed.plot <- ggplot(ms.res.summary, aes(x = edge_mean,y = reorder(Common_name, sum))) +
  geom_tile(aes(y = Common_name, x = 0, fill = fill_color), 
            width = Inf, height = 1, alpha = 0.2) +
  scale_fill_manual(values = c("white", "gray70")) +  
  geom_vline(xintercept=0, linetype="dashed", 
             color = "black", size=0.5) + 
  geom_errorbar(aes(y = Common_name, 
                    xmin=edge_lower, 
                    xmax=edge_upper,
                    colour = response_edge), 
                linewidth = 0.5,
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
  scale_color_manual(values = c("gray70","#3D914E","#AFC8B3")) + 
  labs(title = "Edge density", y = "", x = "beta (logit)") +
  theme_test() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "none",
        plot.margin = margin(5, 0, 5, 0))

ed.plot

dist.plot <- ggplot(ms.res.summary, aes(x = dist_mean,y = reorder(Common_name, sum))) +
  geom_tile(aes(y = Common_name, x = 0, fill = fill_color), 
            width = Inf, height = 1, alpha = 0.2) +
  scale_fill_manual(values = c("white", "gray70")) +  
  geom_vline(xintercept=0, linetype="dashed", 
             color = "black", size=0.5) + 
  geom_errorbar(aes(y = Common_name, 
                    xmin=dist_lower, 
                    xmax=dist_upper,
                    colour = response_dist), 
                linewidth = 0.5,
                width=0,
                position=position_dodge(0.05)) +
  geom_errorbar(aes(y = Common_name, 
                    xmin=dist_midlow, 
                    xmax=dist_midhigh,
                    colour = response_dist), 
                linewidth = 2,
                width=0,
                position=position_dodge(0.05)) +
  geom_point(aes(color = response_dist), 
             size = 3,
             pch = 19) +
  scale_color_manual(values = c("gray75","#A6A8C5")) + 
  labs(title = "Distance to continuous forest", y = "", x = "beta (logit)") +
  theme_test() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        legend.position = "none",
        plot.margin = margin(5, 0, 5, 0))

dist.plot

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
  theme(legend.position = "right")  # Position the legend

grid.arrange(ggplotGrob(legend_plot)$grobs[[which(sapply(ggplotGrob(legend_plot)$grobs, function(x) x$name) == "guide-box")]])


quality.plot + forestcover.plot + ed.plot + dist.plot + grid.arrange(ggplotGrob(legend_plot)$grobs[[which(sapply(ggplotGrob(legend_plot)$grobs, function(x) x$name) == "guide-box")]]) + 
plot_layout(nrow = 1)

ggsave("combo_caterpillar_plot.jpeg",
       device = "jpeg",
       width = 11,                     # Set width (in inches)
       height = 12,                     # Set height (in inches)
       dpi = 300                       # Set DPI for raster formats
)

# Plot response curves for some species ----

# Define plotting function
plot_predict_sp <- function(dat, habitat, model_coef) {
  
  x_values <- seq(min(scale(dat[,habitat])), 
                  max(scale(dat[,habitat])), 
                  length.out = 1000)
  
  # Create a matrix to store the predictions
  posterior_predictions <- matrix(NA, nrow = length(x_values), ncol = length(model_coef[,1]))
  
  # Fill the matrix with predictions
  for (i in 1:length(model_coef[,1])) {
    posterior_predictions[, i] <- model_coef[i,1] + model_coef[i,habitat] * x_values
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
  
  binned_freqs <- data.frame(cov = dat[,habitat],
                            present = dat[,4]) %>% 
    mutate(cutVol = 
             cut(cov, 6)) %>% # Cut into six bins
    group_by(cutVol) %>%
    summarize(cov = mean(cov),
              prop = mean(present)) 
  
  plot <- ggplot() +
    geom_point(mapping = aes(
      x = dat[,habitat]),
      y = dat[,4],
      alpha = 0.2) +
    geom_point(data = binned_freqs,
               mapping = aes(
                 x = cov,
                 y = prop
               ),
               size = 3,
               color = "darkblue") +
    geom_line(data = prediction_df, mapping = aes(x = x * sd(dat[,habitat]) + mean(dat[,habitat]), 
                                                  y = mean), color = "blue") +
    geom_ribbon(data = prediction_df, mapping = aes(x = x * sd(dat[,habitat]) + mean(dat[,habitat]), 
                                                    ymin = lower, ymax = upper), 
                fill = "darkgray", alpha = 0.2) +
    theme_minimal()
  plot
  
}

array.sum <- apply(sabah$y, c(1, 2), sum)

# Plot chestnut rumped babbler
ms.crba <- ms.res %>% 
  select(contains("stachyris_maculata"))

freqs.crba <- data.frame(
  array.sum[rownames(array.sum) == "stachyris_maculata",],
  sabah_frag$occ.covs$dist_cont,
  sabah_frag$occ.covs$quality_100_buffer
)
colnames(freqs.crba) <- c("count","Dist_cont","quality_100_buffer")
freqs.crba <- freqs.crba %>% 
  mutate(present = if_else(count > 0,1,0))
  
(quality.crba <- plot_predict_sp(dat = freqs.crba, 
                habitat = 3, 
                model_coef = ms.crba) +
  labs(title = "Chestnut-rumped Babbler",
       x = "Forest quality (100 m buffer)", 
       y ="Occupancy probability"))

(dist.crba <- plot_predict_sp(dat = freqs.crba, 
                habitat = 2, 
                model_coef = ms.crba)  +
  labs(title = "Chestnut-rumped Babbler",
    x = "Distance to continuous forest (m)", 
    y ="Occupancy probability"))

# Plot yellow-vented bulbul
ms.yvbu <- ms.res %>% 
  select(contains("pycnonotus_goiavier"))

freqs.yvbu <- data.frame(
  array.sum[rownames(array.sum) == "pycnonotus_goiavier",],
  sabah$occ.covs$Dist_cont,
  sabah$occ.covs$quality_100_buffer
)
colnames(freqs.yvbu) <- c("count","Dist_cont","quality_100_buffer")
freqs.yvbu <- freqs.yvbu %>% 
  mutate(present = if_else(count > 0,1,0))

(quality.yvbu <- plot_predict_sp(dat = freqs.yvbu, 
                habitat = 3, 
                model_coef = ms.yvbu)  +
  labs(title = "Yellow-vented Bulbul",
       x = "Forest quality (200 m buffer)", 
       y = "Occupancy probability"))

(dist.yvbu <- plot_predict_sp(dat = freqs.yvbu, 
                habitat = 2, 
                model_coef = ms.yvbu)  +
  labs(title = "Yellow-vented Bulbul",
       x = "Distance to continuous forest (m)", 
       y = "Occupancy probability"))

# Plot short-tailed babbler
ms.stba <- ms.res %>% 
  select(contains("pellorneum_malaccense"))

freqs.stba <- data.frame(
  array.sum[rownames(array.sum) == "pellorneum_malaccense",],
  sabah$occ.covs$Dist_cont,
  sabah$occ.covs$quality_100_buffer
)
colnames(freqs.stba) <- c("count","Dist_cont","quality_100_buffer")
freqs.stba <- freqs.stba %>% 
  mutate(present = if_else(count > 0,1,0))

(quality.stba <- plot_predict_sp(dat = freqs.stba, 
                habitat = 3, 
                model_coef = ms.stba)  +
  labs(title = "Short-tailed Babbler",
       x = "Forest quality (200 m buffer)", 
       y = "Occupancy probability"))

(dist.stba <- plot_predict_sp(dat = freqs.stba, 
                habitat = 2, 
                model_coef = ms.stba)  +
  labs(title = "Short-tailed Babbler",
       x = "Distance to continuous forest (m)", 
       y = "Occupancy probability"))

dist.yvbu + dist.stba + dist.crba + plot_layout(nrow = 1)

ggsave("dist_sp_curves.jpeg",
       device = "jpeg",
       width = 10,
       height = 4,
       dpi = 300  
)

quality.yvbu + plot_spacer() + quality.stba + plot_spacer() + quality.crba + plot_layout(nrow = 1)

ggsave("quality_sp_curves.jpeg",
       device = "jpeg",
       width = 15,
       height = 4,
       dpi = 300  
)

