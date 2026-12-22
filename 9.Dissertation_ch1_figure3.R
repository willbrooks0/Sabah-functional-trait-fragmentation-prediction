#
# Dissertation chapter 1 ANALYSIS
# Plotting Sabah post hoc LMs 
# Jan 9 2026
#
# Will Brooks
####

setwd("~/Desktop/Dissertation/Analysis/Sabah_CH1/")

# Clear environment and load packages ----

rm(list = ls()) # clean environment

library(spOccupancy)
library(tidyverse)
library(ggplot2)
library(patchwork)

# Load data ----

load("Data/Sabah_occ_2026-01-14.RData") # occupancy models

load("Data/Sabah_trait_lms_summary.RData") # trait lms

# load latin name conversion
latin <- read.csv("~/Desktop/Dissertation/Analysis/Sabah_species_names_MASTER.csv") %>% unique()
latin$Latin.name2 <- tolower(sub(" ", "_", latin$Latin_name_arbimon))
latin$Latin.name2 <- sub(" ", "_", latin$Latin.name2)
latin$Latin.name2 <- sub(" ", "_", latin$Latin.name2)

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

traits <- read.csv("Data/Sabah_traits.csv")

# Make covariate sets for different taxonomic groups
covs <- traits %>% 
  subset(Latin_name_arbimon %in% colnames(quality_betas)
  ) %>% 
  mutate(Eye_resid = as.numeric(Eye_resid)) %>%
  arrange(factor(Latin_name_arbimon, levels = 
                   colnames(quality_betas))) %>%
  subset(Nocturnal == 0)

covs.pass <- covs %>% 
  subset(Order3 == "Passeriformes") 

covs.pici <- covs %>% 
  subset(Order3 == "Piciformes") 

covs.eye <- covs %>% 
  subset(!(is.na(Eye_resid)))

covs.pass.eye <- covs.pass %>% 
  subset(!(is.na(Eye_resid)))

covs.pici.eye <- covs.pici %>% 
  subset(!(is.na(Eye_resid)))

# Set up functions for plotting response curves ----

# Define plotting function
plot_predict <- function(beta_mean, beta_lower, beta_upper, beta_midlow, beta_midhigh, predictor, model) {
  
  x_values <- seq(min(predictor), 
                  max(predictor), 
                  length.out = 1000)
  
  # Create a matrix to store the predictions
  posterior_predictions <- matrix(NA, nrow = length(x_values), ncol = length(model$beta.samples[,1]))
  
  # Fill the matrix with predictions
  for (i in 1:length(model$beta.samples[,1])) {
    posterior_predictions[, i] <- model$beta.samples[i,1] + model$beta.samples[i,2] * x_values
  }
  
  # Compute the mean, lower, and upper credible intervals
  mean_predictions <- apply(posterior_predictions, 1, mean)
  lower_ci <- apply(posterior_predictions, 1, quantile, probs = 0.025)
  upper_ci <- apply(posterior_predictions, 1, quantile, probs = 0.975)
  
  # Create a data frame for ggplot
  prediction_df <- data.frame(
    x = x_values,
    mean = mean_predictions,
    lower = lower_ci,
    upper = upper_ci
  )
  
  plot <- ggplot() +
    geom_hline(yintercept = 0,linetype = "dashed") +
    geom_pointrange(mapping = aes(x = predictor, y = beta_mean,
                                  ymin = beta_lower, ymax = beta_upper),
                    linewidth = .6) +
    geom_point(mapping = aes(x = predictor, y = beta_mean, fill = beta_mean),
               shape = 21,
               size = 3) +
    geom_line(data = prediction_df, mapping = aes(x = x, y = mean), color = "black",linewidth =1) +
    geom_ribbon(data = prediction_df, mapping = aes(x = x, ymin = lower, ymax = upper), 
                fill = "darkgray", alpha = 0.5) +
    labs(alpha = "Sd. of estimate") +
    annotate("text", x = mean(predictor), 
             y = min(beta_lower)+sd(beta_lower)/4, 
             label = 
               paste0("y = ", 
                      round(mean(model$beta.samples[,1]), digits = 1),
                      " + ", 
                      round(mean(model$beta.samples[,2]), digits = 1), 
                      "x"), 
             color = "red") +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      limits = c(-3.707733, 3.707733),
      oob = scales::squish,
      name = "Sensitivity"
    ) +
    theme_test()
  plot
  
}

# define function that plots post hoc lms
posthocLM_plots <- function(betas, species_set, trait_list) {
  
  # Set up dataset for input into linear models
  lm.data <- list(y = select(betas, species_set$Latin_name_arbimon),
                  covs = select(species_set,trait_list))
  
  # Get data for visualizations
  vis_data <- data.frame(Latin_name_arbimon = colnames(betas),
                         beta = colMeans(betas),
                         beta_lower = sapply(betas, quantile, probs = 0.025),
                         beta_midlow = sapply(betas, quantile, probs = 0.1),
                         beta_midhigh = sapply(betas, quantile, probs = 0.9),
                         beta_upper = sapply(betas, quantile, probs = 0.975)) %>%
    merge(species_set,by= "Latin_name_arbimon")
  
  # Run separate models with scaled covs if numeric
  plots <- list()
  
  for (trait in trait_list) { 
    
    # define formula
    form <- as.formula(paste0("~ ", trait))
    
    # run model with supplied formula
    mod <- postHocLM(formula = form,
                     data = lm.data,
                     verbose = FALSE,
                     n.chains = 3)
    
    if (!is.numeric(lm.data$covs[[trait]])) {
      
      print(paste0(trait, " is not numeric"))
      
    } else {
      invisible( # silence model outputs
        capture.output(
          plots[[trait]] <- plot_predict(beta_mean = vis_data$beta,
                                         beta_lower = vis_data$beta_lower,
                                         beta_upper = vis_data$beta_upper,
                                         beta_midlow = vis_data$beta_midlow,
                                         beta_midhigh = vis_data$beta_midhigh,
                                         predictor = vis_data[[trait]],
                                         model = mod)
        ))
    }
    
  }
  
  # output model list
  plots
}

# Caterpillar plot data prep ----

lms_allsp$taxagroup <- "All"
lms_pass$taxagroup <- "Passeriformes"

lms_raw <- rbind(lms_allsp,lms_pass) %>%
  mutate(trait = case_when(
      str_detect(var, "Trophic\\.Niche") ~ "Trophic.Niche",
      str_detect(var, "strat_class")     ~ "strat_class",
      TRUE                               ~ var),
      Significance = case_when(high95 > 0 & low95 > 0 ~ "95% CI excludes 0",
                                     low95 < 0 & low80 > 0 ~ "80% CI excludes 0",
                                     high80 > 0 & low80 < 0 ~ "80% CI includes 0",
                                     high80 < 0 & high95 > 0 ~ "80% CI excludes 0",
                               high95 < 0 & low95 < 0 ~ "95% CI excludes 0")) %>%
  subset(!(trait %in% c("Diet.Inv")) &
           taxagroup %in% c("All","Passeriformes")) %>%
  mutate(var_type = if_else(trait %in% c("Trophic.Niche","strat_class"),
                            "cat", "cont"),
         name = recode(name,
                      "cover" = "Area",
                      "dist" = "Isol. (low ACD)",
                      "ed" = "Edge",
                      "quality" = "ACD"),
         var = recode(var,
                      "diet_diversity" = "Diet diversity",
                      "Eye_resid" = "Eye size",
                      "Hand.Wing.Index" = "HWI",
                      "log_Mass" = "Mass",
                      "Tarsus_resid" = "Tarsus length",
                      "strat_classgeneral" = "Strat.: general",
                      "strat_classhigh" = "Strat.: high",
                      "strat_classlow" = "Strat.: low",
                      "Trophic.NicheAquatic.predator" = "Niche: Aquatic pred.",
                      "Trophic.NicheFrugivore" = "Niche: Frugivore",
                      "Trophic.NicheInvertivore" = "Niche: Invertivore",
                      "Trophic.NicheNectarivore" = "Niche: Nectarivore",
                      "Trophic.NicheOmnivore" = "Niche: Omnivore",
                      "Trophic.NicheVertivore" = "Niche: Vertivore"),
         trait = recode(trait,
                        "strat_class"="Forest stratum (Strat.)",
                        "Trophic.Niche"="Trophic niche (Niche)")) %>%
  rename(`Taxonomic group` = taxagroup,
          Trait = trait)
# Plot forest plot ----
pd <- position_dodge(width = -0.7)

lms_raw <- lms_raw %>%
  mutate(
    name = factor(
      name,
      levels = c("Area", "ACD", "Edge", "Isol. (low ACD)"),
      labels = c(
        "Area",
        "ACD",
        "Edge",
        "Isol. (low ACD)"
      )
    )
  )

(cont_vars_plot <- lms_raw %>%
  subset(var_type == "cont") %>%
  ggplot(aes(x = mean,
             y = factor(var, levels = rev(sort(unique(var)))),
             color = `Taxonomic group`,
             group = `Taxonomic group`,
             alpha = Significance)) +
  facet_wrap( ~ name, nrow = 1,scale = "free_x") +
  geom_vline(xintercept = 0, linetype = "dashed",
             color = "black", size = 0.5) +
  geom_errorbar(aes(xmin = low95, xmax = high95),
                linewidth = 0.7, width = 0,
                position = pd) +
  geom_errorbar(aes(xmin = low80, xmax = high80),
                linewidth = 1.5, width = 0,
                position = pd) +
  geom_point(size = 3, position = pd) +
  theme_test() +
  theme(legend.position = "bottom") + 
  scale_color_manual(values = c("#414487FF","#3D914E")) +
    labs(title = "C. Continuous traits",
         y = "Trait",x = "Posterior estimate of fragmentation sensitivity effect") +
    scale_alpha_manual(values = c("80% CI includes 0" = 0.2, "80% CI excludes 0" = 0.8, "95% CI excludes 0" = 1.0)) + 
  scale_x_continuous(guide = guide_axis(check.overlap = TRUE))
)

(niche_vars_plot <- lms_raw %>%
  subset(Trait == "Trophic niche (Niche)") %>%
  ggplot(aes(x = mean,
             y = factor(var, levels = rev(sort(unique(var)))),
             color = `Taxonomic group`,
             group = `Taxonomic group`)) +
  facet_wrap( ~ name, nrow = 1,scale = "free_x") +
  geom_vline(xintercept = 0, linetype = "dashed",
             color = "gray", size = 0.5) +
  geom_errorbar(aes(xmin = low95, xmax = high95),
                linewidth = 0.7, width = 0,
                position = pd) +
  geom_errorbar(aes(xmin = low80, xmax = high80),
                linewidth = 1.5, width = 0,
                position = pd) +
  geom_point(size = 3, position = pd) +
  theme_test() +
  theme(legend.position = "none") + 
  scale_color_manual(values = c("#E16462FF","#FCA636FF")) +
  labs(title = "B. Trophic niche",y = "Trait",x = "Effect on occupancy (beta)")
)

(strat_vars_plot <- lms_raw %>%
    subset(Trait == "Forest stratum (Strat.)") %>%
    ggplot(aes(x = mean,
               y = factor(var, levels = rev(sort(unique(var)))),
               color = `Taxonomic group`,
               group = `Taxonomic group`)) +
    facet_wrap( ~ name, nrow = 1,scale = "free_x") +
    geom_vline(xintercept = 0, linetype = "dashed",
               color = "gray", size = 0.5) +
    geom_errorbar(aes(xmin = low95, xmax = high95),
                  linewidth = 0.7, width = 0,
                  position = pd) +
    geom_errorbar(aes(xmin = low80, xmax = high80),
                  linewidth = 1.5, width = 0,
                  position = pd) +
    geom_point(size = 3, position = pd) +
    theme_test() +
    theme(legend.position = "none") + 
    scale_color_manual(values = c("#E16462FF","#FCA636FF")) +
    labs(title = "A. Forest stratum",y = "Trait",x = "Effect on occupancy (beta)")
)

strat_vars_plot + niche_vars_plot + cont_vars_plot + plot_layout(ncol = 1)

ggsave("Figures/Figure3_phylo.jpeg",
       device = "jpeg",
       width =9,
       height = 8,
       dpi = 300  
)

# Plot individual variables ----

# Check significant relationships all species
plots_cover_allsp_no_Ritland <- posthocLM_plots(betas = cover_betas, # Plot lms
                                                species_set = covs,
                                                trait_list = c("log_Mass",
                                                               "diet_diversity"))

(all.area.mass <- 
plots_cover_allsp_no_Ritland[["log_Mass"]] + 
  labs(title = "E. All species - area",
       x = "Mass (log)", 
       y = "Area sensitivity")
)

(all.area.diet <- 
    plots_cover_allsp_no_Ritland[["diet_diversity"]] + 
    labs(title = "D. All species - area",
         x = "Diet diversity", 
         y = "Area sensitivity")
)

plots_cover_pass_eye <- posthocLM_plots(betas = cover_betas, # Plot lms
                                        species_set = covs.pass.eye,
                                        trait_list = "Eye_resid")

(pass.area.eye <- 
    plots_cover_pass_eye[["Eye_resid"]] + # Check significant relationship with eye
    labs(title = "F. Passeriformes - area",
         x = "Residual eye size", 
         y = "Area sensitivity")
)

plots_cover_pass_no_ritland <- posthocLM_plots(betas = cover_betas, # Plot lms
                                                  species_set = covs.pass,
                                                  trait_list = c("Tarsus_resid"))

(pass.area.tarsus <- 
    plots_cover_pass_no_ritland[["Tarsus_resid"]] + 
    labs(title = "G. Passeriformes - area",
         x = "Residual tarsus length", 
         y = "Area sensitivity")
)

plots_quality_allsp_no_Ritland <- posthocLM_plots(betas = quality_betas, # Plot lms
                                                species_set = covs,
                                                trait_list = c("Tarsus_resid",
                                                               "log_Mass"))

(all.quality.tarsus <- 
plots_quality_allsp_no_Ritland[["Tarsus_resid"]] + 
  labs(title = "I. All species - ACD",
       x = "Residual tarsus length", 
       y = "ACD sensitivity")
)

all.area.mass + pass.area.eye + all.area.diet + pass.area.tarsus +
  plot_layout(guides = "collect")

ggsave("Figures/Figure4.jpeg",
       device = "jpeg",
       width =8,
       height = 8,
       dpi = 300  
)

# Plot contrast histograms ----

(all_contrast_area_strat_plot <- data.frame(x = all_contrast_area_strat) %>%
   ggplot(aes(x = x)) +
   geom_density(fill = "#FDE725") +
   theme_classic() +
   labs(title = "A. All species - area",
        x = "High strat. - Low strat.", y = "Density") + 
   geom_vline(xintercept = 0, linetype = "dashed",
              color = "black", size = 0.5)
)

(pass_contrast_area_strat_plot <- data.frame(x = pass_contrast_area_strat) %>%
    ggplot(aes(x = x)) +
    geom_density(fill = "#FDE725") +
    theme_classic() +
    labs(title = "B. Passeriformes - area",
         x = "High strat. - Low strat.", y = "Density") + 
    geom_vline(xintercept = 0, linetype = "dashed",
               color = "black", size = 0.5)
)

(pass_contrast_acd_strat_plot <- data.frame(x = pass_contrast_quality_strat) %>%
  ggplot(aes(x = x)) +
  geom_density(fill = "#FDE725") +
    theme_classic() +
  labs(title = "I. Passeriformes - ACD",
       x = "High strat. - Low strat.", y = "Density") + 
  geom_vline(xintercept = 0, linetype = "dashed",
             color = "black", size = 0.5)
)

(pass_contrast_dist_strat_plot <- data.frame(x = pass_contrast_dist_strat) %>%
    ggplot(aes(x = x)) +
    geom_density(fill = "#FDE725") +
    theme_classic() +
    labs(title = "J. Passeriformes - isolation",
         x = "High strat. - Low strat.", y = "Density") + 
    geom_vline(xintercept = 0, linetype = "dashed",
               color = "black", size = 0.5)
)

(all_contrast_area_trophic_plot <- data.frame(x = all_contrast_area_trophic2) %>%
    ggplot(aes(x = x)) +
    geom_density(fill = "#FDE725") +
    theme_classic() +
    labs(title = "K. All species - area",
         x = "Frugivore - Vertivore", y = "Density") + 
    geom_vline(xintercept = 0, linetype = "dashed",
               color = "black", size = 0.5)
)

(all_contrast_acd_trophic_plot <- data.frame(x = all_contrast_acd_niche2) %>%
    ggplot(aes(x = x)) +
    geom_density(fill = "#FDE725") +
    theme_classic() +
    labs(title = "L. All species - ACD",
         x = "Invertivore - Omnivore", y = "Density") + 
    geom_vline(xintercept = 0, linetype = "dashed",
               color = "black", size = 0.5)
)

all_contrast_area_strat_plot + pass_contrast_area_strat_plot + pass_contrast_acd_strat_plot + pass_contrast_dist_strat_plot + all_contrast_area_trophic_plot + all_contrast_acd_trophic_plot

# Put it all together ----

scatter_plots <- all.area.diet + all.area.mass + pass.area.eye + pass.area.tarsus + 
  plot_layout(guides = "collect")

(all_contrast_area_strat_plot + pass_contrast_area_strat_plot) / cont_vars_plot  / scatter_plots +
  plot_layout(heights = c(2,2,4))

ggsave("Figures/Last_figure.pdf",
       device = "pdf",
       width =7,
       height = 10,
       dpi = 300  
)
