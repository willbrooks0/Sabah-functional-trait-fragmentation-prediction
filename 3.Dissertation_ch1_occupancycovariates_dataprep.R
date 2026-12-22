#
# Dissertation chapter 1 DATA PREPARATION
# Sabah multi-species occupancy model and correlation with dispersal and vision
# Generating landscape data covariates
# Nov 3 2025
#
# Will Brooks
####

setwd("~/Desktop/Dissertation/Analysis/Sabah_CH1/")

# Clear environment and load packages ----

rm(list = ls()) # clean environment

library(tidyverse)
library(sf)
library(terra)
library(landscapemetrics)
library(GGally)
library(coveR2)
library(viridis)
library(spatialEco)
library(Makurhini)

# Load data ----

# Lidar data
ACD_raster <- rast("Data/Spatial_data/zenodo4549461_goodSabahOnly/GAO_ACD_30m_unmasked.tif") # aboveground carbon density
plot(ACD_raster)

ACD_raster_cropped <- crop(ACD_raster, c(480000,567000,490000,530000))
plot(ACD_raster_cropped)

ACD_forestcover <- ACD_raster_cropped > 40
ACD_forest <- classify(ACD_forestcover, cbind(FALSE, NA))
ACD_forest <- classify(ACD_forest, cbind(TRUE, 1))
plot(ACD_forest,col="black")

ACD_raster_masked <- crop(ACD_raster, c(480000,567000,490000,530000)) * ACD_forest # Mask ACD raster with the forest cover to only get forest quality of the areas we are counting as forest
plot(ACD_raster_masked)

# Get patch sizes
forest_patches <- patches(ACD_forest, directions = 4)
patch_sizes <- freq(forest_patches)

large_patches <- patch_sizes[patch_sizes[,"count"] > 30000, "value"]
large_patches_raster <- classify(forest_patches, rcl = cbind(large_patches, 1), others = NA)
continous_forest <- mask(ACD_forest, large_patches_raster)
plot(continous_forest,col="black")

writeRaster(ACD_forest,
            "Data/Spatial_data/ACD_forest.tif",
            overwrite=TRUE)
writeRaster(continous_forest,
            "Data/Spatial_data/continous_forest.tif",
            overwrite=TRUE)
writeRaster(ACD_raster_masked,
            "Data/Spatial_data/ACD_raster_masked.tif",
            overwrite=TRUE)

# Load sampling data
sampling2023 <- read.csv("Data/Borneo2023_acoustic.csv") %>% 
  select(Location,Lat,Long) %>%
  mutate(year= "2023")
sampling2025 <- read.csv("Data/Borneo2025_acoustic.csv") %>%
  select(Location,Lat,Long) %>%
  mutate(year= "2025")
remote <- rbind(sampling2023,sampling2025) %>%
  mutate(transect=substr(Location, 1, nchar(Location)-1)) 

# Create spatial object for sampling sites
sites <- st_as_sf(remote, coords = c("Long", "Lat"), crs = 4326)
sites_utm <- st_transform(sites, crs(ACD_forest))

plot(ACD_forest,col="blue")
points(sites_utm) # add to points to make sure every looks ok

plot(crop(ACD_forest, c(540000,567000,505000,530000))) # check benta sites
points(sites_utm)

# Elevation from ASTER Global Digital Elevation Model V003
elevation_raster <- merge(
  rast("Data/Spatial_data/ASTER_DEM/ASTGTMV003_N04E117_dem.tif"),
  rast("Data/Spatial_data/ASTER_DEM/ASTGTMV003_N04E116_dem.tif")
)
elevation_raster <- project(elevation_raster, crs(ACD_raster), method = "near")
plot(elevation_raster)

# Check forest threshold ----

ACD_points_test <- extract(ACD_raster_cropped, sites_utm) %>% 
  mutate(Location = sites$Location) %>%
  mutate(Landcover = case_when(Location %in% c("26A","29A","29B","29C","50A","50B","50C","51A","51B","51C") ~ "oil palm",
                          TRUE ~ "forest"))

ggplot(ACD_points_test, aes(x = GAO_ACD_30m_unmasked, fill = Landcover)) +
  geom_density(alpha = 0.4) +
  theme_minimal()+
  geom_vline(xintercept = 40, linetype = "dashed") +
  labs(x = "Aboveground carbon density (ACD)", y = "Density")

ggsave("Figures/Supplemental/ACD_threshold.jpeg",
       device = "jpeg",
       width = 7,                     
       height = 4,                     
       dpi = 300                       
)

# Generate elevation related predictors ----

# Generate different DEM related metrics
tpi <- tpi(elevation_raster, win = "circle", scale=2500)
slope <- terrain(elevation_raster, v = "slope", unit = "degrees")
aspect <- terrain(elevation_raster, v = "aspect")

plot(tpi)
plot(slope)
plot(aspect)

# Extract elevation, TPI, slope, and aspect at each site
elevation_points <- extract(elevation_raster, sites_utm)
tpi_points <- extract(tpi, sites_utm)
slope_points <- extract(slope, sites_utm)
aspect_points <- extract(aspect, sites_utm)

# Generate forest quality related predictors ----

# Get forest quality in radius
quality_buffer <- function(radius) {
  points <- vect(sites_utm)
  # Create buffers around the points
  buffers <- buffer(points, width = radius)
  # Extract the mean pixel values within each buffer
  extract(ACD_raster, buffers, fun = mean, na.rm = TRUE) %>%
    select("ID",!!paste0("quality_",radius,"_buffer") := "GAO_ACD_30m_unmasked")
}

# Use lapply to get forest cover in buffers of varying sizes
quality_buffer_out <- lapply(c(100,200,500,1000),
                             quality_buffer) %>%
  reduce(full_join, by = "ID") %>%
  arrange(ID)
quality_buffer_out[is.na(quality_buffer_out)] <- 0

# Get forest quality in radius with mask so it gets only the quality of mature forest
quality_buffer_mask <- function(radius) {
  points <- vect(sites_utm)
  # Create buffers around the points
  buffers <- buffer(points, width = radius)
  # Extract the mean pixel values within each buffer
  extract(ACD_raster_masked, buffers, fun = mean, na.rm = TRUE) %>%
    select("ID",!!paste0("quality_mask_",radius,"_buffer") := "GAO_ACD_30m_unmasked")
}

# Use lapply to get forest cover in buffers of varying sizes
quality_buffer_mask_out <- lapply(c(100,200,500,1000),
                                  quality_buffer_mask) %>%
  reduce(full_join, by = "ID") %>%
  arrange(ID)
quality_buffer_mask_out[is.na(quality_buffer_mask_out)] <- 0

# Generate forest area related predictors ----

# Get patch size of the largest patch within 100 meters
max_dist <- 100  # meters
forest_polygons <- as.polygons(forest_patches, dissolve = TRUE, na.rm = TRUE) %>%
  st_as_sf()
nearby_list <- st_is_within_distance(sites_utm, forest_polygons, dist = max_dist)
largest_patch_ids <- sapply(nearby_list, function(idx) {
  if (length(idx) == 0) return(NA)  # no patch nearby
  areas <- st_area(forest_polygons[idx, ])
  idx[which.max(areas)]
})
largest_patch_ids <- forest_polygons$patches[largest_patch_ids]
patchsize_points <- as.data.frame(largest_patch_ids) %>% 
  left_join(patch_sizes,by = c("largest_patch_ids"="value")) %>%
  mutate(fragment_size = count * 900 * 0.0001) %>% # convert to hectares, pixel count * 30 meter spatial resolution conversion * square meter to hectare conversion
  select(fragment_size)
patchsize_points[is.na(patchsize_points)] <- 0

# Sample % forest cover within radius
forestcover_buffer <- function(radius) { # Creating a function to sample the landcover raster at each site, the x argument is just the buffer width. I am doing this because the sample_lsm doesn't allow a vector different widths.
  sample_lsm(landscape = ACD_forestcover, 
             what = "lsm_c_pland",
             shape = "circle",
             y = sites_utm, 
             size = radius) %>% # See the width argument here
    subset(class=="1") %>% # selecting class 1, which is forest
    select("plot_id",!!paste0("forestcover_",radius,"_buffer") := "value") # Selecting only the % cover value and renaming to show which buffer width we are using. The !! and := are necessary to call a function within renaming
}

# Use lapply to get forest cover in buffers of varying sizes
forestcover_buffer_out <- lapply(c(100,200,500,1000),
                                 forestcover_buffer) %>%
  reduce(full_join, by = "plot_id") %>%
  arrange(plot_id)
forestcover_buffer_out[is.na(forestcover_buffer_out)] <- 0

# Generate edge related predictors ----

# Estimate edge density within radii
ed_buffer <- function(radius) { # Creating a function to sample the landcover raster at each site, the x argument is just the buffer width. I am doing this because the sample_lsm doesn't allow a vector different widths.
  sample_lsm(landscape = ACD_forestcover, 
             what = "lsm_c_ed",
             shape = "circle",
             y = sites_utm, 
             size = radius) %>% # See the width argument here
    subset(class=="1") %>% # 
    select("plot_id",!!paste0("ed_",radius,"_buffer") := "value") # Selecting only the % cover value and renaming to show which buffer width we are using. The !! and := are necessary to call a function within renaming
}

# Use lapply to get forest cover in buffers of varying sizes
ed_buffer_out <- lapply(c(100,200,500,1000),
                        ed_buffer) %>%
  reduce(full_join, by = "plot_id") %>%
  arrange(plot_id)
ed_buffer_out[is.na(ed_buffer_out)] <- 0

# Get distance to edge

# Get non-forest and convert to polygon
ACD_non_forest <- classify(ACD_forestcover, cbind(TRUE, NA))

vector_polygons_non_forest <- as.polygons(ACD_non_forest, dissolve = TRUE, na.rm = TRUE) %>%
  st_as_sf()

# Calculate distances from points to polygons
nearest_edge <- st_distance(sites_utm, vector_polygons_non_forest)

# Generate isolation related predictors ----

# get distance from points to continuous forest

# Convert raster to points
vector_polygons <- as.polygons(continous_forest, dissolve = TRUE, na.rm = TRUE) %>%
  st_as_sf()

# Calculate distances from points to polygons
distances <- st_distance(sites_utm, vector_polygons)

# Find the nearest distance for each point
nearest_distances <- apply(distances, 1, min)

# get connectivity metric
medium_patches <- patch_sizes[patch_sizes[,"count"] >= 11, "value"] # select only patches larger than 1 hectare, assuming that smaller patches contribute less to connectivity
medium_patches2 <- classify(forest_patches, rcl = cbind(medium_patches, 1), others = NA)
medium_patches3 <- mask(ACD_forest, medium_patches2)
plot(medium_patches2)

forest_polygons2 <- as.polygons(medium_patches2, dissolve = TRUE, na.rm = TRUE) %>%
  st_as_sf()

forest_polygons3 <- forest_polygons2 %>% 
  st_cast("POLYGON")
forest_polygons3

PC <- MK_dPCIIC(nodes = forest_polygons3, attribute = NULL,
                distance = list(type = "centroid"),
                metric = "PC", probability = 0.05,
                distance_thresholds = c(1000,5000,10000))

d1000_df <- as.data.frame(PC$d1000)[,-6]
d1000_df$patches <- medium_patches
dPCflux1000_points <- as.data.frame(largest_patch_ids) %>% 
  left_join(d1000_df,by = c("largest_patch_ids"="patches")) %>%
  select(dPCflux)
dPCflux1000_points[is.na(dPCflux1000_points)] <- 0

d5000_df <- as.data.frame(PC$d5000)[,-6]
d5000_df$patches <- medium_patches
dPCflux5000_points <- as.data.frame(largest_patch_ids) %>% 
  left_join(d5000_df,by = c("largest_patch_ids"="patches")) %>%
  select(dPCflux)
dPCflux5000_points[is.na(dPCflux5000_points)] <- 0

d10000_df <- as.data.frame(PC$d10000)[,-6]
d10000_df$patches <- medium_patches
dPCflux10000_points <- as.data.frame(largest_patch_ids) %>% 
  left_join(d10000_df,by = c("largest_patch_ids"="patches")) %>%
  select(dPCflux)
dPCflux10000_points[is.na(dPCflux10000_points)] <- 0

# Combine covariates and add to site dataset ----
covs <- bind_cols(remote,
                  st_coordinates(sites_utm),
                  elevation =  elevation_points[,2],
                  quality_buffer_out[,-1],
                  quality_buffer_mask_out[,-1],
                  fragment_size = patchsize_points,
                  forestcover_buffer_out[,-1],
                  dist_edge = as.numeric(nearest_edge),
                  ed_buffer_out[,-1],
                  dist_cont = nearest_distances,
                  tpi = tpi_points[,2],
                  slope = slope_points[,2],
                  aspect = aspect_points[,2],
                  dPCflux1000 = dPCflux1000_points[,1],
                  dPCflux5000 = dPCflux5000_points[,1],
                  dPCflux10000 = dPCflux10000_points[,1]
                  ) 

# Explore and write dataset ----

# map covs to check accuracy

# Define a continuous color gradient

plot_var_map <- function(var,map){
  
  num_colors <- 100  # Adjust based on desired resolution
  col_values <- cut(var + 1, breaks = seq(min(var, na.rm=TRUE), max(var, na.rm=TRUE) + 1, length.out = num_colors), labels = FALSE)
  col_pal <- viridis(num_colors)
  
  plot(map,col = c("white","lightgray"))
  points(st_coordinates(sites_utm), col = col_pal[col_values], pch = 16, cex = 1)
  
}

plot_var_map(covs$elevation, map = crop(ACD_forestcover, c(480000,567000,490000,530000)))
plot_var_map(covs$tpi, map = crop(ACD_forestcover, c(480000,567000,490000,530000)))
plot_var_map(covs$slope, map = crop(ACD_forestcover, c(480000,567000,490000,530000)))
plot_var_map(covs$aspect, map = crop(ACD_forestcover, c(480000,567000,490000,530000)))

plot_var_map(var = covs$dist_cont, map = crop(ACD_forestcover, c(480000,567000,490000,530000)))
plot_var_map(var = covs$dist_edge, map = crop(ACD_forestcover, c(480000,567000,490000,530000)))
plot_var_map(var = log(covs$fragment_size+0.00001), map = crop(ACD_forestcover, c(480000,567000,490000,530000))) 
plot_var_map(var = covs$forestcover_1000_buffer, map = crop(ACD_forestcover, c(480000,567000,490000,530000)))
plot_var_map(var = covs$ed_100_buffer, map = crop(ACD_forestcover, c(480000,567000,490000,530000)))
plot_var_map(var = log(covs$dist_edge+0.00001), map = crop(ACD_forestcover, c(480000,567000,490000,530000)))
plot_var_map(var = covs$quality_100_buffer, map = crop(ACD_forestcover, c(480000,567000,490000,530000)))
plot_var_map(var = covs$quality_mask_100_buffer, map = crop(ACD_forestcover, c(480000,567000,490000,530000)))
plot_var_map(var = scale(covs$dPCflux1000), map = crop(ACD_forestcover, c(480000,567000,490000,530000)))
plot_var_map(var = scale(covs$dPCflux5000), map = crop(ACD_forestcover, c(480000,567000,490000,530000)))
plot_var_map(var = scale(covs$dPCflux10000), map = crop(ACD_forestcover, c(480000,567000,490000,530000)))

# Plot the radius and input data 
forest_quality_cropped <- crop(ACD_raster, c(540000,567000,505000,520000))
forestcover_cropped <- crop(ACD_forestcover, c(540000,567000,505000,520000))
points <- vect(sites_utm)
buffers100 <- buffer(points, width = 100)
buffers1000 <- buffer(points, width = 1000)

plot(forest_quality_cropped)
plot(buffers100, add=TRUE, border="red", lwd=2)
plot(buffers1000, add=TRUE, border="red", lwd=2)

plot(forestcover_cropped,col=c("white","brown"))
plot(continous_forest,add=TRUE,col = "darkgreen")
plot(buffers100, add=TRUE, border="blue", lwd=2)
plot(buffers1000, add=TRUE, border="blue", lwd=2)

# compare landscape covs
ggpairs(data = covs[-c(1:7,10:12,14:16,18:20,24:26,29,30)],
        axisLabels = "none")

write.csv(covs,"Data/Sabah_ch1_occ_covs.csv",row.names = FALSE)

