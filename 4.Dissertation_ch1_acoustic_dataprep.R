#
# Dissertation chapter 1 DATA PREPARATION
# Sabah multi-species occupancy model and correlation with dispersal and vision
# Harmonizing acoustic data and packaging together with effort data
# Feb 18 2025
#
# Will Brooks
####

# Rough outline:
# 1. Load effort data, etc. that represents where we were sampling and how long
# 2. Tally detections across arbimon files and put into large dataframe
# 3. Tally detections across birdnet folders and put into large dataframe
# 4. Join two dataframes using name conversion file
# 5. Find detections with little validation across both methods and check them for errors
# 6. Subset dataframe so it only includes relevant sites
# 7. Reformat for Spoccupancy borrowing from previously written code


setwd("~/Desktop/Dissertation/Analysis/Sabah_CH1/")

# Clear environment, load packages, make functions, and load essential data ----

rm(list = ls()) # clean environment

library(tidyverse)
library(terra)
library(sf)
library(ggplot2)
library(patchwork)

lowercase_and_replace <- function(text) {
  text <- tolower(text)   # Convert the text to lowercase
  gsub(" ", "_", text)   # Replace spaces with underscores
}

name_conversion <- read.csv("~/Desktop/Dissertation/Analysis/Sabah_species_names_MASTER.csv") %>%
  mutate(Latin_name_arbimon = lowercase_and_replace(Latin_name_arbimon))

# Create data package for spoccupancy ----

# Load data ----

# Load sampling data
accoustic2023 <- read.csv("Data/Borneo2023_acoustic.csv") 
samp_events2023 <- accoustic2023 %>%
  mutate(transect=substr(Location, 1, nchar(Location)-1)) %>%
  rowwise() %>%
  subset(!is.na(Songmeter_.)) %>%
  mutate(date = list(seq.Date(mdy(Start_date), mdy(Finish_date), by = "day")),
         songmeter = paste0("SONGMETER",Songmeter_.)) %>%
  unnest(date) %>%
  select(Location, date,songmeter) %>%
  mutate(unique_id=paste0(Location,date))

accoustic2025 <- read.csv("Data/Borneo2025_acoustic.csv") 
samp_events2025 <- accoustic2025 %>%
  mutate(transect=substr(Location, 1, nchar(Location)-1)) %>%
  rowwise() %>%
  subset(!is.na(Songmeter_.)) %>%
  mutate(date = list(seq.Date(mdy(Date), mdy(Finish_date_time), by = "day")),
         songmeter = paste0("SONGMETER",Songmeter_.)) %>%
  unnest(date) %>%
  select(Location, date,songmeter) %>%
  mutate(unique_id=paste0(Location,date))

samp_events <- bind_rows(samp_events2023,samp_events2025)

# Load in Arbimon data ----

# This function to selects the name out of the arbmion file list
name_select <- function(x) {
  unlist(strsplit(x, split = "-"))[2]
}

# Load presence and absence data. This is intending to only be used with the pattern matching output.
files <- list.files(path = "Data/Arbimon/pattern_matching_1000recordings_2023/cleaned", full.names = T) #create list of all files

names <- unlist(lapply(files,name_select))
max(table(names)) # make sure that there is only one of each species

arbimon2023_df <- data.frame()

for (i in 1:length(files)){
  dat <- read.csv(files[i]) %>% 
    #combine site and date to create a simple unique id for each sampling event
    mutate(unique_id=paste0(site,year,"-",sprintf("%02d", month),"-",sprintf("%02d", day))) %>%
    # make pres/abs values binary
    mutate(det=case_when(validated=="present"~1, validated=="not present"~0)) %>%
   # group by unique id
    group_by(unique_id) %>%
    # sum all observations per site per day
    reframe(unique_id=unique_id,arbimon_count=sum(det,na.rm=TRUE)) %>%
    # add column for species
    mutate(Species = names[i]) %>%
    unique()
  
  # Append to results dataframe
  arbimon2023_df <- bind_rows(arbimon2023_df, dat)
}

# Load presence and absence data. This is intending to only be used with the pattern matching output.
files <- list.files(path = "Data/Arbimon/pattern_matching_1000recordings_2025/cleaned", full.names = T) #create list of all files

names <- unlist(lapply(files,name_select))
max(table(names)) # make sure that there is only one of each species

arbimon2025_df <- data.frame()

for (i in 1:length(files)){
  dat <- read.csv(files[i]) %>% 
    #combine site and date to create a simple unique id for each sampling event
    mutate(unique_id=paste0(site,year,"-",sprintf("%02d", month),"-",sprintf("%02d", day))) %>%
    # make pres/abs values binary
    mutate(det=case_when(validated=="present"~1, validated=="not present"~0)) %>%
    # group by unique id
    group_by(unique_id) %>%
    # sum all observations per site per day
    reframe(unique_id=unique_id,arbimon_count=sum(det,na.rm=TRUE)) %>%
    # add column for species
    mutate(Species = names[i]) %>%
    unique()
  
  # Append to results dataframe
  arbimon2025_df <- bind_rows(arbimon2025_df, dat)
}

arbimon_df <- bind_rows(arbimon2023_df, arbimon2025_df) %>%
  mutate(Species = if_else(Species == "stachyris_erythroptera", "cyanoderma_erythropterum", Species)) # resolve taxonomic change made between field seasons

# Load in Birdnet data ----

# Define the main directory containing species folders
main_dir <- "Data/Birdnet/Segments_manual_validation2023"

# List species folders (subdirectories in main_dir)
species_folders <- list.dirs(main_dir, recursive = FALSE)

# Empty dataframe to store results
birdnet2023_df <- data.frame()

# Loop through each species folder
for (species_folder in species_folders) {
  species_name <- basename(species_folder)  # Extract species name
  
  # Define path to the "positive" folder
  positive_folder <- file.path(species_folder, "positive")
  
  if (dir.exists(positive_folder)) {
    # List all files in the positive folder
    files <- list.files(positive_folder, full.names = TRUE, pattern = "\\.wav$")  # Adjust pattern if needed
    
    if (length(files) > 0) {
      # Extract location and date from filenames
      file_info <- data.frame(
        Filename = basename(files),
        songmeter = str_extract(files, "(?<=_)(SONGMETER\\d+)(?=_)"),
        Date = str_extract(files, "(?<=_)(\\d{8})(?=_)"),
        stringsAsFactors = FALSE
      )
      
      # Count occurrences per species, location, and date
      summary <- file_info %>%
        group_by(songmeter, Date) %>%
        summarise(birdnet_count = n(), .groups = "drop") %>%
        mutate(Species = species_name)
      
      # Append to results dataframe
      birdnet2023_df <- bind_rows(birdnet2023_df, summary)
    }
  }
}

# Define the main directory containing species folders
main_dir <- "Data/Birdnet/Segments_manual_validation2025"

# List species folders (subdirectories in main_dir)
species_folders <- list.dirs(main_dir, recursive = FALSE)

# Empty dataframe to store results
birdnet2025_df <- data.frame()

# Loop through each species folder
for (species_folder in species_folders) {
  species_name <- basename(species_folder)  # Extract species name
  
  # Define path to the "positive" folder
  positive_folder <- file.path(species_folder, "positive")
  
  if (dir.exists(positive_folder)) {
    # List all files in the positive folder
    files <- list.files(positive_folder, full.names = TRUE, pattern = "\\.wav$")  # Adjust pattern if needed
    
    if (length(files) > 0) {
      # Extract location and date from filenames
      file_info <- data.frame(
        Filename = basename(files),
        songmeter = str_extract(files, "(?<=_)(SONGMETER\\d+)(?=_)"),
        Date = str_extract(files, "(?<=_)(\\d{8})(?=_)"),
        stringsAsFactors = FALSE
      )
      
      # Count occurrences per species, location, and date
      summary <- file_info %>%
        group_by(songmeter, Date) %>%
        summarise(birdnet_count = n(), .groups = "drop") %>%
        mutate(Species = species_name)
      
      # Append to results dataframe
      birdnet2025_df <- bind_rows(birdnet2025_df, summary)
    }
  }
}

birdnet_df <- bind_rows(birdnet2023_df, birdnet2025_df)

# Combine the two datasets ----

# no detections for each method
(n_detections_ar <- nrow(subset(arbimon_df,arbimon_count > 0)))
(n_species_ar <- n_distinct(subset(arbimon_df,arbimon_count > 0)$Species))
n_detections_ar/n_species_ar

(n_detections_bn <- nrow(subset(birdnet_df,birdnet_count > 0)))
(n_species_bn <- n_distinct(subset(birdnet_df,birdnet_count > 0)$Species))
n_detections_bn/n_species_bn

combined_df <- samp_events %>% 
  full_join(arbimon_df,by = "unique_id") %>%
  left_join(select(name_conversion, Latin_name_arbimon, Birdnet_code, Common_name),by = c("Species"="Latin_name_arbimon")) %>%
  mutate(Date = gsub("-", "", date)) %>%
  full_join(birdnet_df,by = c("Date","songmeter",c("Birdnet_code"="Species"))) 

# remove those that were not included in the survey dataset (salt lick, etc.). These should be check to make sure they weren't removed in error.
combined_df2 <- combined_df %>%
  subset(!is.na(Location)) %>% 
  mutate(birdnet_count = if_else(is.na(birdnet_count),0,birdnet_count)) %>%
  mutate(arbimon_count = if_else(is.na(arbimon_count),0,arbimon_count)) %>%
  mutate(total_count = birdnet_count + arbimon_count) %>%
  subset(!is.na(Species))
# for some reason Songmeter 4 has nothing, check on that

hist_det <- 
  combined_df2 %>%
  group_by(Common_name) %>%
  reframe(detections = sum(total_count > 0)) %>%
ggplot(aes(x = detections)) + 
  geom_histogram() +
  labs(x = "Detections", y="Species count",title = "B.") +
  theme_test()

hist_rec <- 
  combined_df2 %>%  
  group_by(Location,Common_name) %>%
  reframe(total_count = sum(total_count)) %>%
  ungroup() %>%
  group_by(Common_name) %>%
  reframe(detections = sum(total_count > 0)) %>%
ggplot(aes(x = detections)) + 
  geom_histogram() +
  labs(x = "Recorders", y="Species count",title = "A.") +
  theme_test()

hist_rec + hist_det
 
ggsave("Figures/Supplemental/hist_detections.jpeg",
       device = "jpeg",
       width =10,
       height = 4,
       dpi = 300  
)

richness <- combined_df2 %>% 
  subset(total_count > 0) %>% 
  group_by(Location) %>% 
  reframe(richness = n_distinct(Species))

# total detections
(n_detections <- nrow(subset(combined_df2,total_count > 0)))
(n_species <- n_distinct(combined_df2$Species))
n_detections/n_species
sd(table(subset(combined_df2,total_count > 0)$Species))
  
plot(arbimon_count~birdnet_count,data=combined_df2)

# set up dataframe for error checking
error_checking <- combined_df2 %>% 
  subset(total_count == 1) 

# Check all those where either program didn't detect
error_checking_arbimon <- subset(error_checking,birdnet_count == 0) %>%
  arrange(Common_name)
error_checking_birdnet <- subset(error_checking,arbimon_count == 0) %>%
  arrange(Birdnet_code) 

# add file path
error_checking_birdnet$filepath <- paste0("*/",error_checking_birdnet$Birdnet_code,"/Positive/*",error_checking_birdnet$songmeter,"_",error_checking_birdnet$Date,"*")

write.table(error_checking_birdnet$filepath, file = "Data/Birdnet_error_check.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# Plot each species on a map to check further ----

# I have this commented out because it takes a very long time

# TCH_raster <- rast("Data/Spatial_data/zenodo4549461_goodSabahOnly/GAO_TCH_30m_unmasked.tif")
# TCH_raster <- crop(TCH_raster, c(480000,567000,490000,530000))
# plot(TCH_raster)
# 
# acoustic_all_years <- rbind(select(accoustic2023,Location,Lat,Long),
#       select(accoustic2025,Location,Lat,Long))
# 
# points <- st_as_sf(acoustic_all_years, 
#                    coords = c("Long", "Lat"), 
#                    crs = 4326)
# points_utm <- st_transform(points, crs(TCH_raster)) 
# points(points_utm, col = "white")
# 
# species <- unique(combined_df2$Common_name)
# par(mfrow = c(4, 4))
# 
# for (sp in species){
#   present <- subset(combined_df2, Common_name == sp) %>%
#     group_by(Location) %>%
#     reframe(present = if_else(sum(total_count) > 0,1,0))
#   points_present <- points_utm %>%
#     right_join(present,by="Location") %>%
#     subset(present == 1)
#   plot(TCH_raster)
#   title(main = paste0(sp," n=",nrow(points_present)))
#   points(points_present, col = "white")
# }
#   
# par(mfrow = c(1, 1))



# Assemble into spoccupancy compatible data ----

# Read in covariates
covs_all <- read.csv("Data/Sabah_ch1_occ_covs.csv")
loc_sm <- samp_events %>% 
  select(Location,songmeter) %>%
  distinct()
covs <- covs_all %>%
  left_join(loc_sm,by="Location") %>%
  subset(forestcover_100_buffer > 0) %>% # Select sites with forest cover
  subset(!is.na(songmeter)) %>%
  subset(!(Location %in% c("5C","6A","35A","36A","39B","39C"))) %>% # songmeters lost for 5C and 6A. 35A was too close to a previous sampling point. Time zone screwed up on songmeter for 36A. 39 ran out of battery.
  arrange(Location)

# summary stats for predictors
mean(covs$quality_mask_100_buffer)
mean(covs$fragment_size[covs$fragment_size<2700])
mean(covs$ed_100_buffer)
mean(covs$dist_cont)
mean(covs$tpi)

sd(covs$quality_mask_100_buffer)
sd(covs$fragment_size[covs$fragment_size<2700])
sd(covs$ed_100_buffer)
sd(covs$dist_cont)
sd(covs$tpi)

covs %>%
  mutate(frag_class = case_when(fragment_size>2700 ~ "Large", 
                                fragment_size<2700 & fragment_size > 100 ~ "Medium", 
                                fragment_size<100 ~ "Small")) %>%
    group_by(frag_class) %>%
    reframe(count = n())

covs %>%
  group_by(transect) %>%
  reframe(fragment_size = max(fragment_size),
          quality_100_buffer = mean(quality_100_buffer)) %>%
  mutate(frag_class = case_when(fragment_size>2700 ~ "Large", 
                                fragment_size<2700 & fragment_size > 100 ~ "Medium", 
                                fragment_size<100 ~ "Small")) %>%
  group_by(frag_class) %>%
  reframe(count = n())

write.csv(covs,"Data/Sabah_CH1_input_occ_covs.csv")

# Sampling events for fragmentation
sampling_events <- samp_events %>%
   subset(Location %in% covs$Location) %>%
   arrange(Location) 

 # Effort data
effort_AM2023 <- read.csv("Data/Songmeter_effort_AM2023.csv")
effort_AM2025 <- read.csv("Data/Songmeter_effort_AM2025.csv")

effort_PM2023 <- read.csv("Data/Songmeter_effort_PM2023.csv") 
effort_PM2025 <- read.csv("Data/Songmeter_effort_PM2025.csv")

effort_riverine2023 <- read.csv("Data/Songmeter_effort_riverine2023.csv") 
effort_riverine2025 <- read.csv("Data/Songmeter_effort_riverine2025.csv")

effort_AM <- rbind(effort_AM2023,effort_AM2025) %>%
  subset(site %in% unique(covs$Location)) %>%
  arrange(site) %>%
  dplyr::select("V1","V2","V3","V4") %>%
  mutate(across(everything(), as.numeric)) %>%
  as.matrix()

effort_PM <- rbind(effort_PM2023,effort_PM2025) %>%
  subset(site %in% unique(covs$Location)) %>%
  arrange(site) %>%
  dplyr::select("V1","V2","V3","V4") %>%
  mutate(across(everything(), as.numeric)) %>%
  as.matrix()

effort_riverine <- rbind(effort_riverine2023,effort_riverine2025) %>%
  subset(site %in% unique(covs$Location)) %>%
  arrange(site) %>%
  dplyr::select("V1","V2","V3","V4") %>%
  mutate(across(everything(), as.numeric)) %>%
  as.matrix()

det.covs <- list(effort_AM = effort_AM,
                  effort_PM = effort_PM,
                 effort_riverine = effort_riverine)

# cycle through species and put into array for spoccupancy
species_set <- unique(combined_df2$Species)

y <- list() # create empty list to fill all the species data
removed <- list()

y_array <- array(0, dim=c(length(species_set),nrow(covs),4),
                 dimnames = list(
                   species_set,
                   1:nrow(covs),
                   c("V1","V2","V3","V4")))

for (i in 1:length(species_set)){
  dat <- subset(combined_df2,Species==species_set[i]) %>% 
    # remove extra sites. note: some sites have an extra two hours of surveying, this can be accounted in effort covariates
    right_join(sampling_events, by = "unique_id") %>%
    #sort by unique id 
    arrange(unique_id) %>%
    # mark non-zeros as 1
    mutate(det=if_else(total_count > 0, 1, 0)) %>%
    mutate(det=if_else(is.na(det), 0, det)) %>%
    unique() %>%
    # The following separates out each visit into its own column
    select(Location.y,det) %>%
    group_by(Location.y) %>%
    mutate(index = paste0("V",row_number())) %>% 
    pivot_wider(id_cols = Location.y, names_from = index, values_from = det)
  
  dat[is.na(dat)] <- 0 # Set NAs to 0
  
  # Count transect records
  transect_counts <- dat %>% 
    mutate(seen = if_else(sum(V1,V2,V3,V4) > 0, 1, 0))
  
  # Remove species if they are recorded in fewer than 3 transects
  if(sum(transect_counts$seen) < 3){
    removed <- append(removed,species_set[i])
  }
  # Add the data to a list
  y[[species_set[i]]] <- dat
  
  # Add the data to an array
  y_array[species_set[i],,] <- as.matrix(dat[,2:5])
  
}

# remove species observed at fewer than 3 transects
y_array_rem <- y_array[!(species_set %in% unlist(removed)),,]

str(y_array_rem)

# Create data bundle
sabah_frag <- list(y = y_array_rem, 
              occ.covs = select(
                covs, 
                -Location,
                -Lat,
                -Long,
                -songmeter,
                -X,
                -Y
              ),
              det.covs = det.covs,
              coords = select(
                covs, X, Y
              )
)
str(sabah_frag)

# Save data package
save(y_array, 
     det.covs,
     covs,
     sabah_frag,
     file = "Data/Sabah_occ_data_package.RData")

