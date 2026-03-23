setwd("~~")

library(sdm)
library(geodata)
library(tidyverse)
library(usdm)
library(terra)
library(coodinateCleaner)

#Study region of Interest
#roi <- rnaturalearth::ne_countries(continent = "Africa")
#roi <- vect(roi)

#Species occurence records
sp <- sp_occurrence(genus = "", 
                    species = "", 
                    ext = roi, 
                    geo = TRUE)
names(sp)
#Cleaning the dataset
sp_clean <- sp %>% 
  dplyr::select(lon,lat) %>% 
  drop_na() %>% 
  distinct()
sp_clean

sp_clean <- clean_coordinate(
            x = sp_clean,
            lon = "lon",
            lat = "lat"
            tests = c(
                 "capital",
                 "zeros",
                 "institutions"
                  ), 
               value = "Clean"
) 

sp_clean$Species <-1
sp_clean
nrow(sp_clean)

write.csv(sp_clean, "directory of interest")
head(sp_clean)

# First, verify your data structure
str(sp_clean)
head(sp_clean)

# Check column names exactly
names(sp_clean)

# Check for missing values
sum(is.na(sp_clean$lat))
sum(is.na(sp_clean$lon))
sum(is.na(sp_clean$species))


# Make sure columns exist and are spelled correctly
# The function is case-sensitive!
"lat" %in% names(sp_clean)
"lon" %in% names(sp_clean)  # Note: your code uses "lon" but check if it might be "long" or "Long"
"Species" %in% names(sp_clean)

# Alternative: rename columns if needed
# sp_clean <- rename(sp_clean, lon = longitude)  # if your column is called "longitude"

# Ensure coordinates are numeric
class(sp_clean$lat)
class(sp_clean$lon)

# Convert if needed
sp_clean$lat <- as.numeric(sp_clean$lat)
sp_clean$lon <- as.numeric(sp_clean$lon)

# Check for character coordinates that should be numeric
unique(sp_clean$lat)[1:10]
unique(sp_clean$lon)[1:10]

install.packages("spThin")
library(spThin)

thin_result <- thin(
  loc.data = sp_clean,
  lat.col = "lat",
  long.col = "lon",
  spec.col = "Species",
  thin.par = 5,
  reps = 100,
  locs.thinned.list.return = TRUE,
  write.files = FALSE
)

# Number before thinning
n_before <- nrow(sp_clean)

# Before thinning
n_before <- nrow(sp_clean)

# After thinning
if (length(thin_result) == 0) {
  n_after <- 0
  n_removed <- n_before
} else {
  thin_best <- thin_result[[ which.max(sapply(thin_result, nrow)) ]]
  n_after <- nrow(thin_best)
  n_removed <- n_before - n_after
}

data.frame(
  Before = n_before,
  After = n_after,
  Removed = n_removed
)

# Number after thinning
class(n_after)
n_after <- as.integer(n_after)
class(n_before)
n_after <- nrow(thin_result)

# Number removed
n_removed <- n_before - n_after

# Print summary
data.frame(
  Before = n_before,
  After = n_after,
  Removed = n_removed
)



#Creating a spatvector Object
library(terra)

sp_clean_vect <- vect(sp_clean, geom = c("lon", "lat"), crs = "EPSG:4326")

plot(sp_clean_vect, add = TRUE)

sp_crop <- crop(sp_clean_vect, roi)
plot(sp_crop, add = TRUE, col = "red")

#Getting the climate data
clim <- worldclim_global(var = "bio", 
                         res = 2.5, 
                         path = "Directory of interest")
#Get list of bioclim files current dataset
bio_files <- list.files("Locate the files from the directory",
                        pattern = ".tif$", full.names = TRUE)
bio_files
# Stack the rasters
bio_stack <- rast(bio_files)
print(bio_stack)
plot(bio_stack)


# Crop and mask (assuming bounds is a SpatVector)

present <- crop(bio_stack, roi) %>%
  mask(roi)
names(present)
names(present) <- gsub(".*_bio_", "bio", names(present))

plot(present)


names(present) <- paste0("bio",1:19)
names(present)

clim_crop <- crop(present, roi, mask = TRUE)
plot(clim_crop)

#Topographical Variables
elev <- elevation_global(res = 2.5, path = "Locate the file from the directory")
elev <- rast("")
elev_crop <- crop(elev, roi, mask = TRUE)
plot(elev_crop)

names(elev_crop) <- "elevation"

#Combine all the predictors
preds <- c(present, elev_crop)
names(preds)

#Checking for multicollinearity
v <- vifcor(x= preds, th = 0.7)
v

preds_used <- exclude(preds,v)
preds_used
names(preds_used)

var_to_remove <- c("bio4","bio3","bio19","bio14","bio13","bio5")

preds_used <- preds_used[[ !names(preds_used) %in% var_to_remove ]]


names(preds_used)

writeRaster(preds_used, "directory",datatype = "INT4S",overwrite=TRUE)

#Keep as reference
#Training the model
d <- sdmData(formula = Species~.,
             train = sp_crop,
             predictors = preds_used,
             bg = 1000)
#Building the model
m <- sdm(formula = Species~.,
         data = d,
         methods = "maxent",
         replication = "sub",
         test.p = 30,
         n = 3)
p <- predict(object = m,preds_used, mean = TRUE)
plot(p)
###End here

library(terra)

## Future scenarios
# In R (using the `geodata` package)
fut_41_60_26 <- rast("")
plot(fut_41_60_26)
fut_41_60_26 <- crop(fut_41_60_26, roi) %>%
  mask(roi)
names(fut_41_60_26) <- gsub("wc2.1_2.5m_bioc_MPI-ESM1-2-HR_ssp126_2041-2060_", "bio", names(fut_41_60_26))
names(fut_41_60_26)
plot(fut_41_60_26)
fut_41_60_26 <- c(fut_41_60_26, elev_crop)
writeRaster(fut_41_60_26, "Directory/fut_41_60_26.tif",datatype = "INT4S",overwrite=TRUE)


fut_41_60_45 <- rast("I:/Ayoma Modelling work/Asia/Selected GCMs/MPI-ESM1-2-LR/wc2.1_2.5m_bioc_MPI-ESM1-2-HR_ssp245_2041-2060.tif")
plot(fut_41_60_45)
fut_41_60_45 <- crop(fut_41_60_45, roi) %>%
  mask(roi)
names(fut_41_60_45) <- gsub("wc2.1_2.5m_bioc_MPI-ESM1-2-HR_ssp245_2041-2060_", "bio", names(fut_41_60_45))
plot(fut_41_60_45)
fut_41_60_45 <- c(fut_41_60_45,elev_crop)
writeRaster(fut_41_60_45, "Directory",datatype = "INT4S",overwrite=TRUE)


fut_41_60_85 <- rast("I:/Ayoma Modelling work/Asia/Selected GCMs/MPI-ESM1-2-LR/wc2.1_2.5m_bioc_MPI-ESM1-2-HR_ssp585_2041-2060.tif")
plot(fut_41_60_85)
fut_41_60_85 <- crop(fut_41_60_85, roi) %>%
  mask(roi)
names(fut_41_60_85) <- gsub("wc2.1_2.5m_bioc_MPI-ESM1-2-HR_ssp585_2041-2060_", "bio", names(fut_41_60_85))
plot(fut_41_60_85)
fut_41_60_85 <- c(fut_41_60_85,elev_crop)
writeRaster(fut_41_60_85, "Directory/fut_41_60_85.tif", datatype = "INT4S",overwrite=TRUE)


fut_61_80_26 <- rast("I:/Ayoma Modelling work/Asia/Selected GCMs/MPI-ESM1-2-LR/wc2.1_2.5m_bioc_MPI-ESM1-2-HR_ssp126_2061-2080.tif")
plot(fut_61_80_26)
fut_61_80_26 <- crop(fut_61_80_26, roi) %>%
  mask(roi)
names(fut_61_80_26) <- gsub("wc2.1_2.5m_bioc_MPI-ESM1-2-HR_ssp126_2061-2080_", "bio", names(fut_61_80_26))
plot(fut_61_80_26)
fut_61_80_26 <- c(fut_61_80_26, elev_crop)
writeRaster(fut_61_80_26, "Directory/fut_61_80_26.tif",datatype = "INT4S", overwrite=TRUE)


fut_61_80_45 <- rast("I:/Ayoma Modelling work/Asia/Selected GCMs/MPI-ESM1-2-LR/wc2.1_2.5m_bioc_MPI-ESM1-2-HR_ssp245_2061-2080.tif")
plot(fut_61_80_45)
fut_61_80_45 <- crop(fut_61_80_45, roi) %>%
  mask(roi)
names(fut_61_80_45) <- gsub("wc2.1_2.5m_bioc_MPI-ESM1-2-HR_ssp245_2061-2080_", "bio", names(fut_61_80_45))
plot(fut_61_80_45)
fut_61_80_45 <- c(fut_61_80_45,elev_crop)
writeRaster(fut_61_80_45, "Directory/fut_61_80_45.tif",datatype = "INT4S", overwrite=TRUE)


fut_61_80_85 <- rast("I:/Ayoma Modelling work/Asia/Selected GCMs/MPI-ESM1-2-LR/wc2.1_2.5m_bioc_MPI-ESM1-2-HR_ssp585_2061-2080.tif")
plot(fut_61_80_85)
fut_61_80_85 <- crop(fut_61_80_85, roi) %>%
  mask(roi)
names(fut_61_80_85) <- gsub("wc2.1_2.5m_bioc_MPI-ESM1-2-HR_ssp585_2061-2080_", "bio", names(fut_61_80_85))
plot(fut_61_80_85)
fut_61_80_85 <- c(fut_61_80_85, elev_crop)
writeRaster(fut_61_80_85, "Directory/fut_61_80_85.tif",datatype = "INT4S", overwrite=TRUE)

# Drop multi-collinear variables
install.packages("usdm")  # Run once if not installed
library(sdm)
library(terra)
library(sf)
library(usdm)


names(preds_used)
df <- as.data.frame(preds_used)

head(df)
v 


d<-sdmData (Species~.
            +coords(lon + lat),
            train = sp_clean,
            predictors = preds_used)
d

v
names(preds_used)

names(fut_cropped_41_60_26)
names(fut_cropped_41_60_45)
names(fut_cropped_41_60_85)

#present <- exclude (preds_used, v)
#names(present)
fut_cropped_41_60_26 <- exclude (fut_41_60_26, v)
fut_cropped_41_60_45 <- exclude (fut_41_60_45, v)
fut_cropped_41_60_85 <- exclude (fut_41_60_85, v)
fut_cropped_61_80_26 <- exclude (fut_61_80_26, v)
fut_cropped_61_80_45 <- exclude (fut_61_80_45, v)
fut_cropped_61_80_85 <- exclude (fut_61_80_85, v)

#Manually removed
# Variables to manually remove
#var_to_remove <- c("bio13", "bio15")

# Future stacks: crop by VIF and remove manual variables
fut_cropped_41_60_26 <- exclude(fut_41_60_26, v)[[ !names(exclude(fut_41_60_26, v)) %in% var_to_remove ]]
fut_cropped_41_60_45 <- exclude(fut_41_60_45, v)[[ !names(exclude(fut_41_60_45, v)) %in% var_to_remove ]]
fut_cropped_41_60_85 <- exclude(fut_41_60_85, v)[[ !names(exclude(fut_41_60_85, v)) %in% var_to_remove ]]
fut_cropped_61_80_26 <- exclude(fut_61_80_26, v)[[ !names(exclude(fut_61_80_26, v)) %in% var_to_remove ]]
fut_cropped_61_80_45 <- exclude(fut_61_80_45, v)[[ !names(exclude(fut_61_80_45, v)) %in% var_to_remove ]]
fut_cropped_61_80_85 <- exclude(fut_61_80_85, v)[[ !names(exclude(fut_61_80_85, v)) %in% var_to_remove ]]

# Check names of one example
names(fut_cropped_41_60_26)

# ENMeval approach --------------------------------------------------------

occ <- sp_clean |> dplyr::select(longitude = lon,
                                 latitude = lat)
occ <- occ |> unique ()


# Project to global equal-area projection (meters)
sp_proj <- project(sp_clean_vect, "ESRI:54009")

#Create buffer distance around presence points
buffers <- terra::buffer(sp_proj, 1000)

#Merge buffers to create a single sampling area
buffer_area <- aggregate(buffers)

#Optional: Visual check
plot(preds_used[[1]])
plot(buffer_area, add = TRUE, border = "green")
plot(sp_crop, add = TRUE, col = "blue")

#Sample background points within the buffered area
bg_points <- spatSample(preds_used, size = 10000, method = "random",
                        na.rm = TRUE, as.points = TRUE) #Restrict sampling to the buffered area

bg_df <- as.data.frame(crds(bg_points), col.names = c("lon", "lat"))


# 2. Match column names to occurrence data
colnames(bg_df) <- colnames(occ)

#bg <- dismo::randomPoints(present[[4]], n = 10000) %>% as.data.frame()
colnames(bg_df) <- colnames(occ)
occ
bg_df
tune.args <- list(fc = c("L", "LQ", "H", "LQH", "LQHP"),
                  rm = c (1,3,5))

#Maxent_tuning
install.packages(c("raster", "dismo", "sp", "rgdal", "rJava")) # common dependencies
install.packages("ENMeval")

library(ENMeval)
maxent_tuning <- ENMevaluate(
  occs = occ,
  envs = preds_used,
  bg = bg_df,
  algorithm = "maxent.jar",
  tune.args = tune.args,
  partitions = "block",
  partition.settings = list(orientation = "lat_lon", aggregation.factor = 2),  # Correct argument name
  doClamp = TRUE,
  parallel = TRUE,
  numCores = 4
)


write.csv (maxent_tuning@results,
           file = "~/tuning_results.csv")

# 2. Select the best model based on CBI

t_results <- maxent_tuning@results
t_results$cbi.diff <- t_results$cbi.train - t_results$cbi.val.avg
t_results_sorted <- t_results[order(t_results$cbi.val.avg, decreasing = TRUE), ]
top4 <- t_results_sorted[1:4, ]
best_index <- which.min(abs(top4$cbi.diff))
best_tune_args <- as.character(top4$tune.args[best_index])
bestmod <- which(maxent_tuning@results$tune.args == best_tune_args)

# Save best model evaluation
bestmod_eval <- maxent_tuning@results[bestmod, ]
write.csv(bestmod_eval, 
          file = "~/evaluation_best_model.csv")

# Save best model object
best_model <- maxent_tuning@models[[bestmod]]
save(best_model, 
     file = "~~/maxent_model.RData")

# Save model evaluation metrics of the best model
write.csv (bestmod_eval, file = "~~/evaluation_best_model.csv")

#Save variable importance
varimport <- maxent_tuning@variable.importance[[bestmod]]
write.csv(varimport,
          file = "~~/variable_importance.csv")

names(fut_cropped_41_60_26)
# Make predictions of the best model
pr <- terra::predict(preds_used,
                     maxent_tuning@models[[bestmod]],
                     type = 'cloglog')
pr_fut_41_60_26 <- terra::predict(fut_cropped_41_60_26,
                                  maxent_tuning@models[[bestmod]],
                                  type = 'cloglog')
pr_fut_41_60_45 <- terra::predict(fut_cropped_41_60_45,
                                  maxent_tuning@models[[bestmod]],
                                  type = 'cloglog')
pr_fut_41_60_85 <- terra::predict(fut_cropped_41_60_85,
                                  maxent_tuning@models[[bestmod]],
                                  type = 'cloglog')

pr_fut_61_80_26 <- terra::predict(fut_cropped_61_80_26,
                                  maxent_tuning@models[[bestmod]],
                                  type = 'cloglog')
pr_fut_61_80_45 <- terra::predict(fut_cropped_61_80_45,
                                  maxent_tuning@models[[bestmod]],
                                  type = 'cloglog')

pr_fut_61_80_85 <- terra::predict(fut_cropped_61_80_85,
                                  maxent_tuning@models[[bestmod]],
                                  type = 'cloglog')

#Saving predictions
# current
terra::writeRaster(
  pr,
  "current.tif",
  overwrite = TRUE
)

# future 2041–2060
terra::writeRaster(
  pr_fut_41_60_26,
  "fut_41_60_26.tif",
  overwrite = TRUE
)

terra::writeRaster(
  pr_fut_41_60_45,
  "fut_41_60_45.tif",
  overwrite = TRUE
)

terra::writeRaster(
  pr_fut_41_60_85,
  "fut_41_60_85.tif",
  overwrite = TRUE
)

# future 2061–2080
terra::writeRaster(
  pr_fut_61_80_26,
  "fut_61_80_26.tif",
  overwrite = TRUE
)

terra::writeRaster(
  pr_fut_61_80_45,
  "fut_61_80_45.tif",
  overwrite = TRUE
)

terra::writeRaster(
  pr_fut_61_80_85,
  "fut_61_80_85.tif",
  overwrite = TRUE
)


library(terra)

##########Trial suitable presence and Background
# --------------------
# 1. PRESENCE POINTS
# --------------------

library(terra)
library(dplyr)

# Filter presence points
pres <- subset(sp_crop, sp_crop$Species == 1)

# Quick plot
plot(pres)

# Extract raster values at presence points
suit_pres <- terra::extract(pr, pres)

# If 'pr' is single-layer
suit_pres_values <- suit_pres[, 2]

# If 'pr' has multiple layers
# suit_pres_values <- suit_pres[, -1]

# View first few values
head(suit_pres_values)

# --------------------
# 2. BACKGROUND POINTS
# --------------------

# Select only coordinate columns from background data
bg_coords <- bg_df[, c("longitude", "latitude")]

bg_coords <- bg_coords %>%
  rename(x = longitude,
         y = latitude)
# Create SpatVector from background coords
bg_vect <- terra::vect(bg_coords, geom = c("x", "y"), crs = terra::crs(pr))

# Extract suitability values at background locations
suit_bg <- terra::extract(pr, bg_vect)

# Remove ID column
suit_bg_values <- suit_bg[, 2]
##### end

# Evaluate predictive ability of model
ev <- dismo::evaluate(suit_pres_values, suit_bg_values)

# Get possible thresholds to convert suitability to presence/absence
thr <- dismo::threshold(ev)

# Save possible thresholds
write.csv (thr, file = "~~/thresholds.csv")

# apply "maximum sensitivity + specificity" threshold
pr_thr <- pr > thr$spec_sens

# Save the model
maxent_mod <- maxent_tuning@models[[bestmod]]
save (maxent_mod, file = "~~/maxent_model.RData")

# Get and save variable importance
varimport <- maxent_tuning@variable.importance[[bestmod]]

write.csv (varimport, file = "~~/variable_importance.csv")




# 4. Compute Boyce-based threshold for binary maps
#----------------------------------------
# Extract presence values
pres <- subset(sp_crop, sp_crop$Species == 1)
suit_pres <- terra::extract(pr, pres)
pres_vals <- suit_pres[,2]

# Extract available/background values
avail_vals <- values(pr, na.rm = TRUE)

# Install if not already
install.packages("ecospat")

# Load the package
library(ecospat)



# Compute Boyce F-ratio
boyce <- ecospat.boyce(
  fit = avail_vals,
  obs = pres_vals[!is.na(pres_vals)],
  nclass = 0,
  window.w = "default",
  res = 100
)

# Determine threshold where F-ratio ≥ 1
df <- data.frame(hs = boyce$HS, Fratio = boyce$F.ratio)
df <- df[df$Fratio >= 1, ]
df <- df[order(df$hs), ]
th_boyce <- df$hs[1]

#----------------------------------------
# 5. Binarize current and future maps using Boyce threshold
#----------------------------------------
pr_current_pa <- pr >= th_boyce
pr_fut_41_60_26_pa <- pr_fut_41_60_26 >= th_boyce
pr_fut_41_60_45_pa <- pr_fut_41_60_45 >= th_boyce
pr_fut_41_60_85_pa <- pr_fut_41_60_85 >= th_boyce
pr_fut_61_80_26_pa <- pr_fut_61_80_26 >= th_boyce
pr_fut_61_80_45_pa <- pr_fut_61_80_45 >= th_boyce
pr_fut_61_80_85_pa <- pr_fut_61_80_85 >= th_boyce


write.csv (varimport, file = "~~/variable_importance.csv")



# Plotting ----------------------------------------------------------------

varimport |>
  ggplot (aes (reorder (variable, percent.contribution),
               percent.contribution)) +
  geom_col (fill = "purple") +
  coord_flip () +
  theme_classic () +
  theme (text = element_text (size = 16)) +
  labs (x = "Variables", y = "Percentage contribution")

ggsave ("~~/var_contr.png", dpi = 400)

# Convert to dataframes
pr_df <- as.data.frame(pr, xy = TRUE) |> na.omit()
pr_fut_41_60_26_df <- as.data.frame(pr_fut_41_60_26, xy = TRUE) |> na.omit()
pr_fut_41_60_45_df <- as.data.frame(pr_fut_41_60_45, xy = TRUE) |> na.omit()
pr_fut_41_60_85_df <- as.data.frame(pr_fut_41_60_85, xy = TRUE) |> na.omit()
pr_fut_61_80_26_df <- as.data.frame(pr_fut_61_80_26, xy = TRUE) |> na.omit()
pr_fut_61_80_45_df <- as.data.frame(pr_fut_61_80_45, xy = TRUE) |> na.omit()
pr_fut_61_80_85_df <- as.data.frame(pr_fut_61_80_85, xy = TRUE) |> na.omit()

library(ggplot2)
library(rnaturalearth)
library(rnaturalearthdata)

countries <- ne_countries(scale = "medium",
                          country = c("Kenya", "Tanzania"),
                          returnclass = "sf")

library(sf)

# If roi is a SpatVector (terra)
roi_sf <- sf::st_as_sf(roi)

# OR if roi is a SpatialPolygonsDataFrame (sp)
# roi_sf <- sf::st_as_sf(roi)  # same function works


plot1 <- ggplot (data = pr_df) +
  geom_raster (aes (x = x, y = y, fill = lyr1)) +
  scale_fill_gradient (low = "gray90", high = "darkgreen",
                       breaks=c (0,0.5,1),
                       labels=c ("0.0",0.5,"1.0"),
                       limits=c (0,1)) +
  geom_sf(data = roi_sf, fill = NA, color = "black", size = 0.6) +
  coord_sf(expand = FALSE) +
  theme_classic () +
  theme (text = element_text (size = 10),
         legend.title=element_text(size = 8),
         legend.position = c(0.10, 0.10),
         legend.key.size = unit(0.25, "cm"),
         legend.background=element_rect(fill = scales::alpha("white", 0)),
         legend.key=element_rect (fill = scales::alpha ("white", .5))) +
  labs (x = "Longitude (°E)", y = "Latitude (°N)",
        fill = "Suitability")


plot2 <- ggplot (data = pr_fut_41_60_26_df) +
  geom_raster (aes (x = x, y = y, fill = lyr1)) +
  scale_fill_gradient (low = "gray90", high = "darkgreen",
                       breaks=c (0,0.5,1),
                       labels=c ("0.0",0.5,"1.0"),
                       limits=c (0,1)) +
  geom_sf(data = roi_sf, fill = NA, color = "black", size = 0.4) +
  coord_sf(expand = FALSE)+
  theme_classic () +
  theme (text = element_text (size = 10),
         legend.title=element_text(size = 8),
         legend.position = c(0.10, 0.10),
         legend.key.size = unit(0.25, "cm"),
         legend.background=element_rect(fill = scales::alpha("white", 0)),
         legend.key=element_rect (fill = scales::alpha ("white", .5))) +
  labs (x = "Longitude (°E)", y = "Latitude (°N)",
        fill = "Suitability")


plot3 <- ggplot (data = pr_fut_41_60_45_df) +
  geom_raster (aes (x = x, y = y, fill = lyr1)) +
  scale_fill_gradient (low = "gray90", high = "darkgreen",
                       breaks=c (0,0.5,1),
                       labels=c ("0.0",0.5,"1.0"),
                       limits=c (0,1)) +
  geom_sf(data = roi_sf, fill = NA, color = "black", size = 0.4) +
  coord_sf(expand = FALSE) +
  theme_classic () +
  theme (text = element_text (size = 10),
         legend.title=element_text(size = 8),
         legend.position = c(0.10, 0.10),
         legend.key.size = unit(0.25, "cm"),
         legend.background=element_rect(fill = scales::alpha("white", 0)),
         legend.key=element_rect (fill = scales::alpha ("white", .5))) +
  labs (x = "Longitude (°E)", y = "Latitude (°N)",
        fill = "Suitability")

plot4 <- ggplot (data = pr_fut_41_60_85_df) +
  geom_raster (aes (x = x, y = y, fill = lyr1)) +
  scale_fill_gradient (low = "gray90", high = "darkgreen",
                       breaks=c (0,0.5,1),
                       labels=c ("0.0",0.5,"1.0"),
                       limits=c (0,1)) +
  geom_sf(data = roi_sf, fill = NA, color = "black", size = 0.4) +
  coord_sf(expand = FALSE)+
  theme_classic () +
  theme (text = element_text (size = 10),
         legend.title=element_text(size = 8),
         legend.position = c(0.10, 0.10),
         legend.key.size = unit(0.25, "cm"),
         legend.background=element_rect(fill = scales::alpha("white", 0)),
         legend.key=element_rect (fill = scales::alpha ("white", .5))) +
  labs (x = "Longitude (°E)", y = "Latitude (°N)",
        fill = "Suitability")

plot5 <- ggplot (data = pr_fut_61_80_26_df) +
  geom_raster(aes(x = x, y = y, fill = lyr1)) +
  scale_fill_gradient (low = "gray90", high = "darkgreen",
                       breaks=c (0,0.5,1),
                       labels=c ("0.0",0.5,"1.0"),
                       limits=c (0,1)) +
  geom_sf(data = roi_sf, fill = NA, color = "black", size = 0.4) +
  coord_sf(expand = FALSE) +
  theme_classic () +
  theme (text = element_text (size = 10),
         legend.title=element_text(size = 8),
         legend.position = c(0.10, 0.10),
         legend.key.size = unit(0.25, "cm"),
         legend.background=element_rect(fill = scales::alpha("white", 0)),
         legend.key=element_rect (fill = scales::alpha ("white", .5))) +
  labs (x = "Longitude (°E)", y = "Latitude (°N)",
        fill = "Suitability")

plot6 <- ggplot (data = pr_fut_61_80_45_df) +
  geom_raster(aes(x = x, y = y, fill = lyr1)) +
  scale_fill_gradient (low = "gray90", high = "darkgreen",
                       breaks=c (0,0.5,1),
                       labels=c ("0.0",0.5,"1.0"),
                       limits=c (0,1)) +
  geom_sf(data = roi_sf, fill = NA, color = "black", size = 0.4) +
  coord_sf(expand = FALSE) +
  theme_classic () +
  theme (text = element_text (size = 10),
         legend.title=element_text(size = 8),
         legend.position = c(0.10, 0.10),
         legend.key.size = unit(0.25, "cm"),
         legend.background=element_rect(fill = scales::alpha("white", 0)),
         legend.key=element_rect (fill = scales::alpha ("white", .5))) +
  labs (x = "Longitude (°E)", y = "Latitude (°N)",
        fill = "Suitability")

plot7 <- ggplot (data = pr_fut_61_80_85_df) +
  geom_raster (aes (x = x, y = y, fill = lyr1)) +
  scale_fill_gradient (low = "gray90", high = "darkgreen",
                       breaks=c (0,0.5,1),
                       labels=c ("0.0",0.5,"1.0"),
                       limits=c (0,1)) +
  geom_sf(data = roi_sf, fill = NA, color = "black", size = 0.4) +
  coord_sf(expand = FALSE) +
  theme_classic () +
  theme (text = element_text (size = 10),
         legend.title=element_text(size = 8),
         legend.position = c(0.10, 0.10),
         legend.key.size = unit(0.25, "cm"),
         legend.background=element_rect(fill = scales::alpha("white", 0)),
         legend.key=element_rect (fill = scales::alpha ("white", .5))) +
  labs (x = "Longitude (°E)", y = "Latitude (°N)",
        fill = "Suitability")

library(patchwork)
library(ggplot2)

final_plot <- plot1 + plot2 + plot3 + plot4 +
  plot5 + plot6 + plot7 + plot_spacer() +
  plot_layout(
    ncol = 4,
    nrow = 2,
    heights = c(1, 1.15),
    guides = "collect"
  ) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(
      plot.tag = element_text(size = 16, face = "bold")
    )
  ) &
  theme(
    axis.text = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.justification = "center",
    
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    legend.key = element_blank(),
    
    legend.key.size = unit(0.25, "cm"),
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 8, face = "bold"),
    
    legend.spacing.x = unit(0.15, "cm"),
    legend.margin = ggplot2::margin(t = 2, b = 2),
    legend.box.margin = ggplot2::margin(t = 0, b = 0)
  )

ggsave ("~~/suitability.png",
        dpi = 400, width = 16, height = 10)

# 2. PDF (For publication - vector format)

ggsave("~~/suitability.pdf",
       plot = final_plot,
       width = 16,
       height = 10,
       units = "in",
       device = cairo_pdf,  # Better font embedding
       bg = "white")

# ==============================================
# 3. TIFF (For high-quality journal submission)
# ==============================================
# For high-resolution TIFF (300-600 DPI for journals)
ggsave("~~/suitability.tiff",
       plot = final_plot,
       dpi = 600,  # High resolution for journals
       width = 16,
       height = 10,
       units = "in",
       device = "tiff",
       compression = "lzw",  # Lossless compression
       bg = "white")





# Changes in habitat suitability ------------------------------------------
thr <- read.csv("~~/thresholds.csv")

current <- rast("~~/current.tif")
fut_41_60_26 <- rast("~~/fut_41_60_26.tif")
fut_41_60_45 <- rast("~~/fut_41_60_45.tif")
fut_41_60_85 <- rast("~~/fut_41_60_85.tif")
fut_61_80_26 <- rast("~~/fut_61_80_26.tif")
fut_61_80_45 <- rast("~~/fut_61_80_45.tif")
fut_61_80_85 <- rast("~~/fut_61_80_85.tif")

# Binary maps
curr_bin <- current > thr$spec_sens
fut_41_60_26_bin <- fut_41_60_26 > thr$spec_sens
fut_41_60_45_bin <- fut_41_60_45 > thr$spec_sens
fut_41_60_85_bin <- fut_41_60_85 > thr$spec_sens
fut_61_80_26_bin <- fut_61_80_26 > thr$spec_sens
fut_61_80_45_bin <- fut_61_80_45 > thr$spec_sens
fut_61_80_85_bin <- fut_61_80_85 > thr$spec_sens

# Changes
ch <- fut_41_60_26_bin  - curr_bin

ch[(curr_bin == 1) & (fut_41_60_26_bin  == 0)] <- 1
ch [(curr_bin == 0) & (fut_41_60_26_bin  == 0)] <- 2
ch [(curr_bin == 1) & (fut_41_60_26_bin  == 1)] <- 3
ch [(curr_bin == 0) & (fut_41_60_26_bin  == 1)] <- 4

ch <- terra::classify (ch, c (NA, NA, NA,
                              1, 1, 1,
                              2, 2, 2,
                              3, 3, 3,
                              4, 4, 4))
plot(ch, legend = FALSE,
     col = c('red', 'gray', 'green', 'blue'))  # Only three colors

legend('left',
       legend = c('Loss', 'Unsuitable', 'Suitable', 'Gain'),
       fill = c('red', 'gray', 'green', 'blue'),
       border = FALSE,
       bty = 'n',
       xpd = TRUE,
       horiz = FALSE,
       inset = c(0.99, 1))
writeRaster (ch, "~~/ch.tif", overwrite=TRUE)



ch <- fut_41_60_26_bin - curr_bin

# Assign values for three classes
ch[(curr_bin == 1) & (fut_41_60_26_bin == 0)] <- 1  # Loss (suitable → unsuitable)
ch[(curr_bin == 0) & (fut_41_60_26_bin == 0)] <- 2  # Unsuitable (never suitable)
ch[(curr_bin == 1) & (fut_41_60_26_bin == 1)] <- 2  # Unsuitable (still unsuitable)
ch[(curr_bin == 0) & (fut_41_60_26_bin == 1)] <- 3  # Gain (unsuitable → suitable)

ch <- terra::classify(ch, c(
  NA, NA, NA,
  1, 1, 1,  # Loss
  2, 2, 2,  # Unsuitable
  3, 3, 3   # Gain
))

plot(ch, main = 'Habitat Suitability Change: Loss, Gain, Stable, Unsuitable',
     legend = FALSE,
     col = c('red', 'gray', 'blue', 'green'))

legend('left',
       legend = c('Loss', 'Unsuitable', 'Gain', 'Stable'),
       fill = c('red', 'gray', 'blue', 'green'),
       border = FALSE,
       bty = 'n',
       xpd = TRUE,
       horiz = FALSE,
       inset = c(0.99, 1))

# Calculating changes -----------------------------------------------------


#Calculating change for each scenario
#Scenario 1: fut_41_60_26
# Scenario 1: fut_41_60_26
ch_41_60_26 <- fut_41_60_26_bin - curr_bin

ch_41_60_26[(curr_bin == 1) & (fut_41_60_26_bin == 0)] <- 1  # Loss
ch_41_60_26[(curr_bin == 0) & (fut_41_60_26_bin == 0)] <- 2  # Unsuitable
ch_41_60_26[(curr_bin == 1) & (fut_41_60_26_bin == 1)] <- 3  # Stable Suitable
ch_41_60_26[(curr_bin == 0) & (fut_41_60_26_bin == 1)] <- 4  # Gain

ch_41_60_26 <- terra::classify(ch_41_60_26, c(
  NA, NA, NA,
  1, 1, 1,  # Loss
  2, 2, 2,  # Unsuitable
  3, 3, 3,  # Stable Suitable
  4, 4, 4   # Gain
))
# Add country boundaries on top
plot(roi, add = TRUE, border = "black", lwd = 1)
plot(ch_41_60_26, main = 'Habitat Change: SSP-2.6 (2041-2060)',
     legend = FALSE, axes = TRUE, cex.axis = 1.2, cex.lab = 1.2, col = c('red', 'gray', 'green', 'blue'))
legend('left', legend = c('Loss', 'Unsuitable', 'Stable Suitable', 'Gain'),
       fill = c('red', 'gray', 'green', 'blue'), border = FALSE, bty = 'n', xpd = TRUE, horiz = FALSE, inset = c(0.99, 1))

writeRaster(ch_41_60_26, "~~", overwrite=TRUE)


# Scenario 2: fut_41_60_45
ch_41_60_45 <- fut_41_60_45_bin - curr_bin

print(fut_41_60_45_bin)

ch_41_60_45[(curr_bin == 1) & (fut_41_60_45_bin == 0)] <- 1  # Loss
ch_41_60_45[(curr_bin == 0) & (fut_41_60_45_bin == 0)] <- 2  # Unsuitable
ch_41_60_45[(curr_bin == 1) & (fut_41_60_45_bin == 1)] <- 3  # Stable Suitable
ch_41_60_45[(curr_bin == 0) & (fut_41_60_45_bin == 1)] <- 4  # Gain

ch_41_60_45 <- terra::classify(ch_41_60_45, c(
  NA, NA, NA,
  1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4
))
# Add country boundaries on top
plot(countries_vect, add = TRUE, border = "black", lwd = 1)
plot(ch_41_60_45, main = 'Habitat Change: SSP-4.5 (2041-2060)',
     legend = FALSE, col = c('red', 'gray', 'green', 'blue'))
legend('left', legend = c('Loss', 'Unsuitable', 'Stable Suitable', 'Gain'),
       fill = c('red', 'gray', 'green', 'blue'), border = FALSE, bty = 'n', xpd = TRUE, horiz = FALSE, inset = c(0.99, 1))

writeRaster(ch_41_60_45, "~~/change_41_60_45.tif",overwrite=TRUE)


# Scenario 3: fut_41_60_85
#Convert Raster Layer to SpatRaster
fut_41_60_85_bin <- rast(fut_41_60_85_bin)
print(fut_41_60_85_bin)
print(curr_bin)
ch_41_60_85 <- fut_41_60_85_bin - curr_bin

print(fut_41_60_85_bin)
print(curr_bin)

ch_41_60_85[(curr_bin == 1) & (fut_41_60_85_bin == 0)] <- 1  # Loss
ch_41_60_85[(curr_bin == 0) & (fut_41_60_85_bin == 0)] <- 2  # Unsuitable
ch_41_60_85[(curr_bin == 1) & (fut_41_60_85_bin == 1)] <- 3  # Stable Suitable
ch_41_60_85[(curr_bin == 0) & (fut_41_60_85_bin == 1)] <- 4  # Gain

ch_41_60_85 <- terra::classify(ch_41_60_85, c(
  NA, NA, NA,
  1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4
))
# Add country boundaries on top
plot(countries_vect, add = TRUE, border = "black", lwd = 1)
plot(ch_41_60_85, main = 'Habitat Change: SSP-8.5 (2041-2060)',
     legend = FALSE, col = c('red', 'gray', 'green', 'blue'))
legend('left', legend = c('Loss', 'Unsuitable', 'Stable Suitable', 'Gain'),
       fill = c('red', 'gray', 'green', 'blue'), border = FALSE, bty = 'n', horiz = FALSE, inset = c(0.99, 1))

writeRaster(ch_41_60_85, "~~/change_41_60_85.tif", overwrite=TRUE)


# Scenario 4: fut_61_80_26
print(fut_61_80_26_bin)
print(curr_bin)

fut_61_80_26_bin <- rast(fut_61_80_26_bin)

ch_61_80_26 <- fut_61_80_26_bin - curr_bin

ch_61_80_26[(curr_bin == 1) & (fut_61_80_26_bin == 0)] <- 1  # Loss
ch_61_80_26[(curr_bin == 0) & (fut_61_80_26_bin == 0)] <- 2  # Unsuitable
ch_61_80_26[(curr_bin == 1) & (fut_61_80_26_bin == 1)] <- 3  # Stable Suitable
ch_61_80_26[(curr_bin == 0) & (fut_61_80_26_bin == 1)] <- 4  # Gain

ch_61_80_26 <- terra::classify(ch_61_80_26, c(
  NA, NA, NA,
  1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4
))
# Add country boundaries on top
plot(countries_vect, add = TRUE, border = "black", lwd = 1)
plot(ch_61_80_26, main = 'Habitat Change: SSP-2.6 (2061-2080)',
     legend = FALSE, col = c('red', 'gray', 'green', 'blue'))
legend('left', legend = c('Loss', 'Unsuitable', 'Stable Suitable', 'Gain'),
       fill = c('red', 'gray', 'green', 'blue'), border = FALSE, bty = 'n', horiz = FALSE, inset = c(0.99, 1))

writeRaster(ch_61_80_26, "~~/change_61_80_26.tif", overwrite=TRUE)


# Scenario 5: fut_61_80_45
print(fut_61_80_45_bin)
fut_61_80_45_bin <- rast(fut_61_80_45_bin)
ch_61_80_45 <- fut_61_80_45_bin - curr_bin

ch_61_80_45[(curr_bin == 1) & (fut_61_80_45_bin == 0)] <- 1  # Loss
ch_61_80_45[(curr_bin == 0) & (fut_61_80_45_bin == 0)] <- 2  # Unsuitable
ch_61_80_45[(curr_bin == 1) & (fut_61_80_45_bin == 1)] <- 3  # Stable Suitable
ch_61_80_45[(curr_bin == 0) & (fut_61_80_45_bin == 1)] <- 4  # Gain

ch_61_80_45 <- terra::classify(ch_61_80_45, c(
  NA, NA, NA,
  1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4
))
# Add country boundaries on top
plot(countries_vect, add = TRUE, border = "black", lwd = 1)
plot(ch_61_80_45, main = 'Habitat Change: SSP-4.5 (2061-2080)',
     legend = FALSE, col = c('red', 'gray', 'green', 'blue'))
legend('left', legend = c('Loss', 'Unsuitable', 'Stable Suitable', 'Gain'),
       fill = c('red', 'gray', 'green', 'blue'), border = FALSE, bty = 'n', horiz = FALSE, inset = c(0.99, 1))

writeRaster(ch_61_80_45, "~~/change_61_80_45.tif", overwrite=TRUE)


# Scenario 6: fut_61_80_85
print(fut_61_80_85_bin)
fut_61_80_85_bin <- rast(fut_61_80_85_bin)
ch_61_80_85 <- fut_61_80_85_bin - curr_bin

ch_61_80_85[(curr_bin == 1) & (fut_61_80_85_bin == 0)] <- 1  # Loss
ch_61_80_85[(curr_bin == 0) & (fut_61_80_85_bin == 0)] <- 2  # Unsuitable
ch_61_80_85[(curr_bin == 1) & (fut_61_80_85_bin == 1)] <- 3  # Stable Suitable
ch_61_80_85[(curr_bin == 0) & (fut_61_80_85_bin == 1)] <- 4  # Gain

ch_61_80_85 <- terra::classify(ch_61_80_85, c(
  NA, NA, NA,
  1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4
))
# Add country boundaries on top
plot(countries_vect, add = TRUE, border = "black", lwd = 1)
plot(ch_61_80_85, main = 'Habitat Change: SSP-8.5 (2061-2080)',
     legend = FALSE, axes = TRUE, cex.axis = 1.2, cex.lab = 1.2, col = c('red', 'gray', 'green', 'blue'))
legend('left', legend = c('Loss', 'Unsuitable', 'Stable Suitable', 'Gain'),
       fill = c('red', 'gray', 'green', 'blue'), border = FALSE, bty = 'n', horiz = FALSE, inset = c(0.99, 1))

writeRaster(ch_61_80_85, "~~/change_61_80_85.tif", overwrite=TRUE)


tiff("~~/Habitat_Change_Maps.tiff",
     width = 16, height = 10, units = "in",
     res = 600,
     compression = "lzw")

# Combine all change rasters into one list
all_change_rasters <- list(
  "SSP2.6_2041_2060" = ch_41_60_26,
  "SSP4.5_2041_2060" = ch_41_60_45,
  "SSP8.5_2041_2060" = ch_41_60_85,
  "SSP2.6_2061_2080" = ch_61_80_26,
  "SSP4.5_2061_2080" = ch_61_80_45,
  "SSP8.5_2061_2080" = ch_61_80_85
)

panel_letters <- LETTERS[1:length(all_change_rasters)]

# Set up multi-panel layout: 2 rows x 3 columns
# mar = inner margins; oma = outer margins for axis labels and legend
par(mfrow = c(2, 3),
    mar = c(2, 2, 2, 1),   # inner margins (bottom, left, top, right)
    oma = c(5, 5, 4, 2))   # outer margins for axis labels & legend

for (i in 1:length(all_change_rasters)) {
  scenario_name <- names(all_change_rasters)[i]
  
  # Plot raster
  plot(all_change_rasters[[i]],
       legend = FALSE,
       axes = FALSE,
       col = c('red', 'gray', 'green', 'blue'))
  
  # Add country boundaries
  plot(roi, add = TRUE, border = "black")
  
  # Add axes only at bottom and left
  axis(1, cex.axis = 1.0, font = 2)  # x-axis
  axis(2, cex.axis = 1.0, font = 2)  # y-axis
  box()
  
  # Add panel letter inside top-left corner
  usr <- par("usr")
  x_pos <- usr[1] + 0.02 * (usr[2] - usr[1])
  y_pos <- usr[4] - 0.02 * (usr[4] - usr[3])
  text(x = x_pos, y = y_pos,
       labels = panel_letters[i],
       cex = 1.5, font = 2, adj = c(0, 1))
}

# Add common x and y axis labels in outer margins
#mtext("Longitude", side = 1, outer = TRUE, line = 3, cex = 1.2, font = 2)
#mtext("Latitude", side = 2, outer = TRUE, line = 3, cex = 1.2, font = 2)

# Add legend in outer margin at bottom
par(fig = c(0, 1, 0, 1), new = TRUE)
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
# Add legend slightly below the plots
par(fig = c(0, 1, 0, 1), new = TRUE)  # overlay on the whole figure
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")  # empty plot

# Add legend moved DOWN
par(fig = c(0, 1, 0, 1), new = TRUE)
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
# First, add some space at the bottom
# First, add some space at the bottom
par(oma = c(4, 4, 4, 4))  # Increase bottom outer margin

# ... your 6 plots ...

# Then add legend in that space - positioned at BOTTOM
par(fig = c(0, 1, 0, 1), new = TRUE)
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
legend("bottom",  # Use "bottom" position
       legend = c('Loss', 'Unsuitable', 'Stable', 'Gain'),
       fill = c('red', 'gray', 'green', 'blue'),
       border = FALSE,
       bty = 'n',
       horiz = TRUE,
       cex = 1.2,
       xpd = TRUE,
       inset = c(0, -0.08))  # Adjust vertical position
par(mfrow = c(1, 1))
library(ggplot2)  # if you are using ggplot
# library(terra)  # if plotting rasters

dev.copy(tiff,
         filename = "~~/Habitat_Change_Maps.tiff",
         width = 16, height = 10,
         units = "in", res = 600,
         compression = "lzw")

dev.off()



# Define your output directory and file name
output_dir <- "~~/P_euphratica"  # <-- replace with your path
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
tiff_file <- file.path(output_dir, "Habitat_Change_Maps.tiff")

# Open TIFF device with publication-quality settings
tiff(filename = tiff_file, width = 8, height = 10, units = "in", res = 400)

# --- Your plotting code goes here ---
# Example for ggplot:
# p <- ggplot(mtcars, aes(x = wt, y = mpg)) + geom_point() + theme_minimal()
# print(p)  # MUST use print() with ggplot inside a device

# Or for base R:
# plot(x, y)

# Close device to save the file
dev.off()

cat("Publication-ready figure saved to:", tiff_file, "\n")



#library(terra)

area_summary <- function() {
  summary_list <- list()
  
  for (i in 1:length(all_change_rasters)) {
    scenario_name <- names(all_change_rasters)[i]
    change_raster <- all_change_rasters[[i]]
    
    cell_area <- cellSize(change_raster, unit = "km")
    total_area <- global(cell_area, sum, na.rm = TRUE)[1,1]
    
    loss_area <- global(cell_area * (change_raster == 1), sum, na.rm = TRUE)[1,1]
    unsuitable_area <- global(cell_area * (change_raster == 2), sum, na.rm = TRUE)[1,1]
    stable_area <- global(cell_area * (change_raster == 3), sum, na.rm = TRUE)[1,1]
    gain_area <- global(cell_area * (change_raster == 4), sum, na.rm = TRUE)[1,1]
    
    summary_list[[i]] <- data.frame(
      Scenario = scenario_name,
      Loss_km2 = loss_area,
      Loss_Percent = (loss_area / total_area) * 100,
      Unsuitable_km2 = unsuitable_area,
      Unsuitable_Percent = (unsuitable_area / total_area) * 100,
      Stable_km2 = stable_area,
      Stable_Percent = (stable_area / total_area) * 100,
      Gain_km2 = gain_area,
      Gain_Percent = (gain_area / total_area) * 100,
      Total_km2 = total_area
    )
  }
  
  do.call(rbind, summary_list)
}

area_stats <- area_summary()
print(area_stats)


###end#################
#a <- terra::expanse(ch)
terra::zonal(a, ch, sum)
# Current area ------------------------------------------------------------
a <- terra::expanse(curr_bin)
zonal_sum <- terra::zonal(a, curr_bin, fun = "sum")
# Plot the change
change <- read.csv("dfs/change.csv") |>
  gather (key = "key", value = "value", -suit)
scenario_order <- c (
  "Last_Glacial_Maximum",
  "Mid_Holocene",
  "SSP_245_2041_2060",
  "SSP_585_2041_2060",
  "SSP_245_2061_2080",
  "SSP_585_2061_2080")

# Apply the order to the Scenario factor
change$key <- factor (change$key, levels = scenario_order)
colors <- c ("#4DAF4A", "#FF7F00","#377EB8", "gray")
ggplot (change, aes (x = key, y = log(value), fill = suit)) +
  geom_bar (stat = "identity", position = "dodge") +
  scale_fill_manual (values = colors) +
  scale_color_manual (values = colors) +
  theme_classic () +
  labs (
    x = "Scenario and period",
    y = "Natural logarithm of Area (km²)",
    fill = "Category",
    color = "Category"
  ) +
  theme (legend.position = "top",
         text = element_text (size = 14),
         axis.text = element_text (color = "black"),
         axis.title = element_text(face = "bold"))
ggsave ("images/change.png", dpi = 400, width = 12, height = 8)

plot (ch, col = c ("red", "gray", "green", "orange"))
plot(mid_hol_bin)
plot(curr_bin)

tapply (area (terra::rast(ch)), terra::rast(ch)[], function(x) sum(x, na.rm = TRUE))

tapply(area(ch), ch [], function(x) sum(na.omit(x)))

area_by_category <- zonal (ch, values(ch),
                           stat = "sum", na.rm = TRUE) * (res(your_raster)[1] * res(your_raster)[2] * 1e-6)



