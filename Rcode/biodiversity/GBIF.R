# 9-2-26

library(rgbif)
library(dplyr)
library(terra)

setwd("C:/Users/imccullough/Dropbox/SpeciesDiscovery/Data/Biodiversity/GBIF")

# Get spatvector for country of interest
worldcountries <- vect("C:/Users/imccullough/Dropbox/SpeciesDiscovery/Data/WorldCountries/World_Countries.shp")
#peru <- subset(worldcountries, worldcountries$COUNTRY=='Peru')
#peru <- project(peru, "EPSG:4326")

countries_sub <- c('Ecuador','Peru','Bolivia','Colombia')
countries_aoi <- subset(worldcountries, worldcountries$COUNTRY %in% countries_sub)
plot(countries_aoi)
countries_aoi <- subset(countries_aoi, countries_aoi$LAND_TYPE=='Primary land')
plot(countries_aoi)
countries_aoi <- project(countries_aoi, "EPSG:4326")
countries_aoi_GLANCE <- project(countries_aoi, "EPSG:10603")
countries_list <- c("EC", "PE", "BO", "CO")

# need taxon keys for desired classes
amphibia_key <- name_backbone(name = "Amphibia", rank = "class")$classKey
aves_key <- name_backbone(name = "Aves", rank = "class")$classKey
mammalia_key <- name_backbone(name = "Mammalia", rank = "class")$classKey
insecta_key <- name_backbone(name = "Insecta", rank = "class")$classKey

user <- "immccull95"
pwd <- "z!J)>:w'*5LW5JU"
email <- "immccull@gmail.com"

#### Amphibians ####
# download_amphibians <- occ_download(
#   pred("taxonKey", amphibia_key),
#   pred("country", "PE"),
#   pred("hasGeospatialIssue", FALSE), #no issues with coordinates
#   pred("hasCoordinate", TRUE),  #has coordinates
#   pred("occurrenceStatus", "PRESENT"), #recorded as presence
#   user = user, pwd = pwd, email = email,
#   format = "SIMPLE_CSV"
# )

download_amphibians <- occ_download(
  pred("taxonKey", amphibia_key),
  pred_or(pred("country", "EC"),
          pred("country", "PE"),
          pred("country", "BO"),
          pred("country", "CO")),
  pred("hasGeospatialIssue", FALSE),
  pred("hasCoordinate", TRUE),
  pred("occurrenceStatus", "PRESENT"),
  user = user, pwd = pwd, email = email,
  format = "SIMPLE_CSV"
)

# check status of request
occ_download_wait(download_amphibians)

# download CSV to working directory
# and read into R as data frame
amphibians_aoi <- occ_download_get(download_amphibians) |>
  occ_download_import()

# remove records with blank in species
amphibians_aoi <- amphibians_aoi[!is.na(amphibians_aoi$species) & amphibians_aoi$species != "", ]

## Exploration
# taxonomic summary table
amphibians_aoi_summary <- amphibians_aoi %>%
  summarize(nSpecies = n_distinct(species, na.rm=T),
            nGenera = n_distinct(genus, na.rm=T),
            nFamilies = n_distinct(family, na.rm=T),
            nOrders = n_distinct(order, na.rm=T),
            minYear = min(year, na.rm=T),
            medianYear = median(year, na.rm=T),
            meanYear = mean(year, na.rm=T),
            maxYear = max(year, na.rm=T),
            nRecords = n())%>%
  as.data.frame()

amphibian_institutions <- as.data.frame(table(amphibians_aoi$institutionCode))
amphibian_institutions$pct <- amphibian_institutions$Freq/sum(amphibian_institutions$Freq)

# map points
amphibians_aoi_pts <- vect(
  amphibians_aoi, 
  geom = c("decimalLongitude", "decimalLatitude"), 
  crs = "EPSG:4326"
)
plot(countries_aoi)
plot(amphibians_aoi_pts, add=T)
#writeVector(amphibians_peru_pts, filename='Biodiversity/GBIF/peru/amphibian_peru_pts.shp',
#            overwrite=T)

#writeVector(amphibians_aoi_pts, filename='pilot/amphibian_pilot_pts.shp',
#            overwrite=T)

# if already run
amphibian_pilot_pts <- vect("pilot/amphibian_pilot_pts.shp")
amphibian_pilot_pts <- project(amphibian_pilot_pts, "EPSG:10603")

# Fancier heatmap
#  Create blank raster template
#r_template <- rast(countries_aoi_GLANCE, resolution=1000)
# trying coarser to make more visible results
r_template <- rast(countries_aoi_GLANCE, resolution=10000)

# Count the points falling into each grid cell
amphibian_heatmap_raster <- rasterize(amphibian_pilot_pts, r_template, fun='count')

# Convert NA to 0 (0 = no records)
amphibian_heatmap_raster <- ifel(is.na(amphibian_heatmap_raster), 0, amphibian_heatmap_raster)

# Extract output by mask
amphibian_heatmap_raster <- crop(amphibian_heatmap_raster, countries_aoi_GLANCE, mask=T)

# Plot output
plot(amphibian_heatmap_raster, 
     col = rev(terrain.colors(50)), 
     main = "Amphibian Record Density (GBIF)")
plot(countries_aoi, lwd=1, add=T)

hist(amphibian_heatmap_raster)
summary(amphibian_heatmap_raster)

# Reproject to GLANCE S America and export
# amphibian_heatmap_raster_GLANCE <- project(amphibian_heatmap_raster,
#                                             "EPSG:10603",
#                                             method='bilinear',
#                                             res=c(1000,1000),
#                                             filename='pilot/amphibian_records_pilot.tif',
#                                             overwrite=T)

# updated: no need to reproject because already done
#writeRaster(amphibian_heatmap_raster, 
#            filename='pilot/amphibian_records_pilot_10km.tif',
#            overwrite=T)

## Species richness heatmap
# identify points in each grid cell
amphibian_df <- as.data.frame(amphibian_pilot_pts)
coords <- as.data.frame(crds(amphibian_pilot_pts))
amphibian_df$xCoord <- coords$x
amphibian_df$yCoord <- coords$y
bringtheheat <- amphibian_df %>%
  mutate(cell_id = cellFromXY(r_template, cbind(xCoord, yCoord)))

# Calculate species richness per unique cell ID
amphibian_richness_data <- bringtheheat %>%
  filter(!is.na(cell_id) & !is.na(species)) %>%
  distinct(cell_id, species) %>% 
  count(cell_id, name = "species_richness")

# Populate empty raster with species richness values
amphibian_richness_raster <- r_template
amphibian_richness_raster[amphibian_richness_data$cell_id] <- amphibian_richness_data$species_richness

# Extract output by mask
amphibian_richness_raster <- crop(amphibian_richness_raster, countries_aoi_GLANCE, mask=T)

# Species richness heatmap
plot(amphibian_richness_raster, 
     col = rev(terrain.colors(50)), 
     main = "Amphibian Species Richness (GBIF)")
plot(countries_aoi_GLANCE, lwd=1, add=T)

# Reproject to GLANCE S America and export
#amphibian_richness_raster_GLANCE <- project(amphibian_richness_raster,
#                                            "EPSG:10603",
#                                            method='bilinear',
#                                            res=c(1000,1000),
#                                            filename='pilot/amphibian_richness_pilot.tif',
#                                            overwrite=T)

# update: export already reprojected data
writeRaster(amphibian_richness_raster,
            filename='pilot/amphibian_richness_pilot_10km.tif',
            overwrite=T)

#### Birds ####
# Need to do this country by country because R crashes otherwise
download_birds <- occ_download(
  pred("taxonKey", aves_key),
  pred("country", "PE"),
  pred("hasGeospatialIssue", FALSE), #no issues with coordinates
  pred("hasCoordinate", TRUE),  #has coordinates
  pred("occurrenceStatus", "PRESENT"), #recorded as presence
  user = user, pwd = pwd, email = email,
  format = "SIMPLE_CSV")

# download_birds <- occ_download(
#   pred("taxonKey", aves_key),
#   pred_or(pred("country", "EC"),
#           pred("country", "PE"),
#           pred("country", "BO"),
#           pred("country", "CO")),
#   pred("hasGeospatialIssue", FALSE),
#   pred("hasCoordinate", TRUE),
#   pred("occurrenceStatus", "PRESENT"),
#   user = user, pwd = pwd, email = email,
#   format = "SIMPLE_CSV")

# check status of request
occ_download_wait(download_birds)

# download CSV to your working directory
# and read into R as data frame
birds_aoi <- occ_download_get(download_birds) |>
  occ_download_import()

aoi <- subset(worldcountries, worldcountries$COUNTRY=='Peru')
aoi <- project(aoi, "EPSG:4326")

# remove records with blank in species
birds_aoi <- birds_aoi[!is.na(birds_aoi$species) & birds_aoi$species != "", ]

# because dataset is huge, remove some columns
col_keep <- c("species", "decimalLongitude", "decimalLatitude", "year",
              "institutionCode", "gbifID")
birds_aoi <- birds_aoi[, col_keep]

# map points
birds_aoi_pts <- vect(
  birds_aoi, 
  geom = c("decimalLongitude", "decimalLatitude"), 
  crs = "EPSG:4326")
#plot(peru)
#plot(birds_peru_pts, add=T)

# remove offshore observations
birds_aoi_pts <- intersect(birds_aoi_pts, aoi)
#birds_aoi <- as.data.frame(birds_aoi_pts)
coords <- crds(birds_aoi_pts, df=T) #get back coords; terra removes in vect conversion
birds_aoi_pts$decimalLongitude <- coords$x
birds_aoi_pts$decimalLatitude <- coords$y
birds_aoi_pts <- birds_aoi_pts[, col_keep]

writeVector(birds_aoi_pts, filename='peru/bird_peru_pts.shp',
            overwrite=T)

# writeVector(birds_aoi_pts, filename='pilot/bird_pilot_pts.shp',
#             overwrite=T)

## Exploration
# # taxonomic summary table
# birds_aoi_summary <- birds_aoi %>%
#   summarize(nSpecies = n_distinct(species, na.rm=T),
#             nGenera = n_distinct(genus, na.rm=T),
#             nFamilies = n_distinct(family, na.rm=T),
#             nOrders = n_distinct(order, na.rm=T),
#             minYear = min(year, na.rm=T),
#             medianYear = median(year, na.rm=T),
#             meanYear = mean(year, na.rm=T),
#             maxYear = max(year, na.rm=T),
#             nRecords = n())%>%
#   as.data.frame()
# 
# bird_institutions <- as.data.frame(table(birds_aoi$institutionCode))
# bird_institutions$pct <- bird_institutions$Freq/sum(bird_institutions$Freq)
# 
# # Fancier heatmap
# #  Create blank raster template
# r_template <- rast(countries_aoi, resolution=0.1)
# 
# # Count the points falling into each grid cell
# bird_heatmap_raster <- rasterize(birds_aoi_pts, r_template, fun='count')
# 
# # Convert NA to 0 (0 = no records)
# bird_heatmap_raster <- ifel(is.na(bird_heatmap_raster), 0, bird_heatmap_raster)
# 
# # Extract output by mask
# bird_heatmap_raster <- crop(bird_heatmap_raster, countries_aoi, mask=T)
# 
# # Plot output
# plot(bird_heatmap_raster, 
#      col = rev(terrain.colors(50)), 
#      main = "Bird Record Density (GBIF)")
# plot(countries_aoi, lwd=1, add=T)
# 
# hist(bird_heatmap_raster)
# summary(bird_heatmap_raster)
# 
# # Reproject to GLANCE S America and export
# bird_heatmap_raster_GLANCE <- project(bird_heatmap_raster,
#                                       "EPSG:10603",
#                                       method='bilinear',
#                                       res=c(1000,1000),
#                                       filename='pilot/bird_records_pilot.tif',
#                                       overwrite=T)
# 
# ## Species richness heatmap
# # identify points in each grid cell
# bringtheheat <- birds_aoi %>%
#   mutate(cell_id = cellFromXY(r_template, cbind(decimalLongitude, decimalLatitude)))
# 
# # Calculate species richness per unique cell ID
# bird_richness_data <- bringtheheat %>%
#   filter(!is.na(cell_id) & !is.na(species)) %>%
#   distinct(cell_id, species) %>% 
#   count(cell_id, name = "species_richness")
# 
# # Populate empty raster with species richness values
# bird_richness_raster <- r_template
# bird_richness_raster[bird_richness_data$cell_id] <- bird_richness_data$species_richness
# 
# # Extract output by mask
# bird_richness_raster <- crop(bird_richness_raster, countries_aoi, mask=T)
# 
# # Species richness heatmap
# plot(bird_richness_raster, 
#      col = rev(terrain.colors(50)), 
#      main = "Bird Species Richness (GBIF)")
# plot(countries_aoi, lwd=1, add=T)
# 
# # Reproject to GLANCE S America and export
# bird_richness_raster_GLANCE <- project(bird_richness_raster,
#                                        "EPSG:10603",
#                                        method='bilinear',
#                                        res=c(1000,1000),
#                                        filename='pilot/bird_richness_pilot.tif',
#                                        overwrite=T)


# Peru
peru <- subset(worldcountries, worldcountries$COUNTRY=='Peru')
peru <- project(peru, "EPSG:10603")
bird_peru <- vect("C:/Users/imccullough/Dropbox/SpeciesDiscovery/Data/Biodiversity/GBIF/peru/bird_peru_pts.shp")
bird_peru <- project(bird_peru, "EPSG:10603")

r_template <- rast(peru, resolution=1000)
bird_heatmap_records <- rasterize(bird_peru, r_template, fun='count')

# Convert NA to 0 (0 = no records)
bird_heatmap_records <- ifel(is.na(bird_heatmap_records), 0, bird_heatmap_records)

# Extract by mask
bird_heatmap_records <- crop(bird_heatmap_records, peru, mask=T)

# Reproject to GLANCE S America and export
bird_heatmap_raster_GLANCE <- project(bird_heatmap_records,"EPSG:10603",
                                      method='bilinear',res=c(1000,1000),
                                      filename='C:/Users/imccullough/Dropbox/SpeciesDiscovery/Data/Biodiversity/GBIF/peru/bird_records_peru.tif',
                                      overwrite=T)

## Species richness heatmap
bringtheheat <- as.data.frame(bird_peru) %>%
  mutate(cell_id = cellFromXY(r_template, cbind(decimalLon, decimalLat)))

# Calculate species richness per unique cell ID
bird_richness_data <- bringtheheat %>%
  filter(!is.na(cell_id) & !is.na(species)) %>%
  distinct(cell_id, species) %>% 
  count(cell_id, name = "species_richness")

# Populate empty raster with species richness values
bird_richness_raster <- r_template
bird_richness_raster[bird_richness_data$cell_id] <- bird_richness_data$species_richness

# Extract output by mask
bird_richness_raster <- crop(bird_richness_raster, peru, mask=T)

# Reproject to GLANCE S America and export
bird_richness_raster_GLANCE <- project(bird_richness_raster,"EPSG:10603",
                                       method='bilinear',res=c(1000,1000),
                                       filename='C:/Users/imccullough/Dropbox/SpeciesDiscovery/Data/Biodiversity/GBIF/peru/bird_richness_peru.tif',
                                       overwrite=T)

# Colombia
colombia <- subset(worldcountries, worldcountries$COUNTRY=='Colombia')
colombia <- project(colombia, "EPSG:10603")
bird_colombia <- vect("C:/Users/imccullough/Dropbox/SpeciesDiscovery/Data/Biodiversity/GBIF/colombia/bird_colombia_pts.shp")
bird_colombia <- project(bird_colombia, "EPSG:10603")

r_template <- rast(colombia, resolution=1000)
bird_heatmap_records <- rasterize(bird_colombia, r_template, fun='count')

# Convert NA to 0 (0 = no records)
bird_heatmap_records <- ifel(is.na(bird_heatmap_records), 0, bird_heatmap_records)

# Extract by mask
bird_heatmap_records <- crop(bird_heatmap_records, colombia, mask=T)

# Reproject to GLANCE S America and export
bird_heatmap_raster_GLANCE <- project(bird_heatmap_records,"EPSG:10603",
                                      method='bilinear',res=c(1000,1000),
                                      filename='C:/Users/imccullough/Dropbox/SpeciesDiscovery/Data/Biodiversity/GBIF/colombia/bird_records_colombia.tif',
                                      overwrite=T)

## Species richness heatmap
bringtheheat <- as.data.frame(bird_colombia) %>%
  mutate(cell_id = cellFromXY(r_template, cbind(decimalLon, decimalLat)))

# Calculate species richness per unique cell ID
bird_richness_data <- bringtheheat %>%
  filter(!is.na(cell_id) & !is.na(species)) %>%
  distinct(cell_id, species) %>% 
  count(cell_id, name = "species_richness")

# Populate empty raster with species richness values
bird_richness_raster <- r_template
bird_richness_raster[bird_richness_data$cell_id] <- bird_richness_data$species_richness

# Extract output by mask
bird_richness_raster <- crop(bird_richness_raster, colombia, mask=T)

# Reproject to GLANCE S America and export
bird_richness_raster_GLANCE <- project(bird_richness_raster,"EPSG:10603",
                                       method='bilinear',res=c(1000,1000),
                                       filename='C:/Users/imccullough/Dropbox/SpeciesDiscovery/Data/Biodiversity/GBIF/colombia/bird_richness_colombia.tif',
                                       overwrite=T)


bird_bolivia <- vect("C:/Users/imccullough/Dropbox/SpeciesDiscovery/Data/Biodiversity/GBIF/bolivia/bird_bolivia_pts.shp")
bird_bolivia <- project(bird_bolivia, "EPSG:10603")

r_template <- rast(bolivia, resolution=1000)
bird_heatmap_records <- rasterize(bird_bolivia, r_template, fun='count')

# Convert NA to 0 (0 = no records)
bird_heatmap_records <- ifel(is.na(bird_heatmap_records), 0, bird_heatmap_records)

# Extract by mask
bird_heatmap_records <- crop(bird_heatmap_records, bolivia, mask=T)

# Reproject to GLANCE S America and export
bird_heatmap_raster_GLANCE <- project(bird_heatmap_records,"EPSG:10603",
                                      method='bilinear',res=c(1000,1000),
                                      filename='C:/Users/imccullough/Dropbox/SpeciesDiscovery/Data/Biodiversity/GBIF/bolivia/bird_records_bolivia.tif',
                                      overwrite=T)

## Species richness heatmap
bringtheheat <- as.data.frame(bird_bolivia) %>%
  mutate(cell_id = cellFromXY(r_template, cbind(decimalLon, decimalLat)))

# Calculate species richness per unique cell ID
bird_richness_data <- bringtheheat %>%
  filter(!is.na(cell_id) & !is.na(species)) %>%
  distinct(cell_id, species) %>% 
  count(cell_id, name = "species_richness")

# Populate empty raster with species richness values
bird_richness_raster <- r_template
bird_richness_raster[bird_richness_data$cell_id] <- bird_richness_data$species_richness

# Extract output by mask
bird_richness_raster <- crop(bird_richness_raster, bolivia, mask=T)

# Reproject to GLANCE S America and export
bird_richness_raster_GLANCE <- project(bird_richness_raster,"EPSG:10603",
                                       method='bilinear',res=c(1000,1000),
                                       filename='C:/Users/imccullough/Dropbox/SpeciesDiscovery/Data/Biodiversity/GBIF/bolivia/bird_richness_bolivia.tif',
                                       overwrite=T)

# Ecuador
ecuador <- subset(worldcountries, worldcountries$COUNTRY=='Ecuador')
ecuador <- project(ecuador, "EPSG:10603")
bird_ecuador <- vect("C:/Users/imccullough/Dropbox/SpeciesDiscovery/Data/Biodiversity/GBIF/ecuador/bird_ecuador_pts.shp")
bird_ecuador <- project(bird_ecuador, "EPSG:10603")

r_template <- rast(ecuador, resolution=1000)
bird_heatmap_records <- rasterize(bird_ecuador, r_template, fun='count')

# Convert NA to 0 (0 = no records)
bird_heatmap_records <- ifel(is.na(bird_heatmap_records), 0, bird_heatmap_records)

# Extract by mask
bird_heatmap_records <- crop(bird_heatmap_records, ecuador, mask=T)

# Reproject to GLANCE S America and export
bird_heatmap_raster_GLANCE <- project(bird_heatmap_records,"EPSG:10603",
                                      method='bilinear',res=c(1000,1000),
                                      filename='C:/Users/imccullough/Dropbox/SpeciesDiscovery/Data/Biodiversity/GBIF/ecuador/bird_records_ecuador.tif',
                                      overwrite=T)

## Species richness heatmap
bringtheheat <- as.data.frame(bird_ecuador) %>%
  mutate(cell_id = cellFromXY(r_template, cbind(decimalLon, decimalLat)))

# Calculate species richness per unique cell ID
bird_richness_data <- bringtheheat %>%
  filter(!is.na(cell_id) & !is.na(species)) %>%
  distinct(cell_id, species) %>% 
  count(cell_id, name = "species_richness")

# Populate empty raster with species richness values
bird_richness_raster <- r_template
bird_richness_raster[bird_richness_data$cell_id] <- bird_richness_data$species_richness

# Extract output by mask
bird_richness_raster <- crop(bird_richness_raster, ecuador, mask=T)

# Reproject to GLANCE S America and export
bird_richness_raster_GLANCE <- project(bird_richness_raster,"EPSG:10603",
                                       method='bilinear',res=c(1000,1000),
                                       filename='C:/Users/imccullough/Dropbox/SpeciesDiscovery/Data/Biodiversity/GBIF/ecuador/bird_richness_ecuador.tif',
                                       overwrite=T)


#### Mammals ####
# download_mammals <- occ_download(
#   pred("taxonKey", mammalia_key),
#   pred("country", "PE"),
#   pred("hasGeospatialIssue", FALSE), #no issues with coordinates
#   pred("hasCoordinate", TRUE),  #has coordinates
#   pred("occurrenceStatus", "PRESENT"), #recorded as presence
#   user = user, pwd = pwd, email = email,
#   format = "SIMPLE_CSV"
# )

download_mammals <- occ_download(
  pred("taxonKey", mammalia_key),
  pred_or(pred("country", "EC"),
          pred("country", "PE"),
          pred("country", "BO"),
          pred("country", "CO")),
  pred("hasGeospatialIssue", FALSE),
  pred("hasCoordinate", TRUE),
  pred("occurrenceStatus", "PRESENT"),
  user = user, pwd = pwd, email = email,
  format = "SIMPLE_CSV"
)

# check status of request
occ_download_wait(download_mammals)

# download CSV to your working directory
# and read into R as data frame
mammals_aoi <- occ_download_get(download_mammals) |>
  occ_download_import()

# remove records with blank in species
mammals_aoi <- mammals_aoi[!is.na(mammals_aoi$species) & mammals_aoi$species != "", ]

## Exploration
# taxonomic summary table
mammals_aoi_summary <- mammals_aoi %>%
  summarize(nSpecies = n_distinct(species, na.rm=T),
            nGenera = n_distinct(genus, na.rm=T),
            nFamilies = n_distinct(family, na.rm=T),
            nOrders = n_distinct(order, na.rm=T),
            minYear = min(year, na.rm=T),
            medianYear = median(year, na.rm=T),
            meanYear = mean(year, na.rm=T),
            maxYear = max(year, na.rm=T),
            nRecords = n())%>%
  as.data.frame()

mammal_institutions <- as.data.frame(table(mammals_aoi$institutionCode))
mammal_institutions$pct <- mammal_institutions$Freq/sum(mammal_institutions$Freq)

# map points
mammals_aoi_pts <- vect(
  mammals_aoi, 
  geom = c("decimalLongitude", "decimalLatitude"), 
  crs = "EPSG:4326"
)
plot(countries_aoi)
plot(mammals_aoi_pts, add=T)
#writeVector(mammals_peru_pts, filename='Biodiversity/GBIF/peru/mammals_peru_pts.shp',
#            overwrite=T)

#writeVector(mammals_aoi_pts, filename='pilot/mammals_pilot_pts.shp',
#            overwrite=T)

# if already run
mammal_pilot_pts <- vect("pilot/mammals_pilot_pts.shp")
mammal_pilot_pts <- project(mammal_pilot_pts, "EPSG:10603")

# crop to country boundary to exclude marine
mammals_aoi_pts <- terra::intersect(mammal_pilot_pts, countries_aoi_GLANCE)
#plot(countries_aoi_GLANCE)
#plot(mammals_aoi_pts, add=T)

mammals_aoi_terrestrial <- as.data.frame(mammals_aoi_pts)

mammals_aoi_summary_terrestrial <- mammals_aoi_terrestrial %>%
  summarize(nSpecies = n_distinct(species, na.rm=T),
            nGenera = n_distinct(genus, na.rm=T),
            nFamilies = n_distinct(family, na.rm=T),
            nOrders = n_distinct(order, na.rm=T),
            minYear = min(year, na.rm=T),
            medianYear = median(year, na.rm=T),
            meanYear = mean(year, na.rm=T),
            maxYear = max(year, na.rm=T),
            nRecords = n())%>%
  as.data.frame()

# Fancier heatmap
#  Create blank raster template
#r_template <- rast(countries_aoi_GLANCE, resolution=1000)
r_template <- rast(countries_aoi_GLANCE, resolution=10000)
# Count the points falling into each grid cell
mammal_heatmap_raster <- rasterize(mammals_aoi_pts, r_template, fun='count')

# Convert NA to 0 (0 = no records)
mammal_heatmap_raster <- ifel(is.na(mammal_heatmap_raster), 0, mammal_heatmap_raster)

# Extract output by mask
mammal_heatmap_raster <- crop(mammal_heatmap_raster, countries_aoi_GLANCE, mask=T)

# Plot output
plot(mammal_heatmap_raster, 
     col = rev(terrain.colors(50)), 
     main = "Mammal Record Density (GBIF)")
plot(countries_aoi_GLANCE, lwd=1, add=T)

hist(mammal_heatmap_raster)
summary(mammal_heatmap_raster)

# Reproject to GLANCE S America and export
#mammal_heatmap_raster_GLANCE <- project(mammal_heatmap_raster,
#                                        "EPSG:10603",
#                                        method='bilinear',
#                                        res=c(1000,1000),
#                                        filename='pilot/mammal_records_pilot.tif',
#                                        overwrite=T)

# updated without having to reproject
writeRaster(mammal_heatmap_raster,
            filename='pilot/mammal_records_pilot_10km.tif', overwrite=T)


## Species richness heatmap
# identify points in each grid cell
coords <- as.data.frame(crds(mammals_aoi_pts))
mammals_aoi_terrestrial$xCoord <- coords$x
mammals_aoi_terrestrial$yCoord <- coords$y

bringtheheat <- mammals_aoi_terrestrial %>%
  mutate(cell_id = cellFromXY(r_template, cbind(xCoord, yCoord)))

# Calculate species richness per unique cell ID
mammal_richness_data <- bringtheheat %>%
  filter(!is.na(cell_id) & !is.na(species)) %>%
  distinct(cell_id, species) %>% 
  count(cell_id, name = "species_richness")

# Populate empty raster with species richness values
mammal_richness_raster <- r_template
mammal_richness_raster[mammal_richness_data$cell_id] <- mammal_richness_data$species_richness

# Extract output by mask
mammal_richness_raster <- crop(mammal_richness_raster, countries_aoi_GLANCE, mask=T)

# Species richness heatmap
plot(mammal_richness_raster, 
     col = rev(terrain.colors(50)), 
     main = "Mammal Species Richness (GBIF)")
plot(countries_aoi_GLANCE, lwd=1, add=T)

# Reproject to GLANCE S America and export
# mammal_richness_raster_GLANCE <- project(mammal_richness_raster,
#                                          "EPSG:10603",
#                                          method='bilinear',
#                                          res=c(1000,1000),
#                                          filename='pilot/mammal_richness_pilot.tif',
#                                          overwrite=T)

# update: export already reprojected data
writeRaster(mammal_richness_raster, filename='pilot/mammal_richness_pilot_10km.tif',
            overwrite=T)

#### Insects ####
# download_insects <- occ_download(
#   pred("taxonKey", insecta_key),
#   pred("country", "PE"),
#   pred("hasGeospatialIssue", FALSE), #no issues with coordinates
#   pred("hasCoordinate", TRUE),  #has coordinates
#   pred("occurrenceStatus", "PRESENT"), #recorded as presence
#   user = user, pwd = pwd, email = email,
#   format = "SIMPLE_CSV")

download_insects <- occ_download(
  pred("taxonKey", insecta_key),
  pred_or(pred("country", "EC"),
          pred("country", "PE"),
          pred("country", "BO"),
          pred("country", "CO")),
  pred("hasGeospatialIssue", FALSE),
  pred("hasCoordinate", TRUE),
  pred("occurrenceStatus", "PRESENT"),
  user = user, pwd = pwd, email = email,
  format = "SIMPLE_CSV")

# check status of request
occ_download_wait(download_insects)

# download CSV to your working directory
# and read into R as data frame
insects_aoi <- occ_download_get(download_insects) |>
  occ_download_import()

# remove records with blank in species
insects_aoi <- insects_aoi[!is.na(insects_aoi$species) & insects_aoi$species != "", ]

## Exploration
# taxonomic summary table
insects_aoi_summary <- insects_aoi %>%
  summarize(nSpecies = n_distinct(species, na.rm=T),
            nGenera = n_distinct(genus, na.rm=T),
            nFamilies = n_distinct(family, na.rm=T),
            nOrders = n_distinct(order, na.rm=T),
            minYear = min(year, na.rm=T),
            medianYear = median(year, na.rm=T),
            meanYear = mean(year, na.rm=T),
            maxYear = max(year, na.rm=T),
            nRecords = n())%>%
  as.data.frame()

insect_institutions <- as.data.frame(table(insects_aoi$institutionCode))
insect_institutions$pct <- insect_institutions$Freq/sum(insect_institutions$Freq)

# map points
insects_aoi_pts <- vect(
  insects_aoi, 
  geom = c("decimalLongitude", "decimalLatitude"), 
  crs = "EPSG:4326"
)
plot(countries_aoi)
plot(insects_aoi_pts, add=T)
#writeVector(insects_peru_pts, filename='Biodiversity/GBIF/peru/insects_peru_pts.shp',
#            overwrite=T)
writeVector(insects_aoi_pts, filename='pilot/insects_pilot_pts.shp',
            overwrite=T)

# if already run
insects_aoi_pts <- vect('pilot/insects_pilot_pts.shp')
insects_aoi_pts <- project(insects_aoi_pts, "EPSG:10603")

# crop to country boundary to exclude marine
insects_aoi_pts <- terra::intersect(insects_aoi_pts, countries_aoi_GLANCE)

insects_aoi_terrestrial <- as.data.frame(insects_aoi_pts)

insects_aoi_summary_terrestrial <- insects_aoi_terrestrial %>%
  summarize(nSpecies = n_distinct(species, na.rm=T),
            nGenera = n_distinct(genus, na.rm=T),
            nFamilies = n_distinct(family, na.rm=T),
            nOrders = n_distinct(order, na.rm=T),
            minYear = min(year, na.rm=T),
            medianYear = median(year, na.rm=T),
            meanYear = mean(year, na.rm=T),
            maxYear = max(year, na.rm=T),
            nRecords = n())%>%
  as.data.frame()

# Fancier heatmap
#  Create blank raster template
r_template <- rast(countries_aoi_GLANCE, resolution=1000)

# Count the points falling into each grid cell
insect_heatmap_raster <- rasterize(insects_aoi_pts, r_template, fun='count')

# Convert NA to 0 (0 = no records)
insect_heatmap_raster <- ifel(is.na(insect_heatmap_raster), 0, insect_heatmap_raster)

# Extract output by mask
insect_heatmap_raster <- crop(insect_heatmap_raster, countries_aoi_GLANCE, mask=T)

# Plot output
plot(insect_heatmap_raster, 
     col = rev(terrain.colors(50)), 
     main = "Insect Record Density (GBIF)")
plot(countries_aoi_GLANCE, lwd=1, add=T)

hist(insect_heatmap_raster)
summary(insect_heatmap_raster)

# Reproject to GLANCE S America and export
# insect_heatmap_raster_GLANCE <- project(insect_heatmap_raster,
#                                         "EPSG:10603",
#                                         method='bilinear',
#                                         res=c(1000,1000),
#                                         filename='pilot/insect_records_pilot.tif',
#                                         overwrite=T)
# Update: export already reprojected raster instead
writeRaster(insect_heatmap_raster, filename='pilot/insect_records_pilot.tif',
            overwrite=T)

## Species richness heatmap
# identify points in each grid cell
coords <- as.data.frame(crds(insects_aoi_pts))
insects_aoi_terrestrial$xCoord <- coords$x
insects_aoi_terrestrial$yCoord <- coords$y

bringtheheat <- insects_aoi_terrestrial %>%
  mutate(cell_id = cellFromXY(r_template, cbind(xCoord, yCoord)))

# Calculate species richness per unique cell ID
insect_richness_data <- bringtheheat %>%
  filter(!is.na(cell_id) & !is.na(species)) %>%
  distinct(cell_id, species) %>% 
  count(cell_id, name = "species_richness")

# Populate empty raster with species richness values
insect_richness_raster <- r_template
insect_richness_raster[insect_richness_data$cell_id] <- insect_richness_data$species_richness

# Extract output by mask
insect_richness_raster <- crop(insect_richness_raster, countries_aoi_GLANCE, mask=T)

# Species richness heatmap
plot(insect_richness_raster, 
     col = rev(terrain.colors(50)), 
     main = "Insect Species Richness (GBIF)")
plot(countries_aoi_GLANCE, lwd=1, add=T)

# Reproject to GLANCE S America and export
# insect_richness_raster_GLANCE <- project(insect_richness_raster,
#                                          "EPSG:10603",
#                                          method='bilinear',
#                                          res=c(1000,1000),
#                                          filename='pilot/insect_richness_pilot.tif',
#                                          overwrite=T)
# Update: export already reprojected raster
writeRaster(insect_richness_raster, filename='pilot/insect_richness_pilot.tif',
            overwrite=T)


#### Reptiles ####
# order Squamata, Testudines, Crocodilia and Rhynchocephalia

library(rgbif)

# Resolve taxon keys (omit rank = "order" because GBIF indexes some of these as classes)
reptile_taxa <- c("Squamata", "Testudines", "Crocodilia", "Rhynchocephalia")
backbone_matches <- name_backbone_checklist(name = reptile_taxa, kingdom = "Animalia")

# Inspect matches to verify usageKey and rank
print(backbone_matches[, c("verbatim_name", "scientificName", "rank", "usageKey")])

taxon_keys <- backbone_matches$usageKey

# Submit an asynchronous bulk download request
download_key <- occ_download(
  pred_in("taxonKey", taxon_keys),
  pred_or(pred("country", "EC"),
          pred("country", "PE"),
          pred("country", "BO"),
          pred("country", "CO")),
  pred("hasCoordinate", TRUE),
  pred("hasGeospatialIssue", FALSE),
  pred("occurrenceStatus", "PRESENT"),
  user = user, pwd = pwd, email = email,
  format = "SIMPLE_CSV")

# Wait for GBIF to finish preparing the zip file, then download and import
occ_download_wait(download_key)
reptile_data <- occ_download_get(download_key, overwrite = T) %>%
  occ_download_import()

# download CSV to working directory
# and read into R as data frame
reptiles_aoi <- occ_download_get(reptile_data) |>
  occ_download_import()

reptiles_aoi <- reptile_data

# remove records with blank in species
reptiles_aoi <- reptiles_aoi[!is.na(reptiles_aoi$species) & reptiles_aoi$species != "", ]

## Exploration
# taxonomic summary table
reptiles_aoi_summary <- reptiles_aoi %>%
  summarize(nSpecies = n_distinct(species, na.rm=T),
            nGenera = n_distinct(genus, na.rm=T),
            nFamilies = n_distinct(family, na.rm=T),
            nOrders = n_distinct(order, na.rm=T),
            minYear = min(year, na.rm=T),
            medianYear = median(year, na.rm=T),
            meanYear = mean(year, na.rm=T),
            maxYear = max(year, na.rm=T),
            nRecords = n())%>%
  as.data.frame()

reptile_institutions <- as.data.frame(table(reptiles_aoi$institutionCode))
reptile_institutions$pct <- reptile_institutions$Freq/sum(reptile_institutions$Freq)

# map points
reptiles_aoi_pts <- vect(
  reptiles_aoi, 
  geom = c("decimalLongitude", "decimalLatitude"), 
  crs = "EPSG:4326")

plot(countries_aoi)
plot(reptiles_aoi_pts, add=T)

#writeVector(reptiles_aoi_pts, filename='pilot/reptile_pilot_pts.shp',
#            overwrite=T)

# if already run
reptile_pilot_pts <- vect("pilot/reptile_pilot_pts.shp")
reptile_pilot_pts <- project(reptile_pilot_pts, "EPSG:10603")

# Fancier heatmap
#  Create blank raster template
#r_template <- rast(countries_aoi_GLANCE, resolution=1000)
# trying coarser to make more visible results
r_template <- rast(countries_aoi_GLANCE, resolution=10000)

# Count the points falling into each grid cell
reptile_heatmap_raster <- rasterize(reptile_pilot_pts, r_template, fun='count')

# Convert NA to 0 (0 = no records)
reptile_heatmap_raster <- ifel(is.na(reptile_heatmap_raster), 0, reptile_heatmap_raster)

# Extract output by mask
reptile_heatmap_raster <- crop(reptile_heatmap_raster, countries_aoi_GLANCE, mask=T)

# Plot output
plot(reptile_heatmap_raster, 
     col = rev(terrain.colors(50)), 
     main = "reptile Record Density (GBIF)")
plot(countries_aoi_GLANCE, lwd=1, add=T)

hist(reptile_heatmap_raster)
summary(reptile_heatmap_raster)

#writeRaster(reptile_heatmap_raster, 
#            filename='pilot/reptile_records_pilot_10km.tif',
#            overwrite=T)

