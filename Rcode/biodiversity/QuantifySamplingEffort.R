## 11-25-26
# Mammals: Quantify biodiversity sampling effort from GBIF

library(terra)
library(dplyr)

setwd("C:/Users/imccullough/Dropbox/SpeciesDiscovery/Data/Biodiversity/GBIF/pilot")

## Countries
worldcountries <- vect("C:/Users/imccullough/Dropbox/SpeciesDiscovery/Data/WorldCountries/World_Countries.shp")
countries_sub <- c('Ecuador','Peru','Bolivia','Colombia')
countries_aoi <- subset(worldcountries, worldcountries$COUNTRY %in% countries_sub)
countries_aoi <- subset(countries_aoi, countries_aoi$LAND_TYPE=='Primary land')
countries_aoi <- project(countries_aoi, "EPSG:4326")
countries_aoi_GLANCE <- project(countries_aoi, "EPSG:10603")

## Protected areas
# also create subset of indigenous protected areas
wdpa <- vect("C:/Users/imccullough/Dropbox/SpeciesDiscovery/Data/protected_areas/pilot/COL_ECU_PER_BOL_wdpa.shp")
wdpa_indig <- subset(wdpa, wdpa$GOV_TYPE=='Indigenous Peoples')

## Key Biodiversity Areas
KBA <- vect("C:/Users/imccullough/Dropbox/SpeciesDiscovery/Data/KBA/KBA_Data/KBA_Data/pilot/KBA_pilot.shp")
KBA <- project(KBA, "EPSG:10603")

############ Mammals ###############
# GBIF data (from GBIF.R)
mammal_pts <- vect("mammals_pilot_pts.shp")
#plot(countries_aoi)
#plot(mammal_pts, add=T, col='red')

mammal_records_heatmap <- rast("mammal_records_pilot_10km.tif")
mammal_records_heatmap <- ifel(is.na(mammal_records_heatmap), 0, mammal_records_heatmap)
mammal_records_heatmap <- crop(mammal_records_heatmap, countries_aoi_GLANCE, mask=T)

plot(mammal_records_heatmap, 
     col = rev(terrain.colors(50)), 
     main = "Mammal Record Density (GBIF)")
plot(countries_aoi_GLANCE, lwd=1, add=T)

# clip to countries of interest, ensure nothing in ocean
mammal_pts <- terra::intersect(mammal_pts, countries_aoi)

# reproject
mammal_pts_GLANCE <- project(mammal_pts, "EPSG:10603")
#plot(countries_aoi_GLANCE)
#plot(mammal_pts_GLANCE, add=T, col='red')

mammal_pts_GLANCE_post2000 <- subset(mammal_pts_GLANCE, mammal_pts_GLANCE$year >=2000)

## Heatmap of records post 2000
# raster template
#r_template <- rast(countries_aoi_GLANCE, resolution=1000)
r_template <- rast(countries_aoi_GLANCE, resolution=10000)

mammal_records_heatmap_post2000 <- rasterize(mammal_pts_GLANCE_post2000, r_template, fun='count')

# Convert NA to 0 (0 = no records) and crop
mammal_records_heatmap_post2000 <- ifel(is.na(mammal_records_heatmap_post2000), 0, mammal_records_heatmap_post2000)
mammal_records_heatmap_post2000 <- crop(mammal_records_heatmap_post2000, countries_aoi_GLANCE, mask=T)
#writeRaster(mammal_records_heatmap_post2000, filename='mammal_records_pilot_post2000_10km.tif',
#            overwrite=T)

plot(mammal_records_heatmap_post2000, 
     col = rev(terrain.colors(50)), 
     main = "Mammal Record Density (GBIF), 2000 and later")
plot(countries_aoi_GLANCE, lwd=1, add=T)

### Country by country observations analysis
bolivia <- subset(countries_aoi_GLANCE, countries_aoi_GLANCE$COUNTRY=='Bolivia')
colombia <- subset(countries_aoi_GLANCE, countries_aoi_GLANCE$COUNTRY=='Colombia')
peru <- subset(countries_aoi_GLANCE, countries_aoi_GLANCE$COUNTRY=='Peru')
ecuador <- subset(countries_aoi_GLANCE, countries_aoi_GLANCE$COUNTRY=='Ecuador')

# Clip records heatmaps by country
mammal_records_heatmap_BOL <- crop(mammal_records_heatmap, bolivia, mask=T)
plot(mammal_records_heatmap_BOL)

mammal_records_heatmap_COL <- crop(mammal_records_heatmap, colombia, mask=T)
plot(mammal_records_heatmap_COL)

mammal_records_heatmap_PER <- crop(mammal_records_heatmap, peru, mask=T)
plot(mammal_records_heatmap_PER)

mammal_records_heatmap_ECU <- crop(mammal_records_heatmap, ecuador, mask=T)
plot(mammal_records_heatmap_ECU)

# Clip post 2000 records heatmaps by country
mammal_records_heatmap_post2000_BOL <- crop(mammal_records_heatmap_post2000, bolivia, mask=T)
plot(mammal_records_heatmap_BOL)

mammal_records_heatmap_post2000_COL <- crop(mammal_records_heatmap_post2000, colombia, mask=T)
plot(mammal_records_heatmap_COL)

mammal_records_heatmap_post2000_PER <- crop(mammal_records_heatmap_post2000, peru, mask=T)
plot(mammal_records_heatmap_PER)

mammal_records_heatmap_post2000_ECU <- crop(mammal_records_heatmap_post2000, ecuador, mask=T)
plot(mammal_records_heatmap_ECU)

## protected areas and KBAs
# create empty data frame to store summary data
mammal_PA_KBA_summary <- data.frame(Country=NA,
                             obs=NA,
                             obs_post2000=NA,
                             obs_post2000_pct=NA,
                             obs_PA=NA,
                             obs_PA_pct=NA,
                             obs_PA_post2000=NA,
                             obs_PA_post2000_pct=NA,
                             obs_KBA=NA,
                             obs_KBA_pct=NA,
                             obs_KBA_post2000=NA,
                             obs_KBA_post2000_pct=NA,
                             obs_PAind=NA,
                             obs_PAind_pct=NA,
                             obs_PAind_post2000=NA,
                             obs_PAind_post2000_pct=NA,
                             PA_pct_coverage=NA,
                             KBA_pct_coverage=NA,
                             PAind_pct_coverage=NA)

# Bolivia
# All protected areas
mammal_BOL <- terra::intersect(mammal_pts_GLANCE, bolivia)
mammal_BOL_post2000 <- subset(mammal_BOL, mammal_BOL$year >=2000)
PA_BOL <- terra::intersect(wdpa, bolivia)
PA_BOL_areasqkm <- sum(terra::expanse(aggregate(PA_BOL, dissolve=T), "km"))
PA_BOL_pct <- PA_BOL_areasqkm/terra::expanse(bolivia, "km")
mammal_BOL_PA <- terra::intersect(mammal_BOL, PA_BOL)
mammal_BOL_PA_post2000 <- subset(mammal_BOL_PA, mammal_BOL_PA$year >= 2000)

# KBAs
KBA_BOL <- terra::intersect(terra::makeValid(KBA), bolivia)
KBA_BOL_areasqkm <- sum(terra::expanse(aggregate(KBA_BOL, dissolve=T), "km"))
KBA_BOL_pct <- KBA_BOL_areasqkm/terra::expanse(bolivia, "km")
mammal_BOL_KBA <- terra::intersect(mammal_BOL, KBA_BOL)
mammal_BOL_KBA_post2000 <- subset(mammal_BOL_KBA, mammal_BOL_KBA$year >= 2000)

# Indigenous protected areas
PAind_BOL <- terra::intersect(wdpa_indig, bolivia)
#PAind_BOL_areasqkm <- if (nrow(PAind_BOL) == 0) {
#  NA_real_
#} else {
#  sum(terra::expanse(terra::aggregate(PAind_BOL, dissolve = T), unit = "km"))
#}
PAind_BOL_areasqkm <- if (nrow(PAind_BOL) == 0) {
  0
} else {
  sum(terra::expanse(terra::aggregate(PAind_BOL, dissolve = TRUE), unit = "km"))
}

PAind_BOL_pct <- PAind_BOL_areasqkm/terra::expanse(bolivia, "km")
mammal_BOL_PAind <- terra::intersect(mammal_BOL, PAind_BOL)
mammal_BOL_PAind_post2000 <- subset(mammal_BOL_PAind, mammal_BOL_PAind$year >= 2000)

# populate country summary
mammal_PA_KBA_summary[1,1] <- 'Bolivia'
mammal_PA_KBA_summary[1,2] <- nrow(mammal_BOL)
mammal_PA_KBA_summary[1,3] <- nrow(mammal_BOL_post2000)
mammal_PA_KBA_summary[1,4] <- nrow(mammal_BOL_post2000)/nrow(mammal_BOL)
mammal_PA_KBA_summary[1,5] <- nrow(mammal_BOL_PA)
mammal_PA_KBA_summary[1,6] <- nrow(mammal_BOL_PA)/nrow(mammal_BOL)
mammal_PA_KBA_summary[1,7] <- nrow(mammal_BOL_PA_post2000)
mammal_PA_KBA_summary[1,8] <- nrow(mammal_BOL_PA_post2000)/nrow(mammal_BOL_post2000)
mammal_PA_KBA_summary[1,9] <- nrow(mammal_BOL_KBA)
mammal_PA_KBA_summary[1,10] <- nrow(mammal_BOL_KBA)/nrow(mammal_BOL)
mammal_PA_KBA_summary[1,11] <- nrow(mammal_BOL_KBA_post2000)
mammal_PA_KBA_summary[1,12] <- nrow(mammal_BOL_KBA_post2000)/nrow(mammal_BOL_post2000)
mammal_PA_KBA_summary[1,13] <- nrow(mammal_BOL_PAind)
mammal_PA_KBA_summary[1,14] <- nrow(mammal_BOL_PAind)/nrow(mammal_BOL)
mammal_PA_KBA_summary[1,15] <- nrow(mammal_BOL_PAind_post2000)
mammal_PA_KBA_summary[1,16] <- nrow(mammal_BOL_PAind_post2000)/nrow(mammal_BOL_post2000)
mammal_PA_KBA_summary[1,17] <- PA_BOL_pct
mammal_PA_KBA_summary[1,18] <- KBA_BOL_pct
mammal_PA_KBA_summary[1,19] <- PAind_BOL_pct

# Colombia
# All protected areas
mammal_COL <- terra::intersect(mammal_pts_GLANCE, colombia)
mammal_COL_post2000 <- subset(mammal_COL, mammal_COL$year >=2000)
PA_COL <- terra::intersect(wdpa, colombia)
PA_COL_areasqkm <- sum(terra::expanse(aggregate(PA_COL, dissolve=T), "km"))
PA_COL_pct <- PA_COL_areasqkm/terra::expanse(colombia, "km")
mammal_COL_PA <- terra::intersect(mammal_COL, PA_COL)
mammal_COL_PA_post2000 <- subset(mammal_COL_PA, mammal_COL_PA$year >= 2000)

# KBAs
KBA_COL <- terra::intersect(terra::makeValid(KBA), colombia)
KBA_COL_areasqkm <- sum(terra::expanse(aggregate(KBA_COL, dissolve=T), "km"))
KBA_COL_pct <- KBA_COL_areasqkm/terra::expanse(colombia, "km")
mammal_COL_KBA <- terra::intersect(mammal_COL, KBA_COL)
mammal_COL_KBA_post2000 <- subset(mammal_COL_KBA, mammal_COL_KBA$year >= 2000)

# Indigenous protected areas
PAind_COL <- terra::intersect(wdpa_indig, colombia)
PAind_COL_areasqkm <- if (nrow(PAind_COL) == 0) {
  0
} else {
  sum(terra::expanse(terra::aggregate(PAind_COL, dissolve = TRUE), unit = "km"))
}

PAind_COL_pct <- PAind_COL_areasqkm/terra::expanse(colombia, "km")
mammal_COL_PAind <- terra::intersect(mammal_COL, PAind_COL)
mammal_COL_PAind_post2000 <- subset(mammal_COL_PAind, mammal_COL_PAind$year >= 2000)

# populate country summary
mammal_PA_KBA_summary[2,1] <- 'Colombia'
mammal_PA_KBA_summary[2,2] <- nrow(mammal_COL)
mammal_PA_KBA_summary[2,3] <- nrow(mammal_COL_post2000)
mammal_PA_KBA_summary[2,4] <- nrow(mammal_COL_post2000)/nrow(mammal_COL)
mammal_PA_KBA_summary[2,5] <- nrow(mammal_COL_PA)
mammal_PA_KBA_summary[2,6] <- nrow(mammal_COL_PA)/nrow(mammal_COL)
mammal_PA_KBA_summary[2,7] <- nrow(mammal_COL_PA_post2000)
mammal_PA_KBA_summary[2,8] <- nrow(mammal_COL_PA_post2000)/nrow(mammal_COL_post2000)
mammal_PA_KBA_summary[2,9] <- nrow(mammal_COL_KBA)
mammal_PA_KBA_summary[2,10] <- nrow(mammal_COL_KBA)/nrow(mammal_COL)
mammal_PA_KBA_summary[2,11] <- nrow(mammal_COL_KBA_post2000)
mammal_PA_KBA_summary[2,12] <- nrow(mammal_COL_KBA_post2000)/nrow(mammal_COL_post2000)
mammal_PA_KBA_summary[2,13] <- nrow(mammal_COL_PAind)
mammal_PA_KBA_summary[2,14] <- nrow(mammal_COL_PAind)/nrow(mammal_COL)
mammal_PA_KBA_summary[2,15] <- nrow(mammal_COL_PAind_post2000)
mammal_PA_KBA_summary[2,16] <- nrow(mammal_COL_PAind_post2000)/nrow(mammal_COL_post2000)
mammal_PA_KBA_summary[2,17] <- PA_COL_pct
mammal_PA_KBA_summary[2,18] <- KBA_COL_pct
mammal_PA_KBA_summary[2,19] <- PAind_COL_pct

# Ecuador
# All protected areas
mammal_ECU <- terra::intersect(mammal_pts_GLANCE, ecuador)
mammal_ECU_post2000 <- subset(mammal_ECU, mammal_ECU$year >=2000)
PA_ECU <- terra::intersect(wdpa, ecuador)
PA_ECU_areasqkm <- sum(terra::expanse(aggregate(PA_ECU, dissolve=T), "km"))
PA_ECU_pct <- PA_ECU_areasqkm/terra::expanse(ecuador, "km")
mammal_ECU_PA <- terra::intersect(mammal_ECU, PA_ECU)
mammal_ECU_PA_post2000 <- subset(mammal_ECU_PA, mammal_ECU_PA$year >= 2000)

# KBAs
KBA_ECU <- terra::intersect(terra::makeValid(KBA), ecuador)
KBA_ECU_areasqkm <- sum(terra::expanse(aggregate(KBA_ECU, dissolve=T), "km"))
KBA_ECU_pct <- KBA_ECU_areasqkm/terra::expanse(ecuador, "km")
mammal_ECU_KBA <- terra::intersect(mammal_ECU, KBA_ECU)
mammal_ECU_KBA_post2000 <- subset(mammal_ECU_KBA, mammal_ECU_KBA$year >= 2000)

# Indigenous protected areas
PAind_ECU <- terra::intersect(wdpa_indig, ecuador)
PAind_ECU_areasqkm <- if (nrow(PAind_ECU) == 0) {
  0
} else {
  sum(terra::expanse(terra::aggregate(PAind_ECU, dissolve = TRUE), unit = "km"))
}

PAind_ECU_pct <- PAind_ECU_areasqkm/terra::expanse(ecuador, "km")
mammal_ECU_PAind <- terra::intersect(mammal_ECU, PAind_ECU)
mammal_ECU_PAind_post2000 <- subset(mammal_ECU_PAind, mammal_ECU_PAind$year >= 2000)

# populate country summary
mammal_PA_KBA_summary[3,1] <- 'Ecuador'
mammal_PA_KBA_summary[3,2] <- nrow(mammal_ECU)
mammal_PA_KBA_summary[3,3] <- nrow(mammal_ECU_post2000)
mammal_PA_KBA_summary[3,4] <- nrow(mammal_ECU_post2000)/nrow(mammal_ECU)
mammal_PA_KBA_summary[3,5] <- nrow(mammal_ECU_PA)
mammal_PA_KBA_summary[3,6] <- nrow(mammal_ECU_PA)/nrow(mammal_ECU)
mammal_PA_KBA_summary[3,7] <- nrow(mammal_ECU_PA_post2000)
mammal_PA_KBA_summary[3,8] <- nrow(mammal_ECU_PA_post2000)/nrow(mammal_ECU_post2000)
mammal_PA_KBA_summary[3,9] <- nrow(mammal_ECU_KBA)
mammal_PA_KBA_summary[3,10] <- nrow(mammal_ECU_KBA)/nrow(mammal_ECU)
mammal_PA_KBA_summary[3,11] <- nrow(mammal_ECU_KBA_post2000)
mammal_PA_KBA_summary[3,12] <- nrow(mammal_ECU_KBA_post2000)/nrow(mammal_ECU_post2000)
mammal_PA_KBA_summary[3,13] <- nrow(mammal_ECU_PAind)
mammal_PA_KBA_summary[3,14] <- nrow(mammal_ECU_PAind)/nrow(mammal_ECU)
mammal_PA_KBA_summary[3,15] <- nrow(mammal_ECU_PAind_post2000)
mammal_PA_KBA_summary[3,16] <- nrow(mammal_ECU_PAind_post2000)/nrow(mammal_ECU_post2000)
mammal_PA_KBA_summary[3,17] <- PA_ECU_pct
mammal_PA_KBA_summary[3,18] <- KBA_ECU_pct
mammal_PA_KBA_summary[3,19] <- PAind_ECU_pct

# Peru
# All protected areas
mammal_PER <- terra::intersect(mammal_pts_GLANCE, peru)
mammal_PER_post2000 <- subset(mammal_PER, mammal_PER$year >=2000)
PA_PER <- terra::intersect(wdpa, peru)
PA_PER_areasqkm <- sum(terra::expanse(aggregate(PA_PER, dissolve=T), "km"))
PA_PER_pct <- PA_PER_areasqkm/terra::expanse(peru, "km")
mammal_PER_PA <- terra::intersect(mammal_PER, PA_PER)
mammal_PER_PA_post2000 <- subset(mammal_PER_PA, mammal_PER_PA$year >= 2000)

# KBAs
KBA_PER <- terra::intersect(terra::makeValid(KBA), peru)
KBA_PER_areasqkm <- sum(terra::expanse(aggregate(KBA_PER, dissolve=T), "km"))
KBA_PER_pct <- KBA_PER_areasqkm/terra::expanse(peru, "km")
mammal_PER_KBA <- terra::intersect(mammal_PER, KBA_PER)
mammal_PER_KBA_post2000 <- subset(mammal_PER_KBA, mammal_PER_KBA$year >= 2000)

# Indigenous protected areas
PAind_PER <- terra::intersect(wdpa_indig, peru)
PAind_PER_areasqkm <- if (nrow(PAind_PER) == 0) {
  0
} else {
  sum(terra::expanse(terra::aggregate(PAind_PER, dissolve = TRUE), unit = "km"))
}

PAind_PER_pct <- PAind_PER_areasqkm/terra::expanse(peru, "km")
mammal_PER_PAind <- terra::intersect(mammal_PER, PAind_PER)
mammal_PER_PAind_post2000 <- subset(mammal_PER_PAind, mammal_PER_PAind$year >= 2000)

# populate country summary
mammal_PA_KBA_summary[4,1] <- 'Peru'
mammal_PA_KBA_summary[4,2] <- nrow(mammal_PER)
mammal_PA_KBA_summary[4,3] <- nrow(mammal_PER_post2000)
mammal_PA_KBA_summary[4,4] <- nrow(mammal_PER_post2000)/nrow(mammal_PER)
mammal_PA_KBA_summary[4,5] <- nrow(mammal_PER_PA)
mammal_PA_KBA_summary[4,6] <- nrow(mammal_PER_PA)/nrow(mammal_PER)
mammal_PA_KBA_summary[4,7] <- nrow(mammal_PER_PA_post2000)
mammal_PA_KBA_summary[4,8] <- nrow(mammal_PER_PA_post2000)/nrow(mammal_PER_post2000)
mammal_PA_KBA_summary[4,9] <- nrow(mammal_PER_KBA)
mammal_PA_KBA_summary[4,10] <- nrow(mammal_PER_KBA)/nrow(mammal_PER)
mammal_PA_KBA_summary[4,11] <- nrow(mammal_PER_KBA_post2000)
mammal_PA_KBA_summary[4,12] <- nrow(mammal_PER_KBA_post2000)/nrow(mammal_PER_post2000)
mammal_PA_KBA_summary[4,13] <- nrow(mammal_PER_PAind)
mammal_PA_KBA_summary[4,14] <- nrow(mammal_PER_PAind)/nrow(mammal_PER)
mammal_PA_KBA_summary[4,15] <- nrow(mammal_PER_PAind_post2000)
mammal_PA_KBA_summary[4,16] <- nrow(mammal_PER_PAind_post2000)/nrow(mammal_PER_post2000)
mammal_PA_KBA_summary[4,17] <- PA_PER_pct
mammal_PA_KBA_summary[4,18] <- KBA_PER_pct
mammal_PA_KBA_summary[4,19] <- PAind_PER_pct

#write.csv(mammal_PA_KBA_summary, "mammal_pilot_summary.csv",
#          row.names=F)

############ Amphibians ###############
# GBIF data (from GBIF.R)
amphibian_pts <- vect("amphibian_pilot_pts.shp")
#plot(countries_aoi)
#plot(amphibian_pts, add=T, col='red')

#amphibian_records_heatmap <- rast("amphibian_records_pilot.tif")
amphibian_records_heatmap <- rast("amphibian_records_pilot_10km.tif")
amphibian_records_heatmap <- ifel(is.na(amphibian_records_heatmap), 0, amphibian_records_heatmap)
amphibian_records_heatmap <- crop(amphibian_records_heatmap, countries_aoi_GLANCE, mask=T)

plot(amphibian_records_heatmap, 
     col = rev(terrain.colors(50)), 
     main = "amphibian Record Density (GBIF)")
plot(countries_aoi_GLANCE, lwd=1, add=T)

# clip to countries of interest, ensure nothing in ocean
amphibian_pts <- terra::intersect(amphibian_pts, countries_aoi)

# reproject
amphibian_pts_GLANCE <- project(amphibian_pts, "EPSG:10603")
#plot(countries_aoi_GLANCE)
#plot(amphibian_pts_GLANCE, add=T, col='red')

amphibian_pts_GLANCE_post2000 <- subset(amphibian_pts_GLANCE, amphibian_pts_GLANCE$year >=2000)

## Heatmap of records post 2000
# raster template
#r_template <- rast(countries_aoi_GLANCE, resolution=1000)
r_template <- rast(countries_aoi_GLANCE, resolution=10000) #trying coarser

amphibian_records_heatmap_post2000 <- rasterize(amphibian_pts_GLANCE_post2000, r_template, fun='count')

# Convert NA to 0 (0 = no records) and crop
amphibian_records_heatmap_post2000 <- ifel(is.na(amphibian_records_heatmap_post2000), 0, amphibian_records_heatmap_post2000)
amphibian_records_heatmap_post2000 <- crop(amphibian_records_heatmap_post2000, countries_aoi_GLANCE, mask=T)
#writeRaster(amphibian_records_heatmap_post2000, filename='amphibian_records_pilot_post2000_10km.tif',
#            overwrite=T)

plot(amphibian_records_heatmap_post2000, 
     col = rev(terrain.colors(50)), 
     main = "amphibian Record Density (GBIF), 2000 and later")
plot(countries_aoi_GLANCE, lwd=1, add=T)

### Country by country observations analysis
bolivia <- subset(countries_aoi_GLANCE, countries_aoi_GLANCE$COUNTRY=='Bolivia')
colombia <- subset(countries_aoi_GLANCE, countries_aoi_GLANCE$COUNTRY=='Colombia')
peru <- subset(countries_aoi_GLANCE, countries_aoi_GLANCE$COUNTRY=='Peru')
ecuador <- subset(countries_aoi_GLANCE, countries_aoi_GLANCE$COUNTRY=='Ecuador')

# Clip records heatmaps by country
amphibian_records_heatmap_BOL <- crop(amphibian_records_heatmap, bolivia, mask=T)
plot(amphibian_records_heatmap_BOL)

amphibian_records_heatmap_COL <- crop(amphibian_records_heatmap, colombia, mask=T)
plot(amphibian_records_heatmap_COL)

amphibian_records_heatmap_PER <- crop(amphibian_records_heatmap, peru, mask=T)
plot(amphibian_records_heatmap_PER)

amphibian_records_heatmap_ECU <- crop(amphibian_records_heatmap, ecuador, mask=T)
plot(amphibian_records_heatmap_ECU)

# Clip post 2000 records heatmaps by country
amphibian_records_heatmap_post2000_BOL <- crop(amphibian_records_heatmap_post2000, bolivia, mask=T)
plot(amphibian_records_heatmap_BOL)

amphibian_records_heatmap_post2000_COL <- crop(amphibian_records_heatmap_post2000, colombia, mask=T)
plot(amphibian_records_heatmap_COL)

amphibian_records_heatmap_post2000_PER <- crop(amphibian_records_heatmap_post2000, peru, mask=T)
plot(amphibian_records_heatmap_PER)

amphibian_records_heatmap_post2000_ECU <- crop(amphibian_records_heatmap_post2000, ecuador, mask=T)
plot(amphibian_records_heatmap_ECU)

## protected areas and KBAs
# create empty data frame to store summary data
amphibian_PA_KBA_summary <- data.frame(Country=NA,
                                       obs=NA,
                                       obs_post2000=NA,
                                       obs_post2000_pct=NA,
                                       obs_PA=NA,
                                       obs_PA_pct=NA,
                                       obs_PA_post2000=NA,
                                       obs_PA_post2000_pct=NA,
                                       obs_KBA=NA,
                                       obs_KBA_pct=NA,
                                       obs_KBA_post2000=NA,
                                       obs_KBA_post2000_pct=NA,
                                       obs_PAind=NA,
                                       obs_PAind_pct=NA,
                                       obs_PAind_post2000=NA,
                                       obs_PAind_post2000_pct=NA,
                                       PA_pct_coverage=NA,
                                       KBA_pct_coverage=NA,
                                       PAind_pct_coverage=NA)

# Bolivia
# All protected areas
amphibian_BOL <- terra::intersect(amphibian_pts_GLANCE, bolivia)
amphibian_BOL_post2000 <- subset(amphibian_BOL, amphibian_BOL$year >=2000)
PA_BOL <- terra::intersect(wdpa, bolivia)
PA_BOL_areasqkm <- sum(terra::expanse(aggregate(PA_BOL, dissolve=T), "km"))
PA_BOL_pct <- PA_BOL_areasqkm/terra::expanse(bolivia, "km")
amphibian_BOL_PA <- terra::intersect(amphibian_BOL, PA_BOL)
amphibian_BOL_PA_post2000 <- subset(amphibian_BOL_PA, amphibian_BOL_PA$year >= 2000)

# KBAs
KBA_BOL <- terra::intersect(terra::makeValid(KBA), bolivia)
KBA_BOL_areasqkm <- sum(terra::expanse(aggregate(KBA_BOL, dissolve=T), "km"))
KBA_BOL_pct <- KBA_BOL_areasqkm/terra::expanse(bolivia, "km")
amphibian_BOL_KBA <- terra::intersect(amphibian_BOL, KBA_BOL)
amphibian_BOL_KBA_post2000 <- subset(amphibian_BOL_KBA, amphibian_BOL_KBA$year >= 2000)

# Indigenous protected areas
PAind_BOL <- terra::intersect(wdpa_indig, bolivia)
PAind_BOL_areasqkm <- if (nrow(PAind_BOL) == 0) {
  0
} else {
  sum(terra::expanse(terra::aggregate(PAind_BOL, dissolve = TRUE), unit = "km"))
}

PAind_BOL_pct <- PAind_BOL_areasqkm/terra::expanse(bolivia, "km")
amphibian_BOL_PAind <- terra::intersect(amphibian_BOL, PAind_BOL)
amphibian_BOL_PAind_post2000 <- subset(amphibian_BOL_PAind, amphibian_BOL_PAind$year >= 2000)

# populate country summary
amphibian_PA_KBA_summary[1,1] <- 'Bolivia'
amphibian_PA_KBA_summary[1,2] <- nrow(amphibian_BOL)
amphibian_PA_KBA_summary[1,3] <- nrow(amphibian_BOL_post2000)
amphibian_PA_KBA_summary[1,4] <- nrow(amphibian_BOL_post2000)/nrow(amphibian_BOL)
amphibian_PA_KBA_summary[1,5] <- nrow(amphibian_BOL_PA)
amphibian_PA_KBA_summary[1,6] <- nrow(amphibian_BOL_PA)/nrow(amphibian_BOL)
amphibian_PA_KBA_summary[1,7] <- nrow(amphibian_BOL_PA_post2000)
amphibian_PA_KBA_summary[1,8] <- nrow(amphibian_BOL_PA_post2000)/nrow(amphibian_BOL_post2000)
amphibian_PA_KBA_summary[1,9] <- nrow(amphibian_BOL_KBA)
amphibian_PA_KBA_summary[1,10] <- nrow(amphibian_BOL_KBA)/nrow(amphibian_BOL)
amphibian_PA_KBA_summary[1,11] <- nrow(amphibian_BOL_KBA_post2000)
amphibian_PA_KBA_summary[1,12] <- nrow(amphibian_BOL_KBA_post2000)/nrow(amphibian_BOL_post2000)
amphibian_PA_KBA_summary[1,13] <- nrow(amphibian_BOL_PAind)
amphibian_PA_KBA_summary[1,14] <- nrow(amphibian_BOL_PAind)/nrow(amphibian_BOL)
amphibian_PA_KBA_summary[1,15] <- nrow(amphibian_BOL_PAind_post2000)
amphibian_PA_KBA_summary[1,16] <- nrow(amphibian_BOL_PAind_post2000)/nrow(amphibian_BOL_post2000)
amphibian_PA_KBA_summary[1,17] <- PA_BOL_pct
amphibian_PA_KBA_summary[1,18] <- KBA_BOL_pct
amphibian_PA_KBA_summary[1,19] <- PAind_BOL_pct

# Colombia
# All protected areas
amphibian_COL <- terra::intersect(amphibian_pts_GLANCE, colombia)
amphibian_COL_post2000 <- subset(amphibian_COL, amphibian_COL$year >=2000)
PA_COL <- terra::intersect(wdpa, colombia)
PA_COL_areasqkm <- sum(terra::expanse(aggregate(PA_COL, dissolve=T), "km"))
PA_COL_pct <- PA_COL_areasqkm/terra::expanse(colombia, "km")
amphibian_COL_PA <- terra::intersect(amphibian_COL, PA_COL)
amphibian_COL_PA_post2000 <- subset(amphibian_COL_PA, amphibian_COL_PA$year >= 2000)

# KBAs
KBA_COL <- terra::intersect(terra::makeValid(KBA), colombia)
KBA_COL_areasqkm <- sum(terra::expanse(aggregate(KBA_COL, dissolve=T), "km"))
KBA_COL_pct <- KBA_COL_areasqkm/terra::expanse(colombia, "km")
amphibian_COL_KBA <- terra::intersect(amphibian_COL, KBA_COL)
amphibian_COL_KBA_post2000 <- subset(amphibian_COL_KBA, amphibian_COL_KBA$year >= 2000)

# Indigenous protected areas
PAind_COL <- terra::intersect(wdpa_indig, colombia)
PAind_COL_areasqkm <- if (nrow(PAind_COL) == 0) {
  0
} else {
  sum(terra::expanse(terra::aggregate(PAind_COL, dissolve = TRUE), unit = "km"))
}

PAind_COL_pct <- PAind_COL_areasqkm/terra::expanse(colombia, "km")
amphibian_COL_PAind <- terra::intersect(amphibian_COL, PAind_COL)
amphibian_COL_PAind_post2000 <- subset(amphibian_COL_PAind, amphibian_COL_PAind$year >= 2000)

# populate country summary
amphibian_PA_KBA_summary[2,1] <- 'Colombia'
amphibian_PA_KBA_summary[2,2] <- nrow(amphibian_COL)
amphibian_PA_KBA_summary[2,3] <- nrow(amphibian_COL_post2000)
amphibian_PA_KBA_summary[2,4] <- nrow(amphibian_COL_post2000)/nrow(amphibian_COL)
amphibian_PA_KBA_summary[2,5] <- nrow(amphibian_COL_PA)
amphibian_PA_KBA_summary[2,6] <- nrow(amphibian_COL_PA)/nrow(amphibian_COL)
amphibian_PA_KBA_summary[2,7] <- nrow(amphibian_COL_PA_post2000)
amphibian_PA_KBA_summary[2,8] <- nrow(amphibian_COL_PA_post2000)/nrow(amphibian_COL_post2000)
amphibian_PA_KBA_summary[2,9] <- nrow(amphibian_COL_KBA)
amphibian_PA_KBA_summary[2,10] <- nrow(amphibian_COL_KBA)/nrow(amphibian_COL)
amphibian_PA_KBA_summary[2,11] <- nrow(amphibian_COL_KBA_post2000)
amphibian_PA_KBA_summary[2,12] <- nrow(amphibian_COL_KBA_post2000)/nrow(amphibian_COL_post2000)
amphibian_PA_KBA_summary[2,13] <- nrow(amphibian_COL_PAind)
amphibian_PA_KBA_summary[2,14] <- nrow(amphibian_COL_PAind)/nrow(amphibian_COL)
amphibian_PA_KBA_summary[2,15] <- nrow(amphibian_COL_PAind_post2000)
amphibian_PA_KBA_summary[2,16] <- nrow(amphibian_COL_PAind_post2000)/nrow(amphibian_COL_post2000)
amphibian_PA_KBA_summary[2,17] <- PA_COL_pct
amphibian_PA_KBA_summary[2,18] <- KBA_COL_pct
amphibian_PA_KBA_summary[2,19] <- PAind_COL_pct

# Ecuador
# All protected areas
amphibian_ECU <- terra::intersect(amphibian_pts_GLANCE, ecuador)
amphibian_ECU_post2000 <- subset(amphibian_ECU, amphibian_ECU$year >=2000)
PA_ECU <- terra::intersect(wdpa, ecuador)
PA_ECU_areasqkm <- sum(terra::expanse(aggregate(PA_ECU, dissolve=T), "km"))
PA_ECU_pct <- PA_ECU_areasqkm/terra::expanse(ecuador, "km")
amphibian_ECU_PA <- terra::intersect(amphibian_ECU, PA_ECU)
amphibian_ECU_PA_post2000 <- subset(amphibian_ECU_PA, amphibian_ECU_PA$year >= 2000)

# KBAs
KBA_ECU <- terra::intersect(terra::makeValid(KBA), ecuador)
KBA_ECU_areasqkm <- sum(terra::expanse(aggregate(KBA_ECU, dissolve=T), "km"))
KBA_ECU_pct <- KBA_ECU_areasqkm/terra::expanse(ecuador, "km")
amphibian_ECU_KBA <- terra::intersect(amphibian_ECU, KBA_ECU)
amphibian_ECU_KBA_post2000 <- subset(amphibian_ECU_KBA, amphibian_ECU_KBA$year >= 2000)

# Indigenous protected areas
PAind_ECU <- terra::intersect(wdpa_indig, ecuador)
PAind_ECU_areasqkm <- if (nrow(PAind_ECU) == 0) {
  0
} else {
  sum(terra::expanse(terra::aggregate(PAind_ECU, dissolve = TRUE), unit = "km"))
}

PAind_ECU_pct <- PAind_ECU_areasqkm/terra::expanse(ecuador, "km")
amphibian_ECU_PAind <- terra::intersect(amphibian_ECU, PAind_ECU)
amphibian_ECU_PAind_post2000 <- subset(amphibian_ECU_PAind, amphibian_ECU_PAind$year >= 2000)

# populate country summary
amphibian_PA_KBA_summary[3,1] <- 'Ecuador'
amphibian_PA_KBA_summary[3,2] <- nrow(amphibian_ECU)
amphibian_PA_KBA_summary[3,3] <- nrow(amphibian_ECU_post2000)
amphibian_PA_KBA_summary[3,4] <- nrow(amphibian_ECU_post2000)/nrow(amphibian_ECU)
amphibian_PA_KBA_summary[3,5] <- nrow(amphibian_ECU_PA)
amphibian_PA_KBA_summary[3,6] <- nrow(amphibian_ECU_PA)/nrow(amphibian_ECU)
amphibian_PA_KBA_summary[3,7] <- nrow(amphibian_ECU_PA_post2000)
amphibian_PA_KBA_summary[3,8] <- nrow(amphibian_ECU_PA_post2000)/nrow(amphibian_ECU_post2000)
amphibian_PA_KBA_summary[3,9] <- nrow(amphibian_ECU_KBA)
amphibian_PA_KBA_summary[3,10] <- nrow(amphibian_ECU_KBA)/nrow(amphibian_ECU)
amphibian_PA_KBA_summary[3,11] <- nrow(amphibian_ECU_KBA_post2000)
amphibian_PA_KBA_summary[3,12] <- nrow(amphibian_ECU_KBA_post2000)/nrow(amphibian_ECU_post2000)
amphibian_PA_KBA_summary[3,13] <- nrow(amphibian_ECU_PAind)
amphibian_PA_KBA_summary[3,14] <- nrow(amphibian_ECU_PAind)/nrow(amphibian_ECU)
amphibian_PA_KBA_summary[3,15] <- nrow(amphibian_ECU_PAind_post2000)
amphibian_PA_KBA_summary[3,16] <- nrow(amphibian_ECU_PAind_post2000)/nrow(amphibian_ECU_post2000)
amphibian_PA_KBA_summary[3,17] <- PA_ECU_pct
amphibian_PA_KBA_summary[3,18] <- KBA_ECU_pct
amphibian_PA_KBA_summary[3,19] <- PAind_ECU_pct

# Peru
# All protected areas
amphibian_PER <- terra::intersect(amphibian_pts_GLANCE, peru)
amphibian_PER_post2000 <- subset(amphibian_PER, amphibian_PER$year >=2000)
PA_PER <- terra::intersect(wdpa, peru)
PA_PER_areasqkm <- sum(terra::expanse(aggregate(PA_PER, dissolve=T), "km"))
PA_PER_pct <- PA_PER_areasqkm/terra::expanse(peru, "km")
amphibian_PER_PA <- terra::intersect(amphibian_PER, PA_PER)
amphibian_PER_PA_post2000 <- subset(amphibian_PER_PA, amphibian_PER_PA$year >= 2000)

# KBAs
KBA_PER <- terra::intersect(terra::makeValid(KBA), peru)
KBA_PER_areasqkm <- sum(terra::expanse(aggregate(KBA_PER, dissolve=T), "km"))
KBA_PER_pct <- KBA_PER_areasqkm/terra::expanse(peru, "km")
amphibian_PER_KBA <- terra::intersect(amphibian_PER, KBA_PER)
amphibian_PER_KBA_post2000 <- subset(amphibian_PER_KBA, amphibian_PER_KBA$year >= 2000)

# Indigenous protected areas
PAind_PER <- terra::intersect(wdpa_indig, peru)
PAind_PER_areasqkm <- if (nrow(PAind_PER) == 0) {
  0
} else {
  sum(terra::expanse(terra::aggregate(PAind_PER, dissolve = TRUE), unit = "km"))
}

PAind_PER_pct <- PAind_PER_areasqkm/terra::expanse(peru, "km")
amphibian_PER_PAind <- terra::intersect(amphibian_PER, PAind_PER)
amphibian_PER_PAind_post2000 <- subset(amphibian_PER_PAind, amphibian_PER_PAind$year >= 2000)

# populate country summary
amphibian_PA_KBA_summary[4,1] <- 'Peru'
amphibian_PA_KBA_summary[4,2] <- nrow(amphibian_PER)
amphibian_PA_KBA_summary[4,3] <- nrow(amphibian_PER_post2000)
amphibian_PA_KBA_summary[4,4] <- nrow(amphibian_PER_post2000)/nrow(amphibian_PER)
amphibian_PA_KBA_summary[4,5] <- nrow(amphibian_PER_PA)
amphibian_PA_KBA_summary[4,6] <- nrow(amphibian_PER_PA)/nrow(amphibian_PER)
amphibian_PA_KBA_summary[4,7] <- nrow(amphibian_PER_PA_post2000)
amphibian_PA_KBA_summary[4,8] <- nrow(amphibian_PER_PA_post2000)/nrow(amphibian_PER_post2000)
amphibian_PA_KBA_summary[4,9] <- nrow(amphibian_PER_KBA)
amphibian_PA_KBA_summary[4,10] <- nrow(amphibian_PER_KBA)/nrow(amphibian_PER)
amphibian_PA_KBA_summary[4,11] <- nrow(amphibian_PER_KBA_post2000)
amphibian_PA_KBA_summary[4,12] <- nrow(amphibian_PER_KBA_post2000)/nrow(amphibian_PER_post2000)
amphibian_PA_KBA_summary[4,13] <- nrow(amphibian_PER_PAind)
amphibian_PA_KBA_summary[4,14] <- nrow(amphibian_PER_PAind)/nrow(amphibian_PER)
amphibian_PA_KBA_summary[4,15] <- nrow(amphibian_PER_PAind_post2000)
amphibian_PA_KBA_summary[4,16] <- nrow(amphibian_PER_PAind_post2000)/nrow(amphibian_PER_post2000)
amphibian_PA_KBA_summary[4,17] <- PA_PER_pct
amphibian_PA_KBA_summary[4,18] <- KBA_PER_pct
amphibian_PA_KBA_summary[4,19] <- PAind_PER_pct

#write.csv(amphibian_PA_KBA_summary, "amphibian_pilot_summary.csv",
#          row.names=F)

############ Insects ###############
# GBIF data (from GBIF.R)
insect_pts <- vect("insects_pilot_pts.shp")
#plot(countries_aoi)
#plot(insect_pts, add=T, col='red')

insect_records_heatmap <- rast("insect_records_pilot.tif")
insect_records_heatmap <- ifel(is.na(insect_records_heatmap), 0, insect_records_heatmap)
insect_records_heatmap <- crop(insect_records_heatmap, countries_aoi_GLANCE, mask=T)

plot(insect_records_heatmap, 
     col = rev(terrain.colors(50)), 
     main = "insect Record Density (GBIF)")
plot(countries_aoi_GLANCE, lwd=1, add=T)

# clip to countries of interest, ensure nothing in ocean
insect_pts <- terra::intersect(insect_pts, countries_aoi)

# reproject
insect_pts_GLANCE <- project(insect_pts, "EPSG:10603")
#plot(countries_aoi_GLANCE)
#plot(insect_pts_GLANCE, add=T, col='red')

insect_pts_GLANCE_post2000 <- subset(insect_pts_GLANCE, insect_pts_GLANCE$year >=2000)

## Heatmap of records post 2000
# raster template
r_template <- rast(countries_aoi_GLANCE, resolution=1000)

insect_records_heatmap_post2000 <- rasterize(insect_pts_GLANCE_post2000, r_template, fun='count')

# Convert NA to 0 (0 = no records) and crop
insect_records_heatmap_post2000 <- ifel(is.na(insect_records_heatmap_post2000), 0, insect_records_heatmap_post2000)
insect_records_heatmap_post2000 <- crop(insect_records_heatmap_post2000, countries_aoi_GLANCE, mask=T)
#writeRaster(insect_records_heatmap_post2000, filename='insect_records_pilot_post2000.tif',
#            overwrite=T)

plot(insect_records_heatmap_post2000, 
     col = rev(terrain.colors(50)), 
     main = "insect Record Density (GBIF), 2000 and later")
plot(countries_aoi_GLANCE, lwd=1, add=T)

### Country by country observations analysis
bolivia <- subset(countries_aoi_GLANCE, countries_aoi_GLANCE$COUNTRY=='Bolivia')
colombia <- subset(countries_aoi_GLANCE, countries_aoi_GLANCE$COUNTRY=='Colombia')
peru <- subset(countries_aoi_GLANCE, countries_aoi_GLANCE$COUNTRY=='Peru')
ecuador <- subset(countries_aoi_GLANCE, countries_aoi_GLANCE$COUNTRY=='Ecuador')

# Clip records heatmaps by country
insect_records_heatmap_BOL <- crop(insect_records_heatmap, bolivia, mask=T)
plot(insect_records_heatmap_BOL)

insect_records_heatmap_COL <- crop(insect_records_heatmap, colombia, mask=T)
plot(insect_records_heatmap_COL)

insect_records_heatmap_PER <- crop(insect_records_heatmap, peru, mask=T)
plot(insect_records_heatmap_PER)

insect_records_heatmap_ECU <- crop(insect_records_heatmap, ecuador, mask=T)
plot(insect_records_heatmap_ECU)

# Clip post 2000 records heatmaps by country
insect_records_heatmap_post2000_BOL <- crop(insect_records_heatmap_post2000, bolivia, mask=T)
plot(insect_records_heatmap_BOL)

insect_records_heatmap_post2000_COL <- crop(insect_records_heatmap_post2000, colombia, mask=T)
plot(insect_records_heatmap_COL)

insect_records_heatmap_post2000_PER <- crop(insect_records_heatmap_post2000, peru, mask=T)
plot(insect_records_heatmap_PER)

insect_records_heatmap_post2000_ECU <- crop(insect_records_heatmap_post2000, ecuador, mask=T)
plot(insect_records_heatmap_ECU)

## protected areas and KBAs
# create empty data frame to store summary data
insect_PA_KBA_summary <- data.frame(Country=NA,
                                    obs=NA,
                                    obs_post2000=NA,
                                    obs_post2000_pct=NA,
                                    obs_PA=NA,
                                    obs_PA_pct=NA,
                                    obs_PA_post2000=NA,
                                    obs_PA_post2000_pct=NA,
                                    obs_KBA=NA,
                                    obs_KBA_pct=NA,
                                    obs_KBA_post2000=NA,
                                    obs_KBA_post2000_pct=NA,
                                    obs_PAind=NA,
                                    obs_PAind_pct=NA,
                                    obs_PAind_post2000=NA,
                                    obs_PAind_post2000_pct=NA,
                                    PA_pct_coverage=NA,
                                    KBA_pct_coverage=NA,
                                    PAind_pct_coverage=NA)

# Bolivia
# All protected areas
insect_BOL <- terra::intersect(insect_pts_GLANCE, bolivia)
insect_BOL_post2000 <- subset(insect_BOL, insect_BOL$year >=2000)
PA_BOL <- terra::intersect(wdpa, bolivia)
PA_BOL_areasqkm <- sum(terra::expanse(aggregate(PA_BOL, dissolve=T), "km"))
PA_BOL_pct <- PA_BOL_areasqkm/terra::expanse(bolivia, "km")
insect_BOL_PA <- terra::intersect(insect_BOL, PA_BOL)
insect_BOL_PA_post2000 <- subset(insect_BOL_PA, insect_BOL_PA$year >= 2000)

# KBAs
KBA_BOL <- terra::intersect(terra::makeValid(KBA), bolivia)
KBA_BOL_areasqkm <- sum(terra::expanse(aggregate(KBA_BOL, dissolve=T), "km"))
KBA_BOL_pct <- KBA_BOL_areasqkm/terra::expanse(bolivia, "km")
insect_BOL_KBA <- terra::intersect(insect_BOL, KBA_BOL)
insect_BOL_KBA_post2000 <- subset(insect_BOL_KBA, insect_BOL_KBA$year >= 2000)

# Indigenous protected areas
PAind_BOL <- terra::intersect(wdpa_indig, bolivia)
PAind_BOL_areasqkm <- if (nrow(PAind_BOL) == 0) {
  0
} else {
  sum(terra::expanse(terra::aggregate(PAind_BOL, dissolve = TRUE), unit = "km"))
}

PAind_BOL_pct <- PAind_BOL_areasqkm/terra::expanse(bolivia, "km")
insect_BOL_PAind <- terra::intersect(insect_BOL, PAind_BOL)
insect_BOL_PAind_post2000 <- subset(insect_BOL_PAind, insect_BOL_PAind$year >= 2000)

# populate country summary
insect_PA_KBA_summary[1,1] <- 'Bolivia'
insect_PA_KBA_summary[1,2] <- nrow(insect_BOL)
insect_PA_KBA_summary[1,3] <- nrow(insect_BOL_post2000)
insect_PA_KBA_summary[1,4] <- nrow(insect_BOL_post2000)/nrow(insect_BOL)
insect_PA_KBA_summary[1,5] <- nrow(insect_BOL_PA)
insect_PA_KBA_summary[1,6] <- nrow(insect_BOL_PA)/nrow(insect_BOL)
insect_PA_KBA_summary[1,7] <- nrow(insect_BOL_PA_post2000)
insect_PA_KBA_summary[1,8] <- nrow(insect_BOL_PA_post2000)/nrow(insect_BOL_post2000)
insect_PA_KBA_summary[1,9] <- nrow(insect_BOL_KBA)
insect_PA_KBA_summary[1,10] <- nrow(insect_BOL_KBA)/nrow(insect_BOL)
insect_PA_KBA_summary[1,11] <- nrow(insect_BOL_KBA_post2000)
insect_PA_KBA_summary[1,12] <- nrow(insect_BOL_KBA_post2000)/nrow(insect_BOL_post2000)
insect_PA_KBA_summary[1,13] <- nrow(insect_BOL_PAind)
insect_PA_KBA_summary[1,14] <- nrow(insect_BOL_PAind)/nrow(insect_BOL)
insect_PA_KBA_summary[1,15] <- nrow(insect_BOL_PAind_post2000)
insect_PA_KBA_summary[1,16] <- nrow(insect_BOL_PAind_post2000)/nrow(insect_BOL_post2000)
insect_PA_KBA_summary[1,17] <- PA_BOL_pct
insect_PA_KBA_summary[1,18] <- KBA_BOL_pct
insect_PA_KBA_summary[1,19] <- PAind_BOL_pct

# Colombia
# All protected areas
insect_COL <- terra::intersect(insect_pts_GLANCE, colombia)
insect_COL_post2000 <- subset(insect_COL, insect_COL$year >=2000)
PA_COL <- terra::intersect(wdpa, colombia)
PA_COL_areasqkm <- sum(terra::expanse(aggregate(PA_COL, dissolve=T), "km"))
PA_COL_pct <- PA_COL_areasqkm/terra::expanse(colombia, "km")
insect_COL_PA <- terra::intersect(insect_COL, PA_COL)
insect_COL_PA_post2000 <- subset(insect_COL_PA, insect_COL_PA$year >= 2000)

# KBAs
KBA_COL <- terra::intersect(terra::makeValid(KBA), colombia)
KBA_COL_areasqkm <- sum(terra::expanse(aggregate(KBA_COL, dissolve=T), "km"))
KBA_COL_pct <- KBA_COL_areasqkm/terra::expanse(colombia, "km")
insect_COL_KBA <- terra::intersect(insect_COL, KBA_COL)
insect_COL_KBA_post2000 <- subset(insect_COL_KBA, insect_COL_KBA$year >= 2000)

# Indigenous protected areas
PAind_COL <- terra::intersect(wdpa_indig, colombia)
PAind_COL_areasqkm <- if (nrow(PAind_COL) == 0) {
  0
} else {
  sum(terra::expanse(terra::aggregate(PAind_COL, dissolve = TRUE), unit = "km"))
}

PAind_COL_pct <- PAind_COL_areasqkm/terra::expanse(colombia, "km")
insect_COL_PAind <- terra::intersect(insect_COL, PAind_COL)
insect_COL_PAind_post2000 <- subset(insect_COL_PAind, insect_COL_PAind$year >= 2000)

# populate country summary
insect_PA_KBA_summary[2,1] <- 'Colombia'
insect_PA_KBA_summary[2,2] <- nrow(insect_COL)
insect_PA_KBA_summary[2,3] <- nrow(insect_COL_post2000)
insect_PA_KBA_summary[2,4] <- nrow(insect_COL_post2000)/nrow(insect_COL)
insect_PA_KBA_summary[2,5] <- nrow(insect_COL_PA)
insect_PA_KBA_summary[2,6] <- nrow(insect_COL_PA)/nrow(insect_COL)
insect_PA_KBA_summary[2,7] <- nrow(insect_COL_PA_post2000)
insect_PA_KBA_summary[2,8] <- nrow(insect_COL_PA_post2000)/nrow(insect_COL_post2000)
insect_PA_KBA_summary[2,9] <- nrow(insect_COL_KBA)
insect_PA_KBA_summary[2,10] <- nrow(insect_COL_KBA)/nrow(insect_COL)
insect_PA_KBA_summary[2,11] <- nrow(insect_COL_KBA_post2000)
insect_PA_KBA_summary[2,12] <- nrow(insect_COL_KBA_post2000)/nrow(insect_COL_post2000)
insect_PA_KBA_summary[2,13] <- nrow(insect_COL_PAind)
insect_PA_KBA_summary[2,14] <- nrow(insect_COL_PAind)/nrow(insect_COL)
insect_PA_KBA_summary[2,15] <- nrow(insect_COL_PAind_post2000)
insect_PA_KBA_summary[2,16] <- nrow(insect_COL_PAind_post2000)/nrow(insect_COL_post2000)
insect_PA_KBA_summary[2,17] <- PA_COL_pct
insect_PA_KBA_summary[2,18] <- KBA_COL_pct
insect_PA_KBA_summary[2,19] <- PAind_COL_pct

# Ecuador
# All protected areas
insect_ECU <- terra::intersect(insect_pts_GLANCE, ecuador)
insect_ECU_post2000 <- subset(insect_ECU, insect_ECU$year >=2000)
PA_ECU <- terra::intersect(wdpa, ecuador)
PA_ECU_areasqkm <- sum(terra::expanse(aggregate(PA_ECU, dissolve=T), "km"))
PA_ECU_pct <- PA_ECU_areasqkm/terra::expanse(ecuador, "km")
insect_ECU_PA <- terra::intersect(insect_ECU, PA_ECU)
insect_ECU_PA_post2000 <- subset(insect_ECU_PA, insect_ECU_PA$year >= 2000)

# KBAs
KBA_ECU <- terra::intersect(terra::makeValid(KBA), ecuador)
KBA_ECU_areasqkm <- sum(terra::expanse(aggregate(KBA_ECU, dissolve=T), "km"))
KBA_ECU_pct <- KBA_ECU_areasqkm/terra::expanse(ecuador, "km")
insect_ECU_KBA <- terra::intersect(insect_ECU, KBA_ECU)
insect_ECU_KBA_post2000 <- subset(insect_ECU_KBA, insect_ECU_KBA$year >= 2000)

# Indigenous protected areas
PAind_ECU <- terra::intersect(wdpa_indig, ecuador)
PAind_ECU_areasqkm <- if (nrow(PAind_ECU) == 0) {
  0
} else {
  sum(terra::expanse(terra::aggregate(PAind_ECU, dissolve = TRUE), unit = "km"))
}

PAind_ECU_pct <- PAind_ECU_areasqkm/terra::expanse(ecuador, "km")
insect_ECU_PAind <- terra::intersect(insect_ECU, PAind_ECU)
insect_ECU_PAind_post2000 <- subset(insect_ECU_PAind, insect_ECU_PAind$year >= 2000)

# populate country summary
insect_PA_KBA_summary[3,1] <- 'Ecuador'
insect_PA_KBA_summary[3,2] <- nrow(insect_ECU)
insect_PA_KBA_summary[3,3] <- nrow(insect_ECU_post2000)
insect_PA_KBA_summary[3,4] <- nrow(insect_ECU_post2000)/nrow(insect_ECU)
insect_PA_KBA_summary[3,5] <- nrow(insect_ECU_PA)
insect_PA_KBA_summary[3,6] <- nrow(insect_ECU_PA)/nrow(insect_ECU)
insect_PA_KBA_summary[3,7] <- nrow(insect_ECU_PA_post2000)
insect_PA_KBA_summary[3,8] <- nrow(insect_ECU_PA_post2000)/nrow(insect_ECU_post2000)
insect_PA_KBA_summary[3,9] <- nrow(insect_ECU_KBA)
insect_PA_KBA_summary[3,10] <- nrow(insect_ECU_KBA)/nrow(insect_ECU)
insect_PA_KBA_summary[3,11] <- nrow(insect_ECU_KBA_post2000)
insect_PA_KBA_summary[3,12] <- nrow(insect_ECU_KBA_post2000)/nrow(insect_ECU_post2000)
insect_PA_KBA_summary[3,13] <- nrow(insect_ECU_PAind)
insect_PA_KBA_summary[3,14] <- nrow(insect_ECU_PAind)/nrow(insect_ECU)
insect_PA_KBA_summary[3,15] <- nrow(insect_ECU_PAind_post2000)
insect_PA_KBA_summary[3,16] <- nrow(insect_ECU_PAind_post2000)/nrow(insect_ECU_post2000)
insect_PA_KBA_summary[3,17] <- PA_ECU_pct
insect_PA_KBA_summary[3,18] <- KBA_ECU_pct
insect_PA_KBA_summary[3,19] <- PAind_ECU_pct

# Peru
# All protected areas
insect_PER <- terra::intersect(insect_pts_GLANCE, peru)
insect_PER_post2000 <- subset(insect_PER, insect_PER$year >=2000)
PA_PER <- terra::intersect(wdpa, peru)
PA_PER_areasqkm <- sum(terra::expanse(aggregate(PA_PER, dissolve=T), "km"))
PA_PER_pct <- PA_PER_areasqkm/terra::expanse(peru, "km")
insect_PER_PA <- terra::intersect(insect_PER, PA_PER)
insect_PER_PA_post2000 <- subset(insect_PER_PA, insect_PER_PA$year >= 2000)

# KBAs
KBA_PER <- terra::intersect(terra::makeValid(KBA), peru)
KBA_PER_areasqkm <- sum(terra::expanse(aggregate(KBA_PER, dissolve=T), "km"))
KBA_PER_pct <- KBA_PER_areasqkm/terra::expanse(peru, "km")
insect_PER_KBA <- terra::intersect(insect_PER, KBA_PER)
insect_PER_KBA_post2000 <- subset(insect_PER_KBA, insect_PER_KBA$year >= 2000)

# Indigenous protected areas
PAind_PER <- terra::intersect(wdpa_indig, peru)
PAind_PER_areasqkm <- if (nrow(PAind_PER) == 0) {
  0
} else {
  sum(terra::expanse(terra::aggregate(PAind_PER, dissolve = TRUE), unit = "km"))
}

PAind_PER_pct <- PAind_PER_areasqkm/terra::expanse(peru, "km")
insect_PER_PAind <- terra::intersect(insect_PER, PAind_PER)
insect_PER_PAind_post2000 <- subset(insect_PER_PAind, insect_PER_PAind$year >= 2000)

# populate country summary
insect_PA_KBA_summary[4,1] <- 'Peru'
insect_PA_KBA_summary[4,2] <- nrow(insect_PER)
insect_PA_KBA_summary[4,3] <- nrow(insect_PER_post2000)
insect_PA_KBA_summary[4,4] <- nrow(insect_PER_post2000)/nrow(insect_PER)
insect_PA_KBA_summary[4,5] <- nrow(insect_PER_PA)
insect_PA_KBA_summary[4,6] <- nrow(insect_PER_PA)/nrow(insect_PER)
insect_PA_KBA_summary[4,7] <- nrow(insect_PER_PA_post2000)
insect_PA_KBA_summary[4,8] <- nrow(insect_PER_PA_post2000)/nrow(insect_PER_post2000)
insect_PA_KBA_summary[4,9] <- nrow(insect_PER_KBA)
insect_PA_KBA_summary[4,10] <- nrow(insect_PER_KBA)/nrow(insect_PER)
insect_PA_KBA_summary[4,11] <- nrow(insect_PER_KBA_post2000)
insect_PA_KBA_summary[4,12] <- nrow(insect_PER_KBA_post2000)/nrow(insect_PER_post2000)
insect_PA_KBA_summary[4,13] <- nrow(insect_PER_PAind)
insect_PA_KBA_summary[4,14] <- nrow(insect_PER_PAind)/nrow(insect_PER)
insect_PA_KBA_summary[4,15] <- nrow(insect_PER_PAind_post2000)
insect_PA_KBA_summary[4,16] <- nrow(insect_PER_PAind_post2000)/nrow(insect_PER_post2000)
insect_PA_KBA_summary[4,17] <- PA_PER_pct
insect_PA_KBA_summary[4,18] <- KBA_PER_pct
insect_PA_KBA_summary[4,19] <- PAind_PER_pct

#write.csv(insect_PA_KBA_summary, "insect_pilot_summary.csv",
#          row.names=F)

#### Reptiles ####
# GBIF data (from GBIF.R)
reptile_pts <- vect("reptile_pilot_pts.shp")

reptile_records_heatmap <- rast("reptile_records_pilot_10km.tif")
reptile_records_heatmap <- ifel(is.na(reptile_records_heatmap), 0, reptile_records_heatmap)
reptile_records_heatmap <- crop(reptile_records_heatmap, countries_aoi_GLANCE, mask=T)

plot(reptile_records_heatmap, 
     col = rev(terrain.colors(50)), 
     main = "reptile Record Density (GBIF)")
plot(countries_aoi_GLANCE, lwd=1, add=T)

# clip to countries of interest, ensure nothing in ocean
reptile_pts <- terra::intersect(reptile_pts, countries_aoi)

# reproject
reptile_pts_GLANCE <- project(reptile_pts, "EPSG:10603")
#plot(countries_aoi_GLANCE)
#plot(reptile_pts_GLANCE, add=T, col='red')

reptile_pts_GLANCE_post2000 <- subset(reptile_pts_GLANCE, reptile_pts_GLANCE$year >=2000)

## Heatmap of records post 2000
# raster template
#r_template <- rast(countries_aoi_GLANCE, resolution=1000)
r_template <- rast(countries_aoi_GLANCE, resolution=10000)

reptile_records_heatmap_post2000 <- rasterize(reptile_pts_GLANCE_post2000, r_template, fun='count')

# Convert NA to 0 (0 = no records) and crop
reptile_records_heatmap_post2000 <- ifel(is.na(reptile_records_heatmap_post2000), 0, reptile_records_heatmap_post2000)
reptile_records_heatmap_post2000 <- crop(reptile_records_heatmap_post2000, countries_aoi_GLANCE, mask=T)
#writeRaster(reptile_records_heatmap_post2000, filename='reptile_records_pilot_post2000_10km.tif',
#            overwrite=T)

plot(reptile_records_heatmap_post2000, 
     col = rev(terrain.colors(50)), 
     main = "reptile Record Density (GBIF), 2000 and later")
plot(countries_aoi_GLANCE, lwd=1, add=T)

### Country by country observations analysis
bolivia <- subset(countries_aoi_GLANCE, countries_aoi_GLANCE$COUNTRY=='Bolivia')
colombia <- subset(countries_aoi_GLANCE, countries_aoi_GLANCE$COUNTRY=='Colombia')
peru <- subset(countries_aoi_GLANCE, countries_aoi_GLANCE$COUNTRY=='Peru')
ecuador <- subset(countries_aoi_GLANCE, countries_aoi_GLANCE$COUNTRY=='Ecuador')

# Clip records heatmaps by country
reptile_records_heatmap_BOL <- crop(reptile_records_heatmap, bolivia, mask=T)
plot(reptile_records_heatmap_BOL)

reptile_records_heatmap_COL <- crop(reptile_records_heatmap, colombia, mask=T)
plot(reptile_records_heatmap_COL)

reptile_records_heatmap_PER <- crop(reptile_records_heatmap, peru, mask=T)
plot(reptile_records_heatmap_PER)

reptile_records_heatmap_ECU <- crop(reptile_records_heatmap, ecuador, mask=T)
plot(reptile_records_heatmap_ECU)

# Clip post 2000 records heatmaps by country
reptile_records_heatmap_post2000_BOL <- crop(reptile_records_heatmap_post2000, bolivia, mask=T)
plot(reptile_records_heatmap_BOL)

reptile_records_heatmap_post2000_COL <- crop(reptile_records_heatmap_post2000, colombia, mask=T)
plot(reptile_records_heatmap_COL)

reptile_records_heatmap_post2000_PER <- crop(reptile_records_heatmap_post2000, peru, mask=T)
plot(reptile_records_heatmap_PER)

reptile_records_heatmap_post2000_ECU <- crop(reptile_records_heatmap_post2000, ecuador, mask=T)
plot(reptile_records_heatmap_ECU)

## protected areas and KBAs
# create empty data frame to store summary data
reptile_PA_KBA_summary <- data.frame(Country=NA,
                                     obs=NA,
                                     obs_post2000=NA,
                                     obs_post2000_pct=NA,
                                     obs_PA=NA,
                                     obs_PA_pct=NA,
                                     obs_PA_post2000=NA,
                                     obs_PA_post2000_pct=NA,
                                     obs_KBA=NA,
                                     obs_KBA_pct=NA,
                                     obs_KBA_post2000=NA,
                                     obs_KBA_post2000_pct=NA,
                                     obs_PAind=NA,
                                     obs_PAind_pct=NA,
                                     obs_PAind_post2000=NA,
                                     obs_PAind_post2000_pct=NA,
                                     PA_pct_coverage=NA,
                                     KBA_pct_coverage=NA,
                                     PAind_pct_coverage=NA)

# Bolivia
# All protected areas
reptile_BOL <- terra::intersect(reptile_pts_GLANCE, bolivia)
reptile_BOL_post2000 <- subset(reptile_BOL, reptile_BOL$year >=2000)
PA_BOL <- terra::intersect(wdpa, bolivia)
PA_BOL_areasqkm <- sum(terra::expanse(aggregate(PA_BOL, dissolve=T), "km"))
PA_BOL_pct <- PA_BOL_areasqkm/terra::expanse(bolivia, "km")
reptile_BOL_PA <- terra::intersect(reptile_BOL, PA_BOL)
reptile_BOL_PA_post2000 <- subset(reptile_BOL_PA, reptile_BOL_PA$year >= 2000)

# KBAs
KBA_BOL <- terra::intersect(terra::makeValid(KBA), bolivia)
KBA_BOL_areasqkm <- sum(terra::expanse(aggregate(KBA_BOL, dissolve=T), "km"))
KBA_BOL_pct <- KBA_BOL_areasqkm/terra::expanse(bolivia, "km")
reptile_BOL_KBA <- terra::intersect(reptile_BOL, KBA_BOL)
reptile_BOL_KBA_post2000 <- subset(reptile_BOL_KBA, reptile_BOL_KBA$year >= 2000)

# Indigenous protected areas
PAind_BOL <- terra::intersect(wdpa_indig, bolivia)
#PAind_BOL_areasqkm <- if (nrow(PAind_BOL) == 0) {
#  NA_real_
#} else {
#  sum(terra::expanse(terra::aggregate(PAind_BOL, dissolve = T), unit = "km"))
#}
PAind_BOL_areasqkm <- if (nrow(PAind_BOL) == 0) {
  0
} else {
  sum(terra::expanse(terra::aggregate(PAind_BOL, dissolve = TRUE), unit = "km"))
}

PAind_BOL_pct <- PAind_BOL_areasqkm/terra::expanse(bolivia, "km")
reptile_BOL_PAind <- terra::intersect(reptile_BOL, PAind_BOL)
reptile_BOL_PAind_post2000 <- subset(reptile_BOL_PAind, reptile_BOL_PAind$year >= 2000)

# populate country summary
reptile_PA_KBA_summary[1,1] <- 'Bolivia'
reptile_PA_KBA_summary[1,2] <- nrow(reptile_BOL)
reptile_PA_KBA_summary[1,3] <- nrow(reptile_BOL_post2000)
reptile_PA_KBA_summary[1,4] <- nrow(reptile_BOL_post2000)/nrow(reptile_BOL)
reptile_PA_KBA_summary[1,5] <- nrow(reptile_BOL_PA)
reptile_PA_KBA_summary[1,6] <- nrow(reptile_BOL_PA)/nrow(reptile_BOL)
reptile_PA_KBA_summary[1,7] <- nrow(reptile_BOL_PA_post2000)
reptile_PA_KBA_summary[1,8] <- nrow(reptile_BOL_PA_post2000)/nrow(reptile_BOL_post2000)
reptile_PA_KBA_summary[1,9] <- nrow(reptile_BOL_KBA)
reptile_PA_KBA_summary[1,10] <- nrow(reptile_BOL_KBA)/nrow(reptile_BOL)
reptile_PA_KBA_summary[1,11] <- nrow(reptile_BOL_KBA_post2000)
reptile_PA_KBA_summary[1,12] <- nrow(reptile_BOL_KBA_post2000)/nrow(reptile_BOL_post2000)
reptile_PA_KBA_summary[1,13] <- nrow(reptile_BOL_PAind)
reptile_PA_KBA_summary[1,14] <- nrow(reptile_BOL_PAind)/nrow(reptile_BOL)
reptile_PA_KBA_summary[1,15] <- nrow(reptile_BOL_PAind_post2000)
reptile_PA_KBA_summary[1,16] <- nrow(reptile_BOL_PAind_post2000)/nrow(reptile_BOL_post2000)
reptile_PA_KBA_summary[1,17] <- PA_BOL_pct
reptile_PA_KBA_summary[1,18] <- KBA_BOL_pct
reptile_PA_KBA_summary[1,19] <- PAind_BOL_pct

# Colombia
# All protected areas
reptile_COL <- terra::intersect(reptile_pts_GLANCE, colombia)
reptile_COL_post2000 <- subset(reptile_COL, reptile_COL$year >=2000)
PA_COL <- terra::intersect(wdpa, colombia)
PA_COL_areasqkm <- sum(terra::expanse(aggregate(PA_COL, dissolve=T), "km"))
PA_COL_pct <- PA_COL_areasqkm/terra::expanse(colombia, "km")
reptile_COL_PA <- terra::intersect(reptile_COL, PA_COL)
reptile_COL_PA_post2000 <- subset(reptile_COL_PA, reptile_COL_PA$year >= 2000)

# KBAs
KBA_COL <- terra::intersect(terra::makeValid(KBA), colombia)
KBA_COL_areasqkm <- sum(terra::expanse(aggregate(KBA_COL, dissolve=T), "km"))
KBA_COL_pct <- KBA_COL_areasqkm/terra::expanse(colombia, "km")
reptile_COL_KBA <- terra::intersect(reptile_COL, KBA_COL)
reptile_COL_KBA_post2000 <- subset(reptile_COL_KBA, reptile_COL_KBA$year >= 2000)

# Indigenous protected areas
PAind_COL <- terra::intersect(wdpa_indig, colombia)
PAind_COL_areasqkm <- if (nrow(PAind_COL) == 0) {
  0
} else {
  sum(terra::expanse(terra::aggregate(PAind_COL, dissolve = TRUE), unit = "km"))
}

PAind_COL_pct <- PAind_COL_areasqkm/terra::expanse(colombia, "km")
reptile_COL_PAind <- terra::intersect(reptile_COL, PAind_COL)
reptile_COL_PAind_post2000 <- subset(reptile_COL_PAind, reptile_COL_PAind$year >= 2000)

# populate country summary
reptile_PA_KBA_summary[2,1] <- 'Colombia'
reptile_PA_KBA_summary[2,2] <- nrow(reptile_COL)
reptile_PA_KBA_summary[2,3] <- nrow(reptile_COL_post2000)
reptile_PA_KBA_summary[2,4] <- nrow(reptile_COL_post2000)/nrow(reptile_COL)
reptile_PA_KBA_summary[2,5] <- nrow(reptile_COL_PA)
reptile_PA_KBA_summary[2,6] <- nrow(reptile_COL_PA)/nrow(reptile_COL)
reptile_PA_KBA_summary[2,7] <- nrow(reptile_COL_PA_post2000)
reptile_PA_KBA_summary[2,8] <- nrow(reptile_COL_PA_post2000)/nrow(reptile_COL_post2000)
reptile_PA_KBA_summary[2,9] <- nrow(reptile_COL_KBA)
reptile_PA_KBA_summary[2,10] <- nrow(reptile_COL_KBA)/nrow(reptile_COL)
reptile_PA_KBA_summary[2,11] <- nrow(reptile_COL_KBA_post2000)
reptile_PA_KBA_summary[2,12] <- nrow(reptile_COL_KBA_post2000)/nrow(reptile_COL_post2000)
reptile_PA_KBA_summary[2,13] <- nrow(reptile_COL_PAind)
reptile_PA_KBA_summary[2,14] <- nrow(reptile_COL_PAind)/nrow(reptile_COL)
reptile_PA_KBA_summary[2,15] <- nrow(reptile_COL_PAind_post2000)
reptile_PA_KBA_summary[2,16] <- nrow(reptile_COL_PAind_post2000)/nrow(reptile_COL_post2000)
reptile_PA_KBA_summary[2,17] <- PA_COL_pct
reptile_PA_KBA_summary[2,18] <- KBA_COL_pct
reptile_PA_KBA_summary[2,19] <- PAind_COL_pct

# Ecuador
# All protected areas
reptile_ECU <- terra::intersect(reptile_pts_GLANCE, ecuador)
reptile_ECU_post2000 <- subset(reptile_ECU, reptile_ECU$year >=2000)
PA_ECU <- terra::intersect(wdpa, ecuador)
PA_ECU_areasqkm <- sum(terra::expanse(aggregate(PA_ECU, dissolve=T), "km"))
PA_ECU_pct <- PA_ECU_areasqkm/terra::expanse(ecuador, "km")
reptile_ECU_PA <- terra::intersect(reptile_ECU, PA_ECU)
reptile_ECU_PA_post2000 <- subset(reptile_ECU_PA, reptile_ECU_PA$year >= 2000)

# KBAs
KBA_ECU <- terra::intersect(terra::makeValid(KBA), ecuador)
KBA_ECU_areasqkm <- sum(terra::expanse(aggregate(KBA_ECU, dissolve=T), "km"))
KBA_ECU_pct <- KBA_ECU_areasqkm/terra::expanse(ecuador, "km")
reptile_ECU_KBA <- terra::intersect(reptile_ECU, KBA_ECU)
reptile_ECU_KBA_post2000 <- subset(reptile_ECU_KBA, reptile_ECU_KBA$year >= 2000)

# Indigenous protected areas
PAind_ECU <- terra::intersect(wdpa_indig, ecuador)
PAind_ECU_areasqkm <- if (nrow(PAind_ECU) == 0) {
  0
} else {
  sum(terra::expanse(terra::aggregate(PAind_ECU, dissolve = TRUE), unit = "km"))
}

PAind_ECU_pct <- PAind_ECU_areasqkm/terra::expanse(ecuador, "km")
reptile_ECU_PAind <- terra::intersect(reptile_ECU, PAind_ECU)
reptile_ECU_PAind_post2000 <- subset(reptile_ECU_PAind, reptile_ECU_PAind$year >= 2000)

# populate country summary
reptile_PA_KBA_summary[3,1] <- 'Ecuador'
reptile_PA_KBA_summary[3,2] <- nrow(reptile_ECU)
reptile_PA_KBA_summary[3,3] <- nrow(reptile_ECU_post2000)
reptile_PA_KBA_summary[3,4] <- nrow(reptile_ECU_post2000)/nrow(reptile_ECU)
reptile_PA_KBA_summary[3,5] <- nrow(reptile_ECU_PA)
reptile_PA_KBA_summary[3,6] <- nrow(reptile_ECU_PA)/nrow(reptile_ECU)
reptile_PA_KBA_summary[3,7] <- nrow(reptile_ECU_PA_post2000)
reptile_PA_KBA_summary[3,8] <- nrow(reptile_ECU_PA_post2000)/nrow(reptile_ECU_post2000)
reptile_PA_KBA_summary[3,9] <- nrow(reptile_ECU_KBA)
reptile_PA_KBA_summary[3,10] <- nrow(reptile_ECU_KBA)/nrow(reptile_ECU)
reptile_PA_KBA_summary[3,11] <- nrow(reptile_ECU_KBA_post2000)
reptile_PA_KBA_summary[3,12] <- nrow(reptile_ECU_KBA_post2000)/nrow(reptile_ECU_post2000)
reptile_PA_KBA_summary[3,13] <- nrow(reptile_ECU_PAind)
reptile_PA_KBA_summary[3,14] <- nrow(reptile_ECU_PAind)/nrow(reptile_ECU)
reptile_PA_KBA_summary[3,15] <- nrow(reptile_ECU_PAind_post2000)
reptile_PA_KBA_summary[3,16] <- nrow(reptile_ECU_PAind_post2000)/nrow(reptile_ECU_post2000)
reptile_PA_KBA_summary[3,17] <- PA_ECU_pct
reptile_PA_KBA_summary[3,18] <- KBA_ECU_pct
reptile_PA_KBA_summary[3,19] <- PAind_ECU_pct

# Peru
# All protected areas
reptile_PER <- terra::intersect(reptile_pts_GLANCE, peru)
reptile_PER_post2000 <- subset(reptile_PER, reptile_PER$year >=2000)
PA_PER <- terra::intersect(wdpa, peru)
PA_PER_areasqkm <- sum(terra::expanse(aggregate(PA_PER, dissolve=T), "km"))
PA_PER_pct <- PA_PER_areasqkm/terra::expanse(peru, "km")
reptile_PER_PA <- terra::intersect(reptile_PER, PA_PER)
reptile_PER_PA_post2000 <- subset(reptile_PER_PA, reptile_PER_PA$year >= 2000)

# KBAs
KBA_PER <- terra::intersect(terra::makeValid(KBA), peru)
KBA_PER_areasqkm <- sum(terra::expanse(aggregate(KBA_PER, dissolve=T), "km"))
KBA_PER_pct <- KBA_PER_areasqkm/terra::expanse(peru, "km")
reptile_PER_KBA <- terra::intersect(reptile_PER, KBA_PER)
reptile_PER_KBA_post2000 <- subset(reptile_PER_KBA, reptile_PER_KBA$year >= 2000)

# Indigenous protected areas
PAind_PER <- terra::intersect(wdpa_indig, peru)
PAind_PER_areasqkm <- if (nrow(PAind_PER) == 0) {
  0
} else {
  sum(terra::expanse(terra::aggregate(PAind_PER, dissolve = TRUE), unit = "km"))
}

PAind_PER_pct <- PAind_PER_areasqkm/terra::expanse(peru, "km")
reptile_PER_PAind <- terra::intersect(reptile_PER, PAind_PER)
reptile_PER_PAind_post2000 <- subset(reptile_PER_PAind, reptile_PER_PAind$year >= 2000)

# populate country summary
reptile_PA_KBA_summary[4,1] <- 'Peru'
reptile_PA_KBA_summary[4,2] <- nrow(reptile_PER)
reptile_PA_KBA_summary[4,3] <- nrow(reptile_PER_post2000)
reptile_PA_KBA_summary[4,4] <- nrow(reptile_PER_post2000)/nrow(reptile_PER)
reptile_PA_KBA_summary[4,5] <- nrow(reptile_PER_PA)
reptile_PA_KBA_summary[4,6] <- nrow(reptile_PER_PA)/nrow(reptile_PER)
reptile_PA_KBA_summary[4,7] <- nrow(reptile_PER_PA_post2000)
reptile_PA_KBA_summary[4,8] <- nrow(reptile_PER_PA_post2000)/nrow(reptile_PER_post2000)
reptile_PA_KBA_summary[4,9] <- nrow(reptile_PER_KBA)
reptile_PA_KBA_summary[4,10] <- nrow(reptile_PER_KBA)/nrow(reptile_PER)
reptile_PA_KBA_summary[4,11] <- nrow(reptile_PER_KBA_post2000)
reptile_PA_KBA_summary[4,12] <- nrow(reptile_PER_KBA_post2000)/nrow(reptile_PER_post2000)
reptile_PA_KBA_summary[4,13] <- nrow(reptile_PER_PAind)
reptile_PA_KBA_summary[4,14] <- nrow(reptile_PER_PAind)/nrow(reptile_PER)
reptile_PA_KBA_summary[4,15] <- nrow(reptile_PER_PAind_post2000)
reptile_PA_KBA_summary[4,16] <- nrow(reptile_PER_PAind_post2000)/nrow(reptile_PER_post2000)
reptile_PA_KBA_summary[4,17] <- PA_PER_pct
reptile_PA_KBA_summary[4,18] <- KBA_PER_pct
reptile_PA_KBA_summary[4,19] <- PAind_PER_pct

#write.csv(reptile_PA_KBA_summary, "reptile_pilot_summary.csv",
#          row.names=F)