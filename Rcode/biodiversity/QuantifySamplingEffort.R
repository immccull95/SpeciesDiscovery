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

# GBIF data (from GBIF.R)
mammal_pts <- vect("mammals_pilot_pts.shp")
#plot(countries_aoi)
#plot(mammal_pts, add=T, col='red')

mammal_records_heatmap <- rast("mammal_records_pilot.tif")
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
r_template <- rast(countries_aoi_GLANCE, resolution=1000)

mammal_records_heatmap_post2000 <- rasterize(mammal_pts_GLANCE_post2000, r_template, fun='count')

# Convert NA to 0 (0 = no records) and crop
mammal_records_heatmap_post2000 <- ifel(is.na(mammal_records_heatmap_post2000), 0, mammal_records_heatmap_post2000)
mammal_records_heatmap_post2000 <- crop(mammal_records_heatmap_post2000, countries_aoi_GLANCE, mask=T)
#writeRaster(mammal_records_heatmap_post2000, filename='mammal_records_pilot_post2000.tif',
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
