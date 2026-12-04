## Species descriptions by country and area
# 12-1-26

library(terra)

setwd("C:/Users/imccullough/Dropbox/SpeciesDiscovery")

## Countries
worldcountries <- vect("C:/Users/imccullough/Dropbox/SpeciesDiscovery/Data/WorldCountries/World_Countries.shp")
countries_sub <- c('Ecuador','Peru','Bolivia','Colombia')
countries_aoi <- subset(worldcountries, worldcountries$COUNTRY %in% countries_sub)
countries_aoi <- subset(countries_aoi, countries_aoi$LAND_TYPE=='Primary land')
countries_aoi <- project(countries_aoi, "EPSG:4326")
countries_aoi_GLANCE <- project(countries_aoi, "EPSG:10603")

bolivia <- subset(countries_aoi_GLANCE, countries_aoi_GLANCE$COUNTRY=='Bolivia')
colombia <- subset(countries_aoi_GLANCE, countries_aoi_GLANCE$COUNTRY=='Colombia')
peru <- subset(countries_aoi_GLANCE, countries_aoi_GLANCE$COUNTRY=='Peru')
ecuador <- subset(countries_aoi_GLANCE, countries_aoi_GLANCE$COUNTRY=='Ecuador')


## Basics
# Mammals
MDD_combined <- read.csv('Data/Biodiversity/RecentDescriptions/MDD/mammal_description_location_attributes.csv')
sub_mammal <- subset(MDD_combined, authority1>=2000)
table(sub_mammal$Country)
table(MDD_combined$Country)
summary(MDD_combined$authority1)

# Reptiles
reptile_combined <- read.csv('Data/Biodiversity/RecentDescriptions/Reptiles/reptile_description_location_attributes.csv')
sub_reptile <- subset(reptile_combined, year>=2000)
table(sub_reptile$Country)
table(reptile_combined$Country)
summary(reptile_combined$year)

## Analysis per unit area
# calculate country area
bolivia_sqkm <- terra::expanse(bolivia, "km")
colombia_sqkm <- terra::expanse(colombia, "km")
ecuador_sqkm <- terra::expanse(ecuador, "km")
peru_sqkm <- terra::expanse(peru, "km")

areas_sqkm <- c(bolivia_sqkm, colombia_sqkm, ecuador_sqkm, peru_sqkm)

# mammals summary
mammal_df <- data.frame("Bolivia"=NA, "Colombia"=NA, "Ecuador"=NA, "Peru"=NA)
mammal_df[1,] <- table(MDD_combined$Country)
mammal_df[2,] <- table(sub_mammal$Country)
mammal_df[3,] <- table(MDD_combined$Country)/areas_sqkm
mammal_df[4,] <- table(sub_mammal$Country)/areas_sqkm
mammal_df$var <- c('Overall','Since2000','Overall_persqkm','Since2000_persqkm')
# remove scientific notation
#mammal_df[] <- lapply(mammal_df, function(x) if(is.numeric(x)) format(x, scientific = FALSE) else x)

# reptiles summary
reptile_df <- data.frame("Bolivia"=NA, "Colombia"=NA, "Ecuador"=NA, "Peru"=NA)
reptile_df[1,] <- table(reptile_combined$Country)
reptile_df[2,] <- table(sub_reptile$Country)
reptile_df[3,] <- table(reptile_combined$Country)/areas_sqkm
reptile_df[4,] <- table(sub_reptile$Country)/areas_sqkm
reptile_df$var <- c('Overall','Since2000','Overall_persqkm','Since2000_persqkm')
