############################################################
# STATE-LEVEL (ADMIN-1) PSEUDO-OCCURRENCE GENERATION
# + CSV EXPORT (Longitude / Latitude)
############################################################

library(sf)
library(dplyr)
library(rnaturalearth)
library(stringi)

set.seed(42)
points_per_state <- 100

#=============================#
# 1) READ CSV CORRECTLY
#=============================#

occ_raw <- read.csv(
  "/Users/kagboka/Desktop/Fungal_paper/distribution_ONCOTH.csv",
  header = TRUE,
  stringsAsFactors = FALSE,
  fill = TRUE
)

names(occ_raw) <- c(
  "continent",
  "country",
  "state",
  "country_code",
  "state_code",
  "status"
)

#=============================#
# 2) FILTER PRESENCE & STATE-ONLY
#=============================#

occ_state <- occ_raw %>%
  filter(
    grepl("present", status, ignore.case = TRUE),
    !is.na(state),
    state != ""
  )

if (nrow(occ_state) == 0) {
  stop("❌ No state-level records available.")
}

#=============================#
# 3) LOAD ADMIN-1 POLYGONS
#=============================#

states <- ne_states(returnclass = "sf") %>%
  st_make_valid()

#=============================#
# 4) NORMALISE NAMES (CRITICAL)
#=============================#

norm_name <- function(x) {
  x <- stri_trans_general(x, "Latin-ASCII")
  x <- tolower(x)
  x <- gsub("[^a-z ]", "", x)
  trimws(x)
}

occ_state <- occ_state %>%
  mutate(
    iso2 = toupper(country_code),
    state_norm = norm_name(state)
  )

states <- states %>%
  mutate(
    iso2 = iso_a2,
    state_norm = norm_name(name)
  )

#=============================#
# 5) JOIN STATES (ADMIN-1)
#=============================#

admin_polygons <- states %>%
  inner_join(
    occ_state,
    by = c("iso2", "state_norm")
  )

if (nrow(admin_polygons) == 0) {
  stop("❌ No admin-1 polygons matched. Check state names.")
}

message("✔ Matched admin-1 units: ", nrow(admin_polygons))

#=============================#
# 6) RANDOM SAMPLING (PER STATE)
#=============================#

occ_points_list <- lapply(
  1:nrow(admin_polygons),
  function(i) {
    st_sample(
      admin_polygons[i, ],
      size = points_per_state,
      type = "random"
    )
  }
)

occ_points <- do.call(c, occ_points_list)

occ_points_sf <- st_sf(geometry = occ_points)
occ_points_sf$species <- 1
#=============================#
# 7) ENSURE LON/LAT CRS
#=============================#

occ_points_sf <- st_transform(occ_points_sf, 4326)

#=============================#
# 7b) FILTER POINTS BY COCOA (SPAM)
#=============================#

library(terra)
library(sf)
library(dplyr)

#--------------------------------------------------
# 1) Load SPAM physical area rasters (ALL techs)
#--------------------------------------------------

cocoa <- rast(
  '/Users/kagboka/Desktop/Fungal_paper/spam2020V2r0_global_physical_area/spam2020_V2r0_global_A_COCO_A.tif'
)

cassava <- rast(
  '/Users/kagboka/Desktop/Fungal_paper/spam2020V2r0_global_physical_area/spam2020_V2r0_global_A_CASS_A.tif'
)

#--------------------------------------------------
# 2) Reproject points to raster CRS (CRITICAL)
#--------------------------------------------------

occ_points_sf <- st_transform(occ_points_sf, crs(cocoa))

#--------------------------------------------------
# 3) Extract host values at point locations
#--------------------------------------------------

cocoa_vals <- terra::extract(cocoa, vect(occ_points_sf))[, 2]
cass_vals  <- terra::extract(cassava, vect(occ_points_sf))[, 2]

occ_points_sf$cocoa   <- cocoa_vals
occ_points_sf$cassava <- cass_vals

#--------------------------------------------------
# 4) KEEP points in cocoa OR cassava
#--------------------------------------------------

occ_points_sf <- occ_points_sf %>%
  filter(
    (!is.na(cocoa)   & cocoa   > 0) |
      (!is.na(cassava) & cassava > 0)
  )

message("✔ Points retained after cocoa/cassava host filter: ",
        nrow(occ_points_sf))
#=============================#
# 8) EXPORT CSV (Longitude / Latitude)
#=============================#

coords <- st_coordinates(occ_points_sf)

occ_points_df <- data.frame(
  Longitude = coords[, "X"],
  Latitude  = coords[, "Y"],
  species   = occ_points_sf$species
)

write.csv(
  occ_points_df,
  "/Users/kagboka/Desktop/Fungal_paper/pseudo_occurrence_points_ADMIN1.csv",
  row.names = FALSE
)

#=============================#
# 9) SAVE SPATIAL FILE TOO (BEST PRACTICE)
#=============================#

st_write(
  occ_points_sf,
  "/Users/kagboka/Desktop/Fungal_paper/pseudo_occurrence_points_ADMIN1.gpkg",
  delete_dsn = TRUE
)

message("✅ Admin-1 pseudo-occurrence points generated (GPKG + CSV).")