############################################################
# PREPROCESS BIOCLIM NETCDFs → SDM-READY GEOTIFFS
# Multi-model mean per:
#  - PRESENT (HIST 1960–1999)
#  - FUTURE / SSP245 / 2040_79 , 2060_99
#  - FUTURE / SSP585 / 2040_79 , 2060_99
############################################################

library(terra)

#=============================#
# PATHS
#=============================#

raw_bio_root <- "/Users/kagboka/Desktop/Fungal_paper/Bioclim_variables/"

env_present_path <- "/Users/kagboka/Desktop/Fungal_paper/ENV/PRESENT/"
env_future_root  <- "/Users/kagboka/Desktop/Fungal_paper/ENV/FUTURE/"

scenarios <- list(
  SSP245 = "_45_",
  SSP585 = "_85_"
)

time_slices <- c("2040_79", "2060_99")

# Create directories
dir.create(env_present_path, recursive = TRUE, showWarnings = FALSE)

for (sc in names(scenarios)) {
  for (ts in time_slices) {
    dir.create(
      file.path(env_future_root, sc, ts),
      recursive = TRUE,
      showWarnings = FALSE
    )
  }
}

#=============================#
# PROCESS EACH BIO VARIABLE
#=============================#

bio_dirs <- list.dirs(raw_bio_root, recursive = FALSE)

for (bio_dir in bio_dirs) {
  
  bio_name <- basename(bio_dir)
  message("\n▶ Processing ", bio_name)
  
  nc_files <- list.files(bio_dir, pattern = "\\.nc$", full.names = TRUE)
  print(basename(nc_files))
  
  #-----------------------------#
  # HISTORICAL
  #-----------------------------#
  hist_file <- nc_files[grepl("HIST", nc_files)]
  
  if (length(hist_file) != 1) {
    stop("Expected exactly one HIST file for ", bio_name)
  }
  
  writeRaster(
    rast(hist_file),
    file.path(env_present_path, paste0(bio_name, ".tif")),
    overwrite = TRUE
  )
  
  #-----------------------------#
  # FUTURE: multi-model mean
  #-----------------------------#
  for (sc in names(scenarios)) {
    
    for (ts in time_slices) {
      
      fut_files <- nc_files[
        grepl(scenarios[[sc]], nc_files) &
          grepl(ts, nc_files)
      ]
      
      message("   ", sc, " ", ts, " → ", length(fut_files), " GCMs")
      
      if (length(fut_files) == 0) {
        warning("No files for ", bio_name, " ", sc, " ", ts)
        next
      }
      
      # Stack and mean across GCMs
      r_stack <- rast(fut_files)
      r_mean  <- mean(r_stack, na.rm = TRUE)
      
      writeRaster(
        r_mean,
        file.path(env_future_root, sc, ts, paste0(bio_name, ".tif")),
        overwrite = TRUE
      )
    }
  }
}

message("✅ Bioclim preprocessing complete (multi-model mean applied).")

