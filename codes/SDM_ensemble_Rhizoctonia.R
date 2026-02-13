############################################################
# FULL PIPELINE — ENSEMBLE SDM (FINAL, CLEAN)
# RF + GLM + GAM | CV | TRUE ensemble | Future projections
############################################################

rm(list = ls()); gc()
set.seed(42)

#=============================#
# 0) LIBRARIES
#=============================#
library(terra)
library(raster)
library(sdm)
library(usdm)
library(dplyr)
library(ggplot2)
library(corrplot)
library(sp)

#=============================#
# 1) USER INPUTS
#=============================#

env_present_path <- "/Users/kagboka/Desktop/Fungal_paper/ENV/PRESENT/"

env_future_paths <- list(
  SSP245 = list(
    "2040_79" = "/Users/kagboka/Desktop/Fungal_paper/ENV/FUTURE/SSP245/2040_79/",
    "2060_99" = "/Users/kagboka/Desktop/Fungal_paper/ENV/FUTURE/SSP245/2060_99/"
  ),
  SSP585 = list(
    "2040_79" = "/Users/kagboka/Desktop/Fungal_paper/ENV/FUTURE/SSP585/2040_79/",
    "2060_99" = "/Users/kagboka/Desktop/Fungal_paper/ENV/FUTURE/SSP585/2060_99/"
  )
)

occurrence_csv <- "/Users/kagboka/Desktop/Fungal_paper/pseudo_occurrence_points_ADMIN1.csv"
outdir <- "D:/OUTPUT/RHIZOCTONIA/"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

bg_n <- 1000
cv_folds <- 5
methods <- c("rf", "glm", "gam")

#=============================#
# 2) LOAD ENVIRONMENT
#=============================#

env_present <- rast(list.files(env_present_path, "\\.tif$", full.names = TRUE))
names(env_present) <- make.names(names(env_present), unique = TRUE)

#=============================#
# 3) LOAD OCCURRENCES
#=============================#

occ <- read.csv(occurrence_csv)
coordinates(occ) <- ~Longitude + Latitude
proj4string(occ) <- CRS("+proj=longlat +datum=WGS84")
occ$species <- 1

#=============================#
# 4) CORRELATION + VIF
#=============================#

bg_vals <- spatSample(env_present, size = 5000, na.rm = TRUE, as.df = TRUE)
cor_mat <- cor(bg_vals)

png(file.path(outdir, "01_correlation.png"), 2000, 2000, res = 300)
corrplot(cor_mat, method = "color", type = "upper")
dev.off()
#=============================#
# USER-DEFINED THRESHOLD
#=============================#
cor_cut_height <- 0.7   # or whatever value you want
hc <- hclust(dist(t(cor_mat)))

png(file.path(outdir, "02_dendrogram.png"), 3000, 3000, res = 300)
plot(hc, main = "Environmental Variable Clustering", xlab = "", sub = "")
abline(h = cor_cut_height, col = "red")
dev.off()

groups <- cutree(hc, h = cor_cut_height)
split_vars <- split(names(groups), groups)
selected_vars <- sapply(split_vars, `[`, 1)

write.csv(data.frame(selected_vars),
          file.path(outdir, "03_selected_vars_after_correlation.csv"),
          row.names = FALSE)

selected_vars

vif_res <- vifstep(bg_vals, th = 10)
final_vars <- vif_res@results$Variables
env_final <- env_present[[final_vars]]

writeLines(final_vars, file.path(outdir, "FINAL_PREDICTORS.txt"))

#=============================#
# 5) CONVERT terra → raster
#=============================#

env_final_stack <- stack(lapply(1:nlyr(env_final), function(i) {
  r <- raster(env_final[[i]])
  names(r) <- names(env_final)[i]
  r
}))

#=============================#
# 6) FIT SDM (CV)
#=============================#

sdm_data <- sdmData(
  species ~ .,
  train = occ,
  predictors = env_final_stack,
  bg = list(method = "gRandom", n = bg_n)
)

model <- sdm(
  species ~ .,
  data = sdm_data,
  methods = methods,
  replication = "cv",
  cv.folds = cv_folds
)

#=============================#
# 7) TRUE ENSEMBLE MODEL
#=============================#

ens_pred <- ensemble(
  model,
  newdata = env_final_stack,   # ✅ RasterStack
  setting = list(
    method = "weighted",
    stat   = "AUC"
  )
)

#=============================#
# 9) PRESENT ENSEMBLE MAP
#=============================#
writeRaster(
  ens_pred,
  file.path(outdir, "ENSEMBLE_weighted_AUC.tif"),
  overwrite = TRUE
)



plot(ens_pred)

############################################################
# 10) PRESENT ENSEMBLE — PUBLICATION-READY MAPS
############################################################

library(ggplot2)
library(sf)
library(rnaturalearth)
library(scales)
library(terra)

# ----------------------------------------------------------
# World boundaries (same as future plots)
# ----------------------------------------------------------
world <- ne_countries(scale = "medium", returnclass = "sf")

# ----------------------------------------------------------
# Output directory
# ----------------------------------------------------------
plot_dir <- file.path(outdir, "PRESENT", "PLOTS")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# ----------------------------------------------------------
# Convert present ensemble to data frame
# ----------------------------------------------------------
df_present <- as.data.frame(ens_pred, xy = TRUE, na.rm = TRUE)
colnames(df_present) <- c("x", "y", "value")

# Robust upper limit (avoid outliers)
vmax <- quantile(df_present$value, 0.99, na.rm = TRUE)

# ==========================================================
# 9.1) PRESENT ENSEMBLE SUITABILITY MAP
# ==========================================================
p_present <- ggplot() +
  geom_raster(
    data = df_present,
    aes(x, y, fill = value)
  ) +
  geom_sf(
    data = world,
    fill = NA,
    colour = "grey30",
    linewidth = 0.2
  ) +
  scale_fill_gradientn(
    colours = c(
      "white",
      "grey85",
      "#C7E9B4",
      "#7FCDBB",
      "#41B6C4",
      "#2C7FB8",
      "#253494"
    ),
    limits = c(0, vmax),
    oob = squish,
    name = "Suitability"
  ) +
  coord_sf(expand = FALSE) +
  labs(
    title = ""
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text = element_blank(),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.key.height = unit(0.8, "cm")
  )

ggsave(
  file.path(plot_dir, "FIG_present_ensemble_suitability.png"),
  p_present,
  width = 9,
  height = 5,
  dpi = 600
)

ggsave(
  file.path(plot_dir, "FIG_present_ensemble_suitability.pdf"),
  p_present,
  width = 9,
  height = 5
)

# ==========================================================
# 9.2) PRESENT ENSEMBLE UNCERTAINTY (SD ACROSS MODELS)
# ==========================================================

# Compute SD across individual model predictions
pred_raw <- predict(
  model,
  newdata = env_final_stack
)

pred_sd <- terra::app(
  pred_raw,
  fun = function(x) sd(x, na.rm = TRUE)
)

df_sd <- as.data.frame(pred_sd, xy = TRUE, na.rm = TRUE)
colnames(df_sd) <- c("x", "y", "value")

sd_max <- quantile(df_sd$value, 0.98, na.rm = TRUE)

p_sd <- ggplot() +
  geom_raster(
    data = df_sd,
    aes(x, y, fill = value)
  ) +
  geom_sf(
    data = world,
    fill = NA,
    colour = "grey30",
    linewidth = 0.2
  ) +
  scale_fill_gradientn(
    colours = c(
      "white",
      "grey85",
      "#FEE8C8",
      "#FDBB84",
      "#E34A33",
      "#B30000"
    ),
    values = scales::rescale(
      c(0, 0.02, 0.05, 0.1, 0.2, sd_max)
    ),
    limits = c(0, sd_max),
    oob = squish,
    name = "Uncertainty (SD)"
  ) +
  coord_sf(expand = FALSE) +
  labs(
    title = ""
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text = element_blank(),
    axis.title = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.key.height = unit(0.8, "cm")
  )

ggsave(
  file.path(plot_dir, "FIG_present_uncertainty_SD.png"),
  p_sd,
  width = 9,
  height = 5,
  dpi = 600
)

ggsave(
  file.path(plot_dir, "FIG_present_uncertainty_SD.pdf"),
  p_sd,
  width = 9,
  height = 5
)

cat("✅ PRESENT ensemble maps generated (suitability + uncertainty)\n")

getwd()

#=============================#
# 8) MODEL & ENSEMBLE EVALUATION
#=============================#

ens_eval <- evaluates(
  sdm_data,
  ens_pred
)

# View results
ens_eval@statistics
ens_eval@threshold_based


write.csv(
  ens_eval@statistics,
  file.path(outdir, "ENSEMBLE_evaluation_statistics.csv"),
  row.names = TRUE
)

write.csv(
  ens_eval@threshold_based,
  file.path(outdir, "ENSEMBLE_evaluation_thresholds.csv"),
  row.names = TRUE
)


#=============================#
# 10) RESPONSE CURVES (ENSEMBLE MEAN)
#=============================#

resp <- rcurve(model)
resp_df <- as.data.frame(resp$data)

# Safety: remove broken rows
resp_df <- resp_df[
  is.finite(resp_df$Value) &
    is.finite(resp_df$Response), 
]

write.csv(
  resp_df,
  file.path(outdir, "12_response_curves_data.csv"),
  row.names = FALSE
)

p_resp <- ggplot(resp_df, aes(Value, Response)) +
  geom_line(color = "steelblue", linewidth = 0.9) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    fill = "steelblue", alpha = 0.25
  ) +
  facet_wrap(~variable, scales = "free_x", ncol = 3) +
  theme_bw(base_size = 14) +
  labs(
    x = "Environmental gradient",
    y = "Predicted suitability",
    title = ""
  )

ggsave(
  file.path(outdir, "12_response_curves_ensemble.png"),
  p_resp, width = 16, height = 10, dpi = 600
)

print(p_resp)


#=============================#
# VARIABLE IMPORTANCE (MODEL-BASED, AUC)
#=============================#

# Keep only what we need
vi_plot <- vi_df %>%
  dplyr::select(Variable, AUCtest.AUCtest) %>%
  dplyr::rename(Importance = AUCtest.AUCtest)

# Save clean table
write.csv(
  vi_plot,
  file.path(outdir, "13_variable_importance_model_based_AUC.csv"),
  row.names = FALSE
)

# Plot
p_vi <- ggplot(
  vi_plot,
  aes(x = reorder(Variable, Importance),
      y = Importance)
) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  theme_bw(base_size = 14) +
  labs(
    x = "Predictor",
    y = "Permutation importance (AUC)",
    title = ""
  )

ggsave(
  file.path(outdir, "13_variable_importance_model_based_AUC.png"),
  p_vi, width = 8, height = 6, dpi = 600
)

ggsave(
  file.path(outdir, "13_variable_importance_model_based_AUC.pdf"),
  p_vi, width = 8, height = 6
)

print(p_vi)

############################################################
# 12) FUTURE PROJECTIONS (ENSEMBLE — ROBUST & FINAL)
############################################################

#--------------------------------------------------
# Helper: extract canonical bio# name from filename
#--------------------------------------------------
get_bio_name <- function(f) {
  bn <- basename(f)
  
  m <- regexpr("(?i)bio\\s*[_-]*\\s*0*([0-9]{1,2})", bn, perl = TRUE)
  if (m[1] == -1) return(NA_character_)
  
  hit <- regmatches(bn, m)
  num <- sub("(?i)bio\\s*[_-]*\\s*0*", "", hit, perl = TRUE)
  num <- suppressWarnings(as.integer(num))
  
  if (is.na(num)) return(NA_character_)
  paste0("bio", num)
}

#--------------------------------------------------
# Training predictors (LOCKED)
#--------------------------------------------------
train_vars <- names(env_final)
cat("✔ Training predictors:\n")
print(train_vars)

#--------------------------------------------------
# Loop over SSPs and periods
#--------------------------------------------------
for (ssp in names(env_future_paths)) {
  
  cat("\n➡ SSP:", ssp, "\n")
  
  for (period in names(env_future_paths[[ssp]])) {
    
    cat("   ▶ Period:", period, "\n")
    
    outdir_f <- file.path(outdir, "FUTURE", ssp, period)
    dir.create(outdir_f, recursive = TRUE, showWarnings = FALSE)
    
    #--------------------------------------------------
    # 1) List future rasters
    #--------------------------------------------------
    fut_files <- list.files(
      env_future_paths[[ssp]][[period]],
      pattern = "\\.tif$",
      full.names = TRUE
    )
    
    if (length(fut_files) == 0) {
      stop("❌ No .tif files in: ", env_future_paths[[ssp]][[period]])
    }
    
    #--------------------------------------------------
    # 2) Extract BIO names from filenames
    #--------------------------------------------------
    bio_names <- vapply(fut_files, get_bio_name, character(1))
    
    keep <- !is.na(bio_names)
    fut_files <- fut_files[keep]
    bio_names <- bio_names[keep]
    
    if (length(fut_files) == 0) {
      stop("❌ Could not detect BIO variables in: ",
           env_future_paths[[ssp]][[period]])
    }
    
    #--------------------------------------------------
    # 3) Load future rasters & rename to bio#
    #--------------------------------------------------
    fut <- rast(fut_files)
    names(fut) <- bio_names
    
    #--------------------------------------------------
    # 4) HARD CHECK — predictor consistency
    #--------------------------------------------------
    missing <- setdiff(train_vars, names(fut))
    if (length(missing) > 0) {
      stop(
        "❌ Missing predictors in future data:\n",
        paste(missing, collapse = ", "),
        "\nFolder: ", env_future_paths[[ssp]][[period]]
      )
    }
    
    #--------------------------------------------------
    # 5) Subset & align to training grid
    #--------------------------------------------------
    fut <- fut[[train_vars]]
    fut <- resample(fut, env_final[[1]])
    
    #--------------------------------------------------
    # 6) Convert to raster::stack (sdm requirement)
    #--------------------------------------------------
    fut_stack <- stack(
      lapply(1:nlyr(fut), function(i) {
        r <- raster(fut[[i]])
        names(r) <- names(fut)[i]
        r
      })
    )
    
    #--------------------------------------------------
    # 7) Ensemble prediction (weighted by AUC)
    #--------------------------------------------------
    fut_pred <- ensemble(
      model,
      newdata = fut_stack,
      setting = list(method = "weighted", stat = "AUC")
    )
    
    #--------------------------------------------------
    # 8) Delta (future − present ensemble)
    #--------------------------------------------------
    delta_fut <- fut_pred - ens_pred
    
    #--------------------------------------------------
    # 9) Save outputs (NO stacks, clean rasters)
    #--------------------------------------------------
    writeRaster(
      fut_pred,
      file.path(outdir_f,
                paste0("ENSEMBLE_", ssp, "_", period, "_mean.tif")),
      overwrite = TRUE
    )
    
    writeRaster(
      delta_fut,
      file.path(outdir_f,
                paste0("DELTA_", ssp, "_", period, "_minus_present.tif")),
      overwrite = TRUE
    )
    
    cat("      ✔ Saved ensemble & delta maps\n")
  }
}

cat("\n✅ FUTURE ENSEMBLE PROJECTIONS COMPLETED SUCCESSFULLY\n")
############################################################
# 13) PUBLICATION-READY FUTURE & DELTA MAPS (PLOTTING ONLY)
############################################################

library(ggplot2)
library(sf)
library(rnaturalearth)
library(scales)

# ----------------------------------------------------------
# World boundaries (automatic)
# ----------------------------------------------------------
world <- ne_countries(scale = "medium", returnclass = "sf")

# ----------------------------------------------------------
# Plot directory
# ----------------------------------------------------------
plot_dir <- file.path(outdir, "FUTURE", "PLOTS_INDIVIDUAL")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# ----------------------------------------------------------
# Loop over SSPs & periods
# ----------------------------------------------------------
for (ssp in names(env_future_paths)) {
  for (period in names(env_future_paths[[ssp]])) {
    
    cat("▶ Plotting future & delta maps:", ssp, period, "\n")
    
    # ------------------------------------------------------
    # Load rasters
    # ------------------------------------------------------
    r_future <- rast(
      file.path(outdir, "FUTURE", ssp, period,
                paste0("ENSEMBLE_", ssp, "_", period, "_mean.tif"))
    )
    
    r_delta <- rast(
      file.path(outdir, "FUTURE", ssp, period,
                paste0("DELTA_", ssp, "_", period, "_minus_present.tif"))
    )
    
    # ------------------------------------------------------
    # Convert to data frames
    # ------------------------------------------------------
    df_future <- as.data.frame(r_future, xy = TRUE, na.rm = TRUE)
    df_delta  <- as.data.frame(r_delta,  xy = TRUE, na.rm = TRUE)
    
    colnames(df_future) <- c("x", "y", "value")
    colnames(df_delta)  <- c("x", "y", "value")
    
    # ======================================================
    # 1) FUTURE SUITABILITY MAP (SEQUENTIAL)
    # ======================================================
    p_future <- ggplot() +
      geom_raster(data = df_future, aes(x, y, fill = value)) +
      geom_sf(data = world, fill = NA, colour = "grey30", linewidth = 0.2) +
      scale_fill_gradientn(
        colours = c(
          "white",
          "#E3F2FD",
          "#90CAF9",
          "#42A5F5",
          "#1565C0"
        ),
        name = "Suitability"
      ) +
      coord_sf(expand = FALSE) +
      labs(
        title = paste("Projected suitability (", ssp, ", ", period, ")", sep = "")
      ) +
      theme_minimal(base_size = 14) +
      theme(
        axis.text = element_blank(),
        axis.title = element_blank(),
        panel.grid = element_blank(),
        plot.title = element_text(face = "bold", hjust = 0.5)
      )
    
    ggsave(
      file.path(plot_dir,
                paste0("FIG_future_", ssp, "_", period, ".png")),
      p_future, width = 9, height = 5, dpi = 600
    )
    
    # ======================================================
    # 2) DELTA MAP (DIVERGING — FUTURE − PRESENT)
    # ======================================================
    lim <- max(abs(df_delta$value), na.rm = TRUE)
    
    p_delta <- ggplot() +
      geom_raster(data = df_delta, aes(x, y, fill = value)) +
      geom_sf(data = world, fill = NA, colour = "grey30", linewidth = 0.2) +
      scale_fill_gradient2(
        low = "#2166AC",
        mid = "white",
        high = "#B2182B",
        midpoint = 0,
        limits = c(-lim, lim),
        oob = squish,
        name = "Δ Suitability"
      ) +
      coord_sf(expand = FALSE) +
      
      theme_minimal(base_size = 14) +
      theme(
        axis.text = element_blank(),
        axis.title = element_blank(),
        panel.grid = element_blank(),
        plot.title = element_text(face = "bold", hjust = 0.5)
      )
    
    ggsave(
      file.path(plot_dir,
                paste0("FIG_delta_", ssp, "_", period, ".png")),
      p_delta, width = 9, height = 5, dpi = 600
    )
    
    cat("   ✔ Saved future & delta figures\n")
  }
}

cat("\n✅ INDIVIDUAL FUTURE & DELTA MAPS GENERATED (PUBLICATION-READY)\n")


############################################################
# PUBLICATION-READY PLOTTING
# DELTA CONSENSUS + UNCERTAINTY (SD)
# (PLOTTING ONLY — NO ANALYSIS)
############################################################

library(terra)
library(sf)
library(ggplot2)
library(rnaturalearth)
library(scales)

# ----------------------------------------------------------
# GLOBAL BOUNDARIES (AUTO)
# ----------------------------------------------------------
world <- ne_countries(scale = "medium", returnclass = "sf")

# ----------------------------------------------------------
# OUTPUT DIRECTORY
# ----------------------------------------------------------
plot_dir <- file.path(outdir, "FUTURE", "PLOTS")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# ----------------------------------------------------------
# LOOP OVER PERIODS
# ----------------------------------------------------------
for (period in periods) {
  
  cat("▶ Plotting delta consensus & uncertainty for:", period, "\n")
  
  # --------------------------------------------------------
  # LOAD RASTERS
  # --------------------------------------------------------
  d_mean <- rast(
    file.path(agreement_dir, period,
              paste0("DELTA_mean_", period, ".tif"))
  )
  
  d_sd <- rast(
    file.path(agreement_dir, period,
              paste0("DELTA_sd_", period, ".tif"))
  )
  
  # --------------------------------------------------------
  # DATA FRAMES (PER PERIOD)
  # --------------------------------------------------------
  df_mean <- as.data.frame(d_mean, xy = TRUE, na.rm = TRUE)
  colnames(df_mean) <- c("x", "y", "value")
  
  df_sd <- as.data.frame(d_sd, xy = TRUE, na.rm = TRUE)
  colnames(df_sd) <- c("x", "y", "value")
  
  # ========================================================
  # 1) DELTA CONSENSUS MAP (DIVERGING)
  # ========================================================
  
  lim <- quantile(abs(df_mean$value), 0.98, na.rm = TRUE)
  
  p_delta <- ggplot() +
    geom_raster(
      data = df_mean,
      aes(x, y, fill = value)
    ) +
    geom_sf(
      data = world,
      fill = NA,
      colour = "black",
      linewidth = 0.2
    ) +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      limits = c(-lim, lim),
      oob = squish,
      name = expression(Delta*" suitability")
    ) +
    coord_sf(expand = FALSE) +
    
    theme_minimal(base_size = 14) +
    theme(
      axis.text = element_blank(),
      axis.title = element_blank(),
      panel.grid = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0.5),
      legend.key.height = unit(0.8, "cm")
    )
  
  ggsave(
    file.path(plot_dir,
              paste0("FIG_delta_consensus_", period, ".png")),
    p_delta,
    width = 9,
    height = 5,
    dpi = 600
  )
  
  # ========================================================
  # 2) UNCERTAINTY MAP (SD)
  # White / grey at low values
  # ========================================================
  
  sd_max <- quantile(df_sd$value, 0.98, na.rm = TRUE)
  
  p_sd <- ggplot() +
    geom_raster(
      data = df_sd,
      aes(x, y, fill = value)
    ) +
    geom_sf(
      data = world,
      fill = NA,
      colour = "black",
      linewidth = 0.2
    ) +
    scale_fill_gradientn(
      colours = c(
        "white",
        "grey85",
        "#FEE8C8",
        "#FDBB84",
        "#E34A33",
        "#B30000"
      ),
      values = rescale(
        c(0, 0.02, 0.05, 0.1, 0.2, sd_max)
      ),
      limits = c(0, sd_max),
      oob = squish,
      name = "Uncertainty (SD)"
    ) +
    coord_sf(expand = FALSE) +
    
    theme_minimal(base_size = 14) +
    theme(
      axis.text = element_blank(),
      axis.title = element_blank(),
      panel.grid = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0.5),
      legend.key.height = unit(0.8, "cm")
    )
  
  ggsave(
    file.path(plot_dir,
              paste0("FIG_uncertainty_SD_", period, ".png")),
    p_sd,
    width = 9,
    height = 5,
    dpi = 600
  )
  
  cat("   ✔ Saved delta consensus & uncertainty maps for", period, "\n")
}

cat("\n✅ DELTA CONSENSUS AND UNCERTAINTY MAPS GENERATED SUCCESSFULLY\n")

############################################################
# ADMIN-LEVEL SHIFT TABLES (COUNTRY & CONTINENT)
# Based on DELTA CONSENSUS + UNCERTAINTY
############################################################

library(terra)
library(sf)
library(rnaturalearth)
library(exactextractr)
library(dplyr)

# ----------------------------------------------------------
# ADMIN BOUNDARIES (AUTO)
# ----------------------------------------------------------
countries <- ne_countries(scale = "medium", returnclass = "sf")

# Ensure valid geometry
countries <- st_make_valid(countries)

# ----------------------------------------------------------
# OUTPUT DIRECTORY
# ----------------------------------------------------------
table_dir <- file.path(outdir, "FUTURE", "TABLES")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

# ----------------------------------------------------------
# LOOP OVER PERIODS
# ----------------------------------------------------------
for (period in periods) {
  
  cat("▶ Computing shift tables for:", period, "\n")
  
  # --------------------------------------------------------
  # LOAD RASTERS
  # --------------------------------------------------------
  d_mean <- rast(
    file.path(agreement_dir, period,
              paste0("DELTA_mean_", period, ".tif"))
  )
  
  d_sd <- rast(
    file.path(agreement_dir, period,
              paste0("DELTA_sd_", period, ".tif"))
  )
  
  names(d_mean) <- "Delta"
  names(d_sd)   <- "SD"
  
  # --------------------------------------------------------
  # COUNTRY-LEVEL EXTRACTION
  # --------------------------------------------------------
  country_stats <- exact_extract(
    c(d_mean, d_sd),
    countries,
    fun = function(values, coverage_fraction) {
      
      w <- coverage_fraction
      ok <- is.finite(values[,1]) & is.finite(values[,2])
      
      if (sum(ok) == 0) {
        return(data.frame(
          Mean_Delta = NA,
          Median_Delta = NA,
          Pct_Increase = NA,
          Pct_Decrease = NA,
          Mean_SD = NA
        ))
      }
      
      delta <- values[ok,1]
      sdv   <- values[ok,2]
      w     <- w[ok]
      
      data.frame(
        Mean_Delta   = weighted.mean(delta, w, na.rm = TRUE),
        Median_Delta = weighted.mean(delta, w * rank(delta), na.rm = TRUE),
        Pct_Increase = sum(w[delta > 0]) / sum(w) * 100,
        Pct_Decrease = sum(w[delta < 0]) / sum(w) * 100,
        Mean_SD      = weighted.mean(sdv, w, na.rm = TRUE)
      )
    },
    progress = FALSE
  )
  
  country_table <- countries %>%
    st_drop_geometry() %>%
    select(
      iso_a3,
      name_long,
      continent
    ) %>%
    bind_cols(country_stats)
  
  # --------------------------------------------------------
  # SAVE COUNTRY TABLE
  # --------------------------------------------------------
  write.csv(
    country_table,
    file.path(
      table_dir,
      paste0("COUNTRY_shift_summary_", period, ".csv")
    ),
    row.names = FALSE
  )
  
  # --------------------------------------------------------
  # CONTINENT-LEVEL SUMMARY
  # --------------------------------------------------------
  continent_table <- country_table %>%
    group_by(continent) %>%
    summarise(
      Mean_Delta   = mean(Mean_Delta, na.rm = TRUE),
      Median_Delta = median(Median_Delta, na.rm = TRUE),
      Pct_Increase = mean(Pct_Increase, na.rm = TRUE),
      Pct_Decrease = mean(Pct_Decrease, na.rm = TRUE),
      Mean_SD      = mean(Mean_SD, na.rm = TRUE),
      .groups = "drop"
    )
  
  # --------------------------------------------------------
  # SAVE CONTINENT TABLE
  # --------------------------------------------------------
  write.csv(
    continent_table,
    file.path(
      table_dir,
      paste0("CONTINENT_shift_summary_", period, ".csv")
    ),
    row.names = FALSE
  )
  
  cat("   ✔ Country & continent tables saved for", period, "\n")
}

cat("\n✅ ADMIN-LEVEL SHIFT TABLES GENERATED SUCCESSFULLY\n")
