############################################################
# FULL PIPELINE (ONE SCRIPT) — WORKING VERSION
# Ensemble SDM (sdm) + Correlation + VIF + Host-mask debug plots
# KEY FIX: convert terra SpatRaster -> raster RasterStack before sdmData()
############################################################

rm(list = ls()); gc()
set.seed(42)
setwd('/Users/kagboka/Desktop/Fungal_paper/')
#=============================#
# 0) LIBRARIES
#=============================#
library(terra)
library(raster)      # <-- IMPORTANT: sdm expects raster::Raster*
library(sdm)
library(usdm)
library(dplyr)
library(corrplot)
library(caret)
library(pheatmap)
library(sp)
library(sf)
library(rnaturalearth)
library(exactextractr)

#=============================#
# 1) USER INPUTS
#=============================#

env_present_path <- '/Users/kagboka/Desktop/Fungal_paper/ENV/PRESENT/'

env_future_paths <- list(
  SSP245 = list(
    "2040_79" = '/Users/kagboka/Desktop/Fungal_paper/ENV/FUTURE/SSP245/2040_79/',
    "2060_99" = '/Users/kagboka/Desktop/Fungal_paper/ENV/FUTURE/SSP245/2060_99/'
  ),
  SSP585 = list(
    "2040_79" = '/Users/kagboka/Desktop/Fungal_paper/ENV/FUTURE/SSP585/2040_79/',
    "2060_99" = '/Users/kagboka/Desktop/Fungal_paper/ENV/FUTURE/SSP585/2060_99/'
  )
)

occurrence_csv <- "/Users/kagboka/Desktop/Fungal_paper/pseudo_occurrence_points_ADMIN1.csv"

cocoa <- rast("/Users/kagboka/Desktop/Fungal_paper/spam2020V2r0_global_physical_area/spam2020_V2r0_global_A_COCO_A.tif")
cassava <- rast("/Users/kagboka/Desktop/Fungal_paper/spam2020V2r0_global_physical_area/spam2020_V2r0_global_A_CASS_A.tif")

crop_raster_path <- cocoa

outdir <- "D:/OUTPUT/RHIZOCTONIA/"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

cor_cut_height <- 0.6
vif_threshold  <- 10

bg_n <- 1000
cv_folds <- 5
methods <- c("rf", "glm", "gam")

#=============================#
# 2) FUNCTIONS
#=============================#

load_env_stack <- function(path) {
  files <- list.files(path, pattern = "\\.tif$", full.names = TRUE)
  stopifnot(length(files) > 0)
  r <- rast(files)
  names(r) <- make.names(names(r), unique = TRUE)
  r
}

align_to_ref <- function(r, ref) {
  if (!compareGeom(r, ref, stopOnError = FALSE)) {
    # project if CRS differs, then resample to match grid
    r <- project(r, ref)
    r <- resample(r, ref)
  }
  r
}

prepare_occurrences <- function(csv, env) {
  occ <- read.csv(csv)
  stopifnot(all(c("Longitude","Latitude") %in% names(occ)))
  
  coordinates(occ) <- ~Longitude + Latitude
  proj4string(occ) <- CRS("+proj=longlat +datum=WGS84 +no_defs")
  
  # env is terra SpatRaster; use its CRS
  occ <- spTransform(occ, CRS(terra::crs(env)))
  
  occ$species <- 1
  occ
}

# ---------- CORRELATION (BACKGROUND-BASED; terra) ----------
correlation_cluster_selection <- function(env, outdir,
                                          cor_cut_height = 0.6,
                                          n_bg = 5000) {
  
  bg_vals <- spatSample(env, size = n_bg, na.rm = TRUE, as.df = TRUE)
  bg_vals <- na.omit(bg_vals)
  
  stopifnot(nrow(bg_vals) > 10)
  
  cor_mat <- cor(bg_vals)
  
  png(file.path(outdir, "01_correlation_plot.png"), 3000, 3000, res = 300)
  corrplot(cor_mat, method = "color", type = "upper")
  dev.off()
  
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
}

# ---------- VIF (BACKGROUND-BASED; terra + usdm) ----------
vif_filter_selection <- function(env_subset, vif_threshold = 10, outdir = NULL, n_bg = 5000) {
  
  bg_vals <- spatSample(env_subset, size = n_bg, na.rm = TRUE, as.df = TRUE)
  bg_vals <- na.omit(bg_vals)
  
  # if too few rows for VIF, return all variables (do not crash)
  if (nrow(bg_vals) < 10) {
    warning("⚠ Too few background samples for VIF. Skipping VIF and keeping all variables.")
    final_vars <- names(env_subset)
    if (!is.null(outdir)) {
      write.csv(data.frame(final_vars),
                file.path(outdir, "04_final_vars_after_vif.csv"),
                row.names = FALSE)
    }
    return(final_vars)
  }
  
  vif_res <- vifstep(bg_vals, th = vif_threshold)
  final_vars <- vif_res@results$Variables
  
  if (!is.null(outdir)) {
    write.csv(data.frame(final_vars),
              file.path(outdir, "04_final_vars_after_vif.csv"),
              row.names = FALSE)
  }
  
  final_vars
}

# ---------- SDM FIT (FIXED: terra -> raster) ----------
fit_ensemble <- function(occ, env_spat, bg_n = 1000, cv_folds = 5, methods = c("rf","brt","glm")) {
  
  # CRITICAL: sdm uses raster::Raster* internally
  env_raster <- raster::stack(terra::rast(env_spat))
  
  # safety check
  if (nlayers(env_raster) == 0) stop("❌ env_raster has 0 layers after conversion. Check env_spat.")
  
  sdm_data <- sdmData(
    species ~ .,
    train = occ,
    predictors = env_raster,
    bg = list(method = "gRandom", n = bg_n)
  )
  
  model <- sdm(
    species ~ .,
    data = sdm_data,
    methods = methods,
    replication = "cv",
    cv.folds = cv_folds
  )
  
  list(model = model, data = sdm_data, predictors = env_raster)
}

# ---------- PREDICT (use raster::stack too) ----------
ensemble_predict_uncertainty <- function(model, env_spat) {
  env_raster <- raster::stack(terra::rast(env_spat))
  
  p <- predict(
    model,
    env_raster,
    statistic = c("mean", "sd", "quantile"),
    quantiles = c(0.025, 0.975)
  )
  names(p) <- c("mean","sd","q025","q975")
  
  # convert back to terra for writing GeoTIFF easily
  terra::rast(p)
}

binary_map <- function(r, tau) {
  classify(r, matrix(c(-Inf,tau,0, tau,Inf,1), ncol=3, byrow=TRUE))
}

#=============================#
# 3) LOAD ENV + OCCURRENCES
#=============================#

env_present <- load_env_stack(env_present_path)
occ <- prepare_occurrences(occurrence_csv, env_present)

#=============================#
# 3b) HOST MASK (terra)
#=============================#

cocoa_aligned   <- align_to_ref(cocoa,   env_present[[1]])
cassava_aligned <- align_to_ref(cassava, env_present[[1]])

host_mask <- (cocoa_aligned > 0) | (cassava_aligned > 0)
env_host  <- mask(env_present, host_mask)

#=============================#
# 3c) DEBUG PLOTS (occurrences over env + host mask)
#=============================#

occ_v <- terra::vect(occ)
r0 <- env_present[[1]]

png(file.path(outdir, "DEBUG_occurrences_over_env.png"),
    width = 2000, height = 1600, res = 200)
plot(r0, main = paste("Occurrences over", names(r0)))
points(occ_v, pch = 20, col = "red", cex = 0.6)
dev.off()

png(file.path(outdir, "DEBUG_occurrences_over_host_mask.png"),
    width = 2000, height = 1600, res = 200)
plot(host_mask, main = "Host mask (cocoa OR cassava)")
points(occ_v, pch = 20, col = "blue", cex = 0.6)
dev.off()

# Optional: quick text diagnostics
cat("\nNon-NA extract rows at occurrences (first env layer):\n")
tmp_ex <- terra::extract(env_present[[1]], occ_v)
cat("Non-NA rows:", sum(!is.na(tmp_ex[,2])), " / ", nrow(tmp_ex), "\n")

#=============================#
# 4) CORRELATION (HOST-CONSTRAINED, BACKGROUND-BASED)
#=============================#

# IMPORTANT:
# - env_host is ONLY used to define the environmental space
# - occurrences are NOT filtered here

selected_vars_cor <- correlation_cluster_selection(
  env = env_host,
  outdir = outdir,
  cor_cut_height = cor_cut_height
)

# Always return to FULL env stack for modelling
env_after_cor <- env_present[[selected_vars_cor]]

cat("✔ Correlation-selected variables:", length(selected_vars_cor), "\n")

#=============================#
# 4b) DIAGNOSTIC — OCCURRENCES VS HOST MASK
#=============================#

# Count how many occurrence points fall inside host areas
occ_v <- vect(occ)
host_at_occ <- terra::extract(host_mask, occ_v)[,2]

cat(
  "🔎 Occurrences inside host mask:",
  sum(host_at_occ == 1, na.rm = TRUE),
  "/",
  length(host_at_occ),
  "\n"
)

# This is ONLY a diagnostic — we DO NOT filter occ
#=============================#
# 5) VIF FILTERING (BACKGROUND-BASED, SAFE)
#=============================#

final_vars <- vif_filter_selection(
  env_subset = env_after_cor,
  vif_threshold = vif_threshold,
  outdir = outdir,
  n_bg = 5000
)

# SAFETY NET — NEVER ALLOW EMPTY PREDICTOR SET
if (length(final_vars) == 0) {
  warning("⚠ VIF removed all predictors — falling back to correlation-selected variables.")
  final_vars <- names(env_after_cor)
}

env_final <- env_after_cor[[final_vars]]

if (nlyr(env_final) == 0) {
  stop("❌ env_final has zero layers. Predictor selection failed.")
}

writeLines(
  names(env_final),
  file.path(outdir, "FINAL_PREDICTOR_NAMES.txt")
)

cat("✔ Final predictors used:", nlyr(env_final), "\n")
# =============================
# CONVERT terra → raster (REQUIRED FOR sdm)
# =============================

library(raster)

env_final_raster <- raster::stack(
  lapply(1:nlyr(env_final), function(i) {
    r <- raster::raster(env_final[[i]])
    names(r) <- names(env_final)[i]
    r
  })
)

# HARD CHECK
stopifnot(nlayers(env_final_raster) > 0)

cat("✔ env_final_raster created with",
    nlayers(env_final_raster), "layers\n")

############################################################
# FIX: make env_final disk-backed so sdm() can read it
############################################################

library(raster)
library(sdm)

# 1) WRITE FINAL PREDICTORS TO DISK (CRITICAL)
env_final_dir <- file.path(outdir, "env_final_stack")
dir.create(env_final_dir, showWarnings = FALSE)

env_files <- file.path(
  env_final_dir,
  paste0(names(env_final), ".tif")
)

writeRaster(
  env_final,
  filename = env_files,
  overwrite = TRUE
)

# 2) RELOAD AS raster::stack (sdm REQUIREMENT)
env_final_stack <- stack(env_files)

# sanity check
stopifnot(nlayers(env_final_stack) > 0)

############################################################
# FIT SDM (NOW WORKS)
############################################################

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


############################################################
# 9) MODEL EVALUATION — SAVE CSV + PAPER-READY FIGURES
############################################################

library(dplyr)
library(ggplot2)

# ----------------------------------------------------------
# Evaluation table
# ----------------------------------------------------------
evals <- as.data.frame(getEvaluation(model))

# KEEP your model naming logic (unchanged)
evals$Model <- rep(c("rf", "brt", "glm"), length.out = nrow(evals))

eval_summary <- evals %>%
  group_by(Model) %>%
  summarise(
    Mean_AUC = mean(AUC, na.rm = TRUE),
    SD_AUC   = sd(AUC, na.rm = TRUE),
    Mean_TSS = mean(TSS, na.rm = TRUE),
    SD_TSS   = sd(TSS, na.rm = TRUE),
    .groups = "drop"
  )

print(eval_summary)

# ----------------------------------------------------------
# Save evaluation table
# ----------------------------------------------------------
write.csv(
  eval_summary,
  file.path(outdir, "09_model_evaluation_summary.csv"),
  row.names = FALSE
)

# ----------------------------------------------------------
# AUC boxplot (paper-ready)
# ----------------------------------------------------------
p_auc <- ggplot(evals, aes(x = Model, y = AUC)) +
  geom_boxplot(fill = "#4C72B0", alpha = 0.8, width = 0.6) +
  labs(
    title = "Model performance (AUC)",
    x = "Model",
    y = "AUC"
  ) +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    panel.grid = element_blank()
  )

ggsave(
  filename = file.path(outdir, "09_model_AUC_boxplot.png"),
  plot = p_auc,
  width = 6,
  height = 5,
  dpi = 600
)

ggsave(
  filename = file.path(outdir, "09_model_AUC_boxplot.tiff"),
  plot = p_auc,
  width = 6,
  height = 5,
  dpi = 600,
  compression = "lzw"
)

# ----------------------------------------------------------
# TSS boxplot (paper-ready)
# ----------------------------------------------------------
p_tss <- ggplot(evals, aes(x = Model, y = TSS)) +
  geom_boxplot(fill = "#55A868", alpha = 0.8, width = 0.6) +
  labs(
    title = "Model performance (TSS)",
    x = "Model",
    y = "TSS"
  ) +
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    panel.grid = element_blank()
  )

ggsave(
  filename = file.path(outdir, "09_model_TSS_boxplot.png"),
  plot = p_tss,
  width = 6,
  height = 5,
  dpi = 600
)

ggsave(
  filename = file.path(outdir, "09_model_TSS_boxplot.tiff"),
  plot = p_tss,
  width = 6,
  height = 5,
  dpi = 600,
  compression = "lzw"
)

cat("✅ Model evaluation completed\n")
cat("📁 CSV and high-resolution figures saved to:", outdir, "\n")

############################################################
# 12) RESPONSE CURVES + VARIABLE IMPORTANCE
#     (PAPER-READY, HIGH QUALITY)
############################################################


# ----------------------------------------------------------
# Plot response curves (ALL variables in one figure)
# ----------------------------------------------------------
p_response <- ggplot(
  response_df,
  aes(x = Value, y = Response)
) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    fill = "grey70",
    alpha = 0.4
  ) +
  geom_line(
    colour = "black",
    linewidth = 0.9
  ) +
  facet_wrap(
    ~ variable,
    scales = "free_x",
    ncol = 3
  ) +
  labs(
    x = "Environmental gradient",
    y = "Predicted suitability",
    title = "Marginal response curves of environmental predictors"
  ) +
  theme_bw(base_size = 14) +
  theme(
    strip.background = element_rect(fill = "grey90"),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold", hjust = 0.5),
    panel.grid.minor = element_blank()
  )

# ----------------------------------------------------------
# Save HIGH-QUALITY outputs
# ----------------------------------------------------------
ggsave(
  file.path(outdir, "12_response_curves_ensemble.png"),
  plot = p_response,
  width = 16,
  height = 10,
  dpi = 600
)

ggsave(
  file.path(outdir, "12_response_curves_ensemble.pdf"),
  plot = p_response,
  width = 16,
  height = 10
)


############################################################
# VARIABLE IMPORTANCE — ENSEMBLE PERMUTATION (FINAL)
############################################################

library(terra)
library(ggplot2)

set.seed(42)

# Baseline ensemble mean (present)
baseline_vals <- terra::values(pred_present_mean)

var_imp <- data.frame(
  variable   = names(env_final),
  importance = NA_real_
)

cat("▶ Computing permutation variable importance\n")

for (i in seq_along(env_final)) {
  
  vname <- names(env_final)[i]
  cat("   →", vname, "\n")
  
  # Copy predictors
  env_perm <- env_final
  
  # Permute ONLY non-NA cells
  vvals <- terra::values(env_perm[[vname]])
  idx   <- which(!is.na(vvals))
  
  env_perm[[vname]] <- terra::setValues(
    env_perm[[vname]],
    replace(vvals, idx, sample(vvals[idx]))
  )
  
  # Predict with permuted variable
  pred_perm_raw <- predict(
    model,
    newdata = env_perm
  )
  
  pred_perm_mean <- terra::app(
    pred_perm_raw,
    mean,
    na.rm = TRUE
  )
  
  perm_vals <- terra::values(pred_perm_mean)
  
  ok <- !is.na(baseline_vals) & !is.na(perm_vals)
  
  var_imp$importance[i] <- mean(
    abs(baseline_vals[ok] - perm_vals[ok]),
    na.rm = TRUE
  )
}

# Remove invalid rows
var_imp <- var_imp[is.finite(var_imp$importance), ]

# Normalize to max = 1
var_imp$importance <- var_imp$importance / max(var_imp$importance)

# Order
var_imp <- var_imp[order(var_imp$importance, decreasing = TRUE), ]

# ----------------------------------------------------------
# Save table
# ----------------------------------------------------------
write.csv(
  var_imp,
  file.path(outdir, "13_variable_importance_permutation_ensemble.csv"),
  row.names = FALSE
)

# ----------------------------------------------------------
# Plot (paper-ready)
# ----------------------------------------------------------
p_vi <- ggplot(var_imp,
               aes(x = reorder(variable, importance),
                   y = importance)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  labs(
    x = "Predictor",
    y = "Relative importance",
    title = "Permutation variable importance (ensemble)"
  ) +
  theme_bw(base_size = 14)

ggsave(
  file.path(outdir, "13_variable_importance_permutation_ensemble.png"),
  p_vi,
  width = 8,
  height = 6,
  dpi = 600
)

ggsave(
  file.path(outdir, "13_variable_importance_permutation_ensemble.pdf"),
  p_vi,
  width = 8,
  height = 6
)

cat("✅ Variable importance computed and plotted successfully\n")
##


##########################################################
############################################################
# DONE — THIS IS THE CORRECT SDM + CV WORKFLOW
############################################################
#-----------------------------------------------------------
# 5) QUICK VISUAL CHECK (OPTIONAL)
#-----------------------------------------------------------
op <- par(no.readonly = TRUE)
par(mar = c(5, 9, 3, 2))

barplot(
  sort(vi_all@varImportance[,1]),
  horiz = TRUE,
  las = 1,
  col = "steelblue",
  main = "Overall Variable Importance (Permutation)"
)

par(op)

############################################################
# DONE — THIS IS THE CORRECT SDM WORKFLOW
############################################################
############################################################
# DONE
############################################################


############################################################
# 10) RESPONSE CURVES (CLIMATE RESPONSE FUNCTIONS)
############################################################

# Create output directory
resp_dir <- file.path(outdir, "RESPONSE_CURVES")
dir.create(resp_dir, showWarnings = FALSE)

# --- Mean response curves across all models ---
png(
  file.path(resp_dir, "response_curves_mean.png"),
  width = 3000, height = 3000, res = 300
)
rc_mean <- response(
  model,
  predictors = env_final_stack,
  method = "mean"   # ensemble mean response
)
dev.off()

# --- Response curves by algorithm (recommended for papers) ---
for (m in methods) {
  
  png(
    file.path(resp_dir, paste0("response_curves_", m, ".png")),
    width = 3000, height = 3000, res = 300
  )
  
  response(
    model,
    predictors = env_final_stack,
    modelID = getModelId(model, model = m)
  )
  
  dev.off()
}

cat("✅ Response curves generated\n")
############################################################
# 7) PREDICT PRESENT — RAW MODEL OUTPUTS (FIXED)
############################################################

# Predict ALL individual model outputs (NO statistics here)
pred_models <- predict(
  model,
  newdata = env_final_stack
)

# Inspect what we got
cat("Number of model layers:", terra::nlyr(pred_models), "\n")
print(names(pred_models))

# Save raw model predictions (optional but good for debugging)
writeRaster(
  pred_models,
  file.path(outdir, "07_present_raw_model_predictions.tif"),
  overwrite = TRUE
)

# ============================================================
# 8) ENSEMBLE SUMMARY (FIXED, TERR A-COMPATIBLE)
# ============================================================

############################################################
# 10) PRESENT CLIMATE SUITABILITY — ENSEMBLE (SAVED SEPARATELY)
############################################################

# ---- Predict all model outputs (CV runs, algorithms) ----
pred_present_raw <- predict(
  model,
  newdata = env_final
)

cat("✔ Number of raw model layers:",
    terra::nlyr(pred_present_raw), "\n")

# ---- Ensemble summaries ----
pred_present_mean <- terra::app(
  pred_present_raw,
  mean,
  na.rm = TRUE
)

pred_present_sd <- terra::app(
  pred_present_raw,
  sd,
  na.rm = TRUE
)

pred_present_q025 <- terra::app(
  pred_present_raw,
  function(x) stats::quantile(x, probs = 0.025, na.rm = TRUE)
)

pred_present_q975 <- terra::app(
  pred_present_raw,
  function(x) stats::quantile(x, probs = 0.975, na.rm = TRUE)
)

# ---- Save EACH layer separately (NO STACKS) ----
writeRaster(
  pred_present_mean,
  file.path(outdir, "PRESENT_suitability_mean.tif"),
  overwrite = TRUE
)

writeRaster(
  pred_present_sd,
  file.path(outdir, "PRESENT_suitability_sd.tif"),
  overwrite = TRUE
)

writeRaster(
  pred_present_q025,
  file.path(outdir, "PRESENT_suitability_q025.tif"),
  overwrite = TRUE
)

writeRaster(
  pred_present_q975,
  file.path(outdir, "PRESENT_suitability_q975.tif"),
  overwrite = TRUE
)

cat("✅ Present climate suitability saved as individual rasters\n")
cat("✅ Ensemble prediction completed\n")
cat("📁 File written:", file.path(outdir, "08_present_ensemble_uncertainty.tif"), "\n")
#=============================#
# 9) THRESHOLDING (PRESENT)
#=============================#


tau_present <- stats::quantile(
  terra::values(pred_ensemble[["mean"]], na.rm = TRUE),
  probs = 0.5,
  na.rm = TRUE
)

cat("✔ tau_present (median suitability):", tau_present, "\n")


binary_present <- terra::classify(
  pred_ensemble[["mean"]],
  matrix(c(-Inf, tau_present, 0,
           tau_present, Inf, 1),
         ncol = 3, byrow = TRUE)
)

writeRaster(
  binary_present,
  file.path(outdir, "09_present_binary_tau50.tif"),
  overwrite = TRUE
)

plot(pred_ensemble[["mean"]],
     main = "Mean Suitability (Ensemble)")

plot(binary_present,
     main = "Binary Suitability (tau = median)",
     col = c("grey90", "darkred"))
#=============================#
# 9) CROP-WEIGHTED EXPOSURE (PRESENT)
#=============================#

# Align crops to ensemble mean suitability grid
cocoa_aligned <- terra::resample(
  cocoa,
  pred_ensemble[["mean"]],
  method = "bilinear"
)

cassava_aligned <- terra::resample(
  cassava,
  pred_ensemble[["mean"]],
  method = "bilinear"
)

# Total crop area (cocoa + cassava)
crop_total <- cocoa_aligned + cassava_aligned

# Binary suitability must be based on ensemble mean
binary_present <- terra::classify(
  pred_ensemble[["mean"]],
  matrix(c(-Inf, tau_present, 0,
           tau_present, Inf, 1),
         ncol = 3, byrow = TRUE)
)

# Crop-weighted exposure
present_exposure <- terra::global(
  binary_present * crop_total,
  fun = "sum",
  na.rm = TRUE
)[1,1]

# Save
write.csv(
  data.frame(present_exposure = present_exposure),
  file.path(outdir, "09_present_crop_exposure.csv"),
  row.names = FALSE
)

cat("✅ Present crop-weighted exposure:", present_exposure, "\n")

plot(pred_ensemble[["mean"]], main = "Ensemble mean suitability (present)")
plot(binary_present, main = "Binary suitability (present)")
plot(crop_total, main = "Total crop area (cocoa + cassava)")

############################################################
# 11) FUTURE CLIMATE SUITABILITY & CHANGE (FIXED BY BIO-ID)
#     - Works even if future filenames are "Bio1_CMCC_85_2040_79.tif"
#     - Renames layers to bio1..bio35 using BIO number from filename
############################################################

# ---- helper: extract bio index from filename ----
get_bio_name <- function(f) {
  bn <- basename(f)
  
  # capture BIO number from patterns like "BIO1", "Bio1", "bio_01", "bioclim11" etc.
  m <- regexpr("(?i)bio\\s*[_-]*\\s*0*([0-9]{1,2})", bn, perl = TRUE)
  if (m[1] == -1) return(NA_character_)
  
  hit <- regmatches(bn, m)
  num <- sub("(?i)bio\\s*[_-]*\\s*0*", "", hit, perl = TRUE)   # keep only digits
  num <- suppressWarnings(as.integer(num))
  
  if (is.na(num) || num < 1 || num > 60) return(NA_character_) # allow >35 just in case
  paste0("bio", num)
}

future_results <- list()
train_vars <- names(env_final)   # e.g. bio11, bio13, ...

cat("✔ Training predictors used:\n")
print(train_vars)

for (ssp in names(env_future_paths)) {
  cat("\n➡ Processing SSP:", ssp, "\n")
  
  for (period in names(env_future_paths[[ssp]])) {
    cat("▶ Predicting:", ssp, period, "\n")
    
    # output folder (avoid overwriting)
    out_future_dir <- file.path(outdir, "FUTURE", ssp, period)
    dir.create(out_future_dir, recursive = TRUE, showWarnings = FALSE)
    
    # -------------------------------------------------------
    # 1) list future rasters
    # -------------------------------------------------------
    fut_files <- list.files(
      env_future_paths[[ssp]][[period]],
      pattern = "\\.tif$",
      full.names = TRUE
    )
    if (length(fut_files) == 0) stop("❌ No .tif files in: ", env_future_paths[[ssp]][[period]])
    
    # -------------------------------------------------------
    # 2) map each file to canonical bio# name
    # -------------------------------------------------------
    bio_names <- vapply(fut_files, get_bio_name, character(1))
    
    # remove files where BIO id not detected
    keep <- !is.na(bio_names)
    if (!any(keep)) {
      stop("❌ Could not detect BIO numbers from filenames in: ", env_future_paths[[ssp]][[period]])
    }
    fut_files <- fut_files[keep]
    bio_names <- bio_names[keep]
    
    # if duplicates exist (e.g. two models for same bio), keep first
    dup <- duplicated(bio_names)
    if (any(dup)) {
      cat("⚠ Duplicate BIO variables detected in future folder; keeping first occurrence for:\n")
      print(unique(bio_names[dup]))
      fut_files <- fut_files[!dup]
      bio_names <- bio_names[!dup]
    }
    
    # -------------------------------------------------------
    # 3) load and rename layers to bio#
    # -------------------------------------------------------
    env_future_all <- rast(fut_files)
    names(env_future_all) <- bio_names
    
    # -------------------------------------------------------
    # 4) HARD CHECK: ensure all training predictors exist
    # -------------------------------------------------------
    missing <- setdiff(train_vars, names(env_future_all))
    if (length(missing) > 0) {
      stop(
        "❌ Future folder missing predictors needed by model:\n",
        paste(missing, collapse = ", "),
        "\nFolder: ", env_future_paths[[ssp]][[period]]
      )
    }
    
    # subset to EXACT predictors used in training, in correct order
    env_future <- env_future_all[[train_vars]]
    
    # -------------------------------------------------------
    # 5) align geometry (match present grid)
    # -------------------------------------------------------
    env_future <- resample(env_future, env_final[[1]])
    
    # -------------------------------------------------------
    # 6) predict (raw)
    # -------------------------------------------------------
    pred_future_raw <- predict(model, newdata = env_future)
    cat("   ✔ Raw future layers:", terra::nlyr(pred_future_raw), "\n")
    
    # -------------------------------------------------------
    # 7) future ensemble mean
    # -------------------------------------------------------
    pred_future_mean <- terra::app(pred_future_raw, mean, na.rm = TRUE)
    
    # delta (future - present)
    delta_suitability <- pred_future_mean - pred_present_mean
    
    # -------------------------------------------------------
    # 8) save rasters (separate, no stacks)
    # -------------------------------------------------------
    writeRaster(
      pred_future_mean,
      file.path(out_future_dir, paste0("FUTURE_", ssp, "_", period, "_mean.tif")),
      overwrite = TRUE
    )
    
    writeRaster(
      delta_suitability,
      file.path(out_future_dir, paste0("DELTA_", ssp, "_", period, "_minus_present.tif")),
      overwrite = TRUE
    )
    
    # -------------------------------------------------------
    # 9) summary table values
    # -------------------------------------------------------
    Mean_Present <- mean(terra::values(pred_present_mean), na.rm = TRUE)
    Mean_Future  <- mean(terra::values(pred_future_mean),  na.rm = TRUE)
    Delta_Mean   <- Mean_Future - Mean_Present
    
    future_results[[paste(ssp, period, sep = "_")]] <- data.frame(
      SSP = ssp,
      Period = period,
      Mean_Present = Mean_Present,
      Mean_Future  = Mean_Future,
      Delta_Mean   = Delta_Mean
    )
  }
}

# save summary
future_results_df <- dplyr::bind_rows(future_results)
write.csv(
  future_results_df,
  file.path(outdir, "11_future_climate_suitability_summary.csv"),
  row.names = FALSE
)

cat("\n✅ FUTURE CLIMATE ANALYSIS COMPLETED\n")
cat("📁 Outputs written to:", file.path(outdir, "FUTURE"), "\n")

#=============================#
# 12) UNCERTAINTY BOUNDS (GLOBAL)
#=============================#

uncertainty_summary <- data.frame(
  mean = global(pred_present$mean * crop_total, "sum", na.rm = TRUE)[1,1],
  low  = global(pred_present$q025 * crop_total, "sum", na.rm = TRUE)[1,1],
  high = global(pred_present$q975 * crop_total, "sum", na.rm = TRUE)[1,1]
)

write.csv(
  uncertainty_summary,
  file.path(outdir, "12_present_uncertainty_bounds.csv"),
  row.names = FALSE
)

#=============================#
# 13) THRESHOLD SENSITIVITY
#=============================#

taus <- seq(0.4, 0.7, by = 0.05)

sensitivity <- lapply(taus, function(tau) {
  
  bin <- classify(
    pred_present$mean,
    matrix(c(-Inf, tau, 0,
             tau, Inf, 1),
           ncol = 3, byrow = TRUE)
  )
  
  exp <- global(bin * crop_total, "sum", na.rm = TRUE)[1,1]
  
  data.frame(tau = tau, exposure = exp)
})

sensitivity_df <- bind_rows(sensitivity)

write.csv(
  sensitivity_df,
  file.path(outdir, "13_threshold_sensitivity.csv"),
  row.names = FALSE
)

cat("\n✅ FULL ANALYSIS COMPLETE\n")
cat("📁 Outputs written to:", outdir, "\n")



############################################################
# END
############################################################

############################################################
# 11) FUTURE CLIMATE SUITABILITY & CHANGE (ROBUST)
############################################################
############################################################
# 12) RESPONSE CURVES — FIXED (Value / Response columns)
############################################################

library(ggplot2)
library(dplyr)

# ----------------------------------------------------------
# Extract response curves
# ----------------------------------------------------------
response_data <- rcurve(model)
response_df <- as.data.frame(response_data$data)

# Save raw response data
write.csv(
  response_df,
  file.path(outdir, "12_response_curves_data.csv"),
  row.names = FALSE
)

# ----------------------------------------------------------
# Sanity check
# ----------------------------------------------------------
required_cols <- c("Value", "Response", "variable")
missing_cols <- setdiff(required_cols, names(response_df))

if (length(missing_cols) > 0) {
  stop("❌ Missing required columns: ",
       paste(missing_cols, collapse = ", "))
}

cat("✔ Response curve columns detected correctly\n")

# ----------------------------------------------------------
# Clean data
# ----------------------------------------------------------
response_df <- response_df %>%
  filter(
    is.finite(Value),
    is.finite(Response)
  )

# ----------------------------------------------------------
# RESPONSE CURVES PLOT (ALL VARIABLES, ONE FIGURE)
# ----------------------------------------------------------
p_response <- ggplot(
  response_df,
  aes(x = Value, y = Response)
) +
  geom_line(
    colour = "steelblue",
    linewidth = 0.9
  ) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    fill = "steelblue",
    alpha = 0.25
  ) +
  facet_wrap(
    ~ variable,
    scales = "free_x",
    ncol = 3
  ) +
  labs(
    x = "Environmental gradient",
    y = "Predicted suitability",
    title = "Response curves of environmental predictors"
  ) +
  theme_bw(base_size = 14) +
  theme(
    strip.background = element_rect(fill = "grey90"),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

# ----------------------------------------------------------
# SAVE — HIGH QUALITY (JOURNAL READY)
# ----------------------------------------------------------
ggsave(
  filename = file.path(outdir, "12_response_curves_ensemble.png"),
  plot = p_response,
  width = 16,
  height = 10,
  dpi = 600
)

ggsave(
  filename = file.path(outdir, "12_response_curves_ensemble.pdf"),
  plot = p_response,
  width = 16,
  height = 10
)

cat("✅ Response curves plotted and saved successfully\n")
########

