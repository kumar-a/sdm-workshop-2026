## +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
## Author: Abhishek Kumar
## Affiliation: ICAR NBPGR, New Delhi
## Email: abhikumar.pu@gmail.com
## Date: 2026-05-26
## +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

# SECTION 1: ENVIRONMENT SETUP & DEPENDENCY MANAGEMENT
# -------------------------------------------------------------------

## Install pacman (package manager) if it is not already installed
if (!require("pacman")) install.packages("pacman")

## Define names of required packages for data handling, spatial analysis, and SDM
package_names <- c(
  "base",      # Core R functionality
  "biomod2",   # Framework for ensemble species distribution modelling
  "sf",        # Simple Features: handling vector data (shapefiles, geopackages)
  "terra",     # Handling spatio-raster and vector data efficiently
  "tidyverse"  # Collection of packages for data manipulation (dplyr) and plotting (ggplot2)
)

## Load all listed packages simultaneously; install them automatically if missing
pacman::p_load(
  package_names, character.only = TRUE
)

## Custom function to retrieve and format package version numbers
PackVer <- function(x){
  packageVersion(x) |>  
    as.character()
}

## Check, verify, and print package versions in a clean markdown-ready table format
tibble(
  packages = package_names,
  version = sapply(package_names, 
                   PackVer)
) |>
  mutate(packages = paste0(
    "`", packages, "`"
  ))

## +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

# SECTION 2: IMPORTING AND VISUALIZING SPATIAL DATA
# -------------------------------------------------------------------

# Read CSV containing species presence/occurrence coordinates
sp_data <- read.csv("data/sp_occ.csv")

# Quick preview of the first 4 rows of occurrence data
head(sp_data, 4)

# Read the study area boundary (Sikkim) from a Geopackage vector file
sikkim <- st_read(
  "data/sikkim.gpkg", 
  quiet = TRUE # Suppresses geometry type and projection printouts
)

# Convert the flat data frame of coordinates into a spatial 'sf' object
occ_sf <- st_as_sf(
  sp_data,
  coords = c("lon", "lat"), # Column names for coordinates
  crs = 4326                # Set Coordinate Reference System to WGS 84
)

# Generate a basic validation map of the study area and occurrence points
ggplot() +
  geom_sf(data = sikkim) +                         # Plot base map of Sikkim
  geom_sf(data = occ_sf, color = "red") +          # Overlay occurrence points in red
  theme_void()                                     # Strip background grid and axes

## +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

# SECTION 3: LOADING ENVIRONMENTAL RASTER PREDICTORS
# -------------------------------------------------------------------

# Load current baseline bioclimatic variables (e.g., WorldClim/CHELSA raster stack)
bio_current <- rast("data/bio_current.tif")

# Load future projected bioclimatic variables (GFDL-ESM4 model, SSP5-8.5 high-emission scenario)
bio_future <- rast("data/bio_future.tif")

# Plot current climate layers organized in a 4-column x 2-row grid for inspection
plot(bio_current, nc = 4, nr = 2)

## +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

# SECTION 4: biomod2 DATA FORMATTING & PSEUDO-ABSENCE SELECTION
# -------------------------------------------------------------------

# Standardize and format data specifically for the biomod2 modeling pipeline
sp_format <- BIOMOD_FormatingData(
  resp.name = "my.sp",                 # Name of target species
  resp.var = sp_data[, "my.sp"],       # Binary response variable vector (1s for presence)
  resp.xy = sp_data[, c("lon", "lat")],# Corresponding spatial coordinates
  expl.var = bio_current,              # Explanatory environmental raster layers
  dir.name = ".",                      # Root directory for saving results
  data.type = "binary",                # Data profile type
  
  ## Pseudo-Absence (PA) Configuration
  PA.strategy = "random",              # Select background/pseudo-absence points randomly
  PA.nb.absences = 500,                # Generate 500 PA points per run
  PA.nb.rep = 3,                       # Perform 3 independent PA selection replicates
  filter.raster = TRUE,                # Filter out duplicate presence points within the same cell
  seed.val = 202605                    # Set random seed for reproducibility
)

# Extract and plot generated Pseudo-Absence datasets across the replicates
bind_cols(
  sp_format@coord,
  sp_format@PA.table
) |>
  pivot_longer(
    cols = starts_with("PA")
  ) |>
  filter(value == TRUE) |>              # Retain points selected as true PAs in that run
  ggplot(aes(x, y)) +
  geom_point(alpha = 0.5) +
  facet_wrap(~name) +                  # Separate plots for PA1, PA2, and PA3
  theme_void(base_size = 16)

## +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

# SECTION 5: MODEL CALIBRATION, EVALUATION, & DIAGNOSTICS
# -------------------------------------------------------------------

# Run single-model SDM training using calibrated algorithm(s)
sp_model <- BIOMOD_Modeling(
  bm.format = sp_format, 
  modeling.id = "all",                 # ID tag for the modeling run
  models = c("MAXNET"),                # Choose Maxent software implementation in R
  CV.strategy = "random",              # Random cross-validation split strategy
  CV.nb.rep = 3,                       # 3-fold cross-validation runs
  CV.perc = 0.7,                       # Train on 70% data, validate/test on 30% data
  CV.do.full.models = FALSE,           # Skip training a model with 100% data (no CV split)
  metric.eval = c("AUCroc"),           # Evaluation metric: Area Under the ROC Curve
  var.import = 3,                      # Number of permutations to compute variable importance
  seed.val = 202605,                   # Set seed for reproducible CV splits
  do.progress = FALSE                  # Suppress progress bar printout
)

## Extract and save model performance evaluation scores (AUC values) to CSV
get_evaluations(sp_model) |>
  write.csv(file = paste0("output/eval_scores.csv"),
            row.names = FALSE)

## Extract and save environmental variable contribution weights to CSV
get_variables_importance(sp_model) |>
  write.csv(file = paste0("output/var_imp.csv"),
            row.names = FALSE)

## Generate and save raw marginal response curves data to CSV
bm_PlotResponseCurves(bm.out = sp_model, 
                      models.chosen = "all",
                      do.plot = FALSE,         # Do not display plot in RStudio window
                      do.progress = FALSE)$tab |>
  write.csv(file = paste0("output/resp_curve.csv"),
            row.names = FALSE)

## +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

# SECTION 6: DIAGNOSTIC PLOTTING (EVALUATION, IMPORTANCE, RESPONSES)
# -------------------------------------------------------------------

# Plot Calibration vs. Validation AUC scores across all modeling runs
read.csv("output/eval_scores.csv") |>
  select(PA, calibration, validation) |>
  pivot_longer(cols = c(calibration, validation)) |>
  ggplot(aes(x = name, y = value, fill = name)) +
  geom_hline(yintercept = 0.7, linetype = 2) + # Baseline threshold for acceptable models
  geom_boxplot(show.legend = FALSE) +
  labs(x = "", y = "AUCroc") +
  theme_bw(base_size = 16)

# Plot relative importance scores for each environmental predictor variable
read.csv("output/var_imp.csv") |>
  ggplot(aes(x = reorder(expl.var, -var.imp), # Order predictors from high to low impact
             y = var.imp)) +
  geom_boxplot(fill = "lightgrey") +
  theme_classic(base_size = 14) +
  theme(axis.title = element_blank())

# Plot response curves using Generalized Additive Models (GAM) smoothing
read.csv("output/resp_curve.csv") |>
  mutate(expl.name = factor(           # Order specific bioclimatic factors sequentially
    expl.name, paste0("bio", c(1, 4:6, 12:15))
  )) |>
  ggplot(aes(x = expl.val, y = pred.val)) +
  geom_line(aes(group = pred.name), color = "grey") + # Raw individual run response curves
  geom_smooth(method = "gam") +                       # Overall smoothed trend line
  facet_wrap(~expl.name, scales = "free_x", ncol = 4) + # Multi-panel grid layout
  theme_bw(base_size = 12)

## +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

# SECTION 7: SPATIAL PROJECTIONS (HABITAT SUITABILITY MAPS)
# -------------------------------------------------------------------

# Project single models onto current environmental conditions
sp_proj_current <- BIOMOD_Projection(
  bm.mod = sp_model,
  proj.name = "current",
  new.env = bio_current,
  models.chosen = "all"
)

# Read, process, and map current habitat projections across runs
paste0("my.sp/proj_current/", 
       "proj_current_my.sp.tif") |>
  rast() |>
  as.data.frame(xy = TRUE) |>
  pivot_longer(cols = -c(x, y)) |>
  mutate(name = gsub("my.sp_|_MAXNET", "", name)) |> # Clean run labels for plot
  ggplot() +
  geom_raster(aes(x, y, fill = value)) +
  geom_sf(data = sikkim, fill = NA, color = "white") +
  scale_fill_viridis_c() +             # High-contrast, colorblind-friendly palette
  facet_wrap(~name) +
  theme_void(base_size = 14)

# Project single models onto future environmental scenarios (climate change projection)
sp_proj_future <- BIOMOD_Projection(
  bm.mod = sp_model,
  proj.name = "future",
  new.env = bio_future,
  models.chosen = "all"
)

# Read, process, and map future habitat projections across runs
paste0("my.sp/proj_future/",
       "proj_future_my.sp.tif") |>
  rast() |>
  as.data.frame(xy = TRUE) |>
  pivot_longer(cols = -c(x, y)) |>
  mutate(name = gsub("my.sp_|_MAXNET", "", name)) |>
  ggplot() +
  geom_raster(aes(x, y, fill = value)) +
  geom_sf(data = sikkim, fill = NA, color = "white") +
  scale_fill_viridis_c() +
  facet_wrap(~name) +
  theme_void(base_size = 14)

## +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

# SECTION 8: ENSEMBLE MODELING AND ENSEMBLE FORECASTING
# -------------------------------------------------------------------

# Build an Ensemble model combining single models weighted by execution metrics
sp_model_ens <- BIOMOD_EnsembleModeling(
  bm.mod = sp_model, 
  models.chosen = "all",
  em.by = "all",                       # Merge all repetitions and PAs together
  em.algo = c("EMwmean"),              # Weighted Mean strategy based on evaluation scores
  metric.select = c("AUCroc"),         # Filter models to include based on AUC
  metric.select.thresh = c(0.7),       # Exclude any model run with an AUC < 0.7
  metric.eval = c("AUCroc"),           # Evaluate the resulting ensemble with AUC
  var.import = 1,                      # Calculate variable importance for ensemble
  seed.val = 2026,
  do.progress = FALSE
)

# Project Ensemble Model onto current climate space
sp_ens_proj_current <- BIOMOD_EnsembleForecasting(
  bm.em = sp_model_ens, 
  proj.name = "current",
  new.env = bio_current, 
  models.chosen = "all", 
  metric.binary = "all",               # Generate presence/absence binary maps automatically
  metric.filter = "all"                # Generate filtered habitat suitability layers
)

# Map current ensemble habitat suitability
paste0("my.sp/proj_current/", "proj_current_my.sp_ensemble.tif") |> 
  rast() |>
  as.data.frame(xy = TRUE) |>
  rename("z" = 3) |>
  ggplot() +
  geom_raster(aes(x, y, fill = z)) +
  geom_sf(data = sikkim, fill = NA, color = "white") +
  scale_fill_viridis_c() +
  theme_void(base_size = 14)

# Project Ensemble Model onto future climate space
sp_ens_proj_future <- BIOMOD_EnsembleForecasting(
  bm.em = sp_model_ens, 
  proj.name = "future",
  new.env = bio_future, 
  models.chosen = "all", 
  metric.binary = "all", 
  metric.filter = "all"
)

# Map future ensemble habitat suitability
paste0("my.sp/proj_future/", "proj_future_my.sp_ensemble.tif") |>
  rast() |>
  as.data.frame(xy = TRUE) |>
  rename("z" = 3) |>
  ggplot() +
  geom_raster(aes(x, y, fill = z)) +
  geom_sf(data = sikkim, fill = NA, color = "white") +
  scale_fill_viridis_c() +
  theme_void(base_size = 14)

## +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

# SECTION 9: RANGE SIZE VARIATION & DISTRIBUTION SHIFT ANALYSIS
# -------------------------------------------------------------------

# Quantify geographical range dynamics (Gains, Losses, Stability) between eras
sp_range_size <- BIOMOD_RangeSize(
  proj.current = sp_ens_proj_current, 
  proj.future = sp_ens_proj_future,
  metric.binary = "AUCroc"             # Extract binary maps built using the optimized AUC threshold
)

## Save spatial raster output of pixel-by-pixel range changes
writeRaster(sp_range_size@Diff.By.Pixel,
            "output/sp_range_change.tif",
            overwrite = TRUE)

## Save tabular overview statistics of range change to CSV
write.csv(sp_range_size@Compt.By.Models,
          "output/sp_range_change.csv",
          row.names = FALSE)

# Map categorical spatial range changes (Lost, Kept, Gained, Unsuitable)
rast("output/sp_range_change.tif") |> 
  as.data.frame(xy = TRUE) |>
  rename("z" = 3) |>
  mutate(z = case_when(
    z == -2 ~ "Lost",                  # Suitable current -> Unsuitable future
    z == -1 ~ "Suitable",              # Stable presence: Suitable current & future
    z ==  0 ~ "Unsuitable",            # Stable absence: Unsuitable current & future
    z ==  1 ~ "Gain"                   # Unsuitable current -> Suitable future
  )) |>
  ggplot() +
  geom_raster(aes(x, y, fill = z)) +
  geom_sf(data = sikkim, fill = NA, color = "black") +
  scale_fill_manual(
    name = "Change",
    values = c("#018571", "#a6611a", "#80cdc1", "#f5f5f5") # Distinct biogeographical color codes
  ) +
  theme_void(base_size = 14)

# Plot absolute pixel counts summarizing absolute changes in habitat states
read.csv("output/sp_range_change.csv") |>
  select(Loss, Stable_Abs, Stable_Pres, Gain) |>
  pivot_longer(cols = everything()) |>
  ggplot(aes(x = value, y = name)) +
  geom_bar(aes(fill = name), stat = "identity", width = 0.7, show.legend = FALSE) +
  scale_fill_manual(values = c("#018571", "#a6611a", "grey", "#80cdc1")) +
  labs(x = "Pixels", y = "") +
  theme_minimal(base_size = 14)

# Plot percentage-based indices showcasing net Species Range Change indicators
read.csv("output/sp_range_change.csv") |>
  select(PercLoss, PercGain, SpeciesRangeChange) |>
  pivot_longer(cols = everything()) |>
  ggplot(aes(x = value, y = name)) +
  geom_bar(aes(fill = name), stat = "identity", width = 0.7, show.legend = FALSE) +
  scale_fill_manual(values = c("#018571", "#a6611a", "#80cdc1")) +
  labs(x = "Pixels (%)", y = "") +
  theme_minimal(base_size = 14)

## +++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++