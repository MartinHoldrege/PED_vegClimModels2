# Purpose:
# Blend the predictions of two biomass models: one fit to the non-forest part
# of a data version and one fit to the forest part (e.g. herbaceous models fit
# to d10.1 and d10.2):
#   biomass = w * forest model + (1 - w) * non-forest model
# where w, the weight on the forest model, depends on the blend's weight type
# (model_specs blend `weight`; blend_weight_raster()):
# - "forest_prob" (e.g. m21.1): from the forest classification model's
#   probability of forest (blend_weight()): 0 below score_low, 1 above
#   score_high, and linear in between, through 0.5 at the forest threshold.
#   These are the weights used to blend the two tree cover models
#   (Cover/Fit/04_combine_tree.R).
# - "tree_cover" (e.g. m21.2): the modeled tree cover as a fraction, so the
#   non-forest model also stands for the space between trees in forests.
# Both come from the modeled cover the biomass models were predicted with
# (data_specs cover_vmc). Every layer (predicted_totalBio, cover-weighted,
# potential) is blended with the same weight.
#
# A blend is a data version with a data_specs `blend` entry (the non-forest
# and forest data versions, e.g. d10.12) and a model version with a
# model_specs `blend` entry (the model version fit to each, and the weight
# type, e.g. m21.2); both components use the blend's purer version
# (blend_component_suffixes()).
#
# Climates: those Fit/02_predict_rasters.R predicts with modeled cover
# (current, gridMET, and each GCM of each RCP and period), each blended with
# the weight for the same climate (for the futures, the same GCM).
#
# Inputs:
#   component predictions - Fit/02_predict_rasters.R
#     (load_pred_raster())
#   fitted component models (their cover_vmc) - Fit/01_fit_model_hw.R
#   "forest_prob": forest classification predictions -
#     Cover/Fit/03_predict_raster.R (cover_pred_path());
#     combined_tree_<tree vmc>_blend.csv (cutoffs), and the weight layer of
#     combined_tree_<tree vmc>_<current|gridmet>.tif (a check) -
#     Cover/Fit/04_combine_tree.R
#   "tree_cover": combined tree cover - Cover/Fit/04_combine_tree.R
#     (load_modeled_cover())
#   MACA file names (which GCMs) - as in Fit/02_predict_rasters.R
#
# Outputs (Data_processed/BiomassQuantityData/Predictions/; names from
# biomass_pred_path(), e.g. predicted_biomass_herb_d10.12-p04.2-m21.1_cov-
# model_current.tif): the files Fit/02_predict_rasters.R writes for modeled
# cover, so the same reports can read them:
#   ..._current.tif, ..._gridmet.tif   the blended layers
#   ..._<rcp>_<period>.tif             layers <layer>_<gcm>
#   ..._<rcp>_<period>_summary.tif     layers <layer>_min, _median, _max
#   ..._gcm_deltas.csv                 as in 02_predict_rasters.R
# and
#   ..._blend.csv                      the two component models, the weight
#                                      type, and for "forest_prob" the forest
#                                      model and cutoffs used
#
# December, 2026

# dependencies ------------------------------------------------------------

source("Functions/init.R")
source_functions()

# params ------------------------------------------------------------------

if (FALSE) {
  # for testing/development: run these lines by hand, then step through
  opt <- list(vd = "d10.12", vp = "p04.2", vm = "m21.2", model_type = "herb",
              cover_source = "model")
}

vd <- opt$vd
vm <- opt$vm
vp <- opt$vp
model_type <- opt$model_type
# blends are made for modeled cover only, as for gridMET and the futures in
# 02_predict_rasters.R there is no RAP cover
cover_source <- "model"
stopifnot(opt$cover_source == cover_source)

# futures, as in Fit/02_predict_rasters.R
rcps <- c("rcp45", "rcp85")
periods <- "2070-2099"
n_gcms <- 20            # GCMs expected for each RCP and period
clim_dir <- file.path(paths$large, "Data_processed/WallToWallClimateData")

# component models --------------------------------------------------------

suffix <- paste0(model_type, "_", vd, "-", vp, "-", vm)
comp_suffixes <- blend_component_suffixes(model_type, vd, vp, vm)
if (is.null(comp_suffixes)) {
  stop(suffix, " is not a blend (no blend entry in data_specs and model_specs)")
}
print(comp_suffixes)

weight_type <- blend_weight_type(model_type, vm)
cat("Weight on the forest model:", weight_type, "\n")

# both components must have been fit and predicted with the modeled cover of
# the blend (02_predict_rasters.R checks a fit's cover_vmc against its
# predictions)
cover_vmc <- cover_vmc_for_prediction(vd, cover_source)
fit_cover_vmc <- map_chr(comp_suffixes, \(s) load_fit(s)$cover_vmc)
stopifnot(fit_cover_vmc == cover_vmc)

# forest model and blending cutoffs (04_combine_tree.R) -------------------

if (weight_type == "forest_prob") {
fb <- forest_blend_params(cover_vmc)
print(fb)
}

# functions ---------------------------------------------------------------

#' Read the prediction raster of one component
#' @param part "nonforest" or "forest".
#' @param scenario As in biomass_pred_path().
read_comp <- function(part, scenario) {
  load_pred_raster(comp_suffixes[[part]], cover_source, scenario)
}

#' Weight on the forest model in each cell (blend_weight_raster())
#' @param scenario "current", "gridmet" or "<rcp>_<period>".
#' @param gcm GCM name for "<rcp>_<period>".
get_weight <- function(scenario, gcm = NULL) {
  blend_weight_raster(weight_type, cover_vmc, scenario = scenario, gcm = gcm)
}

#' Check "forest_prob" weights against those 04_combine_tree.R saved with the
#' combined tree cover (written for current and gridmet only)
#' @param w Output of get_weight().
#' @param scenario "current" or "gridmet".
check_weight <- function(w, scenario) {
  saved <- terra::rast(combined_tree_path(fb$tree_vmc, "prediction",
                                          scenario))[["weight"]]
  stopifnot(terra::compareGeom(w, saved))
  # saved as 4-byte floats
  max_diff <- terra::global(abs(w - saved), "max", na.rm = TRUE)[[1]]
  stopifnot(max_diff < 1e-5)
}

#' Blend the prediction layers of the two components
#' @param nonforest,forest SpatRasters with the same layers (from
#'   02_predict_rasters.R).
#' @param w Single-layer SpatRaster: weight on the forest model.
#' @return SpatRaster with the layers of `forest`.
blend_layers <- function(nonforest, forest, w) {
  stopifnot(identical(names(nonforest), names(forest)),
            terra::compareGeom(nonforest, forest),
            terra::compareGeom(forest, w))
  # each model is also predicted far outside the part of climate space it was
  # fit to, where it may get weight 0; but 0 * Inf would be NaN
  max_pred <- terra::global(c(nonforest, forest), "max", na.rm = TRUE)$max
  stopifnot(is.finite(max_pred))
  out <- w * forest + (1 - w) * nonforest
  names(out) <- names(forest)
  out
}

#' Write a prediction raster to biomass_pred_path()
#' @param r SpatRaster.
#' @param scenario Scenario part of the file name, e.g. "current".
write_pred <- function(r, scenario) {
  terra::writeRaster(r, biomass_pred_path(suffix, cover_source, scenario),
                     overwrite = TRUE)
}

out_dir <- dirname(biomass_pred_path(suffix, cover_source, "current"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# current climate (1 km Daymet grid) ----------------------------------------

w_current <- get_weight("current")
if (weight_type == "forest_prob") check_weight(w_current, "current")

# In case rasters aren't aligned
w_current <- align_raster(w_current, read_mask())

pred_current <- blend_layers(nonforest = read_comp("nonforest", "current"),
                             forest = read_comp("forest", "current"),
                             w = w_current)
write_pred(pred_current, "current")

# gridMET (4 km gridMET grid) -------------------------------------------------

w_gridmet <- get_weight("gridmet")
if (weight_type == "forest_prob") check_weight(w_gridmet, "gridmet")

# the historical, for the changes
pred_gridmet <- blend_layers(nonforest = read_comp("nonforest", "gridmet"),
                             forest = read_comp("forest", "gridmet"),
                             w = w_gridmet)
write_pred(pred_gridmet, "gridmet")
layers <- names(pred_gridmet)

# futures (4 km): each GCM --------------------------------------------------

rcp_periods <- expand_grid(rcp = rcps, period = periods)

deltas <- pmap(rcp_periods, \(rcp, period) {
  scenario <- paste0(rcp, "_", period)

  # the GCMs with a MACA file for this RCP and period (as in
  # 02_predict_rasters.R)
  files <- list.files(file.path(clim_dir, "maca"),
                      pattern = paste0("^maca_.+_", rcp, "_", period,
                                       "_CLIM\\.tif$"))
  gcms <- str_match(files, paste0("^maca_(.+)_", rcp))[, 2]
  stopifnot(length(gcms) == n_gcms)
  message(rcp, " ", period, ": ", length(gcms), " GCMs")

  # component predictions: one layer per layer and GCM (<layer>_<gcm>)
  nonforest <- read_comp("nonforest", scenario)
  forest <- read_comp("forest", scenario)
  expected <- expand_grid(gcm = gcms, layer = layers) |>
    mutate(name = paste0(layer, "_", gcm)) |>
    pull(name)
  stopifnot(setequal(names(nonforest), expected),
            setequal(names(forest), expected))

  # blended layers, for each GCM (a list, one element per GCM)
  preds <- map(gcms, \(g) {
    lyrs_g <- paste0(layers, "_", g)
    out <- blend_layers(nonforest = nonforest[[lyrs_g]],
                        forest = forest[[lyrs_g]],
                        w = get_weight(scenario, gcm = g))
    names(out) <- layers
    out
  })
  names(preds) <- gcms

  # one file of every layer and GCM, the per-cell summary across GCMs, and
  # each GCM's change from gridMET (gcm_outputs(): Functions/spatial.R)
  out <- gcm_outputs(preds, pred_gridmet)
  write_pred(out$all, scenario)
  write_pred(out$summary, paste0(scenario, "_summary"))
  mutate(out$deltas, rcp = rcp, period = period, .before = 1)
})

deltas <- bind_rows(deltas)
print(filter(deltas, !is.na(role)))
write_csv(deltas, biomass_pred_path(suffix, cover_source, "gcm_deltas",
                                    ext = "csv"))

# what was blended ------------------------------------------------------------

blend_info <- tibble(component = names(comp_suffixes),
                     model = unname(comp_suffixes),
                     cover_vmc = cover_vmc,
                     weight_type = weight_type)
if (weight_type == "forest_prob") blend_info <- cross_join(blend_info, fb)
write_csv(blend_info, biomass_pred_path(suffix, cover_source, "blend",
                                        ext = "csv"))

cat("Done.\n")