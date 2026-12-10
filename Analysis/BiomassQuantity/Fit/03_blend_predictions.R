# Purpose:
# Blend the predictions of two biomass models at the forest boundary: one fit
# to the non-forest part of a data version and one fit to the forest part
# (e.g. herbaceous models fit to d10.1 and d10.2), as the forest and
# non-forest tree cover models are blended in Cover/Fit/04_combine_tree.R:
#   biomass = w * forest model + (1 - w) * non-forest model
# w, the weight on the forest model, comes from the forest classification
# model's probability of forest (blend_weight()): 0 below score_low, 1 above
# score_high, and linear in between, through 0.5 at the forest threshold.
# These weights are the same as used when blending the two tree cover models.
# Every layer (predicted_totalBio, cover-weighted, potential) is
# blended with the same weight.
#
# A blend is a data version with a data_specs `blend` entry (the non-forest
# and forest data versions, e.g. d10.12) and a model version with a
# model_specs `blend` entry (the model version fit to each, e.g. m21.1);
# both components use the blend's purer version (blend_component_suffixes()).
#
# Climates: those Fit/02_predict_rasters.R predicts with modeled cover
# (current, gridMET, and each GCM of each RCP and period), each blended with
# the forest model's prediction for the same climate (for the futures, the
# same GCM).
#
# Inputs:
#   component predictions - Fit/02_predict_rasters.R
#     (load_pred_raster())
#   fitted component models (their cover_vmc) - Fit/01_fit_model_hw.R
#   forest classification predictions - Cover/Fit/03_predict_raster.R
#     (cover_pred_path())
#   combined_tree_<tree vmc>_blend.csv (cutoffs), and the weight layer of
#     combined_tree_<tree vmc>_<current|gridmet>.tif (a check) -
#     Cover/Fit/04_combine_tree.R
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
#   ..._blend.csv                      the two component models, and the
#                                      forest model and cutoffs used
#
# December, 2026

# dependencies ------------------------------------------------------------

source("Functions/init.R")
source_functions()

# params ------------------------------------------------------------------

if (FALSE) {
  # for testing/development: run these lines by hand, then step through
  opt <- list(vd = "d10.12", vp = "p04.2", vm = "m21.1", model_type = "herb",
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

# component models --------------------------------------------------------

suffix <- paste0(model_type, "_", vd, "-", vp, "-", vm)
comp_suffixes <- blend_component_suffixes(model_type, vd, vp, vm)
if (is.null(comp_suffixes)) {
  stop(suffix, " is not a blend (no blend entry in data_specs and model_specs)")
}
print(comp_suffixes)

# both components must have been fit and predicted with the modeled cover of
# the blend (02_predict_rasters.R checks a fit's cover_vmc against its
# predictions)
cover_vmc <- cover_vmc_for_prediction(vd, cover_source)
fit_cover_vmc <- map_chr(comp_suffixes, \(s) load_fit(s)$cover_vmc)
stopifnot(fit_cover_vmc == cover_vmc)

# forest model and blending cutoffs (04_combine_tree.R) -------------------

fb <- forest_blend_params(cover_vmc)
print(fb)

# functions ---------------------------------------------------------------

#' Read the prediction raster of one component
#' @param part "nonforest" or "forest".
#' @param scenario As in biomass_pred_path().
read_comp <- function(part, scenario) {
  load_pred_raster(comp_suffixes[[part]], cover_source, scenario)
}

#' Forest model score (probability of forest) for one scenario
#' @param scenario "current" or "gridmet" (returns the score layer), or
#'   "<rcp>_<period>" (returns one layer per GCM, named by GCM).
read_forest_score <- function(scenario) {
  r <- terra::rast(cover_pred_path("classification", "forest", fb$forest_vc,
                                   fb$forest_vmc, scenario))
  if (scenario %in% c("current", "gridmet")) r <- r[[fb$forest_score]]
  r
}

#' Weight on the forest model in each cell
#' @param score Single-layer SpatRaster of the forest model's score.
#' @return Single-layer SpatRaster named weight (0-1), on the grid of `score`.
forest_weight <- function(score) {
  stopifnot(terra::nlyr(score) == 1)
  w <- blend_weight(terra::values(score, mat = FALSE),
                    score_low = fb$score_low,
                    threshold = fb$forest_threshold,
                    score_high = fb$score_high)
  out <- terra::rast(score, vals = w)
  names(out) <- "weight"
  out
}

#' Check weights against those 04_combine_tree.R saved with the combined tree
#' cover (written for current and gridmet only)
#' @param w Output of forest_weight().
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
  # fit to, where it gets weight 0; but 0 * Inf would be NaN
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

w_current <- forest_weight(read_forest_score("current"))
check_weight(w_current, "current")

w_current <- align_raster(w_current, read_mask()) # shouldn't be needed


pred_current <- blend_layers(nonforest = read_comp("nonforest", "current"),
                             forest = read_comp("forest", "current"),
                             w = w_current)
write_pred(pred_current, "current")

# gridMET (4 km gridMET grid) -------------------------------------------------

w_gridmet <- forest_weight(read_forest_score("gridmet"))
check_weight(w_gridmet, "gridmet")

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

  # forest score: one layer per GCM; component predictions: one layer per
  # layer and GCM (<layer>_<gcm>), for the same GCMs
  score <- read_forest_score(scenario)
  gcms <- names(score)
  nonforest <- read_comp("nonforest", scenario)
  forest <- read_comp("forest", scenario)
  expected <- expand_grid(gcm = gcms, layer = layers) |>
    mutate(name = paste0(layer, "_", gcm)) |>
    pull(name)
  stopifnot(setequal(names(nonforest), expected),
            setequal(names(forest), expected))
  message(rcp, " ", period, ": ", length(gcms), " GCMs")

  # blended layers, for each GCM (a list, one element per GCM)
  preds <- map(gcms, \(g) {
    lyrs_g <- paste0(layers, "_", g)
    out <- blend_layers(nonforest = nonforest[[lyrs_g]],
                        forest = forest[[lyrs_g]],
                        w = forest_weight(score[[g]]))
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
                     cover_vmc = cover_vmc) |>
  cross_join(fb)
write_csv(blend_info, biomass_pred_path(suffix, cover_source, "blend",
                                        ext = "csv"))

cat("Done.\n")
