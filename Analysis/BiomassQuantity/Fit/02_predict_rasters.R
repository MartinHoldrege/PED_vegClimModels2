# Purpose:
# Wall-to-wall predictions from a fitted cwexp biomass model (herb or woody),
# for current and future climate. Each prediction has the layers:
#   predicted_totalBio   total predicted biomass
#   <group>              cover-weighted biomass of each group (e.g. totalTree)
#   <group>_potential    biomass of each group at 100% cover
#
# Climates (as the full set of Cover/Fit/03_predict_raster.R):
#   current  1 km Daymet grid: Daymet 1991-2020 normals, with current cover
#            (RAP or modeled, --cover_source)
#   gridmet  4 km gridMET grid: gridMET 1991-2020 normals, with the modeled
#            cover predicted from them. The historical for the futures (MACA
#            is bias-corrected to gridMET)
#   futures  4 km: the MACAv2-METDATA normals of every GCM, for each RCP and
#            period in `rcps` and `periods` below, each with the modeled
#            cover predicted from that GCM's climate
# Modeled cover is the combined "all" cover model version the biomass model
# was fit with (cover_vmc, saved with the fit; data_specs). For a model fit to
# RAP cover, it's the version of the data version with the same pixels and
# modeled cover (data_specs alt_vd). gridMET and the futures are made for
# modeled cover only (there's no RAP cover for them).
#
# GCM summaries, for each RCP, period and layer: the per-cell min, median
# and max across GCMs, and each GCM's change from gridMET (gcm_deltas()), as
# for the cover models.
#
# Inputs:
#   fitted model - Fit/01_fit_model_hw.R (load_fit())
#   climate and soils (read_climate_raster()), as in
#     Cover/Fit/03_predict_raster.R
#   modeled cover (load_modeled_cover()) - Cover/Fit/03_predict_raster.R
#     (shrub and herbaceous) and Cover/Fit/04_combine_tree.R (tree)
#   RAP cover (cover_source "rap" only; load_cover())
#
# Outputs (Data_processed/BiomassQuantityData/Predictions/; file names from
# biomass_pred_path(), e.g. predicted_biomass_woody_d09-p04.2-m13_cov-model_
# current.tif):
#   ..._current.tif                 the layers above
#   modeled cover only:
#     ..._gridmet.tif               the layers above
#     ..._<rcp>_<period>.tif        layers <layer>_<gcm>, e.g. totalTree_CCSM4
#     ..._<rcp>_<period>_summary.tif  layers <layer>_min, <layer>_median,
#                                   <layer>_max: across GCMs, per cell
#     ..._gcm_deltas.csv            per RCP, period, layer and GCM: CONUS
#                                   means (gcm_deltas()), delta, rank and role
#

# dependencies ------------------------------------------------------------

source("Functions/init.R")
source_functions()

# params ------------------------------------------------------------------

if (FALSE) {
  # for testing/development: run these lines by hand, then step through
  opt <- list(vd = "d09", vp = "p04.2", vm = "m13", model_type = "woody",
              cover_source = "model")
}

vd <- opt$vd
vm <- opt$vm
vp <- opt$vp
model_type <- opt$model_type  # "herb" or "woody"
cover_source <- opt$cover_source  # "rap" or "model"
stopifnot(model_type %in% c("herb", "woody"),
          cover_source %in% c("rap", "model"))

# futures, as in Cover/Fit/03_predict_raster.R
rcps <- c("rcp45", "rcp85")
periods <- "2070-2099"  # end of century
n_gcms <- 20            # GCMs expected for each RCP and period

clim_dir <- file.path(paths$large, "Data_processed/WallToWallClimateData")

# load fitted model -------------------------------------------------------

suffix <- paste0(model_type, '_', vd, '-', vp, '-', vm)
m <- load_fit(suffix)

fit <- m$fit
config <- m$config
scale_df <- m$scale  # scaling constants of the training data
cover_cols <- config$model$cover_cols
pred_vars <- config$model$pred_vars
stopifnot(!is.null(scale_df), all(pred_vars %in% scale_df$variable))

# version of the modeled cover to predict with
if (cover_source == "model") {
  if (data_specs[[vd]]$cover_source == "model") {
    # the version the model was fit with (saved with the fit)
    cover_vmc <- m$cover_vmc
    stopifnot(identical(cover_vmc, data_specs[[vd]]$cover_vmc))
  } else {
    # model fit to RAP cover: the version of the data version with the same
    # pixels and modeled cover (data_specs alt_vd, as in
    # Evaluate/01_model_diagnostics_hw.Rmd)
    vd_model <- data_specs[[vd]]$alt_vd$model
    if (is.null(vd_model)) stop("data_specs[['", vd, "']] has no alt_vd$model")
    cover_vmc <- data_specs[[vd_model]]$cover_vmc
  }
  stopifnot(!is.null(cover_vmc))
} else {
  cover_vmc <- NULL
}

cat("  Model type:", model_type, "\n")
cat("  Formula:", deparse(config$model$formula), "\n")
cat("  Cover cols:", paste(cover_cols, collapse = ", "), "\n")
cat("  Cover source:", cover_source, cover_vmc, "\n")
cat("  Pred vars:", paste(pred_vars, collapse = ", "), "\n\n")

mask_r <- read_mask()

out_dir <- dirname(biomass_pred_path(suffix, cover_source, "current"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# functions ---------------------------------------------------------------

#' Predict every layer from climate and cover
#'
#' @param climate SpatRaster of climate normals and soils, original units
#'   (read_climate_raster()).
#' @param cover SpatRaster with the cover_cols layers (fractions, 0-1), on
#'   the same grid.
#' @return SpatRaster: predicted_totalBio, one cover-weighted layer per group
#'   (e.g. totalTree) and one potential layer per group (e.g.
#'   totalTree_potential).
predict_layers <- function(climate, cover) {
  stopifnot(terra::compareGeom(climate, cover))
  climate_std <- standardize_raster(climate[[pred_vars]], scale_df,
                                    vars = pred_vars)
  r <- c(climate_std, cover[[cover_cols]])

  total <- predict_raster(fit, r, type = "total")
  by_group <- predict_raster(fit, r, type = "by_group")
  potential <- predict_raster(fit, r, type = "potential")
  names(potential) <- paste0(names(potential), "_potential")
  c(total, by_group, potential)
}

#' Write a prediction raster to biomass_pred_path()
#' @param r SpatRaster.
#' @param scenario Scenario part of the file name, e.g. "current".
write_pred <- function(r, scenario) {
  terra::writeRaster(r, biomass_pred_path(suffix, cover_source, scenario),
                     overwrite = TRUE)
}

# current climate (1 km Daymet grid) ----------------------------------------

# normals and soils in original units, on the snap grid
climate_current <- read_climate_raster("current") |>
  align_raster(mask_r) |>
  terra::mask(mask_r)

# RAP cover comes from GEE one cell larger than the snap grid
cover_current <- load_cover(cover_source = cover_source,
                            cover_vmc = cover_vmc) |>
  align_raster(mask_r)

write_pred(predict_layers(climate_current, cover_current), "current")

# gridMET and futures (4 km gridMET grid; modeled cover only) ---------------

if (cover_source == "model") {

  # the historical, for the changes
  pred_gridmet <- predict_layers(
    climate = read_climate_raster("gridmet"),
    cover = load_modeled_cover(vmc = cover_vmc, scenario = "gridmet")
  )
  write_pred(pred_gridmet, "gridmet")
  layers <- names(pred_gridmet)

  rcp_periods <- expand_grid(rcp = rcps, period = periods)

  deltas <- pmap(rcp_periods, \(rcp, period) {
    scenario <- paste0(rcp, "_", period)

    # the GCMs with a MACA file for this RCP and period (as in
    # Cover/Fit/03_predict_raster.R)
    files <- list.files(file.path(clim_dir, "maca"),
                        pattern = paste0("^maca_.+_", rcp, "_", period,
                                         "_CLIM\\.tif$"))
    gcms <- str_match(files, paste0("^maca_(.+)_", rcp))[, 2]
    stopifnot(length(gcms) == n_gcms)
    message(rcp, " ", period, ": ", length(gcms), " GCMs")

    # every layer, for each GCM (a list, one element per GCM)
    preds <- map(gcms, \(g) {
      predict_layers(
        climate = read_climate_raster("maca", gcm = g, rcp = rcp,
                                      period = period),
        cover = load_modeled_cover(vmc = cover_vmc, scenario = scenario,
                                   gcm = g)
      )
    })
    names(preds) <- gcms

    # rearranged by layer: one SpatRaster per layer, one layer per GCM
    by_layer <- map(layers, \(lyr) {
      r <- terra::rast(map(preds, \(p) p[[lyr]]))
      names(r) <- gcms
      r
    })
    names(by_layer) <- layers

    # one file: layers <layer>_<gcm>
    all_r <- map(layers, \(lyr) {
      r <- by_layer[[lyr]]
      names(r) <- paste0(lyr, "_", gcms)
      r
    }) |>
      terra::rast()
    write_pred(all_r, scenario)

    # across GCMs, per cell
    summary_r <- map(layers, \(lyr) {
      r <- by_layer[[lyr]]
      out <- c(min(r), median(r), max(r))
      names(out) <- paste0(lyr, c("_min", "_median", "_max"))
      out
    }) |>
      terra::rast()
    write_pred(summary_r, paste0(scenario, "_summary"))

    # change from gridMET, ranked separately for each layer
    # (Functions/spatial.R)
    map(layers, \(lyr) {
      gcm_deltas(by_layer[[lyr]], pred_gridmet[[lyr]]) |>
        mutate(layer = lyr, .before = 1)
    }) |>
      bind_rows() |>
      mutate(rcp = rcp, period = period, .before = 1)
  })

  deltas <- bind_rows(deltas)
  print(filter(deltas, !is.na(role)))
  write_csv(deltas, biomass_pred_path(suffix, cover_source, "gcm_deltas",
                                      ext = "csv"))
}

cat("Done.\n")
