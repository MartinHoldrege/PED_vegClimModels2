# misc functions for reading/writing data

#' read the clean data file for start of modeling pipeline
#' (generally output of DataPrep/07_make_analysis_ready.R)
#'
#' @param opt list of options (init.R needs to have been run)
#' @param vd vrsion of data, starts with s (simulated) or d (not simulated)
#' @param root where data is, by default needs init.R to be run
#'
#' @returns
#' dataframe
read_analysis_ready <- function(opt = NULL, vd = NULL, root = paths$large,
                                only_dataframe = TRUE) {
  stopifnot(is.list(opt) | is.character(vd),
            is.null(opt) | c('use_simulated', 'vs', 'vd') %in% names(opt),
            dir.exists(root),
            !(is.null(opt) & is.null(vd))
            )
  
  if(is.null(opt)) {
    use_simulated <- str_detect(vd, '^s')
    v <- vd
  } else {
    use_simulated <- opt$use_simulated
    v <- if(opt$use_simulated) opt$vs else opt$vd
  }
  
  if(use_simulated) {
    
    p <- file.path(paths$large, 'Data_processed/BiomassQuantityData/simulated',
                    paste0('simBiomass_', v, '.rds'))
    obj <- readRDS(p) 
  } else if(v == 'd01') {
    obj <- read_prepare_d01(root = root) 
  } else if(v == 'd02') {
    obj <- read_prepare_d01(root = root, trim_tree_cov = 0.01) 
  } else if(v == 'd03') {
    obj <- read_prepare_d01(root = root, trim_tree_cov = 0.1) 
  } else if(v == 'd04') {
    obj <- read_prepare_d01(root = root, trim_tree_cov = 0.1,
                             trim_shrub_cov = 0.1) 
  } else{
    stop('function not updated to read in provided data version')
  }
  
  if(only_dataframe) {
    return(obj$data)
  }
  obj
}

#' Read biomass training data (06_sample_training_data.R)
#'
#' A data version with a `parent` in data_specs (e.g. d10.1) is a subset of
#' its parent's data: the rows where its data_specs `rows` (a quoted
#' condition) is TRUE (select_rows()).
#'
#' @param vd Data version, e.g. "d10" or "d10.1".
#' @param model_type "herb" or "woody".
#' @param only_dataframe TRUE: return the data frame only; FALSE: the whole
#'   list saved by 06_sample_training_data.R.
#' @param specs The data_specs list (Functions/models/model_specs.R).
#' @return Data frame, or list (element `data` is the data frame).
#' @examples
#' vd <- "d10.1"
#' model_type <- "herb"
#' only_dataframe <- FALSE
#' specs <- data_specs
#' read_analysis_ready_hw(vd = vd, model_type = model_type,
#'                        only_dataframe = only_dataframe, specs = specs)
read_analysis_ready_hw <- function(vd, model_type, only_dataframe = FALSE,
                                   specs = data_specs) {
  # a subset is read from its parent's file
  parent <- specs[[vd]]$parent
  vd_file <- if (is.null(parent)) vd else parent

  p_data <- file.path(
    paths$large,
    "Data_processed/BiomassQuantityData/analysis_ready",
    paste0("biomass_", model_type, "_sample_", vd_file, ".rds")
  )
  stopifnot(file.exists(p_data))
  data_obj <- readRDS(p_data)

  if (!is.null(parent)) {
    data_obj$data <- select_rows(data_obj$data, specs[[vd]]$rows)
  }

  if(only_dataframe) {
    return(data_obj$data)
  }
  data_obj
}

read_prepare_d01 <- function(root = paths$large,
                             trim_tree_cov = NULL,
                             trim_shrub_cov = NULL,
                             pfts = const$pfts1) {
  p <- file.path(root, 'Data_processed/BiomassQuantityData/', 
                 'GEDIbiomass_modeledCover_clim_soils.csv')
  
  dat1 <- read_csv(p)
  prepare_d01(dat1, cover_suffix = "Cover_rel",pfts = pfts,
              trim_tree_cov = trim_tree_cov,
              trim_shrub_cov = trim_shrub_cov)
} 

#' Read a climate raster (current or projected) and rename layers
#'
#' 1 km Daymet grid: "current" (Daymet 1991-2020 normals), "BNU-ESM" and
#' "IPSL-CM5A-MR" (the minimal climate set's futures: that GCM's MACA RCP 8.5,
#' 2070-2099 file, projected onto the Daymet grid; read_maca_daymet(),
#' cached). 4 km gridMET grid: "gridmet" (gridMET 1991-2020 normals) and
#' "maca" (a MACAv2-METDATA future, chosen by `gcm`, `rcp` and `period`;
#' read onto the gridMET grid by read_maca_file()).
#'
#' To recreate the files made before November 2026 from the old 1 km futures,
#' pass their path: file.path(clim_dir, paste0("ForecastedClimateData_",
#' scenario, "_rcp85_CLIM.tif")).
#'
#' @param scenario "current", "BNU-ESM", "IPSL-CM5A-MR", "gridmet" or "maca".
#' @param gcm,rcp,period For scenario "maca", e.g. "CNRM-CM5", "rcp45",
#'   "2070-2099".
#' @param path Optional explicit path; overrides `scenario` for the climate file.
#' @param path_soil Path to the 1 km soil raster, or NULL to skip. For the
#'   4 km scenarios the soils are averaged onto the gridMET grid
#'   (read_soil_gridmet(), cached).
#' @return SpatRaster with short-named climate layers (and soil if provided).
#' @examples
#' scenario <- "maca"
#' gcm <- "CNRM-CM5"
#' rcp <- "rcp45"
#' period <- "2070-2099"
#' path <- NULL
#' path_soil <- file.path(paths$large, "Data_processed/soils",
#'                        "soil_covariates_solus100_1000m.tif")
#' read_climate_raster(scenario = scenario, gcm = gcm, rcp = rcp,
#'                     period = period, path = path, path_soil = path_soil)
read_climate_raster <- function(
    scenario = c("current", "BNU-ESM", "IPSL-CM5A-MR", "gridmet", "maca"),
    gcm = NULL, rcp = NULL, period = NULL,
    path = NULL,
    path_soil = file.path(paths$large,
                          "./Data_processed/soils/",
                          "soil_covariates_solus100_1000m.tif")
) {
  scenario <- match.arg(scenario)
  
  clim_dir <- file.path(paths$large, "Data_processed/WallToWallClimateData")
  path_gridmet <- file.path(clim_dir, "gridmet", "gridmet_1991-2020_CLIM.tif")
  
  if (is.null(path)) {
    if (scenario == "current") {
      path <- file.path(clim_dir, "DaymetClimateData_1991-2020_CLIM.tif")
    } else if (scenario == "gridmet") {
      path <- path_gridmet
    } else if (scenario == "maca") {
      stopifnot(!is.null(gcm), !is.null(rcp), !is.null(period))
      path <- file.path(clim_dir, "maca", paste0("maca_", gcm, "_", rcp, "_",
                                                 period, "_CLIM.tif"))
    }
  }
  
  if (scenario == "maca") {
    r <- read_maca_file(path, path_gridmet = path_gridmet)
  } else if (is.null(path)) {
    # BNU-ESM or IPSL-CM5A-MR: MACA RCP 8.5, 2070-2099, on the Daymet grid
    r <- read_maca_daymet(gcm = scenario)
  } else {
    r <- terra::rast(path)
  }
  
  names(r) <- climate_name_lookup(names(r))
  
  if(!is.null(path_soil)) {
    if (scenario %in% c("gridmet", "maca")) {
      soil <- read_soil_gridmet(template = r, path = path_soil)
    } else {
      soil <- read_soil_raster(path_soil)
    }
    r <- c(r, soil)
  }
  r
}

#' Read the soil covariates raster, with the layer names models use
#'
#' On the 1 km Daymet grid. For another grid (e.g. gridMET), average it onto
#' that grid, e.g. terra::project(read_soil_raster(), template, method =
#' "average").
#'
#' @param path Path to the soil covariates raster.
#' @return SpatRaster, one layer per soil variable.
#' @examples
#' path <- file.path(paths$large, "Data_processed/soils",
#'                   "soil_covariates_solus100_1000m.tif")
#' read_soil_raster(path = path)
read_soil_raster <- function(
    path = file.path(paths$large, "Data_processed/soils",
                     "soil_covariates_solus100_1000m.tif")) {
  r_soil <- terra::rast(path)
  names(r_soil) <- stringr::str_replace(names(r_soil), '_cm', '')
  names(r_soil)[names(r_soil) == "AWHC"] <- climate_name_lookup("AWHC")
  r_soil
}

#' Soil covariates averaged onto the gridMET (4 km) grid, cached
#'
#' Averages read_soil_raster() (1 km) onto the grid of `template`
#' (terra::project(method = "average")) and caches the result, because every
#' model's 4 km predictions (03_predict_raster.R) need it. Recomputes if the
#' 1 km soils file changes (its size or modification time) or `template`'s
#' grid differs from the cached one.
#'
#' @param template SpatRaster on the gridMET grid, e.g. the gridMET climate
#'   normals.
#' @param path Path to the 1 km soil covariates raster.
#' @param cache_tif Path of the cached 4 km raster (its fingerprint is saved
#'   next to it, as .rds).
#' @param force Logical; if TRUE, recompute even if the cache is current.
#' @return SpatRaster, one layer per soil variable, on the grid of `template`.
#' @examples
#' template <- read_climate_raster("gridmet", path_soil = NULL)
#' path <- file.path(paths$large, "Data_processed/soils",
#'                   "soil_covariates_solus100_1000m.tif")
#' cache_tif <- file.path(paths$large, "Data_processed/cache",
#'                        "soil_covariates_solus100_gridmet.tif")
#' force <- FALSE
#' read_soil_gridmet(template = template, path = path, cache_tif = cache_tif,
#'                   force = force)
read_soil_gridmet <- function(
    template,
    path = file.path(paths$large, "Data_processed/soils",
                     "soil_covariates_solus100_1000m.tif"),
    cache_tif = file.path(paths$large, "Data_processed/cache",
                          "soil_covariates_solus100_gridmet.tif"),
    force = FALSE) {
  
  cache_meta <- sub("\\.tif$", ".rds", cache_tif)
  file_info <- file.info(path)
  fingerprint <- paste(file_info$size, file_info$mtime)
  
  if (!force && file.exists(cache_tif) && file.exists(cache_meta)) {
    cached <- terra::rast(cache_tif)
    same_source <- identical(readRDS(cache_meta)$fingerprint, fingerprint)
    same_grid <- terra::compareGeom(cached, template, stopOnError = FALSE)
    if (same_source && same_grid) return(cached)
  }
  
  message("Averaging the 1 km soils onto the gridMET grid (cached in ",
          cache_tif, ")")
  soil <- terra::project(read_soil_raster(path), template, method = "average")
  .write_cached_raster(soil, cache_tif, cache_meta, fingerprint)
}

#' A MACA future projected onto the 1 km Daymet grid, cached
#'
#' The minimal climate set's futures ("BNU-ESM" and "IPSL-CM5A-MR" in
#' read_climate_raster()): the GCM's MACAv2-METDATA file (4 km gridMET grid),
#' projected by bilinear interpolation onto the grid of the Daymet current
#' climate raster (the same grid as the 1 km soils), so the predictions from
#' it are on the same grid as current. 1 km cells next to an NA 4 km cell
#' (e.g. on coasts) are NA. Cached; recomputed if the MACA file changes (its
#' size or modification time) or the Daymet grid differs from the cached one.
#'
#' @param gcm GCM, e.g. "BNU-ESM".
#' @param rcp,period MACA RCP and period.
#' @param cache_dir Directory of the cached raster.
#' @param force Logical; if TRUE, recompute even if the cache is current.
#' @return SpatRaster on the 1 km Daymet grid, with the MACA file's layer
#'   names.
#' @examples
#' gcm <- "BNU-ESM"
#' rcp <- "rcp85"
#' period <- "2070-2099"
#' cache_dir <- file.path(paths$large, "Data_processed/cache")
#' force <- FALSE
#' read_maca_daymet(gcm = gcm, rcp = rcp, period = period,
#'                  cache_dir = cache_dir, force = force)
read_maca_daymet <- function(
    gcm, rcp = "rcp85", period = "2070-2099",
    cache_dir = file.path(paths$large, "Data_processed/cache"),
    force = FALSE) {
  
  clim_dir <- file.path(paths$large, "Data_processed/WallToWallClimateData")
  path <- file.path(clim_dir, "maca",
                    paste0("maca_", gcm, "_", rcp, "_", period, "_CLIM.tif"))
  if (!file.exists(path)) stop("MACA file not found: ", path)
  template <- terra::rast(file.path(clim_dir,
                                    "DaymetClimateData_1991-2020_CLIM.tif"))
  
  cache_name <- paste0("maca_", gcm, "_", rcp, "_", period, "_daymet1km")
  cache_tif <- file.path(cache_dir, paste0(cache_name, ".tif"))
  cache_meta <- file.path(cache_dir, paste0(cache_name, ".rds"))
  file_info <- file.info(path)
  fingerprint <- paste(file_info$size, file_info$mtime)
  
  if (!force && file.exists(cache_tif) && file.exists(cache_meta)) {
    cached <- terra::rast(cache_tif)
    same_source <- identical(readRDS(cache_meta)$fingerprint, fingerprint)
    same_grid <- terra::compareGeom(cached, template, stopOnError = FALSE)
    if (same_source && same_grid) return(cached)
  }
  
  message("Projecting ", basename(path), " onto the 1 km Daymet grid ",
          "(cached in ", cache_tif, ")")
  r <- terra::project(read_maca_file(path), template, method = "bilinear")
  .write_cached_raster(r, cache_tif, cache_meta, fingerprint)
}

#' Read a MACA climate file onto the gridMET grid
#'
#' The MACA files have no CRS and use longitudes 0 to 360 (e.g. 235 for
#' 125 W), and their grid is the gridMET grid to within a fraction of a cell
#' (about 1/8 of a cell). So they get gridMET's CRS, longitudes shifted to
#' -180 to 180, and each gridMET cell takes the value of the nearest MACA
#' cell.
#'
#' @param path Path to a MACA climate file (maca_<gcm>_<rcp>_<period>_CLIM.tif).
#' @param path_gridmet Path to the gridMET climate normals (the grid).
#' @return SpatRaster on the gridMET grid, with the MACA file's layer names.
#' @examples
#' path <- file.path(paths$large, "Data_processed/WallToWallClimateData",
#'                   "maca", "maca_CCSM4_rcp45_2070-2099_CLIM.tif")
#' path_gridmet <- file.path(paths$large,
#'                           "Data_processed/WallToWallClimateData",
#'                           "gridmet", "gridmet_1991-2020_CLIM.tif")
#' read_maca_file(path = path, path_gridmet = path_gridmet)
read_maca_file <- function(
    path,
    path_gridmet = file.path(paths$large,
                             "Data_processed/WallToWallClimateData",
                             "gridmet", "gridmet_1991-2020_CLIM.tif")) {
  r <- terra::rast(path)
  gridmet_grid <- terra::rast(path_gridmet)

  terra::crs(r) <- terra::crs(gridmet_grid)
  if (terra::xmin(r) > 180) r <- terra::shift(r, dx = -360)

  # an offset of half a cell or more would mean a different grid
  offset <- abs(as.vector(terra::ext(r)) - as.vector(terra::ext(gridmet_grid)))
  stopifnot(max(offset) < terra::res(gridmet_grid)[1] / 2)

  terra::resample(r, gridmet_grid, method = "near")
}

# internal: write a cached raster and its fingerprint, and return the raster.
# Written to a temporary file and then renamed, so another job (e.g. a
# parallel HPC array task) never reads a half-written cache
.write_cached_raster <- function(r, cache_tif, cache_meta, fingerprint) {
  dir.create(dirname(cache_tif), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(cache_tif, ".tmp", Sys.getpid(), ".tif")
  terra::writeRaster(r, tmp, overwrite = TRUE)
  file.rename(tmp, cache_tif)
  saveRDS(list(fingerprint = fingerprint), cache_meta)
  terra::rast(cache_tif)
}

#' Load and align CONUS rasters for biomass modeling
#'
#' Loads climate, cover, biomass response, and mask rasters, aligns
#' extents and CRS, and applies masks. All operations are lazy (no data
#' loaded into memory). Climate and soils, scaling constants, masks and the
#' zero-tree layer are the same as in the cover pipeline: Daymet 1991-2020
#' normals and soils (`read_climate_raster("current")`), `read_scale_params()`,
#' the 03_export_masks.js masks, and `read_zero_tree_raster()`.
#'
#' Masks are the binary (0/1) exports from Cover/DataPrep/03_export_masks.js;
#' they are returned as 1/NA. The fire mask is layer `year_<fire_year>` of the
#' per-year 20-yr unburned mask. Herbaceous biomass (BiomassQuantity/DataPrep/
#' 04_exports.js) already has the LCMAP and fire (year_2023) masks applied.
#'
#' @param pred_vars Character vector of climate and soil variable short
#'   names; NULL for all of them.
#' @param lcmap_threshold Numeric; LCMAP fraction keep threshold (must match
#'   an exported mask; currently only 0.9).
#' @param fire_threshold Numeric; MTBS fraction unburned threshold (must match
#'   an exported mask; currently only 0.9).
#' @param fire_year Year of the fire mask layer (window fire_year-19 to
#'   fire_year).
#' @param root Root path for large files.
#' @param epa_lev EPA ecoregion level of `region`, "L3" or "L2".
#' @param cover_source "rap", "model" or "hybrid" (`load_cover()`).
#' @param cover_vmc Cover model version, for cover_source "model"
#'   (`load_cover()`).
#'
#' @return A named list with elements: `climate` (subset, unstandardized),
#'   `cover`, `herb_bio`, `gedi`, `zero_tree` (1 = zero trees), `region`,
#'   `mask_lcmap`, `mask_fire`, `scale_df`, `paths`, `params`.
#' @examples
#' pred_vars <- NULL
#' lcmap_threshold <- 0.9
#' fire_threshold <- 0.9
#' fire_year <- 2023
#' root <- paths$large
#' epa_lev <- "L3"
#' cover_source <- "model"
#' cover_vmc <- "m25.51"
#' load_conus_rasters(pred_vars = pred_vars, lcmap_threshold = lcmap_threshold,
#'                    fire_threshold = fire_threshold, fire_year = fire_year,
#'                    root = root, epa_lev = epa_lev,
#'                    cover_source = cover_source, cover_vmc = cover_vmc)
#' @export
load_conus_rasters <- function(pred_vars = NULL,
                               lcmap_threshold = 0.9,
                               fire_threshold = 0.9,
                               fire_year = 2023,
                               root = paths$large,
                               epa_lev = 'L3',
                               cover_source = 'model',
                               cover_vmc = NULL
                               ) {

  years <- "2019-2023" # years of the RAP biomass mean
  # file paths
  # masks created in Cover/DataPrep/03_export_masks.js
  p_lcmap <- file.path(root, "Data_processed/masks",
                       paste0("LCMAP_fracKeep_gte", lcmap_threshold * 100,
                              "_1000m.tif"))
  p_fire <- file.path(root, "Data_processed/masks",
                      paste0("MTBS_fracUnburned_gte", fire_threshold * 100,
                             "_20yr_2000-2024_1000m.tif"))
  
  # created in BiomassQuantity/DataPrep/04_exports.js
  p_herb_bio <- file.path(root, "Data_processed/BiomassQuantityData/rap",
                          paste0("RAP_v3_herbaceousAGB_mask-Lcmap",
                                 lcmap_threshold * 100, "-Fire",
                                 fire_threshold * 100, "_", years,
                                 "_1000m.tif"))
  p_gedi <- file.path(root, "Data_processed/BiomassQuantityData",
                      "GEDI_biomassRaster_onDayMetGrid.tif")
  
  all_paths <- c(p_lcmap, p_fire, p_herb_bio, p_gedi)
  
  missing <- all_paths[!file.exists(all_paths)]
  if (length(missing) > 0) {
    stop("Missing raster files:\n  ", paste(missing, collapse = "\n  "))
  }
  
  cat("Loading CONUS rasters...\n")
  
  # Daymet 1991-2020 normals and soils, short names (as the cover models use)
  r_climate <- read_climate_raster("current")
  r_lcmap <- terra::rast(p_lcmap)
  fire_lyr <- paste0("year_", fire_year)
  r_fire <- terra::rast(p_fire)
  stopifnot(fire_lyr %in% names(r_fire))
  r_fire <- r_fire[[fire_lyr]]
  
  r_region <- load_ecoregion_raster(epa_lev = epa_lev)
  
  r_herb_bio <- terra::rast(p_herb_bio)
  names(r_herb_bio) <- "totalHerbaceousBio"
  
  r_gedi <- terra::rast(p_gedi)
  names(r_gedi) <- "totalWoodyBio"
  
  r_cover <- load_cover(cover_source = cover_source, cover_vmc = cover_vmc,
                        root = root)
  
  # 1 = zero trees: the cover pipeline's binary zero-tree layer, for 2021 (the
  # cover pipeline's target year; within the 2019-2023 biomass period)
  r_zero_tree <- read_zero_tree_raster("zeroTree", year = 2021,
                                       root = root)
  # align
  aligned <- align_raster_extents(rast_list = list(
    climate = r_climate, lcmap = r_lcmap, fire = r_fire,
    cover = r_cover, herb_bio = r_herb_bio, gedi = r_gedi,
    zero_tree = r_zero_tree, region = r_region)
  )
  
  # masks are 0/1 on disk; convert to 1/NA so terra::mask() works with or
  # without maskvalues = 0
  mask_lcmap <- terra::classify(aligned$lcmap, cbind(0, NA))
  names(mask_lcmap) <- "lcmap_mask"
  mask_fire <- terra::classify(aligned$fire, cbind(0, NA))
  names(mask_fire) <- "fire_mask"
  
  if(is.null(pred_vars)) {
    pred_vars <- names(aligned$climate)
  }
  r_climate_subset <- aligned$climate[[pred_vars]]
  
  # scaling constants shared with the cover models (09_compute_scale_params.R)
  scale_df <- read_scale_params(root = root) |>
    dplyr::filter(variable %in% pred_vars)
  stopifnot(setequal(scale_df$variable, pred_vars))
  
  cat("  Done loading CONUS rasters.\n")
  
  list(
    climate = r_climate_subset,
    cover = aligned$cover,
    herb_bio = aligned$herb_bio,
    gedi = aligned$gedi,
    zero_tree = aligned$zero_tree,
    region = aligned$region,
    mask_lcmap = mask_lcmap,
    mask_fire = mask_fire,
    scale_df = scale_df,
    paths = list(lcmap = p_lcmap, fire = p_fire,
                 herb_bio = p_herb_bio, gedi = p_gedi),
    params = list(lcmap_threshold = lcmap_threshold,
                  fire_threshold = fire_threshold,
                  fire_year = fire_year,
                  pred_vars = pred_vars,
                  years = years,
                  cover_source = cover_source,
                  cover_vmc = cover_vmc)
  )
}

load_fit <- function(suffix) {
  p <- file.path(paths$large, "Data_processed/BiomassQuantityData/Fit",
                 paste0("fitted_model_", suffix, ".rds"))
  stopifnot(file.exists(p))
  readRDS(p)
}

#' Path to a biomass prediction file (Fit/02_predict_rasters.R)
#'
#' The file name is defined only here, so the prediction script and the
#' reports can't drift apart.
#'
#' @param suffix Model suffix, "<model_type>_<vd>-<vp>-<vm>", e.g.
#'   "woody_d09-p04.2-m13".
#' @param cover_source Cover the predictions used: "rap" (no tag in the file
#'   name) or "model" ("_cov-model").
#' @param scenario "current", "gridmet", "<rcp>_<period>",
#'   "<rcp>_<period>_summary", or "gcm_deltas" or "blend" (with ext = "csv";
#'   "blend": Fit/03_blend_predictions.R).
#' @param ext File extension: "tif", or "csv" for "gcm_deltas".
#' @param root Root path for large files.
#' @return File path (character).
#' @examples
#' suffix <- "woody_d09-p04.2-m13"
#' cover_source <- "model"
#' scenario <- "current"
#' ext <- "tif"
#' root <- paths$large
#' biomass_pred_path(suffix = suffix, cover_source = cover_source,
#'                   scenario = scenario, ext = ext, root = root)
biomass_pred_path <- function(suffix, cover_source, scenario, ext = "tif",
                              root = paths$large) {
  if (cover_source != "rap") suffix <- paste0(suffix, "_cov-", cover_source)
  file.path(root, "Data_processed/BiomassQuantityData/Predictions",
            paste0("predicted_biomass_", suffix, "_", scenario, ".", ext))
}

#' Read a biomass prediction raster (Fit/02_predict_rasters.R)
#'
#' @inheritParams biomass_pred_path
#' @return SpatRaster.
#' @examples
#' suffix <- "woody_d09-p04.2-m13"
#' cover_source <- "model"
#' scenario <- "current"
#' load_pred_raster(suffix = suffix, cover_source = cover_source,
#'                  scenario = scenario)
load_pred_raster <- function(suffix, cover_source = "rap",
                             scenario = "current") {
  p <- biomass_pred_path(suffix, cover_source, scenario)
  stopifnot(file.exists(p))
  terra::rast(p)
}

#' Compare predicted biomass to BIGMAP AGB (treed areas)
#'
#' Loads the FIA BIGMAP AGB raster (aggregated to 1 km), masks both predicted
#' and BIGMAP rasters to treed areas (plus LCMAP and fire masks), samples
#' pixels, and computes summary metrics.
#'
#' @param r_pred Single-layer SpatRaster of predicted biomass (e.g., the
#'   tree cover-weighted layer).
#' @param rasters List returned by `load_conus_rasters()`, providing
#'   `zero_tree`, `mask_lcmap`, and `mask_fire`.
#' @param n_sample Integer; number of pixels to sample for scatter/metrics.
#' @param seed Integer; RNG seed for reproducible sampling.
#' @param root Character; root path for large files.
#'
#' @return A list with:
#'   - `metrics`: tibble from `cv_metrics_df()`
#'   - `sample`: data frame with columns `predicted` and `bigmap`
#'   - `r_pred_masked`: masked prediction raster
#'   - `r_bigmap_masked`: masked BIGMAP raster
compare_to_bigmap <- function(r_pred, rasters,
                              n_sample = 50000, seed = 8174,
                              root = paths$large) {

  p_bigmap <- file.path(root, "Data_processed", "BiomassQuantityData",
                        "BIGMAP_AGB-Mgha_2018_TOTAL_1000m.tif")
  stopifnot(file.exists(p_bigmap))
  r_bigmap <- terra::rast(p_bigmap)

  # align all rasters to r_pred extent (extents may differ across runs)
  # crop can only shrink; extend pads with NA where BIGMAP is smaller
  # (BIGMAP is 1 pixel smaller than the prediction grid on each side)
  r_bigmap <- terra::crop(r_bigmap, r_pred) |>
    terra::extend(r_pred)
  mask_treed <- terra::crop(rasters$zero_tree, r_pred) == 0
  mask_lcmap <- terra::crop(rasters$mask_lcmap, r_pred)
  mask_fire <- terra::crop(rasters$mask_fire, r_pred)

  mask_all <- function(r) {
    r |>
      terra::mask(mask_treed, maskvalues = 0) |>
      terra::mask(mask_lcmap, maskvalues = 0) |>
      terra::mask(mask_fire, maskvalues = 0)
  }

  r_pred_masked <- mask_all(r_pred)
  r_bigmap_masked <- mask_all(r_bigmap)

  r_stack <- c(r_pred_masked, r_bigmap_masked)
  names(r_stack) <- c("predicted", "bigmap")

  set.seed(seed)
  df <- terra::spatSample(r_stack, size = n_sample,
                          method = "random", na.rm = TRUE, xy = FALSE)

  metrics <- cv_metrics_df(df, observed = "bigmap", predicted = "predicted")

  list(
    metrics = metrics,
    sample = df,
    r_pred_masked = r_pred_masked,
    r_bigmap_masked = r_bigmap_masked
  )
}

#' Load modelled cover raster
#'
#' Total tree, shrub and herbaceous cover from one version of the combined
#' "all" cover model, read from the same three models read_combined_all()
#' uses for them: combined tree cover (04_combine_tree.R), and the shrub and
#' herbaceous cover models (03_predict_raster.R). Band names match the RAP
#' cover convention (totalTreeCov, totalShrubCov, totalHerbaceousCov), and
#' cover is converted from % to fractions (0-1), like the RAP cover in
#' `load_cover()`.
#'
#' @param vmc Version in `cover_specs$combined$all`, e.g. "m25.51". No
#'   default: for biomass data versions it comes from `data_specs`
#'   (`cover_vmc`).
#' @param scenario Climate scenario: "current", "gridmet", or
#'   "<rcp>_<period>" (give `gcm`); see `read_component_pred()`.
#' @param gcm GCM, for scenario "<rcp>_<period>"; NULL otherwise.
#' @param specs The `cover_specs` list (Functions/models/cover_specs.R).
#'
#' @return A SpatRaster with layers totalTreeCov, totalShrubCov,
#'   totalHerbaceousCov.
#' @examples
#' vmc <- "m25.51"
#' scenario <- "rcp45_2070-2099"
#' gcm <- "CCSM4"
#' specs <- cover_specs
#' load_modeled_cover(vmc = vmc, scenario = scenario, gcm = gcm, specs = specs)
#' @export
load_modeled_cover <- function(vmc, scenario = "current", gcm = NULL,
                               specs = cover_specs) {
  spec <- specs$combined$all[[vmc]]
  if (is.null(spec)) stop("no spec for cover_specs$combined$all$", vmc)
  comp <- spec$components
  tree_vmc <- comp$vmc[comp$component == "tree_all"]
  herb_vmc <- comp$vmc[comp$component == "herbaceous"]
  tree_comp <- specs$combined$tree_all[[tree_vmc]]$components
  herb_comp <- specs$combined$herbaceous[[herb_vmc]]$components

  tree <- read_component_pred(tree_comp[tree_comp$component == "tree", ],
                              scenario, gcm)
  shrub <- read_component_pred(comp[comp$component == "shrub", ],
                               scenario, gcm)
  herb <- read_component_pred(
    herb_comp[herb_comp$component == "herbaceous", ], scenario, gcm)

  r <- c(tree, shrub, herb)
  names(r) <- c("totalTreeCov", "totalShrubCov", "totalHerbaceousCov")
  r / 100
}

#' Hybrid cover: RAP where it can be used, modeled cover elsewhere
#'
#' Cover for biomass training data with cover_source "hybrid", following the
#' rules of the cover pipeline's data (06_build_cover_datasets.R, c08, and
#' 08_combine_cover_and_covariates.R):
#' - tree: RAP, set to 0 where the binary zero-tree layer is 1 (left as is
#'   where the zero-tree layer is NA)
#' - shrub and herbaceous: RAP where RAP tree cover is below
#'   `tree_cutoff`, as RAP can't see the understorey under denser canopy;
#'   modeled cover (load_modeled_cover()) elsewhere. RAP herbaceous is capped
#'   at 100%, as its annual and perennial parts can sum to more.
#' - rapTreeCov: the RAP tree cover `tree_cutoff` is applied to (before the
#'   zero-tree layer), so training data can be split by where its shrub and
#'   herbaceous cover came from (data_specs rows, e.g. d10.1).
#' One year of RAP and of the zero-tree layer (`year`; 2021 is the target
#' year of the 1991-2020 normals). Not masked: the training-data masks are
#' applied in 06_sample_training_data.R.
#'
#' @param vmc Version in `cover_specs$combined$all` of the modeled cover.
#' @param year Year of the RAP cover and of the zero-tree layer.
#' @param tree_cutoff RAP tree cover (%) at or above which modeled shrub and
#'   herbaceous cover is used.
#' @return SpatRaster on the snap grid with layers totalTreeCov,
#'   totalShrubCov, totalHerbaceousCov and rapTreeCov (fractions, 0-1).
#' @examples
#' vmc <- "m25.51"
#' year <- 2021
#' tree_cutoff <- 10
#' load_hybrid_cover(vmc = vmc, year = year, tree_cutoff = tree_cutoff)
load_hybrid_cover <- function(vmc, year = 2021, tree_cutoff = 10) {
  # RAP, % cover, on the snap grid (read_rap_cover_raster() aligns it)
  rap_tree <- read_rap_cover_raster("tree", years = year,
                                    mask_lcmap = FALSE, mask_fire = FALSE)
  rap_shrub <- read_rap_cover_raster("shrub", years = year,
                                     mask_lcmap = FALSE, mask_fire = FALSE)
  rap_herb <- read_rap_cover_raster("herbaceous", years = year,
                                    mask_lcmap = FALSE, mask_fire = FALSE) |>
    terra::clamp(upper = 100, values = TRUE)

  # GEE export, one cell larger than the snap grid
  zero_tree <- read_zero_tree_raster("zeroTree", year = year) |>
    align_raster(read_mask())

  # tree: 0 where the zero-tree layer is 1, RAP elsewhere (incl. where the
  # zero-tree layer is NA)
  tree <- terra::ifel(!is.na(zero_tree) & zero_tree == 1, 0, rap_tree)

  # modeled cover, as % like RAP
  modeled <- load_modeled_cover(vmc = vmc) * 100
  stopifnot(terra::compareGeom(modeled, rap_tree))

  # shrub and herbaceous: RAP where RAP tree cover is below the cutoff
  rap_usable <- rap_tree < tree_cutoff
  shrub <- terra::ifel(rap_usable, rap_shrub, modeled$totalShrubCov)
  herb <- terra::ifel(rap_usable, rap_herb, modeled$totalHerbaceousCov)

  out <- c(tree, shrub, herb, rap_tree) / 100
  names(out) <- c("totalTreeCov", "totalShrubCov", "totalHerbaceousCov",
                  "rapTreeCov")
  out
}

#' Version of the modeled cover to predict a biomass model with
#'
#' For a data version built from modeled cover, its own cover version
#' (data_specs cover_vmc). For one built from RAP cover, the version of the
#' data version with the same pixels and modeled cover (data_specs
#' alt_vd$model). NULL for cover_source "rap".
#'
#' @param vd Data version the model was fit to, e.g. "d09".
#' @param cover_source Cover to predict with: "rap" or "model".
#' @param specs The data_specs list (Functions/models/model_specs.R).
#' @return Version in cover_specs$combined$all (e.g. "m25.51"), or NULL.
#' @examples
#' vd <- "d09"
#' cover_source <- "model"
#' specs <- data_specs
#' cover_vmc_for_prediction(vd = vd, cover_source = cover_source,
#'                          specs = specs)
cover_vmc_for_prediction <- function(vd, cover_source, specs = data_specs) {
  stopifnot(cover_source %in% c("rap", "model"), vd %in% names(specs))
  if (cover_source == "rap") return(NULL)

  vd_model <- if (specs[[vd]]$cover_source == "model") {
    vd
  } else {
    specs[[vd]]$alt_vd$model
  }
  if (is.null(vd_model)) stop("data_specs[['", vd, "']] has no alt_vd$model")
  vmc <- specs[[vd_model]]$cover_vmc
  if (is.null(vmc)) stop("data_specs[['", vd_model, "']] has no cover_vmc")
  vmc
}

#' Forest model and blending cutoffs behind a modeled cover version
#'
#' The tree cover of modeled cover version `cover_vmc` (load_modeled_cover())
#' is a combined tree cover (04_combine_tree.R), which blends a forest and a
#' non-forest tree cover model with weights from a forest classification
#' model. This follows cover_specs$combined from `cover_vmc` (all -> tree_all
#' -> tree) to that combined tree cover, and returns its forest
#' classification model and the blending cutoffs 04_combine_tree.R saved, so
#' other models can be blended with the same weights
#' (BiomassQuantity/Fit/03_blend_predictions.R, blend_weight()).
#'
#' @param cover_vmc Version in `cover_specs$combined$all`, e.g. "m25.51".
#' @param specs The `cover_specs` list (Functions/models/cover_specs.R).
#' @return One-row tibble: tree_vmc (version in cover_specs$combined$tree),
#'   forest_vc and forest_vmc (data and model version of the forest
#'   classification model), forest_score (its score layer, "prob" or
#'   "cover"), forest_threshold, score_low, score_high and blend_prop.
#' @examples
#' cover_vmc <- "m25.51"
#' specs <- cover_specs
#' forest_blend_params(cover_vmc = cover_vmc, specs = specs)
forest_blend_params <- function(cover_vmc, specs = cover_specs) {
  all_comp <- specs$combined$all[[cover_vmc]]$components
  if (is.null(all_comp)) stop("no spec for cover_specs$combined$all$", cover_vmc)
  tree_all_vmc <- all_comp$vmc[all_comp$component == "tree_all"]
  tree_all_comp <- specs$combined$tree_all[[tree_all_vmc]]$components
  tree_vmc <- tree_all_comp$vmc[tree_all_comp$component == "tree"]
  tree_comp <- specs$combined$tree[[tree_vmc]]$components
  forest <- tree_comp[tree_comp$component == "forest", ]
  stopifnot(nrow(forest) == 1,
            forest$cover_type == "classification",
            forest$cover_model == "forest")

  # written by 04_combine_tree.R: one row per component model, each with the
  # same blending parameters
  blend <- readr::read_csv(combined_tree_path(tree_vmc, "blend"),
                           show_col_types = FALSE)
  blend <- blend[blend$component == "forest", ]
  # the saved cutoffs must be for the forest model the spec names now
  stopifnot(nrow(blend) == 1, blend$vc == forest$vc,
            blend$vmc == forest$vmc)

  tibble::tibble(tree_vmc = tree_vmc,
                 forest_vc = forest$vc,
                 forest_vmc = forest$vmc,
                 forest_score = blend$forest_score,
                 forest_threshold = blend$forest_threshold,
                 score_low = blend$score_low,
                 score_high = blend$score_high,
                 blend_prop = blend$blend_prop)
}

#' Weight on the forest model of a biomass blend, for one climate
#'
#' In a blend (BiomassQuantity/Fit/03_blend_predictions.R), each cell gets
#' weight * forest model + (1 - weight) * non-forest model. The weight
#' depends on the blend's weight type (blend_weight_type()):
#' - "forest_prob": from the forest classification model's probability of
#'   forest, with the cutoffs of the tree cover blend (forest_blend_params(),
#'   blend_weight()): 0 in clear non-forest, 1 in clear forest, linear across
#'   a narrow band at the forest boundary.
#' - "tree_cover": the modeled tree cover as a fraction
#'   (load_modeled_cover()), e.g. 0.3 where tree cover is 30%, and 0 where
#'   the zero-tree layer set tree cover to 0.
#'
#' @param weight_type "forest_prob" or "tree_cover".
#' @param cover_vmc Version in `cover_specs$combined$all` of the modeled
#'   cover the blend's component models were predicted with, e.g. "m25.51".
#' @param scenario "current", "gridmet" or "<rcp>_<period>".
#' @param gcm GCM name for "<rcp>_<period>"; NULL for "current" and
#'   "gridmet".
#' @return Single-layer SpatRaster named weight (0-1), on the grid of the
#'   cover model predictions. For "current" that is the climate raster's grid,
#'   so align_raster() it to the snap grid.
#' @examples
#' weight_type <- "tree_cover"
#' cover_vmc <- "m25.51"
#' scenario <- "current"
#' gcm <- NULL
#' blend_weight_raster(weight_type = weight_type, cover_vmc = cover_vmc,
#'                     scenario = scenario, gcm = gcm)
blend_weight_raster <- function(weight_type, cover_vmc, scenario = "current",
                                gcm = NULL) {
  stopifnot(weight_type %in% c("forest_prob", "tree_cover"),
            is.null(gcm) == (scenario %in% c("current", "gridmet")))

  if (weight_type == "forest_prob") {
    fb <- forest_blend_params(cover_vmc)
    r <- terra::rast(cover_pred_path("classification", "forest", fb$forest_vc,
                                     fb$forest_vmc, scenario))
    # current and gridmet: a score and a class layer; futures: one score
    # layer per GCM
    score <- if (is.null(gcm)) r[[fb$forest_score]] else r[[gcm]]
    w <- blend_weight(terra::values(score, mat = FALSE),
                      score_low = fb$score_low,
                      threshold = fb$forest_threshold,
                      score_high = fb$score_high)
    out <- terra::rast(score, vals = w)
  } else {
    out <- load_modeled_cover(cover_vmc, scenario = scenario,
                              gcm = gcm)[["totalTreeCov"]]
  }

  w_range <- terra::global(out, c("min", "max"), na.rm = TRUE)
  stopifnot(w_range$min >= 0, w_range$max <= 1)
  names(out) <- "weight"
  out
}

#' Load total tree, shrub and herbaceous cover (fractions, 0-1)
#'
#' @param cover_source "rap" (RAP v3 means: herbaceous 2000-2023, tree and
#'   shrub 2019-2023, the GEDI period), "model" (`load_modeled_cover()`) or
#'   "hybrid" (`load_hybrid_cover()`; also has a rapTreeCov layer).
#' @param cover_vmc Version in `cover_specs$combined$all`; required for
#'   "model" and "hybrid", must be NULL for "rap".
#' @param root Root path for large files.
#' @return SpatRaster with layers named totalTreeCov, totalShrubCov and
#'   totalHerbaceousCov.
#' @examples
#' cover_source <- "hybrid"
#' cover_vmc <- "m25.51"
#' root <- paths$large
#' load_cover(cover_source = cover_source, cover_vmc = cover_vmc, root = root)
load_cover <- function(cover_source = c('rap', 'model', 'hybrid'),
                       cover_vmc = NULL,
                       root = paths$large) {
  cover_source = match.arg(cover_source)
  # a cover model version is needed for modeled and hybrid cover, and only
  # for them
  if (cover_source %in% c('model', 'hybrid')) stopifnot(!is.null(cover_vmc))
  if (cover_source == 'rap') stopifnot(is.null(cover_vmc))

  if (cover_source == 'model') {
    return(load_modeled_cover(vmc = cover_vmc))
  }
  if (cover_source == 'hybrid') {
    return(load_hybrid_cover(vmc = cover_vmc))
  }

  years = "2000-2023"
  p_cover_herb <- file.path(root, "Data_processed/CoverData/rap",
                            paste0("RAP_v3_cover_", years, "_1000m.tif"))
  # using woody cover from the gedi dataset period
  p_cover_woody <- file.path(root, "Data_processed/CoverData/rap",
                             paste0("RAP_v3_cover_", '2019-2023', "_1000m.tif"))
  
  stopifnot(file.exists(p_cover_herb, p_cover_woody))
  r_cover_herb <- terra::rast(p_cover_herb)$totalHerbaceousCov
  r_cover_woody <- terra::rast(p_cover_woody)[[c('totalTreeCov', 'totalShrubCov')]]
  c(r_cover_herb, r_cover_woody)/100 # RAP cover is %
}

# raster showing areas we'd like to classify as having zero trees, for one year
# zeroTree is the binary layer (1 if no trees, 0 otherwise); fracZeroTree the
# fraction (0-1) of the cell's natural-land, unburned 30 m pixels with < 3%
# tree cover. Not aligned to the snap grid (GEE export, one cell larger).
# year defaults to 2021, the default target year (1991-2020 normals)
read_zero_tree_raster <- function(layer = c('zeroTree', 'fracZeroTree'),
                                  year = 2021,
                                  root = paths$large) {
  
  # files output by "Analysis/Cover/DataPrep/02_rap_zero-tree_annual.js"
  layer <- match.arg(layer)
  file <- c(zeroTree = 'RAP_v3_annualZeroTree_lt3_2010-2024_1000m.tif',
            fracZeroTree = 'RAP_v3_annualFracZeroTree_lt3_2010-2024_1000m.tif')
  path <- file.path(root, 'Data_processed/CoverData/rap', file[[layer]])
  r <- terra::rast(path)
  lyr <- paste0('year_', year)
  stopifnot(length(year) == 1, lyr %in% names(r))
  r <- r[[lyr]]
  names(r) <- layer
  r
}

#' Read the 1 km annual RAP v3 cover for one functional group
#'
#' Wall-to-wall export from Analysis/Cover/DataPrep/01_rap_cover.js (mean of
#' RAP over each 1 km cell), aligned to the snap grid. Values are % cover.
#' Optionally masked by LCMAP (>= 90% keepable) and, for each year, by the
#' fire mask for that year (>= 90% unburned in the 20 years up to that year).
#'
#' @param pft Functional group: tree, shrub, herbaceous, or bare_ground.
#' @param years Years to keep (2000-2024); NULL keeps all.
#' @param mask_lcmap Logical; apply the LCMAP mask.
#' @param mask_fire Logical; apply each year's fire mask.
#' @param root Root path for large files.
#' @return SpatRaster on the snap grid, one layer per year (year_YYYY).
read_rap_cover_raster <- function(pft = c("tree", "shrub", "herbaceous",
                                          "bare_ground"),
                                  years = 2021, mask_lcmap = TRUE,
                                  mask_fire = TRUE, root = paths$large) {
  pft <- match.arg(pft)
  path <- file.path(root, "Data_processed/CoverData/rap",
                    paste0("RAP_v3_cover-", pft, "_2000-2024_1000m.tif"))
  stopifnot(file.exists(path))
  r <- terra::rast(path)
  if (!is.null(years)) {
    lyrs <- paste0("year_", years)
    stopifnot(all(lyrs %in% names(r)))
    r <- r[[lyrs]]
  }
  # GEE exports come back one cell larger in each direction than the snap grid
  snap <- read_mask()
  r <- align_raster(r, snap)

  mask_dir <- file.path(root, "Data_processed/masks")
  if (mask_lcmap) {
    lcmap <- terra::rast(file.path(mask_dir, "LCMAP_fracKeep_gte90_1000m.tif")) |>
      align_raster(snap)
    r <- terra::mask(r, lcmap, maskvalues = c(0, NA))
  }
  if (mask_fire) {
    fire <- terra::rast(file.path(mask_dir,
                                  "MTBS_fracUnburned_gte90_20yr_2000-2024_1000m.tif"))
    stopifnot(all(names(r) %in% names(fire)))
    # layer-wise: each RAP year is masked by the same year's fire layer
    fire <- align_raster(fire[[names(r)]], snap)
    r <- terra::mask(r, fire, maskvalues = c(0, NA))
  }
  r
}

#' Load EPA L3 ecoregion raster on the daymet grid
#'
#' @param root Root path for large files.
#' @return A single-layer SpatRaster with integer ecoregion IDs.
#' @export
load_ecoregion_raster <- function(
    epa_lev = NULL, 
    root = paths$large) {
  # file created in "Cover/DataPrep/01_rasterize_ecoregions.R"
  if (is.null(epa_lev)) epa_lev <- "L3"
  epa_lev <- match.arg(epa_lev, choices = c("L3", "L2"))
  p <- file.path(root, "Data_processed/regions",
                 paste0("EPA_", epa_lev, "_ecoregion_daymet_1000m.tif"))
  stopifnot(file.exists(p))
  r <- terra::rast(p)
  names(r) <- 'region'
  r
}

#' Load the EPA ecoregion ID lookup for the rasterized ecoregions
#'
#' `eco_id` is an arbitrary integer assigned when the shapefile was
#' rasterized, so it is only meaningful alongside this table. Always join it
#' rather than storing bare IDs downstream.
#'
#' @param epa_lev Ecoregion level, "L3" (default) or "L2".
#' @param root Root path for large files.
#' @return Tibble with eco_id, eco_code, eco_name.
#' @export
load_ecoregion_lookup <- function(epa_lev = NULL, root = paths$large) {
  # file created in "Cover/DataPrep/01_rasterize_ecoregions.R"
  if (is.null(epa_lev)) epa_lev <- "L3"
  epa_lev <- match.arg(epa_lev, choices = c("L3", "L2"))
  
  p <- file.path(root, "Data_processed/regions",
                 paste0("EPA_", epa_lev, "_ecoregion_lookup.csv"))
  stopifnot(file.exists(p))
  
  out <- readr::read_csv(p, show_col_types = FALSE)
  
  code_col <- if (epa_lev == "L3") "US_L3CODE" else "NA_L2CODE"
  name_col <- if (epa_lev == "L3") "US_L3NAME" else "NA_L2NAME"
  stopifnot(all(c("eco_id", code_col, name_col) %in% names(out)))
  
  out |>
    dplyr::select(eco_id,
                  eco_code = dplyr::all_of(code_col),
                  eco_name = dplyr::all_of(name_col)) |>
    dplyr::arrange(eco_id)
}

#' Load sagebrush biome mask raster
#'
#' Returns a SpatRaster with 1 inside the sagebrush biome, NA outside,
#' on the daymet 1km grid (trimmed to the biome, so its cell numbers differ
#' from the snap grid's). Caches the reprojected result; recomputes
#' if the source file changes. If the source file isn't there (e.g. on the
#' HPC), uses the cached raster (an error if force = TRUE). Input file is
#' from the holdrege et al 2024
#' data release (associated w/ fire ecology pub)
#'
#' @param path Path to the source raster.
#' @param cache_dir Directory for cached output.
#' @param force Logical; if TRUE, recompute even if cache exists.
#' @return A single-layer SpatRaster on the daymet grid.
#' @export
load_sagebrush_mask <- function(
    path = "../cheatgrass_fire/data_processed/data_publication/cell_number_ids.tif",
    cache_dir = file.path(paths$large, "Data_processed/cache"),
    force = FALSE) {
  
  cache_tif <- file.path(cache_dir, "sagebrush_mask_daymet.tif")
  cache_meta <- file.path(cache_dir, "sagebrush_mask_daymet.rds")
  
  if (!file.exists(path)) {
    if (!force && file.exists(cache_tif)) {
      message("Sagebrush mask source not found; using the cached ", cache_tif)
      return(terra::rast(cache_tif))
    }
    stop("Source file not found: ", path,
         "\n  See load_sagebrush_mask() for details.")
  }
  
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  
  file_info <- file.info(path)
  fingerprint <- paste(file_info$size, file_info$mtime)
  
  if (!force && file.exists(cache_tif) && file.exists(cache_meta)) {
    cached <- readRDS(cache_meta)
    if (identical(cached$fingerprint, fingerprint)) {
      return(terra::rast(cache_tif))
    }
  }
  
  r1 <- terra::rast(path)
  # daymet_grid defined in mapping.R
  r1 <- terra::project(r1, daymet_grid, method = "near")
  r1 <- terra::trim(r1)
  r_mask <- terra::ifel(r1 > 0, 1, NA)
  names(r_mask) <- "sagebrush_mask"
  
  terra::writeRaster(r_mask, cache_tif, overwrite = TRUE, datatype = "INT1U")
  saveRDS(list(fingerprint = fingerprint), cache_meta)
  
  r_mask
}

#' Whether rows of the training data are in the sagebrush region
#'
#' Looks up the sagebrush biome mask (load_sagebrush_mask()) at each row's
#' coordinates. By coordinates rather than cell number, because the mask is
#' trimmed, so its cell numbers differ from the snap grid's.
#'
#' @param dat Data frame with x and y (crs_daymet), e.g. from
#'   read_cover_training().
#' @return Logical vector, one value per row of dat (TRUE inside the region).
#' @examples
#' dat <- read_cover_training("c08")
#' in_sagebrush(dat = dat)
in_sagebrush <- function(dat) {
  stopifnot(c("x", "y") %in% names(dat))
  mask_r <- load_sagebrush_mask()
  values <- terra::extract(mask_r, as.matrix(dat[c("x", "y")]))
  !is.na(values$sagebrush_mask)
}

read_mask <- function() {
  # file created in 
  # Analysis/Cover/00_create_snap_raster.R
  # this is the reference grid/mask to be used downstream
  # cell values are integers (or NA)
  terra::rast(file.path(paths$large, "Data_processed", 'masks', 
              "daymet_conus_snap_1000m.tif"))
}

#' Available-area mask: LCMAP and 20-yr unburned in a given year
#'
#' 1 where the cell passes the LCMAP mask (>= 90% keepable) and was >= 90%
#' unburned in the 20 years up to `year` (layer year_<year> of the per-year
#' fire mask); NA elsewhere. For maps and CONUS samples. RAP sampling (06)
#' uses the 2011-2023 mean fire mask instead.
#'
#' @param year Year of the fire mask layer.
#' @param root Root path for large files.
#' @return Single-layer SpatRaster on the snap grid.
read_available_mask <- function(year = 2023, root = paths$large) {
  mask_dir <- file.path(root, "Data_processed/masks")
  snap <- read_mask()
  lcmap <- terra::rast(file.path(mask_dir, "LCMAP_fracKeep_gte90_1000m.tif")) |>
    align_raster(snap)
  fire <- terra::rast(file.path(mask_dir,
                                "MTBS_fracUnburned_gte90_20yr_2000-2024_1000m.tif"))
  lyr <- paste0("year_", year)
  stopifnot(lyr %in% names(fire))
  fire <- align_raster(fire[[lyr]], snap)
  
  out <- terra::ifel(!is.na(snap) & lcmap == 1 & fire == 1, 1, NA)
  names(out) <- paste0("available_", year)
  out
}

#' Read the cover training data (cover, climate and soils by pixel-year)
#'
#' Reads the table written by Cover/DataPrep/08_combine_cover_and_covariates.R.
#' The _3yr columns are dropped. Climate columns are renamed to the short names
#' in `climate_name_lookup()`: the _CLIM suffix is dropped and _3yrAnom is kept
#' (e.g. tmean_meanAnnAvg_CLIM -> MAT, tmean_meanAnnAvg_3yrAnom ->
#' MAT_3yrAnom). AWHC becomes awc.
#'
#' @param vc Cover data version (e.g. "c01"), usually `opt$vc`.
#' @param group NULL for all rows, or one cover group, to keep only the rows
#'   where that group's response is observed (not NA): tree, shrub,
#'   herbaceous, bare_ground (cover, %); needle, broad (share of tree); forb,
#'   c3_grass, c4_grass (share of herbaceous).
#' @param normalize Logical; z-score the climate and soil columns with the
#'   CONUS-wide means and sds, and divide the anomalies by their sd across a
#'   CONUS-wide sample of cell-years (see `read_scale_params()`). For versions
#'   without anomalies (c02), anomaly columns are an error.
#' @param as_sf Logical; return an sf data frame of cell-centre points in the
#'   CRS of `read_mask()`. The x and y columns are kept.
#' @param root Root path for large files.
#' @return Tibble, or sf data frame if `as_sf = TRUE`.
read_cover_training <- function(vc, group = NULL, normalize = FALSE,
                                as_sf = FALSE, root = paths$large) {
  group_cols <- c(tree = "cov_tree", shrub = "cov_shrub",
                  herbaceous = "cov_herbaceous",
                  bare_ground = "cov_bare_ground",
                  needle = "frac_needle", broad = "frac_broad",
                  forb = "frac_forb", c3_grass = "frac_c3",
                  c4_grass = "frac_c4")
  
  p <- file.path(root, "Data_processed/cover_combined",
                 paste0("cover_clim_soils_", vc, ".csv"))
  stopifnot(file.exists(p))
  if (!is.null(group)) group <- match.arg(group, names(group_cols))
  
  out <- readr::read_csv(p, show_col_types = FALSE) |>
    dplyr::select(-dplyr::ends_with("_3yr"))
  
  # short climate names, keeping the _3yrAnom suffix;
  # climate_name_lookup() errors on any name it doesn't know
  old <- stringr::str_subset(names(out), "_(CLIM|3yrAnom)$") |>
    setdiff("n_years_CLIM")
  long   <- stringr::str_replace(old, "_3yrAnom$", "_CLIM")
  suffix <- stringr::str_extract(old, "_3yrAnom$") |> tidyr::replace_na("")
  new    <- paste0(climate_name_lookup(long), suffix)
  names(out)[match(old, names(out))] <- new
  names(out)[names(out) == "AWHC"] <- climate_name_lookup("AWHC")
  
  if (normalize) {
    # versions without anomalies (c02: 2021 RAP-only sample, 05_rap2021_*.R)
    # (c02 left in here for legacy reasons)
    if (vc %in% c("c02")) {
      anom_cols <- stringr::str_subset(names(out), "_3yrAnom$")
      if (length(anom_cols) > 0) {
        stop(vc, " is not expected to have anomaly columns, but has: ",
             paste(anom_cols, collapse = ", "))
      }
    }
    sp <- read_scale_params(root = root)
    soil_vars <- c("soilDepth", "clay_surface", "clay", "sand", "coarse",
                   "carbon", "awc")
    vars <- c(new, soil_vars)
    # every predictor must have parameters, so none is left unscaled
    stopifnot(all(vars %in% names(out)), all(vars %in% sp$variable))
    out <- standardize(out, vars = vars, scale_df = sp)$data
  }
  
  if (!is.null(group)) {
    out <- dplyr::filter(out, !is.na(.data[[group_cols[[group]]]]))
  }
  
  if (as_sf) {
    out <- sf::st_as_sf(out, coords = c("x", "y"),
                        crs = terra::crs(read_mask()), remove = FALSE)
  }
  out
}

#' Read the predictor scaling parameters
#'
#' Written by Cover/DataPrep/09_compute_scale_params.R, and shared by all
#' models and cover data versions. Climate normals and soils: mean and sd
#' across CONUS cells. Anomalies (_3yrAnom): mean 0 and the sd across a fixed
#' CONUS-wide sample of cell-years, so scaling divides by the sd and keeps 0
#' as the normal.
#'
#' @param root Root path for large files.
#' @return Tibble with columns `variable`, `mean`, `sd` only (the `scale_df`
#'   format of `standardize()`, `standardize_raster()`, `unstandardize()` and
#'   `unstandardize_long()`). The CSVs also hold `n`, `source` and, for
#'   anomalies, `mean_obs`.
#' @examples
#' scale_df <- read_scale_params()
read_scale_params <- function(root = paths$large) {
  dir <- file.path(root, "Data_processed/scale_params")
  p <- file.path(dir, c("scale_params_climate_soils.csv",
                        "scale_params_anomalies.csv"))
  if (!all(file.exists(p))) {
    stop("missing: ", paste(p[!file.exists(p)], collapse = ", "),
         "; run Analysis/Cover/DataPrep/09_compute_scale_params.R")
  }
  
  out <- purrr::map(p, readr::read_csv, show_col_types = FALSE) |>
    dplyr::bind_rows() |>
    dplyr::select(variable, mean, sd)
  stopifnot(!anyDuplicated(out$variable))
  out
}


#' Read a fitted cover model
#'
#' @inheritParams cover_model_path
#' @return The list saved by the fitting script (e.g. fit, lambda, threshold,
#'   clusters, config, data).
#' @examples
#' cover_type <- "classification"
#' cover_model <- "forest"
#' vc <- "c01"
#' vmc <- "m01"
#' root <- paths$large
#' mod <- read_cover_model(cover_type = cover_type, cover_model = cover_model,
#'                         vc = vc, vmc = vmc, root = root)
read_cover_model <- function(cover_type, cover_model, vc, vmc,
                             root = paths$large) {
  p <- cover_model_path(cover_type, cover_model, vc, vmc, root = root)
  if (!file.exists(p)) stop("fitted model not found: ", p)
  readRDS(p)
}

#' In-sample and out-of-fold predictions at training pixel-years
#'
#' For a fitted model, the predictions saved with it (at the rows it was fit
#' to). For a combined model (cover_type "combined": tree, tree_all or
#' herbaceous), the table written by its combining script (04_combine_tree.R,
#' 05_combine_tree_all.R, 04_combine_herb.R), at every row of data version
#' `vc`, with a `fallback` column (see those scripts); for tree_all and
#' herbaceous, one row per pixel-year and `layer` (e.g. cover_needle,
#' share_c3; as the raster layers).
#'
#' @inheritParams cover_model_path
#' @return Tibble with cell, year, pred_in and pred_oof (% cover, or the
#'   score for classification models).
#' @examples
#' cover_type <- "combined"
#' cover_model <- "tree"
#' vc <- "c07"
#' vmc <- "m21.5"
#' root <- paths$large
#' read_cover_predictions(cover_type = cover_type, cover_model = cover_model,
#'                        vc = vc, vmc = vmc, root = root)
read_cover_predictions <- function(cover_type, cover_model, vc, vmc,
                                   root = paths$large) {
  if (cover_type != "combined") {
    return(read_cover_model(cover_type, cover_model, vc, vmc,
                            root = root)$predictions)
  }
  p <- combined_path(cover_model, vmc, "pixel_predictions", root = root,
                     vc = vc)
  if (!file.exists(p)) stop("combined predictions not found: ", p)
  readr::read_csv(p, show_col_types = FALSE)
}

#' Prediction raster of one component of a combined model
#'
#' @param component One row of a combined spec's `components` tibble
#'   (`cover_specs$combined`): `cover_type`, `cover_model`, `vc`, `vmc`.
#' @param scenario Climate scenario: "current", "BNU-ESM", "IPSL-CM5A-MR" or
#'   "gridmet" (files with a `cover` layer), or "<rcp>_<period>", e.g.
#'   "rcp45_2070-2099" (files with one layer per GCM; give `gcm`).
#' @param gcm GCM, for scenario "<rcp>_<period>"; NULL otherwise.
#' @return SpatRaster, one layer: % cover, or % of the total for proportion
#'   models.
#' @examples
#' component <- cover_specs$combined$herbaceous$m01.5$components[1, ]
#' scenario <- "current"
#' gcm <- NULL
#' read_component_pred(component = component, scenario = scenario, gcm = gcm)
read_component_pred <- function(component, scenario, gcm = NULL) {
  stopifnot(nrow(component) == 1)
  path <- if (component$cover_type == "combined") {
    combined_path(component$cover_model, component$vmc, "prediction",
                  scenario)
  } else {
    cover_pred_path(component$cover_type, component$cover_model,
                    component$vc, component$vmc, scenario)
  }
  r <- terra::rast(path)
  if (is.null(gcm)) {
    return(r[["cover"]])
  }
  # GCM files: one layer per GCM, named by GCM
  stopifnot(gcm %in% names(r))
  r[[gcm]]
}

#' Needleleaf and broadleaf tree cover
#'
#' For one version of `cover_specs$combined$tree_all`: reads the combined tree
#' cover (04_combine_tree.R) and the needleleaf share (proportion/needle,
#' 03_predict_raster.R) for one scenario, and splits tree cover between
#' needleleaf (share) and broadleaf (100 - share). Computed on the fly, not
#' written to disk.
#'
#' @param vmc Version in `cover_specs$combined$tree_all`, e.g. "m01.5".
#' @param scenario Climate scenario: "current", "BNU-ESM" or "IPSL-CM5A-MR".
#' @param specs The `cover_specs` list (Functions/models/cover_specs.R).
#' @return SpatRaster with layers `share_needle`, `share_broad` (% of tree
#'   cover) and `cover_needle`, `cover_broad` (% cover).
#' @examples
#' vmc <- "m01.5"
#' scenario <- "current"
#' specs <- cover_specs
#' tree_leaf_cover(vmc = vmc, scenario = scenario, specs = specs)
tree_leaf_cover <- function(vmc, scenario, specs = cover_specs) {
  spec <- specs$combined$tree_all[[vmc]]
  if (is.null(spec)) stop("no spec for cover_specs$combined$tree_all$", vmc)
  comp <- spec$components
  
  tree <- read_component_pred(comp[comp$component == "tree", ], scenario)
  needle <- read_component_pred(comp[comp$component == "needle", ], scenario)
  shares <- c(needle, 100 - needle)
  names(shares) <- c("needle", "broad")
  
  # the two shares sum to 100 already, so share_sum is dropped
  out <- split_cover(shares, tree)
  out[[setdiff(names(out), "share_sum")]]
}

#' All final cover layers for one version of the combined "all" model
#'
#' For one version of `cover_specs$combined$all`: tree cover and its
#' needleleaf part (`tree_all`), shrub cover, and herbaceous cover and its
#' C3, C4 and forb parts (`herbaceous`), for one scenario. Read from the saved
#' predictions, or computed on the fly (needleleaf), so the layers can be used
#' in reports or figures without repeating the calculations.
#'
#' @param vmc Version in `cover_specs$combined$all`, e.g. "m01.5".
#' @param scenario Climate scenario: "current", "BNU-ESM" or "IPSL-CM5A-MR".
#' @param specs The `cover_specs` list (Functions/models/cover_specs.R).
#' @return SpatRaster, all in %: `cover_tree`, `cover_needle`,
#'   `share_needle` (% of tree cover), `cover_shrub`, `cover_herbaceous`,
#'   `share_c3`, `share_c4`, `share_forb` (% of herbaceous cover, summing to
#'   100), `cover_c3`, `cover_c4`, `cover_forb`, and
#'   `cover_bare_ground` if the spec has a bare_ground component.
#' @examples
#' vmc <- "m01.5"
#' scenario <- "current"
#' specs <- cover_specs
#' read_combined_all(vmc = vmc, scenario = scenario, specs = specs)
read_combined_all <- function(vmc, scenario, specs = cover_specs) {
  spec <- specs$combined$all[[vmc]]
  if (is.null(spec)) stop("no spec for cover_specs$combined$all$", vmc)
  comp <- spec$components
  tree_vmc <- comp$vmc[comp$component == "tree_all"]
  herb_vmc <- comp$vmc[comp$component == "herbaceous"]
  
  # total tree and herbaceous cover: the components the splits were made from
  tree_comp <- specs$combined$tree_all[[tree_vmc]]$components
  herb_comp <- specs$combined$herbaceous[[herb_vmc]]$components
  tree <- read_component_pred(tree_comp[tree_comp$component == "tree", ],
                              scenario)
  herb <- read_component_pred(herb_comp[herb_comp$component == "herbaceous", ],
                              scenario)
  shrub <- read_component_pred(comp[comp$component == "shrub", ], scenario)
  
  leaf <- tree_leaf_cover(tree_vmc, scenario, specs = specs)
  herb_types <- terra::rast(combined_path("herbaceous", herb_vmc, "prediction",
                                          scenario))
  
  names_leaf <- c("cover_needle", "share_needle", "cover_broad", "share_broad")
  names_herb_type <- c("share_c3", "share_c4", "share_forb",
                       "cover_c3", "cover_c4", "cover_forb")
  out <- c(tree, leaf[[names_leaf]], shrub, herb,
           herb_types[[names_herb_type]])
  names(out) <- c("cover_tree", names_leaf,
                  "cover_shrub", "cover_herbaceous",
                  names_herb_type)
  if ("bare_ground" %in% comp$component) {
    bare <- read_component_pred(comp[comp$component == "bare_ground", ],
                                scenario)
    names(bare) <- "cover_bare_ground"
    out <- c(out, bare)
  }
  out
}


# paths -------------------------------------------------------------------




#' Path to a fitted cover model file
#'
#' The file name is defined only here, so the fitting, prediction and
#' diagnostics scripts can't drift apart.
#'
#' @param cover_type Model family: "classification", "cover" or "proportion".
#' @param cover_model Model within the family, e.g. "forest".
#' @param vc Cover data version, e.g. "c01".
#' @param vmc Cover model version, e.g. "m01".
#' @param root Root path for large files.
#' @return File path (character).
#' @examples
#' cover_type <- "classification"
#' cover_model <- "forest"
#' vc <- "c01"
#' vmc <- "m01"
#' root <- paths$large
#' cover_model_path(cover_type = cover_type, cover_model = cover_model,
#'                  vc = vc, vmc = vmc, root = root)
cover_model_path <- function(cover_type, cover_model, vc, vmc,
                             root = paths$large) {
  file.path(root, "Data_processed", "CoverData", "Fit",
            paste0(cover_type, "_", cover_model, "_", vc, "-", vmc, ".rds"))
}

#' Path to a cover model's prediction raster
#'
#' As written by 03_predict_raster.R; the file name is defined only here and
#' in that script.
#'
#' @inheritParams cover_model_path
#' @param scenario Climate scenario: "current", "BNU-ESM" or "IPSL-CM5A-MR"
#'   (1 km); or "gridmet", "<rcp>_<period>" (one layer per GCM) or
#'   "<rcp>_<period>_summary" (min, median, max across GCMs) (4 km), e.g.
#'   "rcp45_2070-2099".
#' @return File path (character).
#' @examples
#' cover_type <- "classification"
#' cover_model <- "forest"
#' vc <- "c02"
#' vmc <- "m01.0"
#' scenario <- "current"
#' root <- paths$large
#' cover_pred_path(cover_type = cover_type, cover_model = cover_model,
#'                 vc = vc, vmc = vmc, scenario = scenario, root = root)
cover_pred_path <- function(cover_type, cover_model, vc, vmc, scenario,
                            root = paths$large) {
  file.path(root, "Data_processed", "CoverData", "Predictions",
            paste0(cover_type, "_", cover_model, "_", vc, "-", vmc, "_",
                   scenario, ".tif"))
}

#' Paths for combined predictions (04_combine_*.R)
#'
#' No data version in the name, except for the pixel-year predictions: the
#' component models can come from different versions (see
#' `cover_specs$combined`).
#'
#' @param cover_model Combined model, e.g. "tree" or "herbaceous".
#' @param vmc Combination version, e.g. "m01.5".
#' @param what "prediction" (raster, one per scenario), "blend" (tree: csv of
#'   the component models and blending parameters), "components" (csv of
#'   the component models), "gcm_deltas" (csv, gcm_deltas()) or
#'   "pixel_predictions" (csv of the combined
#'   predictions at the pixel-years of data version `vc`).
#' @param scenario Climate scenario, for `what = "prediction"`.
#' @param root Root path for large files.
#' @param vc Data version predicted on, for `what = "pixel_predictions"`.
#' @return File path (character).
#' @examples
#' cover_model <- "herbaceous"
#' vmc <- "m01.5"
#' what <- "prediction"
#' scenario <- "current"
#' root <- paths$large
#' combined_path(cover_model = cover_model, vmc = vmc, what = what,
#'               scenario = scenario, root = root)
combined_path <- function(cover_model, vmc,
                          what = c("prediction", "blend", "components",
                                   "pixel_predictions", "gcm_deltas"),
                          scenario = NULL, root = paths$large, vc = NULL) {
  what <- match.arg(what)
  dir <- file.path(root, "Data_processed", "CoverData")
  stem <- paste0("combined_", cover_model, "_", vmc)
  if (what == "pixel_predictions") {
    stopifnot(!is.null(vc))
    return(file.path(dir, "Fit", paste0(stem, "_", vc, "_", what, ".csv")))
  }
  if (what != "prediction") {
    return(file.path(dir, "Fit", paste0(stem, "_", what, ".csv")))
  }
  stopifnot(!is.null(scenario))
  file.path(dir, "Predictions", paste0(stem, "_", scenario, ".tif"))
}

# combined tree cover (04_combine_tree.R); see combined_path()
combined_tree_path <- function(vmc, what = c("prediction", "blend"),
                               scenario = NULL, root = paths$large) {
  combined_path("tree", vmc, match.arg(what), scenario, root)
}

# downloading files -----------------------------------------

#' Download a file from Drive if it is newer than the local copy
#'
#' @param drive_row One-row tibble from drive_ls with modifiedTime column.
#' @param local_dir Local directory to save to.
#' @return Invisible path to local file, or NULL if skipped.
download_if_newer <- function(drive_row, local_dir) {
  local_path <- file.path(local_dir, drive_row$name)
  
  if (file.exists(local_path)) {
    local_mtime <- file.mtime(local_path)
    drive_mtime <- as.POSIXct(drive_row$modifiedTime, format = "%Y-%m-%dT%H:%M:%OS", tz = "UTC")
    if (!is.na(local_mtime) && local_mtime >= drive_mtime) {
      message("Skipping (local is current): ", drive_row$name)
      return(invisible(NULL))
    }
  }
  
  message("Downloading: ", drive_row$name)
  drive_download(file = drive_row$id, path = local_path, overwrite = TRUE)
  invisible(local_path)
}




# observed biomass datasets -----------------------------------------------

# aboveground biomass of live shrubs from Wright et al 2015
read_prepare_wright <- function() {
  
  dir <- file.path(paths$large, "Data_raw/BiomassDataSources",
                   "wright_sagebrush_fuels", "Data")
  p <- file.path(dir, "Pre-burn biomass.csv")
  dat <- read_csv(p)
  
  cover <- read_csv(file.path(dir, "Cover and Height.csv"))
  
  cover2 <- cover |> 
    # Pre-burn vegetation cover: sage, other shrub
    rename(shrubCover = p_sa_os) |> 
    select(siteid, shrubCover)
  
  
  dat2 <- dat |> 
    # Pre-burn biomass of live other shrub
    # plus Pre-burn biomass of live sage
    # units are Mg/ha
    mutate(shrubBiomass = b_los + b_ls) |> 
    select(siteid, shrubBiomass) |> 
    left_join(cover2, by = 'siteid') |>
    mutate(shrubBiomass_potential = shrubBiomass/(shrubCover/100))
  
  site <- read_csv(file.path(dir, "Site variables.csv"))
  
  # Merge with site data
  dat3 <- site |> 
    select(siteID, lat, long) |> 
    # source CSV stores western longitudes as positive values
    mutate(long = -abs(long)) |> 
    left_join(dat2, by = c("siteID" = "siteid")) |> 
    sf::st_as_sf(coords = c("long", "lat"), crs = 4326, remove = FALSE) |> 
    rename(site = siteID) |> 
    select(-long, -lat)
  
  dat3
}


#' Read and prepare Sevilleta SEV-182 shrub biomass data
#'
#' Loads the per-quadrat biomass CSV, filters to shrub species, and joins
#' hardcoded site coordinates extracted from the package EML metadata.
#'
#' @return An sf data frame of shrub biomass observations with site
#'   coordinates (WGS84).
#' @noRd
read_prepare_sevilleta <- function() {
  dir <- file.path(paths$large, "Data_raw/BiomassDataSources",
                   "sevilleta_agb")
  
  dat <- read_csv(file.path(dir, 'sev182_NPP_core_biomass.csv'))
  
  # site coordinates copied from package EML metadata
  # (geographicCoverage blocks in eml_metadata.xml)
  sites <- tibble::tribble(
    ~site,           ~lon,      ~lat,
    "core_black",    -106.736,  34.3331,
    "core_blue",     -106.631,  34.3348,
    "core_creosote", -106.736,  34.3331
  )
  
  shrub_biomass <- dat |>
    filter(FunctionalGroup == 'shrub') |>
    # sum across shrub species within each quadrat-season
    group_by(site, year, season, web, plot, quad) |>
    summarise(biomass_g_m2 = sum(biomass.BM, na.rm = TRUE), 
              cover = sum(cover, na.rm = TRUE),
              .groups = "drop") |>
    # take peak (max across seasons) within each quadrat-year
    group_by(site, year, web, plot, quad) |>
    summarise(peak_g_m2 = max(biomass_g_m2, na.rm = TRUE),
              cover = max(cover, na.rm = TRUE), 
              .groups = "drop") |>
    # average across quadrats within site-year
    group_by(site, year) |>
    summarise(
      # this file indicates quadrats are 1m x 1m:
      # https://portal.edirepository.org/nis/metadataviewer?packageid=knb-lter-sev.129.258322&contentType=application/xml
      # so units are g/m2
      peak_g_m2  = mean(peak_g_m2, na.rm = TRUE),
      peak_Mg_ha = peak_g_m2 * 0.01,
      shrubCover = mean(cover, na.rm = TRUE),
      n_quadrats = n(),
      .groups    = "drop"
    ) |> 
    rename(shrubBiomass = peak_Mg_ha) |> 
    mutate(shrubBiomass_potential = shrubBiomass/(shrubCover/100)) |> 
    select(-peak_g_m2) |> 
    left_join(sites, by = "site") |> 
    sf::st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE) |> 
    select(-lat, -lon)
  shrub_biomass
}


#' Read and prepare Jornada Basin LTER NPP shrub biomass data
#'
#' Loads the per-quadrat biomass CSV (knb-lter-jrn.210011001), filters to
#' shrub and sub-shrub species (`form %in% c("SHRUB", "S-SHR")`), and
#' aggregates to site-year means following the same logic as
#' `read_prepare_sevilleta()`. Per-site coordinates are not available in
#' the package metadata; a single centroid of the bounding box is used for
#' all sites.
#'
#' @return An sf data frame of shrub biomass observations with centroid
#'   coordinates (WGS84).
read_prepare_jornada <- function() {
  dir <- file.path(paths$large, "Data_raw/BiomassDataSources",
                   "jornada_agb")

  dat <- read_csv(file.path(dir, "quadrat_plant_volume_and_biomass_data.csv"))

  # bounding box from EML metadata (eml_metadata.xml):
  # west = -106.865, east = -106.713, south = 32.488, north = 32.669
  # Per-site coordinates unavailable; use centroid for all sites
  bbox_lon <- mean(c(-106.865, -106.713))
  bbox_lat <- mean(c(32.488, 32.669))

  shrub_biomass <- dat |>
    filter(form %in% c("SHRUB", "S-SHR")) |>
    # sum across shrub species within each quadrat-season
    group_by(site, zone, year, season, quad) |>
    summarise(biomass_g_m2 = sum(biomass, na.rm = TRUE),
              cover = sum(cum_cover, na.rm = TRUE),
              .groups = "drop") |>
    # take peak (max across seasons) within each quadrat-year
    group_by(site, zone, year, quad) |>
    summarise(peak_g_m2 = max(biomass_g_m2, na.rm = TRUE),
              cover = max(cover, na.rm = TRUE),
              .groups = "drop") |>
    # average across quadrats within site-year
    group_by(site, zone, year) |>
    summarise(
      # quadrats are 1m x 1m so biomass is g/m2
      peak_g_m2  = mean(peak_g_m2, na.rm = TRUE),
      peak_Mg_ha = peak_g_m2 * 0.01,
      shrubCover = mean(cover, na.rm = TRUE),
      n_quadrats = n(),
      .groups    = "drop"
    ) |>
    rename(shrubBiomass = peak_Mg_ha) |>
    mutate(shrubBiomass_potential = shrubBiomass / (shrubCover / 100)) |>
    select(-peak_g_m2) |>
    mutate(lon = bbox_lon, lat = bbox_lat) |>
    sf::st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE) |> 
    select(-lon, -lat)

  shrub_biomass
}

# read in field data of shrub biomass observations
read_shrub_biomass <- function() {
  dat_l <- list(wright = read_prepare_wright(),
       jornada = read_prepare_jornada(),
       sevilleta = read_prepare_sevilleta())
  
  dat <- map(dat_l, sf::st_transform, crs = crs_daymet) |> 
    bind_rows(.id = 'study')
  dat
}
