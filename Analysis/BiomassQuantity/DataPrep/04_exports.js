/*
Export a GeoTIFF of RAP herbaceous biomass, masked with the LCMAP and fire
masks, to Google Drive for downstream use in the R modeling pipeline.

Input assets created in:
  - RAP herbaceous biomass: BiomassQuantity/DataPrep/02_rap_mean.js
  - LCMAP fracKeep:         Cover/DataPrep/01_create_lcmap_mask.js
  - fire mask (per year):   Cover/DataPrep/01_fire_everBurned_windows.js,
                            Cover/DataPrep/02_fire_fracUnburned.js

The masks are the same assets used for the cover data (Cover/DataPrep/
03_export_masks.js), so they are only created in one place.

Fire mask: the per-year asset is 1 where less than 10% of the cell burned in
the preceding 20 years. The band for yearEnd (biomass period end) is used, so
the window (yearEnd-19 to yearEnd) covers every year of the biomass mean.

Author: Martin Holdrege
Started: April 2026
*/

// dependencies -------------------------------------

var fg = require('users/MartinHoldrege/PED_vegClimModels2:Functions/gee/general.js');

// params -------------------------------------------

// years of the RAP biomass mean (02_rap_mean.js)
var yearStart = 2019;
var yearEnd = 2023;

var maskCutoffLcmap = 0.9; // same as Cover/DataPrep/03_export_masks.js
var maskCutoffFire = 0.9;  // keep where at least this fraction is unburned

// fire mask asset parameters (Cover/DataPrep/02_fire_fracUnburned.js)
var fireWindowLength = 20;
var fireYearStart = 2000;
var fireYearEnd = 2024;
var fireMaskYear = yearEnd;

var driveFolder = 'PED_vegClimModels2';

// masks --------------------------------------------

// created in Cover/DataPrep/01_create_lcmap_mask.js
var lcmapMask = ee.Image(fg.pathAsset + 'masks/LCMAP_fracKeep' + fg.resLabel)
  .gte(maskCutoffLcmap);

// created in Cover/DataPrep/02_fire_fracUnburned.js; already binary, 1 = keep
var fireMask = ee.Image(fg.pathAsset + 'fire/MTBS_fracUnburned_gte' +
    maskCutoffFire * 100 + '_' + fireWindowLength + 'yr_' +
    fireYearStart + '-' + fireYearEnd + fg.resLabel)
  .select('year_' + fireMaskYear);

// RAP herbaceous biomass ---------------------------

// created in 02_rap_mean.js
var rapBioAssetName = 'RAP_v3_herbaceousAGB_' + yearStart + '-' + yearEnd + fg.resLabel;
var rapBioFileName = 'RAP_v3_herbaceousAGB_mask-Lcmap' + maskCutoffLcmap * 100 +
  '-Fire' + maskCutoffFire * 100 + '_' + yearStart + '-' + yearEnd + fg.resLabel;

var rapBio = ee.Image(fg.pathAsset + 'rap/' + rapBioAssetName)
  .updateMask(fg.maskConus)
  .updateMask(lcmapMask)
  .updateMask(fireMask);

fg.exportDrive(rapBio, rapBioFileName, driveFolder);

// visualize ----------------------------------------

Map.addLayer(rapBio, {min: 0, max: 2, palette: 'white,green'},
  'herbaceous AGB (masked)', false);
Map.addLayer(fireMask, {min: 0, max: 1, palette: 'red,white'},
  'fire keep ' + fireMaskYear, false);
