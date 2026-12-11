# purpose: create specifications for various model types

# build list as new model version are developed

dll_path1 <- "src/cwexp_lognormal_en_tmb.cpp"

# version that used log1p() in likelihood
dll_path2 <- "src/cwexp_lognormal_en_tmb2.cpp"

pfts1 <- c("shrub", "needleLeavedTree", "broadLeavedTree", "C3Gram", "C4Gram", 
           "Forb")

pfts2 <- c("shrub", 'totalTree', 'totalHerbaceous')

model_specs <- list(
  'm01' = list(
    pred_vars = c("tmean_CLIM",
                  "precip_CLIM",
                  "PrecipTempCorr_CLIM",
                  "sand"),
    inter = NULL,
    dll_path = dll_path1,
    pfts = pfts1
  ),
    'm02' = list(
    pred_vars = c("tmean_CLIM",
                   "precip_CLIM",
                   "PrecipTempCorr_CLIM"),
    inter = NULL,
    dll_path = dll_path1,
    pfts = pfts1
  ),
  'm03' = list(
    pred_vars = c("tmean_CLIM",
                  "precip_CLIM",
                  "PrecipTempCorr_CLIM",
                  "sand"),
    inter = NULL,
    dll_path = dll_path2,
    pfts = pfts1
  ),
  'm04' = list(
    pred_vars = c("tmean_CLIM",
                  "precip_CLIM",
                  "PrecipTempCorr_CLIM"),
    inter = NULL,
    dll_path = dll_path2,
    pfts = pfts1
  ),
  'm05' = list(
    pred_vars = c("tmean_CLIM",
                  "precip_CLIM",
                  "PrecipTempCorr_CLIM"),
    inter = NULL,
    dll_path = dll_path2,
    pfts = pfts2
  ),
  'm06' = list(
    pred_vars = c("tmean_CLIM",
                  "precip_CLIM",
                  "PrecipTempCorr_CLIM"),
    inter = NULL,
    # testing version that limits alpha to >=0
    dll_path = "src/cwexp_lognormal_en_tmb3.cpp",
    pfts = pfts2
  ),
  'm07' = list(
    pred_vars = c("tmean_CLIM",
                  "precip_CLIM",
                  "PrecipTempCorr_CLIM"),
    inter = NULL,
    # testing version that limits alpha to >=0
    dll_path = dll_path2,
    pfts = pfts2,
    fix_alpha_pfts = c('totalHerbaceous'),
    fix_alpha_filter = list(
      # columns to require near-zero for the subset
      exclude_cols = c('totalTreeCov', 'shrubCov'),
      max_cover = c(0.1, 0.1)  # threshold for "absent"
    )),
  'm08' = list(
    pred_vars = c("tmean_CLIM",
                  "precip_CLIM",
                  "PrecipTempCorr_CLIM",
                  "sand"),
    inter = NULL,
    # testing version that limits alpha to >=0
    dll_path = dll_path2,
    pfts = pfts1,
    fix_alpha_pfts = c("C3Gram", "C4Gram", "Forb"),
    fix_alpha_filter = list(
      # columns to require near-zero for the subset
      exclude_cols = c('totalTreeCov', 'shrubCov'),
      # usually fit to data where cover is pre-trimmed
      max_cover = c(0.1, 0.1)  # threshold for "absent"
  )),
  'm09' = list(
    herb = list(
      pred_vars = c("MAT", "MAP", "PrecipTempCorr"),
      inter = NULL,
      dll_path = dll_path2,
      cover_cols = "totalHerbaceousCov",
      fix_alpha_pfts = NULL,
      fix_alpha_filter = NULL
    ),
    woody = list(
      pred_vars = c("MAT", "MAP", "PrecipTempCorr"),
      inter = NULL,
      dll_path = dll_path2,
      cover_cols = c("totalTreeCov", "totalShrubCov"),
      fix_alpha_pfts = NULL,
      fix_alpha_filter = NULL
    )
  ),
  'm10' = list(
    herb = list(
      pred_vars = c("MAT", "MAP", "PrecipTempCorr"),
      formula_extras = c("I(MAT^2)"),
      inter = NULL,
      dll_path = dll_path2,
      cover_cols = "totalHerbaceousCov"
    ),
    woody = list(
      pred_vars = c("MAT", "MAP", "PrecipTempCorr"),
      formula_extras = c("I(MAT^2)"),
      inter = NULL,
      dll_path = dll_path2,
      cover_cols = c("totalTreeCov", "totalShrubCov")
    )
  ),
  'm11' = list(
    herb = list(
      pred_vars = c("MAT", "MAP", "PrecipTempCorr", 'isothermality', 'awc'),
      formula_extras = c("I(MAT^2)"),
      dll_path = dll_path2,
      cover_cols = "totalHerbaceousCov"
    ),
    woody = list(
      pred_vars = c("MAT", "MAP", "PrecipTempCorr", 'isothermality', 'awc'),
      formula_extras = c("I(MAT^2)"),
      dll_path = dll_path2,
      cover_cols = c("totalTreeCov", "totalShrubCov")
    )
  ),
  'm12' = list(
    herb = list(
      pred_vars = c("MAT", "MAP", "PrecipTempCorr", 'isothermality', 'awc'),
      formula_extras = c("I(MAT^2)", 'MAT:MAP'),
      dll_path = dll_path2,
      cover_cols = "totalHerbaceousCov"
    ),
    woody = list(
      pred_vars = c("MAT", "MAP", "PrecipTempCorr", 'isothermality', 'awc'),
      formula_extras = c("I(MAT^2)", 'MAT:MAP'),
      dll_path = dll_path2,
      cover_cols = c("totalTreeCov", "totalShrubCov")
    )
  ),
  'm13' = list(
    herb = list(
      pred_vars = c("MAT", "MAP", "PrecipTempCorr", 'isothermality', 'awc'),
      formula_extras = c("I(MAT^2)", "MAT:PrecipTempCorr", 'MAT:MAP',
                         'MAP:PrecipTempCorr'),
      dll_path = dll_path2,
      cover_cols = "totalHerbaceousCov"
    ),
    woody = list(
      pred_vars = c("MAT", "MAP", "PrecipTempCorr", 'isothermality', 'awc'),
      formula_extras = c("I(MAT^2)", "MAT:PrecipTempCorr", 'MAT:MAP',
                         'MAP:PrecipTempCorr'),
      dll_path = dll_path2,
      cover_cols = c("totalTreeCov", "totalShrubCov")
    )
  ),
  # same as 13 but w/ min selection rule
  'm13.1' = list(
    herb = list(
      pred_vars = c("MAT", "MAP", "PrecipTempCorr", 'isothermality', 'awc'),
      formula_extras = c("I(MAT^2)", "MAT:PrecipTempCorr", 'MAT:MAP',
                         'MAP:PrecipTempCorr'),
      dll_path = dll_path2,
      cover_cols = "totalHerbaceousCov",
      cv = list(select_rule = "min") # lambda with the lowest CV error
    ),
    woody = list(
      pred_vars = c("MAT", "MAP", "PrecipTempCorr", 'isothermality', 'awc'),
      formula_extras = c("I(MAT^2)", "MAT:PrecipTempCorr", 'MAT:MAP',
                         'MAP:PrecipTempCorr'),
      dll_path = dll_path2,
      cover_cols = c("totalTreeCov", "totalShrubCov"),
      cv = list(select_rule = "min") # lambda with the lowest CV error
    )
  ),
  # same as 13.1 but w/ elastic net (en_alpha = 0.5) for herb
  'm13.2' = list(
    herb = list(
      pred_vars = c("MAT", "MAP", "PrecipTempCorr", 'isothermality', 'awc'),
      formula_extras = c("I(MAT^2)", "MAT:PrecipTempCorr", 'MAT:MAP',
                         'MAP:PrecipTempCorr'),
      dll_path = dll_path2,
      cover_cols = "totalHerbaceousCov",
      cv = list(select_rule = "min", # lambda with the lowest CV error
                en_alpha = 0.5)
    )
  ),
  # m2x.x: blends (Fit/03_blend_predictions.R), no model of their own. Used
  # with a blend data version (data_specs blend, e.g. d10.12): the model
  # version fit to its non-forest and to its forest data version
  # (blend_component_suffixes()), and how the forest model's weight is set
  # (blend_weight_raster()): "forest_prob", from the forest classification
  # model, across a narrow band at the forest boundary; "tree_cover", the
  # modeled tree cover (0-1) everywhere
  # m13.1 for both, weight from the probability of forest
  'm21.1' = list(
    herb = list(
      blend = c(nonforest = "m13.1", forest = "m13.1"),
      weight = "forest_prob"
    )
  ),
  # as m21.1, but the forest model's weight is the modeled tree cover, so
  # the non-forest model also fills the space between trees in forests
  'm21.2' = list(
    herb = list(
      blend = c(nonforest = "m13.1", forest = "m13.1"),
      weight = "tree_cover"
    )
  )
)

# for sampling purer pixels
# this is version_purer or 'vp'
purer_specs = list(
  'p01' = list(
    q = 0.9,
    min_raw_cover = 0.05
  ),
  'p02' = list(
    q = 0.98,
    min_raw_cover = 0.05
  ),
  'p03' = list(
    q = 0,
    min_raw_cover = 0.05
  ),
  'p04' = list(
    woody = list(
      q = 0.95, min_raw_cover = 0.05
    ),
    herb = list(
      q = NULL, n_sample = 3e4
    )
  ),
  'p04.1' = list(
    woody = list(
      q = 0.95, min_raw_cover = 0.05,
      score_full_data = TRUE
    )
  ),
  'p04.2' = list(
    woody = list(
      q = 0.95, min_raw_cover = 0.05,
      score_full_data = TRUE,
      n_folds = 10
    ),
    herb = list(
      q = NULL, n_sample = 1e5,
      n_folds = 10
    )
  ),
  'p05' = list(
    woody = list(
      q = 0.80, min_raw_cover = 0.05
    )),
  'p06' = list(
    woody = list(
      q = NULL, n_sample = 5e5,
      score_full_data = TRUE
    ),
    herb = list(
      q = NULL, n_sample = 5e5,
      score_full_data = TRUE
    )
  )
)

# data version specs for 06_sample_training_data.R
# d05-d08 were built with the old climate raster and old modeled cover; they
# can't be recreated with the current code.
# cover_vmc (only when cover_source is "model" or "hybrid"): version of the
# combined "all" cover model (cover_specs$combined$all) the modeled cover
# comes from
# alt_vd$model: the data version with the same pixels and modeled cover, used
# to predict and evaluate with modeled cover (cover_vmc_for_prediction(),
# Evaluate/01_model_diagnostics_hw.Rmd)
# parent and rows: a subset of the parent's data, the rows where `rows` (a
# quoted condition) is TRUE (read_analysis_ready_hw()); no file of its own
# blend: the non-forest and forest data versions of a blend
# (Fit/03_blend_predictions.R; model_specs blend); no data of its own
# model_types: the model types the data version is for (main.R); NULL for
# both
data_specs <- list(
  'd05' = list(
    n_sample = 500000,
    k_regions = 20,
    run_herb = TRUE,
    cover_source = "rap"
  ),
  'd06' = list(
    n_sample = NULL,
    k_regions = "L3",
    run_herb = TRUE,
    cover_source = "rap",
    alt_vd = list(model = "d08") # same dataset but with the alternate cover model
  ),
  'd07' = list(
    n_sample = NULL,
    k_regions = "L2",
    run_herb = FALSE,
    cover_source = "rap"
  ),
  'd08' = list(
    n_sample = NULL,
    k_regions = "L3",
    run_herb = TRUE,
    cover_source = "model"
  ),
  # as d08, with cover from the m25.51 cover models, Daymet 1991-2020
  # normals, and the scaling constants shared with the cover models
  'd09' = list(
    n_sample = NULL,
    k_regions = "L3",
    run_herb = TRUE,
    cover_source = "model",
    cover_vmc = "m25.51"
  ),
  # as d09, with hybrid cover (load_hybrid_cover()): RAP 2021 tree cover (0
  # where the zero-tree layer is 1); RAP 2021 shrub and herbaceous cover where
  # RAP tree cover is < 10%, modeled (m25.51) cover elsewhere
  'd10' = list(
    n_sample = NULL,
    k_regions = "L3",
    run_herb = TRUE,
    cover_source = "hybrid",
    cover_vmc = "m25.51",
    alt_vd = list(model = "d09")
  ),
  # d10 split for separate herbaceous models in non-forest and forest, by the
  # RAP tree cover load_hybrid_cover() splits on (its tree_cutoff, 10%): d10.1
  # has RAP herbaceous cover, d10.2 modeled herbaceous cover. Predicted and
  # evaluated with modeled cover, as d10
  'd10.1' = list(
    parent = "d10",
    rows = quote(rapTreeCov < 0.1),
    model_types = "herb",
    cover_source = "hybrid",
    cover_vmc = "m25.51",
    alt_vd = list(model = "d09")
  ),
  'd10.2' = list(
    parent = "d10",
    rows = quote(rapTreeCov >= 0.1),
    model_types = "herb",
    cover_source = "hybrid",
    cover_vmc = "m25.51",
    alt_vd = list(model = "d09")
  ),
  # blend of the models fit to d10.1 (non-forest) and d10.2 (forest)
  'd10.12' = list(
    blend = c(nonforest = "d10.1", forest = "d10.2"),
    model_types = "herb",
    cover_source = "hybrid",
    cover_vmc = "m25.51",
    alt_vd = list(model = "d09")
  )
)
