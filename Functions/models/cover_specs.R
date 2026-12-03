# Specifications for the cover models.
#
# Nested: family -> response -> model version. The family decides which
# fitting script runs, the response names what is modelled, and the version
# (m01, m02, ...) is one set of decisions for that response.
#
#   classification  binomial lasso           02_fit_classification.R
#   cover           continuous cover         03_fit_cover.R
#                   (quasibinomial, or a ranger regression forest; beta
#                   later)
#   proportion      shares of a total        02_fit_cover.R
#                   (as cover; stored 0-1, modelled as % of the total)
#
# Every spec has:
#   response      column in the cover training data
#   rows          which pixel-years to fit to: "all", or a quoted condition on
#                 the training data in original units, e.g. quote(MAP < 700)
#                 (see select_rows())
#   engine        "glmnet" (penalized regression), "ranger" (random forest),
#                 "grpreg" (hierarchical group lasso: x^2 only enters with
#                 x, and x:z with x and z; see hier_groups()), "grplasso"
#                 (hierarchical group lasso that also fits proportions, with
#                 the hierarchy rule in grplasso$hierarchy) or "gam" (one
#                 smooth per predictor; see gam_helpers.R)
#   pred_vars     predictors (short climate/soil names), with the log1p_
#                 versions of log1p_vars appended by the constructor
#   log1p_vars    predictors to add as log1p (e.g. MAP means log1p_MAP is used)
#   squares       add squared terms
#   interactions  add pairwise interactions
#   interact_log1p  let log1p_x interact even when x is also a predictor (never
#                 x:log1p_x); see make_design_matrix()
#   alpha         glmnet / grpreg penalty (1 = lasso); ignored by ranger
#   ranger        list of arguments passed on to ranger::ranger(); NULL
#                 otherwise
#   grpreg        list of arguments passed on to grpreg::grpreg() (e.g.
#                 nlambda), plus hierarchy ("strict", the default, "form" or
#                 "variable"; see hier_groups()); NULL otherwise
#   grplasso      list: nlambda, lambda_min_ratio (smallest lambda as a
#                 share of the largest) and hierarchy ("strict", "form" or
#                 "variable"; see hier_groups()); NULL otherwise
#   gam           list: k (knots per smooth), bs (basis), log10_mult
#                 (multipliers on REML's smoothing parameters to try, as
#                 log10), metric (CV score), interactions (moved here from
#                 the interactions argument: a smooth of x * z for every
#                 pair); NULL otherwise. For gam, interactions, squares and
#                 interact_log1p are then FALSE, so x has main effects only
#   cv            list: cluster_vars, n_folds, env_clusters, select_rule
#
# classification specs add (cover specs, from .defaults_cover(), don't have
# cover_threshold or threshold_method):
#   cover_threshold     % cover dividing the two classes
#   threshold_method    rule for turning predictions into a class
#   family              "binomial": fit to the class (cover above or below
#                       cover_threshold). "gaussian" or "poisson": fit to
#                       cover itself, then cut the predicted cover where the
#                       predicted fraction of forest matches the observed one
#                       (gaussian: glmnet, grpreg or ranger, a regression
#                       forest; poisson: grpreg only).
#                       "quasibinomial": fit to cover as a
#                       proportion with a binomial likelihood (logit link;
#                       glmnet only), predicting mean cover (0-100%), cut the
#                       same way as the continuous families
#   response_transform  applied to cover before fitting: "identity" or
#                       "log1p"; predictions are back-transformed to % cover
#
# Specs are built with a constructor per model (e.g. .defaults_class_forest()),
# so each version lists only what differs from the defaults.

source('Functions/models/predictors.R')
.default_cluster_vars <- c("MAT", "MAP", "PrecipTempCorr", "awc")


.pred_vars = list(
  # original set used in testing
  default_original = c("MAT", "MAP", "PrecipTempCorr",
    "isothermality", "WD_p95", "clay_surface", "awc"),
  # complex model (for comparisons)
  complex1 = c("MAT", "P_wettestMonth", "PrecipTempCorr", "isothermality",
    "WDD_mean", "soilDepth", "clay_surface", "sand", "coarse", "carbon"),
  complex2 = c("MAT", "MAP", "P_driestMonth", "PrecipTempCorr", 
    "isothermality",  "WD_mean", "clay_surface", 
    "sand", "coarse", "awc"),
  # the first 6 variables are the 6 variables w/ highest VIP
  # from m04.1
  f4 = c('MAP', 'P_driestMonth', 'WD_mean',
         'PrecipTempCorr', 'MAT', 'awc'),
  # model variables (at least for forest models correspond to x.5 models)
  # pv = 'pred_vars
  f5 = c('MAP', 'P_driestMonth', 'WD_mean',
              'PrecipTempCorr', 'MAT', 'isothermality', 'coarse', 'awc'),
  # f6 and f7 are intermediate complexity between f4 and f5
  f6 = c('MAP', 'P_driestMonth', 'WD_mean',
         'PrecipTempCorr', 'MAT','coarse', 'awc'),
  f7 = c('MAP', 'P_driestMonth', 'WD_mean',
         'PrecipTempCorr', 'MAT', 'isothermality', 'awc'),
  # best subset of variables (based on RF) for predicting shrub cover
  f8 = c('MAP', 'P_driestMonth', 'WD_mean',
         'PrecipTempCorr', 'MAT', 'isothermality', 'clay_surface', 'sand') 
)


# f5 plus the 3-yr anomaly of each of its climate variables (soils have no
# anomalies). Only for data versions with anomalies (not c02). At raster
# prediction time the anomalies are set to 0 (normal conditions)
.pred_vars$f5_anom <- c(
  .pred_vars$f5,
  paste0(c('MAP', 'P_driestMonth', 'WD_mean', 'PrecipTempCorr', 'MAT',
           'isothermality'), "_3yrAnom")
)

# zero tree model defaults
.thresh_zt <- 90 # zt stands for 'zero tree', % of pixel threshold 

#' Spec for the forest / non-forest classification
#'
#' Arguments override the defaults. Appends the `log1p_` names of
#' `log1p_vars` to `pred_vars`, and nests the CV settings under `cv`.
#'
#' @param response Column in the cover training data.
#' @param rows Which pixel-years to fit to: "all", or a quoted condition such
#'   as `quote(MAP < 700)`; see `select_rows()`.
#' @param engine "glmnet", "ranger", "grpreg", "grplasso" or "gam".
#' @param family "binomial" (fit to the class), "gaussian" / "poisson"
#'   (fit to cover; gaussian with glmnet, grpreg or ranger, poisson with
#'   grpreg only), or "quasibinomial" (fit to cover / 100 with
#'   a binomial likelihood; glmnet only).
#' @param response_transform "identity" or "log1p", applied to cover before
#'   fitting (gaussian / poisson only).
#' @param cover_threshold Percent cover dividing the two classes, as stored.
#' @param threshold_method See `?PresenceAbsence::optimal.thresholds`; only
#'   "PredPrev=Obs" for continuous families.
#' @param pred_vars Predictors, in original units.
#' @param log1p_vars Predictors to also add as `log1p_<var>`.
#' @param squares,interactions Add squared terms / pairwise interactions.
#' @param interact_log1p Let `log1p_x` interact even when `x` is also a
#'   predictor.
#' @param alpha glmnet / grpreg penalty mixing (1 = lasso).
#' @param ranger List of arguments for `ranger::ranger()`, overriding the
#'   defaults (num.trees = 300, min.node.size = 100). For ranger,
#'   `log1p_vars`, `squares`, `interactions` and `interact_log1p` are turned
#'   off (trees find their own transforms and interactions).
#' @param grpreg List of extra arguments for `grpreg::grpreg()`. For grpreg
#'   specs, `max.iter` defaults to 1e5: grpreg's own default (1e4) caps the
#'   iterations for the whole lambda path, which can end a binomial path
#'   early. `hierarchy` ("strict", the default, "form" or "variable"; see
#'   `hier_groups()`) sets the hierarchy rule and isn't passed on.
#' @param cluster_vars Variables for the environmental clusters.
#' @param n_folds Number of CV folds.
#' @param env_clusters Number of environmental clusters (k-means), randomly
#'   grouped into the `n_folds` folds. NULL (the default) uses `n_folds`:
#'   one cluster per fold.
#' @param grplasso List of settings for `engine = "grplasso"`, overriding
#'   the defaults: `nlambda = 12`, `lambda_min_ratio = 1e-3`, and
#'   `hierarchy = "strict"` (x and log1p_x enter alone, x^2 needs x, and an
#'   interaction needs the same forms of its variables as main effects, e.g.
#'   log1p_x:z needs log1p_x and z; "form" lets x^2 enter alone, and
#'   "variable" lets any form of each variable do; see `hier_groups()`). A
#'   pure group lasso, so `alpha` is ignored.
#' @param gam List of settings for `engine = "gam"`, overriding the
#'   defaults (see function body for defaults) `interactions = TRUE` adds a smooth of
#'   the product of each pair (see gam_formula()); it is stored as
#'   `gam$interactions`, and `interactions`, `squares` and `interact_log1p`
#'   are set to FALSE, so the design matrix holds the main effects only. No
#'   log1p terms either (a smooth covers them).
#' @param select_rule "min" or "1se" ("min" only for grpreg).
#' @return A spec list.
.defaults_class_forest <- function(response = "cov_tree",
                                   rows = "all",
                                   engine = "glmnet",
                                   family = "binomial",
                                   response_transform = "identity",
                                   cover_threshold = 10,
                                   threshold_method = "PredPrev=Obs",
                                   pred_vars = c("MAT", "MAP", "PrecipTempCorr",
                                                 "isothermality", "WD_p95",
                                                 "clay_surface", "awc"),
                                   log1p_vars = .possible_log_vars(pred_vars),
                                   squares = TRUE,
                                   interactions = TRUE,
                                   interact_log1p = FALSE,
                                   alpha = 1,
                                   ranger = NULL,
                                   grpreg = list(nlambda = 25),
                                   grplasso = NULL,
                                   gam = NULL,
                                   cluster_vars = .default_cluster_vars,
                                   n_folds = 10,
                                   env_clusters = NULL,
                                   select_rule = "min") {
  if (engine %in% c("ranger", "gam")) {
    log1p_vars <- character(0)
  }
  if (engine == "ranger") {
    ranger <- utils::modifyList(list(num.trees = 300, min.node.size = 100),
                                as.list(ranger))
    squares <- FALSE
    interactions <- FALSE
    interact_log1p <- FALSE
  }
  stopifnot(identical(rows, "all") || is.language(rows),
            engine %in% c("glmnet", "ranger", "grpreg", "grplasso", "gam"),
            family %in% c("binomial", "quasibinomial", "gaussian", "poisson"),
            response_transform %in% c("identity", "log1p"),
            select_rule %in% c("min", "1se"),
            is.null(env_clusters) || env_clusters >= n_folds,
            # ranger: a probability forest on the class, or (gaussian) a
            # regression forest on cover; poisson is grpreg only
            engine != "ranger" || family %in% c("binomial", "gaussian"),
            engine == "grpreg" || family != "poisson",
            # grpreg's binomial needs a 0/1 response, and ranger isn't set up
            # for proportions
            family != "quasibinomial" ||
              engine %in% c("glmnet", "gam", "grplasso"),
            # binomial: grpreg is faster, but grplasso's CV folds run in parallel
            engine != "grplasso" ||
              family %in% c("quasibinomial", "gaussian", "binomial"),
            !family %in% c("binomial", "quasibinomial") ||
              response_transform == "identity",
            # predicted cover isn't a probability, so only prevalence matching
            family == "binomial" || threshold_method == "PredPrev=Obs",
            # grpreg models use cv.grpreg()'s lambda.min
            engine != "grpreg" || select_rule == "min")
  
  if (engine == "grpreg") {
    grpreg <- utils::modifyList(list(max.iter = 1e5), as.list(grpreg))
    stopifnot(is.null(grpreg$hierarchy) ||
                grpreg$hierarchy %in% c("strict", "form", "variable"))
  }
  if (engine == "grplasso") {
    # nlambda: grplasso is slow (pure R), so a coarse path (~1.9x per step)
    grplasso <- utils::modifyList(list(nlambda = 12, lambda_min_ratio = 1e-3,
                                       hierarchy = "strict"),
                                  as.list(grplasso))
    stopifnot(grplasso$hierarchy %in% c("strict", "form", "variable"))
  }
  if (engine == "gam") {
    gam_default <- list(
      k = 5,
      bs = "cs",
      log10_mult = seq(-1, 4, by = 0.5),
      # as glmnet's CV: deviance, or mean squared error for gaussian
      metric = if (family == "gaussian") "mse" else "deviance_binomial",
      # smooths of products, built by gam_formula() rather than as columns
      # of the design matrix
      interactions = interactions
    )
    gam <- utils::modifyList(gam_default, as.list(gam))
    # x: main effects only (a smooth already covers x^2)
    interactions <- FALSE
    squares <- FALSE
    interact_log1p <- FALSE
  }
  
  list(
    response = response,
    rows = rows,
    engine = engine,
    family = family,
    response_transform = response_transform,
    cover_threshold = cover_threshold,
    threshold_method = threshold_method,
    # recycle0: with no log1p_vars, adds nothing rather than "log1p_"
    pred_vars = c(pred_vars, paste0("log1p_", log1p_vars, recycle0 = TRUE)),
    log1p_vars = log1p_vars,
    squares = squares,
    interactions = interactions,
    interact_log1p = interact_log1p,
    alpha = alpha,
    ranger = ranger,
    grpreg = grpreg,
    grplasso = grplasso,
    gam = gam,
    cv = list(cluster_vars = cluster_vars,
              n_folds = n_folds,
              env_clusters = if (is.null(env_clusters)) n_folds else env_clusters,
              select_rule = select_rule)
  )
}

.defaults_zero_tree <- function(response = "pct_zero_tree",
                                cover_threshold = .thresh_zt,
                                interact_log1p = TRUE, ...) {
  .defaults_class_forest(response = response,
                         cover_threshold = cover_threshold,
                         interact_log1p = interact_log1p, ...)
}

#' Spec for a continuous cover model (03_fit_cover.R)
#'
#' As `.defaults_class_forest()`, which it calls (all its arguments can be
#' given), but quasibinomial by default (fit to cover / 100, predicting mean %
#' cover), and without the classification fields (`cover_threshold`,
#' `threshold_method`). For a ranger regression forest use `engine = "ranger"`
#' with `family = "gaussian"`.
#'
#' @param response Cover column in the training data, e.g. "cov_tree".
#' @param family "quasibinomial" or "gaussian" (not "binomial").
#' @param ... Other arguments to `.defaults_class_forest()`.
#' @return A spec list.
.defaults_cover <- function(response = "cov_tree", family = "quasibinomial",
                            interact_log1p = TRUE, ...) {
  stopifnot(family != "binomial")
  spec <- .defaults_class_forest(response = response, family = family,
                                 interact_log1p = interact_log1p, ...)
  spec$cover_threshold <- NULL
  spec$threshold_method <- NULL
  spec
}

#' Spec for a proportion model (share of a total, e.g. needleleaf share of
#' tree cover)
#'
#' As `.defaults_cover()`. The shares are stored 0-1 in the training data;
#' `response_units = "fraction"` makes `response_pct()` multiply them by 100,
#' so they are fit, predicted and reported as % of the total, like cover.
#'
#' @param response Share column in the training data, e.g. "frac_needle".
#' @param ... Other arguments to `.defaults_cover()`.
#' @return A spec list.
.defaults_proportion <- function(response, ...) {
  spec <- .defaults_cover(response = response, ...)
  spec$response_units <- "fraction"
  spec
}

#' Spec for a combined tree cover prediction (04_combine_tree.R)
#'
#' Which version of each of the four component models to combine, and how
#' wide the blending band is at the forest boundary.
#'
#' @param forest,zero_tree,tree_forest,tree_nonforest Each `c(vc = ,
#'   vmc = )`: the data and model version of that component
#'   (classification/forest, classification/zero_tree, cover/tree_forest,
#'   cover/tree_nonforest).
#' @param .all_vc,.all_vmc Data and model version used for any component not
#'   given explicitly.
#' @param blend_prop Share of CONUS cells on each side of the forest threshold
#'   (in the current-climate forest predictions) over which the forest and
#'   non-forest predictions are blended.
#' @return A spec list: `components` (tibble, one row per model) and
#'   `blend_prop`.
.defaults_combined_tree <- function(.all_vc = NULL, .all_vmc = NULL,
                                    forest = c(vc = .all_vc, vmc = .all_vmc),
                                    zero_tree = forest,
                                    tree_forest = forest,
                                    tree_nonforest = forest,
                                    blend_prop = 0.025) {
  ids <- list(forest = forest, zero_tree = zero_tree,
              tree_forest = tree_forest, tree_nonforest = tree_nonforest)
  stopifnot(all(purrr::map_lgl(ids, \(x) setequal(names(x), c("vc", "vmc")))),
            blend_prop > 0, blend_prop < 0.5)
  list(
    components = tibble::tibble(
      component   = names(ids),
      cover_type  = c("classification", "classification", "cover", "cover"),
      cover_model = c("forest", "zero_tree", "tree_forest", "tree_nonforest"),
      vc          = purrr::map_chr(ids, "vc"),
      vmc         = purrr::map_chr(ids, "vmc")
    ),
    blend_prop = blend_prop
  )
}

#' Spec for tree cover by leaf type (tree_leaf_cover())
#'
#' Which combined tree cover (04_combine_tree.R) and which needleleaf share
#' model to combine. The rasters aren't written; `tree_leaf_cover()` computes
#' them when called. The predictions at the pixel-years are written by
#' 05_combine_tree_all.R. No data version for the result: the two models can
#' be fit to different data.
#'
#' @param .all_vmc Version used for both models unless given explicitly.
#' @param .needle_vc Data version of the needleleaf share model.
#' @param tree_vmc Version of the combined tree cover
#'   (`cover_specs$combined$tree`); it has no data version of its own.
#' @param needle `c(vc = , vmc = )`: data and model version of the
#'   needleleaf share model (proportion/needle).
#' @return A spec list: `components` (tibble, one row per model; `vc` is NA
#'   for the combined tree cover).
.defaults_combined_tree_prop <- function(.all_vmc = NULL, .needle_vc = NULL,
                                         tree_vmc = .all_vmc,
                                         needle = c(vc = .needle_vc,
                                                    vmc = .all_vmc)) {
  stopifnot(length(tree_vmc) == 1,
            setequal(names(needle), c("vc", "vmc")))
  list(
    components = tibble::tibble(
      component   = c("tree", "needle"),
      cover_type  = c("combined", "proportion"),
      cover_model = c("tree", "needle"),
      vc          = c(NA_character_, needle[["vc"]]),
      vmc         = c(tree_vmc, needle[["vmc"]])
    )
  )
}

#' Spec for herbaceous cover by functional type (04_combine_herb.R)
#'
#' Which version of each of the four component models to combine: the C3,
#' C4 and forb shares and herbaceous cover. No data version for the result:
#' the models can be fit to different data.
#'
#' @param .all_vc,.all_vmc Data and model version used for all four unless
#'   given explicitly.
#' @param c3,c4,forb,herbaceous Each `c(vc = , vmc = )`: the data and model
#'   version of that component (proportion/c3, proportion/c4,
#'   proportion/forb, cover/herbaceous).
#' @return A spec list: `components` (tibble, one row per model).
.defaults_combined_herb <- function(.all_vc = NULL, .all_vmc = NULL,
                                    c3 = c(vc = .all_vc, vmc = .all_vmc),
                                    c4 = c3,
                                    forb = c3,
                                    herbaceous = c3) {
  ids <- list(c3 = c3, c4 = c4, forb = forb, herbaceous = herbaceous)
  stopifnot(all(purrr::map_lgl(ids, \(x) setequal(names(x), c("vc", "vmc")))))
  list(
    components = tibble::tibble(
      component   = names(ids),
      cover_type  = c("proportion", "proportion", "proportion", "cover"),
      cover_model = names(ids),
      vc          = purrr::map_chr(ids, "vc"),
      vmc         = purrr::map_chr(ids, "vmc")
    )
  )
}

#' Spec for all final cover layers (01_combined_all_diagnostics.Rmd,
#' read_combined_all())
#'
#' Tree cover by leaf type, shrub cover, herbaceous cover by functional
#' type, and (optionally) bare ground cover. Nothing is written to disk;
#' `read_combined_all()` reads or computes the layers. No data version for the
#' result: the models can be fit to different data.
#'
#' @param .all_vmc Version used for all components unless given explicitly.
#' @param .shrub_vc Data version of the shrub cover model.
#' @param .bare_vc Data version of the bare ground cover model; NULL (the
#'   default) leaves bare ground out.
#' @param tree_all_vmc Version of `cover_specs$combined$tree_all`.
#' @param herbaceous_vmc Version of `cover_specs$combined$herbaceous`.
#' @param shrub `c(vc = , vmc = )`: data and model version of the shrub cover
#'   model (cover/shrub).
#' @param bare_ground `c(vc = , vmc = )`: data and model version of the bare
#'   ground cover model (cover/bare_ground), or NULL for none.
#' @return A spec list: `components` (tibble, one row per component; `vc` is
#'   NA for the combined ones).
.defaults_combined_all <- function(.all_vmc = NULL, .shrub_vc = NULL,
                                   .bare_vc = NULL,
                                   tree_all_vmc = .all_vmc,
                                   herbaceous_vmc = .all_vmc,
                                   shrub = c(vc = .shrub_vc, vmc = .all_vmc),
                                   bare_ground = if (!is.null(.bare_vc)) {
                                     c(vc = .bare_vc, vmc = .all_vmc)
                                   }) {
  stopifnot(length(tree_all_vmc) == 1, length(herbaceous_vmc) == 1,
            setequal(names(shrub), c("vc", "vmc")),
            is.null(bare_ground) ||
              setequal(names(bare_ground), c("vc", "vmc")))
  components <- tibble::tibble(
    component   = c("tree_all", "herbaceous", "shrub"),
    cover_type  = c("combined", "combined", "cover"),
    cover_model = c("tree_all", "herbaceous", "shrub"),
    vc          = c(NA_character_, NA_character_, shrub[["vc"]]),
    vmc         = c(tree_all_vmc, herbaceous_vmc, shrub[["vmc"]])
  )
  if (!is.null(bare_ground)) {
    components <- tibble::add_row(components,
                                  component = "bare_ground",
                                  cover_type = "cover",
                                  cover_model = "bare_ground",
                                  vc = bare_ground[["vc"]],
                                  vmc = bare_ground[["vmc"]])
  }
  list(components = components)
}


cover_specs <- list(
  
  classification = list(
    
    # forest / non-forest: tree cover above or below 10%
    forest = list(
      # binomial GLM
      m01 = .defaults_class_forest(),
      m01.0 = .defaults_class_forest(interact_log1p = TRUE),
      # as m05, but fit to the class: the hierarchy alone, for comparison
      # with m01 (same response, no hierarchy) and m05 (same hierarchy,
      # continuous response)
      m01.1 = .defaults_class_forest(engine = "grpreg",
                                     interact_log1p = TRUE),
      # complex covarariate comparison
      m01.2 = .defaults_class_forest(pred_vars = .pred_vars$complex2,
                                     interact_log1p = TRUE),
      # less climate extrapolation
      m01.3 = .defaults_class_forest(n_folds = 10, env_clusters = 20),
      m01.4 = .defaults_class_forest(
        # the first 6 variables are the 6 variables w/ highest VIP
        # from m04.1
        pred_vars = .pred_vars$f4,
        interact_log1p = TRUE),
      m01.5 = .defaults_class_forest(
        # also based on VIP from m04.1
        pred_vars = .pred_vars$f5,
        interact_log1p = TRUE),
      # as m01.5, but a hierarchical group lasso: x and log1p_x enter alone,
      # x^2 needs x, and an interaction needs the same forms of its variables
      # as main effects, e.g. log1p_x:z needs log1p_x and z (hier_groups(),
      # rule "strict"). Same for every m01.51 below. All m01.51 models use
      # grplasso (slower than grpreg for binomial, but CV folds run in parallel)
      m01.51 = .defaults_class_forest(pred_vars = .pred_vars$f5,
                                      interact_log1p = TRUE,
                                      engine = "grplasso"),
      m01.6 = .defaults_class_forest(
        # also based on VIP from m04.1
        pred_vars = .pred_vars$f6,
        interact_log1p = TRUE),
      m01.7 = .defaults_class_forest(
        # also based on VIP from m04.1
        pred_vars = .pred_vars$f7,
        interact_log1p = TRUE),
      # elastic net
      m02 = .defaults_class_forest(alpha = 0.5),
      
      # less climate extrapolation
      m03 = .defaults_class_forest(n_folds = 50),
      
      # random forest, as a benchmark for how well the same predictors can do
      # without the constraint of an equation.  Not a candidate for prediction.
      # min.node.size is the smallest node that can be split, not the smallest
      # leaf. min.bucket (smallest leaf) was tried and roughly tripled fit time
      m04 = .defaults_class_forest(engine = "ranger",
                                   ranger = list(importance = "permutation")),
      m04.1 = .defaults_class_forest(engine = "ranger",
                                     pred_vars = .pred_vars$complex2,
                                     ranger = list(importance = "permutation")),
      m04.2 = .defaults_class_forest(engine = "ranger",
                                     pred_vars = .pred_vars$f5,
                                     ranger = list(importance = "permutation")),
      m04.3 = .defaults_class_forest(engine = "ranger",
                                     pred_vars = .pred_vars$f5_anom,
                                     ranger = list(importance = "permutation")),
      
      # hierarchical group lasso on continuous tree cover. x^2 only enters
      # with x, and an interaction only with both of its terms. Squares don't
      # interact. log1p_x can enter without x and interacts on its own
      # (log1p_MAP:MAT needs log1p_MAP, not MAP).
      # Fit to log1p(cover): handles zeros, and spreads out the low covers
      # around the 10% threshold while compressing high ones. Predicted cover
      # is then cut where the predicted fraction of forest matches the
      # observed one, as the probabilities are for m01
      m05 = .defaults_class_forest(engine = "grpreg",
                                   family = "gaussian",
                                   response_transform = "log1p",
                                   interact_log1p = TRUE),
      # unrelated to m05: as m01.5 (binomial lasso), plus the anomalies of the
      # climate variables (needs a data version with anomalies)
      m05.5 = .defaults_class_forest(pred_vars = .pred_vars$f5_anom,
                                     interact_log1p = TRUE),
      
      # as m01 (glmnet lasso, same predictors), but fit to cover / 100 with a
      # binomial likelihood (what quasibinomial estimates; the dispersion
      # doesn't matter for the lasso). Predicts mean cover, which stays in
      # 0-100% unlike m05, and is cut where the predicted fraction of forest
      # matches the observed one, as m05 is
      m06 = .defaults_class_forest(family = "quasibinomial"),
      
      # models fit to a filtered subset of the data
      m07.0 = .defaults_class_forest(rows = quote(MAP < 700)),
      m07.1 = .defaults_class_forest(rows = quote(MAP >= 700)),
      m07.2 = .defaults_class_forest(engine = "ranger", rows = quote(MAP < 700)),
      m07.3 = .defaults_class_forest(engine = "ranger", rows = quote(MAP >= 700)),
      m07.4 = .defaults_class_forest(rows = quote(MAP < 800)),
      m07.5 = .defaults_class_forest(rows = quote(MAP >= 800)),
      m07.6 = .defaults_class_forest(engine = "ranger", rows = quote(MAP < 800)),
      m07.7 = .defaults_class_forest(engine = "ranger", rows = quote(MAP >= 800)),
      # same idea as 7.0 and 7.1, but with continuous model
      m07.8 = .defaults_class_forest(rows = quote(MAP < 700),
                                   family = "gaussian",
                                   response_transform = "log1p"),
      m07.9 = .defaults_class_forest(rows = quote(MAP >= 700),
                                     family = "gaussian",
                                     response_transform = "log1p"),
      
      # GAM: one smooth per predictor in place of log1p and squares; main
      # effects only here (interactions = TRUE adds a smooth of each pair's
      # product). REML sets each term's smoothing, and CV on the
      # environmental folds scales it all up or down (see gam_helpers.R).
      # Same predictors as m01, fit to the class
      m08.0 = .defaults_class_forest(engine = "gam"),
      # as m08, but fit to cover / 100, as m06
      m08.1 = .defaults_class_forest(engine = "gam", family = "quasibinomial"),
      # 8.0 but complex set of predictors
      m08.2 = .defaults_class_forest(engine = "gam",
                                     pred_vars = .pred_vars$complex1),
      # 8.0 but w/ less climate extrapolation
      m08.3 = .defaults_class_forest(engine = "gam",
                                     n_folds = 10,
                                     env_clusters = 20)
    ),
    
    # zero tree: % of a cell's natural land with < 3% RAP tree cover; above
    # 90% = zero tree (added in 08_combine_cover_and_covariates.R)
    zero_tree = list(
      # binomial GLM
      m01.0 = .defaults_zero_tree(),
      m01.2 = .defaults_zero_tree(pred_vars = .pred_vars$complex2),
      m01.4 = .defaults_zero_tree(pred_vars = .pred_vars$f4),
      m01.5 = .defaults_zero_tree(pred_vars = .pred_vars$f5),
      m01.51 = .defaults_zero_tree(pred_vars = .pred_vars$f5,
                                   engine = "grplasso"),
      m01.6 = .defaults_zero_tree(pred_vars = .pred_vars$f6),
      m01.7 = .defaults_zero_tree(pred_vars = .pred_vars$f7),
      # random forest
      m04.0 = .defaults_zero_tree(engine = "ranger",
                                  ranger = list(importance = "permutation")),
      m04.1 = .defaults_zero_tree(engine = "ranger",
                                  pred_vars = .pred_vars$complex2,
                                  ranger = list(importance = "permutation")),
      m04.2 = .defaults_zero_tree(engine = "ranger",
                                  pred_vars = .pred_vars$f5,
                                  ranger = list(importance = "permutation")),
      m04.3 = .defaults_zero_tree(engine = "ranger",
                                  pred_vars = .pred_vars$f5_anom,
                                  ranger = list(importance = "permutation")),
      # as m01.5, plus the anomalies (needs a data version with anomalies)
      m05.5 = .defaults_zero_tree(pred_vars = .pred_vars$f5_anom)
    )

  ),
  
  # continuous cover. Tree cover is fit separately above and at or below 10%
  # (the forest threshold), so neither is pulled toward the other's mean; the
  # two are blended at 10%, and zero-tree areas set to 0 afterwards. Zeros are
  # kept. In c02, shrub and herbaceous cover are NA wherever tree cover is
  # >= 10% (RAP understorey), so those models are non-forest only there.
  # m01: glmnet lasso, quasibinomial. m02: ranger regression forest, as a
  # benchmark (as forest m04)
  cover = list(
    tree_forest = list(
      m01.0 = .defaults_cover(rows = quote(cov_tree > 10)),
      m01.4 = .defaults_cover(rows = quote(cov_tree > 10),
                              pred_vars = .pred_vars$f4),
      m01.5 = .defaults_cover(rows = quote(cov_tree > 10),
                              pred_vars = .pred_vars$f5),
      m01.51 = .defaults_cover(rows = quote(cov_tree > 10),
                               pred_vars = .pred_vars$f5,
                               engine = "grplasso"),
      m01.6 = .defaults_cover(rows = quote(cov_tree > 10),
                              pred_vars = .pred_vars$f6),
      m01.7 = .defaults_cover(rows = quote(cov_tree > 10),
                              pred_vars = .pred_vars$f7),
      m04.0 = .defaults_cover(rows = quote(cov_tree > 10),
                              engine = "ranger", family = "gaussian"),
      m04.1 = .defaults_cover(rows = quote(cov_tree > 10),
                              engine = "ranger", family = "gaussian",
                              pred_vars = .pred_vars$complex2,
                              ranger = list(importance = "permutation")),
      m04.2 = .defaults_cover(rows = quote(cov_tree > 10),
                              engine = "ranger", family = "gaussian",
                              pred_vars = .pred_vars$f5,
                              ranger = list(importance = "permutation")),
      m04.3 = .defaults_cover(rows = quote(cov_tree > 10),
                              engine = "ranger", family = "gaussian",
                              pred_vars = .pred_vars$f5_anom,
                              ranger = list(importance = "permutation")),
      m05.5 = .defaults_cover(rows = quote(cov_tree > 10),
                              pred_vars = .pred_vars$f5_anom),
      m05.51 = .defaults_cover(rows = quote(cov_tree > 10),
                              pred_vars = .pred_vars$f5_anom,
                              engine = "grplasso")
    ),
    tree_nonforest = list(
      m01.0 = .defaults_cover(rows = quote(cov_tree <= 10)),
      m01.4 = .defaults_cover(rows = quote(cov_tree <= 10),
                              pred_vars = .pred_vars$f4),
      m01.5 = .defaults_cover(rows = quote(cov_tree <= 10),
                              pred_vars = .pred_vars$f5),
      m01.51 = .defaults_cover(rows = quote(cov_tree <= 10),
                               pred_vars = .pred_vars$f5,
                               engine = "grplasso"),
      m01.6 = .defaults_cover(rows = quote(cov_tree <= 10),
                              pred_vars = .pred_vars$f6),
      m01.7 = .defaults_cover(rows = quote(cov_tree <= 10),
                              pred_vars = .pred_vars$f7),
      m04.0 = .defaults_cover(rows = quote(cov_tree <= 10),
                              engine = "ranger", family = "gaussian"),
      m04.1 = .defaults_cover(rows = quote(cov_tree <= 10),
                              engine = "ranger", family = "gaussian",
                              pred_vars = .pred_vars$complex2,
                              ranger = list(importance = "permutation")),
      m04.2 = .defaults_cover(rows = quote(cov_tree <= 10),
                              engine = "ranger", family = "gaussian",
                              pred_vars = .pred_vars$f5,
                              ranger = list(importance = "permutation")),
      m04.3 = .defaults_cover(rows = quote(cov_tree <= 10),
                              engine = "ranger", family = "gaussian",
                              pred_vars = .pred_vars$f5_anom,
                              ranger = list(importance = "permutation")),
      m05.5 = .defaults_cover(rows = quote(cov_tree <= 10),
                              pred_vars = .pred_vars$f5_anom),
      m05.51 = .defaults_cover(rows = quote(cov_tree <= 10),
                              pred_vars = .pred_vars$f5_anom,
                              engine = "grplasso")
    ),
    shrub = list(
      m01.5 = .defaults_cover(response = 'cov_shrub',
                              pred_vars = .pred_vars$f5),
      m01.51 = .defaults_cover(response = 'cov_shrub',
                               pred_vars = .pred_vars$f5,
                               engine = "grplasso"),

      m01.8 = .defaults_cover(response = 'cov_shrub',
                              pred_vars = .pred_vars$f8),
      m04.1 = .defaults_cover(response = 'cov_shrub',
                              engine = "ranger", family = "gaussian",
                              pred_vars = .pred_vars$complex2,
                              ranger = list(importance = "permutation")),
      m04.2 = .defaults_cover(response = 'cov_shrub',
                              engine = "ranger", family = "gaussian",
                              pred_vars = .pred_vars$f5,
                              ranger = list(importance = "permutation")),
      m04.3 = .defaults_cover(response = 'cov_shrub',
                              engine = "ranger", family = "gaussian",
                              pred_vars = .pred_vars$f5_anom,
                              ranger = list(importance = "permutation")),
      m05.5 = .defaults_cover(response = 'cov_shrub',
                              pred_vars = .pred_vars$f5_anom),
      m05.51 = .defaults_cover(response = 'cov_shrub',
                              pred_vars = .pred_vars$f5_anom,
                              engine = "grplasso"),
      m08.15 = .defaults_cover(response = 'cov_shrub',
                               engine = 'gam',
                               pred_vars = .pred_vars$f5),
      m08.55 = .defaults_cover(response = 'cov_shrub',
                              engine = 'gam',
                              pred_vars = .pred_vars$f5_anom),
      m08.56 = .defaults_cover(response = 'cov_shrub',
                               engine = 'gam',
                               pred_vars = .pred_vars$f5_anom,
                               gam = list(interactions = FALSE))
      ),
    herbaceous = list(
      # as m01.5, plus the anomalies of the climate variables
      m05.5 = .defaults_cover(response = 'cov_herbaceous',
                              pred_vars = .pred_vars$f5_anom),
      m05.51 = .defaults_cover(response = 'cov_herbaceous',
                               pred_vars = .pred_vars$f5_anom,
                               engine = "grplasso"),
      m01.5 = .defaults_cover(response = 'cov_herbaceous',
                              pred_vars = .pred_vars$f5),
      m01.51 = .defaults_cover(response = 'cov_herbaceous',
                               pred_vars = .pred_vars$f5,
                               engine = "grplasso"),
      m04.1 = .defaults_cover(response = 'cov_herbaceous',
                              engine = "ranger", family = "gaussian",
                              pred_vars = .pred_vars$complex2,
                              ranger = list(importance = "permutation")),
      m04.2 = .defaults_cover(response = 'cov_herbaceous',
                              engine = "ranger", family = "gaussian",
                              pred_vars = .pred_vars$f5,
                              ranger = list(importance = "permutation")),
      m04.3 = .defaults_cover(response = 'cov_herbaceous',
                              engine = "ranger", family = "gaussian",
                              pred_vars = .pred_vars$f5_anom,
                              ranger = list(importance = "permutation"))
    ),
    # bare ground: LDC only in c01 and c03 (left as in c01); RAP in c02
    bare_ground = list(
      m01.5 = .defaults_cover(response = 'cov_bare_ground',
                              pred_vars = .pred_vars$f5),
      m01.51 = .defaults_cover(response = 'cov_bare_ground',
                               pred_vars = .pred_vars$f5,
                               engine = "grplasso"),
      m04.1 = .defaults_cover(response = 'cov_bare_ground',
                              engine = "ranger", family = "gaussian",
                              pred_vars = .pred_vars$complex2,
                              ranger = list(importance = "permutation")),
      m04.2 = .defaults_cover(response = 'cov_bare_ground',
                              engine = "ranger", family = "gaussian",
                              pred_vars = .pred_vars$f5,
                              ranger = list(importance = "permutation")),
      m04.3 = .defaults_cover(response = 'cov_bare_ground',
                              engine = "ranger", family = "gaussian",
                              pred_vars = .pred_vars$f5_anom,
                              ranger = list(importance = "permutation")),
      m05.5 = .defaults_cover(response = 'cov_bare_ground',
                              pred_vars = .pred_vars$f5_anom),
      m05.51 = .defaults_cover(response = 'cov_bare_ground',
                              pred_vars = .pred_vars$f5_anom,
                              engine = "grplasso")
    )
  ),
  # shares: needleleaf (of tree), forb / C3 / C4 (of herbaceous, rescaled to
  # sum to 1 at prediction time). 
  proportion = list(
    needle = list(
      m01.5 = .defaults_proportion(response = 'frac_needle',
                              pred_vars = .pred_vars$f5),
      m01.51 = .defaults_proportion(response = 'frac_needle',
                                    pred_vars = .pred_vars$f5,
                                    engine = "grplasso"),
      m04.1 = .defaults_proportion(response = 'frac_needle',
                           engine = "ranger", family = "gaussian",
                           pred_vars = .pred_vars$complex2,
                           ranger = list(importance = "permutation")),
      m04.2 = .defaults_proportion(response = 'frac_needle',
                                   engine = "ranger", family = "gaussian",
                                   pred_vars = .pred_vars$f5,
                                   ranger = list(importance = "permutation")),
      m04.3 = .defaults_proportion(response = 'frac_needle',
                                   engine = "ranger", family = "gaussian",
                                   pred_vars = .pred_vars$f5_anom,
                                   ranger = list(importance = "permutation")),
      m05.5 = .defaults_proportion(response = 'frac_needle',
                                   pred_vars = .pred_vars$f5_anom)
    ),
    c3 = list(
      m05.5 = .defaults_proportion(response = 'frac_c3',
                                   pred_vars = .pred_vars$f5_anom),
      m05.51 = .defaults_proportion(response = 'frac_c3',
                                   pred_vars = .pred_vars$f5_anom,
                                   engine = "grplasso"),
      m01.5 = .defaults_proportion(response = 'frac_c3',
                                   pred_vars = .pred_vars$f5),
      m01.51 = .defaults_proportion(response = 'frac_c3',
                                    pred_vars = .pred_vars$f5,
                                    engine = "grplasso"),
      m04.1 = .defaults_proportion(response = 'frac_c3',
                                   engine = "ranger", family = "gaussian",
                                   pred_vars = .pred_vars$complex2,
                                   ranger = list(importance = "permutation")),
      m04.2 = .defaults_proportion(response = 'frac_c3',
                                   engine = "ranger", family = "gaussian",
                                   pred_vars = .pred_vars$f5,
                                   ranger = list(importance = "permutation")),
      m04.3 = .defaults_proportion(response = 'frac_c3',
                                   engine = "ranger", family = "gaussian",
                                   pred_vars = .pred_vars$f5_anom,
                                   ranger = list(importance = "permutation"))
    ),
    c4 = list(
      m05.5 = .defaults_proportion(response = 'frac_c4',
                                   pred_vars = .pred_vars$f5_anom),
      m05.51 = .defaults_proportion(response = 'frac_c4',
                                   pred_vars = .pred_vars$f5_anom,
                                   engine = "grplasso"),
      m01.5 = .defaults_proportion(response = 'frac_c4',
                                   pred_vars = .pred_vars$f5),
      m01.51 = .defaults_proportion(response = 'frac_c4',
                                    pred_vars = .pred_vars$f5,
                                    engine = "grplasso"),
      m04.1 = .defaults_proportion(response = 'frac_c4',
                                   engine = "ranger", family = "gaussian",
                                   pred_vars = .pred_vars$complex2,
                                   ranger = list(importance = "permutation")),
      m04.2 = .defaults_proportion(response = 'frac_c4',
                                   engine = "ranger", family = "gaussian",
                                   pred_vars = .pred_vars$f5,
                                   ranger = list(importance = "permutation")),
      m04.3 = .defaults_proportion(response = 'frac_c4',
                                   engine = "ranger", family = "gaussian",
                                   pred_vars = .pred_vars$f5_anom,
                                   ranger = list(importance = "permutation"))
    ),
    forb = list(
      m05.5 = .defaults_proportion(response = 'frac_forb',
                                   pred_vars = .pred_vars$f5_anom),
      m05.51 = .defaults_proportion(response = 'frac_forb',
                                   pred_vars = .pred_vars$f5_anom,
                                   engine = "grplasso"),
      m01.5 = .defaults_proportion(response = 'frac_forb',
                                   pred_vars = .pred_vars$f5),
      m01.51 = .defaults_proportion(response = 'frac_forb',
                                    pred_vars = .pred_vars$f5,
                                    engine = "grplasso"),
      m04.1 = .defaults_proportion(response = 'frac_forb',
                                   engine = "ranger", family = "gaussian",
                                   pred_vars = .pred_vars$complex2,
                                   ranger = list(importance = "permutation")),
      m04.2 = .defaults_proportion(response = 'frac_forb',
                                   engine = "ranger", family = "gaussian",
                                   pred_vars = .pred_vars$f5,
                                   ranger = list(importance = "permutation")),
      m04.3 = .defaults_proportion(response = 'frac_forb',
                                   engine = "ranger", family = "gaussian",
                                   pred_vars = .pred_vars$f5_anom,
                                   ranger = list(importance = "permutation"))
    )
  ),
  # combined predictions: one version = a set of component models
  # (04_combine_tree.R, 04_combine_herb.R, tree_leaf_cover(),
  # read_combined_all())
  combined = list(
    tree = list(
      m01.0 = .defaults_combined_tree(.all_vc = "c02", .all_vmc = "m01.0"),
      m01.4 = .defaults_combined_tree(.all_vc = "c02", .all_vmc = "m01.4"),
      m01.5 = .defaults_combined_tree(.all_vc = "c02", .all_vmc = "m01.5"),
      m01.51 = .defaults_combined_tree(.all_vc = "c02", .all_vmc = "m01.51"),
      m01.6 = .defaults_combined_tree(.all_vc = "c02", .all_vmc = "m01.6"),
      m01.7 = .defaults_combined_tree(.all_vc = "c02", .all_vmc = "m01.7"),
      m04.1 = .defaults_combined_tree(.all_vc = "c02", .all_vmc = "m04.1"),
      m11.5 = .defaults_combined_tree(.all_vc = "c05", .all_vmc = "m01.5"),
      m11.51 = .defaults_combined_tree(.all_vc = "c05", .all_vmc = "m01.51"),
      m14.1 = .defaults_combined_tree(.all_vc = "c05", .all_vmc = "m04.1"),
      # m2x.x: made of the m0x.x component models
      m21.5 = .defaults_combined_tree(.all_vc = "c07", .all_vmc = "m01.5"),
      m21.51 = .defaults_combined_tree(.all_vc = "c07", .all_vmc = "m01.51"),
      # as m21.5, but the two tree cover models also use the climate
      # anomalies (m05.5); the classification models don't (m01.5)
      m25.5 = .defaults_combined_tree(.all_vc = "c07", .all_vmc = "m01.5",
                                      tree_forest = c(vc = "c07",
                                                      vmc = "m05.5"),
                                      tree_nonforest = c(vc = "c07",
                                                         vmc = "m05.5")),
      m25.51 = .defaults_combined_tree(.all_vc = "c07", .all_vmc = "m01.51",
                                      tree_forest = c(vc = "c07",
                                                      vmc = "m05.51"),
                                      tree_nonforest = c(vc = "c07",
                                                         vmc = "m05.51")),
      m24.2 = .defaults_combined_tree(.all_vc = "c07", .all_vmc = "m04.2"),
      m24.3 = .defaults_combined_tree(.all_vc = "c07", .all_vmc = "m04.2",
                              tree_forest = c(vc = "c07",
                                              vmc = "m04.3"),
                              tree_nonforest = c(vc = "c07",
                                                 vmc = "m04.3"))
    ),
    # tree cover by leaf type: combined tree cover x needleleaf share
    # (tree_leaf_cover(); not written to disk)
    tree_all = list(
      m01.5 = .defaults_combined_tree_prop(.all_vmc = "m01.5",
                                           .needle_vc = "c01"),
      m01.51 = .defaults_combined_tree_prop(.all_vmc = "m01.51",
                                            .needle_vc = "c01"),
      m04.1 = .defaults_combined_tree_prop(.all_vmc = "m04.1",
                                           .needle_vc = "c01"),
      m11.5 = .defaults_combined_tree_prop(tree_vmc = 'm11.5',
                                           needle = c(vc = 'c04', vmc = 'm01.5')),
      m11.51 = .defaults_combined_tree_prop(tree_vmc = 'm11.51',
                                           needle = c(vc = 'c04', vmc = 'm01.51')),
      m14.1 = .defaults_combined_tree_prop(tree_vmc = 'm14.1',
                                            needle = c(vc = 'c04', vmc = 'm04.1')),
      m21.5 = .defaults_combined_tree_prop(tree_vmc = 'm21.5',
                                           needle = c(vc = 'c04', vmc = 'm01.5')),
      m21.51 = .defaults_combined_tree_prop(tree_vmc = 'm21.51',
                                           needle = c(vc = 'c04', vmc = 'm01.51')),
      m25.5 = .defaults_combined_tree_prop(tree_vmc = 'm25.5',
                                           needle = c(vc = 'c04', vmc = 'm01.5')),
      m24.2 = .defaults_combined_tree_prop(tree_vmc = 'm24.2',
                                           needle = c(vc = 'c04', vmc = 'm04.2')),
      m24.3 = .defaults_combined_tree_prop(tree_vmc = 'm24.3',
                                           needle = c(vc = 'c04', vmc = 'm04.2'))
    ),
    # herbaceous cover by functional type (04_combine_herb.R)
    herbaceous = list(
      m01.5 = .defaults_combined_herb(.all_vc = "c01", .all_vmc = "m01.5"),
      m02.5 = .defaults_combined_herb(.all_vc = "c01", .all_vmc = "m01.5",
                                      herbaceous = c(vc = 'c03',  vmc = "m01.5")),
      # m01.5 and m02.5 with the m01.51 (grplasso) models
      m01.51 = .defaults_combined_herb(.all_vc = "c01", .all_vmc = "m01.51"),

      # all four fit to c01 with f5 plus anomalies
      m05.5 = .defaults_combined_herb(.all_vc = "c01", .all_vmc = "m05.5"),
      m04.1 = .defaults_combined_herb(.all_vc = "c01", .all_vmc = "m04.1"),
      m04.5 = .defaults_combined_herb(.all_vc = "c01", .all_vmc = "m04.1",
                                      herbaceous = c(vc = 'c03',
                                                     vmc = 'm04.1')),
      m11.5 = .defaults_combined_herb(.all_vc = "c04", .all_vmc = "m01.5",
                                      herbaceous = c(vc = 'c06', vmc = 'm01.5')),
      # m01.5 and m02.5 with the m01.51 (grplasso) models
      m11.51 = .defaults_combined_herb(.all_vc = "c04", .all_vmc = "m01.51",
                                      herbaceous = c(vc = 'c06', vmc = 'm01.51')),
      # all four fit to c01 with f5 plus anomalies
      m15.5 =  .defaults_combined_herb(.all_vc = "c04", .all_vmc = "m05.5",
                                       herbaceous = c(vc = 'c06', vmc = 'm05.5')),
      m15.51 =  .defaults_combined_herb(.all_vc = "c04", .all_vmc = "m05.51",
                                       herbaceous = c(vc = 'c06', vmc = 'm05.51')),
      m14.1 =  .defaults_combined_herb(.all_vc = "c04", .all_vmc = "m04.1",
                                       herbaceous = c(vc = 'c06', vmc = 'm04.1')),
      m21.5 = .defaults_combined_herb(.all_vc = "c04", .all_vmc = "m01.5",
                                      herbaceous = c(vc = 'c08', vmc = 'm01.5')),
      m21.51 = .defaults_combined_herb(.all_vc = "c04", .all_vmc = "m01.51",
                                      herbaceous = c(vc = 'c08', vmc = 'm01.51')),
      m25.5 = .defaults_combined_herb(.all_vc = "c04", .all_vmc = "m05.5",
                                      herbaceous = c(vc = 'c08', vmc = 'm05.5')),
      m25.51 = .defaults_combined_herb(.all_vc = "c04", .all_vmc = "m01.51",
                                      herbaceous = c(vc = 'c08', vmc = 'm05.51')),
      m24.2 = .defaults_combined_herb(.all_vc = "c04", .all_vmc = "m04.2",
                                      herbaceous = c(vc = 'c08', vmc = 'm04.2')),
      m24.3 = .defaults_combined_herb(.all_vc = "c04", .all_vmc = "m04.3",
                                      herbaceous = c(vc = 'c08', vmc = 'm04.3'))
    ),
    # all final layers: tree_all, shrub, herbaceous and (if .bare_vc is
    # given) bare ground (read_combined_all(),
    # 01_combined_all_diagnostics.Rmd; not written to disk). E.g.
    # .defaults_combined_all(.all_vmc = "m01.5", .shrub_vc = "c01",
    #                        .bare_vc = "c01")
    all = list(
      m01.5 = .defaults_combined_all(.all_vmc = "m01.5", 
                                     .bare_vc = 'c01',
                                     .shrub_vc = "c01"),
      # same as m01.5 except herbaceous and shrub cover models fit to c03 dataset
      # (which relies on rap in non forest)
      m02.5 = .defaults_combined_all(.all_vmc = "m01.5", .shrub_vc = "c03",
                                     .bare_vc = 'c02',
                                     herbaceous_vmc = 'm02.5'),
      # m01.5 and m02.5 with the m01.51 (grplasso) models
      m01.51 = .defaults_combined_all(.all_vmc = "m01.51",
                                      .bare_vc = 'c01',
                                      .shrub_vc = "c01"),
      # as m01.5, but with herbaceous m05.5 (herbaceous and its shares fit
      # with anomalies)
      m05.5 = .defaults_combined_all(.all_vmc = "m01.5",
                                     .bare_vc = 'c01',
                                     .shrub_vc = "c01",
                                     herbaceous_vmc = 'm05.5'),
      m04.1 = .defaults_combined_all(.all_vmc = "m04.1", .shrub_vc = "c01",
                                     .bare_vc = 'c01'),
      m04.5 = .defaults_combined_all(.all_vmc = "m04.1", .shrub_vc = "c03",
                                     .bare_vc = 'c02',
                                     herbaceous_vmc = 'm04.5'),
      #####
      m11.5  = .defaults_combined_all(
        .all_vmc = 'm01.5', .shrub_vc = 'c06', .bare_vc = 'c05',
        tree_all_vmc = 'm11.5',  herbaceous_vmc = 'm11.5'),
      m11.51 = .defaults_combined_all(
        .all_vmc = 'm01.51', .shrub_vc = 'c06', .bare_vc = 'c05',
        tree_all_vmc = 'm11.51',  herbaceous_vmc = 'm11.51'),
      # 11.5 but also anomalies for herbaceous
      m15.5  = .defaults_combined_all(
        .all_vmc = 'm01.5', .shrub_vc = 'c06', .bare_vc = 'c05',
        tree_all_vmc = 'm11.5',  herbaceous_vmc = 'm15.5'),
      m15.51 = .defaults_combined_all(
        .all_vmc = 'm01.51', .shrub_vc = 'c06', .bare_vc = 'c05',
        tree_all_vmc = 'm11.51',  herbaceous_vmc = 'm15.51'),
      m14.1  = .defaults_combined_all(
        .all_vmc = 'm04.1', .shrub_vc = 'c06', .bare_vc = 'c05',
        tree_all_vmc = 'm14.1',  herbaceous_vmc = 'm14.1'),
      # m2x.x: every component made of the m0x.x models
      m21.5 = .defaults_combined_all(
        .all_vmc = 'm01.5', .shrub_vc = 'c08', .bare_vc = 'c07',
        tree_all_vmc = 'm21.5', herbaceous_vmc = 'm21.5'),
      m21.51 = .defaults_combined_all(
        .all_vmc = 'm01.51', .shrub_vc = 'c08', .bare_vc = 'c07',
        tree_all_vmc = 'm21.51', herbaceous_vmc = 'm21.51'),
      m25.5 = .defaults_combined_all(
        .all_vmc = 'm05.5', .shrub_vc = 'c08', .bare_vc = 'c07',
        tree_all_vmc = 'm25.5', herbaceous_vmc = 'm25.5'),
      # shrubs, herbaceous, and bareground use climate anomolies, nothing
      # else does
      m25.51 = .defaults_combined_all(
        shrub = c(vc = 'c08', vmc = 'm05.51'), 
        bare_ground = c(vc = 'c07', vmc = 'm05.51'),
        tree_all_vmc = 'm21.51', herbaceous_vmc = 'm25.51'),
      m24.2 = .defaults_combined_all(
        .all_vmc = 'm04.2', .shrub_vc = 'c08', .bare_vc = 'c07',
        tree_all_vmc = 'm24.2', herbaceous_vmc = 'm24.2'),
      m24.3 = .defaults_combined_all(
        .all_vmc = 'm04.3', .shrub_vc = 'c08', .bare_vc = 'c07',
        tree_all_vmc = 'm24.3', herbaceous_vmc = 'm24.3')
    )
  )
)