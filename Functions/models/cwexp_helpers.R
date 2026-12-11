# helper functions for fitting cover weighted exponential lognormal
# models


# prep input data ---------------------------------------------------------


#' Prepare data for cwexp model
#'
#' Builds outcome vector, predictor matrix, and cover matrix from a formula
#' and data frame. Performs basic input checks for the lognormal model.
#'
#' @param data A data.frame containing outcome, predictors, and cover columns.
#' @param formula A model formula of the form y ~ x1 + x2 + ...
#' @param cover_cols Character vector of column names corresponding to cover variables.
#'
#' @return A list containing:
#' \itemize{
#'   \item y: numeric outcome vector
#'   \item X: predictor matrix (no intercept column)
#'   \item C: cover matrix
#'   \item n: number of observations
#'   \item G: number of cover groups
#'   \item P: number of predictors
#' }
#' @export
cwexp_prepare <- function(data, formula, cover_cols) {
  stopifnot(is.data.frame(data))
  stopifnot(inherits(formula, "formula"))
  stopifnot(all(cover_cols %in% names(data)))
  
  mf <- model.frame(formula, data = data, na.action = na.fail)
  y <- model.response(mf) # returns first column of mf
  if (!is.numeric(y)) stop("Outcome (LHS of formula) must be numeric.")
  if (any(!is.finite(y)) || any(y <= 0)) {
    stop("Outcome must be finite and strictly > 0 for the lognormal model.")
  }
  
  X <- model.matrix(formula, data = mf)
  if (ncol(X) >= 1 && colnames(X)[1] == "(Intercept)") {
    X <- X[, -1, drop = FALSE]
  }
  storage.mode(X) <- "double"
  
  C <- as.matrix(data[rownames(mf), cover_cols, drop = FALSE])
  storage.mode(C) <- "double"
  if (any(!is.finite(C))) stop("Cover matrix has non-finite values.")
  if (any(C < 0)) stop("Cover values must be >= 0.")
  
  list(
    y = as.numeric(y),
    X = X,
    C = C,
    n = length(y),
    G = ncol(C),
    P = ncol(X),
    cover_cols = cover_cols,
    x_cols = colnames(X),
    terms = terms(formula),
    outcome = all.vars(formula)[1]
  )
}


# parameter related funs --------------------------------------------------


#' Pick starting parameter values for cwexp  model
#'
#' Chooses a common intercept a_bar so that, with B = 0, the mean model
#' matches mean(y) at mean cover: sum_g mean(C_g) * softplus(a_bar) = mean(y).
#'
#' @param prep Output from cwexp_prepare().
#' @return A list with elements alpha (length G), B (P x G), log_sigma (scalar).
cwexp_start_params <- function(prep) {
  y_bar <- mean(prep$y)
  c_bar <- colMeans(prep$C)
  c_sum <- sum(c_bar)
  
  if (!is.finite(c_sum) || c_sum <= 0) {
    stop("sum(colMeans(C)) must be > 0 to construct default start values.")
  }
  
  # calculating an alpha (same for each group) gives
  # you y_bar given the mean c_bar values 
  a_bar <- log(expm1(y_bar/c_sum))
  B0 <- matrix(0, nrow = prep$P, ncol = prep$G)
  list(
    alpha = rep(a_bar, prep$G),
    B = B0,
    log_sigma = log(stats::sd(log(prep$y)) + 1e-6)
  )
}

# other helpers defined in cwexp_helpers.R

#' Pack cwexp parameters into a vector
#'
#' Combines alpha, B, and log_sigma into a single numeric vector
#' suitable for optimization.
#'
#' @param alpha Numeric vector of length G (group intercepts).
#' @param B Numeric matrix of dimension P x G (coefficients).
#' @param log_sigma Log of the error standard deviation.
#'
#' @return Numeric parameter vector.
cwexp_pack <- function(alpha, B, log_sigma) {
  c(alpha, as.vector(B), log_sigma)
}

#' Unpack cwexp parameter vector
#'
#' Converts a parameter vector back into alpha, B, and log_sigma.
#'
#' @param par Numeric parameter vector.
#' @param G Number of cover groups.
#' @param P Number of predictors.
#'
#' @return A list with components alpha, B, and log_sigma.
#' @export
cwexp_unpack <- function(par, G, P) {
  stopifnot(length(par) == G + G * P + 1)
  alpha <- par[1:G]
  B <- matrix(par[(G + 1):(G + G * P)], nrow = P, ncol = G)
  log_sigma <- par[G + G * P + 1]
  list(alpha = alpha, B = B, log_sigma = log_sigma)
}

# predict on fitted object ------------------------------------------------

#' Compute cwexp mean parameter 
#' 
#' (also used in 
#' cwexp_lognormal.R for fitting in base R instead of TMB)
#'
#' Computes mu_i = sum_g C_ig *log(1 + exp(alpha_g + X_i %*% beta_g)).
#'
#' @param alpha Numeric vector of group intercepts (length G).
#' @param B Numeric matrix of coefficients (P x G).
#' @param X Predictor matrix (N x P).
#' @param C Cover matrix (N x G).
#' @param cap_eta Numeric upper bound for linear predictor (prevents overflow).
#' @param eps_mu Small positive lower bound for mu (need to be able to calculated
#' log of mu for likelihood)
#'
#' @return Numeric vector of length N containing mu values.
#' @export
cwexp_mu <- function(alpha, B, X, C, eps_mu = 1e-12) {
  eta <- X %*% B # (N x G)
  # adding alpha[1] to column 1, alpha[2] to column 2 etc. 
  eta <- sweep(eta, 2, alpha, FUN = "+") 
  mu <- rowSums(C * ifelse(eta > 20, eta, log1p(exp(eta)))) # so doesn't blow up if eta large
  pmax(mu, eps_mu)
}

#' Predict from cwexp model
#'
#' Generates predictions from a fitted cwexp model.
#'
#' @param object A fitted \code{"cwexp_fit"} object.
#' @param newdata A data.frame containing predictor and cover columns.
#' @param type Prediction scale: \code{"mu"} (default) returns mu,
#'   \code{"log_mu"} returns log(mu).
#' @param ... Unused.
#'
#' @return Numeric vector of predictions.
#'
#' @export
predict.cwexp_fit <- function(object, newdata, type = c("mu", "log_mu"), ...) {
  type <- match.arg(type)
  prep <- cwexp_prepare(data = newdata, formula = object$spec$formula, 
                        cover_cols = object$spec$cover_cols)
  
  mu <- cwexp_mu(
    alpha = object$par$alpha,
    B = object$par$B,
    X = prep$X,
    C = prep$C
  )
  
  if (type == "mu") return(mu)
  log(mu)
}

#' @export
predict.cwexp_tmb_fit <- predict.cwexp_fit


# predicts mu from object created in cwexp_make_dummy_data
predict.cwexp_dummy <-  function(object, newdata = NULL, 
                                 type = c("mu", "log_mu"), ...) {

  data = if(is.null(newdata)) object$data else newdata
  
  predict.cwexp_fit(object = object, newdata = data, type = type, ...)
}

#' Blend of two fitted cwexp models, for predicting at points
#'
#' The model behind BiomassQuantity/Fit/03_blend_predictions.R. predict()
#' returns blend_weight * forest model + (1 - blend_weight) * non-forest
#' model, with blend_weight (the weight on the forest model) taken from a
#' column of newdata, e.g. blend_weight_raster() at each point. Because it
#' has a predict() method and a spec, cwexp_pdp(type = "total") works on a
#' blend; each row keeps its own weight while the focal variable varies.
#'
#' @param nonforest,forest Fitted cwexp models (load_fit()$fit), with the
#'   same cover columns.
#' @return List of class "cwexp_blend": nonforest, forest, and spec
#'   (cover_cols, and a formula with every term of either model, so
#'   cwexp_pdp() finds the default focal variables).
#' @examples
#' set.seed(1)
#' dat <- data.frame(totalBio = rlnorm(5), MAT = rnorm(5), MAP = rnorm(5),
#'                   totalHerbaceousCov = runif(5),
#'                   blend_weight = c(0, 0.25, 0.5, 0.75, 1))
#' make_fit <- function(formula, B) {
#'   structure(list(spec = list(formula = formula,
#'                              cover_cols = "totalHerbaceousCov"),
#'                  par = list(alpha = 1, B = matrix(B))),
#'             class = "cwexp_fit")
#' }
#' nonforest <- make_fit(totalBio ~ MAT + MAP, B = c(0.2, 0.5))
#' forest <- make_fit(totalBio ~ MAT, B = -0.3)
#' blend <- cwexp_blend(nonforest = nonforest, forest = forest)
#' predict(blend, dat)
cwexp_blend <- function(nonforest, forest) {
  cover_cols <- forest$spec$cover_cols
  stopifnot(identical(nonforest$spec$cover_cols, cover_cols))

  terms_both <- union(
    attr(stats::terms(nonforest$spec$formula), "term.labels"),
    attr(stats::terms(forest$spec$formula), "term.labels")
  )
  response <- all.vars(forest$spec$formula)[1]
  spec <- list(cover_cols = cover_cols,
               formula = stats::reformulate(terms_both, response = response))

  structure(list(nonforest = nonforest, forest = forest, spec = spec),
            class = "cwexp_blend")
}

#' Predict from a blend of two cwexp models (cwexp_blend())
#'
#' @param object A "cwexp_blend" object.
#' @param newdata Data frame with the predictor and cover columns of both
#'   models, and blend_weight (weight on the forest model, 0-1).
#' @param type Only "mu" (the log of a blend isn't a blend of the logs).
#' @param ... Unused.
#' @return Numeric vector of predictions.
#' @export
predict.cwexp_blend <- function(object, newdata, type = "mu", ...) {
  stopifnot(type == "mu", "blend_weight" %in% names(newdata))
  w <- newdata$blend_weight
  stopifnot(!anyNA(w), all(w >= 0 & w <= 1))
  w * predict(object$forest, newdata, type = "mu") +
    (1 - w) * predict(object$nonforest, newdata, type = "mu")
}

# optional convenience
cwexp_coef <- function(fit) {
  stopifnot(inherits(fit, "cwexp_fit") | inherits(fit, "cwexp_tmb_fit"))
  list(alpha = fit$par$alpha, B = fit$par$B, sigma = fit$par$sigma)
}




#' Compute per-group mean contributions
#'
#' Returns an N x G matrix where column g is the contribution of group g
#' to total mu.
#'
#' @param alpha Numeric vector of group intercepts (length G).
#' @param B Numeric matrix of coefficients (P x G).
#' @param X Predictor matrix (N x P).
#' @param C Cover matrix (N x G).
#' @param weighted Logical. If TRUE (default), returns C_ig * softplus(...).
#'   If FALSE, returns softplus(alpha_g + X_i * beta_g) without cover weighting.
#'
#' @return N x G matrix. Column names inherited from C.
#' @export
cwexp_mu_by_group <- function(alpha, B, X, C, weighted = TRUE) {
  eta <- X %*% B
  eta <- sweep(eta, 2, alpha, FUN = "+")
  sp <- safe_softplus(eta)  # softplus, N x G
  
  if (weighted) {
    out <- C * sp
  } else {
    out <- sp
  }
  
  if (!is.null(colnames(C))) colnames(out) <- colnames(C)
  out
}


#' Predict per-group mu from a fitted cwexp model
#'
#' Convenience wrapper that extracts parameters and data matrices from a fitted
#' model object (or `cwexp_dummy`) and calls `cwexp_mu_by_group`.
#'
#' @param object A `cwexp_fit`, `cwexp_tmb_fit`, or `cwexp_dummy` object.
#' @param newdata Optional data frame. If NULL, uses the object's data
#'   (only works for `cwexp_dummy`).
#' @param weighted Logical. Passed to `cwexp_mu_by_group`.
#'
#' @return N x G matrix of per-group mu values.
#' @export
predict_by_group <- function(object, newdata = NULL, weighted = TRUE) {
  if ((inherits(object, "cwexp_dummy") || inherits(object, "cwexp_sim"))
      && is.null(newdata)) {
    newdata <- object$data
  }
  if (is.null(newdata)) stop("newdata is required for fitted model objects.")
  
  prep <- cwexp_prepare(
    data = newdata,
    formula = object$spec$formula,
    cover_cols = object$spec$cover_cols
  )
  
  cwexp_mu_by_group(
    alpha = object$par$alpha,
    B = object$par$B,
    X = prep$X,
    C = prep$C,
    weighted = weighted
  )
}


#' Compute per-observation log-likelihood for a cwexp model
#'
#' Computes the log-likelihood contribution of each observation under the
#' lognormal model. Supports both the standard `log(y) ~ Normal(log(mu), sigma^2)`
#' and the shifted `log(y+1) ~ Normal(log(mu+1), sigma^2)` formulations.
#'
#' @param fit Fitted cwexp model object (class `cwexp_tmb_fit`).
#' @param data Data frame with predictor, cover, and response columns.
#' @param response Character; name of the observed response column.
#'   Default, determined from fit by default
#' @param shift Numeric; value added before taking log. Default 1 for the
#'   `log(y+1)` formulation. Use 0 for the standard `log(y)` formulation.
#'
#' @return A numeric vector of per-observation log-likelihood values (length N).
#' @examples
#' dll_en <- cwexp_tmb_compile("src/cwexp_lognormal_en_tmb.cpp", quiet = TRUE)
#' dummy <- cwexp_make_dummy_data(n = 500)
#' fit <- cwexp_fit_tmb(dummy$data, dummy$spec$formula,
#'                      dummy$spec$cover_cols, dll = dll_en,
#'                      penalty = "elastic_net", en_alpha = 0.5, lambda = 0)
#' ll <- cwexp_loglik(fit, dummy$data)
#' plot(predict(fit, dummy$data), ll)
#' @export
cwexp_loglik <- function(fit, data, response = NULL, shift = NULL) {
  
  if (is.null(response)) {
    stopifnot(length(fit$spec$formula) == 3)
    response <-  fit$spec$formula[2] |> as.character()
  }
  stopifnot(response %in% names(data))
  
  y <- data[[response]]
  mu <- predict(fit, data, type = "mu")
  sigma <- fit$par$sigma
  
  log_y  <- log(y + shift)
  log_mu <- log(mu + shift)
  
  dnorm(log_y, mean = log_mu, sd = sigma, log = TRUE)
}


# predict using raster input ----------------------------------------------

#' Resolve a raster layer from a model column name
#'
#' Handles direct layer names, `I(var^n)` polynomial terms, and
#' `var1:var2` interactions (including combinations like `I(x^2):y`).
#' All operations use lazy terra raster math.
#'
#' @param rast A SpatRaster.
#' @param term Character; column name from `x_cols` (e.g., `"MAT"`,
#'   `"I(MAT^2)"`, `"MAT:MAP"`).
#'
#' @return A single-layer SpatRaster.
#' @keywords internal
resolve_raster_layer <- function(rast, term) {
  # direct match
  if (term %in% names(rast)) return(rast[[term]])
  
  # I(var^n) pattern
  m <- stringr::str_match(term, "^I\\(([A-Za-z0-9_.]+)\\^([0-9]+)\\)$")
  if (!is.na(m[1, 1])) {
    base_var <- m[1, 2]
    power    <- as.integer(m[1, 3])
    if (!base_var %in% names(rast)) {
      stop("Base variable '", base_var, "' not found in raster ",
           "(from term '", term, "').")
    }
    return(rast[[base_var]]^power)
  }
  # var1:var2 interaction (recursively resolve each part)
  if (stringr::str_detect(term, fixed(":"))) {
    parts <- str_split_1(term, fixed(":"))
    out <- resolve_raster_layer(rast, parts[1])
    for (k in 2:length(parts)) {
      # multiplying the interaction components
      out <- out * resolve_raster_layer(rast, parts[k])
    }
    return(out)
  }
  
  stop("Cannot resolve raster layer for: '", term, "'",
       "\n  Available layers: ", paste(names(rast), collapse = ", "))
}


#' Extract base variable names from x_cols
#'
#' Parses `I(var^n)` and `var1:var2` patterns to find the underlying
#' raster layer names needed.
#'
#' @param terms Character vector of model column names.
#' @return Character vector of unique base variable names.
#' @keywords internal
extract_base_vars <- function(terms) {
  base_vars <- character()
  for (col in terms) {
    # I(var^n) pattern
    m <- regmatches(col,
                    regexec("^I\\(([A-Za-z0-9_.]+)\\^([0-9]+)\\)$", col))[[1]]
    if (length(m) == 3) {
      base_vars <- c(base_vars, m[2])
      next
    }
    # interaction
    if (grepl(":", col, fixed = TRUE)) {
      parts <- strsplit(col, ":", fixed = TRUE)[[1]]
      # recursively extract from each part
      base_vars <- c(base_vars, extract_base_vars(parts))
      next
    }
    # plain variable
    base_vars <- c(base_vars, col)
  }
  unique(base_vars)
}



#' Predict total biomass from a cwexp model onto a raster
#'
#' Computes `mu = sum_g(C_g * softplus(alpha_g + X * beta_g))` using raster
#' math. The input raster must have named layers matching the predictor
#' variables and cover columns in the fitted model. Predictor layers should
#' be pre-standardized to match the training data scale.
#'
#' @param fit Fitted cwexp model object (`cwexp_tmb_fit`).
#' @param rast A `SpatRaster` (terra) with named layers including all
#'   predictor variables (from `fit$prep$x_cols`) and all cover columns
#'   (from `fit$spec$cover_cols`).
#' @param type Character; `"total"` (default) returns a single-layer
#'   SpatRaster of total predicted biomass. `"by_group"` returns a
#'   multi-layer SpatRaster with one layer per PFT (cover-weighted).
#'   `"potential"` returns a multi-layer SpatRaster of per-PFT biomass
#'   at 100% cover (softplus(eta) without cover weighting).
#'
#' @return A `SpatRaster`.
#' @examples
#' dummy <- cwexp_make_dummy_data(n = 500)
#' dll <- cwexp_tmb_compile("src/cwexp_lognormal_en_tmb2.cpp", quiet = TRUE)
#' fit <- cwexp_fit_tmb(dummy$data, dummy$spec$formula,
#'                      dummy$spec$cover_cols, dll = dll,
#'                      penalty = "elastic_net", en_alpha = 0.5, lambda = 0)
#' rast <- create_dummy_raster(fit)
#' type = "total"
#' pred <- predict_raster(fit, rast, type = type)
#' terra::plot(pred)
#' @export
predict_raster.cwexp_fit <- function(fit, rast,
                                     type = c("total", "by_group", "potential"),
                                     ...) {
  
  type <- match.arg(type)
  
  stopifnot(inherits(rast, "SpatRaster"),
            str_detect(class(fit), 'cwexp'))
  
  x_cols <- fit$prep$x_cols
  cover_cols <- fit$spec$cover_cols
  alpha <- fit$par$alpha
  B <- fit$par$B
  
  # x_cols can be terms built from the predictors (e.g. "I(MAT^2)",
  # "MAT:MAP"), so check for their base variables
  required_layers <- c(extract_base_vars(x_cols), cover_cols)
  missing <- setdiff(required_layers, names(rast))
  if (length(missing) > 0) {
    stop("Missing layers in raster: ", paste(missing, collapse = ", "))
  }
  
  G <- length(cover_cols)
  P <- length(x_cols)
  
  # compute eta_g = alpha_g + sum_p(X_p * B_pg) for each group
  # then softplus(eta_g), then optionally multiply by cover_g
  
  # helper: safe softplus for rasters
  r_softplus <- function(r) {
    terra::ifel(r > 20, r, log1p(exp(r)))
  }
  
  # compute per-group contributions
  group_layers <- vector("list", G)
  for (g in seq_len(G)) {
    # start with alpha_g
    eta_g <- terra::rast(rast[[1]])  # template
    terra::values(eta_g) <- alpha[g]
    
    # add predictor contributions
    for (p in seq_len(P)) {
      eta_g <- eta_g + resolve_raster_layer(rast, x_cols[p]) * B[p, g]
    }
    
    sp_g <- r_softplus(eta_g)
    
    if (type == "potential") {
      group_layers[[g]] <- sp_g
    } else {
      group_layers[[g]] <- rast[[cover_cols[g]]] * sp_g
    }
  }
  
  names(group_layers) <- cover_cols
  group_layers <- terra::rast(group_layers)
  if (type == "total") {
    # sum across groups
    out <- terra::app(group_layers, fun = 'sum')
    names(out) <- paste('predicted', fit$prep$outcome, sep = "_")
    return(out)
  }
  
  # by_group or potential: stack into multi-layer raster
  out <- group_layers
  pft_labels <- stringr::str_remove(cover_cols, "Cov$")
  names(out) <- pft_labels
  out
}

# cwexp_tmb_fit objects use the same method
predict_raster.cwexp_tmb_fit <- predict_raster.cwexp_fit


# wrappers ----------------------------------------------------------------

# helper: fit one model (CV + global fit),
# used in the 01_fit_model_hw.R script
fit_one_model_cwexp <- function(data, config, dll_en,
                                control, use_parallel,
                                model_label = "model") {
  
  formula <- config$model$formula
  cover_cols <- config$model$cover_cols
  pred_vars <- config$model$pred_vars
  dll_path <- config$model$dll_path
  fix_alpha_pfts <- config$model$fix_alpha_pfts
  fix_alpha_filter <- config$model$fix_alpha_filter
  purer_spec = config$purer
  
  # sample for fitting 
  
  #.row_id is a column used in select_purer_by_region so not using here
  data$row_id__ <- seq_len(nrow(data))
  
  selection <- select_training_pixels(
    dat = data,
    cover_vars = cover_cols,
    purer_spec = purer_spec,
    region_col = "region"
  )
  
  dat_train <- selection$data
  train_idx <- dat_train$row_id__
  dat_train$row_id__ <- NULL
  
  cat("\n============================================================\n")
  cat("Fitting:", model_label, "\n")
  cat("  Formula:", deparse(formula), "\n")
  cat("  Cover cols:", paste(cover_cols, collapse = ", "), "\n")
  cat("  N training:", nrow(dat_train), "\n")
  cat("============================================================\n\n")
  
  # collinearity check
  cat("Collinearity check:\n")
  print(check_collinearity(data = dat_train, formula = formula))
  cat("\n")
  
  # --- pre-estimate fixed alphas if configured ---
  fixed_alpha <- NULL
  alpha_prefit_info <- NULL
  
  # --- environmental clusters and CV folds ---
  cluster_vars <- pred_vars
  clust <- make_env_clusters(
    data = dat_train,
    vars = cluster_vars,
    k = config$clustering$k,
    seed = config$clustering$seed
  )
  dat_train$env_cluster <- clust$env_cluster
  
  folds <- make_cluster_folds(
    env_cluster = dat_train$env_cluster,
    n_folds = config$cv$n_folds,
    seed = config$cv$fold_seed
  )
  
  # --- optionally score CV on full (non-purer) data ---
  score_full_data <- isTRUE(config$cv$score_full_data)
  if (score_full_data) {
    cat("  CV scoring will use full (non-purer) held-out data\n")
    full_clusters <- assign_to_clusters(data, clust)
    full_fold_ids <- clusters_to_fold_id(full_clusters, folds)
    cv_score_data <- data
    cv_score_fold_ids <- full_fold_ids
  } else {
    cv_score_data <- NULL
    cv_score_fold_ids <- NULL
  }

  # --- parallel setup ---
  if (use_parallel) {
    # each worker holds its own copy of the data and TMB objects, so cap
    # the number of workers to avoid running out of memory
    max_workers <- if (is.null(config$cv$max_workers)) Inf else config$cv$max_workers
    workers <- min(config$cv$n_folds,
                   parallel::detectCores(logical = FALSE),
                   max_workers)
    cat("Using", workers, "parallel workers\n")
    plan(multisession, workers = workers)
  }
  
  # --- inner CV ---
  cat("Running inner CV (", config$cv$n_folds, "folds,",
      config$cv$n_lambda, "lambdas)...\n")
  
  inner_cv <- run_inner_cv(
    data = dat_train,
    folds = folds,
    en_alpha = config$cv$en_alpha,
    lambda_max_fun = cwexp_lambda_max_l1_tmb,
    lambda_max_args = list(
      formula = formula,
      cover_cols = cover_cols,
      dll_en = dll_en
    ),
    lambda_path_args = list(
      n_lambda = config$cv$n_lambda,
      include_zero = config$cv$include_zero
    ),
    fit_path_fun = cwexp_fit_lambda_path_tmb,
    fit_path_args = list(
      formula = formula,
      cover_cols = cover_cols,
      fixed_alpha = fixed_alpha,
      dll = dll_en,
      include_report = FALSE,
      control = list(iter.max = 500, eval.max = 500)
    ),
    select_args = list(
      metric = config$cv$select_metric,
      rule = config$cv$select_rule
    ),
    keep_fold_results = TRUE,
    parallel = use_parallel,
    dll_path = dll_path,
    score_data = cv_score_data,
    score_fold_ids = cv_score_fold_ids
  )
  
  if (use_parallel) plan(sequential)
  
  selected_lambda <- inner_cv$selected$lambda[[1]]
  cat("Selected lambda:", selected_lambda, "\n")
  cat("Selection rule:", config$cv$select_rule, "\n")
  cat("CV score summary:\n")
  print(inner_cv$score_summary)
  cat("\n")
  
  # --- fit global model at selected lambda ---
  cat("Fitting global model at lambda =", selected_lambda, "...\n")
  
  start <- select_warm_start_par(inner_cv)
  
  global_fit <- cwexp_fit_tmb(
    data = dat_train,
    formula = formula,
    cover_cols = cover_cols,
    dll = dll_en,
    penalty = "elastic_net",
    en_alpha = config$cv$en_alpha,
    lambda = selected_lambda,
    start = start,
    fixed_alpha = fixed_alpha,
    include_report = FALSE,
    control = control
  )
  
  cat("Global model convergence:", global_fit$tmb$opt$convergence, "\n")
  cat("Estimated sigma:", round(global_fit$par$sigma, 3), "\n")
  cat("Estimated alpha:\n")
  print(round(global_fit$par$alpha, 3))
  cat("\n")
  
  list(
    fit = global_fit,
    cv = inner_cv,
    folds = folds,
    train_idx = train_idx,
    config = config,
    alpha_prefit = alpha_prefit_info,
    clustering = clust,
    n_train = nrow(dat_train)
  )
}
