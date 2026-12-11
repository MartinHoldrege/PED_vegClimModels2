# general functions

source('Functions/constants.R')

# defining factors --------------------------------------------------------

# function factory
var2factor_factory <- function(levels) {
  function(x, return_levels = FALSE) {
    if(return_levels) {
      return(levels)
    }
    stopifnot(x %in% levels)
    factor(x, levels)
  }
}

pft2factor <- var2factor_factory(levels = opt$pfts)



# functions for main.R ----------------------------------------------------

make_suffix <- function(params) {
  x <- paste(params$data_version, params$purer_version, params$model_version,
        sep = '-')
  
  if(!is.null(params$model_type)) {
    x <- paste0(params$model_type, "_", x)
  }
  x
}

create_opts_l <- function(suffix) {
  stopifnot(length(suffix) == 1,
            stringr::str_detect(suffix, '[ds]*+\\-p*+\\m*+'))
  x <- stringr::str_split(suffix, '\\-')[[1]]
  use_simulated <- stringr::str_detect(x[[1]], '^s')
  
  opts_l <- list(
    vm = x[[3]], 
    vs = if(use_simulated) x[[1]] else NULL, # simulated data version
    vd = if(use_simulated) NULL else x[[1]],
    vp = x[[2]],
    use_simulated = use_simulated
  )
  
  opts_l$pfts <- model_specs[[opts_l$vm]]$pfts
  opts_l
}

create_cmdargs <- function(x, model_type = NULL, cover_source = NULL,
                           fit_woody = TRUE, fit_herb = TRUE) {
  x <- lapply(x, as.character)
  out <- list(
    paste0('--vs=', x$vs),
    paste0('--vd=', x$vd),
    paste0('--vp=', x$vp),
    paste0('--vm=', x$vm),
    paste0('--use_simulated=', x$use_simulated),
    paste0('--pfts=', paste(x$pfts, collapse = ",")),
    paste0('--fit_woody=', fit_woody),
    paste0('--fit_herb=', fit_herb)
  )
  if (!is.null(model_type)) {
    out <- c(out, list(paste0('--model_type=', model_type)))
  }
  if (!is.null(cover_source)) {
    out <- c(out, list(paste0('--cover_source=', cover_source)))
  }
  out
}

#' Suffixes of the two component models of a blend
#'
#' A blend (Fit/03_blend_predictions.R) combines a model fit to the
#' non-forest and one fit to the forest part of a data version.
#' `data_specs[[vd]]$blend` names the two data versions,
#' `model_specs[[vm]][[model_type]]$blend` the model version fit to each.
#' Both components use the blend's purer version `vp`.
#'
#' @param model_type "herb" or "woody".
#' @param vd,vp,vm Data, purer and model version of the blend, e.g. "d10.12",
#'   "p04.2", "m21.1".
#' @param d_specs,m_specs The data_specs and model_specs lists
#'   (Functions/models/model_specs.R).
#' @return Named character vector, c(nonforest = , forest = ), of model
#'   suffixes as load_fit() takes them, e.g. "herb_d10.1-p04.2-m13.1"; NULL
#'   if `vd` isn't a blend.
#' @examples
#' model_type <- "herb"
#' vd <- "d10.12"
#' vp <- "p04.2"
#' vm <- "m21.1"
#' d_specs <- data_specs
#' m_specs <- model_specs
#' blend_component_suffixes(model_type = model_type, vd = vd, vp = vp,
#'                          vm = vm, d_specs = d_specs, m_specs = m_specs)
blend_component_suffixes <- function(model_type, vd, vp, vm,
                                     d_specs = data_specs,
                                     m_specs = model_specs) {
  d_blend <- d_specs[[vd]]$blend
  m_blend <- m_specs[[vm]][[model_type]]$blend
  # a blend data version only goes with a blend model version, and vice versa
  if (is.null(d_blend) != is.null(m_blend)) {
    stop("only one of data_specs[['", vd, "']] and model_specs[['", vm,
         "']]$", model_type, " has a blend entry")
  }
  if (is.null(d_blend)) return(NULL)

  parts <- c("nonforest", "forest")
  stopifnot(setequal(names(d_blend), parts), setequal(names(m_blend), parts))
  out <- paste0(model_type, "_", d_blend[parts], "-", vp, "-", m_blend[parts])
  names(out) <- parts
  out
}

#' How a blend sets the forest model's weight
#'
#' @param model_type "herb" or "woody".
#' @param vm Blend model version, e.g. "m21.2".
#' @param m_specs The model_specs list (Functions/models/model_specs.R).
#' @return "forest_prob" or "tree_cover" (model_specs blend `weight`; see
#'   blend_weight_raster()).
#' @examples
#' model_type <- "herb"
#' vm <- "m21.2"
#' m_specs <- model_specs
#' blend_weight_type(model_type = model_type, vm = vm, m_specs = m_specs)
blend_weight_type <- function(model_type, vm, m_specs = model_specs) {
  weight_type <- m_specs[[vm]][[model_type]]$weight
  if (is.null(weight_type)) {
    stop("model_specs[['", vm, "']]$", model_type, " has no blend weight")
  }
  stopifnot(length(weight_type) == 1,
            weight_type %in% c("forest_prob", "tree_cover"))
  weight_type
}

# misc --------------------------------------------------------------------


add_suffix2names <- function(x, suffix) {
  nms <- names(x)
  names(x) <- paste0(nms, suffix)
  x
}

#' Drop rows with no grid cell
#'
#' @param df Data frame with a `cell` column.
drop_offgrid <- function(df, warn_prop = 0.1) {
  n <- sum(is.na(df$cell))
  if(n/nrow(df) > warn_prop) warning(">", warn_prop*100, '% rows dropped')
  filter(df, !is.na(.data$cell))
}

#' Safe ratio: NA rather than NaN when the denominator is zero or missing
#'
#' @param num,den Numerator and denominator.
safe_frac <- function(num, den) {
  if_else(!is.na(den) & den > 0, num / den, NA_real_)
}

#' Mean that returns NA rather than NaN when every value is missing
#'
#' @param z Numeric vector.
mean_na <- function(z) if (all(is.na(z))) NA_real_ else mean(z, na.rm = TRUE)
