# Mapping functions for CONUS raster visualization

# at the top of map_plots.R
.map_cache <- new.env(parent = emptyenv())

#' Plot a SpatRaster as a ggplot map with US state boundaries
#'
#' Creates a ggplot-based map from a SpatRaster with consistent CONUS
#' extent and state boundary basemap. Supports continuous and categorical
#' data, multi-layer faceting, and flexible color scales.
#'
#' @param rast A SpatRaster. Single-layer for one map, multi-layer for
#'   faceted maps.
#' @param colorscale A ggplot2 scale object (e.g., `scale_fill_viridis_c()`,
#'   `scale_fill_distiller()`). If NULL, uses `scale_fill_viridis_c()`.
#' @param title Character; plot title.
#' @param legend_name Character; legend title. Default uses layer name.
#' @param basemap_color Character; color for state boundaries.
#' @param basemap_size Numeric; line width for state boundaries.
#' @param na_color Character; color for NA values.
#' @param maxcell Integer; maximum number of cells to plot (for speed).
#'   Default 1e6. Set higher for publication quality.
#' @param states_sf Optional sf object of state boundaries. If NULL,
#'   loaded from `spData::us_states` and transformed to raster CRS.
#' @param inset_hist Logical; add a small histogram of the cell values to
#'   each panel, with bars coloured by `colorscale`. Uses all non-NA cells
#'   (not just the `maxcell` plotted), over their full range. Needs a
#'   numeric raster.
#' @param inset_bins Integer; number of histogram bins.
#' @param inset_drop_zero Logical; leave exact zeros out of the bars and
#'   print their share above the inset, so a spike at zero doesn't flatten
#'   the rest. FALSE gives an ordinary histogram.
#' @param inset_position Numeric length 4; inset xmin, xmax, ymin, ymax as
#'   fractions of the map extent. The default is the lower-left corner.
#'
#' @return A ggplot object.
#' @examples
#' # r <- terra::rast(system.file("ex/elev.tif", package = "terra"))
#' # plot_map_conus(r, title = "Elevation")
#' # plot_map_conus(r, title = "Elevation", inset_hist = TRUE)
#' @export
plot_map_conus <- function(rast,
                           colorscale = NULL,
                           title = NULL,
                           legend_name = NULL,
                           basemap_color = "black",
                           basemap_size = 0.2,
                           na_color = NA,
                           maxcell = 5e6,
                           states_sf = NULL,
                           inset_hist = FALSE,
                           inset_bins = 50,
                           inset_drop_zero = FALSE,
                           inset_position = c(0.02, 0.28, 0.04, 0.2)) {
  
  stopifnot(
    inherits(rast, "SpatRaster"),
    requireNamespace("tidyterra", quietly = TRUE)
  )
  if (inset_hist && any(terra::is.factor(rast))) {
    stop("inset_hist needs a numeric raster")
  }
  
  # get state boundaries
  if (is.null(states_sf)) {
    states_sf <- get_or_cache_states(crs = terra::crs(rast))
  }
  
  # default color scale
  if (is.null(colorscale)) {
    colorscale <- ggplot2::scale_fill_viridis_c(
      name = legend_name,
      na.value = na_color,
      option = "viridis"
    )
  }
  
  # build plot
  g <- ggplot2::ggplot() +
    tidyterra::geom_spatraster(data = rast, maxcell = maxcell) +
    colorscale +
    ggplot2::geom_sf(data = states_sf,
                     fill = NA,
                     color = basemap_color,
                     linewidth = basemap_size) +
    ggplot2::coord_sf(
      xlim = terra::ext(rast)[1:2],
      ylim = terra::ext(rast)[3:4],
      crs = terra::crs(rast),
      expand = FALSE
    ) +
    ggplot2::labs(title = title) +
    map_theme()
  
  if (inset_hist) {
    # one column per layer -> long, with `lyr` matching geom_spatraster()'s
    # facet variable
    vals <- as.data.frame(terra::values(rast, mat = TRUE))
    names(vals) <- names(rast)
    vals <- tidyr::pivot_longer(vals, dplyr::everything(),
                                names_to = "lyr", values_to = "value",
                                values_drop_na = TRUE)
    vals$lyr <- factor(vals$lyr, levels = names(rast))

    bbox <- c(xmin = terra::xmin(rast), xmax = terra::xmax(rast),
              ymin = terra::ymin(rast), ymax = terra::ymax(rast))
    g <- g + inset_hist_layers(vals,
                               var = "value",
                               facet_var = if (terra::nlyr(rast) > 1) "lyr",
                               bbox = bbox,
                               bins = inset_bins,
                               drop_zero = inset_drop_zero,
                               position = inset_position,
                               aesthetic = "fill")
  }

  # if multi-layer, facet
  if (terra::nlyr(rast) > 1) {
    g <- g + ggplot2::facet_wrap(~ lyr, ncol = 2)
  }
  
  g
}

#' Plot an sf dataframe of points as a ggplot map with US state boundaries
#'
#' Creates a ggplot-based map from an sf points object with consistent
#' CONUS extent and state boundary basemap. Supports coloring points by a
#' variable, faceting by a column, and flexible color scales. The input
#' is transformed to `crs_daymet` (the project standard) if not already
#' in that CRS.
#'
#' @param sf_df An sf data frame of points.
#' @param color_var Character; name of a column in `sf_df` to map to point
#'   color. If NULL, all points use `point_color`.
#' @param point_color Character; point color when `color_var` is NULL.
#' @param point_size Numeric; point size.
#' @param point_shape Integer; ggplot shape code (default 16 = filled circle).
#' @param point_stroke Numeric; point stroke. ggplot adds it to the marker
#'   size, so set to 0 for very small markers.
#' @param colorscale A ggplot2 scale object (e.g., `scale_color_viridis_c()`).
#'   If NULL and `color_var` is provided, uses a viridis scale chosen based on
#'   whether `color_var` is numeric or not.
#' @param facet_var Character; name of a column to facet by. NULL for none.
#' @param title Character; plot title.
#' @param legend_name Character; legend title. Defaults to `color_var`.
#' @param basemap_color Character; color for state boundaries.
#' @param basemap_size Numeric; line width for state boundaries.
#' @param states_sf Optional sf object of state boundaries. If NULL,
#'   loaded from `spData::us_states` and transformed to `crs_daymet`.
#' @param inset_hist Logical; add a small histogram of `color_var` to each
#'   panel, with bars coloured by `colorscale`. Needs a numeric `color_var`.
#' @param inset_bins Integer; number of histogram bins.
#' @param inset_drop_zero Logical; leave exact zeros out of the bars and
#'   print their share above the inset, so a spike at zero doesn't flatten the
#'   rest. FALSE gives an ordinary histogram.
#' @param inset_position Numeric length 4; inset xmin, xmax, ymin, ymax as
#'   fractions of the map extent. The default is the empty lower-left corner.
#'
#' @return A ggplot object.
#' @export
plot_points_conus <- function(sf_df,
                              color_var = NULL,
                              point_color = "red",
                              point_size = 1.5,
                              point_shape = 16,
                              point_stroke = 0.5,
                              colorscale = NULL,
                              facet_var = NULL,
                              title = NULL,
                              legend_name = NULL,
                              basemap_color = "grey40",
                              basemap_size = 0.2,
                              states_sf = NULL,
                              inset_hist = FALSE,
                              inset_bins = 50,
                              inset_drop_zero = TRUE,
                              inset_position = c(0.02, 0.28, 0.04, 0.2)) {
  
  stopifnot(inherits(sf_df, "sf"))
  if (!is.null(color_var)) {
    stopifnot(color_var %in% names(sf_df))
  }
  
  # transform points to project-standard CRS if needed
  if (sf::st_crs(sf_df) != sf::st_crs(crs_daymet)) {
    sf_df <- sf::st_transform(sf_df, crs_daymet)
  }
  
  # get state boundaries in the same CRS
  if (is.null(states_sf)) {
    states_sf <- get_or_cache_states(crs = crs_daymet)
  }
  
  # default color scale (only if color_var provided and no scale given)
  if (!is.null(color_var) && is.null(colorscale)) {
    if (is.numeric(sf_df[[color_var]])) {
      colorscale <- ggplot2::scale_color_viridis_c(name = legend_name)
    } else {
      colorscale <- ggplot2::scale_color_viridis_d(name = legend_name)
    }
  }
  
  # build plot - state boundaries first so points appear on top
  g <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = states_sf,
                     fill = NA,
                     color = basemap_color,
                     linewidth = basemap_size)
  
  if (is.null(color_var)) {
    g <- g + ggplot2::geom_sf(data = sf_df,
                              color = point_color,
                              size = point_size,
                              shape = point_shape,
                              stroke = point_stroke)
  } else {
    g <- g +
      ggplot2::geom_sf(
        data = sf_df,
        ggplot2::aes(color = .data[[color_var]]),
        size = point_size,
        shape = point_shape,
        stroke = point_stroke
      ) +
      colorscale
  }
  
  # use CONUS extent from state boundaries
  bbox <- sf::st_bbox(states_sf)
  
  if (inset_hist) {
    stopifnot(!is.null(color_var), is.numeric(sf_df[[color_var]]))
    g <- g + inset_hist_layers(sf::st_drop_geometry(sf_df),
                               var = color_var,
                               facet_var = facet_var,
                               bbox = bbox,
                               bins = inset_bins,
                               drop_zero = inset_drop_zero,
                               position = inset_position)
  }
  
  g <- g +
    ggplot2::coord_sf(
      xlim = c(bbox["xmin"], bbox["xmax"]),
      ylim = c(bbox["ymin"], bbox["ymax"]),
      crs = crs_daymet,
      expand = FALSE
    ) +
    ggplot2::labs(title = title) +
    map_theme()
  
  if (!is.null(facet_var)) {
    g <- g + ggplot2::facet_wrap(
      stats::as.formula(paste0("~", facet_var)),
      ncol = 2
    )
  }
  
  g
}


#' Histogram layers drawn in map coordinates
#'
#' Builds a small histogram of `var` in a corner of the map, one per facet.
#' It is made of ordinary layers in the map's CRS, so it works with
#' `facet_wrap()` and `coord_sf()`. Bars are coloured by the plot's colour
#' scale (at the bin midpoint), and each facet's tallest bar has the same
#' height. Bins span the full range, including zero, in both modes. Used by
#' `plot_points_conus()`.
#'
#' @param df Data frame (no geometry) with `var` and, if given, `facet_var`.
#' @param var Character; numeric column to summarise.
#' @param facet_var Character or NULL; facet column.
#' @param bbox Map extent (`sf::st_bbox()`) in the map's CRS.
#' @param bins Integer; number of bins, shared across facets.
#' @param drop_zero Logical; leave exact zeros out of the bars and label
#'   each facet with their share.
#' @param position Numeric length 4; xmin, xmax, ymin, ymax as fractions of
#'   the extent.
#' @param aesthetic "colour" or "fill"; which of the plot's scales colours
#'   the bars ("colour" for point maps, "fill" for raster maps).
#'
#' @return List of ggplot2 layers.
inset_hist_layers <- function(df, var, facet_var, bbox, bins,
                              drop_zero = TRUE, position,
                              aesthetic = c("colour", "fill")) {
  stopifnot(length(position) == 4, bins >= 1)
  aesthetic <- match.arg(aesthetic)
  
  rng <- range(df[[var]], na.rm = TRUE)
  if (diff(rng) == 0) rng <- rng + c(-0.5, 0.5)
  breaks <- seq(rng[1], rng[2], length.out = bins + 1)
  
  # inset frame in map units
  fx <- bbox[["xmin"]] + position[1:2] * (bbox[["xmax"]] - bbox[["xmin"]])
  fy <- bbox[["ymin"]] + position[3:4] * (bbox[["ymax"]] - bbox[["ymin"]])
  
  df <- dplyr::filter(df, !is.na(.data[[var]]))
  
  bars <- df |>
    dplyr::filter(!drop_zero | .data[[var]] != 0) |>
    dplyr::mutate(bin = findInterval(.data[[var]], breaks,
                                     rightmost.closed = TRUE,
                                     all.inside = TRUE)) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(facet_var, "bin")))) |>
    dplyr::summarise(n = dplyr::n(), .groups = "drop_last") |>
    dplyr::mutate(height = n / max(n)) |>  # per facet
    dplyr::ungroup() |>
    dplyr::mutate(xmin = fx[1] + (bin - 1) / bins * diff(fx),
                  xmax = fx[1] + bin / bins * diff(fx),
                  ymin = fy[1],
                  ymax = fy[1] + height * diff(fy),
                  mid  = (breaks[bin] + breaks[bin + 1]) / 2)
  
  # no facet column, so the axis is drawn in every facet; end labels rounded
  # to about 3 significant digits of the range
  digits  <- max(0, 2 - floor(log10(diff(rng))))
  axis_df <- data.frame(x = fx, y = fy[1], label = round(rng, digits))
  
  # bar colour from the chosen scale; the other aesthetic copies it
  bar_aes <- if (aesthetic == "colour") {
    ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                 ymin = .data$ymin, ymax = .data$ymax,
                 colour = .data$mid, fill = ggplot2::after_scale(colour))
  } else {
    ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                 ymin = .data$ymin, ymax = .data$ymax,
                 fill = .data$mid, colour = ggplot2::after_scale(fill))
  }
  
  layers <- list(
    ggplot2::geom_rect(
      data = bars,
      bar_aes,
      linewidth = 0.1,
      inherit.aes = FALSE
    ),
    ggplot2::geom_line(data = axis_df,
                       ggplot2::aes(x = .data$x, y = .data$y),
                       linewidth = 0.2, inherit.aes = FALSE),
    ggplot2::geom_text(data = axis_df,
                       ggplot2::aes(x = .data$x, y = .data$y,
                                    label = .data$label),
                       size = 2, vjust = 1.4, inherit.aes = FALSE)
  )
  
  if (drop_zero) {
    zero_df <- df |>
      dplyr::group_by(dplyr::across(dplyr::all_of(facet_var))) |>
      dplyr::summarise(p_zero = mean(.data[[var]] == 0), .groups = "drop") |>
      dplyr::mutate(
        x = fx[1], y = fy[2],
        label = paste0("zeros: ",
                       dplyr::if_else(p_zero > 0 & p_zero < 0.01, "<1%",
                                      scales::percent(p_zero, accuracy = 1)))
      )
    
    layers <- c(layers, list(
      ggplot2::geom_text(data = zero_df,
                         ggplot2::aes(x = .data$x, y = .data$y,
                                      label = .data$label),
                         size = 2, hjust = 0, vjust = -0.4,
                         inherit.aes = FALSE)
    ))
  }
  
  layers
}


#' Minimal clean theme for maps
#'
#' @return A ggplot2 theme object.
#' @export
map_theme <- function() {
  ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(2, 2, 2, 2),
      legend.position = "right",
      strip.text = ggplot2::element_text(size = 10, face = "bold")
    )
}


#' Get CONUS state boundaries as sf, excluding AK/HI
#'
#' @param crs CRS to transform to (character or terra CRS object).
#'
#' @return An sf object of CONUS state boundaries.
#' @export
get_conus_states <- function(crs) {
  stopifnot(requireNamespace("spData", quietly = TRUE))
  
  states <- spData::us_states
  # spData::us_states already excludes AK, HI, and territories
  sf::st_transform(states, crs = crs)
}



#' Get or cache CONUS state boundaries
#'
#' @param crs CRS to transform to.
#' @return An sf object.
get_or_cache_states <- function(crs) {
  crs_string <- terra::crs(crs, proj = TRUE)
  
  if (!is.null(.map_cache$states) && 
      identical(sf::st_crs(.map_cache$states)$proj4string, crs_string)) {
    return(.map_cache$states)
  }
  
  .map_cache$states <- get_conus_states(crs = crs)
  .map_cache$states
}

# --- Convenience color scales ---

#' Viridis continuous color scale for biomass maps
#'
#' When `limits` start at 0, cells that are exactly 0 get `zero_color`, so
#' they stand apart from values just above 0 (e.g. tree biomass where
#' predicted tree cover is 0). Otherwise a plain viridis scale.
#'
#' @param name Legend title.
#' @param limits Numeric vector of length 2.
#' @param option Viridis palette option (default "viridis").
#' @param zero_color Colour for cells that are exactly 0 (used only when
#'   `limits` start at 0); NULL for none.
#' @param ... Passed to `scale_fill_viridis_c` (or, with a zero colour,
#'   `scale_fill_gradientn`).
#' @examples
#' name <- "Biomass\n(Mg/ha)"
#' limits <- c(0, 100)
#' option <- "viridis"
#' zero_color <- "grey85"
#' colorscale_biomass(name = name, limits = limits, option = option,
#'                    zero_color = zero_color)
#' @export
colorscale_biomass <- function(name = "Biomass\n(Mg/ha)",
                               limits = NULL,
                               option = "viridis",
                               zero_color = "grey85",
                               ...) {
  use_zero_color <- !is.null(zero_color) && length(limits) == 2 &&
    limits[1] == 0 && limits[2] > 0

  if (!use_zero_color) {
    return(ggplot2::scale_fill_viridis_c(
      name = name,
      limits = limits,
      na.value = NA,
      option = option,
      oob = scales::oob_squish,
      ...
    ))
  }

  # zero_color at exactly 0, then the viridis palette from just above 0
  # (as in colorscale_cover())
  n_colors <- 256
  colors <- c(zero_color, viridis::viridis(n_colors, option = option))
  values <- scales::rescale(
    c(0, seq(1e-4, limits[2], length.out = n_colors)),
    to = c(0, 1)
  )

  ggplot2::scale_fill_gradientn(
    name = name,
    limits = limits,
    colors = colors,
    values = values,
    na.value = NA,
    oob = scales::oob_squish,
    ...
  )
}


#' Diverging color scale for residual/difference maps
#' @param name Legend title.
#' @param limits Symmetric limits (e.g., c(-50, 50)).
#' @param midpoint Midpoint of the diverging scale.
#' @param ... Passed to `scale_fill_gradient2`.
#' @export
colorscale_diverging <- function(name = "Difference",
                                 limits = NULL,
                                 midpoint = 0,
                                 ...) {
  ggplot2::scale_fill_gradient2(
    name = name,
    low = "darkblue",
    mid = "grey85",
    high = "darkred", 
    midpoint = midpoint,
    limits = limits,
    na.value = NA,
    oob = scales::oob_squish,
    ...
  )
}


#' Continuous color scale for cover (0-1 or 0-100%),
#' with 0s showing up gray.
#' @param name Legend title.
#' @param limits Numeric limits.
#' @param pal_end Numeric in (0, 1]; where mako is cut at its light end.
#'   Values below 1 keep low cover visible against a white background.
#' @export
colorscale_cover <- function(name = "Cover",
                             limits = c(0, 1),
                             zero_color = "grey85", 
                             pal_end = 1,
                             ...) {
  n_colors <- 256
  mako_cols <- viridis::viridis(n_colors, option = "mako", direction = -1,
                                end = pal_end)
  
  # gray at exactly 0, then mako from epsilon onward
  colors <- c(zero_color, mako_cols)
  values <- scales::rescale(
    c(0, seq(1e-4, limits[2], length.out = n_colors)),
    to = c(0, 1)
  )
  
  ggplot2::scale_fill_gradientn(
    name = name,
    limits = limits,
    colors = colors,
    values = values,
    na.value = NA,
    oob = scales::oob_squish,
    ...
  )
}

#' Overlaid density panel for climate scenarios
#'
#' Builds a single small density plot overlaying the values of several
#' single-layer rasters (e.g. current + two future scenarios, or two
#' difference rasters). Intended for the empty cell of a multi-map figure.
#'
#' @param rast_list Named list of single-layer SpatRasters. List names are
#'   used as the legend labels and mapped to `colors`.
#' @param colors Named character vector mapping each `rast_list` name to a
#'   color. Names must match `names(rast_list)`.
#' @param xlim Numeric length-2; x-limits for the density plot. If NULL,
#'   uses the full range of the combined values.
#' @param vline Numeric or NULL; if not NULL, draw a dashed vertical line
#'   here (e.g. 0 for difference panels).
#' @param xlab Character; x-axis label.
#'
#' @return A ggplot object.
#' @export
climate_density_panel <- function(rast_list,
                                  colors,
                                  xlim = NULL,
                                  vline = NULL,
                                  xlab = NULL) {
  stopifnot(
    is.list(rast_list),
    !is.null(names(rast_list)),
    all(names(rast_list) %in% names(colors))
  )
  
  # long data frame of values, tagged by scenario (list name)
  df <- purrr::imap_dfr(rast_list, function(r, nm) {
    tibble::tibble(value = terra::values(r, na.rm = TRUE)[, 1],
                   scenario = nm)
  })
  df$scenario <- factor(df$scenario, levels = names(rast_list))
  
  g <- ggplot2::ggplot(df, ggplot2::aes(x = .data$value, color = .data$scenario)) +
    ggplot2::geom_density(linewidth = 0.4) +
    ggplot2::scale_color_manual(values = colors, name = NULL) +
    ggplot2::coord_cartesian(xlim = xlim) +
    ggplot2::labs(x = xlab, y = "Density") +
    ggplot2::theme_classic(base_size = 8) +
    ggplot2::theme(
      legend.position = "inside",
      legend.position.inside = c(0.98, 0.98),
      legend.justification = c(1, 1),
      legend.key.size = ggplot2::unit(0.3, "lines"),
      legend.background = ggplot2::element_rect(fill = "white", color = NA),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank()
    )
  
  if (!is.null(vline)) {
    g <- g + ggplot2::geom_vline(xintercept = vline,
                                 linetype = "dashed", linewidth = 0.3)
  }
  
  g
}

# example usage
if(FALSE) {
  # quick test of plot_map_conus using load_conus_rasters output
  source("Functions/init.R")
  source_functions()
  
  obj <- load_conus_rasters()

  # single layer: herbaceous biomass
  plot_map_conus(obj$herb_bio, 
                 colorscale = colorscale_biomass(limits = c(0, 5)),
                 title = "RAP Herbaceous AGB")
  
  # single layer: one climate variable
  plot_map_conus(obj$climate[["MAT"]], 
                 title = "Mean Annual Temperature")
  
  # multi-layer: cover (auto-faceted)
  plot_map_conus(obj$cover, 
                 colorscale = colorscale_cover(),
                 title = "RAP Cover")
}


# National Climate Assessment (NCA5) regions for CONUS. The regions follow
# state boundaries, so they are built from spData::us_states.

#' NCA region of each CONUS state
#'
#' Region codes run roughly west to east and set the plotting order.
#'
#' @return Tibble with `state`, `region` and `region_code`.
#' @examples
#' nca_region_lookup()
nca_region_lookup <- function() {
  regions <- list(
    "Northwest" = c("Washington", "Oregon", "Idaho"),
    "Southwest" = c("California", "Nevada", "Utah", "Arizona", "Colorado",
                    "New Mexico"),
    "Northern Great Plains" = c("Montana", "Wyoming", "North Dakota",
                                "South Dakota", "Nebraska"),
    "Southern Great Plains" = c("Kansas", "Oklahoma", "Texas"),
    "Midwest" = c("Minnesota", "Iowa", "Missouri", "Wisconsin", "Illinois",
                  "Indiana", "Michigan", "Ohio"),
    "Northeast" = c("Maine", "New Hampshire", "Vermont", "Massachusetts",
                    "Rhode Island", "Connecticut", "New York", "New Jersey",
                    "Pennsylvania", "Delaware", "Maryland", "West Virginia",
                    "District of Columbia"),
    "Southeast" = c("Virginia", "North Carolina", "South Carolina", "Georgia",
                    "Florida", "Alabama", "Mississippi", "Tennessee",
                    "Kentucky", "Arkansas", "Louisiana")
  )
  tibble::tibble(
    state = unlist(regions, use.names = FALSE),
    region = rep(names(regions), lengths(regions)),
    region_code = rep(seq_along(regions), lengths(regions))
  )
}

#' Rasterize NCA regions onto a template grid
#'
#' A cell gets the region of the state containing its centre; coastal and
#' border cells whose centre falls outside every state are NA.
#'
#' @param template SpatRaster defining the grid.
#' @return Single-layer SpatRaster of `region_code` (see `nca_region_lookup()`).
#' @examples
#' \dontrun{
#' template <- terra::rast(xmin = -125, xmax = -66, ymin = 24, ymax = 50,
#'                         res = 0.25, crs = "EPSG:4326")
#' r <- rasterize_nca_regions(template)
#' terra::plot(r)
#' }
#' Rasterize NCA regions onto a template grid
#'
#' A cell gets the region of the state containing its centre; coastal and
#' border cells whose centre falls outside every state are NA.
#'
#' @param template SpatRaster defining the grid.
#' @return Single-layer SpatRaster of `region_code` (see `nca_region_lookup()`).
#' @examples
#' \dontrun{
#' template <- terra::rast(xmin = -125, xmax = -66, ymin = 24, ymax = 50,
#'                         res = 0.25, crs = "EPSG:4326")
#' r <- rasterize_nca_regions(template)
#' terra::plot(r)
#' }
rasterize_nca_regions <- function(template) {
  lookup <- nca_region_lookup()
  states <- spData::us_states
  # every CONUS state (plus DC) must have exactly one region
  stopifnot(setequal(states$NAME, lookup$state),
            !anyDuplicated(lookup$state))
  
  states <- states |>
    dplyr::left_join(lookup, by = c("NAME" = "state")) |>
    sf::st_transform(terra::crs(template))
  
  # MACA NetCDFs use 0-360 longitudes; shift the states to match
  if (terra::is.lonlat(template) && terra::xmin(template) > 180) {
    states <- sf::st_shift_longitude(states)
  }
  
  r <- terra::rasterize(terra::vect(states), template, field = "region_code")
  names(r) <- "region_code"
  r
}
