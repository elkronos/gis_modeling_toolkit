#' Plot a tessellation map with optional boundary, seeds, and features
#'
#' Builds a layered ggplot2 map of the cells, with optional overlays of a
#' study boundary, seed points and other features. Requires the \pkg{ggplot2}
#' package.
#'
#' Every layer is drawn in x and y: a layer whose geometries mix XY with XYZ
#' or XYM (as \code{rbind()} of an XY and an XYZ layer gives) is drawn
#' without its Z and M.  The labels are placed in x and y, also on cells
#' whose geometries carry M (XYM or XYZM).
#'
#' A row of any layer with a coordinate that is not finite or lies beyond
#' 1e150 has no location: it is left out of the map, with one warning that
#' says how many rows of which argument were not drawn.  A row the plot's
#' CRS cannot place in full is drawn as the move leaves it (empty, or
#' without the vertices it cannot place), with a warning of class
#' \code{spatialkit_rows_unplaced} that names it.
#'
#' @param tessellation_sf An sf POLYGON/MULTIPOLYGON layer. Required.
#' @param boundary Optional sf/sfc polygon outline layer.
#' @param seeds_sf Optional sf/sfc point layer of seed locations.
#' @param features_sf Optional sf/sfc layer of additional features.
#' @param fill_col Name of the COLUMN in \code{tessellation_sf} to map to fill;
#'   \code{NULL} for no fill.  A numeric column gets a continuous scale, as
#'   does a Date or POSIXct column (on a date or time axis) and a
#'   \code{units} or \code{difftime} column (drawn as numbers, with the unit
#'   in the legend title); anything else a discrete one.
#'   \code{fill_col} and \code{label_col} name
#'   columns, while \code{outline_col}, \code{features_col},
#'   \code{seeds_col} and \code{boundary_col} are colours.
#' @param palette Viridis palette, passed as `option` to
#'   `ggplot2::scale_fill_viridis_c()` or `ggplot2::scale_fill_viridis_d()`:
#'   `"viridis"` (default), `"magma"`, `"inferno"`, `"plasma"`, `"cividis"`,
#'   `"rocket"`, `"mako"` or `"turbo"`.
#' @param na_fill Fill for NA values. Default "grey90".
#' @param tile_alpha Alpha for filled polygons. Default 0.9.
#' @param outline_col,outline_size Colour and line width of the cell
#'   outlines. Defaults `"white"` and 0.2.
#' @param features_col,features_size Colour and point size of the feature
#'   overlay. Defaults `"#333333"` and 0.5.
#' @param seeds_col,seeds_size Colour and point size of the seed overlay.
#'   Defaults `"#1f77b4"` and 1.5.
#' @param boundary_col,boundary_size Colour and line width of the boundary
#'   outline. Defaults `"#111111"` and 0.6.
#' @param labels Logical; draw per-cell labels. Default FALSE.  A cell is
#'   labelled when its label is not NA and it has a location; when no cell
#'   has both, the labels are skipped with a log line.
#' @param label_col Name of the COLUMN holding the label text.  Default
#'   \code{NULL}: the first of \code{"poly_id"}, \code{"polygon_id"},
#'   \code{"id"}, \code{"cell_id"} and \code{"grid_id"} the layer has, the
#'   order in which \code{\link{assign_features_to_polygons}()} reads a
#'   polygon layer's IDs, so the cells of \code{\link{build_tessellation}()}
#'   and the output of \code{\link{summarize_by_cell}()} are labelled
#'   without naming one, by the ID the summary is keyed on.  A \code{units} or \code{difftime} column
#'   is drawn formatted, with its unit.
#' @param label_size Label text size. Default 2.7.
#' @param legend Logical; show fill legend. Default TRUE.
#' @param legend_title Optional legend title.
#' @param theme A ggplot2 theme. Default \code{NULL}, which uses
#'   \code{ggplot2::theme_void()}.
#' @param target_crs Optional CRS for plotting. When `NULL` (the default) the
#'   tessellation's own CRS is used, or (if the tessellation has none) a
#'   CRS borrowed from the first overlay that carries one, so a CRS-less grid
#'   drawn with located features still lines up. Any layer that arrives without
#'   a CRS is brought into the plot's CRS instead of being dropped: reprojected
#'   when its coordinates look like longitude/latitude, otherwise stamped with a
#'   warning, since a stamp assumes the coordinates were already in that CRS.
#'   A plot CRS in longitude and latitude is not stamped on coordinates that
#'   cannot be in it (an x outside -180 to 360, or a y beyond 90 north or
#'   south): the call stops and asks for the layer's CRS or a projected
#'   \code{target_crs}.
#' @param title,subtitle,caption Plot annotations.
#' @param xlim,ylim Optional numeric vectors of length 2 for coordinate limits
#'   (in the plot CRS). Default NULL (auto).
#' @param expand Logical; expand plot area slightly beyond data limits.
#'   Default TRUE.
#' @return A ggplot2 object.
#' @family cell building
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   library(sf)
#'   set.seed(1)
#'   n <- 60
#'   pts <- st_as_sf(
#'     data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000),
#'                z = rnorm(n)),
#'     coords = c("x", "y"), crs = 32632
#'   )
#'   # Cells from the points, the response aggregated onto them, and the map
#'   # shaded by the cell mean rather than by an arbitrary ID.  Each cell
#'   # holds one point, so there is nothing to pool: estimate = "mean".
#'   tess  <- build_tessellation(pts, method = "voronoi", quiet = TRUE)
#'   asg   <- assign_features_to_polygons(pts, tess$cells,
#'                                        polygon_id_col = "cell_id")
#'   cells <- summarize_by_cell(asg, response_var = "z", id_col = "cell_id",
#'                              cells_sf = tess$cells, estimate = "mean")
#'   plot_tessellation_map(cells, features_sf = pts, fill_col = "resp_mean_z",
#'                         legend_title = "mean z")
#' }
#' @export
plot_tessellation_map <- function(tessellation_sf,
                                  boundary = NULL,
                                  seeds_sf = NULL,
                                  features_sf = NULL,
                                  fill_col = NULL,
                                  palette = "viridis",
                                  na_fill = "grey90",
                                  tile_alpha = 0.9,
                                  outline_col = "white",
                                  outline_size = 0.2,
                                  features_col = "#333333",
                                  features_size = 0.5,
                                  seeds_col = "#1f77b4",
                                  seeds_size = 1.5,
                                  boundary_col = "#111111",
                                  boundary_size = 0.6,
                                  labels = FALSE,
                                  label_col = NULL,
                                  label_size = 2.7,
                                  legend = TRUE,
                                  legend_title = NULL,
                                  theme = NULL,
                                  target_crs = NULL,
                                  title = NULL,
                                  subtitle = NULL,
                                  caption = NULL,
                                  xlim = NULL,
                                  ylim = NULL,
                                  expand = TRUE) {

  # --- validation ---
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("plot_tessellation_map() requires package 'ggplot2'. Install it with install.packages('ggplot2').", call. = FALSE)
  # Resolved here, not in the formals: a Suggests package must not appear in an
  # exported function's default arguments.  Lazy evaluation happens to make
  # that safe today only because the guard above fires first -- a property that
  # breaks the moment anyone reorders this block.
  if (is.null(theme)) theme <- ggplot2::theme_void()
  if (missing(tessellation_sf) || is.null(tessellation_sf))
    stop("plot_tessellation_map(): 'tessellation_sf' is required.")
  .assert_sf(tessellation_sf, c("POLYGON", "MULTIPOLYGON"), "tessellation_sf")

  .check_lim <- function(v, nm) {
    if (is.null(v)) return(invisible(NULL))
    if (!is.numeric(v) || length(v) != 2L || any(!is.finite(v)))
      stop(sprintf(paste0("plot_tessellation_map(): '%s' must be a numeric ",
                          "vector of length 2 with finite values."), nm),
           call. = FALSE)
    invisible(NULL)
  }
  .check_lim(xlim, "xlim")
  .check_lim(ylim, "ylim")
  # A vector reached `&&` and if() below and failed with R's bare
  # "'length = 2' in coercion to 'logical(1)'".
  .check_col <- function(v, nm) {
    if (is.null(v)) return(invisible(NULL))
    if (!is.character(v) || length(v) != 1L || is.na(v))
      stop(sprintf("plot_tessellation_map(): `%s` must be a single column name.",
                   nm), call. = FALSE)
    invisible(NULL)
  }
  .check_col(fill_col, "fill_col")
  .check_col(label_col, "label_col")

  # --- pick plot CRS ---
  plot_crs <- if (!is.null(target_crs)) sf::st_crs(target_crs) else sf::st_crs(tessellation_sf)
  if (is.na(plot_crs)) {
    # A CRS-less tessellation does not mean the plot has no CRS: an overlay may
    # carry one, and coord_sf() then tries to transform the CRS-less layers
    # into it and aborts inside ggplot_build() at print time.  Borrow the first
    # CRS on offer so every layer can be brought into one space; only when NO
    # layer has one is the plot genuinely CRS-less.
    for (lyr in list(boundary, seeds_sf, features_sf)) {
      if (is.null(lyr)) next
      cr <- tryCatch(sf::st_crs(lyr), error = function(e) sf::NA_crs_)
      if (!is.na(cr)) { plot_crs <- cr; break }
    }
  }
  if (is.na(plot_crs))
    .log_warn("plot_tessellation_map(): no layer carries a CRS; drawing layers as-is.")

  # --- coerce, leave out rows without a location, transform ---
  as_layer <- function(x) {
    if (is.null(x)) return(NULL)
    if (inherits(x, "sfc")) x <- sf::st_as_sf(x)
    if (!inherits(x, c("sf", "sfc")))
      stop("plot_tessellation_map(): all layers must be sf/sfc when provided.")
    x
  }
  # Where `label_col` is not given, the labels are one of these ID columns.
  id_candidates <- c("poly_id", "polygon_id", "id", "cell_id", "grid_id")
  tessellation_sf <- .int64_ids(.int64_to_double(tessellation_sf, fill_col),
                                c(label_col, id_candidates))
  # A row with a coordinate that is not finite or lies beyond 1e150
  # (.unlocated_features()) has no location, and is left out of its layer,
  # read as given before any move and left out after it, with one warning
  # for the call.  (The move, the lon/lat test and the count of rows a move
  # cannot place skip such a row already.)  Drawn,
  # a vertex at Inf gave the map an infinite x range in silence, and one at
  # 1e200 a map 1e200 wide where the other cells shrank to a point, with
  # ggplot2's bare "Position guide is perpendicular to the intended axis";
  # a move into another CRS emptied the same row, so the map depended on
  # whether one happened.
  lay <- .plot_drop_unlocated(
    list(tessellation_sf = as_layer(tessellation_sf), boundary = as_layer(boundary),
         seeds_sf = as_layer(seeds_sf), features_sf = as_layer(features_sf)),
    caller = "plot_tessellation_map")

  maybe_transform <- function(x, what) {
    if (is.null(x)) return(NULL)
    # A layer that mixes XY and XYZ (or XYM) geometries is drawn in x and y:
    # sf reads a layer in the dimension of its first geometry, so its move
    # into the plot's CRS stopped with "OGR error" (an XYZ first row) or drew
    # an XYZ ring among XY rows far from its place, and GEOS stopped on the
    # labels' points.  The plot returns no geometry, so nothing is said.
    # Points in an sfc_GEOMETRY column are drawn as the same points in
    # sfc_POINT, or sfc_MULTIPOINT (.typed_points()): on the column
    # sf::st_cast() returns, the move into the plot's CRS, here or in
    # coord_sf() when the plot was built, stopped with "Not compatible with
    # STRSXP".
    x <- .xy_if_mixed(.typed_points(x))
    if (is.na(plot_crs)) return(x)
    x_crs <- sf::st_crs(x)
    # A CRS-less layer is brought into the plot's CRS (.transform_or_stamp()).
    # Returned untouched, coord_sf(crs = plot_crs) aborted inside
    # ggplot_build() -- at PRINT time, with sf's bare "cannot transform sfc
    # object with missing crs", naming no layer and no spatialkit function --
    # while this function had just logged "drawing layers as-is" as though
    # the case were supported.
    # A layer with a CRS is moved the same way:
    # a row the plot CRS cannot place in full comes back empty or without
    # the vertices it cannot place, and a warning of class
    # "spatialkit_rows_unplaced" names it.  Moved with sf::st_transform(),
    # such a row was drawn emptied or short of a vertex in silence, where
    # the same row in a layer without a CRS was reported.
    if (!is.na(x_crs) && x_crs == plot_crs) return(x)
    .transform_or_stamp(x, plot_crs, what = what, caller = "plot_tessellation_map",
                        geo_remedy = "or pass a projected `target_crs`")
  }

  off  <- attr(lay, "drop")
  tess <- .plot_keep_located(maybe_transform(lay$tessellation_sf, "tessellation_sf"),
                             off$tessellation_sf)
  bnd  <- .plot_keep_located(maybe_transform(lay$boundary, "boundary"), off$boundary)
  sds  <- .plot_keep_located(maybe_transform(lay$seeds_sf, "seeds_sf"), off$seeds_sf)
  fea  <- .plot_keep_located(maybe_transform(lay$features_sf, "features_sf"),
                             off$features_sf)

  # --- build ggplot ---
  p <- ggplot2::ggplot()

  # Fill mapping
  has_fill <- !is.null(fill_col) && fill_col %in% names(tess)
  # A mistyped fill_col used to yield an unfilled outline map with nothing to
  # say anything had gone wrong, while a mistyped label_col warned.  Match it.
  if (!is.null(fill_col) && !has_fill)
    .log_warn("plot_tessellation_map(): fill_col '%s' not found; drawing an unfilled outline map.",
              paste(as.character(fill_col), collapse = ", "))
  fill_unit <- NULL
  if (has_fill) {
    fill_vals <- tess[[fill_col]]
    # An st_area() column (class units) passed is.numeric() below and then
    # broke the viridis scale's arithmetic, and a difftime failed it and was
    # given a discrete scale -- both only when the plot was printed.  Both are
    # numbers with a unit: drawn as numbers, the unit goes in the legend.
    if (inherits(fill_vals, c("units", "difftime"))) {
      fill_unit <- tryCatch(as.character(units(fill_vals))[1L],
                            error = function(e) NULL)
      fill_vals <- as.numeric(fill_vals)
    }
    tess$`..__fill__` <- fill_vals
    p <- p + ggplot2::geom_sf(
      data = tess,
      mapping = ggplot2::aes(fill = .data[["..__fill__"]]),
      color = outline_col,
      linewidth = outline_size,
      alpha = tile_alpha
    )
  } else {
    p <- p + ggplot2::geom_sf(
      data = tess, color = outline_col, linewidth = outline_size, fill = NA
    )
  }

  # Features below boundary
  if (!is.null(fea) && nrow(fea) > 0L && !all(sf::st_is_empty(fea)))
    p <- p + ggplot2::geom_sf(data = fea, color = features_col,
                               linewidth = features_size, size = features_size)

  # Seeds
  if (!is.null(sds) && nrow(sds) > 0L && !all(sf::st_is_empty(sds)))
    p <- p + ggplot2::geom_sf(data = sds, color = seeds_col, size = seeds_size)

  # Boundary outline
  if (!is.null(bnd) && nrow(bnd) > 0L && !all(sf::st_is_empty(bnd)))
    p <- p + ggplot2::geom_sf(data = bnd, fill = NA, color = boundary_col,
                               linewidth = boundary_size)

  # Labels
  if (isTRUE(labels)) {
    # `id_candidates` holds the ID columns in the order
    # assign_features_to_polygons() reads a polygon layer's IDs, so a layer
    # that carries two of them is labelled by the one its summary was keyed
    # on: Voronoi and triangle cells carry cell_id, grids poly_id and
    # cell_id, and summarize_by_cell() output poly_id (or the `id_col` it was
    # given).
    if (is.null(label_col))
      label_col <- id_candidates[id_candidates %in% names(tess)][1L]
    if (is.na(label_col)) {
      .log_warn("plot_tessellation_map(): no ID column (%s) to label and no `label_col` given; skipping labels.",
                paste(id_candidates, collapse = ", "))
    } else if (!label_col %in% names(tess)) {
      .log_warn("plot_tessellation_map(): label_col '%s' not found; skipping labels.",
                label_col)
    } else if (nrow(tess) > 0L) {
      # A cell is labelled when it has a label and a location.  A cell with
      # an NA label, or an empty one (whose label point is empty), reached
      # geom_sf_text(), and ggplot2 dropped it at print with its bare
      # "Removed 1 row containing missing values or values outside the scale
      # range".  Such a cell has nothing to show: it is left out here.
      lab <- tess[[label_col]]
      has_lab <- !is.na(lab)
      centers <- NULL
      if (any(has_lab)) {
        # GEOS does not read M, and stopped on cells that carry it; the
        # label points are this function's own and are taken in x and y.
        # Cells in longitude and latitude written across longitude 180 get
        # a point on them (.surface_points()): GEOS read them the long way
        # round the globe, and their labels were drawn on the far side of
        # the map.  sf's own warnings about the label points (a latitude
        # beyond 90, for one) are not passed on, as before: the points only
        # place the labels.
        centers <- .xy_if_mixed_or_m(if (all(has_lab)) tess else tess[has_lab, ])
        centers <- sf::st_set_geometry(
          centers, suppressWarnings(.surface_points(sf::st_geometry(centers)))$points)
        # An st_area() label column (class units) failed at print with
        # "units package is not attached", as a units fill column once did;
        # drawn as text, a units or difftime value keeps its unit.
        lab <- lab[has_lab]
        if (inherits(lab, c("units", "difftime"))) lab <- format(lab, trim = TRUE)
        centers$`..__lab__` <- lab
        no_point <- sf::st_is_empty(centers)
        if (any(no_point)) centers <- centers[!no_point, ]
      }
      if (is.null(centers) || nrow(centers) == 0L) {
        .log_warn("plot_tessellation_map(): no cell has both a label in '%s' and a location; skipping labels.",
                  label_col)
      } else {
        # The label points are computed above; geom_sf_text()'s default
        # fun.geometry ran st_point_on_surface() on them again at print,
        # which warned on every lon/lat layer.
        p <- p + ggplot2::geom_sf_text(
          data = centers, ggplot2::aes(label = .data[["..__lab__"]]), size = label_size,
          fun.geometry = sf::st_geometry
        )
      }
    }
  }

  # Fill scale
  if (has_fill) {
    lab <- legend_title %||%
      if (length(fill_unit) == 1L && !is.na(fill_unit) && nzchar(fill_unit))
        sprintf("%s [%s]", fill_col, fill_unit) else fill_col
    # A Date or POSIXct column is continuous but not numeric, so it used to get
    # the discrete scale and fail at print with "Continuous value supplied to
    # a discrete scale".  It needs the continuous scale on a date or time axis.
    fill_trans <- if (inherits(tess$`..__fill__`, "Date")) "date"
      else if (inherits(tess$`..__fill__`, "POSIXct")) "time" else NULL
    is_cont <- is.numeric(tess$`..__fill__`) || !is.null(fill_trans)
    if (is_cont) {
      sc_args <- list(option = palette, na.value = na_fill, name = lab,
                      guide = if (legend) "colourbar" else "none")
      # ggplot2 3.5.0 renamed continuous_scale()'s `trans` to `transform` and
      # deprecates the old name.
      if (!is.null(fill_trans))
        sc_args[[if ("transform" %in% names(formals(ggplot2::continuous_scale)))
          "transform" else "trans"]] <- fill_trans
      p <- p + do.call(ggplot2::scale_fill_viridis_c, sc_args)
    } else {
      p <- p + ggplot2::scale_fill_viridis_d(
        option = palette, na.value = na_fill, name = lab,
        guide = if (legend) "legend" else "none", drop = FALSE
      )
    }
  }

  # Coord, theme, labs
  coord_args <- list(expand = expand)
  if (!is.na(plot_crs)) coord_args$crs <- plot_crs
  if (!is.null(xlim))   coord_args$xlim <- xlim
  if (!is.null(ylim))   coord_args$ylim <- ylim

  p <- p +
    do.call(ggplot2::coord_sf, coord_args) +
    theme +
    ggplot2::labs(title = title, subtitle = subtitle, caption = caption)

  p
}


#' Leave out the rows of a map's layers that have no location
#'
#' A row whose geometry has a coordinate that is not finite or lies beyond
#' \code{.POOL_XY_MAX} (\code{.unlocated_features()}) has no location, and
#' a map that draws it runs to that coordinate: an infinite range, or one
#' 1e200 wide where every other row shrinks to a point.  Each layer is read
#' as given, before any move into the plot's CRS, and
#' \code{.plot_keep_located()} leaves the rows out after the move, so a
#' warning about a row the move cannot place counts the rows of the
#' caller's layer.  The move (\code{.transform_keep_unlocated()}), the
#' lon/lat test and \code{.rows_unplaced()} skip such rows already.  One
#' warning for the call says how many rows of which argument are not drawn.
#'
#' @param layers A named list of sf or sfc layers (or NULL), named by the
#'   argument each came from.
#' @param caller The function called, for the warning.
#' @param also A named list of logical vectors: rows of that layer to leave
#'   out too (\code{plot_folds()}'s points that \code{make_folds()} left
#'   out of every fold as without a location).
#' @param what The words that say what a row without a location is.
#' @return \code{layers} as given, with an attribute \code{"drop"}: a named
#'   list of logical vectors, the rows to leave out of each layer after the
#'   move.
#' @keywords internal
#' @noRd
.plot_drop_unlocated <- function(layers, caller, also = list(),
                                 what = "a coordinate that is not finite or lies beyond 1e150") {
  n <- integer(0)
  drop <- list()
  for (nm in names(layers)) {
    x <- layers[[nm]]
    if (!inherits(x, c("sf", "sfc")) || !length(sf::st_geometry(x))) next
    off <- .unlocated_features(sf::st_geometry(x))
    if (!is.null(also[[nm]])) off <- off | also[[nm]]
    if (!any(off)) next
    drop[[nm]] <- off
    n[nm] <- sum(off)
  }
  if (length(n)) {
    parts <- sprintf("%d row(s) of `%s`", n, names(n))
    if (length(parts) > 1L)
      parts <- paste(paste(parts[-length(parts)], collapse = ", "), "and", parts[length(parts)])
    .warn_and_log("%s(): not drawing %s without a location (%s).", caller, parts, what)
  }
  attr(layers, "drop") <- drop
  layers
}

#' The rows of a layer that .plot_drop_unlocated() did not mark
#'
#' @param x An sf or sfc layer, row for row the one marked, or NULL.
#' @param off Its rows to leave out, or NULL for none.
#' @return \code{x} without those rows.
#' @keywords internal
#' @noRd
.plot_keep_located <- function(x, off) {
  if (is.null(x) || is.null(off) || !any(off)) return(x)
  if (inherits(x, "sf")) x[!off, , drop = FALSE] else x[!off]
}
