#' Prepare an sf layer for model fitting
#'
#' Reduces the layer to 2-D points in a projected CRS and drops the rows a
#' model cannot use: rows with a missing or non-finite value in the response
#' or a predictor, and rows without a location.  Every fitter and every
#' \code{cv_*()} function prepares its data here.
#'
#' @details
#' Non-POINT geometries (MULTIPOINT included) are reduced to representative
#' points by \code{\link{coerce_to_points}()}, so that coordinates line up
#' one row per observation.  Any Z or M coordinate (POINT Z from a GPS, a
#' GeoPackage or KML) is dropped, because every backend works in 2-D
#' distance.
#'
#' A row has no location when its geometry is empty, a coordinate is not
#' finite or lies beyond 1e150, or, in a geographic CRS, a vertex lies at a
#' latitude beyond 90 degrees (see \link{spatialkit-geometry}, "Rows without
#' a location").  The 1e150 bound is read on the coordinates as given and
#' again after the projection, because a move between CRSs can bring a
#' coordinate beyond it back finite, and that point is not a place the
#' caller gave.
#'
#' The CRS is projected whenever one can be established
#' (\code{\link{ensure_projected}()}).  A layer without a CRS is read by the
#' lon/lat test of \link{spatialkit-geometry} ("Layers without a CRS"):
#' coordinates the test takes for degrees are read as EPSG:4326 and
#' projected, with a warning, and others are passed through as they are.
#' A small planar survey inside the lon/lat envelope is read as degrees, so
#' set the CRS on \code{data_sf} if the data are planar.
#'
#' A response or predictor of class \code{integer64} (bit64; \pkg{arrow},
#' database drivers and \code{data.table::fread()} return it) comes back as
#' double, here and in every function that reads such a column, whether or not
#' bit64 is loaded.  Its \code{NA} stays \code{NA}, and a value beyond
#' \eqn{2^{53}} is rounded to the nearest double.
#' The other columns, row IDs among them, are read the same way where the
#' class would be lost: a whole number a double cannot hold exactly is then
#' returned as text.
#'
#' The response may not appear in \code{predictor_vars}.  Using it as its own
#' predictor is leakage no backend catches (an out-of-bag \eqn{R^2} near 1 in
#' the random forest, a silently reduced design matrix in GWR, duplicated
#' rows and a phantom \code{<none>} entry in the GWR selection table), so it
#' is refused here.
#'
#' Column names must be syntactically valid R names
#' (\code{make.names(x) == x}).  Every backend builds a model formula from
#' these names, and a name R parses as an expression would fit another model
#' than the one requested while the fit still recorded the name you asked
#' for: \code{"B5-B4"} is \code{B5 - B4}, and \code{"log(a)"} is a function
#' call.  Rename the column (for example with \code{make.names()}) before
#' fitting.
#'
#' The \code{"dropped"} record describes the rows this call returned and
#' does not survive subsetting: \code{clean[i, ]}, like
#' \code{dplyr::filter()}, \code{slice()} or \code{arrange()} of it, is a
#' plain layer with no \code{"dropped"} attribute, and a fit given such a
#' subset with \code{.already_prepped = TRUE} reports \code{n_dropped = 0}
#' even when the parent layer dropped rows.  \code{sf::st_drop_geometry()}
#' keeps the record, since the rows are the same; see
#' \code{\link{[.spatialkit_rows}} for what binding such data frames does.
#'
#' @param data_sf An sf object.  Rows without a location are dropped (see
#'   Details).
#' @param response_var Name of the response column.
#' @param predictor_vars Predictor column names.  May be \code{character(0)}
#'   for an intercept-only model (\code{fit_bayesian_spatial_model()} supports
#'   one; the GWR and random-forest backends do not and reject it themselves).
#' @param boundary Optional sf/sfc whose CRS the data are projected to.  It
#'   is not a clip: rows that fall outside it are kept.  Subset
#'   \code{data_sf} yourself (for example with \code{sf::st_filter()}) to
#'   restrict the rows.  One that mixes XY and XYZ (or XYM) geometries is
#'   read in x and y.
#' @param pointize How non-point geometries become points, passed to
#'   \code{\link{coerce_to_points}()} as its \code{mode}: \code{"auto"}
#'   (default), \code{"centroid"}, \code{"point_on_surface"},
#'   \code{"surface"} (an alias for \code{"point_on_surface"}),
#'   \code{"line_midpoint"} or \code{"bbox_center"}.  Its errors, such as the
#'   one of class \code{spatialkit_features_degenerate} for a polygon s2
#'   cannot take a centroid of, are raised in this function's name and give
#'   the rows of \code{data_sf}.
#' @param require_response Logical; if \code{FALSE} the response column is
#'   not required to be present (useful for out-of-sample prediction where
#'   the response is unknown).  Default \code{TRUE}.
#' @return An sf object with 2-D (XY) POINT geometry, without the rows that
#'   were dropped.  The attribute \code{"dropped"} records what was removed
#'   and two marks on the rows that were kept, in a list with these fields:
#'   \describe{
#'     \item{\code{n}}{Rows dropped.  Every fit stores it as
#'       \code{$info$n_dropped}.}
#'     \item{\code{n_geometry}}{How many of them were dropped for having no
#'       location.}
#'     \item{\code{which}}{Their positions in \code{data_sf}.}
#'     \item{\code{row_id}}{Their \code{..row_id} values when the layer
#'       carries that column, else \code{NULL}.}
#'     \item{\code{reason}}{One per dropped row: \code{"geometry"},
#'       \code{"missing"} or \code{"non_finite"}, in that order of
#'       precedence when several apply.}
#'     \item{\code{by_column}}{For each modelling column, and for
#'       \code{"(geometry)"}, how many of the dropped rows it is missing or
#'       non-finite in; a row can count under several.}
#'     \item{\code{response_std_diff}}{The mean response of the dropped rows
#'       minus that of the kept rows, in standard deviations of the response
#'       over both; \code{NA} when the response is not numeric, is itself
#'       missing in every dropped row, or takes one value up to the rounding
#'       of its values.}
#'     \item{\code{n_rows}}{The number of rows returned, which the record was
#'       made for.}
#'     \item{\code{constant_predictors}}{The predictors that take one value
#'       in every returned row (\code{character(0)} when none does).}
#'     \item{\code{n_duplicate_locations}}{The returned rows whose
#'       coordinates repeat those of an earlier row.}
#'   }
#' @section Warnings:
#' When preparing data for a fit (\code{require_response = TRUE}) three
#' conditions are raised as R warnings, each with a class so it can be caught
#' by name with \code{tryCatch()} or \code{withCallingHandlers()}:
#' \describe{
#'   \item{\code{spatialkit_rows_dropped}}{Rows were dropped.  The message
#'     gives the number and share of rows, the count by reason and by
#'     column, and, for a numeric response, how far the mean response of
#'     the dropped rows sits from that of the kept rows.  A fit on the rows
#'     that remain describes those rows only; when the difference is large
#'     the rows are not missing at random and the fit is biased towards the
#'     complete ones.}
#'   \item{\code{spatialkit_response_imprecise}}{The response lies so far
#'     from zero that doubles there are spaced more than a millionth of its
#'     standard deviation apart (a standard deviation of 1 at about 1e10,
#'     \eqn{2^{33}}, or beyond).  Its values are rounded to that spacing,
#'     and so is every mean and prediction computed at that size: the fit, its
#'     scores and
#'     any choice made on them read that rounding.  The rows are kept;
#'     subtract a constant from the response first.}
#'   \item{\code{spatialkit_constant_predictor}}{A predictor takes a single
#'     value in every row that remains.  Its coefficient cannot be told from
#'     the intercept: a GWR window is rank-deficient, a Bayesian slope is
#'     its prior, and a forest ignores it.  The predictor is kept; drop it
#'     from \code{predictor_vars}.}
#' }
#' The fitters and the \code{cv_*()} functions pass these warnings on.
#' \code{\link{compare_models_cv}()},
#' \code{\link{cv_block_size_sweep}()} and
#' \code{\link{select_features_forward}()} run several cross-validations
#' of one layer, each of which prepares it, and raise
#' \code{spatialkit_rows_dropped} and \code{spatialkit_constant_predictor}
#' once per distinct text for the run and
#' \code{spatialkit_response_imprecise} once per response column;
#' \code{\link{cv_spatial}()} raises the last once as well when its
#' \code{fit_fn} prepares each fold's rows again.
#'
#' With \code{require_response = FALSE} (how every \code{predict()} method
#' prepares \code{newdata}) none is raised: the dropped rows are written
#' to the log and to the record, and the prediction for each comes back
#' \code{NA}, so nothing is lost without a trace.  Repeated locations are
#' legitimate (repeat visits to one site) and are counted in the record and
#' the log, never warned about.
#' @family data preparation
#' @examples
#' library(sf)
#' dat <- st_as_sf(
#'   data.frame(x = 1:5, y = 5:1,
#'              resp = c(1, 2, NA, 4, 5),
#'              pred = c(1, 2, 3, 4, Inf)),
#'   coords = c("x", "y"), crs = 32632
#' )
#' # Drops rows 3 (NA) and 5 (Inf), and warns that it did, with the counts.
#' clean <- suppressWarnings(prep_model_data(dat, "resp", "pred"))
#' attr(clean, "dropped")
#' @export
prep_model_data <- function(data_sf, response_var, predictor_vars,
                            boundary = NULL,
                            pointize = c("auto", "surface", "point_on_surface",
                                         "centroid", "line_midpoint",
                                         "bbox_center"),
                            require_response = TRUE) {
  # call. = FALSE on every one of these, as elsewhere in the package: these are
  # argument-validation messages, and the call frame R would otherwise append
  # is an internal one the user did not write (prep_model_data() is reached
  # through fit_gwr_model(), the CV internals and every predict() method), so
  # printing it buries the message that names the actual problem.
  if (!inherits(data_sf, "sf"))
    stop("prep_model_data(): 'data_sf' must be an sf object.", call. = FALSE)
  pointize <- match.arg(pointize)
  if (!is.character(response_var) || length(response_var) != 1L)
    stop("prep_model_data(): 'response_var' must be a single column name.",
         call. = FALSE)
  # character(0) is allowed: an intercept-only spatial GP is a legitimate
  # model (see fit_bayesian_spatial_model()).  Backends that genuinely need a
  # predictor reject an empty set themselves, where the message can say why.
  if (!is.character(predictor_vars))
    stop("prep_model_data(): 'predictor_vars' must be a character vector.",
         call. = FALSE)

  # Every backend turns these names into a model formula -- reformulate() for
  # GWR, the model-selection sweep and the random forest's display formula,
  # sprintf() + as.formula() for the brms term.  R parses the result, so a
  # name that is not a syntactic name is not a name at all: "B5-B4" becomes
  # B5 - B4 (a DIFFERENT model, silently, with $predictor_vars still reporting
  # "B5-B4"), "log(a)" becomes a function call, and "band 4" dies inside
  # str2lang() with a parser error that names no column.  Backticking is not a
  # fix here: the sp coercion GWmodel needs runs the names through
  # make.names() anyway, so the formula and the data would disagree.  Refuse
  # early, name the columns, and say what to do about it.
  bad_nm <- setdiff(
    unique(c(if (require_response) response_var, predictor_vars)),
    make.names(unique(c(if (require_response) response_var, predictor_vars)))
  )
  if (length(bad_nm))
    stop("prep_model_data(): column name(s) ",
         paste(sprintf("'%s'", bad_nm), collapse = ", "),
         " are not syntactically valid R names, and every model backend builds",
         " a formula from them. Rename the column(s) -- e.g. names(x) <-",
         " make.names(names(x)) -- before fitting.", call. = FALSE)

  # The response among its own predictors is leakage in the random forest
  # (OOB R2 near 1, response top of the importance table), a silently reduced
  # model in GWR (model.matrix drops the duplicated column) and duplicated
  # rows plus a phantom "<none>" entry in the GWR selection table.  None of
  # the backends catches it, so catch it here.
  if (require_response && response_var %in% predictor_vars)
    stop("prep_model_data(): response '", response_var, "' is also listed in",
         " 'predictor_vars'. A model cannot use its own response as a",
         " predictor.", call. = FALSE)

  req_cols <- if (require_response) c(response_var, predictor_vars) else predictor_vars
  miss <- setdiff(req_cols, names(data_sf))
  if (length(miss))
    stop("prep_model_data(): missing required column(s): ",
         paste(miss, collapse = ", "), call. = FALSE)
  # The other columns are read as IDs are: the rows are subset here and in
  # every cross-validation, and a `fit_fn` can use such a column.
  data_sf <- .int64_ids(.int64_to_double(data_sf, req_cols))
  # setdiff(names(x), "y") names the geometry column too, and a column that
  # holds a list is no variable; both stopped below with base R's message.
  geom_col <- attr(data_sf, "sf_column")
  if (geom_col %in% req_cols)
    stop("prep_model_data(): '", geom_col, "' is the geometry column of the ",
         "layer, not a variable. Leave it out of 'predictor_vars'; ",
         "names(sf::st_drop_geometry(data_sf)) gives the variables.", call. = FALSE)
  is_lst <- vapply(req_cols, function(v)
    is.list(data_sf[[v]]) && !is.data.frame(data_sf[[v]]), logical(1))
  if (any(is_lst))
    stop("prep_model_data(): column(s) that hold a list cannot be modelled: ",
         paste(req_cols[is_lst], collapse = ", "),
         if (any(vapply(req_cols, function(v) inherits(data_sf[[v]], "POSIXlt"),
                        logical(1))))
           ". A POSIXlt is one: convert it with as.POSIXct()." else "",
         call. = FALSE)

  # is.numeric() is TRUE for a 'units' column (sf::st_area() returns one), and
  # arithmetic between it and bare predictions stopped each fit, or its
  # metrics, with "both operands of the expression should be "units" objects".
  if (require_response && inherits(data_sf[[response_var]], "units"))
    stop("prep_model_data(): response '", response_var, "' is a 'units' column (in [",
         as.character(units(data_sf[[response_var]])), "]), which the models do not ",
         "take. Convert it to plain numbers with as.numeric().", call. = FALSE)

  # Coerce unless every geometry is already a plain POINT.  MULTIPOINT must
  # be coerced too: a multi-vertex MULTIPOINT survives st_coordinates() with
  # one row per *vertex*, misaligning coordinates with data rows downstream
  # (fit_bayesian_spatial_model()'s cbind, GWmodel's Spatial coercion).
  # coerce_to_points() maps MULTIPOINT to its centroid, so single-vertex
  # MULTIPOINTs (common in shapefiles) are unchanged in practice.
  # A layer that mixes XY and XYZ (or XYM) geometries is read in x and y
  # (.xy_if_mixed()), before the coerce and again after it: the point on the
  # surface of a POLYGON Z is XY beside the POINT Z rows kept.  So is one
  # whose geometries carry M, which GEOS refuses in the coerce
  # (.xy_if_mixed_or_m()); .drop_zm() below drops Z and M from the points
  # in any case.
  # When s2 refuses a polygon of `data_sf` that coerce_to_points() cannot
  # take a centroid of, its error is raised again in this function's words
  # (.pointize_refused()).
  # A feature with a vertex that is not finite or lies beyond .POOL_XY_MAX
  # has no location (.unlocated_features()), so it is emptied before the
  # coerce and comes back as an empty point, dropped below with the
  # geometry count.  So is a row of a layer in a geographic CRS with a vertex
  # at a latitude beyond 90 degrees (lat = TRUE), points included: a polygon
  # with such a vertex was kept, with sf's bare "bounding box has
  # potentially an invalid value range for longlat data" or, under
  # pointize = "bbox_center", at a box centre half way to the vertex, with
  # nothing said.
  # Points held in a column of the general class sfc_GEOMETRY are read in
  # sfc_POINT (.typed_points()): sf::st_coordinates() below refuses that
  # class.
  data_sf <- .typed_points(data_sf)
  ll_given <- .is_longlat(data_sf)
  if (!all(sf::st_geometry_type(data_sf, by_geometry = TRUE) == "POINT")) {
    data_sf <- .xy_if_mixed(tryCatch(
      .points_for_xy(.empty_unlocated(.xy_if_mixed_or_m(data_sf), lat = TRUE), pointize),
      spatialkit_features_degenerate = function(e)
        .pointize_refused(e, "prep_model_data", pointize)))
  }

  # Drop any Z or M coordinate.  Every backend works in 2-D map distance, but
  # POINT Z is ordinary input (GPS and GeoPackage elevations, KML's altitude,
  # PointZ shapefiles) and the sf -> sp coercion GWmodel needs keeps the third
  # column.  GWmodel then refused the data ("Please input correct coordinates
  # of data points"), fitted on 3-D distances above 2500 rows, and in
  # predict() on POINT Z newdata reshaped XYZ with matrix(, ncol = 2) into the
  # wrong prediction locations, with no error.  make_folds(),
  # estimate_sac_range() and the fold-separation check already drop ZM.
  data_sf <- .drop_zm(data_sf)

  # A point with a coordinate that is not finite or lies beyond .POOL_XY_MAX
  # has no location, and the bound is read here, on the coordinates as
  # given, before the projection: a move between CRSs can bring such a
  # coordinate back finite (a northing of 1e200 in EPSG:32616 lands at a
  # finite point in EPSG:32617), and the fits, the block-size sweep and the
  # prediction grid then read a place the caller never gave.  Those rows are
  # emptied, so they take no part in the projection and are dropped below
  # with the rows whose geometry is empty: the layer is read as it is read
  # with those rows empty.  A point of a layer in a geographic CRS at a
  # latitude beyond 90 degrees is emptied too (lat = TRUE): the move gave it
  # ensure_projected()'s warning that it cannot place the row, beside the
  # drop line below.
  data_sf <- .empty_unlocated(data_sf, lat = TRUE)

  given <- data_sf
  if (!is.null(boundary)) {
    bnd <- if (inherits(boundary, "sfc")) sf::st_as_sf(boundary) else boundary
    if (!inherits(bnd, "sf"))
      stop("prep_model_data(): 'boundary' must be sf/sfc when supplied.",
           call. = FALSE)
    # Only its CRS is taken, so a boundary that mixes XY and XYZ (or XYM)
    # geometries is read in x and y before it is projected, with no warning
    # about a copy that is not returned.
    bnd <- ensure_projected(.beside_planar(.xy_if_mixed(bnd), data_sf))
    data_sf <- ensure_projected(data_sf, .crs_or_null(bnd))
  } else {
    data_sf <- ensure_projected(data_sf)
  }

  # For cleaning, only check columns that are actually present and relevant.
  # When require_response = FALSE (prediction mode), exclude the response

  # variable entirely so that NAs in the response column of reused datasets
  # do not silently drop valid prediction rows.
  check_vars <- if (require_response) c(response_var, predictor_vars) else predictor_vars
  clean_cols <- intersect(check_vars, names(data_sf))
  df <- sf::st_drop_geometry(data_sf)[, clean_cols, drop = FALSE]
  ok_cc <- stats::complete.cases(df)
  num_mask <- vapply(df, is.numeric, logical(1))
  ok_fin <- if (any(num_mask)) {
    apply(as.matrix(df[, num_mask, drop = FALSE]), 1L,
          function(r) all(is.finite(r)))
  } else rep(TRUE, nrow(df))

  # The attribute columns are not the whole story: st_geometry_type() reports
  # an EMPTY POINT as "POINT", so the POINT checks above (and the one in
  # fit_bayesian_spatial_model()) pass it straight through, and nothing here
  # ever looked at the coordinates themselves.  Such a row reaches GWmodel as
  # a raw sp coercion error naming no row, ranger(include_coords = TRUE) as
  # "Missing data in columns: ..x, ..y", and -- worst -- brms at predict time,
  # where one infinite coordinate makes max(Xgp) infinite, so the GP boundary
  # is infinite and EVERY basis function on the surface is NaN.  make_folds()
  # already drops these rows and says how many; do the same here.
  # The bound .POOL_XY_MAX is read again after the projection (the test
  # .values_at_xy() applies), so a row the move put beyond it is dropped too.
  located <- function(m) is.finite(m[, 1L]) & is.finite(m[, 2L]) &
    abs(m[, 1L]) <= .POOL_XY_MAX & abs(m[, 2L]) <= .POOL_XY_MAX
  xy_mat  <- sf::st_coordinates(sf::st_geometry(data_sf))
  ok_geom <- rep(TRUE, nrow(data_sf))
  if (nrow(xy_mat) == nrow(data_sf) && ncol(xy_mat) >= 2L) {
    ok_geom <- located(xy_mat)
  } else if (nrow(data_sf) > 0L) {
    # Empty geometries drop out of st_coordinates() entirely, so the row
    # counts disagree; fall back to the per-feature test.
    ok_geom <- !sf::st_is_empty(sf::st_geometry(data_sf))
    xy_ok <- sf::st_coordinates(sf::st_geometry(data_sf)[ok_geom])
    if (nrow(xy_ok) == sum(ok_geom) && ncol(xy_ok) >= 2L)
      ok_geom[ok_geom] <- located(xy_ok)
  }

  keep <- ok_cc & ok_fin & ok_geom
  dropped     <- sum(!keep)
  dropped_geo <- sum(!ok_geom)
  drop_idx    <- unname(which(!keep))
  drop_reason <- as.character(ifelse(!ok_geom[drop_idx], "geometry",
                              ifelse(!ok_cc[drop_idx], "missing", "non_finite")))

  # How many of the dropped rows each column is responsible for.  A row can
  # count under several columns, so these do not sum to `dropped`.
  col_bad <- lapply(df, function(v) {
    b <- is.na(v)
    if (is.numeric(v)) b <- b | !is.finite(v)
    b
  })
  by_column <- vapply(col_bad, function(b) sum(b & !keep), integer(1))
  if (dropped_geo > 0L) by_column <- c(by_column, `(geometry)` = dropped_geo)

  # Where the dropped rows sit on the response.  Rows that go missing on a
  # predictor for reasons tied to the outcome leave a fit that describes the
  # complete rows only: in the case that prompted this, 41% of the rows were
  # dropped and the mean response moved from 0.03 to -0.62 with nothing said.
  # Measured in SDs of the response over the rows where it is finite, so the
  # number does not depend on its units.
  response_std_diff <- NA_real_
  shift_se   <- NA_real_
  resp_means <- c(dropped = NA_real_, kept = NA_real_)
  if (require_response && dropped > 0L && sum(keep) > 0L) {
    y_all <- sf::st_drop_geometry(data_sf)[[response_var]]
    if (is.logical(y_all)) y_all <- as.numeric(y_all)
    if (is.numeric(y_all)) {
      y_drop <- y_all[!keep]; y_drop <- y_drop[is.finite(y_drop)]
      y_keep <- y_all[keep]
      # A response at a large offset (1e15 plus a spread of 1) is stored to
      # an eighth, and so is each of the two means: their difference reads
      # that rounding.  Where the raw values lose their spread, the means and
      # the spread are taken less the centre (.regression_centre(), 0
      # otherwise, so every other response is read as before), and the
      # centre goes back only on the means the message quotes.  A response
      # of one value up to rounding has no centre and a standard deviation
      # of its last bit; it has no spread to measure a shift in, as one of
      # a single value has none (.constant_column(), which a response with
      # spread fails at its first, raw test).
      y_ctr  <- .regression_centre(c(y_drop, y_keep), bounded = FALSE)
      if (y_ctr != 0) {
        y_drop <- y_drop - y_ctr
        y_keep <- y_keep - y_ctr
      }
      # .sd_any_size() is sd() wherever sd() is finite and at least
      # .POOL_Y_MIN; it reads the spread on a power of two where sd() is
      # Inf (values near 1e160) or loses its bits (near 1e-160), so the
      # shift is measured whatever the response's units.
      s_all  <- .sd_any_size(c(y_drop, y_keep))
      if (length(y_drop) > 0L && is.finite(s_all) && s_all > 0 &&
          (y_ctr != 0 || !.constant_column(c(y_drop, y_keep)))) {
        resp_means <- c(dropped = mean(y_drop), kept = mean(y_keep))
        response_std_diff <- unname((resp_means[["dropped"]] -
                                       resp_means[["kept"]]) / s_all)
        if (y_ctr != 0) resp_means <- resp_means + y_ctr
        # Two standard errors of a difference of means in SD units: below
        # that, a handful of dropped rows says nothing about why they are
        # missing, and the message states the difference without reading it.
        shift_se <- sqrt(1 / length(y_drop) + 1 / length(y_keep))
      }
    }
  }

  if (dropped > 0L) {
    n_miss <- sum(drop_reason == "missing")
    n_nonf <- sum(drop_reason == "non_finite")
    cols_txt <- paste(sprintf("%s %d", names(by_column), by_column)[by_column > 0L],
                      collapse = ", ")
    if (require_response) {
      shift_txt <- if (is.finite(response_std_diff))
        sprintf(paste0(" The response '%s' averages %s in the dropped rows ",
                       "that have one and %s in the kept rows, a difference ",
                       "of %.2f SD%s."),
                response_var, format(signif(resp_means[["dropped"]], 4)),
                format(signif(resp_means[["kept"]], 4)), response_std_diff,
                if (abs(response_std_diff) >= 0.2 &&
                    abs(response_std_diff) > 2 * shift_se)
                  ", more than two standard errors, so the rows are not missing at random and the fit describes the kept rows, not the layer"
                else "")
      else ""
      .warn_classed(
        "spatialkit_rows_dropped",
        paste0("prep_model_data(): dropped %d of %d row(s) (%.1f%%): %d with ",
               "a missing value, %d with a non-finite value and %d without a ",
               "location (%s). Rows affected by column: %s.%s The ",
               "fit uses the %d row(s) that remain; attr(, \"dropped\") lists ",
               "the rows removed."),
        dropped, nrow(data_sf), 100 * dropped / nrow(data_sf),
        n_miss, n_nonf, dropped_geo, .unlocated_what(ll_given), cols_txt,
        shift_txt, sum(keep))
    } else {
      # Prediction mode.  Every predict() method returns NA at exactly these
      # rows, so the result itself says which they are; an R warning per call
      # would fire on every chunk of a predict_surface() grid with covariate
      # gaps.  The log line and the record stay.
      .log_warn(paste0("prep_model_data(): dropping %d row(s) with non-finite or ",
                       "missing values (%d of them without a location: %s). ",
                       "Rows affected by column: %s."),
                dropped, dropped_geo, .unlocated_what(ll_given), cols_txt)
    }
  }

  out <- data_sf[keep, , drop = FALSE]

  # Two marks on the rows that remain.  A predictor that takes one value in
  # every row cannot be told from the intercept (it is one source of the
  # rank-deficient GWR windows), and repeated locations change what a
  # neighbour count and a distance quantile mean.  Both passed through
  # unmarked.
  out_df <- sf::st_drop_geometry(out)
  constant_predictors <- character(0)
  if (nrow(out) >= 2L && length(predictor_vars) > 0L) {
    is_const <- vapply(intersect(predictor_vars, names(out_df)), function(cn) {
      v <- out_df[[cn]]
      if (is.numeric(v)) isTRUE(max(v) == min(v)) else length(unique(v)) <= 1L
    }, logical(1))
    constant_predictors <- names(is_const)[is_const]
  }
  xy_out <- xy_mat
  n_duplicate_locations <- NA_integer_
  if (nrow(xy_out) == length(keep) && ncol(xy_out) >= 2L) {
    xy_out <- xy_out[keep, , drop = FALSE]
    # complex(): one hashable value per location, far faster than
    # duplicated() on a two-column matrix, which pastes each row.
    n_duplicate_locations <- sum(duplicated(complex(real = xy_out[, 1L],
                                                    imaginary = xy_out[, 2L])))
  } else if (nrow(out) > 0L) {
    xy_k <- sf::st_coordinates(sf::st_geometry(out))
    if (nrow(xy_k) == nrow(out) && ncol(xy_k) >= 2L)
      n_duplicate_locations <- sum(duplicated(complex(real = xy_k[, 1L],
                                                      imaginary = xy_k[, 2L])))
  }
  if (require_response) {
    y_out <- out_df[[response_var]]
    if (is.numeric(y_out))
      .warn_response_imprecise(y_out, "prep_model_data", response_var)
    if (length(constant_predictors) > 0L)
      .warn_classed(
        "spatialkit_constant_predictor",
        paste0("prep_model_data(): predictor(s) %s take a single value in all ",
               "%d row(s) kept, so their coefficients cannot be told from the ",
               "intercept (a GWR window is rank-deficient, a Bayesian slope is ",
               "its prior). They are kept in the data; remove them from ",
               "`predictor_vars`."),
        paste(sQuote(constant_predictors), collapse = ", "), nrow(out))
    if (isTRUE(n_duplicate_locations > 0L))
      .log_info(paste0("prep_model_data(): %d of %d row(s) kept share their ",
                       "coordinates with an earlier row (repeated locations); ",
                       "attr(, \"dropped\")$n_duplicate_locations records the ",
                       "count."),
                n_duplicate_locations, nrow(out))
  }
  # What was dropped, with the rows' identities.  The three masks above used
  # to be collapsed into the counts of that log line and nothing else, so a
  # fit's $n was the post-cleaning row count with no trace of how many rows
  # were lost or why -- and silently losing a third of the rows is a classic
  # cause of a suspiciously good score.  Row positions are those of `data_sf`
  # as passed (point coercion and projection keep the row order); the row IDs
  # are given as well when the layer carries `..row_id`, which is what the
  # cross-validation functions name rows by.
  # Stamped and classed, so that the record cannot outlive the rows it
  # describes: `out[i, ]` returns a plain layer without it.  The two marks on
  # the kept rows ride in the same record for that reason: as plain
  # attributes they would survive `[` and describe rows the subset no longer
  # has.
  out <- .set_row_record(out, "dropped", list(
    n          = as.integer(dropped),
    n_geometry = as.integer(dropped_geo),
    which      = drop_idx,
    row_id     = if ("..row_id" %in% names(data_sf))
      data_sf[["..row_id"]][drop_idx] else NULL,
    reason     = drop_reason,
    by_column  = by_column,
    response_std_diff     = response_std_diff,
    constant_predictors   = constant_predictors,
    n_duplicate_locations = as.integer(n_duplicate_locations)
  ))
  # The rows as given, when the call moved them: moving them back across two
  # datums does not return them (.same_rowset_xy()).
  crs_in <- sf::st_crs(given)
  if (is.na(crs_in) && identical(attr(data_sf, "crs_assumed"), "EPSG:4326"))
    crs_in <- sf::st_crs(4326)
  if (require_response && !is.na(crs_in) && !identical(crs_in, sf::st_crs(out)))
    out <- .set_row_record(out, "read_in", list(
      crs = crs_in,
      xy  = unname(sf::st_coordinates(sf::st_geometry(given)[keep])[, 1:2, drop = FALSE])))
  out
}


#' Drop the Z and M coordinates of a POINT layer, when it has any
#'
#' Tested on the coordinates themselves.  A POINT is a numeric vector of two
#' values (XY), three (XYZ or XYM) or four (XYZM), so a third coordinate on
#' any row shows as more than two values per feature.  sf's
#' \code{z_range}/\code{m_range} attributes are not enough: sf does not set
#' them on points built with \code{st_as_sf(coords = c("x", "y", "z"))}.  And
#' \code{sf::st_zm()} rebuilds every geometry with an R call each, too slow to
#' spend on every 2-D layer a \code{predict()} call prepares.
#'
#' @param x An sf object with POINT geometry.
#' @return \code{x}, with XY geometry.
#' @keywords internal
#' @noRd
.drop_zm <- function(x) {
  g <- sf::st_geometry(x)
  if (length(unlist(g, use.names = FALSE)) > 2L * length(g))
    x <- sf::st_zm(x, drop = TRUE, what = "ZM")
  x
}


#' Compute length-scale bounds for a squared-exponential GP
#'
#' Computes lower and upper bounds for the length-scale \eqn{\ell} of a
#' squared-exponential (exponentiated-quadratic) kernel,
#' \eqn{k(h) = \exp(-h^2 / (2\ell^2))}{k(h) = exp(-h^2 / (2 l^2))}, from the
#' spread of the pairwise distances between the points.
#' \code{\link{fit_bayesian_spatial_model}()} calibrates its length-scale
#' prior over them.  The effective range, where the correlation drops to 5
#' percent, is
#' \eqn{\ell \sqrt{2 \ln 20} \approx 2.45\,\ell}{l * sqrt(2 log(20)), about
#' 2.45 l}.
#'
#' The lower bound is the \code{q_small} quantile of the pairwise distances
#' (by default the 25th percentile) taken as an effective range, and the
#' upper bound is the largest pairwise distance taken as an effective range.
#' The inverse-gamma prior that \code{fit_bayesian_spatial_model()}
#' calibrates on them puts 1 percent of its mass below the lower bound and
#' 1 percent above the upper.  Both are
#' fixed fractions of the spread of pairwise distances, so they do not
#' shrink as points are added to the same area: more points help the data
#' identify a short range, but they make neither these bounds nor the basis
#' derived from them finer.
#'
#' These are the bounds a length-scale prior is calibrated over, not the
#' scales a fitted model can resolve, which depend on the basis size
#' (\code{gp_k} in \code{\link{fit_bayesian_spatial_model}()}, which reports
#' it as \code{$info$gp_ell_min}, and in CRS units as
#' \code{$info$gp_resolution}).  A surface whose range is shorter than the
#' lower bound needs a basis fine enough to represent it and a prior that
#' allows it.  A larger \code{gp_k} under the prior calibrated here changes
#' almost nothing, because the prior still holds the length-scale above this
#' bound.  \code{fit_bayesian_spatial_model()} therefore moves the prior's
#' lower tail down to the length-scale the basis resolves whenever
#' \code{gp_resolution} or an explicit \code{gp_k} asks for a finer basis
#' than the one derived from these bounds.
#'
#' Large layers are subsampled (\code{max_n}) to bound the cost of the
#' pairwise distances, which grows with the square of the points.
#'
#' @param coords_xy Numeric matrix or data.frame of coordinates with at least
#'   two columns; the first two are used, and replicated rows are collapsed
#'   before the distance quantiles are taken, because \code{brms::gp()}
#'   (\code{gr = TRUE}, its default) reduces its covariates to unique rows:
#'   a station sampled many times would otherwise weight the quantile by how
#'   often it was measured rather than by where the sites are.  A row with a
#'   coordinate that is missing, not finite or beyond 1e150 has no location:
#'   it is left out, with a warning of class \code{spatialkit_rows_dropped}
#'   that gives the count.
#' @param q_small Quantile of the pairwise distances for the lower bound, a
#'   single number in \code{[0, 1]}.  Default 0.25.  On clustered data a low
#'   quantile reflects the spacing within clusters.
#' @param max_n Maximum number of \emph{distinct} points to use in the distance
#'   computation.  Default 1000.  Set to \code{Inf} to use all of them.  Above
#'   it, a subsample is drawn with a fixed seed from the distinct points in
#'   coordinate order, so the bounds do not depend on the row order of
#'   \code{coords_xy}, and the caller's random-number stream is left where it
#'   was.
#' @return Named numeric vector \code{c(lower, upper)}: length-scales in the
#'   units of \code{coords_xy}.  \code{lower} is the \code{q_small} quantile
#'   of the distinct pairwise distances divided by \eqn{\sqrt{2 \ln 20}}
#'   (about 2.45); \code{upper} is the largest pairwise distance divided by
#'   the same factor, and at least 1.2 times \code{lower}.
#'   \code{c(lower = 0.001, upper = 1)} when fewer than two distinct located
#'   rows or no positive distances remain.
#'   \code{\link{fit_bayesian_spatial_model}()} standardises the
#'   coordinates before it calls this function, so its bounds are in those
#'   standardised units.
#' @family model fitting
#' @examples
#' # 500 points spread evenly over a square of side 100 km, in metres.
#' set.seed(1)
#' xy <- cbind(runif(500, 0, 1e5), runif(500, 0, 1e5))
#' b <- gp_lengthscale_bounds(xy)
#' b
#' # The bounds as effective ranges: the 25th percentile of the pairwise
#' # distances, about a third of the side, and the largest distance.
#' b * sqrt(2 * log(20))
#' @export
gp_lengthscale_bounds <- function(coords_xy, q_small = 0.25, max_n = 1000L) {
  # Without these, a vector `coords_xy` fails inside .safe_dist() with
  # "argument is of length zero" (nrow(NULL)) and an out-of-range `q_small`
  # fails inside quantile() -- neither message naming the argument at fault.
  if (!(is.matrix(coords_xy) || is.data.frame(coords_xy)))
    stop("gp_lengthscale_bounds(): 'coords_xy' must be a matrix or data.frame ",
         "of coordinates, not a ", class(coords_xy)[1L], ".", call. = FALSE)
  if (ncol(coords_xy) < 2L)
    stop("gp_lengthscale_bounds(): 'coords_xy' must have at least two columns ",
         "(x and y); it has ", ncol(coords_xy), ".", call. = FALSE)
  if (!is.numeric(q_small) || length(q_small) != 1L || !is.finite(q_small) ||
      q_small < 0 || q_small > 1)
    stop("gp_lengthscale_bounds(): 'q_small' must be a single number in [0, 1].",
         call. = FALSE)
  if (!is.numeric(max_n) || length(max_n) != 1L || is.na(max_n) || max_n < 2)
    stop("gp_lengthscale_bounds(): 'max_n' must be a single number of at least ",
         "2, or Inf.", call. = FALSE)

  # "the first two are used" is a documented promise, and .safe_dist() ->
  # stats::dist() uses EVERY column.  sf::st_coordinates() on POINT Z geometry
  # returns X, Y, Z, so the documented entry point silently returned 3-D
  # bounds in mixed units (elevation metres mixed into map metres).
  coords_xy <- as.matrix(coords_xy)[, 1:2, drop = FALSE]

  # A row with a coordinate that is missing, not finite or beyond
  # .POOL_XY_MAX has no location (the test .values_at_xy() applies): no
  # distance can be taken from it.  An NA row stopped quantile() with base
  # R's message, and an Inf or 1e200 row made the upper bound Inf.  The
  # bounds are those of the other rows, and the warning gives the count.
  located <- is.finite(coords_xy[, 1L]) & is.finite(coords_xy[, 2L]) &
    abs(coords_xy[, 1L]) <= .POOL_XY_MAX & abs(coords_xy[, 2L]) <= .POOL_XY_MAX
  if (!all(located)) {
    .warn_classed(
      "spatialkit_rows_dropped",
      paste0("gp_lengthscale_bounds(): %d of %d row(s) of `coords_xy` have no ",
             "location (an empty point, or a coordinate that is not finite or ",
             "lies beyond 1e150); the bounds are taken from the other %d."),
      sum(!located), length(located), sum(located),
      data = list(n = sum(!located), which = which(!located)))
    coords_xy <- coords_xy[located, , drop = FALSE]
  }

  # brms::gp() defaults to gr = TRUE and reduces its covariates to their
  # UNIQUE rows before doing anything else, so replicated locations (repeat
  # visits, a heavily-sampled reference station) would otherwise weight the
  # distance quantile by how often a site was measured rather than by where
  # the sites are.
  coords_xy <- coords_xy[!duplicated(coords_xy), , drop = FALSE]
  if (nrow(coords_xy) < 2L) return(c(lower = 0.001, upper = 1))

  # Above max_n the distances are taken on a subsample, which .safe_dist()
  # draws by row position.  The distinct locations go in coordinate order
  # first (.canonical_order(); they are distinct, so the order is total), so
  # the subsample is the same for the locations in any row order.  In the
  # order given, 1500 locations got a lower bound of 675.7 as given and
  # 684.0 reversed.
  if (nrow(coords_xy) > max_n)
    coords_xy <- coords_xy[.canonical_order(coords_xy[, 1L], coords_xy[, 2L],
                                            coords_xy[, 1L], coords_xy[, 2L]), ,
                           drop = FALSE]
  d <- .safe_dist(coords_xy, max_n = max_n)
  d <- d[d > 0]
  if (!length(d)) return(c(lower = 0.001, upper = 1))
  dmax  <- max(d)
  dq    <- stats::quantile(d, probs = q_small, names = FALSE, type = 7)
  # For SE kernel: 5% correlation at distance d  =>  l = d / sqrt(2 ln 20)
  se_range_factor <- sqrt(2 * log(20))          # approx. 2.448
  lower <- dq   / se_range_factor
  upper <- dmax / se_range_factor
  upper <- max(upper, lower * 1.2)               # ensure separation
  c(lower = as.numeric(lower), upper = as.numeric(upper))
}


# The cap on the TOTAL number of basis functions, gp_k^2.  One constant, read
# by .gp_basis_spec() for the derived k and by fit_bayesian_spatial_model()
# for a requested gp_resolution, so the two cannot disagree.
.gp_max_basis <- 2500L

# sqrt(2 log 20): the distance, in length-scales, at which a
# squared-exponential correlation has fallen to 5 percent.  An "effective
# range" is this many length-scales.
.gp_se_range_factor <- sqrt(2 * log(20))


#' Choose GP basis count and boundary factor from the length-scale/domain ratio
#'
#' Implements the practical recommendations of Riutort-Mayol et al. (2023,
#' Statistics and Computing 33:17) for the squared-exponential kernel used by
#' \code{brms::gp()}:
#' \preformatted{
#'   c >= 3.2 * (ell/S),  c >= 1.25
#'   m >= 1.75 * c / (ell/S)
#' }
#' where \code{S} is \strong{the same domain measure \code{brms::gp(c = )}
#' multiplies}, namely the full pooled range of the column-centred coordinates.
#'
#' \strong{Why the range and not the half-range.}  Riutort-Mayol et al. state
#' their inequalities against the domain half-range, but both are really
#' constraints on the \emph{boundary} \eqn{L}: contain the longest plausible
#' range (\eqn{L \ge 3.2\,\ell_{upper}}) and resolve the shortest
#' (\eqn{m \ge 1.75\,L/\ell_{lower}}).  brms builds that boundary as
#' \preformatted{
#'   choose_L <- function(x, c) c * max(1, max(x) - min(x))
#' }
#' over the column-centred covariate matrix, pooled across dimensions
#' (\code{brms:::.data_gp()}).  That is the FULL range, about twice the per-axis
#' half-range.  Deriving \code{c} against the half-range and handing the result
#' to \code{brms::gp()} therefore built a boundary twice as wide as intended:
#' \code{k} was sized for a boundary half the real one, so the GP was
#' systematically under-resolved, and the smallest resolvable length-scale
#' (\code{gp_ell_min}) was understated by the same factor, which made the
#' post-fit adequacy diagnostic, whose whole job is to catch under-resolution,
#' twice too lenient to fire.  Working in brms's own units removes both.
#'
#' The floor is \code{1.25} where Riutort-Mayol et al. give \code{1.2}, because
#' the floor is convention-dependent too: it is brms's own default
#' (\code{c = 5/4}), and on the range convention it is the more generous of the
#' two.
#'
#' \code{m} is the count PER DIMENSION.  brms expands a full tensor grid over
#' the GP covariates, so the fitted model carries \code{m^D} basis functions
#' (\code{D = 2} for \code{gp(..x, ..y)}).  See brms/R/data-predictor.R,
#' \code{data_gp()}:  \code{out[[paste0("NBgp", pi)]] <- k ^ D}.  Because
#' \code{brms::gp()} accepts a single \code{k} shared across dimensions, the
#' per-dimension recommendations are collapsed into one value.
#'
#' The boundary factor is set from the UPPER length-scale bound, because it must
#' contain the longest plausible correlation range, while the basis count is set
#' from the LOWER bound, because it must resolve the shortest.  Deriving both
#' from the same length-scale estimate is the point: the previous rule scaled
#' the basis count with the number of observations, which made the approximation
#' cost grow as n while adding no resolution the data supported.
#'
#' @param coords_xy Numeric matrix of (already scaled) coordinates.  Only the
#'   first two columns are used, and replicated rows are collapsed, mirroring
#'   \code{brms::gp(gr = TRUE)}.
#' @param ls_bounds Named numeric \code{c(lower, upper)}, as returned by
#'   \code{gp_lengthscale_bounds()}.
#' @param k_min Integer floor on the per-dimension basis count.
#' @param max_basis Integer cap on the TOTAL basis count (\code{k^2}).  The
#'   per-dimension ceiling is derived from this as \code{floor(sqrt(max_basis))},
#'   so there is a single cap, with no second one to contradict it.
#' @param c Optional boundary factor, already validated, that \code{k} must be
#'   sized for; \code{NULL} (default) derives it here.  \code{k} grows with
#'   \code{c}, so a caller that fixes the boundary must size the basis for
#'   \emph{that} boundary: the \code{k} derived for the default \code{c} cannot
#'   resolve the lower bound inside a wider one.
#' @return A list with \code{k} (integer, per dimension), \code{c} (numeric;
#'   the \code{c} argument when one was given),
#'   \code{S} (numeric; the pooled full range of the column-centred coordinates
#'   AFTER collapsing replicated rows, i.e. exactly what \code{brms::gp(c = )}
#'   multiplies under its default \code{gr = TRUE}), \code{capped}
#'   (logical) and \code{cmeans} (the column means the coordinates were
#'   centred on, which brms stores in the fit's GP basis and centres every
#'   later \code{newdata} on).
#' @keywords internal
#' @noRd
.gp_basis_spec <- function(coords_xy, ls_bounds,
                           k_min = 10L, max_basis = .gp_max_basis, c = NULL) {
  # Reproduce brms::choose_L()'s domain measure exactly: centre each column,
  # then take the range over the POOLED matrix.  na.rm mirrors brms.
  xy <- as.matrix(coords_xy)[, 1:2, drop = FALSE]
  # brms::gp() defaults to gr = TRUE, and brms:::.data_gp() reduces Xgp to its
  # UNIQUE rows BEFORE taking cmeans and the range.  Centring and ranging over
  # all rows therefore disagreed with the boundary brms actually builds
  # whenever two observations share a location: with one heavily-sampled
  # station the boundary came out at 0.68 of the intended one, and everything
  # derived from S -- gp_c, and the gp_ell_min threshold the post-fit adequacy
  # warning compares posterior length-scale draws against -- was wrong by the
  # same factor.  Mirror the reduction.
  xy <- xy[!duplicated(xy), , drop = FALSE]
  if (!nrow(xy)) xy <- matrix(0, nrow = 1L, ncol = 2L)
  cmeans <- colMeans(xy, na.rm = TRUE)
  Xc <- sweep(xy, 2L, cmeans)
  S  <- suppressWarnings(
    max(1, max(Xc, na.rm = TRUE) - min(Xc, na.rm = TRUE)))
  if (!is.finite(S) || S <= 0) S <- 1

  # Ratios of length-scale to the domain measure brms will use.
  r_lo <- max(ls_bounds[["lower"]] / S, .Machine$double.eps)  # must resolve
  r_hi <- max(ls_bounds[["upper"]] / S, r_lo)                 # must contain

  # 1.25, not 1.2: the floor is stated on the half-range convention by
  # Riutort-Mayol et al., and 5/4 is brms's own default on this one.
  # A caller's own c replaces the derived one BEFORE k is sized from it: k was
  # once always sized for the derived c, so gp_c = 3 on a layer whose derived
  # c was 1.63 kept k = 23 where the rule gives 43, and the basis could not
  # resolve the lower length-scale bound it was supposed to.
  c_val <- if (is.null(c)) max(3.2 * r_hi, 1.25) else as.numeric(c)
  k_raw <- ceiling(1.75 * c_val / r_lo)

  k_max  <- as.integer(floor(sqrt(max_basis)))
  k_val  <- min(max(k_raw, k_min), k_max)
  capped <- k_raw > k_max

  list(k = as.integer(k_val), c = as.numeric(c_val),
       S = as.numeric(S), capped = capped, cmeans = as.numeric(cmeans))
}


# NOTE: the previously defined .matern_rho() and .safe_ll() helpers were
# removed as dead code (no callers anywhere in the package); mvtnorm was
# dropped from Suggests along with .safe_ll().


#' Raise coerce_to_points()'s refusal of a polygon in the caller's words
#'
#' coerce_to_points() stops with the error of class
#' \code{"spatialkit_features_degenerate"} when s2 refuses a polygon whose
#' centroid it takes in degrees, and when GEOS puts the centroid of a
#' feature outside it (\code{.raise_centroids_off()}, \code{site =
#' "geos_centroid"}), which is raised again in the same form with remedies
#' that do not name a transform.  So is its refusal of a line its temporary
#' projection cannot place (\code{.raise_unplaced_lines()}, \code{site =
#' "projection"}), whose remedy is the centroid in longitude and latitude.  Raised as it came, the error named
#' \code{x} and \code{coerce_to_points()}, which the caller of
#' \code{prep_model_data()}, \code{make_folds()} or \code{cell_values_at()}
#' never called, and offered a \code{mode}, which none of them takes.  The
#' rows are the rows of the caller's argument, which the coerce reads row
#' for row.  The remedy says to run the call again, not to call this
#' function again: the \code{cv_*()} and \code{fit_*()} functions reach
#' \code{prep_model_data()} with the \code{data_sf} they were given.
#'
#' @param e The condition coerce_to_points() raised, or one this function
#'   raised for a function the caller's function called (the inner folds of
#'   \code{select_features_forward()}).
#' @param caller The function the error names.
#' @param pointize The \code{pointize} the caller passed; \code{NULL} for a
#'   function that takes none, which reduces the layer with mode
#'   \code{"auto"}: the error then says to reduce the layer to points first.
#' @param arg The argument the error names, with its backquotes.
#' @param at The rows of the caller's argument the coerce was handed, when
#'   they are not all of them in order; \code{NULL} when they are.
#' @param n The number of rows of the caller's argument; \code{NULL} for
#'   the number the coerce was handed.
#' @return Does not return.
#' @keywords internal
#' @noRd
.pointize_refused <- function(e, caller, pointize = NULL, arg = "`data_sf`", at = NULL,
                              n = NULL) {
  rows <- if (is.null(at)) e$rows else at[e$rows]
  if (is.null(n)) n <- e$n
  # A centroid GEOS put outside its feature (.raise_centroids_off()): no
  # transform helps, so the remedies are a point on the surface and a repair.
  if (identical(e$site, "geos_centroid")) {
    plain <- gsub("`", "", arg, fixed = TRUE)
    .raise_centroids_off(
      rows, e$reasons, n, caller, arg,
      if (is.null(pointize))
        sprintf(paste0("Reduce %s to points first, for example with ",
                       "coerce_to_points(%s, \"point_on_surface\"), which takes a point ",
                       "on each geometry with GEOS, or repair the features with ",
                       "sf::st_make_valid(), and run the call again."), arg, plain)
      else
        paste0("Pass pointize = \"point_on_surface\", which takes a point on each ",
               "geometry with GEOS, or repair the features with sf::st_make_valid() ",
               "and run the call again."))
  }
  # A line the temporary projection cannot place (.raise_unplaced_lines()):
  # the centroid in longitude and latitude needs no projection.
  if (identical(e$site, "projection")) {
    plain <- gsub("`", "", arg, fixed = TRUE)
    .raise_unplaced_lines(
      rows, n, caller, arg, e$crs,
      if (is.null(pointize))
        sprintf(paste0("Reduce %s to points first, for example with ",
                       "coerce_to_points(%s, \"centroid\"), which takes the point in ",
                       "longitude and latitude, without the projection, and run the ",
                       "call again."), arg, plain)
      else
        paste0("Pass pointize = \"centroid\", which takes the point in longitude ",
               "and latitude, without the projection, and run the call again."))
  }
  # pointize = "auto" is offered only when every row refused is a POLYGON
  # or MULTIPOLYGON (auto_helps): "auto" takes the centroid of a collection
  # and refuses the same row again.  A condition without the field keeps
  # the offer.
  .raise_cells_degenerate(
    e$parent, rows, e$reasons, n, caller, arg, "sf::st_centroid()",
    "run the call again; the centroids are then taken in that CRS",
    of = sprintf("the %d features of %s", n, arg), kind = "features",
    more = if (is.null(pointize))
      sprintf(paste0("Or reduce %s to points first, for example with ",
                     "coerce_to_points(%s, \"point_on_surface\"), which takes a point ",
                     "on each geometry with GEOS."), arg, gsub("`", "", arg, fixed = TRUE))
    else if (identical(pointize, "auto") || isFALSE(e$auto_helps))
      paste0("Or pass pointize = \"point_on_surface\", which takes a point on ",
             "each geometry with GEOS.")
    else
      paste0("Or pass pointize = \"auto\", which takes a point on the ",
             "surface of each polygon with GEOS."),
    auto_helps = e$auto_helps)
}


#' Points a function only reads for their x and y
#'
#' \code{coerce_to_points()}, without its warning of class
#' \code{"spatialkit_zm_dropped"}: the caller hands it a copy that does not
#' mix dimensions and carries no M, and does not return the points, so a Z
#' left out of them is not something it has to say.
#'
#' @param x,mode As for \code{coerce_to_points()}.
#' @return \code{coerce_to_points(x, mode)}.
#' @keywords internal
#' @noRd
.points_for_xy <- function(x, mode = "auto") {
  done <- .answer_for_classed("spatialkit_zm_dropped")
  on.exit(done(), add = TRUE)
  out <- coerce_to_points(x, mode)
  # Whether a layer without a CRS is in degrees is read off its shapes, not
  # off the points that stand for them: polygons 80 units wide round centres
  # within longitude 180 and latitude 90 were moved as degrees.
  if (is.na(sf::st_crs(x)) && !isTRUE(.looks_like_lonlat(x)$lonlat))
    attr(out, "crs_assumed") <- "none"
  out
}

#' Read a second layer without a CRS in the plane of the data it goes with
#'
#' Two layers without a CRS are judged one by one, so a boundary that fits the
#' lon/lat envelope was read as degrees beside planar data that do not fit it,
#' and moved away from them.  It is marked as planar when the data are and the
#' two bounding boxes meet.  Boxes apart (data in UTM metres, a boundary in
#' degrees) say nothing of the kind, and that boundary is judged on its own.
#'
#' @param b The second layer, or \code{NULL}.
#' @param x The data, as given.
#' @return \code{b}, with \code{crs_assumed = "none"} when it is read so.
#' @keywords internal
#' @noRd
.beside_planar <- function(b, x) {
  if (!inherits(b, c("sf", "sfc")) || !inherits(x, c("sf", "sfc")) ||
      !is.na(sf::st_crs(b)) || !is.na(sf::st_crs(x)))
    return(b)
  xl <- .looks_like_lonlat(x)
  if (isTRUE(xl$lonlat) || is.null(xl$bb)) return(b)
  bl <- .looks_like_lonlat(b)
  if (!isTRUE(bl$lonlat)) return(b)
  p <- as.numeric(xl$bb); q <- as.numeric(bl$bb)
  if (p[1L] <= q[3L] && q[1L] <= p[3L] && p[2L] <= q[4L] && q[2L] <= p[4L])
    attr(b, "crs_assumed") <- "none"
  b
}

#' Reduce the caller's layer to points, or refuse in the caller's words
#'
#' \code{coerce_to_points(x, "auto")}, whose refusal of a polygon s2 cannot
#' take a centroid of, or of a centroid GEOS puts outside its feature, is
#' raised again by \code{.pointize_refused()}, naming \code{caller} and
#' \code{arg}.  Other conditions are passed on, save the one
#' \code{.points_for_xy()} answers for.
#'
#' @param x The layer, row for row with the caller's argument unless
#'   \code{at} says otherwise.
#' @param caller,arg,at,n As for \code{.pointize_refused()}.
#' @param beside \code{NULL}, or the layer whose coordinates \code{x} is
#'   measured against.  When neither has a CRS and \code{beside} is not read
#'   as degrees, \code{x} is not either: a few lines of a planar layer, tested
#'   alone, were given midpoints computed in degrees.
#' @return \code{coerce_to_points(x, "auto")}.
#' @keywords internal
#' @noRd
.pointize_auto <- function(x, caller, arg, at = NULL, n = NULL, beside = NULL) {
  if (!is.null(beside) && is.na(sf::st_crs(x)) && is.na(sf::st_crs(beside)) &&
      (identical(attr(beside, "crs_assumed"), "none") ||
       !isTRUE(.looks_like_lonlat(beside)$lonlat)))
    attr(x, "crs_assumed") <- "none"
  tryCatch(.points_for_xy(x),
           spatialkit_features_degenerate = function(e)
             .pointize_refused(e, caller, arg = arg, at = at, n = n))
}
