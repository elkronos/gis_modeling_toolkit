# =============================================================================
# Plot methods for fitted models and fold schemes
# =============================================================================

.need_ggplot <- function(what) {
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop(what, " requires the 'ggplot2' package. Install it with ",
         "install.packages(\"ggplot2\").", call. = FALSE)
}


# The linear unit of a CRS as a plot label writes it: "m" for "metre",
# "ft" for "foot", "US ft" for "US survey foot", "km" for "kilometre", and
# the name sf::st_crs()$units_gdal gives for any other.  NA when the CRS is
# missing or names no unit.  GDAL's singular names read wrongly after a
# number ("Effective range = 463.9 metre").
.crs_unit_short <- function(crs) {
  u <- tryCatch(suppressWarnings(sf::st_crs(crs)$units_gdal),
                error = function(e) NULL)
  if (!(is.character(u) && length(u) == 1L && !is.na(u) && nzchar(u)))
    return(NA_character_)
  switch(u, metre = "m", kilometre = "km", foot = "ft",
         "US survey foot" = "US ft", degree = "degrees", u)
}


# ggplot2 clips a title, subtitle or caption that is wider than the figure
# instead of wrapping it, and the loss is silent: on a help page a sentence
# ending "exceeds the largest lag fitted (682)" was drawn as "exceeds the
# largest lag fit".  These labels are built from numbers whose width is not
# known until the fit is in hand, so the break has to be found at draw time.
# The widths passed in were set from the six-inch figure the reference pages
# and the articles are drawn at, measuring the drawn text rather than
# counting characters.  The subtitle face runs 0.074 to 0.078 inches a
# character, so about 68 fill the 5.3 inches left of it.  The caption face
# runs 0.058 to 0.060, against a width the panel sets rather than the figure:
# a right-hand legend pulls the caption's right edge in, from 5.9 inches to
# 5.1 on the variogram plot, and the text runs leftwards from there.  Both
# callers pass a count short of the limit, which is the room a run of wide
# characters needs.  Breaks already in the string are kept.
.wrap_label <- function(x, width) {
  if (is.null(x) || length(x) != 1L || is.na(x) || !nzchar(x)) return(x)
  parts <- strsplit(as.character(x), "\n", fixed = TRUE)[[1]]
  wrapped <- vapply(parts,
                    function(s) paste(strwrap(s, width = width), collapse = "\n"),
                    character(1), USE.NAMES = FALSE)
  paste(wrapped, collapse = "\n")
}


#' Plot a fitted spatial model
#'
#' Draws one of four diagnostic plots of a `spatial_fit`, as a \pkg{ggplot2}
#' object: the residuals mapped at the training locations, observed against
#' fitted values, the residual variogram beside the response's, or, for a
#' GWR, the map of one local coefficient.  Use it to see whether spatial
#' structure is left in the residuals, and where.
#'
#' @param x A \code{spatial_fit}.  The residuals drawn are
#'   \code{residuals(x)}; for a custom subclass with no \code{residuals()}
#'   method (optional, see \code{\link{new_spatial_fit}()}) they are the
#'   response minus \code{fitted(x)}, which is what the built-in backends'
#'   methods return.  The maps are drawn in x and y: a \code{data_sf} whose
#'   geometries mix XY with XYZ or XYM is drawn without its Z and M.
#' @param type One of:
#'   \describe{
#'     \item{\code{"residuals"}}{Residuals mapped at the training locations.
#'       Spatial structure here is the signal that the model has not captured
#'       the autocorrelation.}
#'     \item{\code{"observed_predicted"}}{Observed against fitted, with a 1:1
#'       reference line.}
#'     \item{\code{"variogram"}}{Empirical variogram of the residuals with the
#'       fitted model overlaid, so the fit can be judged rather than trusted,
#'       and (unless \code{response = FALSE}) the variogram of the
#'       response itself on the same points and lags, drawn hollow with a
#'       dashed fit.  The gap between the two curves is the spatial structure
#'       the model absorbed: a residual sill well below the response sill
#'       means most of it, two curves that coincide mean none.  When both
#'       effective ranges were identified over the same point pairs the caption
#'       gives the residual sill as a share of the response sill and the two
#'       ranges; when either variogram has no identified range, or the two
#'       are not over the same pairs, the caption says so and compares
#'       nothing: a sill the data never reached is not a number to divide by,
#'       and one direction's sill is not comparable with all directions'.
#'       The residual range is expected to come out shorter and the residual
#'       sill lower even when the model is right, because residuals of a
#'       fitted trend understate the variogram (see
#'       \code{\link{estimate_sac_range}()}, "Detrending and the
#'       residual-variogram bias").
#'       The distance axis is labelled in the units of the CRS the variogram
#'       was fitted in, which is not always the fit's own CRS (lon/lat data
#'       are projected first).  Each curve is the variogram
#'       \code{estimate_sac_range()} returns for its variable, which is over
#'       all point pairs.  A fit that identified no range says why in the
#'       subtitle, since the overlaid model line is then not a fit to believe.
#'       Requires \pkg{gstat}.}
#'     \item{\code{"coefficients"}}{For a GWR fit only: the local coefficient
#'       of one \code{term} mapped at the training locations, which is the
#'       reason to fit GWR at all.  Locations where the local design is
#'       collinear for that term are drawn hollow and grey
#'       (\code{mask = TRUE}): for a slope, where the kernel-weighted
#'       window's slope condition index (\code{cn_slopes}, predictors
#'       centred in the window) is above 30 or the window is singular; a
#'       predictor far from zero is not masked, because the local solve
#'       centres each window and the index with the intercept (\code{cn})
#'       does not enter; for
#'       the Intercept, where \code{cn} is above 30 (a predictor far from 0
#'       against its local spread makes the local intercept an
#'       extrapolation).  They are masked because the smooth surface a naive map draws
#'       over them is the picture of an unstable estimate, not of a
#'       relationship; the subtitle counts them.  The condition indices are
#'       the fit's \code{info$local_collinearity}, computed for every
#'       location when the model was fitted.  A diverging scale centred on
#'       zero is used when the coefficient changes sign, otherwise a
#'       sequential one.}
#'   }
#' @param response Logical, default \code{TRUE}: for \code{type =
#'   "variogram"}, overlay the response's own variogram.  Ignored by the
#'   other types.
#' @param term For \code{type = "coefficients"}: which local coefficient to
#'   map, one of the names \code{coef(x)} returns.  Default \code{NULL}: the
#'   first predictor.  Ignored by the other types.
#' @param mask For \code{type = "coefficients"}: whether to draw locations
#'   whose local design is collinear for that term (see
#'   \code{type = "coefficients"}) as hollow grey points
#'   instead of colouring them by a coefficient that is not to be believed
#'   there.  Default \code{TRUE}.  Locations whose coefficient is non-finite
#'   are masked either way.
#' @param ... Ignored.
#' @return A \code{ggplot} object.
#' @family fit methods
#' @examplesIf requireNamespace("ranger", quietly = TRUE) && requireNamespace("ggplot2", quietly = TRUE)
#' # Works on any spatial_fit; a forest keeps the example free of the optional
#' # GWR and Stan backends.
#' library(sf)
#' # price depends on elevation, which the forest sees, and on a spatially
#' # correlated field it does not: that field is what the residual plots are
#' # there to find.
#' set.seed(2)
#' n <- 120
#' xy <- data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000),
#'                  elev = rnorm(n))
#' D  <- as.matrix(dist(xy[, c("x", "y")]))
#' xy$price <- 10 + 2 * xy$elev +
#'   as.numeric(t(chol(exp(-D / 100) + diag(0.3, n))) %*% rnorm(n))
#' pts <- st_as_sf(xy, coords = c("x", "y"), crs = 32632)
#' fit <- fit_rf_model(pts, "price", "elev", num_trees = 100, seed = 1)
#' plot(fit, type = "residuals")            # structure left in the residuals
#' plot(fit, type = "observed_predicted")
#' if (requireNamespace("gstat", quietly = TRUE))
#'   plot(fit, type = "variogram")          # residual and response variograms
#' @seealso \code{\link{coef.gwr_fit}()} for the coefficients themselves.
#' @export
plot.spatial_fit <- function(x, type = c("residuals", "observed_predicted",
                                         "variogram", "coefficients"),
                             response = TRUE, term = NULL, mask = TRUE, ...) {
  type <- match.arg(type)
  .need_ggplot("plot.spatial_fit()")
  if (type == "coefficients")
    return(.plot_gwr_coefficients(x, term = term, mask = mask))

  res <- try(stats::residuals(x), silent = TRUE)
  # A custom subclass without a residuals.<subclass>() method -- which
  # ?new_spatial_fit calls optional -- gets residuals.default(), i.e.
  # x$residuals, i.e. NULL, and every type but "coefficients" stopped here.
  # The built-in backends' residuals are the observed response minus
  # fitted(), and fitted() is the method a custom subclass must define; when
  # it is missing too, .fitted_checked() says which method to write.
  if (is.null(res) && is.character(x$response_var) && inherits(x$data_sf, "sf"))
    res <- as.numeric(sf::st_drop_geometry(x$data_sf)[[x$response_var]]) -
      as.numeric(.fitted_checked(x, .caller = "plot.spatial_fit"))
  if (inherits(res, "try-error") || !is.numeric(res))
    stop("plot.spatial_fit(): could not extract residuals from this fit.",
         call. = FALSE)
  fit_vals <- try(stats::fitted(x), silent = TRUE)

  dat <- x$data_sf
  if (!inherits(dat, "sf"))
    stop("plot.spatial_fit(): the fit carries no training geometry.",
         call. = FALSE)
  # Drawn in x and y: a layer that mixes XY and XYZ (or XYM) geometries (a
  # custom fit's own layer; the package's fitters keep the points
  # prep_model_data() read in x and y) is read in XY, since sf reads a layer
  # in the dimension of its first geometry and coord_sf() moved it when the
  # plot was built ("OGR error" with a Z or M row first, an XYZ ring among
  # XY rows drawn far from its place).  Points in an sfc_GEOMETRY column (a
  # custom fit's own layer) are drawn as the same points in sfc_POINT
  # (.typed_points()): on the column sf::st_cast() returns, coord_sf()
  # stopped with "Not compatible with STRSXP" when the plot was built.
  dat <- .xy_if_mixed(.typed_points(dat))
  if (length(res) != nrow(dat))
    stop("plot.spatial_fit(): residual length (", length(res),
         ") does not match the training data (", nrow(dat), ").", call. = FALSE)
  # An all-NA residual vector (e.g. a bayesian_fit whose posterior_epred
  # failed) otherwise yields limits = c(Inf, -Inf), which ggplot builds without
  # complaint and paints entirely in na.value -- a uniformly grey map that
  # looks like a result.
  if (!any(is.finite(as.numeric(res))))
    stop("plot.spatial_fit(): the model produced no finite residuals, so there ",
         "is nothing to plot.", call. = FALSE)

  if (type == "residuals") {
    dat$.resid <- as.numeric(res)
    lim <- max(abs(dat$.resid), na.rm = TRUE)
    # A perfectly-fitting model gives lim = 0, so limits = c(0, 0): a
    # degenerate diverging scale whose breaks collapse onto a single value.
    # The all-NA case a few lines above is handled; this one fell through.
    if (!is.finite(lim) || lim <= 0) lim <- 1
    return(
      ggplot2::ggplot(dat) +
        ggplot2::geom_sf(ggplot2::aes(colour = .data$.resid)) +
        ggplot2::scale_colour_gradient2(
          low = "#2166AC", mid = "grey92", high = "#B2182B",
          midpoint = 0, limits = c(-lim, lim), name = "Residual"
        ) +
        ggplot2::labs(
          title = "Model residuals",
          subtitle = "Visible spatial structure means unmodelled autocorrelation"
        ) +
        ggplot2::theme_minimal()
    )
  }

  if (type == "observed_predicted") {
    if (inherits(fit_vals, "try-error") || !is.numeric(fit_vals))
      stop("plot.spatial_fit(): could not extract fitted values.", call. = FALSE)
    obs <- as.numeric(fit_vals) + as.numeric(res)
    df  <- data.frame(observed = obs, predicted = as.numeric(fit_vals))
    return(
      ggplot2::ggplot(df, ggplot2::aes(x = .data$observed, y = .data$predicted)) +
        ggplot2::geom_abline(slope = 1, intercept = 0,
                             linetype = "dashed", colour = "grey50") +
        ggplot2::geom_point(alpha = 0.6) +
        ggplot2::labs(title = "Observed vs predicted",
                      x = "Observed", y = "Predicted") +
        ggplot2::theme_minimal()
    )
  }

  # ---- variogram of residuals ----------------------------------------------
  if (!requireNamespace("gstat", quietly = TRUE))
    stop("plot.spatial_fit(type = \"variogram\") requires the 'gstat' package.",
         call. = FALSE)

  dat$.resid <- as.numeric(res)
  sac <- estimate_sac_range(dat, ".resid")
  if (is.null(attr(sac, "variogram", exact = TRUE)))
    stop("plot.spatial_fit(): the residual variogram could not be computed; ",
         "there may be too few finite residuals, or the fit's data_sf may ",
         "carry no usable geometry.", call. = FALSE)
  # The response's own variogram, on the same points and lags: the gap
  # between the two curves is the spatial structure the model absorbed.  Its
  # estimate is diagnostic-only, so its log lines stay off the console.
  resp <- NULL
  if (isTRUE(response) && is.character(x$response_var) &&
      x$response_var %in% names(dat)) {
    resp <- try(logger::with_log_threshold(
      estimate_sac_range(dat, x$response_var),
      threshold = logger::FATAL, namespace = "spatialkit", index = 2),
      silent = TRUE)
    if (inherits(resp, "try-error") || is.null(attr(resp, "variogram", exact = TRUE))) resp <- NULL
  }
  .draw_sac_variogram(sac, what = "Residual variogram", overlay = resp,
                      overlay_label = sprintf("Response (%s)", x$response_var))
}


#' Map one local GWR coefficient, masking collinear windows
#'
#' @param x A \code{gwr_fit}.
#' @param term Coefficient name, or \code{NULL} for the first predictor.
#' @param mask Mask collinear windows.
#' @return A \code{ggplot} object.
#' @keywords internal
#' @noRd
.plot_gwr_coefficients <- function(x, term = NULL, mask = TRUE) {
  if (!inherits(x, "gwr_fit"))
    stop("plot.spatial_fit(type = \"coefficients\"): local coefficients exist ",
         "for GWR fits only (class gwr_fit); this fit is a ",
         paste(setdiff(class(x), "spatial_fit"), collapse = "/"), ".", call. = FALSE)
  dat <- x$data_sf
  if (!inherits(dat, "sf"))
    stop("plot.spatial_fit(): the fit carries no training geometry.", call. = FALSE)
  # Read as plot.spatial_fit()'s residual map reads it.
  dat <- .xy_if_mixed(.typed_points(dat))
  cf <- stats::coef(x)
  if (!is.data.frame(cf) || !nrow(cf))
    stop("plot.spatial_fit(type = \"coefficients\"): coef() returned no local ",
         "coefficients.", call. = FALSE)
  if (nrow(cf) != nrow(dat))
    stop(sprintf(paste0("plot.spatial_fit(type = \"coefficients\"): %d rows of ",
                        "local coefficients for %d training locations; the two ",
                        "cannot be aligned."), nrow(cf), nrow(dat)), call. = FALSE)
  if (is.null(term)) {
    term <- intersect(x$predictor_vars, names(cf))[1L]
    if (is.na(term)) term <- names(cf)[1L]
  }
  if (!is.character(term) || length(term) != 1L || !(term %in% names(cf)))
    stop(sprintf("plot.spatial_fit(type = \"coefficients\"): `term` must be one of %s.",
                 paste(sQuote(names(cf)), collapse = ", ")), call. = FALSE)
  vals <- suppressWarnings(as.numeric(cf[[term]]))
  lc <- x$info$local_collinearity
  # Each term is masked by the index that speaks for it.  The intercept by
  # Belsley's uncentred index with the intercept (`cn`): a predictor far from
  # 0 against its local spread makes the local intercept an extrapolation.  A
  # slope by the slope index (see .gwr_slopes_collinear()), which does not
  # depend on the predictor's origin: masking slopes on `cn` hid the whole
  # map of a temperature in kelvin, identical to the one in degrees C that
  # was drawn.  A fit made before `cn_slopes` existed falls back to `cn`.
  is_intercept <- identical(term, "Intercept") && !("Intercept" %in% x$predictor_vars)
  # A fit with no predictors has a local intercept and nothing it could be
  # collinear with: the map is of local means, and nothing is masked.
  cn_bad <- if (!length(x$predictor_vars)) rep(FALSE, nrow(dat))
  else if (is.data.frame(lc) && nrow(lc) == nrow(dat)) {
    if (is_intercept) (!is.finite(lc$cn) | lc$cn > 30)
    else .gwr_slopes_collinear(lc)
  } else rep(FALSE, nrow(dat))
  non_finite <- !is.finite(vals)
  masked <- non_finite | (isTRUE(mask) & cn_bad)
  if (all(masked))
    stop("plot.spatial_fit(type = \"coefficients\"): every location is masked ",
         "(non-finite coefficient, or a collinear local design at all of them); ",
         "there is no surface to draw.",
         if (is_intercept && !all(non_finite))
           paste0(" The local intercept is an extrapolation to predictor values ",
                  "of 0 wherever a predictor's local values are far from 0 ",
                  "against their spread; centre the predictors to map it, or ",
                  "pass mask = FALSE.") else "",
         call. = FALSE)

  dat$.coef   <- vals
  dat$.masked <- masked
  shown <- dat[!masked, , drop = FALSE]
  hidden <- dat[masked, , drop = FALSE]
  rng <- range(shown$.coef, na.rm = TRUE)
  diverging <- rng[1] < 0 && rng[2] > 0

  p <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = shown, ggplot2::aes(colour = .data$.coef), size = 1.8)
  if (nrow(hidden))
    p <- p + ggplot2::geom_sf(data = hidden, shape = 1, colour = "grey55", size = 1.8)
  p <- p + if (diverging) {
    lim <- max(abs(rng))
    ggplot2::scale_colour_gradient2(low = "#2166AC", mid = "grey92", high = "#B2182B",
                                    midpoint = 0, limits = c(-lim, lim), name = term)
  } else {
    ggplot2::scale_colour_viridis_c(name = term)
  }
  n_cn <- sum(cn_bad & !non_finite); n_nf <- sum(non_finite)
  surveyed <- is.data.frame(lc) && nrow(lc) == nrow(dat)
  # With mask = FALSE the collinear windows are drawn as if reliable, and the
  # subtitle has to say so even when a non-finite coefficient elsewhere sends
  # it down the "masked" branch; that branch used to drop the note.  And a
  # clean survey is not a missing one: mask = FALSE on a well-conditioned fit
  # fell through to "Collinearity not surveyed".
  unmasked_cn <- if (!isTRUE(mask) && n_cn)
    sprintf("mask = FALSE: %d location(s) with a collinear local design are drawn as if reliable", n_cn)
  subtitle <- if (any(masked))
    paste(c(sprintf("%d of %d locations masked (hollow):\n%s", sum(masked), nrow(dat),
                    paste(c(if (isTRUE(mask) && n_cn)
                              sprintf("%d with a collinear local design (%s > 30)", n_cn,
                                      if (is_intercept) "condition index with the intercept"
                                      else "slope condition index"),
                            if (n_nf) sprintf("%d with a non-finite coefficient", n_nf)),
                          collapse = "; ")),
            unmasked_cn), collapse = "\n")
  else if (!is.null(unmasked_cn)) unmasked_cn
  else if (surveyed)
    "No location masked: every local design is well conditioned"
  else "Collinearity not surveyed (no numeric predictor, or a fit made before the survey)"
  p + ggplot2::labs(
    title = sprintf("Local coefficient of %s", term),
    subtitle = subtitle,
    caption = sprintf("%s bandwidth %s, %s kernel%s",
                      if (isTRUE(x$info$adaptive)) "Adaptive" else "Fixed",
                      format(signif(x$info$bandwidth, 4)), x$info$kernel,
                      if (isTRUE(x$info$bandwidth_is_fallback)) " (fallback bandwidth)" else "")) +
    ggplot2::theme_minimal()
}


#' Plot an estimated spatial autocorrelation range
#'
#' Draws the empirical variogram that [estimate_sac_range()] attaches to its
#' result, as a \pkg{ggplot2} object, with the fitted model and the effective
#' range overlaid where a range was identified, and a subtitle that gives the
#' reason where it was not.  A variogram that never reaches a sill, or that
#' has no spatial structure at the lags resolved, is drawn as well, since the
#' curve shows why the range came back `NA`.
#'
#' Nothing is recomputed: the plot reads the `variogram`, `variogram_model`,
#' `crs` and `rejected_reason` attributes the estimate carries.  The
#' variogram is the one over all point pairs.  The distance axis is in the
#' units of the CRS the variogram was fitted in, which
#' [estimate_sac_range()] chooses itself for lon/lat input.
#'
#' @param x A `sac_range` object, as returned by [estimate_sac_range()].
#' @param ... Ignored.
#' @return A `ggplot` object.
#' @seealso [estimate_sac_range()], which makes the object, and
#'   [plot.spatial_fit()] with `type = "variogram"`, which draws the same
#'   picture for a fitted model's residuals.
#' @family spatial autocorrelation
#' @examplesIf requireNamespace("gstat", quietly = TRUE) && requireNamespace("ggplot2", quietly = TRUE) && (!nzchar(Sys.getenv("OMP_THREAD_LIMIT")) || requireNamespace("RhpcBLASctl", quietly = TRUE))
#' \dontshow{
#' # Some OpenMP builds of BLAS hang when OMP_THREAD_LIMIT is below the number of
#' # threads they ask for, as on two of CRAN's machines. One thread avoids it.
#' if (!interactive() && requireNamespace("RhpcBLASctl", quietly = TRUE))
#'   RhpcBLASctl::omp_set_num_threads(1L)
#' }
#' library(sf)
#' # An exponential field with range parameter 150 (effective range about
#' # 450 m) and a nugget of half the sill, so the fitted model, the nugget and
#' # the range line all have something to show.
#' set.seed(3)
#' n <- 250
#' xy <- data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000))
#' D  <- as.matrix(dist(xy))
#' xy$z <- as.numeric(t(chol(exp(-D / 150) + diag(0.5, n))) %*% rnorm(n))
#' pts <- st_as_sf(xy, coords = c("x", "y"), crs = 32632)
#' r <- estimate_sac_range(pts, response_var = "z")
#' plot(r)
#'
#' # A field whose variogram never reaches a sill: the plot still draws it,
#' # and the subtitle says why no range is marked.
#' xy$trend <- sin(xy$x / 400) + rnorm(n, sd = 0.2)
#' r2 <- estimate_sac_range(st_as_sf(xy, coords = c("x", "y"), crs = 32632),
#'                          response_var = "trend")
#' plot(r2)
#' @export
plot.sac_range <- function(x, ...) {
  .need_ggplot("plot.sac_range()")
  if (!inherits(x, "sac_range"))
    stop("plot.sac_range(): `x` must be an object returned by ",
         "estimate_sac_range().", call. = FALSE)
  if (is.null(attr(x, "variogram", exact = TRUE)))
    stop("plot.sac_range(): this estimate carries no empirical variogram to ",
         "draw. estimate_sac_range() returns NA with only a ",
         "`rejected_reason` attached when it stops before computing one: ",
         "too few usable points, no variance or extent, or gstat missing",
         {r <- attr(x, "rejected_reason", exact = TRUE)
          if (is.character(r) && length(r) == 1L && !is.na(r))
            sprintf(" (here: %s)", r) else ""},
         ".", call. = FALSE)
  .draw_sac_variogram(x, what = "Empirical variogram")
}


#' Draw a sac_range object's variogram
#'
#' The one drawing routine behind \code{plot.sac_range()} and
#' \code{plot.spatial_fit(type = "variogram")}.  \code{what} is the plain
#' title used when the all-pairs variogram is drawn; when anisotropy was
#' established and a single direction is being shown, the title says so and
#' names the azimuth, because calling a quarter of the pairs by the plain
#' name overstates the structure the plot exists to show.
#'
#' @param sac A \code{sac_range} with a non-\code{NULL} \code{variogram}
#'   attribute.
#' @param what Character(1) title stem.
#' @param overlay Optional second \code{sac_range} (the response's, when
#'   \code{sac} is the residuals') drawn hollow with a dashed model line, so
#'   the structure the model absorbed is the gap between the two.
#' @param overlay_label Legend label for the overlay.
#' @return A \code{ggplot} object.
#' @keywords internal
#' @noRd
.draw_sac_variogram <- function(sac, what = "Empirical variogram",
                                overlay = NULL, overlay_label = "Response") {
  vg  <- attr(sac, "variogram", exact = TRUE)
  vm  <- attr(sac, "variogram_model")
  if (!is.null(overlay) && is.null(attr(overlay, "variogram", exact = TRUE))) overlay <- NULL

  # The axis is in the units of the CRS the VARIOGRAM was fitted in, which
  # estimate_sac_range() chose with ensure_projected() -- not necessarily the
  # caller's own CRS.  Labelling it "CRS units" for a lon/lat input named
  # degrees while the numbers were metres of an auto-chosen UTM zone that
  # appeared nowhere on the plot.  estimate_sac_range() returns the CRS for
  # exactly this.
  vg_units <- .crs_unit_short(attr(sac, "crs"))
  if (is.na(vg_units)) vg_units <- "CRS units"

  # Which variogram is this?  estimate_sac_range() returns the all-pairs
  # variogram and sets anisotropy_used to FALSE.  An object stored by an
  # earlier version can carry TRUE: its range was that of the single azimuth
  # with the widest range -- about a quarter of the point pairs -- and
  # calling that plainly by `what` overstates the structure for the plot
  # whose whole purpose is to show how much there is.  NA: all pairs; "":
  # one direction, azimuth unknown.
  azimuth_of <- function(s) {
    if (!isTRUE(attr(s, "anisotropy_used"))) return(NA_character_)
    dir_r <- attr(s, "directional")
    if (is.null(dir_r) || !length(dir_r) || is.null(names(dir_r))) return("")
    names(dir_r)[which.max(replace(dir_r, is.na(dir_r), -Inf))]
  }
  az <- azimuth_of(sac)
  vg_title <- if (is.na(az)) what
    else if (!nzchar(az)) sprintf("%s (widest direction only)", what)
    else sprintf("%s, %s\u00b0 \u00b1 22.5\u00b0 (the widest of four directions)",
                 what, az)

  p <- ggplot2::ggplot(vg, ggplot2::aes(x = .data$dist, y = .data$gamma)) +
    ggplot2::geom_point(ggplot2::aes(size = .data$np), alpha = 0.7) +
    ggplot2::scale_size_continuous(name = "Pairs") +
    ggplot2::labs(title = vg_title,
                  x = sprintf("Distance (%s)", vg_units), y = "Semivariance") +
    ggplot2::theme_minimal()

  if (!is.null(vm)) {
    line <- try(gstat::variogramLine(vm, maxdist = max(vg$dist, na.rm = TRUE),
                                     n = 200), silent = TRUE)
    if (!inherits(line, "try-error"))
      p <- p + ggplot2::geom_line(data = line,
                                  ggplot2::aes(x = .data$dist, y = .data$gamma),
                                  colour = "#B2182B", linewidth = 0.8)
  }

  # The overlay: hollow points and a dashed model line for the second
  # variogram, sharing the axes.  Nothing about the main curve changes.
  overlay_caption <- NULL
  if (!is.null(overlay)) {
    ovg <- attr(overlay, "variogram", exact = TRUE)
    ovm <- attr(overlay, "variogram_model")
    p <- p + ggplot2::geom_point(data = ovg,
                                 ggplot2::aes(x = .data$dist, y = .data$gamma,
                                              size = .data$np),
                                 shape = 1, colour = "grey35", alpha = 0.8)
    if (!is.null(ovm)) {
      oline <- try(gstat::variogramLine(ovm, maxdist = max(vg$dist, ovg$dist, na.rm = TRUE),
                                        n = 200), silent = TRUE)
      if (!inherits(oline, "try-error"))
        p <- p + ggplot2::geom_line(data = oline,
                                    ggplot2::aes(x = .data$dist, y = .data$gamma),
                                    colour = "grey35", linetype = "dashed",
                                    linewidth = 0.8)
    }
    # Each curve is whichever variogram estimate_sac_range() returned for its
    # variable: all pairs, or, on an object stored by an earlier version, the
    # widest single direction.  The overlay was labelled plainly as the
    # response whichever it was, and its sill and range set against an
    # all-pairs residual curve over four times as many pairs.
    ov_az <- azimuth_of(overlay)
    dir_label <- function(a) if (!nzchar(a)) "the widest direction only"
      else sprintf("the %s\u00b0 \u00b1 22.5\u00b0 direction only", a)
    if (!is.na(ov_az))
      overlay_label <- sprintf("%s, %s", overlay_label, dir_label(ov_az))
    same_pairs <- identical(az, ov_az) && !identical(az, "")
    # The sills are compared only when BOTH ranges were identified: a model
    # whose range ran past the lags fitted has a sill the data never reached,
    # and a ratio of two such numbers reads as a finding while being noise.
    sill_of <- function(m) if (is.data.frame(m) && "psill" %in% names(m))
      sum(as.numeric(m$psill), na.rm = TRUE) else NA_real_
    s_res <- sill_of(vm); s_resp <- sill_of(ovm)
    both_ok <- same_pairs && is.finite(sac) && is.finite(overlay) &&
      is.finite(s_res) && is.finite(s_resp) && s_resp > 0
    # A range can be missing for several reasons (no sill within the lags, no
    # spatial structure, a falling or flat variogram), so the clause
    # says only that none was identified.  "Reached no identified sill"
    # described every case as a still-rising curve.  The residual reason is
    # in the subtitle; the response's appears nowhere else, so it is named.
    ov_reason <- attr(overlay, "rejected_reason")
    ov_why <- if (is.character(ov_reason) && length(ov_reason) == 1L &&
                  !is.na(ov_reason) && nzchar(ov_reason))
      sprintf(" (%s)", ov_reason) else ""
    overlay_caption <- paste(c(
      sprintf("Hollow points, dashed line: %s. Filled points, solid line: %s.",
              overlay_label, tolower(what)),
      if (both_ok)
        sprintf("Residual sill is %.0f%% of the response sill; effective ranges %s %s (residuals) and %s %s (response).",
                100 * s_res / s_resp, .fmt_len(sac), vg_units, .fmt_len(overlay),
                vg_units)
      else sprintf("Sills not compared: %s.",
                   if (!same_pairs)
                     sprintf(paste0("the two variograms are not over the same ",
                                    "point pairs (residuals: %s; response: %s)"),
                             if (is.na(az)) "all directions" else dir_label(az),
                             if (is.na(ov_az)) "all directions" else dir_label(ov_az))
                   else if (!is.finite(sac) && !is.finite(overlay))
                     sprintf("neither variogram has an identified range%s",
                             if (nzchar(ov_why))
                               sprintf(" (response: %s)", ov_reason) else "")
                   else if (!is.finite(sac))
                     "the residual variogram has no identified range"
                   else if (!is.finite(overlay))
                     sprintf("the response variogram has no identified range%s",
                             ov_why)
                   else "a variogram model could not be fitted")
    ), collapse = "\n")
    p <- p + ggplot2::labs(caption = .wrap_label(overlay_caption, 72))
  }
  # The points are all pairs, and variogramLine() draws an anisotropic model
  # in one direction, east-west: said, or the line reads as a poor fit.
  if (any(c(vm$anis1, if (!is.null(overlay)) attr(overlay, "variogram_model")$anis1) < 1,
          na.rm = TRUE) || .vgm_is_tilted(vm) ||
      (!is.null(overlay) && .vgm_is_tilted(attr(overlay, "variogram_model"))))
    p <- p + ggplot2::labs(caption = .wrap_label(paste(c(overlay_caption, paste0(
      "The model is anisotropic: its line is drawn for the east-west ",
      "direction.")), collapse = "\n"), 72))
  if (is.finite(sac)) {
    p <- p + ggplot2::geom_vline(xintercept = as.numeric(sac),
                                 linetype = "dotted", colour = "#B2182B") +
      ggplot2::labs(subtitle = sprintf("Effective range = %s %s",
                                       .fmt_len(sac), vg_units))
  } else if (!is.null(attr(sac, "rejected_range"))) {
    # A variogram that never reaches a sill is the single most useful thing to
    # SEE, so draw it and label why no range is marked, rather than refusing.
    # estimate_sac_range() records WHICH reason applied; hard-coding the sill
    # wording for all of them captioned a refusal with a sentence its own two
    # numbers refute (range 11 "exceeds" a cutoff of 682).
    reason <- attr(sac, "rejected_reason")
    p <- p + ggplot2::labs(
      subtitle = .wrap_label(
        if (identical(reason, "variogram model did not converge"))
          # Not produced any more: a result stored by a version that fitted
          # the model with gstat's iterative fit can carry it.
          sprintf(paste0("No effective range: the fit stopped at gstat's ",
                         "iteration limit, so the range it reports (%s) is ",
                         "where the optimiser halted, not a fitted parameter."),
                  .fmt_len(attr(sac, "rejected_range")))
        else if (isTRUE(grepl("^no variogram model", reason)))
          # Fewer than three lag bins hold point pairs, so nothing was
          # fitted and there is no model line to draw.  (A flat variogram
          # has a reason of its own and is captioned with it, below.)
          paste0("No effective range: no variogram model could be fitted ",
                 "(fewer than three lag bins hold point pairs).")
        else if (identical(reason, "empirical variogram decreases with distance"))
          # The shape of a periodic structure or of a variance that differs
          # between a dense cluster and the rest -- not of a trend, which rises
          # without a sill.
          sprintf(paste0("No effective range: the semivariance falls with ",
                         "distance over the shorter lags, so the fitted range ",
                         "(%s) is not identified (periodic structure, or a ",
                         "variance that differs across the layer)."),
                  .fmt_len(attr(sac, "rejected_range")))
        else if (identical(reason, "fitted range exceeds the largest lag fitted") &&
                 isTRUE(attr(sac, "rejected_range") <= attr(sac, "cutoff_dist")))
          # The bound is range_frac x the largest lag, and the estimate does
          # not record range_frac.  A refused range at or below the largest
          # lag can only have been refused by a range_frac below 1, and
          # "exceeds the largest lag fitted (651) ... never reached a sill"
          # was then false on both counts for a range of 646.
          sprintf(paste0("No effective range: the fitted range (%s) is ",
                         "within the largest lag fitted (%s) but above the ",
                         "share of it that `range_frac` accepts."),
                  .fmt_len(attr(sac, "rejected_range")),
                  .fmt_len(attr(sac, "cutoff_dist")))
        else if (identical(reason, "fitted range exceeds the largest lag fitted"))
          sprintf(paste0("No effective range: the fitted range (%s) ",
                         "exceeds the largest lag fitted (%s), so the ",
                         "variogram never reached a sill."),
                  .fmt_len(attr(sac, "rejected_range")),
                  .fmt_len(attr(sac, "cutoff_dist")))
        else if (identical(reason, "fitted range is below the shortest lag fitted") &&
                 is.numeric(attr(sac, "rejected_range"))) {
          # The distance the range fell short of is recorded on the refusal:
          # the first lag of this variogram, or for a REML range the distance
          # within which 30 pairs of its points lie, when that is shorter.
          # An older object without it is captioned from the first lag.
          first_lag <- suppressWarnings(min(vg$dist[is.finite(vg$dist) & vg$np > 0]))
          fl <- attr(sac, "range_floor") %||% first_lag
          if (is.numeric(fl) && length(fl) == 1L && is.finite(fl) &&
              is.finite(first_lag) && fl < first_lag)
            sprintf(paste0("No effective range: the fitted range (%.3g) is ",
                           "below %.3g, the distance within which 30 pairs of ",
                           "the points the REML fit used lie, too few to ",
                           "identify it."),
                    attr(sac, "rejected_range"), fl)
          else
            sprintf(paste0("No effective range: the fitted range (%.3g) is ",
                           "below the shortest lag fitted (%.3g), so no lag ",
                           "inside it was fitted."),
                    attr(sac, "rejected_range"), fl)
        }
        else
          # A reason this method does not know by name: say it verbatim rather
          # than caption it with another case's sentence.
          sprintf("No effective range: %s.", as.character(reason)),
      65))
  }
  p
}


#' Map a cross-validation fold scheme
#'
#' Maps the fold each observation belongs to, as a \pkg{ggplot2} object.  Use
#' it to check that the blocks separate the data, and how wide they are beside
#' the autocorrelation range when `make_folds(auto_range = TRUE)` estimated
#' one.  For `"block_kfold"` folds the block outlines are drawn too, from
#' `folds$params$blocks`, so a fold can be seen to be one area or several and
#' an empty block can be seen to be empty.
#'
#' The subtitle states the setting that decides how far the held-out points
#' sit from their training data, read from `folds$params`: the size of the
#' blocks built and the `block_size` asked for (with the estimated range
#' when there is one), the buffer, the number of location groups, the median
#' NNDM exclusion, or, for kNNDM folds, that they are matched to the
#' prediction distances.  Lengths are in the units of the CRS the folds were
#' built in.
#'
#' @param folds A list returned by [make_folds()].
#' @param points_sf The sf layer the folds were built from.  It is drawn in x
#'   and y ([spatialkit-geometry]), and so are `boundary` and the blocks.  A
#'   row without a location (a coordinate that is not finite or lies beyond
#'   1e150, or a point that [make_folds()] left out of every fold because it
#'   is empty or the CRS the folds were built in cannot place it) is not
#'   drawn, and neither is a row of `boundary` with such a coordinate; one
#'   warning says how many.  Rows are matched to `folds` by a `..row_id`
#'   column, or by position when there is none, and a layer whose rows sit
#'   elsewhere than the ones the folds were built from (another layer, or the
#'   same one re-sorted without `..row_id`) is refused with an error, as
#'   [fold_separation()] refuses it.  The locations of 64 rows at most, those
#'   `folds` records, are compared; the same layer in another CRS is drawn.
#'   They are not compared, and the
#'   layer is drawn, when the folds were built on polygons and it holds points
#'   (or the reverse), when only one of the two has a CRS, when a subset with
#'   `..row_id` holds none of the rows recorded, or when `folds` comes from a
#'   version that did not record any.
#' @param boundary Optional polygon layer (sf or sfc) to draw underneath.
#' @param blocks Logical; draw the block polygons when `folds` carries them.
#'   Default `TRUE`.
#' @return A `ggplot` object.
#' @seealso [make_folds()], which builds the folds, and [fold_separation()]
#'   to measure how far the held-out points sit from their training data.
#' @family folds
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(sf)
#' set.seed(1)
#' n <- 80
#' pts <- st_as_sf(
#'   data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000)),
#'   coords = c("x", "y"), crs = 32632
#' )
#' f <- make_folds(pts, k = 5, method = "block_kfold", block_size = 300)
#' plot_folds(f, pts)
#' @export
plot_folds <- function(folds, points_sf, boundary = NULL, blocks = TRUE) {
  .need_ggplot("plot_folds()")
  # `method` and `k` are read straight into the title; a folds list missing
  # either collapses sprintf() to character(0), which ggplot2 accepts and
  # renders as a plot with no title at all rather than erroring.
  if (!is.list(folds) || is.null(folds$assignment) ||
      is.null(folds$method) || is.null(folds$k))
    stop("plot_folds(): `folds` must be the list returned by make_folds() ",
         "(with `assignment`, `method` and `k`).", call. = FALSE)
  if (!inherits(points_sf, "sf"))
    stop("plot_folds(): `points_sf` must be an sf object.", call. = FALSE)
  points_sf <- .int64_row_ids(points_sf)
  folds     <- .int64_row_ids(folds)

  asg <- folds$assignment
  if (!all(c("row_id", "fold") %in% names(asg)))
    stop("plot_folds(): the fold assignment table lacks `row_id`/`fold`.",
         call. = FALSE)

  # Drawn in x and y: a layer that mixes XY and XYZ (or XYM) geometries is
  # read in XY, since sf reads a layer in the dimension of its first
  # geometry, and coord_sf() moved it into the plot's CRS when the plot was
  # built (an XYZ first row stopped with "OGR error"; an XYZ ring among XY
  # rows was drawn far from its place).  The plot returns no geometry, so
  # nothing is said.  Points in an sfc_GEOMETRY column are drawn as the same
  # points in sfc_POINT (.typed_points()): on the column sf::st_cast()
  # returns, coord_sf() stopped with "Not compatible with STRSXP" when the
  # plot was built.  So is a boundary given as such points.
  dat <- .xy_if_mixed(.typed_points(points_sf))
  if (!("..row_id" %in% names(dat))) dat$..row_id <- seq_len(nrow(dat))
  dat$.fold <- factor(asg$fold[match(dat$..row_id, asg$row_id)])

  n_assigned <- sum(!is.na(dat$.fold))
  if (n_assigned == 0L)
    stop("plot_folds(): no points matched the fold assignment; were `folds` ",
         "built from a different layer?", call. = FALSE)
  # Rows without `..row_id` are numbered by position, so a re-sorted layer, or
  # another one of the same size, was drawn in the wrong folds with nothing
  # said.  Refused through the probe make_folds() records, as in
  # fold_separation(), on the layer as passed.  A subset that carries its
  # `..row_id` may hold none of the (at most 64) rows probed: nothing can be
  # compared then, and the IDs place its rows.
  if (!("..row_id" %in% names(points_sf)) ||
      any(dat$..row_id %in% folds$params$row_probe$row_id))
    .check_fold_provenance(folds, points_sf, "plot_folds")

  # A row without a location (.unlocated_features(): a coordinate that is
  # not finite or lies beyond 1e150) is left out of `points_sf` and of
  # `boundary`, read as given before any move and left out after it.  So is
  # a point with no fold that make_folds() left out by its own rule: an
  # empty point, or one the CRS the folds were built in cannot place (a
  # latitude beyond 90, which make_folds() drops "once projected").  One
  # warning says how many rows are not drawn.  Drawn in the fold colour for
  # NA, a point at 1e200 made the map 1e200 wide, every other point at one
  # spot, with ggplot2's bare "Position guide is perpendicular to the
  # intended axis", one at Inf gave it an infinite x range in silence, and
  # one at latitude 95 ran the map past the pole.  .typed_points() and
  # .xy_if_mixed() keep every row and its x and y, so `dat` is read row by
  # row as `points_sf` was given.
  geom <- sf::st_geometry(dat)
  no_fold <- is.na(dat$.fold) & !.unlocated_features(geom)
  left_out <- no_fold & sf::st_is_empty(geom)
  fold_crs <- folds$params$crs
  fold_crs <- if (is.character(fold_crs) && length(fold_crs) == 1L && !is.na(fold_crs))
    tryCatch(sf::st_crs(fold_crs), error = function(e) sf::NA_crs_) else sf::NA_crs_
  # Folds measured on the sphere left out the points EPSG:3857 cannot place.
  if (.is_longlat(fold_crs)) fold_crs <- sf::st_crs(3857)
  cand <- which(no_fold & !left_out)
  if (length(cand) && !is.na(fold_crs) && !is.na(sf::st_crs(dat)) &&
      !isTRUE(sf::st_crs(dat) == fold_crs)) {
    moved <- tryCatch(.transform_keep_unlocated(geom[cand], fold_crs),
                      error = function(e) NULL)
    if (!is.null(moved)) left_out[cand] <- !.located_rows(moved)
  }
  lay <- .plot_drop_unlocated(
    list(points_sf = dat,
         boundary = if (inherits(boundary, c("sf", "sfc"))) boundary),
    caller = "plot_folds",
    also = list(points_sf = left_out),
    what = paste0("a coordinate that is not finite or lies beyond 1e150",
                  if (any(left_out))
                    ", or a point make_folds() left out of every fold as empty or not placed in the CRS of the folds"))
  off <- attr(lay, "drop")
  dat <- lay$points_sf
  if (inherits(boundary, c("sf", "sfc"))) boundary <- lay$boundary

  # coord_sf() brings layers that carry a CRS into one, but a CRS-less layer
  # beside one that has a CRS aborts at PRINT time with sf's bare "cannot
  # transform sfc object with missing crs".  make_folds() produces that mix
  # itself: it projects CRS-less lon/lat points to a UTM zone, and stamps
  # CRS-less points with a boundary's CRS, so the blocks it stores carry a CRS
  # the very layer the folds came from does not.  So a CRS-less layer is
  # brought into the points' CRS, or failing that the one the folds were built
  # in, or the first layer's that has one -- reprojected from lon/lat when its
  # coordinates look like degrees, and stamped with a warning otherwise, as
  # make_folds() did.
  blk <- folds$params$blocks
  if (!(isTRUE(blocks) && inherits(blk, "sf") && nrow(blk) > 0L)) blk <- NULL
  if (!is.null(blk)) blk <- .xy_if_mixed(blk)
  if (inherits(boundary, c("sf", "sfc")))
    boundary <- .xy_if_mixed(.typed_points(boundary))
  plot_crs <- sf::st_crs(dat)
  if (is.na(plot_crs) && is.character(folds$params$crs) &&
      length(folds$params$crs) == 1L && !is.na(folds$params$crs))
    plot_crs <- tryCatch(sf::st_crs(folds$params$crs),
                         error = function(e) sf::NA_crs_)
  for (lyr in list(blk, boundary)) {
    if (!is.na(plot_crs)) break
    if (!is.null(lyr))
      plot_crs <- tryCatch(sf::st_crs(lyr), error = function(e) sf::NA_crs_)
  }
  align <- function(x, what) {
    if (is.null(x) || is.na(plot_crs) || !is.na(sf::st_crs(x))) return(x)
    .transform_or_stamp(x, plot_crs, what = what, caller = "plot_folds")
  }
  dat <- .plot_keep_located(align(dat, "points_sf"), off$points_sf)
  blk <- align(blk, "folds$params$blocks")
  if (!is.null(boundary))
    boundary <- .plot_keep_located(align(boundary, "boundary"), off$boundary)

  p <- ggplot2::ggplot()
  if (!is.null(boundary))
    p <- p + ggplot2::geom_sf(data = sf::st_geometry(boundary),
                              fill = NA, colour = "grey60")
  # The block design, when the folds carry it (block_kfold): outlines under
  # the points.
  if (!is.null(blk))
    p <- p + ggplot2::geom_sf(data = sf::st_geometry(blk),
                              fill = NA, colour = "grey45", linewidth = 0.25)
  p <- p +
    ggplot2::geom_sf(data = dat, ggplot2::aes(colour = .data$.fold)) +
    # One key per fold: past 20 (leave-one-out has one per point) the legend
    # took most of the figure and told no colour from the next.
    ggplot2::scale_colour_viridis_d(
      name = "Fold", na.value = "grey80",
      guide = if (length(unique(stats::na.omit(dat$.fold))) > 20L) "none" else "legend") +
    ggplot2::labs(
      title = sprintf("%s folds (k = %s)", folds$method, folds$k),
      subtitle = .fold_subtitle(folds)
    ) +
    ggplot2::theme_minimal()
  # Axes in the coordinates of the CRS the map is drawn in (that of the first
  # layer drawn) when it is projected, so they read in the unit the subtitle
  # and block_size use.  coord_sf()'s default graticule is lon/lat, whose
  # labels on a map 1 km wide are degrees to the third decimal.
  first <- if (!is.null(boundary)) boundary else if (!is.null(blk)) blk else dat
  map_crs <- tryCatch(sf::st_crs(first), error = function(e) sf::NA_crs_)
  if (!is.na(map_crs) && isFALSE(sf::st_is_longlat(map_crs)))
    p <- p + ggplot2::coord_sf(datum = map_crs)
  p
}

# The subtitle states the one parameter that decides how far the held-out
# points sit from their training data, read from what make_folds() recorded.
# It used to be a fixed line about block size, which was wrong for every
# method that has no blocks.
.fold_subtitle <- function(folds) {
  prm <- folds$params
  fin <- function(v) length(v) == 1L && is.finite(suppressWarnings(as.numeric(v)))
  # Never in scientific notation: a block size of 400,000 US survey feet read
  # "4e+05".
  num <- function(v) format(signif(as.numeric(v), 3), big.mark = ",",
                            scientific = FALSE)
  # make_folds() records NA_character_ for points without a CRS, and
  # nzchar(NA) is TRUE: the subtitle read "Block size 300 (NA units)".
  # prm$crs identifies the CRS (an EPSG code, else the proj string or the
  # whole WKT); the subtitle wants its linear unit, as .draw_sac_variogram()
  # gives it.  Printed as it was, a CRS with no EPSG code put a 1,300-character
  # WKT into the subtitle.
  u <- if (is.character(prm$crs) && length(prm$crs) == 1L &&
           !is.na(prm$crs) && nzchar(prm$crs))
    .crs_unit_short(prm$crs) else NA_character_
  # Folds built in longitude and latitude are measured along great circles, in
  # metres (.measure_xy()), not in the unit of that CRS.
  if (identical(u, "degrees")) u <- "m"
  units <- if (!is.na(u)) paste0(" ", u) else ""
  switch(as.character(folds$method),
    random_kfold =
      "Random folds: a held-out point's neighbours stay in the training set",
    block_kfold = {
      # The blocks drawn are the ones built, which are at least block_size on
      # an axis that holds it and up to twice as long; the subtitle gave the
      # size asked for as if it were the size drawn.
      built <- fin(prm$block_width) && fin(prm$block_height)
      size <- if (isTRUE(prm$blocks_supplied))
        sprintf("%s supplied blocks", format(prm$n_blocks %||% nrow(prm$blocks)))
      else if (fin(prm$block_size) && built)
        sprintf("Blocks %s x %s%s, block_size %s", num(prm$block_width),
                num(prm$block_height), units, num(prm$block_size))
      else if (fin(prm$block_size))
        sprintf("block_size %s%s", num(prm$block_size), units)
      else if (fin(prm$grid_nx) && fin(prm$grid_ny))
        paste0(sprintf("%s x %s block grid", format(prm$grid_nx), format(prm$grid_ny)),
               if (built) sprintf(" of %s x %s%s blocks", num(prm$block_width),
                                  num(prm$block_height), units) else "")
      else "Blocked folds"
      # Two lines: one long one is clipped at the width a help page or a
      # vignette draws these at.
      range <- if (!fin(prm$sac_range))
        "Wider blocks hold points out farther from the data"
      else if (fin(prm$block_size) &&
               isTRUE(all.equal(as.numeric(prm$block_size),
                                as.numeric(prm$sac_range))))
        "Sized from the estimated autocorrelation range"
      else
        sprintf("Estimated autocorrelation range %s", num(prm$sac_range))
      paste(size, range, sep = "\n")
    },
    buffered_loo = if (fin(prm$buffer))
      sprintf("Leave-one-out with a %s%s buffer", num(prm$buffer), units)
    else "Leave-one-out with an exclusion buffer",
    leave_location_out = if (fin(prm$n_groups) && is.character(prm$group_var))
      sprintf("%s groups of `%s` across the folds", format(prm$n_groups),
              prm$group_var[1L])
    else "One location group at a time",
    nndm = if (fin(prm$median_buffer))
      sprintf("Distance-matched exclusion, median %s%s", num(prm$median_buffer),
              units)
    else "Distance-matched exclusion (NNDM)",
    knndm = "k folds matched to the distances from the prediction points (kNNDM)",
    NULL)
}
