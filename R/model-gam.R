# =============================================================================
# Spatial GAM backend (mgcv)
# =============================================================================

# The coordinate columns of the model frame.  Reserved names, as in
# fit_rf_model(include_coords = TRUE).
.gam_xy_names <- c("..x", "..y")

# From this many rows the fit goes to mgcv::bam() on rounded covariates, which
# is much faster; below it gam() is quick and its REML is exact.
.GAM_BAM_MIN <- 2000L

# The values bam() rounds a covariate to, at most.  Its own default is 1,000
# even steps over the range, and most of a skewed predictor (a log-normal
# income or distance) falls in a few of them: at 2,500 rows the error of its
# curve was 46% above gam()'s, and with 10,000 steps the same as gam()'s, in
# the same time.
.GAM_DISCRETE <- 10000

# A numeric predictor whose centre is more than this many times its range is
# taken about its centre.
.GAM_OFFSET_RATIO <- 1000

# Family names accepted as text.  Each entry builds a new object: mgcv keeps
# the estimated extra parameters (the theta of nb(), the power of tw()) in an
# environment inside the family, so an object is never shared by two fits.
.gam_families <- list(
  gaussian      = function() stats::gaussian(),
  binomial      = function() stats::binomial(),
  bernoulli     = function() stats::binomial(),
  poisson       = function() stats::poisson(),
  quasipoisson  = function() stats::quasipoisson(),
  quasibinomial = function() stats::quasibinomial(),
  gamma         = function() stats::Gamma(link = "log"),
  negbinomial   = function() mgcv::nb(),
  nb            = function() mgcv::nb(),
  beta          = function() mgcv::betar(),
  betar         = function() mgcv::betar(),
  tweedie       = function() mgcv::tw(),
  tw            = function() mgcv::tw(),
  student       = function() mgcv::scat(),
  scat          = function() mgcv::scat()
)


#' Turn what the caller gave as `family` into a family object of its own
#'
#' @param family \code{NULL}, a name, a family function or a family object.
#' @param caller Function name for messages.
#' @return A family object that shares no environment with \code{family}.
#' @keywords internal
#' @noRd
.gam_family <- function(family, caller = "fit_gam_model") {
  if (is.null(family)) return(stats::gaussian())
  if (is.character(family)) {
    if (length(family) != 1L || is.na(family) ||
        !(tolower(family) %in% names(.gam_families)))
      stop(sprintf(paste0("%s(): unknown `family` %s. Names accepted: %s. ",
                          "Any other mgcv or stats family can be passed as an ",
                          "object, such as mgcv::ziP()."),
                   caller, paste(sQuote(family, FALSE), collapse = ", "),
                   paste(names(.gam_families), collapse = ", ")), call. = FALSE)
    return(.gam_own_family(.gam_families[[tolower(family)]]()))
  }
  if (is.function(family)) family <- family()
  if (inherits(family, "brmsfamily"))
    stop(sprintf(paste0("%s(): `family` is a brms family (%s), which mgcv ",
                        "cannot fit. Use its name, such as \"nb\" for a ",
                        "negative binomial, or an mgcv family object."),
                 caller, .brms_family_name(family)), call. = FALSE)
  if (!inherits(family, "family"))
    stop(sprintf("%s(): `family` must be a family object, function or name; got %s.",
                 caller, class(family)[1L]), call. = FALSE)
  # One linear predictor and one expected value per row is what predict(),
  # residuals() and every score here read.
  if (inherits(family, "general.family") ||
      grepl("^(Ordered Categorical|multinom)", family$family[1L]))
    stop(sprintf(paste0("%s(): the %s family has no single expected value per ",
                        "row, which predict() and the scores need. For a ",
                        "categorical or ordinal response use ",
                        "fit_bayesian_spatial_model()."),
                 caller, sQuote(family$family[1L], FALSE)), call. = FALSE)
  .gam_own_family(family)
}


#' A family object that shares nothing and finds mgcv's functions
#'
#' Fitting writes the estimated theta into the family's environment, so an
#' object used for two fits would leave the first with the second's; the copy
#' has environments of its own.  mgcv also hangs those environments off the
#' global one, so a tw() fit stopped with 'could not find function
#' "ldTweedie"' unless mgcv was attached; the copy's hang off mgcv's
#' namespace, from which the global environment is still reached.
#'
#' @param family A family object.
#' @return The copy.
#' @keywords internal
#' @noRd
.gam_own_family <- function(family) {
  family <- unserialize(serialize(family, NULL))
  if (!requireNamespace("mgcv", quietly = TRUE)) return(family)
  old <- list(); new <- list()
  for (nm in names(family)) {
    if (!is.function(family[[nm]])) next
    e <- environment(family[[nm]])
    if (is.null(e) || identical(e, globalenv()) || identical(e, baseenv()) ||
        !identical(parent.env(e), globalenv())) next
    j <- which(vapply(old, identical, logical(1), e))
    if (!length(j)) {
      j <- length(old) + 1L
      old[[j]] <- e
      new[[j]] <- list2env(as.list(e, all.names = TRUE),
                           parent = asNamespace("mgcv"))
    }
    environment(family[[nm]]) <- new[[j]]
  }
  family
}


#' Stop on a response of a type the family cannot model
#' @keywords internal
#' @noRd
.gam_check_response_type <- function(y, response_var, family) {
  if (!is.numeric(y) &&
      !(is.logical(y) && !identical(family$family, "gaussian")))
    stop(sprintf(paste0("fit_gam_model(): response '%s' is %s, which the %s ",
                        "family cannot model. Code a two-level outcome as 0/1 ",
                        "and use family = \"binomial\"; for more categories ",
                        "use fit_bayesian_spatial_model()."),
                 response_var, class(y)[1L], family$family[1L]), call. = FALSE)
}


#' The response as the numbers mgcv is given, or an error that names it
#'
#' @param y The response of the prepared rows: the values are checked, and a
#'   row the preparation drops has no say in them.
#' @keywords internal
#' @noRd
.gam_response <- function(y, response_var, family) {
  .gam_check_response_type(y, response_var, family)
  if (is.logical(y)) y <- as.numeric(y)
  # mgcv::betar() moves such values to the bound and fits those.
  if (startsWith(family$family[1L], "Beta regression") &&
      any(y < 0 | y > 1, na.rm = TRUE))
    stop(sprintf(paste0("fit_gam_model(): response '%s' has values outside 0 to ",
                        "1 (%s to %s), which the beta family cannot model. ",
                        "Divide a percentage by 100, or use family = \"gamma\" ",
                        "or \"tweedie\" for a rate that can pass 1."),
                 response_var, format(min(y, na.rm = TRUE), digits = 4),
                 format(max(y, na.rm = TRUE), digits = 4)), call. = FALSE)
  # mgcv squares the values and stops with "infinite or missing values in 'x'".
  size <- suppressWarnings(max(abs(y - mean(y)), na.rm = TRUE))
  if (size > 0 && (size > 1e75 || size < 1e-75))
    stop(sprintf(paste0("fit_gam_model(): response '%s' varies by about %s, a ",
                        "scale mgcv cannot work in. Fit it in another unit, ",
                        "for example divided by its standard deviation."),
                 response_var, format(size, digits = 2)), call. = FALSE)
  if (length(unique(y)) < 2L)
    stop(sprintf(paste0("fit_gam_model(): response '%s' has fewer than two ",
                        "distinct values in the %d usable row(s); there is ",
                        "nothing to model."),
                 response_var, length(y)), call. = FALSE)
  as.numeric(y)
}


#' The model frame's predictors, the same at fit and predict time
#'
#' Categorical columns take the training levels, logical and date columns
#' become numbers, and the coordinates are taken about the training centre
#' in units of one common scale, so distances keep their proportions.
#'
#' A factor from \code{addNA()} or \code{factor(exclude = NULL)} has NA among
#' its levels.  The row cleaning counts such a row as complete, and rebuilding
#' the factor made it missing: mgcv dropped the row, and \code{fitted()} was
#' shorter than the data.  mgcv's \code{predict()} rebuilds factors the same
#' way, so the level is given a name here, "NA" unless another level has it.
#'
#' @param data_sf Prepared POINT layer.
#' @param predictor_vars Character vector.
#' @param xy List with \code{centre} (two numbers) and \code{scale}.
#' @param levels As \code{.bayes_predictor_levels()} returns.
#' @param centres As \code{.gam_centres()} returns.
#' @return A data.frame.
#' @keywords internal
#' @noRd
.gam_frame <- function(data_sf, predictor_vars, xy, levels, centres = NULL) {
  df <- as.data.frame(sf::st_drop_geometry(data_sf))[, predictor_vars, drop = FALSE]
  for (cn in predictor_vars) {
    lv <- levels[[cn]]
    if (is.null(lv)) {
      df[[cn]] <- as.numeric(df[[cn]])
      next
    }
    val <- as.character(df[[cn]])
    na  <- is.na(lv$levels)
    if (any(na)) {
      nm <- make.unique(c(lv$levels[!na], "NA"))[length(na)]
      lv$levels[na]   <- nm
      val[is.na(val)] <- nm
    }
    df[[cn]] <- factor(val, levels = lv$levels, ordered = isTRUE(lv$ordered))
  }
  for (cn in names(centres)) df[[cn]] <- df[[cn]] - centres[[cn]]
  crd <- sf::st_coordinates(data_sf)
  df[["..x"]] <- (crd[, 1L] - xy$centre[1L]) / xy$scale
  df[["..y"]] <- (crd[, 2L] - xy$centre[2L]) / xy$scale
  df
}


#' Centres of the numeric predictors at a large offset
#'
#' mgcv drops a column that is collinear with the ones before it to rounding,
#' and beside a predictor whose offset is some million times its spread (a
#' date-time over 20 minutes) that was the intercept: the slope then stood in
#' for it and came out as zero, with nothing said.  Such a predictor is taken
#' about the middle of its range, which changes the intercept alone;
#' \code{coef()} gives the intercept of the predictor as supplied.
#'
#' @param df The model frame as \code{.gam_frame()} builds it.
#' @param vars The numeric predictors.
#' @return A named numeric vector; \code{NULL} when no predictor needs it.
#' @keywords internal
#' @noRd
.gam_centres <- function(df, vars) {
  mid <- vapply(vars, function(cn) {
    r <- range(df[[cn]])
    m <- r[1L] + (r[2L] - r[1L]) / 2
    if (is.finite(m) && r[2L] > r[1L] && abs(m) > .GAM_OFFSET_RATIO * (r[2L] - r[1L]))
      m else NA_real_
  }, numeric(1))
  mid <- mid[!is.na(mid)]
  if (length(mid)) mid else NULL
}


#' Fit a spatial generalised additive model with mgcv
#'
#' Fits a regression with a smooth surface over the coordinates, for a
#' response of almost any type: continuous, count, 0/1, proportion, or
#' positive and skewed.  The type is chosen with \code{family}.  It takes
#' seconds where \code{\link{fit_bayesian_spatial_model}()} takes minutes, so
#' it is the backend to use for many outcomes (see
#' \code{\link{model_outcomes}()}) or many rows.  The result is a
#' \code{spatial_fit}, like that of every other backend.
#'
#' @section The model:
#' The link of the expected response is the sum of an intercept, the
#' predictors and a thin plate regression spline over the coordinates,
#' \code{s(..x, ..y)}.  Predictors enter linearly unless named in
#' \code{smooth_vars}; factors enter as contrasts.  An NA that is a level of
#' its factor (\code{addNA()}) is fitted as a level like the others; a row with
#' any other missing value is dropped.  How smooth the surface is
#' is estimated from the data by (fast) REML (Wood 2011).  The coordinates are
#' centred and divided by one common scale before fitting.
#'
#' Below 2000 rows the model is fitted with \code{mgcv::gam()}, and from 2000
#' with \code{mgcv::bam()}, which rounds each covariate to a grid of at most
#' 10,000 values to save time (Wood et al. 2017).  \code{engine} overrides this.
#'
#' @section Size of the spatial basis:
#' \code{spatial_k} is an upper limit on how detailed the surface can be; the
#' penalty decides how much of it is used.  \code{NULL} takes a third of the
#' distinct locations, at least 4 and at most 100.  When the surface uses more than 90
#' percent of the limit, a line in the log says so: refit with a larger
#' \code{spatial_k}.  \code{\link{residual_morans_i}()} shows whether the
#' residuals still hold spatial structure.
#'
#' @section Families:
#' \code{family} takes a name, a family function or a family object of
#' \pkg{stats} or \pkg{mgcv}:
#' \tabular{ll}{
#'   Response \tab \code{family} \cr
#'   continuous \tab \code{"gaussian"} (default), \code{"student"} for heavy tails \cr
#'   count \tab \code{"poisson"}, \code{"nb"} (or \code{"negbinomial"}) for more spread \cr
#'   0/1 or logical \tab \code{"binomial"} (or \code{"bernoulli"}) \cr
#'   proportion inside (0, 1) \tab \code{"beta"} \cr
#'   positive, skewed \tab \code{"gamma"} (log link) \cr
#'   zero or positive, continuous \tab \code{"tweedie"} \cr
#'   zero-inflated count \tab \code{mgcv::ziP()}
#' }
#' \code{"quasipoisson"} and \code{"quasibinomial"} are accepted too.
#' Families without one expected value per row (ordinal, multinomial,
#' location-scale, survival) are refused.  RMSE and MAE apply to every
#' family here; for the other metrics read "Which metrics survive a
#' non-Gaussian response" in \code{\link{model_metrics}()}.
#'
#' @param data_sf An sf object with response, predictors and geometry.
#' @param response_var Response column name.
#' @param predictor_vars Predictor column names.  \code{character(0)} fits
#'   the surface alone.
#' @param family The type of the response; see "Families".  Default
#'   \code{NULL}, gaussian.
#' @param smooth_vars Names among \code{predictor_vars} of numeric predictors
#'   to enter as smooth curves in place of straight lines.  Default
#'   \code{NULL}, none.
#' @param spatial_k Basis size of the spatial surface; see "Size of the
#'   spatial basis".  Default \code{NULL}, derived from the data.
#' @param engine \code{"auto"} (default), \code{"gam"} or \code{"bam"}.
#' @param num_threads Threads for \code{mgcv::bam()}.  Default \code{NULL}
#'   means \code{getOption("mc.cores", 1L)}.  \code{mgcv::gam()} fits do not
#'   use it.
#' @param .already_prepped Internal; leave at the default.
#' @param ... Passed to \code{mgcv::gam()} or \code{mgcv::bam()}, for example
#'   \code{select = TRUE} or \code{gamma = 1.4}.  Arguments this function
#'   sets, and those that hold one value per row (\code{weights},
#'   \code{offset}, \code{subset}), are refused: rows are dropped and split
#'   into folds here, so the values would no longer match them.
#'
#' @return A \code{gam_fit} object (inherits from \code{spatial_fit}).
#'   \code{$engine} is the \pkg{mgcv} fit.  \code{$info} carries
#'   \code{family} and \code{link}, \code{engine} (\code{"gam"} or
#'   \code{"bam"}), \code{smooth_vars}, \code{spatial_k} and
#'   \code{spatial_edf} (the effective degrees of freedom the surface uses,
#'   at most \code{spatial_k - 1}), \code{deviance_explained},
#'   \code{converged}, \code{coord_centre} and \code{coord_scale},
#'   \code{predictor_levels}, \code{predictor_centre} (the values taken off
#'   predictors with a large offset before fitting; \code{$engine} holds the
#'   coefficients of the centred ones) and \code{n_dropped}.
#'
#' @references
#' Wood, S. N. (2011). Fast stable restricted maximum likelihood and marginal
#' likelihood estimation of semiparametric generalized linear models.
#' \emph{Journal of the Royal Statistical Society B} 73(1), 3--36.
#' \doi{10.1111/j.1467-9868.2010.00749.x}
#'
#' Wood, S. N., Li, Z., Shaddick, G. and Augustin, N. H. (2017). Generalized
#' additive models for gigadata: modeling the U.K. black smoke network daily
#' data. \emph{Journal of the American Statistical Association} 112(519),
#' 1199--1210. \doi{10.1080/01621459.2016.1195744}
#'
#' @seealso \code{\link{cv_gam}()} to score the model on spatial folds, and
#'   \code{\link{model_outcomes}()} to fit and score many outcomes.
#' @family model fitting
#' @examplesIf requireNamespace("mgcv", quietly = TRUE)
#' library(sf)
#' set.seed(1)
#' n <- 200
#' x <- runif(n); y <- runif(n); a <- rnorm(n)
#' surface <- sin(5 * x) + cos(4 * y)
#' dat <- st_as_sf(
#'   data.frame(x = 5e5 + 1000 * x, y = 5e6 + 1000 * y, a = a,
#'              cases = rpois(n, exp(0.5 + 0.4 * a + surface))),
#'   coords = c("x", "y"), crs = 32632
#' )
#' fit <- fit_gam_model(dat, "cases", "a", family = "poisson")
#' fit
#' coef(fit)                             # on the log scale
#' predict(fit, newdata = dat[1:3, ])    # expected counts
#' @export
fit_gam_model <- function(data_sf, response_var, predictor_vars,
                          family = NULL, smooth_vars = NULL, spatial_k = NULL,
                          engine = c("auto", "gam", "bam"),
                          num_threads = NULL, .already_prepped = FALSE, ...) {
  if (!requireNamespace("mgcv", quietly = TRUE))
    stop("fit_gam_model(): package 'mgcv' is required.", call. = FALSE)
  engine <- match.arg(engine)
  family <- .gam_family(family)

  dots <- names(list(...))
  taken <- intersect(dots, c("formula", "data", "method", "discrete",
                             "nthreads", "weights", "offset", "subset",
                             "na.action", "knots", "fit", "G"))
  if (length(taken))
    stop("fit_gam_model(): ", paste0("`", taken, "`", collapse = ", "),
         " cannot be passed through `...`; see `...` in ?fit_gam_model.",
         call. = FALSE)
  if (length(list(...)) && (is.null(dots) || any(!nzchar(dots))))
    stop("fit_gam_model(): every argument in `...` must be named.", call. = FALSE)

  own <- intersect(.gam_xy_names, c(response_var, predictor_vars))
  if (length(own))
    stop("fit_gam_model(): ", paste(sQuote(own, FALSE), collapse = " and "),
         " are the names this function gives the coordinates. Rename the ",
         "column(s).", call. = FALSE)
  bad <- setdiff(smooth_vars, predictor_vars)
  if (length(bad))
    stop("fit_gam_model(): `smooth_vars` names ",
         paste(sQuote(bad, FALSE), collapse = ", "),
         ", not among `predictor_vars`.", call. = FALSE)
  smooth_vars <- unique(as.character(smooth_vars))
  if (!is.null(spatial_k)) {
    .check_scalar(spatial_k, "spatial_k", "fit_gam_model", min = 4,
                  what = "a single whole number")
    if (spatial_k != round(spatial_k))
      stop("fit_gam_model(): `spatial_k` must be a whole number.", call. = FALSE)
  }

  # Before the preparation, which would report the type less usefully.  The
  # values are checked after it, on the rows it keeps.
  if (response_var[1L] %in% names(data_sf)) {
    y0 <- sf::st_drop_geometry(data_sf)[[response_var[1L]]]
    # prep_model_data() says what to do with a `units` column.
    if (!is.null(y0) && !inherits(y0, "units") && !all(is.na(y0)))
      .gam_check_response_type(y0, response_var, family)
  }
  dat <- if (isTRUE(.already_prepped)) data_sf else
    prep_model_data(data_sf = data_sf, response_var = response_var,
                    predictor_vars = predictor_vars, pointize = "auto")
  n_dropped <- as.integer(.get_row_record(dat, "dropped")$n %||% 0L)
  predictor_vars <- unique(predictor_vars)
  df0 <- sf::st_drop_geometry(dat)
  y   <- .gam_response(df0[[response_var]], response_var, family)
  n   <- length(y)

  crd   <- sf::st_coordinates(dat)[, 1:2, drop = FALSE]
  n_loc <- length(unique(complex(real = crd[, 1L], imaginary = crd[, 2L])))
  rng   <- apply(crd, 2L, range)
  span  <- max(rng[2L, ] - rng[1L, ])
  xy <- list(centre = as.numeric(colMeans(rng)),
             scale  = if (span > 0) span else 1)
  levels <- .bayes_predictor_levels(df0, predictor_vars)
  df <- .gam_frame(dat, predictor_vars, xy, levels)
  centres <- .gam_centres(df, setdiff(predictor_vars, names(levels)))
  for (cn in names(centres)) df[[cn]] <- df[[cn]] - centres[[cn]]

  one_lv <- names(levels)[vapply(levels, function(l) length(l$levels) < 2L,
                                 logical(1))]
  if (length(one_lv))
    stop(sprintf(paste0("fit_gam_model(): categorical predictor(s) %s have a ",
                        "single level in the usable rows, so they have no ",
                        "effect to estimate. Drop them."),
                 paste(sQuote(one_lv, FALSE), collapse = ", ")), call. = FALSE)
  cat_smooth <- intersect(smooth_vars, names(levels))
  if (length(cat_smooth))
    stop("fit_gam_model(): `smooth_vars` must be numeric; ",
         paste(sQuote(cat_smooth, FALSE), collapse = ", "),
         " is categorical.", call. = FALSE)

  # Coefficients spent before the surface: the parametric columns, and k - 1
  # for each smooth predictor.
  linear <- setdiff(predictor_vars, smooth_vars)
  p <- if (length(linear))
    ncol(stats::model.matrix(stats::reformulate(linear), df)) else 1L
  smooth_k <- vapply(smooth_vars, function(cn)
    min(10L, length(unique(df[[cn]]))), integer(1))
  if (any(smooth_k < 4L))
    stop("fit_gam_model(): ",
         paste(sQuote(smooth_vars[smooth_k < 4L], FALSE), collapse = ", "),
         " in `smooth_vars` has fewer than 4 distinct values, too few for a ",
         "smooth curve. Leave it linear.", call. = FALSE)
  p <- p + sum(smooth_k - 1L)

  room <- min(n_loc, n - p)
  if (is.null(spatial_k)) {
    spatial_k <- as.integer(min(100L, max(4L, n_loc %/% 3L), room))
    if (spatial_k < 4L)
      stop(sprintf(paste0("fit_gam_model(): %d row(s) at %d distinct location(s) ",
                          "are too few for a spatial surface beside %d other ",
                          "coefficient(s)."), n, n_loc, p), call. = FALSE)
  } else if (spatial_k > room) {
    stop(sprintf(paste0("fit_gam_model(): spatial_k = %d is more than the data ",
                        "allow: %d row(s) at %d distinct location(s), with %d ",
                        "other coefficient(s), take at most %d."),
                 as.integer(spatial_k), n, n_loc, p, as.integer(room)),
         call. = FALSE)
  }
  spatial_k <- as.integer(spatial_k)
  # One coordinate the same everywhere: mgcv stopped with "NA/NaN/Inf in
  # foreign function call (arg 1)".  A line at any other angle is fitted.
  if (any(rng[2L, ] == rng[1L, ]))
    stop("fit_gam_model(): the locations share one ",
         if (rng[2L, 1L] == rng[1L, 1L]) "x" else "y", " coordinate, so there ",
         "is no surface over two coordinates to fit. Use fit_gwr_model(), or ",
         "mgcv::gam() with the distance along the line as a smooth term.",
         call. = FALSE)

  # env = globalenv(): a formula carries its environment into saveRDS(), and
  # this frame holds the data.  mgcv finds s() in its own namespace.
  terms <- c(linear,
             if (length(smooth_vars))
               sprintf("s(%s, k = %d)", smooth_vars, smooth_k),
             sprintf("s(..x, ..y, k = %d)", spatial_k))
  fml <- stats::reformulate(terms, response = response_var, env = globalenv())
  df[[response_var]] <- y

  if (engine == "auto") engine <- if (n >= .GAM_BAM_MIN) "bam" else "gam"
  threads <- .sanitize_core_count(
    if (is.null(num_threads)) getOption("mc.cores", 1L) else num_threads)
  # Spelled out rather than do.call(), which would put the data in the call
  # the fit keeps.
  fit <- tryCatch(
    if (engine == "bam")
      mgcv::bam(fml, data = df, family = family, method = "fREML",
                discrete = .GAM_DISCRETE, nthreads = threads, ...)
    else
      mgcv::gam(fml, data = df, family = family, method = "REML", ...),
    error = function(e)
      stop(sprintf("fit_gam_model(): mgcv::%s() failed for response '%s': %s",
                   engine, response_var, conditionMessage(e)), call. = FALSE))

  sm  <- fit$smooth[[length(fit$smooth)]]
  edf <- sum(fit$edf[sm$first.para:sm$last.para])
  if (!isTRUE(.already_prepped) && edf > 0.9 * (spatial_k - 1L))
    .log_warn(paste0("fit_gam_model(): the spatial surface of '%s' uses %.1f of ",
                     "the %d degrees of freedom spatial_k = %d allows, so the ",
                     "basis may be too coarse. Refit with a larger spatial_k."),
              response_var, edf, spatial_k - 1L, spatial_k)

  new_spatial_fit(
    subclass = "gam_fit", engine = fit, formula = fml,
    response_var = response_var, predictor_vars = predictor_vars,
    data_sf = dat,
    info = list(
      # The family the caller chose; the engine's own name for nb() and tw()
      # has the estimated parameter in it.
      family             = family$family[1L],
      link               = family$link[1L],
      engine             = engine,
      smooth_vars        = smooth_vars,
      spatial_k          = spatial_k,
      spatial_edf        = edf,
      deviance_explained = .num1((fit$null.deviance - fit$deviance) /
                                   fit$null.deviance),
      converged          = isTRUE(fit$converged),
      coord_centre       = xy$centre,
      coord_scale        = xy$scale,
      predictor_levels   = levels,
      predictor_centre   = centres,
      n_dropped          = n_dropped
    )
  )
}


#' Cross-validate a spatial GAM
#'
#' \code{\link{cv_spatial}()} with \code{\link{fit_gam_model}()} as the
#' learner, so the folds, metrics and return value are the same as for every
#' other backend.
#'
#' @param data_sf An sf object with response, predictors and geometry.
#' @param response_var Response column name.
#' @param predictor_vars Predictor column names.
#' @param family The type of the response; see "Families" in
#'   \code{\link{fit_gam_model}()}.
#' @param folds,k,seed,block_size,auto_range,boundary,pointize,metrics Passed
#'   to \code{\link{cv_spatial}()}.
#' @param parallel Logical or positive integer: fit the folds in parallel, as
#'   in \code{\link{cv_spatial}()}.  Each fold then uses one thread unless
#'   \code{num_threads} is given.
#' @param ... Passed to \code{\link{fit_gam_model}()} on every fold:
#'   \code{smooth_vars}, \code{spatial_k} and so on.  A \code{spatial_k} left
#'   out is derived from each fold's training rows.
#' @return The \code{\link{cv_spatial}()} result.  Predictions and metrics
#'   are on the scale of the response.  A held-out row with a factor level
#'   that the fold's training rows lack is predicted as \code{NA}.
#' @seealso \code{\link{compare_models_cv}()} to score it beside the other
#'   backends.
#' @family cross-validation
#' @examplesIf requireNamespace("mgcv", quietly = TRUE)
#' library(sf)
#' set.seed(1)
#' n <- 200
#' x <- runif(n); y <- runif(n); a <- rnorm(n)
#' dat <- st_as_sf(
#'   data.frame(x = 5e5 + 1000 * x, y = 5e6 + 1000 * y, a = a,
#'              cases = rpois(n, exp(0.5 + 0.4 * a + sin(5 * x)))),
#'   coords = c("x", "y"), crs = 32632
#' )
#' folds <- make_folds(dat, k = 4, method = "block_kfold", seed = 1)
#' # Poisson deviance beside the built-in metrics.
#' dev <- function(y, yhat)
#'   c(deviance = mean(poisson()$dev.resids(y, yhat, rep(1, length(y)))))
#' cv_gam(dat, "cases", "a", family = "poisson", folds = folds,
#'        metrics = dev)$overall
#' @export
cv_gam <- function(data_sf, response_var, predictor_vars, family = NULL,
                   folds = NULL, k = 5, seed = 123, parallel = FALSE,
                   block_size = NULL, auto_range = FALSE, boundary = NULL,
                   pointize = "auto", metrics = NULL, ...) {
  if (!requireNamespace("mgcv", quietly = TRUE))
    stop("cv_gam(): package 'mgcv' is required.", call. = FALSE)
  # Resolved here, so a wrong family is one error and not one per fold.
  family <- .gam_family(family, "cv_gam")
  dots <- list(...)
  # Quietly: cv_spatial() resolves `parallel` again and says what it does.
  if (suppressMessages(.resolve_n_cores(parallel)) > 1L &&
      !("num_threads" %in% names(dots)))
    dots$num_threads <- 1L
  fit_fn <- function(train_sf)
    do.call(fit_gam_model,
            c(list(train_sf, response_var, predictor_vars, family = family,
                   .already_prepped = TRUE), dots))
  cv_spatial(data_sf, response_var, predictor_vars, fit_fn = fit_fn,
             folds = folds, k = k, seed = seed, boundary = boundary,
             pointize = pointize, block_size = block_size,
             auto_range = auto_range, parallel = parallel, metrics = metrics,
             .caller = "cv_gam")
}


# -----------------------------------------------------------------------------
# S3 methods
# -----------------------------------------------------------------------------

#' @rdname spatial_fit-predict
#' @export
predict.gam_fit <- function(object, newdata = NULL,
                            type = c("response", "link"), se.fit = FALSE, ...) {
  .check_dots(list(...), "predict.gam_fit")
  if (!requireNamespace("mgcv", quietly = TRUE))
    stop("predict.gam_fit(): package 'mgcv' is required.", call. = FALSE)
  type <- match.arg(type)
  if (!is.logical(se.fit) || length(se.fit) != 1L || is.na(se.fit))
    stop("predict.gam_fit(): `se.fit` must be TRUE or FALSE.", call. = FALSE)
  if (is.null(newdata)) {
    if (type == "response" && !se.fit) return(fitted(object))
    newdata <- object$data_sf
  }
  newdata <- .check_predict_newdata(newdata, object, "predict.gam_fit")

  # The steps of predict.bayesian_fit(), for the reasons given there: the
  # layer is read in x and y, rows without a location are emptied before the
  # move into the fit's CRS, and a row with a level the model was not fitted
  # with is NA with one warning.
  n_orig  <- nrow(newdata)
  newdata <- .empty_unlocated(.xy_if_mixed(newdata))
  newdata <- .replay_crs_assumption(newdata, object$data_sf, "predict.gam_fit")
  newdata <- ensure_projected(newdata, target_crs = .crs_or_null(object$data_sf))
  lv_chk  <- .bayes_unseen_levels(object, newdata)
  newdata <- .blank_unfitted(object, newdata, lv_chk$bad)
  if (any(lv_chk$unseen)) {
    .warn_classed(
      "spatialkit_new_levels",
      paste0("predict.gam_fit(): %d of %d row(s) of `newdata` carry a ",
             "level the model was not fitted with (%s). Their predictions ",
             "are NA; the other %d row(s) are predicted as usual."),
      sum(lv_chk$unseen), n_orig, paste(lv_chk$named, collapse = "; "),
      n_orig - sum(lv_chk$unseen))
  }
  newdata$..orig_row_id.. <- seq_len(n_orig)
  newdata <- prep_model_data(newdata, object$response_var,
                             object$predictor_vars, pointize = "auto",
                             require_response = FALSE)
  clean_idx <- seq_len(n_orig) %in% newdata$..orig_row_id..
  if (!any(clean_idx)) {
    .log_warn(paste0("predict.gam_fit(): every row of newdata was dropped as ",
                     "missing, non-finite or carrying an unfitted level; ",
                     "returning %d NA(s)."), n_orig)
    na <- rep(NA_real_, n_orig)
    return(if (se.fit) list(fit = na, se.fit = na) else na)
  }

  df <- .gam_frame(newdata, object$predictor_vars,
                   list(centre = object$info$coord_centre,
                        scale  = object$info$coord_scale),
                   object$info$predictor_levels, object$info$predictor_centre)
  # discrete = FALSE for a bam(): the default rounds the covariates of the
  # rows in the call, so a prediction depended on which rows shared it, and
  # predict_surface() on its chunk_size.
  p <- if (inherits(object$engine, "bam"))
    stats::predict(object$engine, newdata = df, type = type, se.fit = se.fit,
                   discrete = FALSE)
  else
    stats::predict(object$engine, newdata = df, type = type, se.fit = se.fit)
  back <- function(v) .expand_predictions(as.numeric(v), clean_idx, n_orig)
  if (se.fit) list(fit = back(p$fit), se.fit = back(p$se.fit)) else back(p)
}


#' @rdname spatial_fit-fitted
#' @export
fitted.gam_fit <- function(object, ...) {
  # A family with its own predict() (ziP()) keeps linear predictors in
  # fitted.values; for every other family they are expected values.
  e <- object$engine
  as.numeric(if (is.null(e$family$predict)) e$fitted.values
             else stats::predict(e, type = "response"))
}


#' @rdname spatial_fit-residuals
#' @export
residuals.gam_fit <- function(object, ...) {
  y <- sf::st_drop_geometry(object$data_sf)[[object$response_var]]
  as.numeric(y) - fitted(object)
}


#' @rdname spatial_fit-coef
#' @export
coef.gam_fit <- function(object, ...) {
  if (!requireNamespace("mgcv", quietly = TRUE))
    stop("coef.gam_fit(): package 'mgcv' is required.", call. = FALSE)
  sm  <- summary(object$engine, re.test = FALSE)
  tab <- sm$p.table
  cen <- object$info$predictor_centre
  cen <- cen[intersect(names(cen), rownames(tab))]
  if (length(cen) && "(Intercept)" %in% rownames(tab)) {
    # The intercept where the predictors as supplied are zero.
    w   <- c(1, -cen)
    at  <- c("(Intercept)", names(cen))
    est <- sum(w * tab[at, 1L])
    se  <- sqrt(max(0, drop(w %*% stats::vcov(object$engine)[at, at] %*% w)))
    z   <- est / se
    df  <- if (isTRUE(startsWith(colnames(tab)[3L], "t"))) sm$residual.df else Inf
    tab["(Intercept)", ] <- c(est, se, z, 2 * stats::pt(-abs(z), df))
  }
  tab
}


#' @rdname print.spatial_fit
#' @export
print.gam_fit <- function(x, ...) {
  cat("<Spatial GAM (mgcv)> spatial model fit\n")
  cat(sprintf("  Formula : %s\n", paste(deparse(x$formula), collapse = " ")))
  cat(sprintf("  Family  : %s (link = %s)\n", x$info$family, x$info$link))
  cat(sprintf("  n       : %d\n", x$n))
  cat(sprintf("  CRS     : %s\n", .fold_crs_label(x$data_sf)))
  cat(sprintf("  Surface : %.1f of at most %d degrees of freedom\n",
              x$info$spatial_edf, x$info$spatial_k - 1L))
  cat(sprintf("  Deviance explained: %.1f%%\n", 100 * x$info$deviance_explained))
  if (!isTRUE(x$info$converged))
    cat("  NOT CONVERGED: do not interpret this fit.\n")
  invisible(x)
}
