# =============================================================================
# Cross-validation error against block size: the error at each distance the
# blocks put between the held-out points and their training data, as a curve.
# =============================================================================

#' Cross-validate at a ladder of block sizes
#'
#' Runs [cv_spatial()] once per block size on a ladder of sizes, and by
#' default once with random folds as the reference, whose held-out points keep
#' most of their neighbours in the training data.  It returns the pooled
#' metric and its fold-to-fold spread at each size, with the estimated
#' autocorrelation range alongside.  The wider the blocks, the farther the
#' held-out points sit from their training data.  The rise of the curve with
#' block size measures the error at that distance from the data: how much
#' worse the model predicts a location the farther it lies from the
#' observations.  It is the error of a map only at locations that far from
#' the data, so the curve does not by itself say which size to report.  The
#' size to read is the one whose held-out distances match those of the
#' locations the model will predict at: [fold_separation()] with
#' `prediction_points` reads the folds of each size (the `$folds` of each
#' element of `attr(x, "results")`) against them.
#'
#' @section The fit budget:
#' Each block size is a full cross-validation, so the cost is
#' `length(block_sizes) * k` fits, plus `k` for the random reference.
#' `max_fits` caps that (default 60: room for up to eleven sizes at `k = 5`
#' plus the reference; the default six-size ladder at `k = 5` needs at most
#' 35).  A sweep that would run past the cap refuses to start, naming the
#' number of fits it would have needed; lower `n_sizes` or `k` to cut it
#' (with `block_sizes` supplied: pass fewer `block_sizes` or a smaller `k`),
#' or pass `include_random = FALSE` when the count includes the reference.
#' The random forest of the example takes seconds; a Bayesian `fit_fn` takes
#' minutes per fit, so raise `max_fits` with that in mind.
#'
#' @section The ladder:
#' When `block_sizes` is `NULL`, `n_sizes` values are log-spaced from a
#' twenty-fifth of the shorter side of the data's extent (of the longer side
#' when the points lie on one line parallel to an axis) to the largest size,
#' at most half that side, at which the grid still holds `k` blocks.  Half
#' the side gives a grid two blocks across, enough for `k` up to 4 and, for
#' larger `k`, on an extent long enough in the other direction; on a roughly
#' square extent at the default `k = 5` the top is about a third of the side.
#' Any size at which the grid would hold more than the 1,000,000 blocks
#' [make_folds()] will build is dropped; when that drops every size, the
#' sweep refuses and names the largest size whose grid holds `k` blocks, to
#' pass as `block_sizes`.  The count is of grid cells: on clustered data a
#' grid of `k` or more cells can have fewer than `k` that hold points, and
#' [make_folds()] then lowers `k` at that size, which the `k` column shows;
#' the sweep warns once, naming the sizes.  On an extent much longer than it
#' is wide every rung can fall below the autocorrelation range while longer
#' blocks would still fit `k` times along the longer side; the sweep warns
#' when that happens, and `block_sizes` is then the way to reach past the
#' range.
#'
#' Sizes are in the units of the CRS the folds are built in (the
#' `params$crs` of [make_folds()], metres for lon/lat input), and the
#' returned table records that CRS.  Each is the minimum block edge handed to
#' [make_folds()], which fits a whole number of cells across each axis of the
#' extent, so on an axis at least as long as the size the cells are somewhat
#' longer than it (up to just under twice as long).  An axis shorter than the
#' size is spanned by one row or column of cells, which are then shorter than
#' the size there.  The `block_width` and `block_height` columns give the
#' cells built at each size.
#'
#' @section Warnings raised once for the sweep:
#' Every size is a [cv_spatial()] on the same layer.  The warnings
#' [prep_model_data()] raises about that layer (class
#' `spatialkit_rows_dropped`, counting the incomplete rows dropped, and
#' `spatialkit_constant_predictor`) are raised once, not once per size.  With
#' a GWR learner, the two warnings in which `predict()` counts held-out
#' locations (`"spatialkit_gwr_not_estimable"` and
#' `"spatialkit_gwr_extrapolation"`) are raised once each, under this
#' function's name, with the totals over every size; the same rows are
#' predicted at every size, so a location can be counted once per size (see
#' [predict.gwr_fit()]).
#'
#' @section The plot:
#' `plot()` draws the curve as a \pkg{ggplot2} object: the pooled metric at
#' each block size asked for, the fold-to-fold range as a band, the
#' random-fold reference as a dashed line, and the estimated autocorrelation
#' range as a dotted vertical line.  The curve rises as the blocks widen
#' because the held-out points sit farther from their training data: its
#' height at a size is the error at that distance from the data, and the
#' error of a map only where the locations it predicts at sit that far from
#' the observations.  The caption says which way is better: higher for `R2`
#' and `Adj_R2`, closer to the nominal level for a `coverage_*` column (0.975
#' for `coverage_97.5`), since over-coverage is miscalibration too, and lower
#' for everything else.  `print()` shows the same results as a table.
#'
#' @param data_sf An sf layer with the response and the predictors.
#' @param response_var Name of the response column.
#' @param predictor_vars Character vector of predictor column names.
#' @param fit_fn A `function(train_sf)` returning a `spatial_fit`, as for
#'   [cv_spatial()]; see the example for wrapping a built-in backend.
#' @param block_sizes Optional numeric vector of block edge lengths to sweep,
#'   in the units of the CRS the folds are built in (plain numbers; a `units`
#'   object is refused).  Default `NULL`: the ladder described in the section
#'   "The ladder".  A size at which the grid would hold fewer than `k` blocks
#'   is not run, with a warning naming it and the largest size that still
#'   gives `k` blocks; if no size is left, the call is an error.
#' @param n_sizes Number of sizes in the default ladder.  Default 6.
#' @param k Folds per cross-validation.  Default 5.
#' @param metric Which column of `overall` to read.  Default `"RMSE"`.
#' @param include_random Also cross-validate with random folds, as the
#'   reference: the error of predicting among the samples, where each
#'   held-out point keeps most of its neighbours in the training data.
#'   Default `TRUE`.
#' @param max_fits The most model fits the sweep may run, the random
#'   reference included; a sweep that needs more refuses to start.  Default
#'   60.  See the section "The fit budget".
#' @param sac Optional `sac_range` from [estimate_sac_range()] to mark on the
#'   curve, or a single number in the units of the CRS the folds are built
#'   in.  An [estimate_sac_range()] result records the CRS it was fitted in;
#'   when that is not the sweep's, the range is converted to the sweep's
#'   units, with a warning.  Default `NULL`: estimated here from the
#'   response, detrended on `predictor_vars`, when \pkg{gstat} is installed.
#' @param seed Seed for the folds at every size, for each [cv_spatial()] run
#'   (which draws one seed per fold for `fit_fn`, so a learner that draws
#'   random numbers gives the same curve on every run), and for the range
#'   estimate when `sac` is `NULL`.  Default 123.
#' @param quiet Suppress the progress messages.  Default `FALSE`.
#' @param ... For `cv_block_size_sweep()`, passed to [cv_spatial()] at every
#'   size (`predict_args`, `p`, `parallel`, `metrics`, ...); `block_size`,
#'   `folds`, `k`, `seed` and `auto_range` are set here and cannot be passed.
#'   `boundary` and `pointize` shape the folds too, as they do in
#'   [cv_spatial()].  Ignored by `plot()`.
#' @param x A `block_size_sweep`, for `plot()`.
#' @return A data.frame of class `"block_size_sweep"` with one row per
#'   cross-validation: `block_size` (`NA` for the random reference),
#'   `method`, `blocks_used`, `k` (the folds built), `n_folds_succeeded`,
#'   `value` (the pooled metric), `fold_min`, `fold_max` and `fold_sd` (its
#'   spread across folds), and `block_width` and `block_height` (the width and
#'   height of the grid cells built at that size, `NA` for the random
#'   reference).  Attributes: `metric`, `sac_range` (the effective range, or
#'   `NA`), `crs`, `k` (the folds requested, which `print()` and `plot()`
#'   report), `n_fits` (the fits planned, which the `max_fits` check reads;
#'   `print()` and `plot()` count the fits made from the `k` column),
#'   `response_var`, and `results`, the full [cv_spatial()] result at every
#'   size.
#'
#'   `plot()` returns a `ggplot` object (see the section "The plot").
#' @family folds
#' @seealso [fold_separation()] to read the folds of each size against the
#'   locations a map will predict at, and [make_folds()] for the blocks.
#' @examplesIf requireNamespace("ranger", quietly = TRUE) && requireNamespace("gstat", quietly = TRUE)
#' library(sf)
#' set.seed(1)
#' n <- 200
#' x <- 5e5 + runif(n, 0, 1000); y <- 5e6 + runif(n, 0, 1000)
#' d <- as.matrix(dist(cbind(x, y)))
#' field <- as.numeric(t(chol(exp(-d / 100) + diag(1e-6, n))) %*% rnorm(n))
#' dat <- st_as_sf(data.frame(x = x, y = y, a = rnorm(n)), coords = c("x", "y"),
#'                 crs = 32632)
#' dat$z <- field + 0.5 * dat$a + rnorm(n, 0, 0.2)
#' rf_fn <- function(train_sf)
#'   fit_rf_model(train_sf, "z", "a", include_coords = TRUE, num_trees = 100,
#'                seed = 1)
#' sw <- cv_block_size_sweep(dat, "z", "a", fit_fn = rf_fn, k = 4, n_sizes = 4,
#'                           quiet = TRUE)
#' sw        # the curve as a table, with the random-fold reference
#'
#' # Dashed: the random-fold reference.  Dotted: the estimated
#' # autocorrelation range.
#' if (requireNamespace("ggplot2", quietly = TRUE)) plot(sw)
#' @export
cv_block_size_sweep <- function(data_sf, response_var, predictor_vars, fit_fn,
                                block_sizes = NULL, n_sizes = 6L, k = 5L,
                                metric = "RMSE", include_random = TRUE,
                                max_fits = 60L, sac = NULL, seed = 123L,
                                quiet = FALSE, ...) {
  # A tie of a neighbour search that the rounding of the coordinates can
  # have parted is said once, when the call returns (.tie_watch()).
  tie_end <- .tie_watch("cv_block_size_sweep", "data_sf")
  on.exit(tie_end(returnValue(tie_end), data_sf), add = TRUE)
  .msg <- function(...) if (!quiet) message(...)
  if (!inherits(data_sf, "sf"))
    stop("cv_block_size_sweep(): `data_sf` must be an sf object.", call. = FALSE)
  if (!is.function(fit_fn))
    stop("cv_block_size_sweep(): `fit_fn` must be a function(train_sf) returning a ",
         "spatial_fit, as for cv_spatial().", call. = FALSE)
  if (!is.character(metric) || length(metric) != 1L)
    stop("cv_block_size_sweep(): `metric` must be a single column name of `overall`.",
         call. = FALSE)
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k < 2 || k != round(k))
    stop("cv_block_size_sweep(): `k` must be a single whole number >= 2.", call. = FALSE)
  k <- as.integer(k)
  dots <- list(...)
  fixed <- intersect(names(dots), c("block_size", "folds", "k", "seed", "auto_range"))
  if (length(fixed))
    stop("cv_block_size_sweep(): ", paste(sQuote(fixed), collapse = ", "),
         " cannot be passed through `...`; the sweep sets them.", call. = FALSE)

  # The layer is prepared here, for the ladder, and again by cv_spatial() at
  # every size.  Each preparation finds the same incomplete rows and the same
  # constant predictors, so the warnings that report them are raised by the
  # first and not repeated by the others.
  end_run <- .once_per_run(.prep_warning_classes)
  on.exit(end_run(), add = TRUE)

  # The extent the ladder is built over, in the CRS the folds will use.
  # Stamped before preparation, so that the folds name rows of `data_sf`.
  if (!("..row_id" %in% names(data_sf))) data_sf$..row_id <- seq_len(nrow(data_sf))
  # Read as prep_model_data() reads them for the folds; the probe taken of
  # `data_sf` below has to hold the same IDs.
  data_sf <- .int64_row_ids(data_sf)
  .check_row_ids(data_sf$..row_id, "cv_block_size_sweep")
  # `boundary` and `pointize` for cv_spatial() shape the folds as well: rows
  # are placed at the points it fits them at, and the blocks are laid over
  # the boundary, as its own folds are.
  if (!is.null(dots[["boundary"]]))
    dots$boundary <- .cv_boundary_crs(dots[["boundary"]], "cv_block_size_sweep",
                                      data = data_sf)
  # Projected data keep their CRS here as they do in cv_spatial().
  pts <- prep_model_data(data_sf, response_var, predictor_vars,
                         .cv_prep_boundary(dots[["boundary"]], data_sf),
                         dots[["pointize"]] %||% "auto")
  fold_boundary <- .cv_boundary_crs(dots[["boundary"]], "cv_block_size_sweep", to = pts)
  .warn_global_distances(data_sf, pts, "cv_block_size_sweep", "The block sizes rest",
                         dots[["boundary"]])
  bb  <- sf::st_bbox(pts)
  crs_lbl <- .fold_crs_label(pts)
  if (is.na(crs_lbl)) crs_lbl <- "the data's CRS"
  w <- as.numeric(bb["xmax"] - bb["xmin"]); h <- as.numeric(bb["ymax"] - bb["ymin"])
  side <- min(w, h)
  # Points on one straight axis-parallel line have a zero side, and
  # make_folds() blocks them along the other one without complaint; the
  # sweep refused them as having "no extent".  Run the ladder along the line.
  if (is.finite(side) && side <= 0) side <- max(w, h)
  if (!is.finite(side) || side <= 0)
    stop("cv_block_size_sweep(): the data have no extent to build blocks over.",
         call. = FALSE)

  # The extent make_folds() lays its grid over: the boundary, when there is
  # one, in the CRS of the points and with them.  Which sizes hold k blocks,
  # and which need too many, is counted over it.  The default ladder is sized
  # by the points, which are what a fold holds.
  bb_all <- bb
  finest <- side / 25
  if (!is.null(fold_boundary)) {
    b <- sf::st_geometry(fold_boundary)
    if (!is.na(sf::st_crs(b)) && !is.na(sf::st_crs(pts)) &&
        sf::st_crs(b) != sf::st_crs(pts))
      b <- suppressWarnings(.transform_keep_unlocated(
        .follow_edges(b, sf::st_crs(pts), points = pts), sf::st_crs(pts)))
    over <- rbind(as.numeric(bb), as.numeric(sf::st_bbox(b)))
    bb_all[] <- c(min(over[, 1L], na.rm = TRUE), min(over[, 2L], na.rm = TRUE),
                  max(over[, 3L], na.rm = TRUE), max(over[, 4L], na.rm = TRUE))
    # A boundary far wider than the points: the ladder starts at the finest
    # size whose grid over it stays under the limit on blocks.
    finest <- max(finest, 1.01 * sqrt((bb_all[["xmax"]] - bb_all[["xmin"]]) *
      (bb_all[["ymax"]] - bb_all[["ymin"]]) / .block_max_cells))
  }

  default_ladder <- is.null(block_sizes)
  if (default_ladder) {
    if (!is.numeric(n_sizes) || length(n_sizes) != 1L || n_sizes < 1)
      stop("cv_block_size_sweep(): `n_sizes` must be a positive number.", call. = FALSE)
    # The top is the largest size, at most a hair under half the side, whose
    # grid still holds k cells.  Half the side itself is a 2 x 2 grid on a
    # roughly square extent, which at the default k = 5 holds too few cells,
    # so one rung in six was always dropped and the ladder stopped near 0.3
    # of the side, short of ranges that side / 3 blocks (a 3 x 3 grid) reach.
    # The hair keeps floor(side / bs) at 2 rather than a floating-point 1.
    top <- .sweep_largest_size_for_k(bb, k, cap = side / 2 * (1 - 1e-9))
    if (!is.finite(top)) top <- side / 2 * (1 - 1e-9)
    finest <- min(finest, top)
    block_sizes <- exp(seq(log(finest), log(top),
                           length.out = as.integer(n_sizes)))
    # exp(log(x)) is not x to the bit.  The bottom rung divides the shorter
    # side into exactly 25, so its last bits decided between 24 and 25 blocks
    # and moved with the unit; the ends are set exactly.
    block_sizes[1L] <- finest
    if (length(block_sizes) > 1L) block_sizes[length(block_sizes)] <- top
  } else {
    # A `units` object passes is.numeric() and then fails the comparison
    # inside the units package with a message that names no argument.
    if (inherits(block_sizes, "units") || !is.numeric(block_sizes) ||
        !length(block_sizes) || any(!is.finite(block_sizes)) || any(block_sizes <= 0))
      stop("cv_block_size_sweep(): `block_sizes` must be positive numbers, given as ",
           "plain numbers in ", crs_lbl, " units; got ",
           if (length(block_sizes)) paste(format(block_sizes), collapse = ", ")
           else "a value of length 0", ".", call. = FALSE)
    block_sizes <- sort(unique(as.numeric(block_sizes)))
  }
  bb <- bb_all
  w  <- as.numeric(bb["xmax"] - bb["xmin"]); h <- as.numeric(bb["ymax"] - bb["ymin"])
  # Every point on the curve is a k-fold CV of the same shape: drop the sizes
  # whose grid holds fewer than k blocks (make_folds() would lower k there).
  n_blocks <- vapply(block_sizes, function(bs) {
    d <- .block_dims_from_size(bb, bs); as.numeric(d$nx) * as.numeric(d$ny)
  }, numeric(1))
  # make_folds() refuses a grid of more than .block_max_cells blocks as a
  # likely unit mistake.  On a thin transect the default ladder, built from
  # the shorter side, starts far below that (0.08 m on a 6 km x 2 m layer:
  # 1.9 million blocks), and the sweep died there telling the user to check
  # the units of a `block_size` they never passed.  Drop those rungs of the
  # default ladder; sizes the caller chose are refused up front instead,
  # before any model is fitted, naming the argument they came from.
  too_fine <- n_blocks > .block_max_cells
  if (any(too_fine) && !default_ladder)
    stop(sprintf(paste0("cv_block_size_sweep(): `block_sizes` %s would each ",
                        "need a grid of more than %s blocks over the %s x %s ",
                        "extent (in %s units). Check that they are in those ",
                        "units."),
                 paste(signif(block_sizes[too_fine], 3), collapse = ", "),
                 format(.block_max_cells, big.mark = ",", scientific = FALSE),
                 signif(w, 3), signif(h, 3), crs_lbl), call. = FALSE)
  if (any(too_fine))
    .log_info("cv_block_size_sweep(): dropping %d block size(s) whose grid would exceed %s blocks: %s.",
              sum(too_fine), format(.block_max_cells, big.mark = ",", scientific = FALSE),
              paste(signif(block_sizes[too_fine], 3), collapse = ", "))
  ladder <- block_sizes
  dropped <- block_sizes[n_blocks < k]
  block_sizes <- block_sizes[n_blocks >= k & !too_fine]
  # Sizes the caller chose are not dropped behind a log line: the table would
  # simply lack rows that were asked for.  The default ladder's own rungs
  # (see @section The ladder) are the sweep's business and stay logged.  When
  # nothing is left, the error below says so instead.
  if (length(dropped) && !default_ladder && length(block_sizes)) {
    b_max <- .sweep_largest_size_for_k(bb, k)
    .warn_and_log(paste0("cv_block_size_sweep(): `block_sizes` %s give fewer ",
                         "than k = %d blocks over the %s x %s extent (in %s ",
                         "units) and were not run%s."),
                  paste(signif(dropped, 3), collapse = ", "), k,
                  signif(w, 3), signif(h, 3), crs_lbl,
                  if (is.finite(b_max))
                    sprintf("; the largest size whose grid holds k blocks is %s",
                            format(.signif_down(b_max)))
                  else "")
  } else if (length(dropped)) {
    .log_info("cv_block_size_sweep(): dropping %d block size(s) whose grid holds fewer than k = %d blocks: %s.",
              length(dropped), k, paste(signif(dropped, 3), collapse = ", "))
  }
  # On the default ladder the rungs fall out for holding too many blocks, not
  # too few: on a transect a hair wide every rung, built from the shorter
  # side, is below what make_folds() will build.  The refusal advised
  # "smaller `block_sizes`" to a caller who passed none, and smaller sizes
  # are refused; larger ones run.
  if (!length(block_sizes) && default_ladder && all(too_fine)) {
    b_max <- .sweep_largest_size_for_k(bb, k)
    stop(sprintf(paste0("cv_block_size_sweep(): every size of the default ladder ",
                        "(%s to %s) would need a grid of more than %s blocks over ",
                        "the %s x %s extent (in %s units), which make_folds() ",
                        "refuses. Pass larger `block_sizes`%s."),
                 format(signif(min(ladder), 3)), format(signif(max(ladder), 3)),
                 format(.block_max_cells, big.mark = ",", scientific = FALSE),
                 signif(w, 3), signif(h, 3), crs_lbl,
                 if (is.finite(b_max))
                   sprintf("; the largest size whose grid holds k = %d blocks is %s",
                           k, format(.signif_down(b_max)))
                 else ""), call. = FALSE)
  }
  if (!length(block_sizes))
    stop("cv_block_size_sweep(): no block size leaves at least k = ", k,
         " blocks over the extent (", signif(w, 3), " x ", signif(h, 3),
         "); pass ", if (default_ladder) "`block_sizes`" else "smaller `block_sizes`",
         " or a smaller `k`.", call. = FALSE)

  if (!identical(max_fits, Inf))
    .check_scalar(max_fits, "max_fits", "cv_block_size_sweep", min = 1)
  n_fits <- length(block_sizes) * k + if (isTRUE(include_random)) k else 0L
  # `n_sizes` is read only for the default ladder.  With `block_sizes`
  # supplied the refusal advised lowering it, which changed nothing; the
  # count there is cut by fewer sizes or a smaller k.  On either ladder the
  # random reference, when the count includes it, can be dropped.
  if (n_fits > max_fits)
    stop(sprintf(paste0("cv_block_size_sweep(): %d block sizes x %d folds%s = %d ",
                        "model fits, above the budget max_fits = %d. Raise ",
                        "`max_fits` if that cost is intended, or %s."),
                 length(block_sizes), k,
                 if (isTRUE(include_random)) sprintf(" + %d for the random reference", k) else "",
                 n_fits, as.integer(min(max_fits, .Machine$integer.max)),
                 if (default_ladder && isTRUE(include_random))
                   "lower `n_sizes` or `k`, or pass include_random = FALSE"
                 else if (default_ladder) "lower `n_sizes` or `k`"
                 else if (isTRUE(include_random))
                   "pass fewer `block_sizes`, a smaller `k` or include_random = FALSE"
                 else "pass fewer `block_sizes` or a smaller `k`"), call. = FALSE)

  # The autocorrelation range to mark: supplied, or estimated once here.
  sac_range <- NA_real_
  if (!is.null(sac)) {
    if (inherits(sac, "units"))
      stop("cv_block_size_sweep(): `sac` must be a plain number in ", crs_lbl,
           " units, or an estimate_sac_range() result; got ", format(sac), ".",
           call. = FALSE)
    sac_range <- suppressWarnings(as.numeric(sac)[1L])
    # The marker is drawn on an axis in the sweep's CRS.  A range estimated on
    # a copy of the layer in another CRS was drawn as it stood: a metre range
    # on a US-foot axis sat between the first two rungs instead of the third
    # and fourth, with the sweep's CRS printed beside it.
    from <- attr(sac, "crs")
    from <- if (is.null(from)) NULL else tryCatch(sf::st_crs(from), error = function(e) NULL)
    to   <- sf::st_crs(pts)
    if (is.finite(sac_range) && !is.null(from) && !is.na(from) && !is.na(to) &&
        from != to) {
      conv <- if (!isTRUE(sf::st_is_longlat(from)) && !isTRUE(sf::st_is_longlat(to)))
        .range_to_crs(sac_range, from, to, bb) else NA_real_
      if (is.finite(conv) && conv > 0) {
        .warn_and_log(paste0("cv_block_size_sweep(): `sac` was estimated in %s, ",
                             "not in %s where the block sizes are measured; its ",
                             "range %s has been converted to %s by measuring it at ",
                             "the centre of the data. Estimate the range on the ",
                             "layer passed here to mark it exactly."),
                      .fold_crs_label(from), crs_lbl, format(signif(sac_range, 4)),
                      format(signif(conv, 4)))
        sac_range <- conv
      } else {
        .warn_and_log(paste0("cv_block_size_sweep(): `sac` was estimated in %s, ",
                             "not in %s where the block sizes are measured, and ",
                             "could not be converted; its marker may be misplaced."),
                      .fold_crs_label(from), crs_lbl)
      }
    }
  } else if (requireNamespace("gstat", quietly = TRUE)) {
    est <- try(logger::with_log_threshold(
      estimate_sac_range(pts, response_var, predictor_vars = predictor_vars,
                         seed = seed),
      threshold = logger::FATAL, namespace = "spatialkit", index = 2), silent = TRUE)
    if (!inherits(est, "try-error")) sac_range <- suppressWarnings(as.numeric(est))
  }

  # The default ladder stops at half the SHORTER side at most.  On an
  # elongated extent that can leave every rung below the range while blocks
  # as long as the range would still give k blocks along the other side: on a
  # 10 km x 100 m corridor with a 1.7 km range the ladder ran from 4 to 50 m,
  # the curve stayed flat near the random-fold reference, and read as "no
  # leakage".  The ladder is kept (see @section The ladder); say what it
  # cannot show.  Since the ladder's top is the largest size up to half the
  # shorter side whose grid holds k cells, a range above it that still gives
  # k cells can only lie past half the shorter side.  The warning used to
  # call the top kept rung "half the shorter side" and quote the longer side
  # over k as the largest size that works, which on a square was below rungs
  # already run.
  if (default_ladder && length(sac_range) == 1L && is.finite(sac_range) &&
      sac_range > max(block_sizes)) {
    at_range <- .block_dims_from_size(bb, sac_range)
    if (as.numeric(at_range$nx) * as.numeric(at_range$ny) >= k)
      .warn_and_log(paste0("cv_block_size_sweep(): every block size in the ",
                           "default ladder (up to %s, over the %s x %s extent) ",
                           "is below the estimated autocorrelation range (%s), ",
                           "so the curve cannot show the rise past it. Blocks up ",
                           "to %s still give k = %d blocks (the largest size ",
                           "whose grid does); pass `block_sizes` reaching past ",
                           "the range."),
                    format(signif(max(block_sizes), 3)), signif(w, 3), signif(h, 3),
                    format(signif(sac_range, 4)),
                    format(.signif_down(.sweep_largest_size_for_k(bb, k))), k)
  }

  # The folds are built here, on the rows a model can use (as
  # compare_models_cv() does, and as the ladder was sized), so that make_folds()'s own record of the grid -- blocks_used, the
  # k actually built -- is to hand; cv_spatial() then runs on them.  No
  # response is handed to make_folds(): its leakage warning would fire at
  # every size below the range, and this sweep is that diagnostic drawn out.
  probe <- .fold_row_probe(data_sf)
  # make_folds() warns, with the class spatialkit_k_reduced, when it returns
  # fewer folds than asked.  In a sweep that can happen at several sizes (a
  # grid of k or more cells can have fewer than k that hold points), so the
  # warnings are caught here by class and raised once, after the last size,
  # naming the sizes; the `k` column carries the count at each.
  run_one <- function(bs, method) {
    f <- withCallingHandlers(
      if (identical(method, "random_kfold"))
        make_folds(pts, k = k, method = "random_kfold", seed = seed)
      else
        make_folds(pts, k = k, method = "block_kfold", block_size = bs, seed = seed,
                   boundary = fold_boundary),
      spatialkit_k_reduced = function(w) invokeRestart("muffleWarning"))
    f$params$row_probe <- probe
    args <- c(list(data_sf = data_sf, response_var = response_var,
                   predictor_vars = predictor_vars, fit_fn = fit_fn,
                   folds = f, k = k, seed = seed), dots)
    cv <- do.call(cv_spatial, args)
    ov <- as.data.frame(cv$overall)
    if (!(metric %in% names(ov)))
      stop(sprintf("cv_block_size_sweep(): '%s' is not a column of cv_spatial()$overall (available: %s).",
                   metric, paste(names(ov), collapse = ", ")), call. = FALSE)
    fm <- as.data.frame(cv$fold_metrics)
    fv <- if (metric %in% names(fm)) suppressWarnings(as.numeric(fm[[metric]])) else numeric(0)
    fv <- fv[is.finite(fv)]
    list(cv = cv, row = data.frame(
      block_size = bs, method = method,
      blocks_used = if (!is.null(f$params$blocks_used)) as.integer(f$params$blocks_used) else NA_integer_,
      k = as.integer(f$k),
      n_folds_succeeded = as.integer(cv$n_folds_succeeded),
      value = suppressWarnings(as.numeric(ov[[metric]][1L])),
      fold_min = if (length(fv)) min(fv) else NA_real_,
      fold_max = if (length(fv)) max(fv) else NA_real_,
      fold_sd  = if (length(fv) > 1L) .sd_any_size(fv) else NA_real_,
      # The cells built.  A whole number of them is fitted across each axis,
      # so they are 1 to under 2 times `block_size` on an axis at least that
      # long, and as long as the extent (shorter than `block_size`) on an
      # axis that is not.
      block_width  = as.numeric(f$params$block_width %||% NA_real_),
      block_height = as.numeric(f$params$block_height %||% NA_real_),
      stringsAsFactors = FALSE))
  }

  # A GWR learner counts, at every size, the held-out locations it cannot
  # estimate and those beyond the reach of a fold's fit, and cv_spatial()
  # raises each count once per cross-validation.  Collected over the sweep,
  # each is raised once, with the totals: the same rows are predicted at
  # every size, so a location can be counted once per size.
  rows <- list(); results <- list()
  .gwr_tally_predict_warnings({
    if (isTRUE(include_random)) {
      .msg("cv_block_size_sweep(): random folds (the reference) ...")
      one <- suppressMessages(run_one(NA_real_, "random_kfold"))
      results[["random_kfold"]] <- one$cv
      rows[[length(rows) + 1L]] <- one$row
    }
    for (bs in block_sizes) {
      .msg(sprintf("cv_block_size_sweep(): block size %s ...", format(signif(bs, 4))))
      one <- suppressMessages(run_one(bs, "block_kfold"))
      # Two sizes equal to six figures would share a key, and the second
      # would replace the first.
      key <- as.character(signif(bs, 6))
      if (key %in% names(results)) key <- format(bs, digits = 15)
      results[[key]] <- one$cv
      rows[[length(rows) + 1L]] <- one$row
    }
  }, caller = "cv_block_size_sweep", refits = TRUE)
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  fewer <- which(is.finite(out$k) & out$k < k)
  if (length(fewer))
    .warn_and_log(paste0("cv_block_size_sweep(): fewer than the k = %d folds ",
                         "asked for in %d of the %d cross-validations (%s), ",
                         "where fewer than %d blocks hold points. Those rows ",
                         "are not %d-fold results like the others; the `k` ",
                         "column gives the folds built. Pass `block_sizes` ",
                         "without those sizes, or a smaller `k`, to compare ",
                         "like with like."),
                  k, length(fewer), nrow(out),
                  paste(sprintf("%s: %d folds",
                                ifelse(is.na(out$block_size[fewer]), "random folds",
                                       paste("block size", format(signif(out$block_size[fewer], 4)))),
                                out$k[fewer]), collapse = "; "),
                  k, k)
  structure(out,
            metric = metric, sac_range = sac_range,
            crs = .fold_crs_label(pts), k = k, n_fits = n_fits,
            response_var = response_var, results = results,
            class = c("block_size_sweep", "data.frame"))
}


#' The largest block size whose grid still holds k cells
#'
#' The number of cells \code{.block_dims_from_size()} gives,
#' \code{max(1, floor(w / b * (1 + .TIE_TOL))) * max(1, floor(h / b * (1 +
#' .TIE_TOL)))}, only falls as \code{b}
#' grows, and changes only just above \code{b = w / i} or \code{b = h / j}
#' (at \code{w (1 + .TIE_TOL) / i}): a size at a breakpoint, or within
#' \code{.TIE_TOL} above it, gives \code{i} cells.  So the
#' largest \code{b <= cap} with at least \code{k} cells is \code{cap} itself or
#' one of those breakpoints.  Only \code{i} from \code{ceiling(w / cap)} to
#' \code{max(that, k)} can matter (at \code{b = w / i} there are at least
#' \code{i} cells, so \code{w / max(i0, k)} always qualifies), and likewise
#' for \code{j}.  Each candidate is taken a hair (\code{1e-9}) under its
#' breakpoint, which lands on the same count and keeps the size returned
#' below the breakpoint.
#'
#' @param bb A bbox.
#' @param k Required number of cells.
#' @param cap Largest size allowed.
#' @return A single number, or \code{NA} when the extent is empty.
#' @keywords internal
#' @noRd
.sweep_largest_size_for_k <- function(bb, k, cap = Inf) {
  w <- as.numeric(bb["xmax"] - bb["xmin"]); h <- as.numeric(bb["ymax"] - bb["ymin"])
  cells <- function(b) {
    d <- .block_dims_from_size(bb, b); as.numeric(d$nx) * as.numeric(d$ny)
  }
  if (is.finite(cap) && cap > 0 && cells(cap) >= k) return(cap)
  divs <- function(len) {
    if (!is.finite(len) || len <= 0) return(numeric(0))
    i0 <- max(1, ceiling(len / cap))
    len / seq(i0, max(i0, k)) * (1 - 1e-9)
  }
  cand <- c(divs(w), divs(h))
  cand <- cand[cand > 0 & cand <= cap]
  ok <- cand[vapply(cand, cells, numeric(1)) >= k]
  if (length(ok)) max(ok) else NA_real_
}


#' Round a length down to three significant figures
#'
#' For a size quoted as the largest that still works: rounding it up can take
#' it past the breakpoint, so a size copied from the message would fail.
#'
#' @param x A positive number.
#' @return A number no larger than \code{x}.
#' @keywords internal
#' @noRd
.signif_down <- function(x, digits = 3L) {
  if (!is.finite(x) || x <= 0) return(x)
  p <- 10^(floor(log10(x)) - digits + 1L)
  floor(x / p) * p
}


#' Which direction is better for a swept metric
#'
#' Read by the plot's caption.  R-squared is better higher, and the error
#' metrics lower.  An interval coverage is neither: one that covers more
#' than its nominal level is as miscalibrated as one that covers less, so a
#' \code{coverage_*} column is read by its closeness to the level in its
#' name.  The name is parsed rather than matched, because the level can be
#' written at any precision (\code{coverage_97.5} for 0.975); only
#' \code{coverage_50}, \code{coverage_80} and \code{coverage_95} were
#' recognised, and as higher-is-better.
#'
#' @param metric Column name of \code{overall}.
#' @return A phrase, e.g. \code{"lower is better"}.
#' @keywords internal
#' @noRd
.sweep_better <- function(metric) {
  if (grepl("^coverage_", metric)) {
    lvl <- suppressWarnings(as.numeric(sub("^coverage_", "", metric))) / 100
    return(if (length(lvl) == 1L && is.finite(lvl) && lvl > 0 && lvl < 1)
      sprintf("closer to %s is better", format(lvl))
    else "closer to the nominal level is better")
  }
  if (metric %in% c("R2", "Adj_R2")) "higher is better" else "lower is better"
}


#' The fits a sweep made
#'
#' The sum of the \code{k} column: the folds built at each size, and once
#' for the random reference.  \code{attr(x, "n_fits")} is the count planned
#' before any fold was built, which the \code{max_fits} check reads; a size
#' whose grid has fewer than \code{k} cells holding points builds fewer.
#'
#' @param x A \code{block_size_sweep}.
#' @return A single integer.
#' @keywords internal
#' @noRd
.sweep_fits_made <- function(x) as.integer(sum(x$k, na.rm = TRUE))


#' Re-express a length measured in one projected CRS in another
#'
#' Transforms two unit segments of length \code{r} (east-west and
#' north-south), laid at the centre of \code{bb}, from \code{from} to
#' \code{to}, and returns their mean length there.  Exact when the two CRSs
#' differ only in their linear unit; an approximation, good near the centre
#' of the data, when the projections differ.
#'
#' @param r Length in \code{from}'s units.
#' @param from,to Projected \code{crs} objects.
#' @param bb A bbox in \code{to}.
#' @return A single number, or \code{NA} when the transform fails.
#' @keywords internal
#' @noRd
.range_to_crs <- function(r, from, to, bb) {
  tryCatch({
    ctr <- sf::st_sfc(sf::st_point(c(mean(as.numeric(bb[c("xmin", "xmax")])),
                                     mean(as.numeric(bb[c("ymin", "ymax")])))),
                      crs = to)
    a <- sf::st_coordinates(sf::st_transform(ctr, from))[1L, 1:2]
    seg <- sf::st_transform(sf::st_sfc(sf::st_point(a), sf::st_point(a + c(r, 0)),
                                       sf::st_point(a + c(0, r)), crs = from), to)
    xy <- sf::st_coordinates(seg)[, 1:2, drop = FALSE]
    mean(c(sqrt(sum((xy[2L, ] - xy[1L, ])^2)), sqrt(sum((xy[3L, ] - xy[1L, ])^2))))
  }, error = function(e) NA_real_)
}


#' @export
print.block_size_sweep <- function(x, ...) {
  metric <- attr(x, "metric"); r <- attr(x, "sac_range")
  # `[` keeps the class.  A column subset such as `x[, 1:3]` loses the
  # attributes this header is built from and the columns the table below
  # selects, so it used to fail on `is.finite(NULL)`.  Print what is left as a
  # plain table instead; knitr calls print() on a data frame unasked, so this
  # path is reachable from a document.  (A row subset keeps everything and
  # prints normally.)
  needed <- c("block_size", "method", "blocks_used", "k", "n_folds_succeeded",
              "value", "fold_min", "fold_max")
  if (is.null(metric) || !all(needed %in% names(x))) {
    cat("Block-size sweep (subset; the run summary is not carried by a subset)\n\n")
    print(as.data.frame(unclass(x)), row.names = FALSE)
    return(invisible(x))
  }
  # The fits made: the folds built at each size, from the `k` column.
  # attr(x, "n_fits") is the count planned before any fold was built; it
  # exceeds the fits made when a size builds fewer than k folds.
  cat(sprintf("Cross-validation %s against block size (%d fits, k = %d, sizes in %s)\n",
              metric, .sweep_fits_made(x), attr(x, "k"), attr(x, "crs") %||% "CRS units"))
  if (is.finite(r)) cat(sprintf("  estimated autocorrelation range: %s\n", .fmt_len(r)))
  else cat("  autocorrelation range: not identified\n")
  df <- as.data.frame(x)
  df$block_size <- ifelse(is.na(df$block_size), "random", format(signif(df$block_size, 4)))
  # No method column: block_size already reads "random" for the reference.
  # With it and the long n_folds_succeeded header the table ran past 80
  # columns and fold_max wrapped onto a block of its own.
  tab <- df[, c("block_size", "blocks_used", "k", "n_folds_succeeded",
                "value", "fold_min", "fold_max")]
  names(tab)[names(tab) == "n_folds_succeeded"] <- "folds_ok"
  print(tab, row.names = FALSE, digits = 4)
  invisible(x)
}


#' @rdname cv_block_size_sweep
#' @export
plot.block_size_sweep <- function(x, ...) {
  .need_ggplot("plot.block_size_sweep()")
  df <- as.data.frame(x)
  metric <- attr(x, "metric"); r <- attr(x, "sac_range")
  needed <- c("block_size", "method", "value", "fold_min", "fold_max")
  if (is.null(metric) || !all(needed %in% names(x)))
    stop("plot.block_size_sweep(): this is a column subset of a sweep, which ",
         "does not carry what the plot is drawn from. Plot the whole result.",
         call. = FALSE)
  blk <- df[df$method == "block_kfold" & is.finite(df$value), , drop = FALSE]
  if (!nrow(blk))
    stop("plot.block_size_sweep(): no block size produced a finite metric.", call. = FALSE)
  rnd <- df[df$method == "random_kfold" & is.finite(df$value), , drop = FALSE]
  # The CRS's linear unit, not its identifier ("EPSG:32632, log scale").
  unit <- .crs_unit_short(attr(x, "crs"))
  if (is.na(unit)) unit <- "CRS units"

  p <- ggplot2::ggplot(blk, ggplot2::aes(x = .data$block_size, y = .data$value))
  if (any(is.finite(blk$fold_min) & is.finite(blk$fold_max)))
    p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$fold_min, ymax = .data$fold_max),
                                  fill = "#2166AC", alpha = 0.12)
  p <- p + ggplot2::geom_line(colour = "#2166AC") +
    ggplot2::geom_point(colour = "#2166AC", size = 2.5)
  if (nrow(rnd))
    p <- p + ggplot2::geom_hline(yintercept = rnd$value[1L], linetype = "dashed",
                                 colour = "grey40")
  if (is.finite(r))
    p <- p + ggplot2::geom_vline(xintercept = r, linetype = "dotted", colour = "#B2182B")
  p + ggplot2::scale_x_log10() +
    ggplot2::labs(
      title = sprintf("Cross-validated %s against block size", metric),
      subtitle = if (is.finite(r))
        sprintf("Estimated autocorrelation range %s (dotted)", .fmt_len(r))
      else "Autocorrelation range not identified; no marker drawn",
      caption = paste(c(
        if (nrow(rnd)) sprintf("Dashed: random folds, %s = %.3g", metric, rnd$value[1L]),
        sprintf("Band: fold-to-fold range; %s%d folds per size, %d fits in total; %s",
                if (all(is.finite(df$k) & df$k == attr(x, "k"))) "" else "up to ",
                attr(x, "k"), .sweep_fits_made(x), .sweep_better(metric))),
        collapse = "\n"),
      x = sprintf("Smallest block edge asked for (%s, log scale)", unit),
      y = metric) +
    ggplot2::theme_minimal()
}
