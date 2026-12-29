# =============================================================================
# Diagnostic plots: the curve behind a chosen point, the folds behind a pooled
# number, the distribution behind a count.  Every function here draws data the
# package already returns; nothing is recomputed.
# =============================================================================

# -----------------------------------------------------------------------------
# 9.1  Per-fold metric strip
# -----------------------------------------------------------------------------

#' Plot one cross-validation metric fold by fold
#'
#' One pooled RMSE can come from the same error in every fold or from small
#' errors in most folds and a large one in a single fold (a model that
#' works, and a model that fails in one block), and the pooled number cannot
#' tell the two apart.  This draws the
#' metric of each fold as a point, sized by the number of held-out
#' predictions the fold contributed, with the pooled value from
#' \code{overall} as a horizontal line, so the spread behind the number is
#' visible.  A \code{\link{compare_models_cv}()} result draws one panel per
#' model on a shared scale, folds aligned, which is the comparison the shared
#' fold set was built for.
#'
#' Any column of \code{fold_metrics} can be drawn, including a backend's
#' extras (\code{bandwidth}, \code{CRPS}, \code{coverage_95}) and columns a
#' \code{metrics} function added.  A column that is \code{NA} in every fold is
#' refused with a message saying why rather than drawn as an empty panel:
#' \code{Adj_R2} is \code{NA} for every backend unless \code{p} was passed to
#' \code{cv_spatial()}, by design.  The pooled line is drawn from
#' \code{overall} when it carries the metric, from
#' \code{predictive_coverage} for \code{cv_bayes()}'s coverage and CRPS
#' columns, and not at all for a per-fold extra that has no pooled
#' counterpart (a bandwidth) or for a count (\code{n_pred},
#' \code{n_MAPE}, \code{n_SMAPE}), whose \code{overall} value is the
#' total over the folds; the caption says which.  A model with no finite
#' per-fold value gets no panel and no pooled line, and the caption
#' names it.
#'
#' @param cv The list returned by \code{\link{cv_spatial}()},
#'   \code{\link{cv_gwr}()}, \code{\link{cv_bayes}()}, \code{\link{cv_rf}()}
#'   or \code{\link{compare_models_cv}()}.
#' @param metric Character(1) naming a column of \code{fold_metrics} (or of
#'   \code{by_fold}).  Default \code{"RMSE"}.
#' @param ... Not used.
#' @return A \code{ggplot} object.
#' @seealso \code{\link{cv_spatial}()} and \code{\link{compare_models_cv}()},
#'   which make the results.
#' @family cross-validation
#' @examplesIf requireNamespace("ranger", quietly = TRUE) && requireNamespace("ggplot2", quietly = TRUE)
#' library(sf)
#' set.seed(1)
#' n <- 150
#' dat <- st_as_sf(
#'   data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000),
#'              a = rnorm(n)),
#'   coords = c("x", "y"), crs = 32632
#' )
#' dat$z <- 2 * dat$a + 0.003 * (st_coordinates(dat)[, 1] - 5e5) +
#'   rnorm(n, 0, 0.5)
#' cv <- cv_rf(dat, "z", "a", k = 5, num_trees = 100)
#' plot_cv_metrics(cv, "RMSE")
#' @export
plot_cv_metrics <- function(cv, metric = "RMSE", ...) {
  .need_ggplot("plot_cv_metrics()")
  if (!is.character(metric) || length(metric) != 1L || !nzchar(metric))
    stop("plot_cv_metrics(): `metric` must be a single column name.", call. = FALSE)

  # One shape for the two inputs: a per-fold frame with a `model` column, and
  # a one-row-per-model overall frame.
  if (is.list(cv) && !is.null(cv$by_fold) && !is.null(cv$overall) &&
      "model" %in% names(cv$overall)) {
    fm <- as.data.frame(cv$by_fold)
    ov <- as.data.frame(cv$overall)
    pooled <- .pooled_metric_by_model(cv, ov, metric)
    what <- "compare_models_cv()"
  } else if (is.list(cv) && !is.null(cv$fold_metrics) && !is.null(cv$overall)) {
    fm <- as.data.frame(cv$fold_metrics)
    fm$model <- rep("model", nrow(fm))
    ov <- as.data.frame(cv$overall)
    pooled <- data.frame(model = "model",
                         value = .pooled_metric_one(cv, ov, metric),
                         stringsAsFactors = FALSE)
    what <- "cv_*()"
  } else {
    stop("plot_cv_metrics(): `cv` must be the list returned by cv_spatial(), ",
         "cv_gwr(), cv_bayes(), cv_rf() or compare_models_cv().", call. = FALSE)
  }

  if (!nrow(fm))
    stop("plot_cv_metrics(): the result has no per-fold metrics; every fold ",
         "failed, so there is nothing to draw (see n_folds_succeeded).",
         call. = FALSE)
  if (!(metric %in% names(fm)))
    stop(sprintf(paste0("plot_cv_metrics(): '%s' is not a column of the per-fold ",
                        "metrics. Available: %s."),
                 metric, paste(setdiff(names(fm), c("fold", "model")), collapse = ", ")),
         call. = FALSE)
  v <- suppressWarnings(as.numeric(fm[[metric]]))
  if (!any(is.finite(v))) {
    why <- if (identical(metric, "Adj_R2"))
      " It is NA for every backend unless `p` was passed to cv_spatial(), by design."
    else if (grepl("^coverage_|^CRPS$", metric))
      " The posterior predictive draws that give it may have failed in every fold (compute_pred_intervals = FALSE gives the same)."
    else ""
    stop(sprintf("plot_cv_metrics(): '%s' is NA in every fold, so there is nothing to draw.%s",
                 metric, why), call. = FALSE)
  }

  df <- data.frame(model = as.character(fm$model), fold = fm$fold, value = v,
                   n_pred = if ("n_pred" %in% names(fm)) as.numeric(fm$n_pred) else NA_real_,
                   stringsAsFactors = FALSE)
  df <- df[is.finite(df$value), , drop = FALSE]
  df$fold <- factor(df$fold, levels = sort(unique(df$fold)))
  df$model <- factor(df$model, levels = unique(df$model))
  # A model with no finite per-fold value has no panel.  factor() turned its
  # pooled row into NA, which the finite-value filter kept, so its line was
  # drawn in another model's panel or in a third panel labelled NA.
  # A model is named as not drawn whether or not it has a pooled value: RF's
  # `bandwidth` is NA in every fold and in `overall`, and it vanished
  # unmentioned.
  pooled$model <- as.character(pooled$model)
  no_folds <- unique(pooled$model[!(pooled$model %in% levels(df$model))])
  pooled$model <- factor(pooled$model, levels = levels(df$model))
  pooled <- pooled[!is.na(pooled$model) & is.finite(pooled$value), , drop = FALSE]

  n_models <- nlevels(df$model)
  title <- sprintf("%s by fold", metric)
  caption <- if (nrow(pooled))
    "Dashed line: the pooled value (overall)"
  else if (metric %in% .cv_count_metrics)
    sprintf("No pooled value: %s is a count per fold; overall holds the total", metric)
  else
    sprintf("No pooled value: %s is a per-fold quantity with no counterpart in overall", metric)
  # ggplot2 draws a caption as plain text, so no Markdown backticks here.
  if (length(no_folds))
    caption <- paste0(caption, sprintf("\nNot drawn: %s (no finite per-fold %s)",
                                       paste(no_folds, collapse = ", "), metric))

  size_aes <- if (any(is.finite(df$n_pred))) ggplot2::aes(size = .data$n_pred) else NULL
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$fold, y = .data$value))
  if (nrow(pooled))
    p <- p + ggplot2::geom_hline(data = pooled, ggplot2::aes(yintercept = .data$value),
                                 linetype = "dashed", colour = "#B2182B")
  p <- p + ggplot2::geom_point(mapping = size_aes, alpha = 0.8) +
    ggplot2::scale_size_continuous(name = "Held-out rows", range = c(1.5, 5)) +
    ggplot2::labs(title = title, x = "Fold", y = metric, caption = caption) +
    ggplot2::theme_minimal()
  # A compare_models_cv() result is faceted even when one model is left, so
  # the strip still says which model the points are.
  if (n_models > 1L || identical(what, "compare_models_cv()"))
    # One panel per model, stacked on a shared fold axis, with room between
    # the panels and a full-size strip label (see .plot_sweep() for why).
    p <- p + ggplot2::facet_wrap(~ model, ncol = 1L, scales = "fixed") +
      ggplot2::theme(panel.spacing.y = ggplot2::unit(1.1, "lines"),
                     strip.text = ggplot2::element_text(size = ggplot2::rel(1)))
  p
}

# Count columns of `overall` that are totals over the folds: overall$n_pred,
# n_MAPE and n_SMAPE count the pooled prediction rows, so each is the SUM of
# the per-fold counts, not a pooled value on the per-fold scale.  Drawn as
# the pooled line, n_pred sat at 150 against folds of 30.
.cv_count_metrics <- c("n_pred", "n_MAPE", "n_SMAPE")

#' The pooled value of a metric for a single cv_*() result
#' @keywords internal
#' @noRd
.pooled_metric_one <- function(cv, ov, metric) {
  if (metric %in% .cv_count_metrics) return(NA_real_)
  if (nrow(ov) >= 1L && metric %in% names(ov)) {
    val <- suppressWarnings(as.numeric(ov[[metric]][1L]))
    if (is.finite(val)) return(val)
  }
  pc <- cv$predictive_coverage
  if (is.list(pc)) {
    key <- if (identical(metric, "CRPS")) "mean_CRPS" else metric
    if (!is.null(pc[[key]])) return(suppressWarnings(as.numeric(pc[[key]])))
  }
  NA_real_
}

#' The pooled values of a metric per model for a compare_models_cv() result
#' @keywords internal
#' @noRd
.pooled_metric_by_model <- function(cmp, ov, metric) {
  models <- as.character(ov$model)
  vals <- vapply(seq_along(models), function(i) {
    if (metric %in% .cv_count_metrics) return(NA_real_)
    if (metric %in% names(ov)) {
      v <- suppressWarnings(as.numeric(ov[[metric]][i]))
      if (is.finite(v)) return(v)
    }
    # The Bayesian row's coverage and CRPS are in `overall` since 3.3; an
    # older result, or a per-fold extra, may still be reachable through the
    # backend's own list.
    sub <- switch(models[i], GWR = cmp$gwr_cv, Bayesian = cmp$bayes_cv,
                  RF = cmp$rf_cv, GAM = cmp$gam_cv, NULL)
    if (is.list(sub) && !is.null(sub$overall))
      return(.pooled_metric_one(sub, as.data.frame(sub$overall), metric))
    NA_real_
  }, numeric(1))
  data.frame(model = models, value = vals, stringsAsFactors = FALSE)
}


# -----------------------------------------------------------------------------
# 9.2  Area-of-applicability dissimilarity distribution
# -----------------------------------------------------------------------------

#' Plot the dissimilarity distribution behind an area of applicability
#'
#' Draws the dissimilarity index of the prediction locations against that of
#' the training data, with the threshold marked, so you can see whether the
#' prediction set sits well inside, near the threshold or outside.
#' \code{n_outside} gives only how many prediction locations fall outside
#' the area of applicability, not how close to the threshold the rest sit or
#' how far outside the outsiders are.  The
#' training DI is cross-validated over the \code{folds} passed to
#' \code{\link{area_of_applicability}()}, or without them is each training
#' point's distance to its nearest other training point; the legend and the
#' caption say which.  The training curve is the reference the threshold was
#' derived from: the threshold is the largest training DI inside an outlier
#' fence, so the curve reaches it exactly when no training value was fenced
#' off and runs past it, by the tail the fence removed, when some were.
#' A prediction location outside on a predictor dropped for having no
#' training variance, or under \code{categorical = "indicator"} on a level no
#' training row has, has \code{DI = Inf}: it counts in the prediction curve,
#' which then tops out below 1, and the caption says how many are off the
#' axis.  A location with a missing predictor (\code{DI = NA}) is neither
#' inside nor outside; it is left out of the curve and the caption counts it.
#'
#' When location has an index of its own (a \code{gwr_fit}, a
#' \code{bayesian_fit}, a forest fitted with \code{include_coords = TRUE},
#' or \code{coords = "yes"}; see \code{\link{area_of_applicability}()}), the
#' curves and the dashed line are the predictor index alone (for the forest,
#' its \code{..x} and \code{..y} columns included).  The subtitle then counts
#' three things: the locations beyond the predictor threshold, those beyond
#' the location threshold, and those outside the area of applicability, which
#' is either.
#'
#' @param x An \code{aoa} object from \code{\link{area_of_applicability}()}.
#' @param type \code{"ecdf"} (default), the two empirical distribution
#'   functions on one axis, or \code{"histogram"}, the prediction DI as bars
#'   with the training DI as an outline.
#' @param ... Not used.
#' @return A \code{ggplot} object.
#' @seealso \code{\link{area_of_applicability}()}, which makes the object, and
#'   \code{\link{print.aoa}()}.
#' @family prediction
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(sf)
#' set.seed(2)
#' n <- 200
#' train <- st_as_sf(
#'   data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000),
#'              a = rnorm(n), b = rnorm(n)),
#'   coords = c("x", "y"), crs = 32632)
#' train$z <- train$a - train$b + rnorm(n, 0, 0.3)
#' # Prediction locations whose predictor `a` drifts beyond the training range.
#' new <- st_as_sf(
#'   data.frame(x = 5e5 + runif(100, 0, 1000), y = 5e6 + runif(100, 0, 1000),
#'              a = rnorm(100, mean = 2), b = rnorm(100)),
#'   coords = c("x", "y"), crs = 32632)
#' aoa <- area_of_applicability(new, train_sf = train, predictor_vars = c("a", "b"))
#' plot(aoa)                     # the two ECDFs
#' plot(aoa, type = "histogram")
#' @export
plot.aoa <- function(x, type = c("ecdf", "histogram"), ...) {
  .need_ggplot("plot.aoa()")
  type <- match.arg(type)
  if (!inherits(x, "aoa") || is.null(x$aoa) || !("DI" %in% names(x$aoa)))
    stop("plot.aoa(): `x` must be the object returned by area_of_applicability().",
         call. = FALSE)
  di_all <- suppressWarnings(as.numeric(sf::st_drop_geometry(x$aoa)$DI))
  di_tr  <- suppressWarnings(as.numeric(x$train_DI))
  thr    <- as.numeric(x$threshold)
  # DI = Inf is a row outside on a predictor dropped for having no training
  # variance: definitively outside, but not on any axis.  Filtering it out
  # with the NA rows made the prediction curve reach 1 over the finite rows,
  # so it read as nearly everything inside while the subtitle counted those
  # rows outside.  They stay in the curve's denominator and the caption
  # names them; NA rows (a missing predictor) are neither inside nor outside.
  n_inf  <- sum(is.infinite(di_all))
  n_na   <- sum(is.na(di_all))
  di_new <- di_all[is.finite(di_all)]
  di_tr  <- di_tr[is.finite(di_tr)]
  n_all  <- x$n_new %||% length(di_all)
  # What DI = Inf means for this result: a dropped predictor, and under
  # categorical = "indicator" also a level no training row has, which is how
  # print.aoa() words it.  A row on an unseen level was captioned "outside
  # on a dropped predictor".
  unseen_level <- length(x$categorical_vars) > 0L &&
    identical(x$params$categorical, "indicator")
  if (!length(di_new)) {
    if (n_inf == 0L)
      stop("plot.aoa(): no finite dissimilarity index at any prediction location ",
           "(every row had a missing or non-finite predictor).", call. = FALSE)
    stop(sprintf(paste0("plot.aoa(): no finite dissimilarity index to plot: %d of ",
                        "%d prediction locations are outside on %sa predictor dropped ",
                        "for having no training variance (DI = Inf)%s."),
                 n_inf, n_all,
                 if (unseen_level) "a level no training row has, or on " else "",
                 if (n_na) sprintf(" and %d %s a missing predictor (DI = NA)", n_na,
                                   if (n_na == 1L) "has" else "have")
                 else ""), call. = FALSE)
  }

  # Without folds the training DI is each point's distance to its nearest
  # other training point, not a cross-validated one; a legend hard-coded to
  # "cross-validated" contradicted the caption beneath it.
  tr_set <- if (isTRUE(x$params$folds_supplied)) "Training (cross-validated)"
    else "Training (nearest other training point)"
  df <- rbind(
    data.frame(set = "Prediction locations", DI = di_new, stringsAsFactors = FALSE),
    if (length(di_tr)) data.frame(set = tr_set, DI = di_tr,
                                  stringsAsFactors = FALSE)
  )
  df$set <- factor(df$set, levels = c(tr_set, "Prediction locations"))

  # Where the prediction set sits relative to the threshold: the fraction
  # inside, and how close the inside ones run to the edge.
  q_in <- if (any(di_new <= thr)) stats::quantile(di_new[di_new <= thr], 0.9) / thr else NA_real_
  # Both of these ran past the right edge of the figure at the width a help
  # page and a vignette draw it, so each is broken where it reads naturally.
  #
  # The count beside "(DI > threshold)" is of the predictor index.  With a
  # location index `n_outside` is the rows outside on EITHER index, so it is
  # not that count: a GWR result with 10 of 100 rows beyond the predictor
  # threshold and all 100 beyond the location threshold read "100 of 100
  # prediction locations outside (DI > 0.017)", then "90% of those inside".
  # `n_outside_predictors` is the count the threshold belongs to; an object
  # from before it existed has no location index, and its `n_outside` is it.
  loc     <- x$location
  has_loc <- is.list(loc)
  n_out_pred <- x$n_outside_predictors %||% x$n_outside %||%
    (sum(di_new > thr) + n_inf)
  subtitle <- if (has_loc)
    sprintf(paste0("%d of %d prediction locations outside on the predictors ",
                   "(DI > %.3g)\n%d outside on location; %d outside the AOA ",
                   "(either)%s"),
            n_out_pred, n_all, thr, loc$n_outside %||% NA_integer_,
            x$n_outside %||% NA_integer_,
            if (is.finite(q_in))
              sprintf(paste0("\n90%% of those inside on the predictors sit ",
                             "below %.0f%% of that threshold"), 100 * q_in)
            else "")
  else sprintf(
    "%d of %d prediction locations outside (DI > %.3g)%s",
    n_out_pred, n_all, thr,
    if (is.finite(q_in))
      sprintf("\n90%% of those inside sit below %.0f%% of the threshold", 100 * q_in)
    else "")
  # .aoa_folds_label() is phrased for print()'s parenthesis ("from fold
  # labels; method unknown"), which read "over from fold labels; method
  # unknown folds" spliced in here.  Without folds each training point's
  # reference is its nearest neighbour among ALL other training rows, never
  # farther than the nearest outside its own fold, so the threshold is small
  # and the AOA conservative (?area_of_applicability), not optimistic.
  fm <- x$params$folds_method
  cv_line <- if (!isTRUE(x$params$folds_supplied)) {
    if (isTRUE(x$params$threshold_supplied))
      "Training DI not cross-validated (no folds)"
    else paste("Training DI not cross-validated (no folds),",
               "so the threshold is small\nand the AOA conservative")
  } else if (!is.character(fm) || length(fm) != 1L || is.na(fm))
    "Training DI cross-validated (fold method unknown)"
  else if (identical(fm, "labels"))
    "Training DI cross-validated over folds given as labels (method unknown)"
  else if (identical(fm, "splits"))
    "Training DI cross-validated over folds given as train/test splits (method unknown)"
  else sprintf("Training DI cross-validated over %s folds", fm)
  caption <- sprintf("Threshold %s\n%s",
                     if (isTRUE(x$params$threshold_supplied)) "supplied" else "from the training DI",
                     cv_line)
  if (has_loc)
    caption <- paste0(caption, sprintf(paste0(
      "\nThe curves are the predictor index; location is a second index ",
      "(DI_location, threshold %.3g)"), as.numeric(loc$threshold)))
  if (n_inf)
    caption <- paste0(caption, sprintf(paste0(
      "\n%d prediction location%s outside on %sa dropped predictor (DI = Inf) ",
      "%s off the axis"), n_inf, if (n_inf == 1L) "" else "s",
      # Broken after the first clause: the line is too long for the figure.
      if (unseen_level) "a level no training row has,\nor on " else "",
      if (n_inf == 1L) "is" else "are"))
  if (n_na)
    caption <- paste0(caption, sprintf(
      "\n%d with a missing predictor (DI = NA) %s not drawn", n_na,
      if (n_na == 1L) "is" else "are"))

  if (type == "ecdf") {
    # The curves are computed here rather than by stat_ecdf(), which drops
    # non-finite x: the prediction curve counts the DI = Inf rows in its
    # denominator (they sit at +Inf), so it tops out at the finite share and
    # its height at the threshold is n_inside / (n_new - n_na).  The padding
    # at -Inf and Inf is stat_ecdf()'s, so the steps still run edge to edge.
    ecdf_steps <- function(v, denom, set) {
      at <- c(-Inf, sort(unique(v)), Inf)
      data.frame(set = set, DI = at,
                 share = stats::ecdf(v)(at) * length(v) / denom,
                 stringsAsFactors = FALSE)
    }
    steps <- rbind(
      ecdf_steps(di_new, length(di_new) + n_inf, "Prediction locations"),
      if (length(di_tr)) ecdf_steps(di_tr, length(di_tr), tr_set)
    )
    steps$set <- factor(steps$set, levels = levels(df$set))
    p <- ggplot2::ggplot(steps, ggplot2::aes(x = .data$DI, y = .data$share,
                                             colour = .data$set)) +
      ggplot2::geom_step(linewidth = 0.8) +
      ggplot2::geom_vline(xintercept = thr, linetype = "dashed", colour = "#B2182B") +
      ggplot2::scale_colour_manual(values = stats::setNames(c("grey45", "#2166AC"),
                                                            c(tr_set, "Prediction locations")),
                                   name = NULL) +
      ggplot2::labs(title = "Dissimilarity index: prediction locations against training",
                    subtitle = subtitle, caption = caption,
                    x = "Dissimilarity index (DI)", y = "Cumulative share") +
      ggplot2::theme_minimal() +
      ggplot2::theme(legend.position = "bottom")
    return(p)
  }

  new_df <- df[df$set == "Prediction locations", , drop = FALSE]
  tr_df  <- df[df$set != "Prediction locations", , drop = FALSE]
  p <- ggplot2::ggplot() +
    ggplot2::geom_histogram(data = new_df,
                            ggplot2::aes(x = .data$DI, y = ggplot2::after_stat(.data$density)),
                            bins = 30, fill = "#2166AC", alpha = 0.6)
  if (nrow(tr_df))
    p <- p + ggplot2::geom_freqpoly(data = tr_df,
                                    ggplot2::aes(x = .data$DI, y = ggplot2::after_stat(.data$density)),
                                    bins = 30, colour = "grey30", linewidth = 0.7)
  p + ggplot2::geom_vline(xintercept = thr, linetype = "dashed", colour = "#B2182B") +
    ggplot2::labs(title = paste("Dissimilarity index: prediction locations (bars)",
                                "against training (line)", sep = "\n"),
                  subtitle = subtitle, caption = caption,
                  x = "Dissimilarity index (DI)", y = "Density") +
    ggplot2::theme_minimal()
}


# -----------------------------------------------------------------------------
# 9.4  Interval calibration of cv_bayes()
# -----------------------------------------------------------------------------

#' Plot the interval calibration of a Bayesian cross-validation
#'
#' \code{\link{cv_bayes}()} scores every fold's posterior predictive intervals
#' at each of \code{coverage_levels}: the share of held-out observations the
#' interval of that nominal level contained.  This draws observed coverage
#' against nominal with the diagonal, one point per level for the
#' fold-weighted pooled value (from \code{predictive_coverage}) and one faint
#' point per fold, so you can see systematic over-confidence (points below
#' the line) or intervals wider than they need to be (above it).  Three levels is a thin
#' curve; pass \code{coverage_levels = seq(0.1, 0.9, by = 0.1)} to
#' \code{cv_bayes()} for a full one.  Each level is drawn at the nominal value
#' \code{cv_bayes()} records in \code{coverage_levels}, so whatever was
#' computed is drawn where it belongs (0.975 at 0.975, not rounded).
#'
#' @param cv The list returned by \code{\link{cv_bayes}()}, or a
#'   \code{\link{compare_models_cv}()} result that ran the Bayesian backend
#'   (its \code{$bayes_cv} is used).
#' @param ... Not used.
#' @return A \code{ggplot} object.
#' @seealso \code{\link{cv_bayes}()}, which makes the result.
#' @family cross-validation
#' @examples
#' \dontrun{
#' # Needs brms and a Stan toolchain, and takes minutes: run it, do not check it.
#' library(sf)
#' set.seed(1)
#' n <- 80
#' dat <- st_as_sf(
#'   data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000),
#'              a = rnorm(n)),
#'   coords = c("x", "y"), crs = 32632)
#' dat$z <- 2 * dat$a + rnorm(n)
#' # Nine coverage levels give a curve rather than three points; chains and
#' # iterations are kept small to keep this to a few minutes, so the intervals
#' # will be rough.
#' cv <- cv_bayes(dat, "z", "a", k = 3, coverage_levels = seq(0.1, 0.9, 0.1),
#'                fit_args = list(chains = 2, iter = 1000))
#' plot_calibration(cv)
#' }
#' @export
plot_calibration <- function(cv, ...) {
  .need_ggplot("plot_calibration()")
  if (is.list(cv) && !is.null(cv$bayes_cv)) cv <- cv$bayes_cv
  if (!is.list(cv) || is.null(cv$fold_metrics))
    stop("plot_calibration(): `cv` must be the list returned by cv_bayes(), or a ",
         "compare_models_cv() result whose Bayesian backend ran.", call. = FALSE)
  fm <- as.data.frame(cv$fold_metrics)
  # The nominal levels come from cv_bayes()'s `coverage_levels`, named by
  # column.  They used to be read back from the column names, which were
  # rounded to a whole percent (0.995 was drawn at 1.00); the names are the
  # fallback, for a result from before that element existed, now read at
  # whatever precision they carry.
  lv <- cv$coverage_levels
  if (is.numeric(lv) && length(lv) && !is.null(names(lv))) {
    lv <- lv[names(lv) %in% names(fm)]
    cov_cols <- names(lv)
    nominal  <- unname(as.numeric(lv))
  } else {
    cov_cols <- grep("^coverage_[0-9]+(\\.[0-9]+)?$", names(fm), value = TRUE)
    nominal  <- as.numeric(sub("^coverage_", "", cov_cols)) / 100
  }
  if (!length(cov_cols))
    stop("plot_calibration(): the result carries no coverage_* columns; ",
         "cv_bayes() computes them when compute_pred_intervals = TRUE and at ",
         "least one fold produced posterior predictive draws.", call. = FALSE)

  per_fold <- do.call(rbind, lapply(seq_along(cov_cols), function(j) {
    data.frame(fold = fm$fold, nominal = nominal[j],
               observed = suppressWarnings(as.numeric(fm[[cov_cols[j]]])),
               n_pred = if ("n_pred" %in% names(fm)) as.numeric(fm$n_pred) else NA_real_,
               stringsAsFactors = FALSE)
  }))
  per_fold <- per_fold[is.finite(per_fold$observed), , drop = FALSE]
  # cv_bayes() creates the columns whether or not it computes them, so an
  # all-NA set has two causes, and naming only the draws sent a user who had
  # passed compute_pred_intervals = FALSE looking for a sampler failure.
  if (!nrow(per_fold))
    stop("plot_calibration(): coverage is NA in every fold, so there is ",
         "nothing to draw: either cv_bayes() ran with compute_pred_intervals = ",
         "FALSE, or the posterior predictive draws failed in every fold (see ",
         "the log).", call. = FALSE)

  pc <- cv$predictive_coverage
  pooled <- data.frame(nominal = nominal, observed = vapply(cov_cols, function(cn) {
    if (is.list(pc) && !is.null(pc[[cn]])) suppressWarnings(as.numeric(pc[[cn]]))
    else {
      # Fold-weighted mean, the same pooling cv_bayes() does.
      sub <- per_fold[per_fold$nominal == nominal[match(cn, cov_cols)], , drop = FALSE]
      w <- if (all(is.finite(sub$n_pred))) sub$n_pred else rep(1, nrow(sub))
      if (nrow(sub)) sum(sub$observed * w) / sum(w) else NA_real_
    }
  }, numeric(1)))
  pooled <- pooled[is.finite(pooled$observed), , drop = FALSE]

  gap <- pooled$observed - pooled$nominal
  verdict <- if (!length(gap)) ""
    else if (all(gap < -0.05)) "intervals are too narrow at every level (over-confident)"
    else if (all(gap > 0.05)) "intervals are wider than they need to be at every level"
    else if (max(abs(gap)) <= 0.05) "coverage is within 5 points of nominal at every level"
    else "coverage departs from nominal by more than 5 points at some level"
  n_levels <- length(nominal)

  p <- ggplot2::ggplot() +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_point(data = per_fold,
                        ggplot2::aes(x = .data$nominal, y = .data$observed),
                        colour = "grey60", alpha = 0.5, size = 1.8) +
    ggplot2::geom_line(data = pooled, ggplot2::aes(x = .data$nominal, y = .data$observed),
                       colour = "#2166AC") +
    ggplot2::geom_point(data = pooled, ggplot2::aes(x = .data$nominal, y = .data$observed),
                        colour = "#2166AC", size = 3) +
    ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    ggplot2::labs(title = "Interval calibration of the posterior predictive intervals",
                  subtitle = verdict,
                  caption = sprintf(paste0("Blue: pooled across folds (weighted by held-out rows); ",
                                           "grey: individual folds. %d nominal level%s%s."),
                                    n_levels, if (n_levels == 1L) "" else "s",
                                    if (n_levels < 5L)
                                      "; pass coverage_levels = seq(0.1, 0.9, by = 0.1) to cv_bayes() for a full curve"
                                    else ""),
                  x = "Nominal coverage", y = "Observed coverage") +
    ggplot2::theme_minimal()
  p
}


# -----------------------------------------------------------------------------
# 9.5  One sweep plot, and the callers that can feed it
# -----------------------------------------------------------------------------

#' Draw a criterion against a swept parameter, with the chosen point marked
#'
#' The one drawing routine behind \code{plot.resolution_profile()},
#' \code{plot.feature_selection()} and \code{plot.gwr_model_selection()}.  A
#' sharp optimum means the data chose the point; a flat curve means the
#' rule did, and the chosen value then deserves less weight than it reads
#' with.  That is what the picture is for.
#'
#' @param df Data frame with columns \code{x}, \code{y}, \code{panel}
#'   (facet; one level for a single panel) and optionally \code{label}
#'   (text at the point) and \code{role} (\code{"candidate"} points are drawn
#'   faint, \code{"rejected"} ones hollow on the path, everything else full).
#' @param chosen Data frame with \code{panel}, \code{x}, \code{y}: the point
#'   the rule picked in each panel (may have zero rows).
#' @param flat Optional data frame with \code{panel}, \code{xmin},
#'   \code{xmax}: the region over which the criterion is within tolerance of
#'   its optimum, shaded.
#' @param title,subtitle,caption,x_lab,y_lab Labels.
#' @param log_x Log-scale the x axis.
#' @param connect Draw a line through the non-candidate points of each panel.
#' @return A \code{ggplot} object.
#' @keywords internal
#' @noRd
.plot_sweep <- function(df, chosen, flat = NULL, title = NULL, subtitle = NULL,
                        caption = NULL, x_lab = "x", y_lab = "criterion",
                        log_x = FALSE, connect = TRUE) {
  df$panel <- factor(df$panel, levels = unique(df$panel))
  if (is.null(df$role)) df$role <- "value"
  main <- df[df$role != "candidate", , drop = FALSE]
  cand <- df[df$role == "candidate", , drop = FALSE]
  p <- ggplot2::ggplot()
  if (!is.null(flat) && nrow(flat)) {
    flat$panel <- factor(flat$panel, levels = levels(df$panel))
    p <- p + ggplot2::geom_rect(data = flat,
                                ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                                             ymin = -Inf, ymax = Inf),
                                fill = "#2166AC", alpha = 0.10)
  }
  if (nrow(cand))
    p <- p + ggplot2::geom_point(data = cand, ggplot2::aes(x = .data$x, y = .data$y),
                                 colour = "grey65", alpha = 0.6, size = 1.6)
  if (connect && nrow(main))
    p <- p + ggplot2::geom_line(data = main, ggplot2::aes(x = .data$x, y = .data$y),
                                colour = "grey30")
  # A "rejected" point (scored and on the path, but not taken) is drawn
  # hollow, in the same layer, so every scored point is still drawn once.
  if (nrow(main)) {
    main$shape <- ifelse(main$role == "rejected", 21, 19)
    p <- p + ggplot2::geom_point(data = main,
                                 ggplot2::aes(x = .data$x, y = .data$y, shape = .data$shape),
                                 colour = "grey30", fill = "white", size = 2) +
      ggplot2::scale_shape_identity()
  }
  if (!is.null(main$label) && any(nzchar(main$label)))
    p <- p + ggplot2::geom_text(data = main[nzchar(main$label), , drop = FALSE],
                                ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
                                vjust = -0.8, size = 3, colour = "grey20")
  if (!is.null(chosen) && nrow(chosen)) {
    chosen$panel <- factor(chosen$panel, levels = levels(df$panel))
    p <- p + ggplot2::geom_vline(data = chosen, ggplot2::aes(xintercept = .data$x),
                                 linetype = "dotted", colour = "#B2182B") +
      ggplot2::geom_point(data = chosen, ggplot2::aes(x = .data$x, y = .data$y),
                          colour = "#B2182B", size = 3.5)
  }
  p <- p + ggplot2::labs(title = title, subtitle = subtitle, caption = caption,
                         x = x_lab, y = y_lab) +
    ggplot2::theme_minimal()
  if (log_x) p <- p + ggplot2::scale_x_log10()
  if (nlevels(df$panel) > 1L)
    # Stacked so the panels share one x axis, which is what makes the chosen
    # levels comparable across criteria.  The panels then need room between
    # them and a strip label at full size: the default strip text is 80% of
    # the base size and the default gap half a line, and with four or five
    # panels on one page both read as cramped.  The caller decides the figure
    # height; about 1.6 inches per panel is comfortable.
    p <- p + ggplot2::facet_wrap(~ panel, ncol = 1L, scales = "free_y") +
      ggplot2::theme(panel.spacing.y = ggplot2::unit(1.1, "lines"),
                     strip.text = ggplot2::element_text(size = ggplot2::rel(1)))
  p
}


#' Why a ladder of sizes is not supported, in the words of a subtitle
#'
#' @param sizes The sizes of the ladder, \code{bounds$obs_per_cell}.
#' @return The end of the subtitle when the finest size gives fewer than two
#'   cells: that size named as the default (the default size, or the finest
#'   of the default sizes) or as the size asked for (\code{.size_is_default()}).
#' @keywords internal
#' @noRd
.too_few_size_text <- function(sizes) {
  if (!.size_is_default(sizes)) return("; fewer than two cells of the size asked for")
  sprintf("; fewer than two cells of the size (obs_per_cell = %s, %s)",
          format(min(sizes)),
          if (length(sizes) == 1L) "the default" else "the finest of the default sizes")
}


#' Plot a resolution profile
#'
#' The criteria of a \code{\link{resolution_profile}()} against the number of
#' cells, one panel per criterion on a shared x axis, with the level each
#' criterion selects marked and the region over which it is within \code{tol}
#' of its optimum shaded.  The shading marks the flat region
#' \code{\link{select_resolution}()} reports.  A criterion whose optimum sits
#' at an end of the levels it was scored at is captioned with which bound that
#' is (the support ceiling, the range floor, the ladder's own end, or the
#' first level the criterion is computable at), because there the bound is
#' choosing, not the criterion.  A criterion that is \code{NA} at every
#' level is left out with a log line rather than drawn empty.
#'
#' A profile whose ladder is one size (\code{obs_per_cell} set to one
#' number, or the default profile) has one level, set by the size.  Each
#' criterion that is finite there is drawn as one point in its panel, with
#' no selected level and no band, and the caption says that the size set
#' the count.
#'
#' @param x A \code{resolution_profile}.
#' @param criteria Character vector of criteria to draw, any of
#'   \code{"cp"}, \code{"reliability"}, \code{"elbow"}, \code{"loo"},
#'   \code{"moran_z"}, \code{"wss"}.  Default: the first five, each where it
#'   is finite at some level.  \code{"cp"}, \code{"reliability"},
#'   \code{"elbow"} and \code{"loo"} (the leave-one-out error of the
#'   estimate the profile was built for; a profile built without
#'   \code{estimate} has no such column, and a column of that name added
#'   to one is drawn only when named here) are count criteria and get a
#'   selected level and a shaded band.  \code{"moran_z"}
#'   is a diagnostic of the cell means and not a count rule (see
#'   \code{\link{select_resolution}()}), and \code{"wss"} is the raw curve
#'   behind \code{"elbow"}: both are drawn as curves with no selected point.
#' @param tol Passed to \code{\link{select_resolution}()} for the flat region.
#' @param ... Not used.
#' @return A \code{ggplot} object.
#' @seealso \code{\link{resolution_profile}()}, which makes the object, and
#'   \code{\link{select_resolution}()}.
#' @family resolution
#' @examplesIf requireNamespace("gstat", quietly = TRUE) && requireNamespace("ggplot2", quietly = TRUE) && (!nzchar(Sys.getenv("OMP_THREAD_LIMIT")) || requireNamespace("RhpcBLASctl", quietly = TRUE))
#' \dontshow{
#' # Some OpenMP builds of BLAS hang when OMP_THREAD_LIMIT is below the number of
#' # threads they ask for, as on two of CRAN's machines. One thread avoids it.
#' if (!interactive() && requireNamespace("RhpcBLASctl", quietly = TRUE))
#'   RhpcBLASctl::omp_set_num_threads(1L)
#' }
#' library(sf)
#' # The same field as ?resolution_profile: an exponential covariance with
#' # range parameter 200 and a nugget of 0.6 on a unit sill.
#' set.seed(4)
#' n <- 400
#' xy <- data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000))
#' D  <- as.matrix(dist(xy))
#' xy$z <- as.numeric(t(chol(exp(-D / 200) + diag(0.6, n))) %*% rnorm(n))
#' pts <- st_as_sf(xy, coords = c("x", "y"), crs = 32632)
#' prof <- resolution_profile(pts, response_var = "z", n_levels = 12)
#' # Two of the criteria it scored (plot(prof) draws every one, a panel each)
#' plot(prof, criteria = c("cp", "reliability"))
#' plot(prof, criteria = c("cp", "wss")) # Cp beside the raw WSS curve
#' @export
plot.resolution_profile <- function(x, criteria = NULL, tol = 0.02, ...) {
  .need_ggplot("plot.resolution_profile()")
  if (!inherits(x, "resolution_profile"))
    stop("plot.resolution_profile(): `x` must come from resolution_profile().",
         call. = FALSE)
  # `[` keeps the class; an empty row subset used to reach data.frame() below
  # and fail with "arguments imply differing number of rows".
  if (nrow(x) == 0L || !"levels" %in% names(x))
    stop("plot.resolution_profile(): `x` has no levels to draw; it is an ",
         if (nrow(x) == 0L) "empty" else "incomplete",
         " subset of a resolution profile.", call. = FALSE)
  # The count criteria get a selected level and a band.  moran_z is drawn by
  # default as well, as a curve only: select_resolution() refuses to read a
  # count from it unless asked with diagnostic = TRUE.
  # `loo` is drawn like the other count criteria where it is the column
  # resolution_profile() wrote.  A profile built without an estimate has
  # none, and a column of that name a caller added to it is drawn only when
  # named (.loo_by_default()), so its plot is the one it always was.
  selectable <- c("cp", "reliability", "elbow", "loo")
  by_default <- c(selectable, "moran_z")
  allowed <- c(by_default, "wss")
  # A ladder of one size is one level, set by the size: nothing was chosen
  # among levels, so no level is marked and no band is drawn.
  bounds <- attr(x, "bounds")
  one_size <- is.list(bounds) && length(bounds$obs_per_cell) == 1L
  if (is.null(criteria)) {
    read <- if (.loo_by_default(x)) by_default else setdiff(by_default, "loo")
    criteria <- read[vapply(read, function(cn)
      any(is.finite(suppressWarnings(as.numeric(x[[cn]])))), logical(1))]
    if (!length(criteria)) criteria <- "wss"
  }
  bad <- setdiff(criteria, allowed)
  if (length(bad))
    stop("plot.resolution_profile(): unknown criteria: ", paste(bad, collapse = ", "),
         ". Choose from ", paste(allowed, collapse = ", "), ".", call. = FALSE)
  if (!length(criteria))
    stop("plot.resolution_profile(): `criteria` is empty.", call. = FALSE)
  criteria <- unique(criteria)

  lv <- as.numeric(x$levels)
  # Decided here rather than at the .plot_sweep() call, because the shaded
  # bands are widened to half a rung either side and the midpoint of a gap is
  # geometric on a log axis.
  log_x <- length(lv) > 2L && max(lv) / min(lv) > 8
  labels <- c(cp = "Mallows' Cp (lower is better)",
              reliability = "Reliability of cell means (higher is better)",
              elbow = "WSS elbow statistic (higher is better)",
              loo = "Leave-one-out error (lower is better)",
              moran_z = "Absolute Moran's z of cell means (a diagnostic, not a count rule)",
              wss = "Within-cluster sum of squares")
  rows <- list(); chosen <- list(); flat <- list(); notes <- character(0)
  skipped <- character(0)
  for (cn in criteria) {
    v <- suppressWarnings(as.numeric(x[[cn]]))
    if (cn == "moran_z") v <- abs(v)
    ok <- is.finite(v)
    # A criterion that is NA at every level has no panel.  It used to reach
    # data.frame() with a length-1 panel label and no rows and abort on
    # "differing number of rows", so the "none is finite" error below could
    # never be the one a caller saw.
    if (!any(ok)) { skipped <- c(skipped, cn); next }
    rows[[cn]] <- data.frame(panel = labels[[cn]], x = lv[ok], y = v[ok],
                             stringsAsFactors = FALSE)
    if (cn %in% selectable && !one_size) {
      # The level alone is drawn, so no seeds are refitted (.without_refit()).
      sel <- .without_refit(try(select_resolution(x, criterion = cn, tol = tol), silent = TRUE))
      if (!inherits(sel, "try-error")) {
        chosen[[cn]] <- data.frame(panel = labels[[cn]], x = sel$best,
                                   y = v[match(sel$best, lv)], stringsAsFactors = FALSE)
        # One rectangle per RUN, not one over the hull: a flat region can skip
        # a rung, and a single rect shaded the levels the criterion rejected
        # under a caption saying everything shaded is within tolerance.
        rects <- .band_rects(sel$flat, .scored_levels(sel$values), ladder = lv,
                             log_x = log_x)
        if (!is.null(rects))
          flat[[cn]] <- data.frame(panel = labels[[cn]], xmin = rects$xmin,
                                   xmax = rects$xmax, stringsAsFactors = FALSE)
        edge <- sel$edge %||% NA_character_
        if (!is.na(edge))
          notes <- c(notes, sprintf("%s: optimum at %s (the bound is choosing)", cn, edge))
      }
    }
  }
  if (!length(rows))
    stop("plot.resolution_profile(): none of the requested criteria (",
         paste(criteria, collapse = ", "), ") is finite at any level.", call. = FALSE)
  if (length(skipped))
    .log_info("plot.resolution_profile(): %s NA at every level; not drawn.",
              paste(skipped, collapse = ", "))
  df <- do.call(rbind, rows)
  subtitle <- if (is.list(bounds))
    sprintf("%s (floor %s, ceiling %s)%s",
            if (nrow(x) == 1L) sprintf("1 level of %d cells", lv)
            else sprintf("%d levels from %d to %d cells", nrow(x), min(lv), max(lv)),
            if (is.finite(bounds$floor %||% NA)) format(bounds$floor) else "none",
            if (is.finite(bounds$ceiling %||% NA)) format(bounds$ceiling) else "none",
            # Why a profile is not supported, as its bounds record it: "the
            # floor exceeds the ceiling" was also said of a layer with fewer
            # than two cells at min_cell_n, under "floor 2, ceiling 2".
            if (isTRUE(bounds$supported)) ""
            else if (identical(bounds$ceiling_from, "fewer than two supported cells"))
              sprintf("; fewer than two cells meet min_cell_n = %s", format(bounds$min_cell_n))
            # The finest size is named by its value, as the selection's print
            # names a size: the default size, or the finest of the default
            # ladder, is the default whoever named it (.size_is_default()).
            else if (identical(bounds$ceiling_from, "fewer than two cells of the size"))
              .too_few_size_text(bounds$obs_per_cell)
            else "; the floor exceeds the ceiling")
  else NULL
  caption <- if (one_size)
    sprintf(paste0("the ladder is one size (obs_per_cell = %s); the count is set by the ",
                   "size,\nand no criterion chooses among levels."),
            format(as.numeric(bounds$obs_per_cell)))
  else paste(c("Red: the level each criterion selects; shaded: within tolerance of its optimum",
               notes), collapse = "\n")
  # One point has no line through it: ggplot2 draws nothing for one and says
  # so, once a panel, each time the plot is printed.  Every other profile, a
  # one-level profile on another ladder included, keeps its line layer.
  p <- .plot_sweep(df, chosen = do.call(rbind, chosen), flat = do.call(rbind, flat),
                   title = "Resolution profile", subtitle = subtitle, caption = caption,
                   x_lab = "Number of cells", y_lab = NULL, log_x = log_x,
                   connect = !one_size)
  # Several panels share the figure's height, so each gets few y breaks, and
  # large values (the WSS curve) get short labels rather than "4e+07".
  p + ggplot2::scale_y_continuous(breaks = .few_breaks, labels = .short_number)
}


#' At most three axis breaks inside a panel's limits
#'
#' @param lims The panel's y limits.
#' @return Numeric breaks.
#' @keywords internal
#' @noRd
.few_breaks <- function(lims) {
  b <- pretty(lims, n = 2L)
  b[b >= min(lims) & b <= max(lims)]
}


#' Short axis labels for large numbers
#'
#' The breaks of one axis are formatted together, so they share one unit
#' and one number of decimals ("1.0" beside "1.2").
#'
#' @param x Numeric axis breaks.
#' @return Character labels: when the largest break is 10,000 or more, all
#'   in thousands (k), millions (M) or billions (B) to three significant
#'   digits, with a zero as "0"; otherwise to four significant digits.
#' @keywords internal
#' @noRd
.short_number <- function(x) {
  out <- rep(NA_character_, length(x))
  ok <- is.finite(x)
  if (!any(ok)) return(out)
  a <- max(abs(x[ok]))
  unit <- if (a >= 1e9) c(1e9, "B") else if (a >= 1e6) c(1e6, "M")
          else if (a >= 1e4) c(1e3, "k") else c(1, "")
  v <- signif(x[ok] / as.numeric(unit[1]), if (unit[2] == "") 4L else 3L)
  lab <- format(v, trim = TRUE, scientific = FALSE, drop0trailing = FALSE)
  if (unit[2] != "") lab <- ifelse(v == 0, "0", paste0(lab, unit[2]))
  out[ok] <- lab
  out
}


#' Plot the path of a forward feature selection
#'
#' \code{\link{select_features_forward}()} scores every candidate at every
#' step and keeps the best; its \code{history} holds all of them.  This draws
#' the accepted variable's score at each step as the path, every other
#' candidate's score at that step as a faint point, and the step at which the
#' selection stopped in red.  When it stopped because no candidate passed
#' the acceptance rule (\code{rule} in \code{\link{select_features_forward}()}),
#' the path runs one step further to the best of the rejected candidates,
#' drawn hollow and labelled "not added", so the stop reads as a flattening
#' rather than a cut.  The picture then shows whether the last variable was a
#' clear gain or a marginal one, and whether the runner-up would have done as
#' well.  The scores are the selection's own cross-validated criterion,
#' optimistically biased by the selection (see "Selection score" in
#' \code{\link{select_features_forward}()}); when a hold-out score
#' was computed (\code{select_on = "split"}) it is drawn as a separate mark
#' at the final step and named in the caption.
#'
#' With a learner that cannot fit an empty predictor set the first variable
#' is added without a test and can be dropped at the end
#' (\code{baseline$first$dropped}).  The path drawn is then the one the sweep
#' walked, with that variable hollow and labelled "dropped at the end", and
#' the red mark is the selected set, scored without it.
#'
#' @param x The list returned by \code{\link{select_features_forward}()}.
#' @param ... Not used.
#' @return A \code{ggplot} object.
#' @seealso \code{\link{select_features_forward}()}, which makes the object.
#' @family predictor selection
#' @examplesIf requireNamespace("ranger", quietly = TRUE) && requireNamespace("ggplot2", quietly = TRUE)
#' library(sf)
#' set.seed(4)
#' n <- 150
#' dat <- st_as_sf(
#'   data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000),
#'              a = rnorm(n), b = rnorm(n), c = rnorm(n)),
#'   coords = c("x", "y"), crs = 32632)
#' dat$z <- 2 * dat$a - dat$b + rnorm(n, 0, 0.5)
#' fit_fn <- function(train_sf, vars)
#'   fit_rf_model(train_sf, "z", vars, num_trees = 80, seed = 1)
#' sel <- select_features_forward(dat, "z", c("a", "b", "c"), fit_fn = fit_fn,
#'                                k = 3, quiet = TRUE)
#' plot(sel)
#' @export
plot.feature_selection <- function(x, ...) {
  .need_ggplot("plot.feature_selection()")
  h <- x$history
  if (!is.data.frame(h) || !all(c("step", "variable", "score") %in% names(h)))
    stop("plot.feature_selection(): `x` must be the list returned by ",
         "select_features_forward(), with its `history` frame.", call. = FALSE)
  h <- h[is.finite(suppressWarnings(as.numeric(h$score))), , drop = FALSE]
  if (!nrow(h))
    stop("plot.feature_selection(): no candidate produced a finite score at any ",
         "step, so there is nothing to draw.", call. = FALSE)
  metric   <- x$params$metric %||% "score"
  minimise <- !(metric %in% c("R2", "Adj_R2"))
  selected <- x$selected
  n_sel    <- length(selected)
  # The path the sweep walked.  It is the selection, unless the first
  # variable was added without a test (a fold-mean baseline) and dropped at
  # the end: `selected` is then the path without it, and matching
  # selected[s] to step s would draw sets that were never on the path.
  first_dropped <- isTRUE(x$baseline$first$dropped) &&
    length(x$baseline$path) == n_sel + 1L
  walked <- if (first_dropped) x$baseline$path else selected
  n_walk <- length(walked)

  # The accepted variable at step s is walked[s]; the path runs through
  # its score.  Steps past n_sel were scored and rejected (no candidate
  # passed the acceptance rule), and their best candidate is drawn as part
  # of the path too, so the stop is visible as a flattening rather than as a
  # cut, but hollow and labelled "not added": drawn and named like the
  # others, a rejected candidate would read as a variable in the model.
  h$role  <- "candidate"
  h$label <- ""
  path_rows <- integer(0)
  for (s in sort(unique(h$step))) {
    idx <- which(h$step == s)
    if (s == 0L) { pick <- idx[1L] }
    else if (s <= n_walk) { pick <- idx[match(walked[s], h$variable[idx])] }
    else { pick <- idx[if (minimise) which.min(h$score[idx]) else which.max(h$score[idx])] }
    if (length(pick) == 1L && !is.na(pick)) path_rows <- c(path_rows, pick)
  }
  rejected <- path_rows[h$step[path_rows] > n_walk]
  h$role[path_rows]  <- "path"
  h$role[rejected]   <- "rejected"
  h$label[path_rows] <- h$variable[path_rows]
  h$label[rejected]  <- paste(h$variable[rejected], "(not added)")
  if (first_dropped) {
    undone <- path_rows[h$step[path_rows] == 1L]
    h$role[undone]  <- "rejected"
    h$label[undone] <- paste(h$variable[undone], "(dropped at the end)")
  }
  df <- data.frame(panel = metric, x = h$step, y = as.numeric(h$score),
                   role = h$role, label = h$label, stringsAsFactors = FALSE)
  sel_score <- suppressWarnings(as.numeric(x$score %||% NA_real_))
  chosen <- if (first_dropped && length(sel_score) == 1L && is.finite(sel_score)) {
    # The selected set is not a step of the walk; its own score marks it.
    data.frame(panel = metric, x = n_sel, y = sel_score)
  } else if (n_sel > 0L && n_sel %in% h$step) {
    i <- path_rows[h$step[path_rows] == n_sel]
    data.frame(panel = metric, x = n_sel, y = as.numeric(h$score[i[1L]]))
  } else data.frame(panel = character(0), x = numeric(0), y = numeric(0))

  has_null <- any(h$step == 0L)
  holdout  <- suppressWarnings(as.numeric(x$score_holdout %||% NA_real_))
  caption <- paste(c(
    sprintf("%s (%s is better); grey points are the other candidates at each step",
            metric, if (minimise) "lower" else "higher"),
    if (has_null) "Step 0 is the intercept-only model"
    else "The intercept-only model could not be scored, so the path starts at the first variable",
    if (n_sel == 0L) "Nothing was selected"
    else sprintf("Selected: %s", paste(selected, collapse = ", ")),
    if (first_dropped)
      sprintf(paste0("%s was added first without a test and dropped at the end;\n",
                     "red marks the selected set, scored without it"), walked[1L]),
    if (is.finite(holdout))
      sprintf("Blue: hold-out score of the selected set on the estimation half (%.3g)", holdout)
  ), collapse = "\n")

  p <- .plot_sweep(df, chosen = chosen, title = "Forward selection path",
                   subtitle = sprintf("Selection criterion, %s over %s folds",
                                      x$params$method %||% "cross-validation",
                                      format(x$params$k %||% "k")),
                   caption = caption, x_lab = "Step (variables in the model)",
                   y_lab = metric) +
    # Room on the right for the label of the last step, which sits on the
    # panel's edge.
    ggplot2::scale_x_continuous(breaks = sort(unique(df$x)),
                                expand = ggplot2::expansion(add = c(0.3, 0.8)))
  if (is.finite(holdout) && n_sel > 0L)
    p <- p + ggplot2::geom_point(data = data.frame(x = n_sel, y = holdout),
                                 ggplot2::aes(x = .data$x, y = .data$y),
                                 colour = "#2166AC", shape = 17, size = 3.5)
  p
}


#' Plot a GWR model selection
#'
#' \code{\link{gwr_model_selection}()} ranks every model it evaluated on
#' AICc.  This draws each model's criterion against its number of
#' predictors, the winner in red, so the gap between the best model and the
#' runners-up (which the ranked table shows only as numbers) is read as a
#' shape.  A winner well below the rest is preferred; one within 2
#' AICc units of others is not separated from them (see "Printing" in
#' \code{\link{gwr_model_selection}()}).  The criterion is in-sample, and the
#' caption says so.
#'
#' @param x A \code{gwr_model_selection} object.
#' @param ... Not used.
#' @return A \code{ggplot} object.
#' @seealso \code{\link{gwr_model_selection}()}, which makes the object.
#' @family predictor selection
#' @examplesIf requireNamespace("sp", quietly = TRUE) && requireNamespace("ggplot2", quietly = TRUE)
#' library(sf)
#' set.seed(1)
#' n <- 80
#' dat <- st_as_sf(
#'   data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000),
#'              a = rnorm(n), b = rnorm(n), noise = rnorm(n)),
#'   coords = c("x", "y"), crs = 32632)
#' dat$z <- 2 * dat$a - dat$b + rnorm(n, 0, 0.5)
#' sel <- gwr_model_selection(dat, "z", c("a", "b", "noise"), bandwidth = 30)
#' # Every model tried, AICc against its size; the winner (a and b) marked.
#' plot(sel)
#' @export
plot.gwr_model_selection <- function(x, ...) {
  .need_ggplot("plot.gwr_model_selection()")
  tab <- x$table
  if (!is.data.frame(tab) || !all(c("rank", "n_vars", "criterion") %in% names(tab)))
    stop("plot.gwr_model_selection(): `x` must be the object returned by ",
         "gwr_model_selection().", call. = FALSE)
  v  <- suppressWarnings(as.numeric(tab$criterion))
  ok <- is.finite(v)
  if (!any(ok))
    stop("plot.gwr_model_selection(): no model has a finite criterion.", call. = FALSE)
  crit_label <- as.character(x$criterion %||% "AICc")
  models <- data.frame(x = as.numeric(tab$n_vars[ok]), y = v[ok],
                       rank = as.integer(tab$rank[ok]),
                       vars = as.character(tab$variables[ok]),
                       stringsAsFactors = FALSE)
  # Every model as a faint candidate; the best model of each size as the
  # path (what one more variable buys); the winner labelled with its terms.
  cand <- data.frame(panel = crit_label, x = models$x, y = models$y,
                     role = "candidate", label = "", stringsAsFactors = FALSE)
  best_i <- vapply(split(seq_len(nrow(models)), models$x),
                   function(i) i[which.min(models$y[i])], integer(1))
  path <- data.frame(panel = crit_label, x = models$x[best_i], y = models$y[best_i],
                     role = "path",
                     label = ifelse(models$rank[best_i] == 1L, models$vars[best_i], ""),
                     stringsAsFactors = FALSE)
  df <- rbind(cand, path)
  win <- which(models$rank == 1L)[1L]
  chosen <- data.frame(panel = crit_label, x = models$x[win], y = models$y[win])
  n_finite <- sum(ok)
  gap <- if (n_finite >= 2L) sort(v[ok])[2L] - min(v[ok]) else NA_real_
  .plot_sweep(df, chosen = chosen,
              title = "GWR model selection",
              # Two lines, so the gap the subtitle exists to show is not
              # cut off at the figure's edge.
              subtitle = sprintf("%d models evaluated at bandwidth %s (%s)%s",
                                 nrow(tab), format(signif(x$bandwidth, 4)),
                                 if (isTRUE(x$adaptive)) "adaptive" else "fixed",
                                 if (is.finite(gap))
                                   sprintf("\nThe winner leads the runner-up by %.2f", gap)
                                 else ""),
              caption = paste0("Criterion: ", crit_label, " (in-sample; lower is better). ",
                               "Line: the best model of each size."),
              x_lab = "Number of predictors", y_lab = crit_label) +
    ggplot2::scale_x_continuous(breaks = sort(unique(df$x)))
}
