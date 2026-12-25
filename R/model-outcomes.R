# =============================================================================
# Many outcomes in one call
# =============================================================================

.outcome_models <- c("GAM", "RF", "GWR", "Bayesian")

# What model_outcomes() sets itself, so `model_args` may not.
.outcome_protected <- c("data_sf", "response_var", "predictor_vars", "family",
                        "folds", "k", "seed", "boundary", "pointize",
                        "block_size", "auto_range", "parallel", "metrics",
                        ".already_prepped")


#' Expand `outcomes` and the call's defaults into one task per row
#'
#' Every mistake of the call (a missing column, an unknown model, a family a
#' model cannot use) stops here, before anything is fitted.
#'
#' @return A list of tasks: \code{label}, \code{response_var}, \code{model},
#'   \code{predictor_vars}, \code{family} (as given, or \code{NULL}),
#'   \code{family_name} and \code{args}.
#' @keywords internal
#' @noRd
.outcome_tasks <- function(outcomes, cols, predictor_vars, model, family,
                           model_args) {
  fail <- function(...) stop("model_outcomes(): ", ..., call. = FALSE)
  if (is.character(outcomes)) outcomes <- data.frame(response_var = outcomes)
  if (!is.data.frame(outcomes) || !nrow(outcomes) ||
      !("response_var" %in% names(outcomes)))
    fail("`outcomes` must be a character vector of response columns, or a ",
         "data frame with a `response_var` column and one row per model.")
  extra <- setdiff(names(outcomes),
                   c("response_var", "label", "model", "family", "predictor_vars"))
  if (length(extra))
    fail("`outcomes` has column(s) it does not read: ",
         paste(sQuote(extra, FALSE), collapse = ", "),
         ". It reads response_var, label, model, family and predictor_vars.")
  if (length(model_args)) {
    if (!is.list(model_args) || is.null(names(model_args)) ||
        !all(names(model_args) %in% .outcome_models) ||
        !all(vapply(model_args, is.list, logical(1))))
      fail("`model_args` must be a list of argument lists named by model, such ",
           "as list(GAM = list(spatial_k = 60)). Models: ",
           paste(.outcome_models, collapse = ", "), ".")
    for (m in names(model_args)) {
      a <- names(model_args[[m]])
      if (length(model_args[[m]]) && (is.null(a) || any(!nzchar(a))))
        fail("every element of `model_args$", m, "` must be named.")
      clash <- intersect(a, .outcome_protected)
      if (length(clash))
        fail("`model_args$", m, "` sets ",
             paste(sQuote(clash, FALSE), collapse = ", "),
             ", which model_outcomes() sets itself.")
    }
  }

  # A cell of a plain or list column; NA and NULL both mean "the default".
  cell <- function(nm, i, default) {
    if (!(nm %in% names(outcomes))) return(default)
    v <- outcomes[[nm]]
    v <- if (is.list(v)) v[[i]] else as.character(v[i])
    if (is.null(v) || (is.atomic(v) && length(v) == 1L && is.na(v))) default else v
  }
  tasks <- lapply(seq_len(nrow(outcomes)), function(i) {
    resp <- as.character(outcomes$response_var[i])
    at <- sprintf("row %d of `outcomes` ('%s'): ", i, resp)
    m  <- cell("model", i, model)
    if (!is.character(m) || length(m) != 1L || !(m %in% .outcome_models))
      fail(at, "unknown model ", paste(sQuote(format(m), FALSE), collapse = ", "),
           ". Supported: ", paste(.outcome_models, collapse = ", "), ".")
    pv <- cell("predictor_vars", i, predictor_vars)
    if (!is.character(pv))
      fail(at, "no predictors given. Set `predictor_vars`; character(0) fits a ",
           "GAM or a Bayesian GP on location alone.")
    miss <- setdiff(c(resp, pv), cols)
    if (length(miss))
      fail(at, "the data have no column ",
           paste(sQuote(miss, FALSE), collapse = ", "), ".")
    if (resp %in% pv) fail(at, "the response is among its own predictors.")
    if (!length(pv) && m %in% c("RF", "GWR"))
      fail(at, m, " needs at least one predictor.")
    fam <- cell("family", i, family)
    fam_name <- if (m %in% c("RF", "GWR")) NA_character_ else "gaussian"
    if (!is.null(fam)) {
      if (m == "GAM") {
        if (requireNamespace("mgcv", quietly = TRUE))
          fam_name <- tryCatch(.gam_family(fam, "model_outcomes"),
                               error = function(e) fail(at, sub(
                                 "^model_outcomes\\(\\): ", "", conditionMessage(e))))$family[1L]
      } else {
        fam_name <- .brms_family_name(fam)
        # RF and GWR have no family: taking one in silence would report a
        # Poisson model that was never fitted.
        if (m != "Bayesian") {
          if (!identical(fam_name, "gaussian"))
            fail(at, m, " has no `family`. Use model \"GAM\" or \"Bayesian\", ",
                 "or leave the family out to model the mean of the response.")
          fam <- NULL; fam_name <- NA_character_
        }
      }
    }
    list(response_var = resp, model = m, predictor_vars = pv, family = fam,
         family_name = fam_name, args = as.list(model_args[[m]]))
  })

  resp <- vapply(tasks, `[[`, "", "response_var")
  mods <- vapply(tasks, `[[`, "", "model")
  lab  <- if ("label" %in% names(outcomes)) as.character(outcomes$label)
          else make.unique(ifelse(resp %in% resp[duplicated(resp)],
                                  paste(resp, mods, sep = "_"), resp))
  if (anyNA(lab) || any(!nzchar(lab)) || anyDuplicated(lab))
    fail("the `label` column of `outcomes` must name every row differently.")
  for (i in seq_along(tasks)) tasks[[i]]$label <- lab[i]
  tasks
}


#' How many folds were lost, and the first reason
#' @param cv A \code{cv_*()} result.
#' @keywords internal
#' @noRd
.outcome_fold_note <- function(cv) {
  st  <- cv$fold_status
  why <- st$message[st$status != "ok" & nzchar(st$message)]
  sprintf("%d of %d fold(s) not scored: %s",
          cv$n_folds_attempted - cv$n_folds_succeeded, cv$n_folds_attempted,
          c(why, "no reason given")[1L])
}


#' Fit and score one task
#'
#' Errors are returned as text and warnings collected, so one outcome cannot
#' stop the others, and neither is lost in a forked worker.
#' @keywords internal
#' @noRd
.run_outcome <- function(task, data_sf, folds, k, seed, metrics, cv, fit,
                         one_thread) {
  warned <- character(0)
  attempt <- function(expr) tryCatch(
    withCallingHandlers(expr, warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = function(e) structure(conditionMessage(e), class = "outcome_error"))
  restore <- .with_seed(seed)
  on.exit(restore(), add = TRUE)

  m    <- task$model
  args <- task$args
  base <- list(data_sf = data_sf, response_var = task$response_var,
               predictor_vars = task$predictor_vars)
  if (one_thread) {
    th <- c(GAM = "num_threads", RF = "num_threads", Bayesian = "cores")[m]
    if (!is.na(th) && is.null(args[[th]])) args[[th]] <- 1L
  }
  if (m %in% c("GAM", "Bayesian") && !is.null(task$family))
    args$family <- task$family

  out <- list(label = task$label, cv = NULL, fit = NULL, cv_error = NULL,
              fit_error = NULL)
  if (cv) {
    common <- c(base, list(folds = folds, k = k, seed = seed, metrics = metrics))
    r <- attempt(switch(m,
      GAM      = do.call(cv_gam, c(common, args)),
      RF       = do.call(cv_rf,  c(common, args)),
      GWR      = do.call(cv_gwr, c(common, args)),
      Bayesian = do.call(cv_bayes, c(common, list(fit_args = args)))))
    if (inherits(r, "outcome_error")) out$cv_error <- unclass(r)
    else {
      out$cv <- r
      if (r$n_folds_succeeded == 0L) out$cv_error <- .outcome_fold_note(r)
    }
  }
  if (fit) {
    if (m %in% c("RF", "Bayesian")) args$seed <- seed
    r <- attempt(do.call(switch(m, GAM = fit_gam_model, RF = fit_rf_model,
                                GWR = fit_gwr_model,
                                Bayesian = fit_bayesian_spatial_model),
                         c(base, args)))
    if (inherits(r, "outcome_error")) out$fit_error <- unclass(r)
    else out$fit <- r
  }
  out$warnings <- unique(warned)
  out
}


#' Model many outcomes in one call
#'
#' Fits and cross-validates one model per outcome on the same layer and the
#' same spatial folds, each with its own response type, predictors and
#' backend, and returns one table of scores.  An outcome that fails is
#' reported in the table and does not stop the others.
#'
#' @section Describing the outcomes:
#' When every outcome is modelled the same way, \code{outcomes} is a
#' character vector of response columns.  Otherwise it is a data frame with
#' one row per model:
#' \describe{
#'   \item{\code{response_var}}{The response column.  Required.  The same
#'     response can take several rows, to compare models of it.}
#'   \item{\code{family}}{A family name such as \code{"poisson"}, or a list
#'     column of family objects.}
#'   \item{\code{model}}{\code{"GAM"}, \code{"RF"}, \code{"GWR"} or
#'     \code{"Bayesian"}.}
#'   \item{\code{predictor_vars}}{A list column of character vectors.}
#'   \item{\code{label}}{A name for the row; by default the response, with
#'     the model added where a response is repeated.}
#' }
#' A column left out, or an \code{NA} (\code{NULL} in a list column), takes
#' the argument of the same name.  Only the GAM and the Bayesian GP have a
#' family; one other than gaussian given for \code{"RF"} or \code{"GWR"} is
#' an error.  Names follow the backend: see "Families" in
#' \code{\link{fit_gam_model}()}, and \code{brms::brmsfamily()}.
#'
#' @section Shared folds and missing values:
#' The folds are built once, on the rows where at least one outcome is
#' observed, and used for every outcome.  Each model then drops the rows
#' where its own response or predictors are missing, so \code{n_pred} can
#' differ between outcomes.  An outcome that is missing over a whole block
#' has fewer scored folds, which \code{n_folds_ok} shows.
#'
#' @section Comparing the scores:
#' RMSE and MAE are in the units of their response, so they compare models of
#' one response and not one response with another.  \code{R2} has no units
#' but suits continuous responses best; see "Which metrics survive a
#' non-Gaussian response" in \code{\link{model_metrics}()}, and pass a score
#' of your own as \code{metrics}.  When many outcomes are screened, some
#' score well by chance.
#'
#' @section Parallel runs:
#' \code{parallel} runs outcomes side by side, each on one thread, and gives
#' the same results as a sequential run.  GWR models run afterwards, one at a
#' time, for the reason \code{\link{cv_gwr}()} does not run its folds in
#' parallel.  So do Bayesian models: Stan's compiler for \pkg{rstan} can crash
#' in a parallel worker.  Their chains can run in parallel instead, with
#' \code{model_args = list(Bayesian = list(cores = 4))}.  Windows runs everything in sequence.
#'
#' @param data_sf An sf object with the responses, predictors and geometry.
#' @param outcomes The responses: a character vector, or a data frame; see
#'   "Describing the outcomes".
#' @param predictor_vars Predictor column names for the outcomes that name
#'   none of their own.
#' @param model Backend for the outcomes that name none: \code{"GAM"}
#'   (default), \code{"RF"}, \code{"GWR"} or \code{"Bayesian"}.
#' @param family Family for the outcomes that name none.  Default
#'   \code{NULL}, gaussian.
#' @param model_args Extra fitting arguments, as a list named by backend, for
#'   example \code{list(GAM = list(spatial_k = 60), RF = list(num_trees =
#'   300))}.  They apply to every outcome of that backend, in the
#'   cross-validation and in the final fit.
#' @param cv Logical; cross-validate each model.  Default \code{TRUE}.
#' @param fit Logical; fit each model to all its rows and keep the fit.
#'   Default \code{TRUE}.  \code{FALSE} saves time and memory when only the
#'   scores are wanted.
#' @param folds Folds from \code{\link{make_folds}()}, or a vector with one
#'   fold label per row.  Default \code{NULL}: \code{k} spatial blocks.
#' @param k,block_size,boundary Number of folds, smallest block edge and
#'   study area, passed to \code{\link{make_folds}()} when \code{folds} is
#'   \code{NULL}.  The layer is projected to the CRS of \code{boundary}, so
#'   \code{block_size} and a distance in \code{model_args} are in its units;
#'   a warning of class \code{spatialkit_boundary_moves_data} says so when
#'   that is not the CRS of projected data.
#' @param seed Seed for the folds and every model.  Default 123.
#' @param pointize How a feature that is not a point is reduced to one; see
#'   \code{\link{coerce_to_points}()}.
#' @param metrics Optional scoring function \code{function(y, yhat)}, applied
#'   to every outcome; see "Your own metrics" in \code{\link{cv_spatial}()}.
#' @param parallel Logical or positive integer: the number of outcomes to run
#'   at a time.  Default \code{FALSE}.
#' @param quiet Logical; do not print a line per outcome.
#'
#' @return An object of class \code{outcome_models}, a list with
#'   \describe{
#'     \item{\code{table}}{One row per model, in the order of
#'       \code{outcomes}: \code{label}, \code{response_var}, \code{model},
#'       \code{family}, \code{status} (\code{"ok"}; \code{"partial"} when some
#'       folds, or one of the two steps, failed; \code{"failed"}), \code{n}
#'       (rows in the final fit), \code{n_folds} and \code{n_folds_ok}, the
#'       pooled out-of-sample metrics of \code{\link{cv_spatial}()} with your
#'       own, \code{n_warnings} and \code{error}
#'       (why a fold, a cross-validation or a fit failed).}
#'     \item{\code{fits}}{The fitted models, a list named by \code{label};
#'       \code{NULL} for one that failed, or for all with \code{fit = FALSE}.}
#'     \item{\code{cv}}{The full cross-validation results, named the same
#'       way.}
#'     \item{\code{warnings}}{A data frame with \code{label} and
#'       \code{message}: the warnings each model raised, which are collected
#'       here and not raised one by one.}
#'     \item{\code{folds}}{The folds used; \code{NULL} with \code{cv = FALSE}.}
#'   }
#'   A warning of class \code{spatialkit_outcomes_incomplete} names the
#'   outcomes whose status is not \code{"ok"}.
#' @seealso \code{\link{compare_models_cv}()} to compare backends on one
#'   response, scored on the same rows.
#' @family cross-validation
#' @examplesIf requireNamespace("mgcv", quietly = TRUE)
#' library(sf)
#' set.seed(1)
#' n <- 200
#' x <- runif(n); y <- runif(n); a <- rnorm(n)
#' eta <- 0.4 * a + sin(5 * x)
#' dat <- st_as_sf(
#'   data.frame(x = 5e5 + 1000 * x, y = 5e6 + 1000 * y, a = a,
#'              price   = 10 + eta + rnorm(n, 0, 0.3),
#'              cases   = rpois(n, exp(0.5 + eta)),
#'              present = rbinom(n, 1, plogis(eta))),
#'   coords = c("x", "y"), crs = 32632
#' )
#' res <- model_outcomes(
#'   dat,
#'   data.frame(response_var = c("price", "cases", "present"),
#'              family       = c("gaussian", "poisson", "binomial")),
#'   predictor_vars = "a", k = 4, quiet = TRUE)
#' res
#' predict(res$fits$cases, newdata = dat[1:3, ])
#' @export
model_outcomes <- function(data_sf, outcomes, predictor_vars = NULL,
                           model = "GAM", family = NULL, model_args = list(),
                           cv = TRUE, fit = TRUE, folds = NULL, k = 5,
                           seed = 123, block_size = NULL, boundary = NULL,
                           pointize = "auto", metrics = NULL,
                           parallel = FALSE, quiet = FALSE) {
  if (!inherits(data_sf, "sf"))
    stop("model_outcomes(): `data_sf` must be an sf object.", call. = FALSE)
  for (a in c("cv", "fit", "quiet"))
    if (!isTRUE(get(a)) && !isFALSE(get(a)))
      stop("model_outcomes(): `", a, "` must be TRUE or FALSE.", call. = FALSE)
  if (!cv && !fit)
    stop("model_outcomes(): `cv` and `fit` are both FALSE, so there is ",
         "nothing to do.", call. = FALSE)
  metrics <- .check_metrics_fn(metrics, "model_outcomes")
  # Two columns of one name were both renamed, and `status`, which print()
  # and the warning about failed outcomes read, was gone.
  own <- intersect(.user_metric_names(metrics),
                   c("label", "response_var", "model", "family", "status", "n",
                     "n_folds", "n_folds_ok", "n_warnings", "error"))
  if (length(own))
    stop("model_outcomes(): `metrics` returns ", paste(sQuote(own, FALSE), collapse = ", "),
         ", the name of a column of the outcome table. Use other names.",
         call. = FALSE)
  tasks <- .outcome_tasks(outcomes,
                          setdiff(names(data_sf), attr(data_sf, "sf_column")),
                          predictor_vars, model, family, model_args)
  models <- vapply(tasks, `[[`, "", "model")
  resps  <- vapply(tasks, `[[`, "", "response_var")
  for (m in unique(models)) if (!.model_available(m))
    stop(sprintf("model_outcomes(): model \"%s\" needs package '%s'.", m,
                 c(GAM = "mgcv", RF = "ranger", GWR = "sp", Bayesian = "brms")[[m]]),
         call. = FALSE)
  data_sf <- .int64_to_double(
    data_sf, unique(c(resps, unlist(lapply(tasks, `[[`, "predictor_vars")))))

  if (!("..row_id" %in% names(data_sf))) data_sf$..row_id <- seq_len(nrow(data_sf))
  .check_row_ids(data_sf$..row_id, "model_outcomes")
  if (cv && !is.null(folds)) {
    folds <- .folds_from_labels(.int64_row_ids(folds), data_sf, "model_outcomes")
    .check_fold_probe(folds, data_sf, "model_outcomes")
    .warn_fold_args_ignored(folds, block_size, FALSE, "model_outcomes")
  }

  # Points and projection once, for every outcome: left to each model, a CRS
  # chosen from the extent of its own complete rows could differ between
  # outcomes.  The row ID stands in for a response, so only rows without a
  # location are dropped here.
  .warn_boundary_moves_data(
    data_sf, boundary,
    c(if (cv && is.null(folds) && !is.null(block_size)) "block_size",
      unlist(lapply(unique(models), function(m)
        .backend_distance_args(m, model_args[[m]])))),
    "model_outcomes")
  boundary <- .cv_boundary_crs(boundary, "model_outcomes")
  pts <- prep_model_data(data_sf, "..row_id", character(0), boundary, pointize)

  if (cv && is.null(folds)) {
    att <- sf::st_drop_geometry(pts)[, unique(resps), drop = FALSE]
    src <- pts[rowSums(!is.na(att)) > 0L, , drop = FALSE]
    .warn_global_distances(data_sf, pts, "model_outcomes",
                           .block_distance_what(block_size, FALSE), boundary)
    folds <- make_folds(src, k = k, method = "block_kfold",
                        seed = if (is.null(seed)) 123L else seed,
                        boundary = .cv_boundary_crs(boundary, "model_outcomes",
                                                    to = pts),
                        block_size = block_size)
    # Of the layer as given, not of the prepared points, as the folds
    # returned are used with it, and of the rows the folds hold: a probe of
    # rows without an outcome has none in common with the rows of a fit.
    folds$params$row_probe <- .fold_row_probe(
      data_sf[data_sf$..row_id %in% src$..row_id, , drop = FALSE])
  }
  # Checked above against the layer as given; the models get the prepared one.
  # Only their copy goes without the probe: the folds returned without it were
  # accepted on the same rows in another order and on other layers.
  run_folds <- folds
  if (is.list(run_folds) && is.list(run_folds$params))
    run_folds$params$row_probe <- NULL

  seeds <- if (is.null(seed)) sample.int(.Machine$integer.max, length(tasks))
           else rep(seed, length(tasks))
  cores <- if (length(tasks) > 1L) .resolve_n_cores(parallel) else 1L
  run <- function(i, one_thread) {
    if (!quiet)
      message(sprintf("model_outcomes(): %s (%s), %d of %d", tasks[[i]]$label,
                      models[i], i, length(tasks)))
    .run_outcome(tasks[[i]], pts, run_folds, k, seeds[i], metrics, cv, fit, one_thread)
  }
  results <- vector("list", length(tasks))
  # rstan::stanc() runs in a V8 engine set up when rstan is loaded, as it is
  # by now where a Bayesian model is asked for, and that engine does not
  # survive a fork: every worker crashed.
  forked <- if (cores > 1L) which(!models %in% c("GWR", "Bayesian")) else integer(0)
  if (length(forked))
    results[forked] <- parallel::mclapply(forked, run, one_thread = TRUE,
                                          mc.cores = cores, mc.preschedule = FALSE)
  for (i in setdiff(seq_along(tasks), forked)) results[[i]] <- run(i, FALSE)

  # A worker that was killed hands back NULL, one that failed outside
  # .run_outcome()'s own handlers a try-error.
  for (i in forked) if (!is.list(results[[i]])) {
    why <- if (inherits(results[[i]], "try-error")) .try_error_message(results[[i]])
           else paste0("the parallel worker delivered no result (killed, for ",
                       "example for lack of memory)")
    results[[i]] <- list(cv = NULL, fit = NULL, warnings = character(0),
                         cv_error = if (cv) why, fit_error = if (fit) why)
  }

  labels <- vapply(tasks, `[[`, "", "label")
  rows <- lapply(seq_along(tasks), function(i) {
    r <- results[[i]]
    n_f  <- if (is.null(r$cv)) NA_integer_ else as.integer(r$cv$n_folds_attempted)
    n_ok <- if (is.null(r$cv)) NA_integer_ else as.integer(r$cv$n_folds_succeeded)
    bad  <- c(!is.null(r$cv_error), !is.null(r$fit_error))[c(cv, fit)]
    head <- data.frame(
      label = labels[i], response_var = resps[i], model = models[i],
      family = tasks[[i]]$family_name,
      status = if (all(bad)) "failed"
               else if (any(bad) || isTRUE(n_ok < n_f)) "partial" else "ok",
      n = if (is.null(r$fit)) NA_integer_ else as.integer(r$fit$n),
      stringsAsFactors = FALSE)
    if (cv) {
      head$n_folds <- n_f; head$n_folds_ok <- n_ok
      # Typed NA columns for a run without a result.
      ov <- if (is.null(r$cv))
        .cv_overall_metrics(data.frame(y = numeric(0), yhat = numeric(0)), metrics)
      else r$cv$overall
      ov$Adj_R2 <- NULL                       # NA for every backend
      head <- cbind(head, ov)
    }
    err <- c(if (!is.null(r$cv_error)) paste("cv:", r$cv_error)
             else if (isTRUE(n_ok < n_f)) paste("cv:", .outcome_fold_note(r$cv)),
             if (!is.null(r$fit_error)) paste("fit:", r$fit_error))
    head$n_warnings <- length(r$warnings)
    head$error <- if (length(err)) paste(err, collapse = "; ") else NA_character_
    head
  })
  tab <- as.data.frame(dplyr::bind_rows(rows))

  named <- function(el) stats::setNames(lapply(results, `[[`, el), labels)
  warned <- do.call(rbind, lapply(seq_along(results), function(i)
    data.frame(label = rep(labels[i], length(results[[i]]$warnings)),
               message = as.character(results[[i]]$warnings),
               stringsAsFactors = FALSE)))
  not_ok <- tab$label[tab$status != "ok"]
  if (length(not_ok))
    .warn_classed("spatialkit_outcomes_incomplete",
                  paste0("model_outcomes(): %d of %d model(s) failed or are ",
                         "incomplete: %s. Read `status` and `error` in $table, ",
                         "and $warnings."),
                  length(not_ok), nrow(tab),
                  paste(c(utils::head(not_ok, 10L),
                          if (length(not_ok) > 10L) "..."), collapse = ", "),
                  data = list(labels = not_ok))
  structure(list(table = tab, fits = named("fit"), cv = named("cv"),
                 warnings = warned, folds = if (cv) folds),
            class = "outcome_models")
}


#' @rdname model_outcomes
#' @param x An \code{outcome_models} object.
#' @param ... Not used.
#' @export
print.outcome_models <- function(x, ...) {
  st <- table(factor(x$table$status, c("ok", "partial", "failed")))
  cat(sprintf("<outcome_models> %d model(s): %d ok, %d partial, %d failed\n",
              nrow(x$table), st[["ok"]], st[["partial"]], st[["failed"]]))
  show <- intersect(c("label", "model", "family", "status", "n", "n_pred",
                      "RMSE", "MAE", "R2"), names(x$table))
  print(x$table[, show, drop = FALSE], row.names = FALSE, digits = 3)
  if (nrow(x$warnings))
    cat(sprintf("%d warning(s) collected in $warnings.\n", nrow(x$warnings)))
  if ("RMSE" %in% show && length(unique(x$table$response_var)) > 1L)
    cat("RMSE and MAE are in each response's own units.\n")
  invisible(x)
}
