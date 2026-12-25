# =============================================================================
# model_outcomes(): many outcomes in one call
# =============================================================================

skip_if_not_installed("mgcv")

mk_oc <- function(...) data.frame(response_var = c("price", "cases", "present"),
                                  family = c(NA, "poisson", "binomial"), ...)

test_that("each outcome gets the score its own cv_gam() gives on the folds", {
  d <- mk_gam_pts()
  folds <- make_folds(d, k = 3, method = "block_kfold", seed = 1)
  res <- model_outcomes(d, mk_oc(), "a", folds = folds, quiet = TRUE)
  expect_s3_class(res, "outcome_models")
  expect_identical(res$table$label, c("price", "cases", "present"))
  expect_identical(res$table$family, c("gaussian", "poisson", "binomial"))
  expect_true(all(res$table$status == "ok"))
  ref <- cv_gam(d, "cases", "a", family = "poisson", folds = folds)
  expect_equal(res$table$RMSE[2], ref$overall$RMSE)
  expect_equal(fitted(res$fits$cases),
               fitted(fit_gam_model(d, "cases", "a", family = "poisson")))
  expect_output(print(res), "3 ok")
})

test_that("one failing outcome is reported and does not stop the others", {
  d <- mk_gam_pts()
  d$empty <- NA_real_
  d$cases[1:30] <- NA
  expect_warning(
    res <- model_outcomes(d, c("price", "g", "empty", "cases"), "a", k = 3,
                          quiet = TRUE),
    class = "spatialkit_outcomes_incomplete")
  expect_identical(res$table$status, c("ok", "failed", "failed", "ok"))
  expect_match(res$table$error[2], "is character")
  expect_null(res$fits$g)
  expect_named(res$fits, res$table$label)
  expect_identical(res$table$n[4], nrow(d) - 30L)
  # The dropped rows were warned about, and the warning is kept.
  expect_match(res$warnings$message[res$warnings$label == "cases"], "dropped 30")
  # Shared folds: a row is held out in the same fold for every outcome.
  p <- merge(res$cv$price$predictions, res$cv$cases$predictions, by = "..row_id")
  expect_identical(p$fold.x, p$fold.y)
})

test_that("an outcome missing over a block is partial, with the reason", {
  d <- mk_gam_pts()
  west <- sf::st_coordinates(d)[, 1] < 5e5 + 500
  d$cases[west] <- NA
  expect_warning(
    res <- model_outcomes(d, c("price", "cases"), "a", quiet = TRUE,
                          folds = ifelse(west, 1, 1 + rep(1:2, length.out = nrow(d)))),
    class = "spatialkit_outcomes_incomplete")
  expect_identical(res$table$status, c("ok", "partial"))
  expect_identical(res$table$n_folds_ok, c(3L, 2L))
  expect_match(res$table$error[2], "1 of 3 fold")
})

test_that("models, predictors and arguments can differ by row", {
  skip_if_not_installed("ranger")
  d <- mk_gam_pts()
  oc <- data.frame(response_var = c("price", "price", "cases"),
                   model = c("GAM", "RF", NA), family = c(NA, NA, "nb"))
  oc$predictor_vars <- list(NULL, c("a", "g"), "a")
  res <- model_outcomes(d, oc, "a", cv = FALSE, quiet = TRUE,
                        model_args = list(GAM = list(spatial_k = 15),
                                          RF = list(num_trees = 30)))
  expect_identical(res$table$label, c("price_GAM", "price_RF", "cases"))
  expect_identical(res$fits$price_RF$info$num_trees, 30L)
  expect_identical(res$fits$price_RF$predictor_vars, c("a", "g"))
  expect_identical(res$fits$cases$info$spatial_k, 15L)
  expect_null(res$folds)
  expect_false("RMSE" %in% names(res$table))
})

test_that("a parallel run gives the sequential results", {
  skip_on_os("windows")
  d <- mk_gam_pts()
  a <- model_outcomes(d, mk_oc(), "a", k = 3, fit = FALSE, quiet = TRUE)
  b <- model_outcomes(d, mk_oc(), "a", k = 3, fit = FALSE, quiet = TRUE, parallel = 2)
  expect_identical(a$table, b$table)
})

test_that("mistakes in the call stop before anything is fitted", {
  d <- mk_gam_pts(40)
  run <- function(oc, ...) model_outcomes(d, oc, "a", ..., quiet = TRUE)
  expect_error(run(c("price", "nope")), "row 2.*no column 'nope'")
  expect_error(run("price", model = "XGB"), "unknown model 'XGB'")
  expect_error(run("cases", family = "poison"), "row 1.*unknown `family`")
  expect_error(run("cases", family = "poisson", model = "RF"), "RF has no `family`")
  expect_error(run("a"), "among its own predictors")
  expect_error(run(data.frame(response_var = "price", fam = "x")), "does not read")
  expect_error(run("price", model_args = list(GAM = list(seed = 1))), "sets itself")
  expect_error(run("price", cv = FALSE, fit = FALSE), "nothing to do")
  expect_error(model_outcomes(d, "price"), "no predictors given")
})
