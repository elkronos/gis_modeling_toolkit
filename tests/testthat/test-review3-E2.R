# A row that a supplied fold named several times in `test` was predicted and
# scored that many times: the pooled RMSE and n_pred were wrong.

.e2 <- local({
  set.seed(2); n <- 30
  d <- sf::st_as_sf(data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000),
                               a = rnorm(n)), coords = c("x", "y"), crs = 32632)
  d$z <- 1 + 2 * d$a + rnorm(n); d$z[3] <- d$z[3] + 25
  clean <- list(list(train = 11:30, test = 1:10),
                list(train = c(1:10, 21:30), test = 11:20),
                list(train = 1:20, test = 21:30))
  twice <- clean; twice[[1L]]$test <- c(1:10, 3L, 3L, 3L)
  list(d = d, clean = clean, twice = twice)
})
.e2_fit <- function(tr) lm_spatial_fit(tr, "z", "a")
.e2_run <- function(expr) {
  w <- list()
  v <- withCallingHandlers(expr,
    warning = function(c) { w[[length(w) + 1L]] <<- c; invokeRestart("muffleWarning") },
    message = function(m) invokeRestart("muffleMessage"))
  list(value = v, w = w)
}

test_that("a row repeated in one fold's test set is scored once, with one warning", {
  a <- .e2_run(cv_spatial(.e2$d, "z", "a", fit_fn = .e2_fit, folds = .e2$clean))
  b <- .e2_run(cv_spatial(.e2$d, "z", "a", fit_fn = .e2_fit, folds = .e2$twice))
  expect_length(a$w, 0L)
  expect_length(b$w, 1L)
  expect_s3_class(b$w[[1L]], "spatialkit_fold_test_repeated")
  expect_match(conditionMessage(b$w[[1L]]), "1 fold.*fold 1, row ID 3.*3 repeat")
  expect_equal(b$value$overall, a$value$overall)
  expect_equal(b$value$predictions, a$value$predictions)
  expect_identical(b$value$fold_metrics$n_test, rep(10L, 3L))
})

test_that("compare_models_cv() says it once for all its models", {
  skip_if_not_installed("sp"); skip_if_not_installed("mgcv")
  r <- .e2_run(compare_models_cv(.e2$d, "z", "a", models = c("GWR", "GAM"),
                                 folds = .e2$twice, quiet = TRUE,
                                 gwr_args = list(bandwidth = 18)))
  rep <- Filter(function(c) inherits(c, "spatialkit_fold_test_repeated"), r$w)
  expect_length(rep, 1L)
  expect_identical(r$value$overall$n_pred, c(30L, 30L))
})

test_that("repeats in train and rows held out by several folds are used as given", {
  boot <- .e2$clean; boot[[1L]]$train <- c(11:30, rep(12L, 20))
  r <- .e2_run(cv_spatial(.e2$d, "z", "a", fit_fn = .e2_fit, folds = boot))
  expect_length(r$w, 0L)
  expect_identical(r$value$fold_metrics$n_train[1L], 40L)
  r <- .e2_run(cv_spatial(.e2$d, "z", "a", fit_fn = .e2_fit,
                          folds = c(.e2$clean, .e2$clean)))
  expect_length(r$w, 0L)
  expect_identical(nrow(r$value$predictions), 60L)
})

test_that("fold_separation() counts a repeated test row once", {
  a <- .e2_run(fold_separation(.e2$clean, .e2$d))
  b <- .e2_run(fold_separation(.e2$twice, .e2$d))
  expect_length(b$w, 1L)
  expect_s3_class(b$w[[1L]], "spatialkit_fold_test_repeated")
  expect_equal(b$value, a$value)
})
