# Defects found in the second review after 3.0.0: cross-validation, folds,
# feature selection and the autocorrelation range.

r5_pts <- function(n = 120, seed = 1) {
  set.seed(seed)
  d <- data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000),
                  a = rnorm(n), b = rnorm(n))
  d$z <- 10 + 2 * d$a + sin(d$x / 200) + rnorm(n, 0, .5)
  sf::st_as_sf(d, coords = c("x", "y"), crs = 32632)
}
hush <- function(e) suppressMessages(suppressWarnings(e))

test_that("cv_gwr() and cv_bayes() take a model without predictors", {
  skip_if_not_installed("GWmodel")
  s <- r5_pts(80); f <- make_folds(s, 3, "block_kfold", seed = 1)
  ref <- hush(cv_spatial(s, "z", character(0), folds = f, fit_fn = function(tr)
    fit_gwr_model(tr, "z", character(0), bandwidth = 30)))
  got <- hush(cv_gwr(s, "z", character(0), bandwidth = 30, folds = f))
  expect_equal(got$overall$RMSE, ref$overall$RMSE)
  testthat::local_mocked_bindings(
    fit_bayesian_spatial_model = function(data_sf, response_var, predictor_vars, ...)
      lm_spatial_fit(data_sf, response_var, predictor_vars), .package = "spatialkit")
  expect_true(is.finite(hush(cv_bayes(s, "z", character(0), folds = f))$overall$RMSE))
})

test_that("one row that cannot be predicted does not take its fold's coverage", {
  registerS3method("predict", "r5_navec", function(object, newdata = NULL, draws = FALSE, ...) {
    m <- predict.lmsurf_fit(object, newdata, draws = draws)
    bad <- newdata$cover == "rare"
    if (draws) m[, bad] <- NA else m[bad] <- NA
    m
  })
  testthat::local_mocked_bindings(
    fit_bayesian_spatial_model = function(data_sf, response_var, predictor_vars, ...) {
      f <- lm_spatial_fit(data_sf, response_var, predictor_vars)
      class(f) <- c("r5_navec", class(f)); f
    }, .package = "spatialkit")
  s <- r5_pts(); s$cover <- "u"
  f <- make_folds(s, 3, "random_kfold", seed = 1)
  s$cover[f$folds[[1]]$test[1]] <- "rare"
  r <- hush(cv_bayes(s, "z", "a", folds = f))
  expect_true(all(is.finite(r$fold_metrics$coverage_95)))
  expect_true(all(is.finite(r$fold_metrics$CRPS)))
})

test_that("the hold-out score follows `seed` and leaves the session's stream", {
  boot <- function(tr, v) lm_spatial_fit(tr[sample(nrow(tr), replace = TRUE), ], "z", v)
  run <- function(j) {
    set.seed(j)
    r <- hush(select_features_forward(r5, "z", c("a", "b"), boot, k = 3,
                                      select_on = "split", seed = 1, quiet = TRUE))
    c(r$score_holdout, runif(1))
  }
  r5 <- r5_pts(150)
  a <- run(1); b <- run(2)
  expect_identical(a[1], b[1])
  set.seed(1); expect_identical(a[2], runif(1))
})

test_that("the sweep lays its folds in the `boundary` it is given", {
  s <- r5_pts(150)
  bd <- sf::st_buffer(sf::st_union(s), 400, nQuadSegs = 1)
  fit <- function(tr) lm_spatial_fit(tr, "z", "a")
  sw <- hush(cv_block_size_sweep(s, "z", "a", fit, block_sizes = 300, k = 4,
                                 boundary = bd, sac = 300, quiet = TRUE))
  cv <- hush(cv_spatial(s, "z", "a", fit, k = 4, block_size = 300, boundary = bd))
  expect_equal(sw$value[sw$block_size %in% 300], cv$overall$RMSE)
  # A boundary far wider than the data: the finest sizes of the default ladder
  # pass the limit on blocks over it and are left out.
  far <- sf::st_buffer(sf::st_union(s), 30000)
  sw <- hush(cv_block_size_sweep(s, "z", "a", fit, k = 4, n_sizes = 4, sac = 300,
                                 boundary = far, quiet = TRUE))
  expect_equal(sum(is.finite(sw$block_size)), 4)
  # A boundary in degrees is measured in the CRS of the points.
  ll <- sf::st_transform(bd, 4326)
  a <- hush(cv_block_size_sweep(s, "z", "a", fit, block_sizes = c(150, 300), k = 4,
                                boundary = ll, sac = 300, quiet = TRUE))
  expect_equal(a$value[a$block_size %in% 300], cv$overall$RMSE)
  expect_equal(sum(is.finite(a$block_size)), 2)
})

test_that("a fold of labels is matched to row ids of any type", {
  s <- r5_pts(90); s$..row_id <- factor(sprintf("r%03d", 1:90))
  r <- hush(cv_spatial(s, "z", "a", function(tr) lm_spatial_fit(tr, "z", "a"),
                       folds = rep(1:3, 30)))
  expect_equal(r$n_unknown_ids, 0)
  s <- r5_pts(90); s$..row_id <- 1:90
  f <- list(list(train = c(31:90, 100000L), test = c(1:30)),
            list(train = 1:60, test = factor(c(61:90, 100000L))),
            list(train = c(1:30, 61:90, 1e5), test = 31:60))
  r <- hush(cv_spatial(s, "z", "a", function(tr) lm_spatial_fit(tr, "z", "a"), folds = f))
  expect_equal(r$n_unknown_ids, 1)
})

test_that("REML detrending takes any column name and an unused level", {
  skip_if_not_installed("nlme"); skip_if_not_installed("gstat")
  set.seed(2); n <- 150
  x <- 5e5 + runif(n, 0, 1000); y <- 5e6 + runif(n, 0, 1000)
  e <- as.numeric(t(chol(exp(-as.matrix(dist(cbind(x, y))) / 80) + diag(.2, n))) %*% rnorm(n))
  d <- data.frame(x, y, m = rnorm(n), g = factor(sample(c("a", "b"), n, TRUE)))
  d$r <- d$m + (d$g == "b") + e
  rng <- function(d, r, v) hush(estimate_sac_range(
    sf::st_as_sf(d, coords = c("x", "y"), crs = 32632), r, v, detrend = "reml"))
  ref <- rng(d, "r", "m")
  expect_identical(attr(ref, "detrend_method"), "reml")
  d2 <- d; names(d2)[c(3, 5)] <- c("my m", "r-1")
  got <- rng(d2, "r-1", "my m")
  expect_identical(attr(got, "detrend_method"), "reml")
  expect_equal(as.numeric(got), as.numeric(ref), tolerance = 1e-6)
  d3 <- d; levels(d3$g) <- c("a", "b", "unused")
  a <- rng(d, "r", "g"); b <- rng(d3, "r", "g")
  expect_identical(attr(b, "detrend_method"), attr(a, "detrend_method"))
  expect_equal(as.numeric(b), as.numeric(a), tolerance = 1e-6)
})

test_that("knndm clusters do not depend on the row order", {
  set.seed(5)
  z <- cbind(rep(1:12, 8), rep(1:8, each = 12)) * 100
  o <- sample(nrow(z)); target <- rep(400, 50)
  run <- function(xy) { set.seed(1); .knndm_folds(xy, target, 4L) }
  a <- run(z); b <- run(z[o, ])
  cl <- !is.na(a$candidates$n_clusters)
  expect_true(any(cl))
  expect_equal(b$candidates[cl, ], a$candidates[cl, ])
  if (a$chosen > 1L) expect_identical(b$fold, a$fold[o])
})
