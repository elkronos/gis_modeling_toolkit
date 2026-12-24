# Defects found in the review after 3.0.0: fold construction, the
# cross-validation runners and the comparisons built on them.

r4_cv <- function(n = 120, seed = 1) {
  set.seed(seed)
  d <- data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000),
                  a = rnorm(n), b = rnorm(n), c = rnorm(n))
  d$z <- 10 + 2 * d$a - d$b + rnorm(n, 0, .5)
  sf::st_as_sf(d, coords = c("x", "y"), crs = 32632)
}

test_that("estimate_sac_range() detrends on a predictor of any name", {
  skip_if_not_installed("gstat")
  p <- r4_cv(200)
  xy <- sf::st_coordinates(p)
  p$z <- drop(t(chol(exp(-as.matrix(dist(xy)) / 60) + diag(.1, 200))) %*% rnorm(200)) + 3 * p$a
  p[["B5-B4"]] <- p$a
  range_on <- function(v) suppressWarnings(estimate_sac_range(p, "z", v))
  expect_equal(as.numeric(range_on("B5-B4")), as.numeric(range_on("a")))
  expect_identical(attr(range_on("B5-B4"), "detrended"), attr(range_on("a"), "detrended"))
  expect_equal(as.numeric(range_on(c("a", "a"))), as.numeric(range_on("a")))
  expect_error(estimate_sac_range(p, "z", c("a", "z")), "z")
})

test_that("make_folds() checks what its leakage diagnostic reads", {
  p <- r4_cv()
  bad <- function(...) make_folds(p, k = 4, method = "block_kfold", block_size = 100,
                                  response_var = "z", seed = 1, ...)
  expect_error(bad(predictor_vars = "gg"), "gg")
  expect_error(bad(range_frac = -1), "range_frac")
  expect_error(make_folds(p, k = 4, method = "block_kfold", auto_range = NA, seed = 1), "auto_range")
})

test_that("make_folds() warns of an argument its method does not read", {
  p <- r4_cv(); p$site <- rep(1:30, 4)
  expect_warning(make_folds(p, k = 4, block_size = 250, seed = 1),
                 "block_size", class = "spatialkit_fold_args_ignored")
  expect_warning(make_folds(p, k = 4, group_var = "site", seed = 1),
                 "group_var", class = "spatialkit_fold_args_ignored")
  expect_no_warning(make_folds(p, k = 4, seed = 1))
})

test_that("folds from a CRS given as a PROJ string are not compared with another unit", {
  set.seed(1)
  crs <- "+proj=laea +lat_0=50 +lon_0=10 +datum=WGS84 +units=%s"
  read_back <- function(x) {
    f <- withr::local_tempfile(fileext = ".gpkg")
    sf::st_write(x, f, quiet = TRUE); sf::st_read(f, quiet = TRUE)
  }
  m <- sf::st_as_sf(data.frame(x = runif(60, 0, 1e4), y = runif(60, 0, 1e4)),
                    coords = c("x", "y"), crs = sprintf(crs, "m"))
  km <- read_back(sf::st_transform(m, sprintf(crs, "km"))); m <- read_back(m)
  f <- make_folds(m, k = 4, method = "block_kfold", block_size = 2500, seed = 1)
  f$params$sac_range <- 3000
  same  <- attr(suppressWarnings(fold_separation(f, m)),  "pooled")$mean_cor
  other <- attr(suppressWarnings(fold_separation(f, km)), "pooled")$mean_cor
  # 3000 metres read as kilometres would make every correlation about 1.
  expect_true(is.finite(same))
  expect_equal(other, same, tolerance = 1e-6)
})

test_that("fold_separation() refuses a range that is not one", {
  p <- r4_cv(60); f <- make_folds(p, k = 4, seed = 1)
  expect_error(fold_separation(f, p, sac = -5), "sac")
})

test_that("compare_models_cv() cuts its folds on the rows a model can use", {
  skip_if_not_installed("ranger")
  p <- r4_cv(200)
  p$z[sf::st_coordinates(p)[, 1] > 5e5 + 350] <- NA
  quiet <- function(e) suppressMessages(suppressWarnings(e))
  args <- list(num_trees = 20)
  shared <- quiet(compare_models_cv(p, "z", c("a", "b"), models = "RF", k = 5, quiet = TRUE,
                                    rf_args = args))$rf_cv
  alone  <- quiet(cv_rf(p, "z", c("a", "b"), k = 5, num_trees = 20))
  full   <- quiet(cv_rf(p[!is.na(p$z), ], "z", c("a", "b"), k = 5, num_trees = 20))
  expect_equal(shared$overall$RMSE, alone$overall$RMSE)
  expect_equal(shared$fold_metrics$n_test, full$fold_metrics$n_test)
  p$..row_id <- seq_len(200); gone <- which(is.na(p$z))[1]
  p$..row_id[gone] <- p$..row_id[which(!is.na(p$z))[1]]
  expect_error(quiet(compare_models_cv(p, "z", "a", models = "RF", k = 5, rf_args = args)),
               "compare_models_cv\\(\\): `..row_id` has 1 duplicated")
})

test_that("a block-size sweep lays its blocks over the rows a model can use", {
  p <- r4_cv(100)
  far <- p[1:30, ]; far$z <- NA_real_
  sf::st_geometry(far) <- sf::st_sfc(lapply(1:30, function(i) sf::st_point(c(5e5 + i * 1000, 5e6))),
                                     crs = 32632)
  sweep_on <- function(x) suppressMessages(suppressWarnings(
    cv_block_size_sweep(x, "z", "a", k = 3, block_sizes = c(200, 200.0001), sac = 100, quiet = TRUE,
                        fit_fn = function(t) fit_rf_model(t, "z", "a", num_trees = 5))))
  skip_if_not_installed("ranger")
  a <- sweep_on(p); b <- sweep_on(rbind(p, far))
  # The cross-validations kept with the result count the rows left out.
  table_of <- function(x) `attributes<-`(as.list(x), NULL)
  expect_equal(table_of(b), table_of(a))
  # Two sizes equal to six figures keep a result each (and the random folds).
  expect_length(attr(a, "results"), nrow(a))
  expect_error(plot(a[, 1:4]), "column subset")
  expect_error(cv_block_size_sweep(p, "z", "a", fit_fn = identity, max_fits = NA), "`max_fits`")
})

test_that("models scored on different numbers of rows are said to be", {
  skip_if_not_installed("ranger")
  p <- r4_cv(); p$b[1:40] <- NA
  a <- fit_rf_model(p, "z", "a", num_trees = 60)
  b <- suppressWarnings(fit_rf_model(p, "z", c("a", "b"), num_trees = 60))
  expect_warning(evaluate_insample(list(A = a, B = b), newdata = p), "different numbers of rows.*A: n = 120.*B: n = 80")
  expect_no_warning(evaluate_insample(list(A = a, B = a), newdata = p))
})

test_that("select_features_forward() says at once what no set could be scored with", {
  p <- r4_cv(); p[["B5-B4"]] <- p$a
  go <- function(...) select_features_forward(p, ..., k = 3, quiet = TRUE,
                                              fit_fn = function(t, v) stop("not reached"))
  expect_error(go("z", c("B5-B4", "b")), "B5-B4.*syntactically")
  expect_error(go("z", c("a", "z")), "also in")
  expect_error(go("nope", "a"), "'nope' is absent")
  expect_error(go("z", "a", max_vars = -1), "`max_vars`")
  expect_error(go("z", "a", max_fits = NA), "`max_fits`")
})

test_that("cv_gwr()'s formula is one string", {
  p <- r4_cv()
  long <- paste0("a_rather_long_predictor_name_", 1:4)
  for (v in long) p[[v]] <- rnorm(120)
  r <- suppressMessages(suppressWarnings(cv_gwr(p, "z", long, k = 3, bandwidth = 80)))
  expect_identical(r$formula, paste("z ~", paste(long, collapse = " + ")))
})

test_that("neighbours at a repeated location are the others there, as the dense path has them", {
  set.seed(1)
  xy <- cbind(runif(12, 0, 100), runif(12, 0, 100))[c(rep(1:4, each = 7), 5:12, 5, 6), ]
  pairs <- function(fnn, k) {
    r <- spatialkit:::.knn_pairs(xy, k = k, use_fnn = fnn)
    W <- matrix(0, nrow(xy), nrow(xy)); W[cbind(r$i, r$j)] <- r$w; W
  }
  for (k in c(1, 3, 6, 8)) expect_equal(pairs(TRUE, k), pairs(FALSE, k), tolerance = 1e-14)
  testthat::local_mocked_bindings(.KNN_COLOCATED_MAX = 50)
  expect_error(pairs(TRUE, 3), "distinct locations")
  # Said, and the comparison goes on without it.
  skip_if_not_installed("ranger")
  p <- r4_cv(40)
  sf::st_geometry(p) <- sf::st_sfc(lapply(rep(1:4, 10), function(i) sf::st_point(c(5e5 + i, 5e6))),
                                   crs = 32632)
  f <- fit_rf_model(p, "z", "a", num_trees = 60)
  expect_warning(expect_null(residual_morans_i(f)), "4 distinct locations")
  expect_true(is.finite(suppressWarnings(compare_models(list(RF = f)))$RMSE))
})

test_that("Moran's I does not move with the unit of the weights", {
  skip_if_not_installed("ranger")
  p <- r4_cv(40)
  f <- fit_rf_model(p, "z", "a", num_trees = 60)
  W <- 1 / as.matrix(dist(sf::st_coordinates(p)))^4; diag(W) <- 0
  a <- residual_morans_i(f, weights = W)
  for (s in c(1e-12, 1e150)) {
    b <- residual_morans_i(f, weights = W * s)
    expect_equal(b$z, a$z); expect_equal(b$observed, a$observed)
  }
  expect_warning(expect_null(residual_morans_i(f, weights = 0 * W)), "degenerate")
})
