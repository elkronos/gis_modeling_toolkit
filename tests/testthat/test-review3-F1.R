# A column of class integer64 holds 64-bit integers in the bytes of doubles
# and passes is.numeric().  Every function that reads variables has to give
# what it gives for the same whole numbers as doubles.  The class is built
# from bytes here, so the tests need no bit64 -- without which as.numeric()
# and a row subset read the raw bytes too.

f1_int64 <- function(v) {
  na <- is.na(v)
  v[na] <- 0
  hi <- floor(v / 2^32)
  lo <- v - hi * 2^32
  lo <- ifelse(lo >= 2^31, lo - 2^32, lo)
  hi[na] <- -2^31
  int <- function(h) suppressWarnings(as.integer(h))   # -2^31 is NA's pattern
  halves <- rbind(int(lo), int(hi))
  if (!identical(.Platform$endian, "little")) halves <- halves[2:1, , drop = FALSE]
  structure(readBin(writeBin(as.vector(halves), raw()), "double", n = length(v)),
            class = "integer64")
}

f1_layer <- function(n = 120) {
  set.seed(1)
  x <- runif(n) * 1000
  y <- runif(n) * 1000
  a <- round(rnorm(n, 200, 60))
  b <- round(rnorm(n, 0, 50))
  # A series with a range, for the variogram.
  s <- 1000 + 200 * drop(crossprod(
    chol(exp(-as.matrix(stats::dist(cbind(x, y))) / 150) + diag(0.05, n)), rnorm(n)))
  sf::st_as_sf(
    data.frame(x = 5e5 + x, y = 5e6 + y, a = a, b = b,
               z = round(1000 + 5 * a + 3 * b + 300 * sin(x / 150) + rnorm(n, 0, 20)),
               bin = rep(c(0, 1, 1), length.out = n), s = round(s),
               poly_id = rep(1:4, length.out = n)),
    coords = c("x", "y"), crs = 32632)
}

f1_as64 <- function(d, cols = c("a", "b", "z", "bin", "s")) {
  for (cn in intersect(cols, names(d))) d[[cn]] <- f1_int64(d[[cn]])
  d
}

f1_quiet <- function(expr) {
  utils::capture.output(r <- suppressWarnings(suppressMessages(expr)))
  r
}

# `f` on the layer as integer64 against `f` on it as double.
f1_same <- function(f, d = f1_layer()) {
  want <- f1_quiet(f(d))
  got  <- f1_quiet(f(f1_as64(d)))
  expect_gt(sum(is.finite(suppressWarnings(as.numeric(unlist(want))))), 0)
  expect_equal(got, want)
}

pv <- c("a", "b")

test_that("the decoder reads the bytes, NA and the ends of the range", {
  v <- c(0, 5, -5, NA, 2^31 - 1, 2^31, -2^31, 2^32 - 1, 2^32, -2^32, 2^53, -2^53, 2^62)
  expect_identical(spatialkit:::.decode_int64(f1_int64(v)), v)
  expect_identical(spatialkit:::.decode_int64(f1_int64(numeric(0))), numeric(0))
  # x[i] <- NA with no bit64 method to write bit64's own NA.
  v <- unclass(f1_int64(1:3))
  v[2] <- NA
  expect_identical(spatialkit:::.decode_int64(structure(v, class = "integer64")), c(1, NA, 3))
})

test_that("only the named columns are converted", {
  d <- f1_as64(f1_layer(40))
  out <- spatialkit:::.int64_to_double(d, c("a", "absent"))
  expect_type(out$a, "double")
  expect_false(is.object(out$a))
  expect_s3_class(out$b, "integer64")
  expect_identical(spatialkit:::.int64_to_double(d, NULL), d)
})

test_that("prep_model_data() keeps negative rows and drops the NA ones", {
  d <- f1_layer()
  d$a[1:5] <- NA
  d$z[6] <- NA
  got  <- f1_quiet(prep_model_data(f1_as64(d), "z", pv))
  want <- f1_quiet(prep_model_data(d, "z", pv))
  expect_equal(nrow(got), 114)
  expect_equal(sf::st_drop_geometry(got)[c("z", pv)], sf::st_drop_geometry(want)[c("z", pv)])
  expect_equal(attr(got, "dropped"), attr(want, "dropped"))
})

test_that("fits and their predictions read the integers: GWR", {
  skip_if_not_installed("sp")
  f1_same(function(d) {
    fit <- fit_gwr_model(d, "z", pv, bandwidth = 60)
    list(fitted(fit), residuals(fit), model_metrics(fit))
  })
  fit <- f1_quiet(fit_gwr_model(f1_layer(), "z", pv, bandwidth = 60))
  f1_same(function(d) list(predict(fit, newdata = d), model_metrics(fit, newdata = d)))
  f1_same(function(d) gwr_model_selection(d, "z", pv, bandwidth = 60)$table)
})

test_that("fits and their predictions read the integers: random forest", {
  skip_if_not_installed("ranger")
  rf <- function(d) fit_rf_model(d, "z", pv, num_trees = 30, num_threads = 1)
  f1_same(function(d) { fit <- rf(d); list(fit$n, fitted(fit), model_metrics(fit)) })
  fit <- f1_quiet(rf(f1_layer()))
  f1_same(function(d) list(predict(fit, newdata = d), model_metrics(fit, newdata = d)))
})

test_that("fits and their predictions read the integers: GAM", {
  skip_if_not_installed("mgcv")
  gam <- function(d, y = "z", ...) fit_gam_model(d, y, pv, spatial_k = 20, ...)
  f1_same(function(d) { fit <- gam(d); list(fit$n, fitted(fit), model_metrics(fit)) })
  f1_same(function(d) fitted(gam(d, "bin", family = "binomial")))
  fit <- f1_quiet(gam(f1_layer()))
  f1_same(function(d) list(predict(fit, newdata = d), model_metrics(fit, newdata = d),
                           evaluate_insample(list(m = fit), newdata = d)))
})

test_that("the Bayesian fit standardises the integers and hands brms numbers", {
  skip_if_not_installed("brms")
  data <- NULL
  testthat::local_mocked_bindings(
    brm = function(...) { data <<- list(...)$data; structure(list(), class = "f1_stub") },
    .package = "brms")
  f1_same(function(d) {
    fit <- fit_bayesian_spatial_model(d, "z", pv, gp_k = 6, standardize_predictors = TRUE,
                                      compute_loo = FALSE, check_convergence = FALSE)
    list(as.data.frame(data)[c("z", pv)], fit$info$predictor_scaling, fit$n)
  })
})

test_that("a constructed fit holds its variables as numbers", {
  f1_same(function(d) {
    m <- stats::lm(z ~ a + b, sf::st_drop_geometry(f1_layer()))
    fit <- new_spatial_fit("f1_fit", m, z ~ a + b, "z", pv, d,
                           info = list(fitted = unname(stats::fitted(m))))
    vapply(sf::st_drop_geometry(fit$data_sf)[c("z", pv)], mean, 0)
  })
})

test_that("cross-validation reads the integers", {
  skip_if_not_installed("ranger")
  skip_if_not_installed("mgcv")
  skip_if_not_installed("sp")
  fo <- f1_quiet(make_folds(f1_layer(), k = 4, method = "random_kfold", seed = 1))
  f1_same(function(d) cv_gam(d, "z", pv, folds = fo, spatial_k = 15)$overall)
  f1_same(function(d) cv_rf(d, "z", pv, folds = fo, num_trees = 30, num_threads = 1)$overall)
  f1_same(function(d) cv_gwr(d, "z", pv, folds = fo, bandwidth = 60)$overall)
  f1_same(function(d) compare_models_cv(d, "z", pv, models = "GAM", k = 3,
                                        gam_args = list(spatial_k = 15))$overall$RMSE)
  f1_same(function(d) model_outcomes(d, c("z", "bin"), pv, k = 3, quiet = TRUE,
                                     model_args = list(GAM = list(spatial_k = 15)))$table$RMSE)
  gam <- function(tr, v = pv) fit_gam_model(tr, "z", v, spatial_k = 15)
  f1_same(function(d) cv_block_size_sweep(d, "z", pv, gam, block_sizes = c(250, 400), k = 3,
                                          quiet = TRUE)$value)
  f1_same(function(d) {
    s <- select_features_forward(d, "z", pv, gam, k = 3, method = "random_kfold", quiet = TRUE)
    list(s$selected, s$score, s$history)
  })
})

test_that("area_of_applicability() reads integers on both sides", {
  tr <- f1_layer()
  nw <- f1_layer(30)
  aoa <- function(nw, tr) f1_quiet(area_of_applicability(
    nw, train_sf = tr, predictor_vars = pv, weights = NULL))$aoa$DI
  want <- aoa(nw, tr)
  expect_equal(aoa(f1_as64(nw), tr), want)
  expect_equal(aoa(nw, f1_as64(tr)), want)
  expect_equal(aoa(sf::st_drop_geometry(f1_as64(nw)), f1_as64(tr)), want)
})

test_that("cell summaries of integers are not integers", {
  sum_of <- function(...) function(d) summarize_by_cell(d, "bin", pv, ...)
  f1_same(sum_of(estimate = "mean"))
  f1_same(sum_of())
  got <- f1_quiet(sum_of(estimate = "mean")(f1_as64(f1_layer())))
  expect_true(all(got$resp_mean_bin > 0.5 & got$resp_mean_bin < 0.8))
  # The values are read at new locations from `points` and the summary.
  skip_if_not_installed("FNN")
  d <- f1_layer()
  box   <- sf::st_as_sfc(sf::st_bbox(sf::st_buffer(d, 10)))
  cells <- f1_quiet(create_grid_polygons(box, target_cells = 9))
  d <- f1_quiet(assign_features_to_polygons(d[setdiff(names(d), "poly_id")], cells))
  s <- f1_quiet(summarize_by_cell(d, "z", cells_sf = cells))
  want <- f1_quiet(cell_values_at(d[1:9, ], s, d, "z"))
  expect_equal(f1_quiet(cell_values_at(d[1:9, ], s, f1_as64(d), "z")), want)
})

test_that("the range, the profile and the elbow read the integers", {
  skip_if_not_installed("gstat")
  f1_same(function(d) {
    r <- estimate_sac_range(d, "s", "a")
    list(as.numeric(r), attr(r, "vgm_model")$psill, attr(r, "vgm_model")$range)
  })
  prof <- function(...) function(d)
    as.data.frame(resolution_profile(d, ..., levels = c(4, 8, 12), sac = NULL))
  f1_same(prof("s"))
  f1_same(prof("s", "a"))
  f1_same(function(d) {
    k <- determine_optimal_levels(d, max_levels = 15, response_var = "s", predictor_vars = "a",
                                  criterion = "morans_i", on_no_elbow = "warn")
    list(as.numeric(k), attr(k, "diagnostics")$moran_i)
  })
  f1_same(function(d) make_folds(d, k = 3, method = "block_kfold", seed = 1, auto_range = TRUE,
                                 response_var = "s", predictor_vars = "a")$params$block_size)
  d <- f1_layer()
  box   <- sf::st_as_sfc(sf::st_bbox(sf::st_buffer(d, 10)))
  cells <- f1_quiet(create_grid_polygons(box, target_cells = 9))
  d <- f1_quiet(assign_features_to_polygons(d[setdiff(names(d), "poly_id")], cells))
  f1_same(function(d) sf::st_drop_geometry(
    kriging_adequacy(d, "s", cells)), d)
})

test_that("a prediction surface reads integer covariates and grids", {
  skip_if_not_installed("mgcv")
  d   <- f1_layer()
  fit <- f1_quiet(fit_gam_model(d, "z", pv, spatial_k = 20))
  f1_same(function(d) predict_surface(fit, n_cells = 40, covariates = d)$.pred)
  bnd <- sf::st_as_sfc(sf::st_bbox(c(xmin = 5e5, ymin = 5e6, xmax = 5e5 + 600,
                                     ymax = 5e6 + 600), crs = 32632))
  f1_same(function(d) predict_surface(fit, grid = d, boundary = bnd, chunk_size = 7)$.pred)
})

test_that("a map is filled by the integers", {
  skip_if_not_installed("ggplot2")
  sq <- sf::st_make_grid(sf::st_as_sfc(sf::st_bbox(f1_layer())), n = 3)
  d  <- sf::st_sf(a = c(-4:3, NA), geometry = sq)
  f1_same(function(d) {
    b <- ggplot2::ggplot_build(plot_tessellation_map(d, fill_col = "a"))
    c(1, match(b$data[[1]]$fill, unique(b$data[[1]]$fill)))
  }, d)
})

test_that("a backend's own predict() method is given numbers", {
  registerS3method("predict", "f1_own_fit", function(object, newdata = NULL, ...) {
    if (is.null(newdata)) return(object$info$fitted)
    unname(stats::predict(object$engine, sf::st_drop_geometry(newdata)))
  })
  d <- f1_layer()
  m <- stats::lm(z ~ a + b, sf::st_drop_geometry(d))
  fit <- new_spatial_fit("f1_own_fit", m, z ~ a + b, "z", pv, d,
                         info = list(fitted = unname(stats::fitted(m))))
  d$a[4] <- NA
  expect_equal(f1_quiet(model_metrics(fit, newdata = d))$n, 119)
  f1_same(function(d) model_metrics(fit, newdata = d), d)
  f1_same(function(d) evaluate_insample(list(m = fit, k = fit), newdata = d), d)
})

# From here on: columns the functions pass through and IDs.  With bit64 loaded
# its methods keep both right, class and all, so the values are compared.
f1_num <- function(v) {
  if (inherits(v, "integer64")) spatialkit:::.decode_int64(v) else as.numeric(v)
}

f1_cells <- function(d) {
  box <- sf::st_as_sfc(sf::st_bbox(sf::st_buffer(d, 10)))
  f1_quiet(create_grid_polygons(box, target_cells = 9))
}

test_that("columns a function passes through hold their integers", {
  d <- f1_layer()
  d$a[1:5] <- NA
  d$w <- seq_len(120) - 60
  cells <- f1_cells(d)
  cells$w <- seq_len(nrow(cells)) - 4
  same_w <- function(f, x) {
    want <- f1_quiet(f(x))$w
    expect_false(is.null(want))
    expect_identical(f1_num(f1_quiet(f(f1_as64(x, "w")))$w), want)
  }
  same_w(function(d) prep_model_data(d, "z", pv), d)
  same_w(function(d) assign_features_to_polygons(d, cells[-1, ]), d)
  same_w(function(d) assign_features_to_polygons(d, cells[-1, ], keep_unassigned = TRUE), d)
  same_w(ensure_stable_poly_id, cells[rev(seq_len(nrow(cells))), ])

  # From the assignment to the summary and the fit.
  steps <- function(d) {
    p <- assign_features_to_polygons(d[setdiff(names(d), "poly_id")], cells)
    list(summarize_by_cell(p, "z", pv, cells_sf = cells)[c("n", "resp_mean_z", "pred_mean_b")],
         nrow(prep_model_data(p, "z", pv)))
  }
  f1_same(steps, d)

  skip_if_not_installed("mgcv")
  fit <- f1_quiet(fit_gam_model(d, "z", pv, spatial_k = 20))
  same_w(function(g) predict_surface(fit, grid = g, boundary = cells[1:2, ]), d[-(1:5), ])
})

test_that("negative IDs stay apart and come back as they were", {
  d <- f1_layer()
  d$g <- rep(-3:2, length.out = 120)
  d6 <- f1_as64(d, "g")
  llo <- function(d) f1_quiet(make_folds(d, k = 3, method = "leave_location_out",
                                         group_var = "g", seed = 1))
  expect_equal(llo(d6)$assignment, llo(d)$assignment)
  by_g <- function(d, ...) f1_quiet(summarize_by_cell(d, "z", id_col = "g", ...))
  expect_identical(f1_num(by_g(d6)$g), as.numeric(-3:2))
  expect_equal(by_g(d6)$resp_mean_z, by_g(d)$resp_mean_z)

  # The IDs of the polygons, through the summary to the values at points.
  cells <- f1_cells(d)
  cells$poly_id <- as.numeric(seq_len(nrow(cells)) - 5)
  run <- function(cells) {
    p <- f1_quiet(assign_features_to_polygons(d[setdiff(names(d), "poly_id")], cells))
    s <- f1_quiet(summarize_by_cell(p, "z", cells_sf = cells))
    list(f1_num(p$poly_id), f1_num(s$poly_id), s$resp_mean_z,
         f1_quiet(cell_values_at(d[1:9, ], s, p, "z"))$value)
  }
  expect_equal(run(f1_as64(cells, "poly_id")), run(cells))
})

test_that("row IDs match the folds and come back as they were", {
  skip_if_not_installed("mgcv")
  d <- f1_layer()
  d$a[1:5] <- NA
  d$..row_id <- seq_len(120) * 1000 - 5000
  cv <- function(d, folds = NULL) f1_quiet(cv_gam(d, "z", pv, folds = folds, k = 3,
                                                  spatial_k = 15))
  d6 <- f1_as64(d, "..row_id")
  want <- cv(d)
  got  <- cv(d6)
  expect_equal(got$overall, want$overall)
  expect_equal(got$predictions$..row_id, want$predictions$..row_id)
  fo  <- f1_quiet(make_folds(d6, k = 4, method = "random_kfold", seed = 1))
  fo0 <- f1_quiet(make_folds(d, k = 4, method = "random_kfold", seed = 1))
  expect_equal(cv(d6, fo)$overall, cv(d, fo0)$overall)
  # Folds of plain numbers, and folds that are integer64 themselves.
  expect_equal(cv(d6, fo0)$overall, cv(d, fo0)$overall)
  fo6 <- fo0
  fo6$folds <- lapply(fo0$folds, function(s) {
    s[c("train", "test")] <- lapply(s[c("train", "test")], f1_int64)
    s
  })
  expect_equal(cv(d6, fo6)$overall, cv(d, fo0)$overall)
  expect_equal(cv(d, fo6)$overall, cv(d, fo0)$overall)
  expect_equal(f1_quiet(fold_separation(fo, d6))$held_out_mean,
               f1_quiet(fold_separation(fo0, d))$held_out_mean)
})

# The sweep checks the IDs itself and records them in the folds it builds.
f1_sweep <- function(d) {
  f1_quiet(cv_block_size_sweep(d, "z", pv, block_sizes = c(250, 400), k = 3,
                               fit_fn = function(t) fit_gam_model(t, "z", pv, spatial_k = 15),
                               quiet = TRUE))$value
}

test_that("a sweep of block sizes matches integer64 row IDs to its folds", {
  skip_if_not_installed("mgcv")
  d <- f1_layer()
  for (shift in c(0, -3)) {   # -3: several negative IDs, which are all NaN
    d$..row_id <- seq_len(nrow(d)) + shift
    want <- f1_sweep(d)
    expect_true(all(is.finite(want)))
    expect_equal(f1_sweep(f1_as64(d, "..row_id")), want)
  }
})

test_that("IDs too large for a double are read digit by digit", {
  skip_if(isNamespaceLoaded("bit64"), "bit64 is loaded, and IDs are left to it")
  # 2^53 + 1, -(2^53 + 1), 2^62 + 1, -5, NA: low and high halves by hand.
  half <- rbind(c(1L, -1L, 1L, -5L, 0L),
                c(2097152L, -2097153L, 1073741824L, -1L, NA))
  if (!identical(.Platform$endian, "little")) half <- half[2:1, ]
  v <- structure(readBin(writeBin(as.vector(half), raw()), "double", n = 5L),
                 class = "integer64")
  txt <- c("9007199254740993", "-9007199254740993", "4611686018427387905", "-5", NA)
  expect_identical(spatialkit:::.int64_exact(v), txt)
  expect_identical(spatialkit:::.int64_ids(data.frame(v = f1_int64(c(-5, NA, 1e6))))$v,
                   c(-5, NA, 1e6))
})

test_that("a map is labelled by the integers", {
  skip_if_not_installed("ggplot2")
  sq <- sf::st_make_grid(sf::st_as_sfc(sf::st_bbox(f1_layer())), n = 2)
  d  <- sf::st_sf(a = c(-1, 5, 2, NA), poly_id = c(-2, -1, 0, 1), geometry = sq)
  drawn <- function(d, ...) {
    b <- f1_quiet(ggplot2::ggplot_build(plot_tessellation_map(d, labels = TRUE, ...)))
    as.character(f1_num(b$data[[length(b$data)]]$label))
  }
  d6 <- f1_as64(d, c("a", "poly_id"))
  expect_identical(drawn(d6, label_col = "a"), c("-1", "5", "2"))
  expect_identical(drawn(d6), c("-2", "-1", "0", "1"))
})

# Last: it loads bit64, and the tests above are for a session without it.
test_that("the decoder agrees with bit64, and IDs are right with it loaded", {
  skip_if_not_installed("bit64")
  v <- c(0, -5, NA, 2^31, 2^62)
  s <- c("9007199254740993", "-9007199254740993", "9223372036854775807",
         "-9223372036854775807", "4611686018427387905", "-1000000", "0", "-1", NA)
  i <- bit64::as.integer64(s)
  expect_identical(spatialkit:::.decode_int64(i), as.numeric(s))
  expect_identical(spatialkit:::.decode_int64(i, text = TRUE), s)
  expect_identical(unclass(f1_int64(v)), unclass(bit64::as.integer64(v)))
  expect_identical(spatialkit:::.int64_exact(i), i)

  d <- f1_layer()
  d$..row_id <- seq_len(120) * 1e5 - 3e5
  d$g <- rep(-3:2, length.out = 120)
  folds <- function(d, ...) f1_quiet(make_folds(d, k = 3, seed = 1, ...))$assignment
  d6 <- f1_as64(d, c("g", "..row_id"))
  expect_equal(folds(d6, method = "random_kfold"), folds(d, method = "random_kfold"))
  expect_equal(folds(d6, method = "leave_location_out", group_var = "g"),
               folds(d, method = "leave_location_out", group_var = "g"))
  f1_same(function(d) summarize_by_cell(d, "z", id_col = "poly_id")$resp_mean_z, d)
  skip_if_not_installed("mgcv")
  d$..row_id <- seq_len(120) - 3
  expect_equal(f1_sweep(f1_as64(d, "..row_id")), f1_sweep(d))
})
