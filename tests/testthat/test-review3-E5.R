# compare_models_cv() and model_outcomes() moved projected data to the CRS of a
# `boundary` in another one, so a block_size, a fixed GWR bandwidth or a
# gp_resolution given in the data's units was read in others (feet as metres).
# The boundary now goes to the data, as in the cv_*() functions.

.e5 <- local({
  set.seed(1); n <- 120
  xy <- cbind(980000 + runif(n, 0, 40000), 190000 + runif(n, 0, 40000))
  d <- sf::st_as_sf(data.frame(x = xy[, 1], y = xy[, 2], a = rnorm(n)),
                    coords = c("x", "y"), crs = 2263)          # US survey feet
  d$z <- 5 + (xy[, 1] - 980000) / 8000 * d$a + rnorm(n, sd = 0.2)
  d$..row_id <- seq_len(n)
  ft <- sf::st_as_sfc(sf::st_bbox(sf::st_buffer(d, 500)))
  list(d = d, ft = ft, ll = sf::st_transform(ft, 4326),
       utm = sf::st_transform(ft, 32618))
})
.e5_fixed <- list(adaptive = FALSE, bandwidth = 9000)
# The folds as a partition: fold numbers do not matter.
.e5_part <- function(cv) {
  p <- cv$predictions; f <- p$fold[order(p$..row_id)]
  match(f, unique(f))
}

test_that("compare_models_cv() reads distances in the units of projected data", {
  skip_if_not_installed("sp"); skip_if_not_installed("mgcv")
  skip_if_not_installed("ranger")
  cmp <- function(b, ...) compare_models_cv(
    .e5$d, "z", "a", models = c("GWR", "RF", "GAM"), k = 4, boundary = b,
    gwr_args = .e5_fixed, rf_args = list(num_trees = 20), quiet = TRUE, ...)
  want <- cmp(.e5$ft, block_size = 3000)
  for (b in .e5[c("ll", "utm")]) {
    expect_no_warning(got <- cmp(b, block_size = 3000))
    expect_identical(.e5_part(got$gwr_cv), .e5_part(want$gwr_cv))
    expect_equal(got$overall, want$overall)
  }

  # With supplied folds, and against each cv_*() on its own.
  folds <- make_folds(.e5$d, k = 4, method = "block_kfold", seed = 1,
                      boundary = .e5$ll, block_size = 3000)
  got <- cmp(.e5$ll, folds = folds)
  expect_identical(got$overall, cmp(NULL, folds = folds)$overall)
  one <- function(f, ...) f(.e5$d, "z", "a", folds = folds, boundary = .e5$ll,
                            seed = 123, ...)$predictions
  expect_identical(got$gwr_cv$predictions,
                   one(cv_gwr, adaptive = FALSE, bandwidth = 9000))
  expect_identical(got$rf_cv$predictions, one(cv_rf, num_trees = 20))
  expect_identical(got$gam_cv$predictions, one(cv_gam))
})

test_that("compare_models_cv() hands cv_bayes() projected data in their own CRS", {
  skip_if_not_installed("brms")
  seen <- NULL
  local_mocked_bindings(
    .model_available = function(...) TRUE,
    fit_bayesian_spatial_model = function(data_sf, ...) {
      seen <<- c(seen, sf::st_crs(data_sf)$epsg)
      stop("stop before sampling")
    })
  suppressWarnings(compare_models_cv(
    .e5$d, "z", "a", models = "Bayesian", k = 3, boundary = .e5$ll,
    bayes_args = list(gp_resolution = 3000), quiet = TRUE))
  expect_identical(unique(seen), 2263L)
})

test_that("model_outcomes() folds, scores and fits projected data in their CRS", {
  skip_if_not_installed("mgcv"); skip_if_not_installed("sp")
  run <- function(b, ...) model_outcomes(
    .e5$d, data.frame(response_var = "z", model = c("GWR", "GAM")), "a", k = 4,
    boundary = b, block_size = 3000, model_args = list(GWR = .e5_fixed),
    quiet = TRUE, ...)
  want <- run(.e5$ft)
  for (b in .e5[c("ll", "utm")]) {
    expect_no_warning(got <- run(b))
    expect_equal(got$table, want$table)
    expect_identical(.e5_part(got$cv$z_GWR), .e5_part(want$cv$z_GWR))
    for (m in names(got$fits)) {
      f <- got$fits[[m]]
      expect_identical(sf::st_crs(f$data_sf)$epsg, 2263L)
      expect_identical(sf::st_coordinates(f$data_sf), sf::st_coordinates(.e5$d))
      # New data may still come in any CRS.
      expect_identical(predict(f, newdata = .e5$d[1:5, ]),
                       predict(want$fits[[m]], newdata = .e5$d[1:5, ]))
      expect_equal(predict(f, newdata = sf::st_transform(.e5$d[1:5, ], 4326)),
                   predict(f, newdata = .e5$d[1:5, ]), tolerance = 1e-4)
    }
  }
})

test_that("CRS-less and lon/lat data still take their CRS from the boundary", {
  skip_if_not_installed("mgcv")
  crs_of <- function(d, b) {
    mo <- suppressWarnings(model_outcomes(d, "z", "a", k = 3, boundary = b,
                                          quiet = TRUE))
    cm <- suppressWarnings(compare_models_cv(d, "z", "a", models = "GAM", k = 3,
                                             boundary = b, quiet = TRUE))
    expect_equal(cm$gam_cv$overall$RMSE, mo$table$RMSE)
    sf::st_crs(mo$fits$z$data_sf)$epsg
  }
  expect_identical(crs_of(sf::st_set_crs(.e5$d, NA), .e5$ft), 2263L)
  expect_identical(crs_of(sf::st_transform(.e5$d, 4326), .e5$utm), 32618L)
})
