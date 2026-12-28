# With projected data and a `boundary` in another CRS, cv_spatial(), cv_gam(),
# cv_rf(), cv_gwr(), cv_bayes() and cv_block_size_sweep() moved the data to the
# boundary's CRS, so a block_size or a fixed bandwidth given in the data's
# units was read in others (feet as metres), without a word.

.e1 <- local({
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
.e1_run <- function(expr) {
  w <- list()
  v <- withCallingHandlers(expr,
    warning = function(c) { w[[length(w) + 1L]] <<- c; invokeRestart("muffleWarning") },
    message = function(m) invokeRestart("muffleMessage"))
  list(value = v, n = length(w))
}
# The folds as a partition: fold numbers do not matter.
.e1_part <- function(cv) {
  p <- cv$predictions; f <- p$fold[order(p$..row_id)]
  match(f, unique(f))
}

test_that("cv_spatial(), cv_gam() and cv_rf() leave projected data in their CRS", {
  seen <- NULL
  fit <- function(tr) {
    seen <<- c(seen, sf::st_crs(tr)$epsg)
    lm_spatial_fit(tr, "z", "a")
  }
  run <- function(b) .e1_run(cv_spatial(.e1$d, "z", "a", fit_fn = fit, k = 4,
                                        boundary = b, block_size = 3000))
  want <- .e1_part(run(.e1$ft)$value)
  for (b in .e1[c("ll", "utm")]) {
    r <- run(b)
    expect_identical(.e1_part(r$value), want)
    expect_identical(r$n, 0L)
  }
  expect_identical(unique(seen), 2263L)

  skip_if_not_installed("mgcv")
  g <- .e1_run(cv_gam(.e1$d, "z", "a", k = 4, boundary = .e1$ll, block_size = 3000))
  expect_identical(.e1_part(g$value), want)
  skip_if_not_installed("ranger")
  f <- .e1_run(cv_rf(.e1$d, "z", "a", k = 4, boundary = .e1$ll, block_size = 3000,
                     num_trees = 10))
  expect_identical(.e1_part(f$value), want)
})

test_that("cv_gwr() reads a fixed bandwidth in the units of projected data", {
  skip_if_not_installed("sp")
  folds <- .e1_run(make_folds(.e1$d, k = 4, method = "block_kfold", seed = 1))$value
  run <- function(b) .e1_run(cv_gwr(.e1$d, "z", "a", folds = folds, adaptive = FALSE,
                                    bandwidth = 9000, boundary = b))$value$overall$RMSE
  expect_identical(run(.e1$ll), run(NULL))
})

test_that("cv_bayes() hands its folds projected data in their own CRS", {
  skip_if_not_installed("brms")
  seen <- NULL
  local_mocked_bindings(fit_bayesian_spatial_model = function(data_sf, ...) {
    seen <<- c(seen, sf::st_crs(data_sf)$epsg)
    stop("stop before sampling")
  })
  .e1_run(cv_bayes(.e1$d, "z", "a", k = 3, boundary = .e1$ll))
  expect_identical(unique(seen), 2263L)
})

test_that("cv_block_size_sweep() reads its sizes in the units of projected data", {
  run <- function(b) .e1_run(cv_block_size_sweep(
    .e1$d, "z", "a", fit_fn = function(tr) lm_spatial_fit(tr, "z", "a"),
    block_sizes = c(5000, 9000), k = 4, include_random = FALSE, sac = 1000,
    quiet = TRUE, boundary = b))$value
  a <- run(.e1$ft); b <- run(.e1$ll)
  expect_identical(attr(b, "crs"), attr(a, "crs"))
  expect_identical(b$value, a$value)
  expect_identical(b$blocks_used, a$blocks_used)
})

test_that("CRS-less and lon/lat data are still aligned to the boundary", {
  seen <- NULL
  fit <- function(tr) {
    seen <<- sf::st_crs(tr)$epsg
    lm_spatial_fit(tr, "z", "a")
  }
  none <- sf::st_set_crs(.e1$d, NA)
  .e1_run(cv_spatial(none, "z", "a", fit_fn = fit, k = 3, boundary = .e1$ft))
  expect_identical(seen, 2263L)
  .e1_run(cv_spatial(sf::st_transform(.e1$d, 4326), "z", "a", fit_fn = fit, k = 3,
                     boundary = .e1$ft))
  expect_identical(seen, 2263L)
})
