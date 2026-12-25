# Defects found in the second review after 3.0.0: cell summaries, cell
# assignment and the reliability of a level.

test_that("the df of a subsampled cell is the df of the whole cell", {
  set.seed(1); n <- 900
  xy <- cbind(runif(n, 0, 100), runif(n, 0, 100))
  R  <- exp(-as.matrix(dist(xy)) / 30)
  AR <- R - matrix(colMeans(R), n, n, byrow = TRUE)
  exact <- sum(diag(AR))^2 / sum(AR * t(AR))
  vm  <- data.frame(model = c("Nug", "Exp"), psill = c(0, 1), range = c(0, 30))
  sac <- structure(30, class = "sac_range", variogram_model = vm,
                   crs = sf::st_crs(32632))
  p <- sf::st_as_sf(data.frame(x = xy[, 1], y = xy[, 2], v = rnorm(n), poly_id = 1L),
                    coords = c("x", "y"), crs = 32632)
  df <- vapply(c(5000, 300), function(m) suppressWarnings(as.data.frame(
    summarize_by_cell(p, "v", deff = "variogram", sac = sac, conf_level = .95,
                      deff_max_n = m, estimate = "mean")))$..df_resp_v, numeric(1))
  expect_equal(df[1], exact, tolerance = 1e-6)
  # It was about n / 300 times as large.
  expect_equal(df[2], exact, tolerance = 0.25)
})

test_that("rows in no cell are not given to a cell without an ID", {
  sq <- function(x) sf::st_polygon(list(cbind(x + c(0, 1, 1, 0, 0), c(0, 0, 1, 1, 0))))
  g <- sf::st_sf(poly_id = c(1L, 2L, NA),
                 geometry = sf::st_sfc(sq(0), sq(1), sq(50), crs = 32632))
  p <- sf::st_as_sf(data.frame(x = c(.1, .2, 1.2, -5, -6), y = .5, v = c(1, 2, 3, 100, 102)),
                    coords = c("x", "y"), crs = 32632)
  a <- suppressWarnings(assign_features_to_polygons(p, g[1:2, ], keep_unassigned = TRUE))
  s <- suppressWarnings(summarize_by_cell(a, "v", cells_sf = g, estimate = "mean"))
  expect_true(is.na(s$resp_mean_v[is.na(s$poly_id)]))
  expect_equal(s$resp_mean_v[1:2], c(1.5, 3))
})

test_that("a feature split evenly between two cells goes to the first", {
  sq <- function(x, y, d) sf::st_polygon(list(cbind(x + d * c(0, 1, 1, 0, 0), y + d * c(0, 0, 1, 1, 0))))
  g <- sf::st_sf(poly_id = 1:6, geometry = sf::st_sfc(
    lapply(0:5, function(i) sq(5e5 + 1000 * i, 5e6, 1000)), crs = 32632))
  p <- sf::st_sf(id = 1:5, geometry = sf::st_sfc(
    lapply(1:5, function(i) sq(5e5 + 1000 * i - 50, 5e6 + 300, 100)), crs = 32632))
  r <- suppressWarnings(assign_features_to_polygons(p, g))
  expect_identical(as.integer(r$poly_id), 1:5)
  expect_identical(as.integer(attr(r, "ties")$n), 5L)
  f <- suppressWarnings(assign_features_to_polygons(p, g, tie_break = "first"))
  expect_identical(as.integer(f$poly_id), 1:5)
})

test_that("the nugget enters the reliability of a level once", {
  skip_if_not_installed("gstat")
  set.seed(1)
  p <- sf::st_as_sf(data.frame(x = runif(300, 0, 1000), y = runif(300, 0, 1000),
                               z = rnorm(300)), coords = c("x", "y"), crs = 32632)
  vm  <- gstat::vgm(1, "Exp", 150, nugget = 2)
  sac <- structure(450, class = "sac_range", crs = sf::st_crs(p), detrended = FALSE,
                   variogram_model = vm)
  pr <- suppressMessages(suppressWarnings(
    resolution_profile(p, "z", levels = c(4, 9, 25), estimate = NULL, sac = sac)))
  b <- attr(pr, "bounds"); r <- function(h) exp(-h / 150)
  hand <- vapply(pr$levels, .reliability_at, numeric(1), area = b$area,
                 n_total = 300, nugget = 2, psill = 1, cor_fn = r,
                 rbar_V = .rbar_domain(r, attr(pr, "hull"), b$area))
  expect_equal(pr$reliability, hand)
  expect_equal(.structured_correlation_fn(.vgm_correlation_fn(vm), 2, 1)(c(1e-6, 100)),
               r(c(1e-6, 100)))
})

test_that("the mean correlation in a block holds when the range is short", {
  # The mean over two random points of the unit square, by the density of
  # their distance.
  exact <- function(cf) {
    d <- function(s) ifelse(s <= 1, 2 * s * (s^2 - 4 * s + pi),
      2 * s * (4 * sqrt(pmax(s^2 - 1, 0)) - (s^2 + 2 - pi) - 4 * atan(sqrt(pmax(s^2 - 1, 0)))))
    integrate(function(s) cf(s) * d(s), 0, .2, rel.tol = 1e-9)$value +
      integrate(function(s) cf(s) * d(s), .2, 1, rel.tol = 1e-9)$value +
      integrate(function(s) cf(s) * d(s), 1, sqrt(2), rel.tol = 1e-9)$value
  }
  sq <- sf::st_sfc(sf::st_polygon(list(cbind(c(0, 1, 1, 0, 0), c(0, 0, 1, 1, 0)))))
  for (a in c(.01, .05, .3)) {
    cf <- function(h) exp(-h / a)
    expect_equal(.rbar_rect(cf, 1, 1), exact(cf), tolerance = 0.01)
    expect_equal(.rbar_domain(cf, sq, 1), exact(cf), tolerance = 0.02)
  }
})

test_that("absurd counts give an answer or a message that names the argument", {
  set.seed(1)
  p <- sf::st_as_sf(data.frame(x = runif(60, 0, 1e3), y = runif(60, 0, 1e3), z = rnorm(60)),
                    coords = c("x", "y"), crs = 32632)
  q <- function(...) suppressMessages(suppressWarnings(
    resolution_profile(p, "z", estimate = NULL, ...)))
  expect_s3_class(q(n_levels = 1e10), "resolution_profile")
  expect_s3_class(q(min_cell_n = 1e10), "resolution_profile")
  expect_error(q(levels = c(4, 9), nstart = 1e10), "nstart")
})
