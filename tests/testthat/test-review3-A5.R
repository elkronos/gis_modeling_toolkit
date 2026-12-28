# Polygon and line layers without a CRS were judged by the points that stand
# for them: shapes that do not fit longitude and latitude, round centres that
# do, were read as degrees and moved.

testthat::local_edition(3)

.a5_quiet <- function(expr) suppressWarnings(suppressMessages(expr))
.a5_sq <- function(x, y, r) sf::st_polygon(list(cbind(x + c(-r, r, r, -r, -r),
                                                      y + c(-r, -r, r, r, -r))))
# 60 squares 80 wide with centres within +-60: some corners lie beyond 90.
.a5_layer <- function(kind = "polygon", crs = sf::NA_crs_) withr::with_seed(4, {
  x <- runif(60, -60, 60); y <- runif(60, -60, 60)
  g <- lapply(1:60, function(i) if (kind == "polygon") .a5_sq(x[i], y[i], 40) else
    sf::st_linestring(rbind(c(x[i] - 40, y[i] - 40), c(x[i] + 40, y[i] + 40))))
  a <- rnorm(60)
  sf::st_sf(a = a, z = a + rnorm(60), geometry = sf::st_sfc(g, crs = crs))
})
.a5_plane <- "+proj=tmerc +lat_0=0 +lon_0=9 +units=m +datum=WGS84"
.a5_xy <- function(d) unname(sf::st_coordinates(d)[, 1:2])

test_that("shapes beyond the lon/lat envelope are read as planar", {
  for (kind in c("polygon", "line")) {
    out <- .a5_quiet(prep_model_data(.a5_layer(kind), "z", "a"))
    ref <- .a5_quiet(prep_model_data(.a5_layer(kind, .a5_plane), "z", "a"))
    expect_true(is.na(sf::st_crs(out)))
    expect_equal(.a5_xy(out), .a5_xy(ref))
  }
})

test_that("a boundary that meets planar data is read in their plane", {
  # It fits the envelope, and was read as degrees beside the data.
  b <- sf::st_sfc(.a5_sq(0, 0, 85))
  for (kind in c("polygon", "line")) {
    out <- .a5_quiet(prep_model_data(.a5_layer(kind), "z", "a", boundary = b))
    expect_identical(nrow(out), 60L)
    expect_equal(.a5_xy(out), .a5_xy(.a5_quiet(prep_model_data(.a5_layer(kind, .a5_plane), "z", "a"))))
  }
  f  <- function(d, b) .a5_quiet(make_folds(d, k = 4, method = "block_kfold", block_size = 40,
                                            boundary = b, seed = 1))
  bp <- sf::st_set_crs(b, .a5_plane)
  expect_identical(f(.a5_layer(), b)$assignment$fold,
                   f(.a5_layer(crs = .a5_plane), bp)$assignment$fold)
})

test_that("data in UTM metres keep a boundary in degrees, both without a CRS", {
  p <- withr::with_seed(5, sf::st_as_sf(data.frame(
    x = runif(50, 46e4, 54e4), y = runif(50, 536e4, 544e4), a = rnorm(50), z = rnorm(50)),
    coords = c("x", "y"), crs = 32632))
  b <- sf::st_as_sfc(sf::st_bbox(sf::st_transform(sf::st_buffer(p, 5000), 4326)))
  for (d in list(p, sf::st_buffer(p, 300))) {
    out <- .a5_quiet(prep_model_data(sf::st_set_crs(d, NA), "z", "a",
                                     boundary = sf::st_set_crs(b, NA)))
    expect_identical(nrow(out), 50L)
    expect_equal(sf::st_crs(out), sf::st_crs(32632))
  }
})

test_that("shapes and points in degrees without a CRS are still read as degrees", {
  p <- withr::with_seed(6, sf::st_as_sf(data.frame(
    x = runif(40, 9, 11), y = runif(40, 47, 49), a = rnorm(40), z = rnorm(40)),
    coords = c("x", "y"), crs = 4326))
  for (d in list(p, .a5_quiet(sf::st_buffer(p, 2000)))) {
    out <- .a5_quiet(prep_model_data(sf::st_set_crs(d, NA), "z", "a"))
    expect_false(is.na(sf::st_crs(out)))
    expect_false(sf::st_is_longlat(out))
  }
})

test_that("a second layer is marked only when it meets planar data", {
  mark <- function(b, x) attr(spatialkit:::.beside_planar(b, x), "crs_assumed")
  b   <- sf::st_sfc(.a5_sq(0, 0, 50))
  far <- sf::st_sfc(.a5_sq(5e5, 5e6, 1e4))
  expect_identical(mark(b, .a5_layer()), "none")
  expect_null(mark(b, far))
  expect_null(mark(b, sf::st_sfc(.a5_sq(0, 0, 60))))
  expect_null(mark(sf::st_set_crs(b, 4326), .a5_layer()))
  expect_null(mark(b, .a5_layer(crs = .a5_plane)))
  expect_null(spatialkit:::.beside_planar(NULL, far))
})
