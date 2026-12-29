# Copies of one layer on two datums: moved back to EPSG:4326 they can lie
# metres apart, and compare_models() said the fits were not on the same rows.

testthat::local_edition(3)

.h5_quiet <- function(expr) suppressWarnings(suppressMessages(expr))
.h5_layer <- function(lon = 10, lat = 48, w = 12) withr::with_seed(1, {
  d <- data.frame(x = runif(60, lon - w, lon + w), y = runif(60, lat - w, lat + w),
                  a = rnorm(60), b = rnorm(60))
  d$z <- d$a + d$b + rnorm(60)
  sf::st_as_sf(d, coords = c("x", "y"), crs = 4326)
})
# The rows as a fit holds them.
.h5_rows <- function(d) spatialkit:::.fit_rowset(
  list(data_sf = .h5_quiet(prep_model_data(d, "z", "a")), response_var = "z"))
.h5_same <- function(a, b) spatialkit:::.same_rowset(.h5_rows(a), .h5_rows(b))

test_that("copies on two datums are the same rows", {
  for (s in list(list(c(10, 48, 12), c(4230, 23032, 3035)),
                 list(c(-95, 40, 14), c(4267, 4269, 5070)))) {
    a <- .h5_layer(s[[1]][1], s[[1]][2], s[[1]][3])
    copies <- c(list(a), lapply(s[[2]], function(e) sf::st_transform(a, e)))
    for (i in seq_along(copies)) for (j in seq_along(copies))
      expect_true(.h5_same(copies[[i]], copies[[j]]))
  }
})

test_that("rows that differ still differ, across datums", {
  a <- .h5_layer()
  b <- sf::st_transform(a, 23032)
  g <- sf::st_geometry(b)
  g[5] <- g[5] + c(50, 0)
  moved <- sf::st_set_geometry(b, sf::st_set_crs(g, sf::st_crs(b)))
  expect_false(.h5_same(a, moved))
  expect_false(.h5_same(a[1:50, ], b[11:60, ]))
  b$z[3] <- b$z[3] + 1
  expect_false(.h5_same(a, b))
  # One datum: the tolerance is not widened.
  g <- sf::st_geometry(a)
  g[5] <- g[5] + c(1e-5, 0)
  expect_false(.h5_same(a, sf::st_transform(
    sf::st_set_geometry(a, sf::st_set_crs(g, sf::st_crs(a))), 32632)))
})

test_that("a row written on the other side of 180 does not widen the tolerance", {
  xy  <- cbind(c(-180, 179.5, -179, 178), c(1, 2, 3, 4))
  rec <- function(xy, crs) {
    ll <- sf::st_coordinates(sf::st_transform(
      sf::st_cast(sf::st_sfc(sf::st_multipoint(xy), crs = crs), "POINT"), 4326))
    list(n = 4L, y = 1:4, x1 = sort(ll[, 1]), x2 = sort(ll[, 2]), lonlat = TRUE,
         own = list(crs = sf::st_crs(crs), xy = xy))
  }
  other <- xy
  other[2, 1] <- 175
  expect_false(spatialkit:::.same_rowset_xy(rec(xy, 4326), rec(other, 4258)))
})

test_that("compare_models() keeps AICc for copies on two datums", {
  skip_if_not_installed("GWmodel")
  a <- .h5_layer()
  f <- function(d, v) .h5_quiet(fit_gwr_model(d, "z", v, bandwidth = 40, adaptive = TRUE))
  m <- .h5_quiet(compare_models(list(A = f(a, "a"), B = f(sf::st_transform(a, 23032), "b"))))
  expect_false(anyNA(m$AICc))
})

test_that("the record of the rows as given goes with the rows it describes", {
  a   <- .h5_layer()
  a$z[2] <- NA
  out <- .h5_quiet(prep_model_data(a, "z", "a"))
  rec <- spatialkit:::.get_row_record(out, "read_in")
  expect_equal(rec$crs, sf::st_crs(4326))
  expect_equal(rec$xy, unname(sf::st_coordinates(a)[-2, 1:2]))
  expect_null(spatialkit:::.get_row_record(out[1:10, ], "read_in"))
})

test_that("a projected row beyond 1e10 is not moved when the rows are compared", {
  # PROJ does not come back from the inverse of Web Mercator at x = 1e20.
  a <- sf::st_transform(.h5_layer(), 3857)
  g <- sf::st_geometry(a)
  g[1] <- sf::st_sfc(sf::st_point(c(1e20, 5e6)), crs = 3857)
  a <- sf::st_set_geometry(a, g)
  rows <- function(d) spatialkit:::.fit_rowset(list(data_sf = d, response_var = "z"))
  ra <- rows(a)
  expect_true(all(is.na(ra$own$xy[1, ])))
  b <- sf::st_transform(.h5_layer(), 23032)
  g <- sf::st_geometry(b)
  g[1] <- sf::st_sfc(sf::st_point(), crs = 23032)
  expect_true(spatialkit:::.same_rowset_xy(ra, rows(sf::st_set_geometry(b, g))))
})
