# tests/testthat/test-review3-A4.R
# ---------------------------------------------------------------------------
# ensure_projected() records on attr(, "crs_assumed") how it read a layer
# without a CRS.  A layer it had once read as EPSG:4326 kept that record when
# its CRS was removed and its coordinates, now metres, were declined, and
# predict() on such training rows then refused them as not in degrees.
# ---------------------------------------------------------------------------

.r3a4_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# Projected coordinates without a CRS, with the record of the first call.
.r3a4_stale <- function() {
  set.seed(1)
  d <- data.frame(x = stats::runif(60, -93, -91), y = stats::runif(60, 37, 39),
                  a = stats::rnorm(60))
  d$v <- d$a + stats::rnorm(60)
  p <- .r3a4_quiet(ensure_projected(sf::st_as_sf(d, coords = c("x", "y"))))
  .r3a4_quiet(sf::st_set_crs(p, NA))
}

test_that("a declined layer is recorded as declined whatever record it came with", {
  s <- .r3a4_stale()
  expect_identical(attr(s, "crs_assumed"), "EPSG:4326")
  r <- .r3a4_quiet(ensure_projected(s))
  expect_true(is.na(sf::st_crs(r)))
  expect_identical(attr(r, "crs_assumed"), "none")
  expect_identical(attr(.r3a4_quiet(ensure_projected(sf::st_geometry(s))), "crs_assumed"), "none")
  # Stamped with a target, by either function.
  expect_identical(attr(.r3a4_quiet(ensure_projected(s, 32615)), "crs_assumed"), "none")
  here <- sf::st_sf(geometry = sf::st_sfc(sf::st_point(c(5e5, 4e6)), crs = 32615))
  expect_identical(attr(.r3a4_quiet(harmonize_crs(here, s))$b, "crs_assumed"), "none")
  # A stamped layer without a record gets none, and one read as degrees keeps
  # its record.
  plain <- s; attr(plain, "crs_assumed") <- NULL
  expect_null(attr(.r3a4_quiet(ensure_projected(plain, 32615)), "crs_assumed"))
  ll <- sf::st_sf(geometry = sf::st_sfc(sf::st_point(c(-91.1234, 38.1234)),
                                        sf::st_point(c(-92.3456, 37.3456))))
  attr(ll, "crs_assumed") <- "EPSG:4326"
  expect_identical(attr(.r3a4_quiet(ensure_projected(ll)), "crs_assumed"), "EPSG:4326")
})

test_that("a fit on such rows predicts them", {
  skip_if_not_installed("GWmodel")
  s <- .r3a4_stale()
  for (d in list(s, .r3a4_quiet(ensure_projected(s, 32615)))) {
    fit <- .r3a4_quiet(fit_gwr_model(d, "v", "a"))
    p <- tryCatch(.r3a4_quiet(predict(fit, newdata = s)), error = conditionMessage)
    expect_type(p, "double")
    if (is.numeric(p))
      expect_equal(as.numeric(p), as.numeric(stats::fitted(fit)), tolerance = 1e-6)
  }
})

test_that("a layer in degrees keeps its record under a target in longitude and latitude", {
  set.seed(3)
  d <- data.frame(x = c(10:12, stats::runif(57, 8, 14)),
                  y = c(50, 50, 50, stats::runif(57, 48, 52)), a = stats::rnorm(60))
  d$v <- d$a + 0.5 * d$x + stats::rnorm(60) / 5
  bare <- sf::st_as_sf(d, coords = c("x", "y"))
  x <- bare
  attr(x, "crs_assumed") <- "EPSG:4326"
  r <- .r3a4_quiet(ensure_projected(x, 4326))
  expect_identical(attr(r, "crs_assumed"), "EPSG:4326")
  expect_identical(attr(.r3a4_quiet(ensure_projected(x[1, ], 4326)), "crs_assumed"), "EPSG:4326")
  # Its CRS removed again, it is read as degrees again.
  expect_false(is.na(sf::st_crs(.r3a4_quiet(ensure_projected(sf::st_set_crs(r, NA))))))
  # Longitudes 0 to 360, which the lon/lat test declines, by either function.
  far <- sf::st_sf(geometry = sf::st_sfc(sf::st_point(c(190.5, 10.5)), sf::st_point(c(200.5, 20.5))))
  attr(far, "crs_assumed") <- "EPSG:4326"
  here <- sf::st_sf(geometry = sf::st_sfc(sf::st_point(c(9.5, 48.5)), crs = 4326))
  expect_identical(attr(.r3a4_quiet(ensure_projected(far, 4326)), "crs_assumed"), "EPSG:4326")
  expect_identical(attr(.r3a4_quiet(harmonize_crs(here, far))$b, "crs_assumed"), "EPSG:4326")

  # A few rows in whole degrees are predicted where they were fitted.
  skip_if_not_installed("GWmodel")
  fit <- .r3a4_quiet(fit_gwr_model(r, "v", "a"))
  for (i in list(1L, 1:2, 1:60))
    expect_equal(as.numeric(.r3a4_quiet(predict(fit, newdata = bare[i, ]))),
                 as.numeric(stats::fitted(fit))[i], tolerance = 1e-6)
})
