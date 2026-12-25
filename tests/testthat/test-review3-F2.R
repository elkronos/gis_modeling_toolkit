# fit_gam_model() checks the VALUES of the response on the rows the
# preparation keeps, as the other fitters do; only its type is checked before.

f2_n <- function(d, r, ...) {
  utils::capture.output(fit <- suppressWarnings(fit_gam_model(d, r, "a", ...)))
  fit$n
}
f2_with <- function(col, value, drop = FALSE) {
  d <- mk_gam_pts(120)
  d[[col]][3] <- value
  if (drop) d$a[3] <- NA
  d
}

test_that("a response value on a row the preparation drops stops no GAM", {
  skip_if_not_installed("mgcv")
  expect_equal(f2_n(f2_with("price", Inf), "price"), 119)
  expect_equal(f2_n(f2_with("price", 1e80, drop = TRUE), "price"), 119)
  expect_equal(f2_n(f2_with("share", Inf), "share", family = "beta"), 119)
  expect_equal(f2_n(f2_with("share", 45, drop = TRUE), "share", family = "beta"), 119)
  # A row without a location.
  d <- f2_with("share", 45)
  g <- sf::st_geometry(d)
  g[[3]] <- sf::st_point()
  sf::st_geometry(d) <- g
  expect_equal(f2_n(d, "share", family = "beta"), 119)
})

test_that("the same values on a usable row are still refused, and so is a type", {
  skip_if_not_installed("mgcv")
  expect_error(f2_n(f2_with("share", 45), "share", family = "beta"), "outside 0 to 1")
  expect_error(f2_n(f2_with("price", 1e80), "price"), "a scale mgcv cannot work in")
  d <- mk_gam_pts(60)
  d$price <- 5
  expect_error(f2_n(d, "price"), "fewer than two distinct values")
  expect_error(f2_n(d, "g"), "is character")
  d$yes <- d$a > 0
  expect_error(f2_n(d, "yes"), "is logical")
})
