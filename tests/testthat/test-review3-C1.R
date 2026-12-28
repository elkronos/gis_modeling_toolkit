# summarize_by_cell() on `units` columns: the sd, the SE and the interval are
# plain numbers, and no design-effect route stops on the units.

rc1_layer <- function() {
  g <- sf::st_sf(poly_id = 1:16, geometry = sf::st_make_grid(
    sf::st_as_sfc(sf::st_bbox(c(xmin = 5e5, ymin = 5e6, xmax = 500400, ymax = 5000400),
                              crs = sf::st_crs(32632))), n = 4))
  set.seed(4)
  x <- 5e5 + runif(240, 0, 400); y <- 5e6 + runif(240, 0, 400)
  z <- 50 + drop(t(chol(exp(-as.matrix(dist(cbind(x, y))) / 60) + diag(.05, 240))) %*% rnorm(240))
  p <- sf::st_as_sf(data.frame(x, y, z, w = rev(z)), coords = c("x", "y"), crs = 32632)
  assign_features_to_polygons(p, g)
}

test_that("a units response or predictor gets the interval of its plain numbers", {
  skip_if_not_installed("units")
  a <- rc1_layer(); u <- a
  u$z <- units::set_units(u$z, "m^2"); u$w <- units::set_units(u$w, "m")
  run <- function(d, deff) suppressWarnings(summarize_by_cell(
    d, "z", "w", deff = deff, conf_level = 0.9, estimate = "mean"))
  routes <- list(1, 2, "kish")
  if (requireNamespace("gstat", quietly = TRUE)) routes <- c(routes, "variogram")
  for (deff in routes) {
    want <- run(a, deff); got <- run(u, deff)
    expect_s3_class(got$resp_mean_z, "units")
    expect_s3_class(got$pred_mean_w, "units")
    plain <- grep("^\\.\\.", names(want), value = TRUE)
    expect_true(all(c("..ci_lo_resp_z", "..ci_hi_pred_w") %in% plain))
    for (nm in plain) {
      expect_false(inherits(got[[nm]], "units"))
      expect_equal(got[[nm]], want[[nm]])
    }
  }
})

test_that("a units column without spread in a cell, or at all, is summarised", {
  skip_if_not_installed("units")
  a <- rc1_layer()
  one <- a; one$z[one$poly_id == 1] <- 5
  all <- a; all$z <- 5
  for (d in list(one, all)) for (deff in list(1, "kish")) {
    u <- d; u$z <- units::set_units(u$z, "m^2")
    run <- function(x) suppressWarnings(
      summarize_by_cell(x, "z", deff = deff, conf_level = 0.9, estimate = "mean"))
    want <- run(d); got <- run(u)
    expect_equal(got[["..se_resp_z"]], want[["..se_resp_z"]])
    expect_equal(got[["..ci_lo_resp_z"]], want[["..ci_lo_resp_z"]])
    expect_equal(got[["..se_resp_z"]][1], 0)
  }
})
