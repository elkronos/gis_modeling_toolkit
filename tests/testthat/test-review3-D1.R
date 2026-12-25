# kriging_adequacy() with an anisotropic variogram: plain_var and the prior
# variance were read along one direction, while gstat kriged with the
# model's own geometry.

test_that("the block variances follow an anisotropic variogram", {
  skip_if_not_installed("gstat")
  skip_if_not_installed("sp")
  # gstat's convention, written out: `ang` is the major axis, clockwise from
  # north, and the minor axis is stretched by 1 / ratio.
  cov2 <- function(A, B, ang, ratio) {
    th <- ang * pi / 180
    dx <- outer(A[, 1], B[, 1], "-"); dy <- outer(A[, 2], B[, 2], "-")
    0.9 * exp(-sqrt((dx * sin(th) + dy * cos(th))^2 +
                      ((dx * cos(th) - dy * sin(th)) / ratio)^2) / 300)
  }
  cell <- sf::st_sf(poly_id = 1L, geometry = sf::st_sfc(sf::st_polygon(list(
    cbind(c(0, 250, 250, 0, 0), c(0, 0, 250, 250, 0)))), crs = 32632))
  P <- cbind(c(20, 60, 200, 130), c(30, 180, 90, 220))
  own <- list(list(xy = P, a = rep(1 / 4, 4), e = rep(0.1, 4)))
  # gstat's discretisation of a polygon block.
  G <- sp::coordinates(sp::spsample(
    sf::as_Spatial(sf::st_set_crs(sf::st_geometry(cell), NA)), n = 500,
    type = "regular", offset = c(0.5, 0.5)))
  for (p in list(c(0, 1), c(0, 0.2), c(90, 0.2), c(30, 0.5))) {
    vm <- gstat::vgm(0.9, "Exp", 300, 0.1, anis = p)
    got <- .block_model_vars(cell, vm, own)
    prior <- mean(cov2(G, G, p[1], p[2]))
    plain <- mean(cov2(P, P, p[1], p[2])) + 0.1 / 4 -
      2 * mean(cov2(P, G, p[1], p[2])) + prior
    expect_equal(got$prior, prior, info = toString(p))
    expect_equal(got$plain, plain, info = toString(p))
  }
})

test_that("kr_gain is at least 0 under an anisotropic variogram", {
  skip_if_not_installed("gstat")
  skip_if_not_installed("sp")
  set.seed(11)
  xy <- cbind(runif(160, 0, 1000), runif(160, 0, 1000))
  pts <- sf::st_as_sf(data.frame(x = xy[, 1], y = xy[, 2], z = rnorm(160)),
                      coords = c("x", "y"), crs = 32632)
  cells <- sf::st_sf(geometry = sf::st_make_grid(
    sf::st_as_sfc(sf::st_bbox(c(xmin = 0, ymin = 0, xmax = 1000, ymax = 1000),
                              crs = 32632)), n = c(4, 4)))
  cells$poly_id <- seq_len(nrow(cells))
  pts$poly_id <- 1L + floor(xy[, 1] / 250) + 4L * floor(xy[, 2] / 250)
  sac <- structure(900, class = c("sac_range", "numeric"), crs = sf::st_crs(32632),
                   detrended = FALSE,
                   variogram_model = gstat::vgm(0.9, "Exp", 300, 0.1, anis = c(90, 0.2)))
  k <- suppressMessages(suppressWarnings(
    kriging_adequacy(pts, "z", cells, sac = sac, k = 3)))
  expect_true(all(k$kr_gain >= 0))
})
