# resolution_profile()'s reliability with an anisotropic variogram: it was the
# isotropic model's at the major range, whatever the ratio.

.r3d2_pts <- function() {
  set.seed(5)
  sf::st_as_sf(data.frame(x = 5e5 + runif(200, 0, 1000), y = 5e6 + runif(200, 0, 1000),
                          z = rnorm(200)), coords = c("x", "y"), crs = 32632)
}
.r3d2_sac <- function(anis, crs = 32632, unit = 1)
  structure(900 * unit, class = c("sac_range", "numeric"), crs = sf::st_crs(crs),
            detrended = FALSE,
            variogram_model = gstat::vgm(0.9, "Exp", 300 * unit, 0.1, anis = anis))
.r3d2_rel <- function(sac, p = .r3d2_pts())
  suppressMessages(suppressWarnings(
    resolution_profile(p, "z", levels = c(4, 9, 25), estimate = NULL, sac = sac)))

test_that("reliability follows an anisotropic variogram", {
  skip_if_not_installed("gstat")
  # Mean over the pairs of a grid's nodes, in gstat's convention.
  rb <- function(g, ang, ratio) {
    th <- ang * pi / 180
    d <- stats::dist(cbind(g[, 1] * sin(th) + g[, 2] * cos(th),
                           (g[, 1] * cos(th) - g[, 2] * sin(th)) / ratio))
    (2 * sum(exp(-d / 300)) + nrow(g)) / nrow(g)^2
  }
  sq <- as.matrix(expand.grid((1:30 - 0.5) / 30, (1:30 - 0.5) / 30))
  for (a in list(c(0, 1), c(0, 0.2), c(90, 0.2), c(30, 0.5))) {
    pr <- .r3d2_rel(.r3d2_sac(a))
    hull <- attr(pr, "hull"); area <- attr(pr, "bounds")$area
    g <- sf::st_coordinates(sf::st_make_grid(hull, n = c(45, 45), what = "centers"))
    g <- sf::st_as_sf(as.data.frame(g), coords = 1:2, crs = 32632)
    rV <- rb(sf::st_coordinates(g[hull, ]), a[1], a[2])
    want <- vapply(pr$levels, function(L) {
      rv <- rb(sq * sqrt(area / L), a[1], a[2])
      b <- 0.9 * (rv - rV)
      b / (b + (0.1 + 0.9 * (1 - rv)) * L / 200)
    }, numeric(1))
    expect_equal(pr$reliability, want, tolerance = 0.02, info = toString(a))
  }
})

test_that("the anisotropy holds for a variogram in another CRS's units", {
  skip_if_not_installed("gstat")
  # The same projection in US feet: the profile works in the variogram's CRS.
  ft <- sf::st_crs("+proj=utm +zone=32 +datum=WGS84 +units=us-ft")
  a <- .r3d2_rel(.r3d2_sac(c(30, 0.2)))
  b <- .r3d2_rel(.r3d2_sac(c(30, 0.2), ft, 3937 / 1200))
  expect_equal(b$reliability, a$reliability, tolerance = 1e-4)
  expect_false(isTRUE(all.equal(
    b$reliability, .r3d2_rel(.r3d2_sac(c(0, 1), ft, 3937 / 1200))$reliability,
    tolerance = 0.02)))
})

test_that("the mean correlation in a square reads both relative signs", {
  # On a square, a major axis at 30 degrees and one at 60 are mirror images in
  # its diagonal, and one at 150 the mirror image of 30 in a side.
  rb <- function(ang) {
    m <- data.frame(model = c("Nug", "Exp"), psill = c(0.1, 0.9), range = c(0, 300),
                    ang1 = ang, anis1 = c(1, 0.2))
    .rbar_rect(.structured_correlation_fn(.vgm_correlation_fn(m), 0.1, 0.9), 500, 500)
  }
  expect_equal(rb(60), rb(30))
  expect_equal(rb(150), rb(30))
  expect_gt(abs(rb(0) - rb(45)), 1e-4)
})
