# Seeds drawn in a lon/lat boundary that crosses longitude 180.  s2 writes
# longitudes from -180 to 180, so the box the draw was made in, read from the
# coordinates of the repaired and unioned boundary, held every longitude but
# the boundary's: a polygon across 180 took no seed, and alone the draw never
# ended.

testthat::local_edition(3)

.b1_ring <- function(x0, x1, y0 = -10, y1 = 0)
  list(rbind(c(x0, y0), c(x1, y0), c(x1, y1), c(x0, y1), c(x0, y0)))
.b1_sf <- function(...) sf::st_sf(geometry = sf::st_sfc(..., crs = 4326))
.b1_quiet <- function(expr) suppressWarnings(suppressMessages(expr))
.b1_draw <- list(
  voronoi_seeds_random = function(b, n) voronoi_seeds_random(b, n, set_seed = 1),
  random = function(b, n) get_voronoi_seeds(b, method = "random", n = n, set_seed = 1),
  kmeans = function(b, n) get_voronoi_seeds(b, method = "kmeans", n = n, set_seed = 1))
# sf's exact draw goes on without end where no point of the box is in the
# region.  Here it stops after 500 draws in a row that gave none, so these
# tests end whatever the package asks of it.
.b1_bounded <- function(expr) {
  own <- spatialkit:::.st_sample_quiet
  testthat::local_mocked_bindings(.st_sample_quiet = function(x, size, ..., exact = TRUE) {
    pts  <- own(x, size = size, ..., exact = FALSE)
    none <- 0L
    while (exact && length(pts) < size) {
      more <- own(x, size = size - length(pts), ..., exact = FALSE)
      none <- if (length(more)) 0L else none + 1L
      if (none > 500L) stop("a draw without end")
      pts <- c(pts, more)
    }
    if (exact) pts[seq_len(size)] else pts
  }, .package = "spatialkit")
  .b1_quiet(expr)
}

test_that("each form of a square across 180 takes seeds on both sides, as one 20 degrees west does", {
  poly <- sf::st_polygon
  west <- .b1_sf(poly(.b1_ring(155, 165)))
  forms <- list(
    past    = .b1_sf(poly(.b1_ring(175, 185))),
    below   = .b1_sf(poly(.b1_ring(-185, -175))),
    wrapped = .b1_sf(poly(.b1_ring(175, -175))),
    cut     = .b1_sf(sf::st_multipolygon(list(.b1_ring(175, 180), .b1_ring(-180, -175)))),
    rows    = .b1_sf(poly(.b1_ring(175, 180)), poly(.b1_ring(-180, -175))))
  for (m in names(.b1_draw)) {
    ref <- sf::st_coordinates(.b1_quiet(.b1_draw[[m]](west, 40)))
    for (f in names(forms)) {
      s  <- .b1_bounded(.b1_draw[[m]](forms[[f]], 40))
      xy <- sf::st_coordinates(s)
      lab <- paste(m, f)
      expect_identical(nrow(xy), 40L, label = lab)
      expect_true(all(abs(xy[, 1]) >= 175 & abs(xy[, 1]) <= 180), label = lab)
      expect_gt(sum(xy[, 1] < 0), 5, label = lab)
      expect_gt(sum(xy[, 1] > 0), 5, label = lab)
      # The same draw as in the square 20 degrees west, turned; the parts of
      # a cut one are drawn in the same box.
      if (m != "kmeans" && f %in% c("past", "below", "wrapped"))
        expect_equal(cbind(xy[, 1] %% 360 - 20, xy[, 2]), ref[, 1:2],
                     tolerance = 1e-9, ignore_attr = TRUE, label = lab)
    }
  }
})

test_that("of two squares the one across 180 takes its share of the seeds", {
  pair <- .b1_sf(sf::st_polygon(.b1_ring(160, 170)), sf::st_polygon(.b1_ring(175, 185)))
  for (m in names(.b1_draw)) {
    x <- sf::st_coordinates(.b1_bounded(.b1_draw[[m]](pair, 60)))[, 1] %% 360
    expect_true(all((x >= 160 & x <= 170) | (x >= 175 & x <= 185)), label = m)
    expect_gt(sum(x >= 175), 15, label = m)
    expect_gt(sum(x <= 170), 15, label = m)
  }
})

test_that("each polygon at 180 takes its share, whichever sign 180 has in it", {
  poly  <- sf::st_polygon
  ring  <- .b1_ring
  forms <- list(
    beside    = list(ring(170, 180), ring(180, 190, 10, 20)),
    apart     = list(ring(160, 170), ring(180, 190)),
    signed    = list(ring(160, 170), ring(175, -180)),
    mirror    = list(ring(-170, -160), ring(180, -175)),
    corner    = list(ring(175, -180, 0, 10), ring(-180, -175, 20, 30)),
    sides     = list(ring(175, -180), ring(180, -175)),
    turned    = list(ring(-190, -180), ring(180, 190)),
    near      = list(ring(175, 179.99999), ring(-180, -175)),
    mixed     = list(ring(-170, -160), ring(200, 210)))
  for (f in names(forms)) {
    b     <- do.call(.b1_sf, lapply(forms[[f]], poly))
    area  <- as.numeric(sf::st_area(b))
    share <- 60 * area / sum(area)
    for (m in names(.b1_draw)) {
      s   <- .b1_bounded(.b1_draw[[m]](b, 60))
      got <- lengths(suppressMessages(sf::st_intersects(b, s)))
      expect_true(all(got > share / 2), label = paste(m, f))
      expect_gte(sum(got), 60, label = paste(m, f))
      expect_true(all(abs(sf::st_coordinates(s)[, 1]) <= 180), label = paste(m, f))
    }
  }
  # As one MULTIPOLYGON, alone, and where the repair of a bowtie puts a
  # vertex on 180.
  one <- list(.b1_sf(sf::st_multipolygon(forms$beside)), .b1_sf(poly(ring(175, -180))),
              .b1_sf(poly(ring(180, -175))), .b1_sf(poly(ring(180, 190))),
              .b1_sf(poly(list(rbind(c(175, 0), c(185, 10), c(185, 0), c(175, 10), c(175, 0))))))
  sides <- list(c(TRUE, TRUE), c(TRUE, FALSE), c(FALSE, TRUE), c(FALSE, TRUE), c(TRUE, TRUE))
  for (i in seq_along(one)) for (m in names(.b1_draw)) {
    x <- sf::st_coordinates(.b1_bounded(.b1_draw[[m]](one[[i]], 40)))[, 1]
    expect_length(x, 40L)
    expect_identical(c(sum(x > 0) > 8, sum(x < 0) > 8), sides[[i]], label = paste(m, i))
  }
})

test_that("a region s2 reads as ground outside its box is refused, not drawn without end", {
  lon  <- seq(-180, 180, by = 10)
  band <- .b1_sf(sf::st_polygon(list(rbind(cbind(lon, -60), cbind(rev(lon), 60), c(-180, -60)))))
  for (m in names(.b1_draw))
    expect_error(.b1_bounded(.b1_draw[[m]](band, 20)),
                 "Transform `boundary` to a projected CRS", label = m)
})

test_that("the ground round a pole takes seeds up to the pole", {
  lon <- seq(-180, 170, by = 10)
  cap <- .b1_sf(sf::st_polygon(list(cbind(c(lon, -180), c(rep(c(50, 50, 70), 12), 50)))))
  y   <- sf::st_coordinates(.b1_bounded(voronoi_seeds_random(cap, 400, set_seed = 1)))
  # The ground within 15 degrees of the pole, beyond every vertex.
  share <- 2 * pi * 6371008.8^2 * (1 - cos(pi / 12)) / as.numeric(sf::st_area(cap))
  expect_gt(sum(y[, 2] > 75), 400 * share / 2)
  expect_gt(sum(y[, 1] < -170) + sum(y[, 1] > 170), 8)
})

test_that("a ragged outline round a pole is sampled up to the pole, with every entry point", {
  # With lwgeom sf draws in the box's polygon along great circles, which from
  # -180 to 180 had no width.
  lon <- seq(-180, 178, by = 2)
  lat <- withr::with_seed(1, -70 + runif(length(lon), -6, 6))
  for (s in c(1, -1)) {
    b <- .b1_sf(sf::st_polygon(list(cbind(c(lon, -180), s * c(lat, lat[1])))))
    for (m in names(.b1_draw)) {
      y <- sf::st_coordinates(.b1_bounded(.b1_draw[[m]](b, 100)))[, 2]
      expect_length(y, 100L)
      expect_gt(sum(abs(y) > 80), 10, label = m)
    }
  }
})

test_that("the box of the whole globe takes seeds in both halves", {
  # Four vertices, which s2 reads as no width: drawn in the box.
  for (y in c(60, 90)) {
    x <- sf::st_coordinates(.b1_bounded(voronoi_seeds_random(
      .b1_sf(sf::st_polygon(.b1_ring(-180, 180, -y, y))), 60, set_seed = 1)))[, 1]
    expect_gt(sum(x < 0), 15, label = y)
    expect_gt(sum(x > 0), 15, label = y)
  }
})

test_that("a boundary clear of 180 is drawn as sf draws it, to the bit", {
  for (b in list(.b1_sf(sf::st_polygon(.b1_ring(170, 180))),
                 .b1_sf(sf::st_polygon(.b1_ring(-180, -170))),
                 .b1_sf(sf::st_polygon(.b1_ring(150, 160)),
                        sf::st_polygon(.b1_ring(-170, -160, 20, 30))))) {
    expect_null(spatialkit:::.lon_frame(sf::st_geometry(b)))
    for (n in c(1, 2, 25)) {
      got <- .b1_quiet(voronoi_seeds_random(b, n, set_seed = 7))
      sf_own <- withr::with_seed(7, .b1_quiet(
        sf::st_sample(sf::st_union(sf::st_geometry(b)), n, type = "random", exact = TRUE)))
      expect_identical(sf::st_coordinates(got), sf::st_coordinates(sf_own))
      # sf's own attributes too, also where the first draw is empty.
      expect_identical(attr(sf::st_geometry(got), "classes"), attr(sf_own, "classes"))
    }
  }
})

test_that("a box that ends at 180 and is over 180 degrees wide is drawn in", {
  # With lwgeom sf took the ground beyond it, and the draw never ended.
  for (x in list(c(-179.9, 170), c(-100, 170))) {
    b <- .b1_sf(sf::st_polygon(.b1_ring(x[1], x[1] + 10)), sf::st_polygon(.b1_ring(x[2], 180)))
    expect_null(spatialkit:::.lon_frame(sf::st_geometry(b)))
    s <- sf::st_coordinates(.b1_bounded(voronoi_seeds_random(b, 60, set_seed = 1)))[, 1]
    expect_gt(sum(s < 0), 15)
    expect_gt(sum(s > 0), 15)
  }
})

test_that(".lon_frame() finds the longitude to turn a layer to", {
  frame <- function(...) spatialkit:::.lon_frame(sf::st_sfc(..., crs = 4326))
  poly  <- sf::st_polygon
  expect_equal(frame(poly(.b1_ring(175, -175))), list(off = 180, width = 10))
  expect_null(frame(poly(.b1_ring(-180, 180))))
  # Across 180 and 0 both: the clear longitudes are elsewhere.
  lon <- c(170, 230, 290, 350, 370)
  far <- frame(poly(list(rbind(cbind(lon, 0), cbind(rev(lon), 20), c(170, 0)))))
  expect_equal(far, list(off = 270, width = 200))
  # A ring that runs past the start of the first covers the ones after it.
  lon <- seq(-10, 200, by = 30)
  long <- poly(list(rbind(cbind(lon, 0), cbind(rev(lon), 20), c(-10, 0))))
  near <- frame(poly(.b1_ring(0, 5)), long, poly(.b1_ring(20, 30)))
  expect_equal(near, list(off = 95, width = 210))
  # Round a pole no longitude is clear.
  cap <- poly(list(cbind(c(seq(-180, 150, 30), -180), c(rep(c(60, 70), 6), 60))))
  expect_identical(frame(cap)$off, NA_real_)
  # The turn there and back.
  g  <- sf::st_sfc(poly(.b1_ring(175, -175)), poly(.b1_ring(-180, -175)),
                   poly(.b1_ring(175, 180)), crs = 4326)
  tg <- spatialkit:::.turn_lon(g, 180)
  expect_equal(as.numeric(sf::st_bbox(tg)), c(-5, -10, 5, 0))
  expect_identical(sf::st_coordinates(spatialkit:::.unturn_lon(tg, 180)), sf::st_coordinates(g))
})
