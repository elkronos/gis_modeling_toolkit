# Defects found in the second review after 3.0.0: boundaries in longitude and
# latitude, prediction grids, triangles and points of a general class.

r5_box <- function(xmin, ymin, xmax, ymax)
  sf::st_as_sfc(sf::st_bbox(c(xmin = xmin, ymin = ymin, xmax = xmax, ymax = ymax),
                            crs = sf::st_crs(4326)))
r5_in <- function(n, xmin, ymin, xmax, ymax, seed = 1) {
  set.seed(seed)
  sf::st_as_sf(data.frame(x = runif(n, xmin, xmax), y = runif(n, ymin, ymax)),
               coords = c("x", "y"), crs = 4326)
}

test_that("a lon/lat rectangle keeps the points inside it once projected", {
  bx <- r5_box(-125, 24, -67, 50)
  p  <- r5_in(800, -125, 24, -67, 50)
  t  <- build_tessellation(p, boundary = bx, method = "voronoi", quiet = TRUE)
  expect_equal(t$params$n_outside, 0)
  # A Z does not stop it.
  bz <- sf::st_sfc(sf::st_polygon(list(cbind(sf::st_coordinates(bx)[, 1:2], 7))), crs = 4326)
  z  <- .follow_edges(bz, sf::st_crs(5070))
  expect_true(all(sf::st_coordinates(z)[, 3] == 7))
  expect_equal(sf::st_coordinates(z)[, 1:2],
               sf::st_coordinates(.follow_edges(bx, sf::st_crs(5070)))[, 1:2])
  skip_if_not_installed("ranger")
  u <- ensure_projected(p); set.seed(2); u$v <- rnorm(800); u$a <- rnorm(800)
  f <- fit_rf_model(u, "v", "a", num_trees = 5, seed = 1)
  g <- sf::st_sf(a = 0, geometry = sf::st_geometry(u))
  expect_identical(nrow(predict_surface(f, grid = g, boundary = bx)), 800L)
})

test_that("neighbouring lon/lat polygons still share their edge once projected", {
  same <- c(r5_box(-120, 30, -100, 50), r5_box(-100, 30, -80, 50))
  e <- lapply(1:2, function(i) {
    xy <- sf::st_coordinates(.follow_edges(same[i], sf::st_crs(5070)))[, 1:2]
    sort(unique(xy[xy[, 1] == -100, 2]))
  })
  expect_gt(length(e[[1]]), 10L)
  expect_identical(e[[1]], e[[2]])
})

test_that("a box around most of the globe is not read as one across longitude 180", {
  w <- r5_box(-180, -60, 180, 80)
  g <- create_grid_polygons(w, target_cells = 60, quiet = TRUE)
  expect_gt(nrow(g), 30L)
  for (b in c(120, 180)) {
    p <- r5_in(200, -b, -60, b, 80)
    t <- suppressWarnings(build_tessellation(p, boundary = r5_box(-b, -60, b, 80),
                                             method = "hex", approx_n_cells = 40,
                                             quiet = TRUE))
    expect_equal(t$params$n_outside, 0)
  }
})

test_that("n_cells holds for a surface that is almost a line", {
  mk <- function(h) {
    set.seed(1)
    sf::st_as_sf(data.frame(x = 5e5 + runif(60) * h, y = seq(5e6, 5.1e6, length = 60)),
                 coords = c("x", "y"), crs = 32632)
  }
  for (h in c(3, 0.1, 1e-6)) {
    p <- mk(h)
    g <- .make_prediction_grid(sf::st_bbox(p), sf::st_crs(p), n_cells = 1000)
    expect_lte(nrow(g), 1100L)
    expect_gte(nrow(g), 900L)
  }
})

test_that("triangles on a lattice do not depend on the row order", {
  skip_if_not_installed("geometry")
  g <- expand.grid(x = 5e5 + 100 * (1:9), y = 5e6 + 100 * (1:7))
  p <- sf::st_as_sf(g, coords = c("x", "y"), crs = 32632)
  key <- function(p) {
    t <- build_tessellation(p, method = "triangles", quiet = TRUE)$cells
    sort(vapply(sf::st_geometry(t), function(q) {
      m <- unclass(q)[[1]][1:3, ]
      paste(t(m[order(m[, 1], m[, 2]), ]), collapse = " ")
    }, ""))
  }
  set.seed(3)
  expect_identical(key(p[sample(nrow(p)), ]), key(p))
})

test_that("points in a column of the general class are read by every sf version", {
  p <- sf::st_as_sf(data.frame(x = 1:5, y = 1:5), coords = c("x", "y"), crs = 32632)
  g <- sf::st_cast(sf::st_geometry(p), "GEOMETRY")
  expect_s3_class(.typed_points(g), "sfc_POINT")
  expect_identical(sf::st_coordinates(.typed_points(g)), sf::st_coordinates(p))
  expect_identical(sf::st_crs(.typed_points(g)), sf::st_crs(p))
  m <- sf::st_cast(sf::st_cast(sf::st_geometry(p), "MULTIPOINT"), "GEOMETRY")
  expect_s3_class(.typed_points(m), "sfc_MULTIPOINT")
  expect_length(.typed_points(m), 5L)
})

test_that("a long line has the same midpoint in any lon/lat layer", {
  ln <- function(...) sf::st_linestring(rbind(...))
  all <- sf::st_sf(id = 1:6, geometry = sf::st_sfc(c(
    list(ln(c(0, 0), c(0, 60))),
    lapply(c(-150, -90, 60, 120, 170), function(o) ln(c(o, -10), c(o + 1, -10)))),
    crs = 4326))
  one <- sf::st_coordinates(coerce_to_points(all[1, ], "line_midpoint"))
  got <- sf::st_coordinates(coerce_to_points(all, "line_midpoint"))
  expect_equal(got[1, ], one[1, ], tolerance = 1e-8)
  expect_equal(unname(got[1, 1:2]), c(0, 30), tolerance = 0.01)
})

test_that("a line across or past longitude 180 keeps its midpoint in a global layer", {
  ln <- function(...) sf::st_linestring(rbind(...))
  all <- sf::st_sf(id = 1:8, geometry = sf::st_sfc(c(
    list(ln(c(179, 0), c(181, 1)), ln(c(-181, 40), c(-179, 40)), ln(c(170, 0), c(-170, 60)),
         ln(c(0, 50), c(40, 51))),
    lapply(c(-150, -90, 60, 120), function(o) ln(c(o, -10), c(o + 1, -10)))), crs = 4326))
  got <- sf::st_coordinates(suppressWarnings(coerce_to_points(all, "line_midpoint")))
  expect_equal(abs(got[1:3, 1]), rep(180, 3), tolerance = 0.002, ignore_attr = TRUE)
  expect_equal(unname(got[1:4, 2]), c(0.5, 40, 29.7, 50.5), tolerance = 0.02)
  one <- sf::st_coordinates(coerce_to_points(all[4, ], "line_midpoint"))
  expect_equal(unname(one[1, 2]), 50.5, tolerance = 0.005)
  # Metres without a CRS are not degrees.
  m <- sf::st_sf(id = 1, geometry = sf::st_sfc(ln(c(0, 0), c(0, 5000))))
  expect_equal(unname(sf::st_coordinates(coerce_to_points(m, "line_midpoint"))[1, 1:2]), c(0, 2500))
})
