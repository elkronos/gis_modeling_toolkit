# A grid laid in degrees (`cellsize` with a geographic `crs`) over a boundary
# across longitude 180.  s2 writes such a boundary from -180 to 180, the lattice
# was laid from the west of that box, and most of the boundary got no cell, in
# silence.  Long parallels were read as great circles too, which lost ground
# anywhere on the globe.

testthat::local_edition(3)

.b2_ring <- function(a, b, s, n) list(cbind(c(a, b, b, a, a), c(s, s, n, n, s)))
.b2_box  <- function(a, b, s = 50, n = 55)
  sf::st_sfc(sf::st_polygon(.b2_ring(a, b, s, n)), crs = 4326)
.b2_cut  <- function(a, b, s = 50, n = 55)
  sf::st_sfc(sf::st_multipolygon(list(.b2_ring(a, 180, s, n), .b2_ring(-180, b - 360, s, n))),
             crs = 4326)
.b2_quiet <- function(expr) suppressWarnings(suppressMessages(expr))
.b2_grid <- function(b, cs, ...)
  .b2_quiet(create_grid_polygons(b, cellsize = cs, crs = 4326, quiet = TRUE, ...))
# The area between two parallels over `w` degrees, on s2's sphere.
.b2_area <- function(w, s = 50, n = 55)
  6371010^2 * w * pi / 180 * (sin(n * pi / 180) - sin(s * pi / 180))
# Every point in one cell, the cells' area that of the boundary.
.b2_covers <- function(g, w0, w, s = 50, n = 55, tol = 2e-3) {
  expect_length(spatialkit:::.s2_refused(sf::st_geometry(g)), 0L)
  expect_equal(sum(as.numeric(sf::st_area(g))) / .b2_area(w, s, n), 1, tolerance = tol)
  p <- withr::with_seed(1, data.frame(x = runif(300, w0, w0 + w),
                                      y = runif(300, s + (n - s) * .02, n - (n - s) * .02)))
  p$x <- (p$x + 180) %% 360 - 180
  k <- lengths(suppressMessages(sf::st_intersects(
    sf::st_as_sf(p, coords = c("x", "y"), crs = 4326), g)))
  expect_true(all(k == 1L))
}

test_that("a boundary across 180 is covered once, however it is written", {
  forms <- list(past = .b2_box(175, 185), neg = .b2_box(-185, -175),
                wrapped = .b2_box(175, -175), cut = .b2_cut(175, 185))
  for (b in forms) for (cs in list(1, c(4, 2), 12, 200, 400)) {
    # A cell past latitude 90 is refused, so a wide cell is given low.
    if (length(cs) == 1L && cs > 12) cs <- c(cs, 5)
    .b2_covers(.b2_grid(b, cs), 175, 10)
  }
  expect_identical(nrow(.b2_grid(forms$past, 1)), 50L)
  for (b in forms) .b2_covers(.b2_grid(b, 3, type = "hex"), 175, 10)
})

test_that("a boundary over half the globe wide is covered", {
  for (cs in list(5, c(4, 2), 12))
    .b2_covers(.b2_grid(.b2_cut(100, 300, 0, 40), cs), 100, 200, 0, 40)
})

test_that("layers round the globe are covered once", {
  thirds <- list(c(-170, -50), c(-50, 70), c(70, 190))
  rings  <- lapply(thirds, function(r) .b2_ring(r[1], r[2], -20, 20))
  rows   <- sf::st_sfc(lapply(rings, sf::st_polygon), crs = 4326)
  multi  <- sf::st_sfc(sf::st_multipolygon(rings), crs = 4326)
  for (b in list(rows, multi)) for (cs in c(7, 50))
    .b2_covers(.b2_grid(b, cs), -180, 360, -20, 20)
})

test_that("a wide boundary away from 180 keeps the ground along its parallels", {
  .b2_covers(.b2_grid(.b2_box(10, 50), 5), 10, 40)
  .b2_covers(.b2_grid(.b2_box(10, 50), 5, type = "hex"), 10, 40)
  # The edge at a pole follows two meridians.
  g <- .b2_grid(.b2_box(10, 50, 60, 90), 5)
  expect_identical(nrow(g), 48L)
  expect_equal(sum(as.numeric(sf::st_area(g))) / .b2_area(40, 60, 90), 1, tolerance = 1e-3)
  # A long edge that s2 gives a vertex halfway along its great circle.
  .b2_covers(.b2_grid(.b2_box(33.392101000018869, 185.50626997831509, -15.78, -3.3),
                      c(57.25, 3.09)), 33.392101, 152.114168, -15.78, -3.3)
})

test_that("an edge over 180 degrees wide is said to be read the short way", {
  expect_warning(suppressMessages(create_grid_polygons(
    .b2_box(-100, 100, -10, 10), cellsize = 12, crs = 4326, quiet = TRUE)),
    "read the short way round, across longitude 180 \\(160 degrees wide\\)")
  .b2_covers(.b2_grid(.b2_box(-100, 100, -10, 10), 12), 100, 160, -10, 10)
  # 40 to 60 north, a lattice 190 degrees wide kept 11% of it.
  .b2_covers(.b2_grid(.b2_box(-170, 170, 40, 60), c(190, 5)), 170, 20, 40, 60)
  # Hexagons wider than the boundary lay on one another.
  .b2_covers(.b2_grid(.b2_box(178, -177), 6, type = "hex"), 178, 5)
  # A boundary written past 180 is no such ring.
  expect_no_warning(suppressMessages(create_grid_polygons(
    .b2_box(175, 185), cellsize = 1, crs = 4326, quiet = TRUE)))
})

test_that("a boundary moved into degrees across 180 is not taken for a ring round the globe", {
  crs <- "+proj=laea +lat_0=52 +lon_0=180 +datum=WGS84"
  b <- sf::st_sfc(sf::st_polygon(list(3e5 * rbind(c(-1, -1), c(1, -1), c(1, 1), c(-1, 1),
                                                   c(-1, -1)))), crs = crs)
  expect_no_warning(g <- suppressMessages(create_grid_polygons(b, cellsize = 1, crs = 4326,
                                                               quiet = TRUE)))
  expect_equal(sum(as.numeric(sf::st_area(g))) / 3.6e11, 1, tolerance = 0.01)
})

test_that("clip = FALSE lays the lattice over the boundary, across 180", {
  g <- .b2_grid(.b2_box(175, 185), 1, clip = FALSE)
  expect_identical(nrow(g), 50L)
  .b2_covers(g, 175, 10)
})

test_that("a hexagon that only touches the boundary is left out", {
  # s2 refused the grid for one cell with no width.
  b <- .b2_box(76.854146271944046, 83.718425237, -5.1851496007293463, 0.10699090803973377)
  g <- .b2_grid(b, 2.104360356427875, type = "hex")
  expect_length(spatialkit:::.s2_refused(sf::st_geometry(g)), 0L)
})

test_that("a grid that leaves ground out says so", {
  b    <- .b2_box(10, 12)
  half <- .b2_grid(.b2_box(10, 11), 1)
  expect_warning(spatialkit:::.warn_grid_partial(half, b, b), class = "spatialkit_grid_partial")
  expect_no_warning(spatialkit:::.warn_grid_partial(.b2_grid(b, 1), b, b))
})

test_that("build_tessellation() indexes every point across 180", {
  p <- withr::with_seed(3, data.frame(x = runif(80, 175.1, 184.9), y = runif(80, 50.1, 54.9)))
  p$x <- (p$x + 180) %% 360 - 180
  p <- sf::st_as_sf(p, coords = c("x", "y"), crs = 4326)
  for (m in c("square", "hex")) for (b in list(.b2_box(175, 185), .b2_cut(175, 185))) {
    r <- .b2_quiet(build_tessellation(p, boundary = b, method = m, cellsize = 3, crs = 4326,
                                      quiet = TRUE))
    expect_false(anyNA(r$index))
    expect_length(r$index, 80L)
  }
})

test_that("small cells and edges get the grid they had", {
  b   <- .b2_box(10, 10.9, 50, 50.7)
  now <- .b2_grid(b, 0.1)
  testthat::local_mocked_bindings(.grid_frame = function(...) NULL, .package = "spatialkit")
  expect_identical(now, .b2_grid(b, 0.1))
})
