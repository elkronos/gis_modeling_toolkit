# Defects found in the review after 3.0.0: cells of points on one circle,
# flat triangles, clipping, and counts that are not whole.

r4_turn <- function(xy, deg) {
  a <- deg * pi / 180
  xy %*% matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2)
}
r4_ring <- function(n, r) {
  a <- seq(0, 2 * pi, length.out = n + 1)[-1]
  cbind(r * cos(a), r * sin(a))
}
r4_layer <- function(xy)
  sf::st_as_sf(data.frame(x = xy[, 1], y = xy[, 2]), coords = 1:2, crs = 32632)
r4_box <- function(w = 1000)
  sf::st_sf(geometry = sf::st_as_sfc(sf::st_bbox(c(xmin = 0, ymin = 0, xmax = w, ymax = w),
                                                 crs = sf::st_crs(32632))))

test_that("the cells of points on one circle tile the boundary, one per point", {
  lattice <- function(nx, ny) as.matrix(expand.grid(seq_len(nx) * 100, seq_len(ny) * 100))
  sets <- list(ring8 = r4_ring(8, 100),
               ring12_utm = sweep(r4_ring(12, 100), 2, c(5e5, 5e6), "+"),
               two_rings = rbind(r4_ring(12, 50), r4_ring(12, 100)),
               turned = r4_turn(lattice(18, 6), 15),
               turned45 = r4_turn(lattice(9, 9), 45),
               plain = lattice(9, 9))
  for (nm in names(sets)) {
    p <- r4_layer(sets[[nm]])
    v <- expect_no_warning(create_voronoi_polygons(p, quiet = TRUE))
    expect_identical(nrow(v$cells), nrow(p), label = nm)
    expect_equal(sum(as.numeric(sf::st_area(v$cells))),
                 sum(as.numeric(sf::st_area(v$boundary))), tolerance = 1e-6, label = nm)
    expect_identical(anyDuplicated(v$index), 0L, label = nm)
    expect_false(anyNA(v$index), label = nm)
  }
  # Points a millimetre apart in a layer of 1000 km stay in their own cells.
  set.seed(1)
  p <- r4_layer(rbind(matrix(runif(300, 0, 1e6), 150),
                      r4_turn(as.matrix(expand.grid(1:8, 1:8)) * 0.005, 15) + 5e5))
  v <- suppressWarnings(create_voronoi_polygons(p, quiet = TRUE))
  expect_false(any(duplicated(v$index[!is.na(v$index)])))
  # The redrawn cells do not depend on the order of the rows.
  p <- r4_layer(sets$turned); o <- rev(seq_len(nrow(p)))
  a <- create_voronoi_polygons(p, quiet = TRUE); b <- create_voronoi_polygons(p[o, ], quiet = TRUE)
  expect_equal(as.numeric(sf::st_area(a$cells))[a$index[o]], as.numeric(sf::st_area(b$cells))[b$index])
})

test_that("a turned lattice has no triangle without area", {
  for (deg in c(5, 20, 37)) {
    p <- r4_layer(r4_turn(as.matrix(expand.grid(1:12 * 30, 1:9 * 30)), deg))
    b <- build_tessellation(p, method = "triangles", quiet = TRUE)
    expect_identical(nrow(b$cells), 176L)
    expect_true(all(sf::st_geometry_type(b$cells) == "POLYGON"))
    expect_gt(min(as.numeric(sf::st_area(b$cells))), 400)
  }
  # A fine lattice far from the origin, where the rounding is the larger part.
  fine <- sweep(r4_turn(as.matrix(expand.grid(1:12, 1:9)) / 10, 15), 2, c(5e5, 5e6), "+")
  expect_identical(nrow(build_tessellation(r4_layer(fine), method = "triangles",
                                           quiet = TRUE)$cells), 176L)
})

test_that("triangles count the vertices of a MULTIPOINT", {
  set.seed(1)
  m <- sf::st_sf(geometry = sf::st_sfc(sf::st_multipoint(matrix(runif(20, 0, 100), 10)), crs = 32632))
  expect_gt(nrow(build_tessellation(m, method = "triangles", quiet = TRUE)$cells), 5L)
  two <- sf::st_sf(geometry = sf::st_sfc(sf::st_multipoint(rbind(c(0, 0), c(1, 1), c(0, 0))),
                                         crs = 32632))
  expect_error(build_tessellation(two, method = "triangles", quiet = TRUE), "at least 3")
})

test_that("cutting only the crossed cells gives what cutting them all gives", {
  a <- seq(0, 2 * pi, length.out = 300)
  r <- 400 + 60 * sin(9 * a)
  ring <- cbind(500 + r * cos(a), 500 + r * sin(a)); ring[300, ] <- ring[1, ]
  hole <- sweep(r4_ring(40, 70), 2, c(520, 480), "+")
  region <- sf::st_sfc(sf::st_polygon(list(ring, rbind(hole, hole[1, ]))), crs = 32632)
  g <- sf::st_sf(id = 1:225, geometry = sf::st_make_grid(r4_box(), n = c(15, 15)))
  fast <- spatialkit:::.clip_cells(g, region)
  full <- suppressWarnings(sf::st_intersection(g, region))
  expect_identical(fast$id, full$id)
  expect_equal(as.numeric(sf::st_area(fast)), as.numeric(sf::st_area(full)))
  expect_true(all(sf::st_is_valid(fast)))
  # All inside, and none in reach.
  expect_identical(spatialkit:::.clip_cells(g, sf::st_buffer(sf::st_union(g), 10))$id, 1:225)
  far <- sf::st_set_crs(region + c(1e5, 0), 32632)
  expect_identical(nrow(spatialkit:::.clip_cells(g, far)), 0L)
})

test_that("a seed count that is not whole is floored", {
  b <- r4_box()
  expect_identical(nrow(voronoi_seeds_random(b, k = 200 / 4.5)), 44L)
  expect_identical(nrow(get_voronoi_seeds(b, "random", n = 5.5)), 5L)
  expect_identical(nrow(get_voronoi_seeds(b, "kmeans", n = 4.45)), 4L)
  set.seed(1)
  p <- r4_layer(matrix(runif(400, 0, 1000), 200))
  s <- expect_no_warning(voronoi_seeds_kmeans(p, k = 5.5))
  expect_identical(nrow(s), 5L)
})

test_that("resolution_profile() says which `levels` it drops, and why", {
  set.seed(1)
  p <- r4_layer(matrix(runif(1200, 0, 1000), 600))
  p$z <- rnorm(600)
  run <- function(...) resolution_profile(p, "z", estimate = NULL, partition = "kmeans", nstart = 1, ...)
  msg <- character(0)
  r <- withCallingHandlers(suppressMessages(run(levels = c(10, 150, 300, 3e9), sample_n = 200)),
                           warning = function(w) {
                             msg <<- c(msg, conditionMessage(w)); invokeRestart("muffleWarning")
                           })
  expect_identical(as.integer(r$levels), c(10L, 150L))
  expect_true(any(grepl("dropped from `levels`: 300, 3000000000.*sample_n", msg)))
  expect_error(suppressWarnings(run(levels = 300, sample_n = 200)), "no usable value.*sample_n")
  expect_error(resolution_profile(p, c("z", "z")), "single column name")
})

test_that("cp charges only for the cells that hold a response", {
  set.seed(3)
  n <- 400
  xy <- matrix(runif(2 * n, 0, 1000), n)
  p <- r4_layer(xy)
  p$z <- ifelse(xy[, 1] < 500 & xy[, 2] < 500, sin(xy[, 1] / 60) + rnorm(n, 0, .7), NA)
  r <- suppressMessages(suppressWarnings(
    resolution_profile(p, "z", levels = c(10, 20, 40), min_cell_n = 2, estimate = NULL,
                       partition = "kmeans", nstart = 2)))
  n_resp <- attr(r, "bounds")$n_response
  t2     <- attr(r, "cp_noise")$value
  expect_equal(r$cp, r$rss / n_resp + 2 * t2 * r$cells_resp / n_resp)
  expect_true(all(r$cells_resp < r$levels))
})

test_that("determine_optimal_levels() refuses a setting it cannot use", {
  set.seed(1)
  p <- r4_layer(matrix(runif(120, 0, 1000), 60))
  expect_error(determine_optimal_levels(p, max_levels = NA), "`max_levels`")
  expect_error(determine_optimal_levels(p, top_n = "a"), "`top_n`")
  for (v in list(1, 2, -1)) expect_error(determine_optimal_levels(p, sample_n = v), "`sample_n`.*>= 3")
  expect_type(suppressWarnings(determine_optimal_levels(p, max_levels = Inf, top_n = Inf,
                                                        sample_n = Inf, on_no_elbow = "warn")), "integer")
})
