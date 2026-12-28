# Seeds drawn round a pole and in the box of the whole globe, whatever sf is
# installed beside.  With lwgeom sf reads the box it draws in again from the
# coordinates, so no seed fell nearer a pole than the outermost vertex; sf
# 1.1-4 keeps every point of a box that is the whole globe; and s2 reads the
# globe's own box as no ground, which sf refused.

testthat::local_edition(3)

.b1b_quiet <- function(expr) suppressWarnings(suppressMessages(expr))
.b1b_sf <- function(...) sf::st_sf(geometry = sf::st_sfc(..., crs = 4326))
.b1b_box <- function(x0, x1, y0, y1)
  sf::st_polygon(list(rbind(c(x0, y0), c(x1, y0), c(x1, y1), c(x0, y1), c(x0, y0))))
.b1b_cap <- function(s) sf::st_polygon(list(cbind(
  c(seq(-180, 170, by = 10), -180), s * c(rep(c(50, 50, 70), 12), 50))))
.b1b_draw <- list(
  voronoi_seeds_random = function(b, n) voronoi_seeds_random(b, n, set_seed = 1),
  random = function(b, n) get_voronoi_seeds(b, method = "random", n = n, set_seed = 1),
  kmeans = function(b, n) get_voronoi_seeds(b, method = "kmeans", n = n, set_seed = 1))

test_that("the draw round a pole does not rest on the box sf reads", {
  # Without lwgeom sf's own draw had the pole too, so sf's is shut here.
  testthat::local_mocked_bindings(
    st_sample = function(...) stop("drawn by sf"), .package = "sf")
  for (s in c(1, -1)) for (m in names(.b1b_draw)) {
    y <- s * sf::st_coordinates(.b1b_quiet(.b1b_draw[[m]](.b1b_sf(.b1b_cap(s)), 60)))[, 2]
    expect_length(y, 60L)
    expect_gt(sum(y > 72), 6, label = m)
    expect_true(all(y > 49), label = m)
  }
})

test_that("seeds of a boundary round both poles stay inside it", {
  b <- .b1b_sf(.b1b_cap(1), .b1b_cap(-1))
  for (m in c("voronoi_seeds_random", "random")) {
    s <- .b1b_quiet(.b1b_draw[[m]](b, 100))
    expect_identical(sum(lengths(.b1b_quiet(sf::st_intersects(b, s)))), 100L, label = m)
  }
})

test_that("a box 360 degrees wide is seeded between its parallels, evenly on the sphere", {
  boxes <- list(c(-180, 180, -90, 90), c(0, 360, -90, 90), c(-180, 180, -60, 60),
                c(-180, 180, 20, 75))
  for (v in boxes) for (s2 in c(TRUE, FALSE)) {
    old <- suppressMessages(sf::sf_use_s2(s2))
    p <- do.call(.b1b_box, as.list(v))
    got <- lapply(.b1b_draw, function(f) sf::st_coordinates(.b1b_quiet(f(.b1b_sf(p), 100))))
    multi <- .b1b_quiet(.b1b_draw$random(.b1b_sf(sf::st_multipolygon(list(unclass(p)))), 100))
    suppressMessages(sf::sf_use_s2(old))
    for (m in names(got)) {
      x <- got[[m]][, 1]; y <- got[[m]][, 2]
      lab <- paste(m, paste(v, collapse = " "))
      expect_length(x, 100L)
      expect_true(all(abs(x) <= 180 & y >= v[3] & y <= v[4]), label = lab)
      expect_gt(sum(x < 0), 25, label = lab)
      expect_gt(sum(x > 0), 25, label = lab)
    }
    # Half the ground lies on each side of the parallel midway in sin(lat).
    mid <- asin(mean(sin(v[3:4] * pi / 180))) * 180 / pi
    n   <- sum(got$voronoi_seeds_random[, 2] > mid)
    expect_true(n > 30 && n < 70, label = paste(v, collapse = " "))
    expect_identical(sf::st_coordinates(multi), got$random)
  }
})

test_that(".is_lon_band() takes the box alone", {
  band <- function(...) spatialkit:::.is_lon_band(.b1b_sf(...))
  expect_true(band(.b1b_box(-180, 180, -90, 90)))
  expect_false(band(.b1b_box(-180, 179, -90, 90)))
  expect_false(band(.b1b_box(-180, 180, -91, 90)))
  expect_false(band(.b1b_box(-180, 180, 10, 10)))
  expect_false(band(.b1b_box(-180, 180, 0, 10), .b1b_box(0, 10, 20, 30)))
  hole <- .b1b_box(0, 10, 0, 10)[[1]]
  expect_false(band(sf::st_polygon(list(.b1b_box(-180, 180, -90, 90)[[1]], hole))))
  expect_false(band(sf::st_polygon(list(
    rbind(c(-180, 0), c(180, 10), c(180, 0), c(-180, 10), c(-180, 0))))))
  expect_false(spatialkit:::.is_lon_band(sf::st_sfc(.b1b_box(-180, 180, -90, 90), crs = 3857)))
})
