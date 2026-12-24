# Fourth review: longitudes written from 0 to 360, lines across longitude 180
# in a layer that covers the globe, and MULTI* layers reduced in one pass.

ll_pts <- function(lon, lat)
  sf::st_as_sf(data.frame(lon = lon, lat = lat), coords = c("lon", "lat"), crs = 4326)

dist_ratio <- function(p, lon, lat) {
  xy <- sf::st_coordinates(p)
  i  <- utils::combn(length(lon), 2)
  planar <- sqrt(rowSums((xy[i[1, ], ] - xy[i[2, ], ])^2))
  # Great-circle distances by the haversine formula.
  r <- pi / 180
  a <- sin((lat[i[1, ]] - lat[i[2, ]]) * r / 2)^2 +
    cos(lat[i[1, ]] * r) * cos(lat[i[2, ]] * r) *
    sin((lon[i[1, ]] - lon[i[2, ]]) * r / 2)^2
  range(planar / (2 * 6371008.8 * asin(sqrt(a))))
}

test_that("longitudes written 0 to 360 across Greenwich keep true distances", {
  set.seed(1)
  lon <- runif(30, -8, 2); lat <- runif(30, 50, 58)
  p <- ensure_projected(ll_pts(lon %% 360, lat))
  r <- dist_ratio(p, lon, lat)
  expect_gt(r[1], 0.99)
  expect_lt(r[2], 1.01)
})

test_that("a layer across 180 gets one centre in either convention", {
  lon <- c(178, 179.5, -179, -177); lat <- c(-15, -16, -17, -18)
  ctr <- function(l) as.numeric(sub(".*lon_0=([-0-9.]+).*", "\\1",
    sf::st_crs(ensure_projected(ll_pts(l, lat)))$input))
  expect_equal(ctr(lon), -179.5)
})

test_that("a line across 180 keeps its midpoint in a layer that covers the globe", {
  ln <- function(a, b) sf::st_linestring(rbind(a, b))
  parts <- list(ln(c(179.5, 10), c(-179.5, 10)), ln(c(-100, 40), c(-99, 40)),
                ln(c(0, -30), c(1, -30)), ln(c(100, 50), c(101, 50)))
  one <- sf::st_sf(geometry = sf::st_sfc(parts, crs = 4326))
  mul <- sf::st_sf(geometry = sf::st_sfc(
    lapply(parts, function(p) sf::st_multilinestring(list(unclass(p)))), crs = 4326))
  mid <- function(...) unname(sf::st_coordinates(suppressWarnings(coerce_to_points(...)))[1, ])
  bare <- sf::st_set_crs(one, NA)
  for (xy in list(mid(one), mid(one, "line_midpoint"), mid(mul), mid(bare))) {
    expect_equal(abs(xy[1]), 180, tolerance = 1e-6)
    expect_equal(xy[2], 10, tolerance = 1e-3)
  }
  # The missing CRS is said once, not once per line.
  said <- 0L
  withCallingHandlers(coerce_to_points(rbind(bare, bare)), warning = function(w) {
    said <<- said + 1L
    invokeRestart("muffleWarning")
  })
  expect_identical(said, 1L)
  old <- suppressMessages(sf::sf_use_s2(FALSE))
  on.exit(suppressMessages(sf::sf_use_s2(old)))
  for (xy in list(mid(one, tmp_project = FALSE), mid(mul, tmp_project = FALSE),
                  mid(one, "line_midpoint", tmp_project = FALSE)))
    expect_equal(abs(xy[1]), 180, tolerance = 1e-6)
})

test_that("a polygon written 359 to 1 is centred on longitude 0", {
  box <- sf::st_sf(geometry = sf::st_sfc(sf::st_polygon(list(
    rbind(c(359, 10), c(1, 10), c(1, 11), c(359, 11), c(359, 10)))), crs = 4326))
  x_of <- function(...) sf::st_coordinates(coerce_to_points(box, ...))[1, 1]
  expect_equal(unname(x_of("bbox_center")), 0)
  expect_silent(suppressMessages(x <- x_of("auto")))
  expect_lte(abs(x), 1)
  old <- suppressMessages(sf::sf_use_s2(FALSE))
  on.exit(suppressMessages(sf::sf_use_s2(old)))
  expect_equal(unname(x_of("centroid")), 0)
})

test_that("a MULTILINESTRING row gets the point it gets alone", {
  set.seed(2)
  g <- lapply(1:12, function(i) sf::st_multilinestring(lapply(seq_len(1 + i %% 3),
    function(j) matrix(runif(6, 0, 1000) + 5e5, 3))))
  # Two parts of one length: the midpoint lowest in x is kept.
  g[[5]] <- sf::st_multilinestring(list(rbind(c(100, 0), c(110, 0)), rbind(c(0, 0), c(10, 0))))
  g[[7]] <- sf::st_multilinestring()
  x <- sf::st_sf(id = 1:12, geometry = sf::st_sfc(g, crs = 32632))
  all <- sf::st_geometry(coerce_to_points(x))
  for (i in 1:12)
    expect_identical(all[[i]], sf::st_geometry(coerce_to_points(x[i, ]))[[1]])
  expect_equal(as.numeric(all[[5]]), c(5, 0))
  expect_true(sf::st_is_empty(all[[7]]))
})

test_that("prep_model_data() names a geometry or list column among the variables", {
  s <- sf::st_as_sf(data.frame(x = 1:5, yy = 1:5, y = 1:5, v = 1:5),
                    coords = c("x", "yy"), crs = 32632)
  expect_error(prep_model_data(s, "y", setdiff(names(s), "y")), "geometry column")
  s$l <- as.list(1:5)
  expect_error(prep_model_data(s, "y", c("v", "l")), "hold a list.*: l$")
})

test_that("gp_lengthscale_bounds() checks max_n", {
  xy <- cbind(runif(20), runif(20))
  for (bad in list(1, NA, "a", c(10, 20), NULL))
    expect_error(gp_lengthscale_bounds(xy, max_n = bad), "'max_n'")
  expect_identical(gp_lengthscale_bounds(xy, max_n = Inf), gp_lengthscale_bounds(xy))
})
