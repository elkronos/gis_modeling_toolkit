# Cells built in metres across longitude 180 and returned in degrees.  A
# boundary cut at 180 kept a slit about 1e-9 m wide once projected, which
# split every cell across it, and GEOS repaired the triangles across 180 the
# long way round the globe: s2 refused some of both, or read other ground.

testthat::local_edition(3)

.b3_rect <- function(a, b)
  sf::st_polygon(list(rbind(c(a, 50), c(b, 50), c(b, 55), c(a, 55), c(a, 50))))
.b3_pts <- function(seed) withr::with_seed(seed, {
  lon <- runif(60, 175.2, 184.8)
  lat <- runif(60, 50.2, 54.8)
  sf::st_as_sf(data.frame(x = (lon + 180) %% 360 - 180, y = lat), coords = c("x", "y"), crs = 4326)
})
.b3_cut <- function()
  sf::st_sfc(sf::st_multipolygon(list(.b3_rect(175, 180), .b3_rect(-180, -175))), crs = 4326)
.b3_tess <- function(p, b, m, crs = 4326) suppressWarnings(suppressMessages(
  build_tessellation(p, boundary = b, method = m, crs = crs, quiet = TRUE,
                     approx_n_cells = if (m %in% c("hex", "square")) 60)))
.b3_refused <- function(x) length(spatialkit:::.s2_refused(sf::st_geometry(x)))

test_that("a boundary cut at 180 gives cells s2 takes, with every method", {
  rows <- sf::st_sfc(.b3_rect(175, 180), .b3_rect(-180, -175), crs = 4326)
  forms <- list(triangles = .b3_cut(), voronoi = .b3_cut(), hex = .b3_cut(), square = .b3_cut(),
                voronoi = rows)
  for (i in seq_along(forms)) {
    m <- names(forms)[i]
    b <- forms[[i]]
    if (m == "triangles") skip_if_not_installed("geometry")
    r  <- .b3_tess(.b3_pts(2), b, m)
    expect_identical(.b3_refused(r$cells), 0L, label = m)
    # No cell is split by the cut.
    expect_true(all(sf::st_geometry_type(r$cells) == "POLYGON"), label = m)
    # The ground of each cell is that of the cell built in metres.
    own <- .b3_tess(.b3_pts(2), b, m, crs = NULL)
    a   <- as.numeric(sf::st_area(r$cells))
    expect_length(a, nrow(own$cells))
    expect_lt(max(abs(a / as.numeric(sf::st_area(own$cells)) - 1)), 0.01, label = m)
    # And the package's own join takes them.
    expect_no_error(suppressWarnings(suppressMessages(
      assign_features_to_polygons(.b3_pts(2), r$cells))))
  }
})

test_that("triangles across 180 keep their ground, with no boundary and with one not cut", {
  skip_if_not_installed("geometry")
  for (b in list(NULL, sf::st_sfc(.b3_rect(175, 185), crs = 4326))) for (s in 2:4) {
    r   <- .b3_tess(.b3_pts(s), b, "triangles")
    own <- .b3_tess(.b3_pts(s), b, "triangles", crs = NULL)
    expect_identical(.b3_refused(r$cells), 0L, label = paste("seed", s))
    expect_lt(max(abs(as.numeric(sf::st_area(r$cells)) /
                        as.numeric(sf::st_area(own$cells)) - 1)), 0.01, label = paste("seed", s))
  }
})

test_that(".join_at_180() joins a cut boundary in a CRS centred there and leaves any other", {
  b  <- .b3_cut()
  to <- sf::st_crs("+proj=laea +lat_0=52 +lon_0=180 +datum=WGS84 +units=m")
  one <- spatialkit:::.join_at_180(b, sf::st_transform(b, to))
  # Repaired first, as every caller repairs a moved boundary.
  u <- sf::st_union(sf::st_make_valid(one))
  expect_s3_class(u[[1]], "POLYGON")
  slit <- sf::st_union(sf::st_make_valid(sf::st_transform(b, to)))
  expect_equal(as.numeric(sf::st_area(u)), as.numeric(sf::st_area(slit)), tolerance = 1e-9)
  # Web Mercator splits the map at 180: the parts stay at its two sides.
  merc <- sf::st_transform(b, 3857)
  expect_identical(spatialkit:::.join_at_180(b, merc), merc)
  # Clear of 180, or cut nowhere.
  near <- sf::st_sfc(.b3_rect(170, 180), crs = 4326)
  moved <- sf::st_transform(near, to)
  expect_identical(spatialkit:::.join_at_180(near, moved), moved)
})

test_that("the plane repair of a polygon across 180 reads it in one piece", {
  # A bowtie across 180: its two lobes, not a band round the globe.
  tie <- function(off) sf::st_sfc(sf::st_polygon(list(cbind(
    ((c(178, 182, 182, 178, 178) - off + 180) %% 360) - 180, c(0, 2, 0, 2, 0)))), crs = 4326)
  got  <- spatialkit:::.repair_in_plane(tie(0))
  west <- spatialkit:::.repair_in_plane(tie(20))
  expect_equal(as.numeric(sf::st_area(got)), as.numeric(sf::st_area(west)), tolerance = 1e-9)
  ids <- suppressWarnings(suppressMessages(list(
    ensure_stable_poly_id(sf::st_sf(geometry = tie(0))),
    ensure_stable_poly_id(sf::st_sf(geometry = tie(20))))))
  expect_equal(as.numeric(sf::st_area(ids[[1]])), as.numeric(sf::st_area(ids[[2]])),
               tolerance = 1e-9)
})
