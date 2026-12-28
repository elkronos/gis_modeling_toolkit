# assign_features_to_polygons() with a `polygon_id_col` that names a column
# the join holds for itself.

sq_R1 <- function(x) sf::st_polygon(list(rbind(c(x, 0), c(x + 1, 0), c(x + 1, 1),
                                               c(x, 1), c(x, 0))))
polys_R1 <- sf::st_sf(id = c(11, 22),
                      shape = sf::st_sfc(sq_R1(0), sq_R1(1), crs = 32616))
pts_R1 <- function(x, geom = "geom") {
  f <- sf::st_as_sf(data.frame(v = seq_along(x), x = x, y = 0.5),
                    coords = c("x", "y"), crs = 32616)
  sf::st_geometry(f) <- geom
  f
}
assign_R1 <- function(f, name, ...)
  suppressMessages(assign_features_to_polygons(f, polys_R1, polygon_id_col = name, ...))

test_that("the IDs are the polygons' whatever `polygon_id_col` is called", {
  # x = 1 lies on the edge the two polygons share: a tie.
  for (name in c("cell", "..pre_join_row_id", "geometry", "..poly_area", "..poly_id")) {
    r <- assign_R1(pts_R1(c(0.5, 1.5, 1.7)), name)
    expect_identical(r[[name]], c(11, 22, 22), info = name)
    expect_identical(names(r), c("v", name, "geom"), info = name)
    r <- assign_R1(pts_R1(c(0.5, 1.5, 1)), name)
    expect_identical(r[[name]], c(11, 22, 11), info = name)
    expect_identical(r$v, 1:3, info = name)
  }
})

test_that("so they are for polygon features, by largest overlap", {
  f <- sf::st_sf(v = 1:2, geom = sf::st_sfc(sq_R1(0.2), sq_R1(0.7), crs = 32616))
  for (name in c("cell", "..pre_join_row_id", "geometry", "..poly_area"))
    expect_identical(assign_R1(f, name)[[name]], c(11, 22), info = name)
})

test_that("a feature in no polygon is still counted under such a name", {
  r <- assign_R1(pts_R1(c(0.5, 9)), "..pre_join_row_id", keep_unassigned = TRUE)
  expect_identical(r[["..pre_join_row_id"]], c(11, NA))
})

test_that("the polygons' geometry column is refused as their ID", {
  p <- polys_R1
  sf::st_geometry(p) <- "geometry"
  expect_error(suppressMessages(assign_features_to_polygons(
    pts_R1(c(0.5, 1.5)), p, polygon_id_col = "geometry")),
    "is the geometry column of `polygons_sf`", fixed = TRUE)
})
