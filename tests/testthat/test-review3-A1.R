# tests/testthat/test-review3-A1.R
# ---------------------------------------------------------------------------
# Layers that mix XY and XYZ, whichever row comes first, and layers that carry
# M.  Before sf 1.0-18, sf::st_is_empty() handed GEOS every geometry in the
# dimension of the first, so an XYZ row first among XY rows stopped with
# "ParseException: Unexpected EOF parsing WKB", an XYZ polygon after an XY one
# with "Points of LinearRing do not form a closed linestring", and any that
# carries M with "GEOS does not support XYM or XYZM geometries".  DESCRIPTION
# requires sf 1.0-18 or later, which reads emptiness without GEOS.
# ---------------------------------------------------------------------------

test_that("the package requires an sf whose st_is_empty() reads mixed layers", {
  imports <- utils::packageDescription("spatialkit")$Imports
  floor <- sub(".*\\bsf \\(>= ([0-9.-]+)\\).*", "\\1", gsub("\\s+", " ", imports))
  expect_true(package_version(floor) >= "1.0.18")
  z1 <- sf::st_sfc(sf::st_point(c(1, 2, 3)), sf::st_point(c(1, 2)), sf::st_point())
  expect_identical(tryCatch(sf::st_is_empty(z1), error = conditionMessage),
                   c(FALSE, FALSE, TRUE))
})

.r3a1_x <- c(-91.1234, -91.2345, -91.3456)
.r3a1_y <- c(38.1234, 38.2345, 38.3456)

# Three geometries of one type, or of three; row `zrow` with a Z of 5.
.r3a1_layer <- function(type, zrow, crs = 4326) {
  one <- function(i) {
    x <- .r3a1_x[i]; y <- .r3a1_y[i]; h <- 0.0123
    m <- function(k) if (i %in% zrow) cbind(k, 5) else k
    t <- if (type == "mixed") c("point", "line", "polygon")[i] else type
    switch(t,
      point = sf::st_point(c(x, y, if (i %in% zrow) 5)),
      line = sf::st_linestring(m(rbind(c(x, y), c(x + h, y + h)))),
      polygon = sf::st_polygon(list(m(rbind(c(x, y), c(x + h, y), c(x + h, y + h),
                                            c(x, y + h), c(x, y))))))
  }
  sf::st_sf(v = 1:3, poly_id = 1:3,
            geometry = sf::st_sfc(lapply(1:3, one), crs = crs))
}

# The value and the classes of the warnings; an error of GEOS as a value.
.r3a1_catch <- function(expr) {
  cls <- character(0)
  value <- tryCatch(withCallingHandlers(expr,
    warning = function(w) {
      cls <<- c(cls, class(w)[1L])
      invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage")),
    error = function(e) paste("error:", conditionMessage(e)))
  list(value = value, zm = sum(cls == "spatialkit_zm_dropped"))
}

for (type in c("point", "line", "polygon", "mixed")) for (zrow in c(1L, 3L)) {
  test_that(sprintf("%s layers with Z in row %d alone are read as in XY", type, zrow), {
    d   <- .r3a1_layer(type, zrow)
    ref <- .r3a1_layer(type, 0L)
    here <- sf::st_sf(geometry = sf::st_sfc(sf::st_point(c(5e5, 4e6)), crs = 32615))
    calls <- list(
      ensure_projected = function(x) ensure_projected(x),
      ensure_projected_target = function(x) ensure_projected(x, 32615),
      ensure_projected_area = function(x) ensure_projected(x, purpose = "area"),
      # Without a CRS, the lon/lat test reads the layer first.
      crs_less = function(x) ensure_projected(sf::st_set_crs(x, NA)),
      harmonize_crs = function(x) harmonize_crs(here, x)$b,
      harmonize_crs_crs_less = function(x) harmonize_crs(here, sf::st_set_crs(x, NA))$b,
      coerce_to_points = function(x) coerce_to_points(x),
      coerce_to_points_centroid = function(x) coerce_to_points(x, "centroid"))
    for (nm in names(calls)) {
      r <- .r3a1_catch(calls[[nm]](d))
      expect_s3_class(r$value, "sf")
      expect_identical(r$value, .r3a1_catch(calls[[nm]](ref))$value, info = nm)
      expect_identical(r$zm, 1L, info = nm)
    }
  })

  test_that(sprintf("%s features with Z in row %d alone are assigned as in XY", type, zrow), {
    cell <- sf::st_sf(poly_id = 7L, geometry = sf::st_as_sfc(sf::st_bbox(
      c(xmin = -92, ymin = 37, xmax = -90, ymax = 39), crs = sf::st_crs(4326))))
    d <- .r3a1_layer(type, zrow)["v"]
    r <- .r3a1_catch(assign_features_to_polygons(d, cell))
    expect_s3_class(r$value, "sf")
    expect_identical(as.integer(r$value$poly_id), rep(7L, 3))
    # The rows returned keep their own geometry, Z included.
    expect_identical(lapply(sf::st_geometry(r$value), identity),
                     lapply(sf::st_geometry(d), identity))
  })
}

test_that("ensure_stable_poly_id() keys polygons that mix XY and XYZ as in XY", {
  ref <- .r3a1_catch(ensure_stable_poly_id(.r3a1_layer("polygon", 0L)))$value
  for (zrow in c(1L, 3L)) {
    r <- .r3a1_catch(ensure_stable_poly_id(.r3a1_layer("polygon", zrow)))
    expect_s3_class(r$value, "sf")
    expect_identical(r$value, ref, info = zrow)
    expect_identical(r$zm, 1L, info = zrow)
  }
})

# A layer that carries M throughout.
.r3a1_m <- function(d, crs = sf::st_crs(d)) {
  g <- lapply(sf::st_geometry(d), function(s) {
    if (inherits(s, "POINT")) sf::st_point(c(unclass(s)[1:2], 5), dim = "XYM")
    else sf::st_polygon(list(cbind(s[[1L]][, 1:2], 5)), dim = "XYM")
  })
  sf::st_set_geometry(d, sf::st_sfc(g, crs = crs))
}

test_that("layers that carry M throughout are placed as in XY and keep M", {
  here <- sf::st_sf(geometry = sf::st_sfc(sf::st_point(c(5e5, 4e6)), crs = 32615))
  for (type in c("point", "polygon")) {
    ref <- .r3a1_layer(type, 0L)
    d   <- .r3a1_m(ref)
    calls <- list(
      ensure_projected = function(x) ensure_projected(x),
      ensure_projected_target = function(x) ensure_projected(x, 32615),
      crs_less = function(x) ensure_projected(sf::st_set_crs(x, NA)),
      harmonize_crs = function(x) harmonize_crs(here, x)$b)
    for (nm in names(calls)) {
      r <- .r3a1_catch(calls[[nm]](d))
      expect_s3_class(r$value, "sf")
      expect_identical(r$zm, 0L, info = nm)
      expect_identical(.geom_dims(r$value), "XYM", info = nm)
      expect_equal(sf::st_coordinates(sf::st_zm(r$value)),
                   sf::st_coordinates(.r3a1_catch(calls[[nm]](ref))$value),
                   tolerance = 1e-9, info = nm)
    }
  }
})

test_that("a wide layer that carries M gets the projection its XY copy gets", {
  ref <- sf::st_sf(geometry = sf::st_sfc(lapply(seq(-120, -70, by = 5), function(x)
    sf::st_polygon(list(cbind(x + c(0, 1, 1, 0, 0), 30 + (x + 120) / 3 + c(0, 0, 1, 1, 0))))),
    crs = 4326))
  for (p in c("distance", "area")) {
    a <- .r3a1_catch(ensure_projected(.r3a1_m(ref), purpose = p))$value
    b <- .r3a1_catch(ensure_projected(ref, purpose = p))$value
    expect_s3_class(a, "sf")
    expect_equal(attr(a, "crs_choice"), attr(b, "crs_choice"), info = p)
  }
})

test_that("cells and points with M, or in mixed dimensions, are drawn and read", {
  sq <- function(x0) sf::st_polygon(list(cbind(x0 + c(0, 1, 1, 0, 0), c(0, 0, 1, 1, 0)) * 100))
  cells <- sf::st_sf(poly_id = 1:3, geometry = sf::st_sfc(lapply(0:2, sq), crs = 32615))
  pts   <- sf::st_as_sf(data.frame(x = rep(0:2, 4) * 100 + 11 * rep(1:4, each = 3),
                                   y = rep(1:4, each = 3) * 20, v = 1:12),
                        coords = c("x", "y"), crs = 32615)
  asg  <- .r3a1_catch(assign_features_to_polygons(pts, cells))$value
  vals <- .r3a1_catch(summarize_by_cell(asg, "v", cells_sf = cells))$value
  ref  <- .r3a1_catch(cell_values_at(pts, vals, asg, "v"))$value
  mixed <- function(i) {
    g <- lapply(sf::st_geometry(vals), identity)
    g[[i]] <- sf::st_polygon(list(cbind(g[[i]][[1L]], 5)))
    sf::st_set_geometry(vals, sf::st_sfc(g, crs = 32615))
  }
  for (v in list(mixed(1L), mixed(3L), .r3a1_m(vals)))
    expect_equal(.r3a1_catch(cell_values_at(pts, v, asg, "v"))$value, ref)

  skip_if_not_installed("ggplot2")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (l in list(.r3a1_m(cells), mixed(1L))) {
    b <- .r3a1_catch(ggplot2::ggplotGrob(plot_tessellation_map(l, features_sf = .r3a1_m(pts))))
    expect_s3_class(b$value, "gtable")
  }
  folds <- make_folds(pts, k = 3, method = "random_kfold", seed = 1)
  b <- .r3a1_catch(ggplot2::ggplotGrob(plot_folds(folds, .r3a1_m(pts), boundary = .r3a1_m(cells))))
  expect_s3_class(b$value, "gtable")
})
