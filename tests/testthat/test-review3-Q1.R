# The folds model_outcomes() returns keep the record of the layer they belong
# to, so they are refused on the same rows in another order and on another
# layer, as a make_folds() result is.

testthat::local_edition(3)

.rq1_layer <- function(seed = 1, n = 80) {
  set.seed(seed)
  x <- runif(n, 0, 1e4); y <- runif(n, 0, 1e4); a <- rnorm(n)
  sf::st_as_sf(data.frame(a = a, z = 3 * sin(x / 900) + a + rnorm(n, 0, 0.3),
                          x = 5e5 + x, y = 5e6 + y),
               coords = c("x", "y"), crs = 32632)
}
.rq1_run <- function(d, ...)
  suppressWarnings(model_outcomes(d, "z", "a", model = "RF", fit = FALSE, k = 3,
                                  model_args = list(RF = list(num_trees = 20)),
                                  quiet = TRUE, ...))

test_that("the folds returned are refused on another layer, given or built", {
  skip_if_not_installed("ranger")
  d <- .rq1_layer()
  other <- .rq1_layer(2)
  shuffled <- d[rev(seq_len(nrow(d))), ]
  given <- make_folds(d, k = 3, method = "block_kfold", seed = 1)
  for (f in list(given, NULL)) {
    got <- .rq1_run(d, folds = f)$folds
    for (bad in list(shuffled, other)) {
      expect_error(cv_rf(bad, "z", "a", folds = got), "different location")
      expect_error(fold_separation(got, bad), "different location")
      expect_error(.rq1_run(bad, folds = got), "different location")
    }
    # On the layer itself they are used as before.
    expect_identical(.rq1_run(d, folds = got)$folds, got)
  }
  expect_identical(.rq1_run(d, folds = given)$folds, given)
})

test_that("folds built for polygons in degrees go with that layer", {
  skip_if_not_installed("ranger")
  # L-shaped, so the point a model reads is not the centroid the probe is of;
  # the models work on points in a projected CRS.
  p <- .rq1_layer()
  xy <- sf::st_coordinates(p)
  l <- rbind(c(0, 0), c(90, 0), c(90, 10), c(10, 10), c(10, 90), c(0, 90), c(0, 0))
  sf::st_geometry(p) <- sf::st_sfc(
    lapply(seq_len(nrow(p)), function(i) sf::st_polygon(list(sweep(l, 2, xy[i, ], "+")))),
    crs = 32632)
  p <- sf::st_transform(p, 4326)
  fit <- suppressWarnings(model_outcomes(p, "z", "a", model = "RF", k = 3,
                                         model_args = list(RF = list(num_trees = 20)),
                                         quiet = TRUE))
  expect_identical(suppressWarnings(.rq1_run(p, folds = fit$folds))$folds, fit$folds)
  expect_error(suppressWarnings(.rq1_run(p[rev(seq_len(nrow(p))), ], folds = fit$folds)),
               "different location")
  # The final fit holds points; its area of applicability takes the folds.
  a <- suppressWarnings(area_of_applicability(p, model = fit$fits$z, folds = fit$folds))
  expect_s3_class(a, "aoa")
})

test_that("the folds go with the fits of outcomes that are mostly missing", {
  skip_if_not_installed("ranger")
  # 64 rows evenly spaced over 127 are the odd ones, where z is missing.
  d <- .rq1_layer(n = 127)
  d$w <- d$z
  d$z[seq(1, 127, 2)] <- NA
  run <- function(outcomes)
    suppressWarnings(model_outcomes(d, outcomes, "a", model = "RF", k = 4, quiet = TRUE,
                                    model_args = list(RF = list(num_trees = 20))))
  # Alone, z decides which rows the folds and their record hold; with w, the
  # record holds none of the rows of the fit of z.
  for (outcomes in list("z", c("z", "w"))) {
    m <- run(outcomes)
    fit <- m$fits$z
    bare <- m$folds
    bare$params$row_probe <- NULL
    a <- suppressWarnings(area_of_applicability(d, model = fit, folds = m$folds))
    b <- suppressWarnings(area_of_applicability(d, model = fit, folds = bare))
    expect_identical(a$threshold, b$threshold)
    expect_identical(fold_separation(m$folds, fit$data_sf),
                     fold_separation(bare, fit$data_sf))
    expect_error(suppressWarnings(cv_rf(d[rev(seq_len(nrow(d))), ], "z", "a",
                                        folds = m$folds)), "different location")
  }
  # Alone, the record is of rows of the fit, so the order is still checked.
  m <- run("z")
  p <- m$fits$z$data_sf
  bad <- p[rev(seq_len(nrow(p))), ]
  bad$..row_id <- p$..row_id
  expect_error(cv_rf(bad, "z", "a", folds = m$folds), "different location")
  # Rows the folds do not hold are refused as before.
  o <- d
  o$..row_id <- 1000 + seq_len(nrow(o))
  expect_error(cv_rf(o, "w", "a", folds = m$folds), "none of the row IDs")
})
