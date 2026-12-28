# Distinct integer64 IDs whose bytes read as NaN (-1 to about -4.5e15, and
# those near 2^63) are not duplicates of each other.  bit64 has a method for
# duplicated() and none for anyDuplicated().

test_that("distinct negative integer64 cell IDs raise no duplicate warning", {
  skip_if_not_installed("bit64")
  sq <- function(x) sf::st_polygon(list(rbind(c(x, 0), c(x + 1, 0), c(x + 1, 1),
                                              c(x, 1), c(x, 0))))
  dup_said <- function(ids) {
    p <- sf::st_sf(poly_id = ids, geometry = sf::st_sfc(sq(0), sq(1), sq(2), crs = 32616))
    a <- sf::st_as_sf(data.frame(poly_id = ids[rep(1:3, 4)], z = sin(1:12),
                                 x = rep(1:3, 4) - 0.5, y = (1:12) / 13),
                      coords = c("x", "y"), crs = 32616)
    w <- character()
    withCallingHandlers(summarize_by_cell(a, "z", cells_sf = p), warning = function(c) {
      w <<- c(w, conditionMessage(c))
      invokeRestart("muffleWarning")
    })
    grep("duplicated value", w, value = TRUE)
  }
  expect_length(dup_said(bit64::as.integer64(-(1:3))), 0L)
  expect_length(dup_said(bit64::as.integer64("9223372036854775800") + 1:3), 0L)
  # A real duplicate is still said, and counted.
  expect_match(dup_said(bit64::as.integer64(c(-1, -1, -2))), "has 1 duplicated value(s)",
               fixed = TRUE)
})

test_that("row IDs near 2^63 split and score as 1, 2, 3, ... do", {
  skip_if_not_installed("bit64")
  n   <- 60L
  big <- bit64::as.integer64("9223372036854775700") + seq_len(n)
  set.seed(1)
  d <- sf::st_as_sf(data.frame(a = rnorm(n), z = rnorm(n), x = runif(n) * 1e4,
                               y = runif(n) * 1e4), coords = c("x", "y"), crs = 32616)
  b <- d
  b$..row_id <- big
  row_of <- function(v) bit64::match(v, big)
  fd <- make_folds(d, k = 5, seed = 1)
  fb <- make_folds(b, k = 5, seed = 1)
  expect_identical(lapply(fb$folds, function(s) lapply(s[c("train", "test")], row_of)),
                   lapply(fd$folds, function(s) lapply(s[c("train", "test")], as.integer)))

  remap <- function(folds, ids) spatialkit:::.remap_folds(folds, ids)
  # The folds are the rows they name: none in both sets, none unnamed.
  rb <- remap(fb, big)
  expect_identical(lengths(lapply(rb, `[[`, "train")), rep(48L, 5))
  expect_length(attr(rb, "orphans"), 0L)
  # A vector of labels trains every fold on all the other rows.
  lab <- spatialkit:::.folds_from_labels(rep(1:5, 12), b, "cv_rf")
  expect_identical(lengths(lapply(lab, `[[`, "train")), rep(48L, 5))
  # Rows no fold names are those rows.
  part <- lapply(fb$folds, function(s) lapply(s, function(v) v[!(row_of(v) %in% 1:3)]))
  expect_warning(rp <- remap(part, big), "3 of 60 rows")
  expect_identical(row_of(attr(rp, "orphans")), 1:3)
  # A duplicate is still refused.
  b$..row_id[2] <- big[1]
  expect_error(make_folds(b, k = 5), "has 1 duplicated value(s)", fixed = TRUE)
  expect_error(remap(fb, b$..row_id), "has 1 duplicated value(s)", fixed = TRUE)
})

test_that("rows no fold names keep their type for other IDs", {
  ids <- c(2, 4, 6, 8, 10)
  sp  <- list(list(train = c(2, 4), test = 6), list(train = c(4, 6), test = 2))
  as_type <- function(f) suppressWarnings(attr(spatialkit:::.remap_folds(
    lapply(sp, lapply, f), f(ids)), "orphans"))
  expect_identical(as_type(identity), c(8, 10))
  expect_identical(as_type(as.integer), c(8L, 10L))
  expect_identical(as_type(as.character), c("8", "10"))
  expect_identical(suppressWarnings(attr(spatialkit:::.remap_folds(
    sp, factor(ids)), "orphans")), c("8", "10"))
})
