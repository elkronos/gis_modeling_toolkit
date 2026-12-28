# A range that records the CRS it was measured in, given to make_folds() as a
# length in another one.

range_R3 <- function(r, crs) structure(r, crs = sf::st_crs(crs), class = c("sac_range", "numeric"))
said_R3 <- function(expr) {
  said <- list()
  value <- withCallingHandlers(expr, warning = function(w) {
    said[[length(said) + 1L]] <<- w
    invokeRestart("muffleWarning")
  })
  list(value = value, msg = vapply(said, conditionMessage, ""),
       global = vapply(said, inherits, NA, "spatialkit_global_distances"))
}
globe_R3 <- function(n) {
  set.seed(3)
  sf::st_as_sf(data.frame(x = runif(n, -180, 180), y = asin(runif(n, -0.95, 0.95)) * 180 / pi),
               coords = c("x", "y"), crs = 4326)
}

test_that("a Web Mercator range as a great-circle length is said, and used as given", {
  d <- globe_R3(80)
  r <- said_R3(make_folds(d, method = "buffered_loo", buffer = range_R3(3e6, 3857)))
  expect_length(r$msg, 1L)
  expect_true(r$global)
  expect_match(r$msg, "`buffer` is a range measured in EPSG:3857", fixed = TRUE)
  expect_match(r$msg, "Web Mercator lengths read 1/cos(latitude) times too long", fixed = TRUE)
  plain <- said_R3(make_folds(d, method = "buffered_loo", buffer = 3e6))
  expect_length(plain$msg, 0L)
  expect_identical(r$value$folds, plain$value$folds)

  p <- globe_R3(120)
  r <- said_R3(make_folds(d, method = "nndm", prediction_points = p,
                          phi = range_R3(3e6, 3857)))
  expect_length(grep("`phi` is a range measured in EPSG:3857", r$msg[r$global], fixed = TRUE), 1L)
})

test_that("a range in feet is said on a layer in metres, for each argument", {
  set.seed(1)
  n <- 80
  d <- sf::st_as_sf(data.frame(x = 5e5 + runif(n) * 1e4, y = 3.9e6 + runif(n) * 1e4),
                    coords = c("x", "y"), crs = 32617)
  p <- sf::st_as_sf(data.frame(x = 5e5 + runif(n) * 1e4, y = 3.9e6 + runif(n) * 1e4),
                    coords = c("x", "y"), crs = 32617)
  folds <- function(r) list(
    buffer = said_R3(make_folds(d, method = "buffered_loo", buffer = r)),
    block_size = said_R3(make_folds(d, k = 3, method = "block_kfold", block_size = r, seed = 1)),
    phi = said_R3(make_folds(d, method = "nndm", prediction_points = p, phi = r)))
  feet  <- folds(range_R3(2000, 2264))
  plain <- folds(2000)
  # The range as measured on the layer itself, or in a projection in metres
  # beside its own, is the length it says.
  near  <- c(folds(range_R3(2000, 32617)), folds(range_R3(2000, 32616)))
  for (a in names(feet)) {
    m <- grep(sprintf("`%s` is a range measured in EPSG:2264", a), feet[[a]]$msg,
              fixed = TRUE, value = TRUE)
    expect_length(m, 1L)
    expect_match(m, "about 609\\.[0-9] there")
    expect_false(any(feet[[a]]$global))
    expect_identical(feet[[a]]$value$folds, plain[[a]]$value$folds)
  }
  expect_length(grep("range measured in", unlist(lapply(c(near, plain), `[[`, "msg"))), 0L)
})

test_that("a range in metres from one region's projection is great-circle metres", {
  d <- globe_R3(80)
  p <- globe_R3(120)
  buf <- function(r) said_R3(make_folds(d, method = "buffered_loo", buffer = r))
  plain <- buf(3e6)
  for (crs in c(32632, 32633, 32756)) {
    r <- buf(range_R3(3e6, crs))
    expect_length(r$msg, 0L)
    expect_identical(r$value$folds, plain$value$folds)
    r <- said_R3(make_folds(d, method = "nndm", prediction_points = p, phi = range_R3(1e5, crs)))
    expect_length(grep("range measured in", r$msg), 0L)
    # Blocks are warned about for the layer, and once.
    r <- said_R3(make_folds(d, k = 3, method = "block_kfold", block_size = range_R3(5e6, crs),
                            seed = 1))
    expect_length(grep("range measured in", r$msg), 0L)
    expect_identical(sum(r$global), 1L)
  }
  # The unit is still compared: feet, and kilometres.
  r <- buf(range_R3(1e7, 2264))
  expect_length(r$msg, 1L)
  expect_false(r$global)
  expect_match(r$msg, "folds are measured along great circles, in metres", fixed = TRUE)
  expect_match(r$msg, "about 3048000 there")
  expect_match(buf(range_R3(3000, "+proj=laea +lat_0=50 +units=km"))$msg, "about 3e+06 there",
               fixed = TRUE, all = FALSE)
})

test_that("on a wide layer a range from one corner is compared there", {
  # Canada to Mexico: away from its zone a UTM range is not at scale.
  set.seed(4)
  n <- 150
  d <- sf::st_as_sf(data.frame(x = runif(n, -170, -50), y = runif(n, 10, 60)),
                    coords = c("x", "y"), crs = 4326)
  buf <- function(r) said_R3(make_folds(d, method = "buffered_loo", buffer = r))
  for (crs in c(32610, 32620, 32603))
    expect_length(grep("range measured in", buf(range_R3(1e5, crs))$msg), 0L)
  expect_length(grep("range measured in", buf(range_R3(1e5, 3857))$msg), 1L)
  expect_length(grep("range measured in", buf(range_R3(1e5, 2264))$msg), 1L)
})
