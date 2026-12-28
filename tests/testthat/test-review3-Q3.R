# predict_surface(se = TRUE): draws that fail on a chunk are reported with the
# backend's error, not as a backend without draws.

testthat::local_edition(3)

.rq3_fit <- function(method) {
  set.seed(3)
  n <- 30
  d <- sf::st_as_sf(data.frame(a = rnorm(n), x = 5e5 + runif(n, 0, 1000),
                               y = 5e6 + runif(n, 0, 1000)),
                    coords = c("x", "y"), crs = 32632)
  d$z <- 1 + d$a + rnorm(n, 0, 0.2)
  registerS3method("predict", "rq3_fit", method, envir = asNamespace("stats"))
  new_spatial_fit("rq3_fit", stats::lm(z ~ a, sf::st_drop_geometry(d)), z ~ a,
                  "z", "a", d)
}
.rq3_mu <- function(object, newdata)
  as.numeric(stats::predict(object$engine, sf::st_drop_geometry(newdata)))
# The surface, the warnings and the log lines of one call.
.rq3_run <- function(m) {
  w <- list(); log <- character(0)
  testthat::local_mocked_bindings(
    .log_warn = function(fmt, ...) log <<- c(log, sprintf(fmt, ...)),
    .package = "spatialkit")
  s <- withCallingHandlers(
    predict_surface(m, grid = m$data_sf, se = TRUE, chunk_size = 10),
    warning = function(e) { w[[length(w) + 1L]] <<- e; invokeRestart("muffleWarning") })
  list(s = s, w = w, log = paste(log, collapse = " "))
}

test_that("draws that fail on one chunk are reported with the cause", {
  st <- new.env()
  m <- .rq3_fit(function(object, newdata = NULL, draws = FALSE, ...) {
    mu <- .rq3_mu(object, newdata)
    if (!draws) return(mu)
    st$i <- st$i + 1
    if (st$i == st$bad) {
      if (st$vector) return(mu)
      stop("draws file truncated (100% of it)")
    }
    outer(c(-1, 0, 1), rep(0.5, length(mu))) + rep(mu, each = 3)
  })
  go <- function(bad, vector = FALSE) {
    st$i <- 0; st$bad <- bad; st$vector <- vector
    .rq3_run(m)
  }
  mu <- .rq3_mu(m, m$data_sf)

  ok <- go(0)
  expect_equal(ok$s$.pred_se, rep(0.5, 30))
  expect_length(ok$w, 0L)

  for (b in 1:3) {
    r <- go(b)
    expect_length(r$w, 1L)
    expect_s3_class(r$w[[1]], "spatialkit_se_failed")
    expect_match(conditionMessage(r$w[[1]]), "draws file truncated (100% of it)", fixed = TRUE)
    expect_equal(r$w[[1]]$rows, c(10 * b - 9, 10 * b))
    expect_no_match(r$log, "neither posterior draws")
    expect_null(r$s$.pred_se)
    expect_equal(r$s$.pred, mu)
  }
  # No matrix, after a chunk that gave one.
  r <- go(2, vector = TRUE)
  expect_s3_class(r$w[[1]], "spatialkit_se_failed")
  expect_match(conditionMessage(r$w[[1]]), "did not return a matrix")
})

test_that("a backend without draws gives the log line and no warning", {
  inner <- function(object, newdata) .rq3_mu(object, newdata)
  strict <- function(object, newdata = NULL, ...) {
    if ("draws" %in% names(list(...))) stop("unknown argument 'draws'")
    .rq3_mu(object, newdata)
  }
  for (method in list(
    strict,
    function(object, newdata = NULL, ...) .rq3_mu(object, newdata),
    function(object, newdata = NULL) .rq3_mu(object, newdata),
    function(object, newdata = NULL, ...) inner(object, newdata, ...))) {
    r <- .rq3_run(.rq3_fit(method))
    expect_length(r$w, 0L)
    expect_null(r$s$.pred_se)
    expect_match(r$log, "neither posterior draws")
  }
})

test_that("a forest, which refuses `draws`, gives the log line and no warning", {
  skip_if_not_installed("ranger")
  set.seed(4)
  n <- 40
  d <- sf::st_as_sf(data.frame(a = rnorm(n), x = 5e5 + runif(n, 0, 1000),
                               y = 5e6 + runif(n, 0, 1000)),
                    coords = c("x", "y"), crs = 32632)
  d$z <- d$a + rnorm(n, 0, 0.2)
  m <- fit_rf_model(d, "z", "a", num_trees = 20)
  r <- .rq3_run(m)
  expect_length(r$w, 0L)
  expect_null(r$s$.pred_se)
  expect_equal(r$s$.pred, as.numeric(predict(m, m$data_sf)))
  expect_match(r$log, "neither posterior draws")
})
