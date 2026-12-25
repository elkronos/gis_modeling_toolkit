# A fold_info_fn whose value changed type between folds (a string on one, a
# number on the next) lost the whole cv_spatial() result after every fit, with
# a dplyr::bind_rows() error that named neither the callback nor the argument.

.e4 <- local({
  set.seed(2); n <- 30
  d <- sf::st_as_sf(data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000),
                               a = rnorm(n)), coords = c("x", "y"), crs = 32632)
  d$z <- 1 + 2 * d$a + rnorm(n); d$..row_id <- 1:n
  list(d = d, folds = list(list(train = 11:30, test = 1:10),
                           list(train = c(1:10, 21:30), test = 11:20),
                           list(train = 1:20, test = 21:30)))
})
.e4_run <- function(vals, per_row = FALSE, ...) {
  w <- list()
  v <- withCallingHandlers(
    cv_spatial(.e4$d, "z", "a", fit_fn = function(tr) lm_spatial_fit(tr, "z", "a"),
               folds = .e4$folds, ...,
               fold_info_fn = function(fit, te, y, yhat) {
                 v <- vals[[match(te$..row_id[1L], c(1, 11, 21))]]
                 if (per_row) list(..per_row = data.frame(u = rep(v, length(y))))
                 else list(u = v, ok = 1)
               }),
    warning = function(c) { w[[length(w) + 1L]] <<- c; invokeRestart("muffleWarning") },
    message = function(m) invokeRestart("muffleMessage"))
  list(value = v, w = w)
}
.e4_said <- function(r) {
  expect_length(r$w, 1L)
  expect_s3_class(r$w[[1L]], "spatialkit_fold_info_types")
  expect_match(conditionMessage(r$w[[1L]]), "`fold_info_fn`.*'u'")
  expect_identical(r$w[[1L]]$columns, "u")
}

test_that("a value whose type differs between folds becomes character, with a warning", {
  day <- as.Date("2026-01-02")
  for (case in list(list(list("none", 0.5, NA), c("none", "0.5", NA)),
                    list(list(day, 1, 2), c("2026-01-02", "1", "2")),
                    list(list(TRUE, "x", 2), c("TRUE", "x", "2")),
                    list(list(factor("lo"), 3L, NA), c("lo", "3", NA)))) {
    r <- .e4_run(case[[1L]])
    .e4_said(r)
    expect_identical(r$value$fold_metrics$u, case[[2L]])
    expect_identical(r$value$fold_metrics$ok, c(1, 1, 1))
    expect_identical(r$value$overall$n_pred, 30L)
  }
})

test_that("so does a `..per_row` column", {
  r <- .e4_run(list("none", 0.5, 0.7), per_row = TRUE)
  .e4_said(r)
  expect_identical(r$value$predictions$u, rep(c("none", "0.5", "0.7"), each = 10L))
})

test_that("a parallel run keeps the result too", {
  skip_on_os("windows")
  r <- .e4_run(list("none", 0.5, 0.7), parallel = 2)
  .e4_said(r)
  expect_identical(r$value$fold_metrics$u, c("none", "0.5", "0.7"))
})

test_that("types that stack are left as they are", {
  r <- .e4_run(list(1L, 2.5, NA))
  expect_length(r$w, 0L)
  expect_identical(r$value$fold_metrics$u, c(1, 2.5, NA))
})
