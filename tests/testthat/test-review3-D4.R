# A variogram model with gstat's 3-D anisotropy terms, given as `sac`.  gstat
# applies ang2, ang3 and anis2 to separations in x and y; they were ignored.

.r3d4_vm <- function(...) suppressWarnings(   # vgm() warns about any ang3
  gstat::vgm(0.9, "Exp", 300, 0.1, ...))
.r3d4_sac <- function(vm, value = 900, ...)
  structure(value, class = c("sac_range", "numeric"), crs = sf::st_crs(32632),
            detrended = FALSE, variogram_model = vm, ...)
.r3d4_layer <- function() {
  set.seed(4)
  xy <- cbind(runif(120, 0, 600), runif(120, 0, 600))
  pts <- sf::st_as_sf(data.frame(x = xy[, 1], y = xy[, 2], v = rnorm(120)),
                      coords = c("x", "y"), crs = 32632)
  cells <- sf::st_sf(geometry = sf::st_make_grid(
    sf::st_as_sfc(sf::st_bbox(c(xmin = 0, ymin = 0, xmax = 600, ymax = 600),
                              crs = 32632)), n = c(3, 3)))
  cells$poly_id <- seq_len(nrow(cells))
  pts$poly_id <- 1L + floor(xy[, 1] / 200) + 3L * floor(xy[, 2] / 200)
  list(pts = pts, cells = cells)
}
.r3d4_quiet <- function(x) suppressMessages(suppressWarnings(x))
.r3d4_tilted <- c(0, 80, 0, 0.9, 0.1)

test_that("a tilt is what changes gstat's covariance in the plane", {
  skip_if_not_installed("gstat")
  az <- seq(0, 170, by = 10) * pi / 180
  cv <- function(vm) vapply(az, function(a) gstat::variogramLine(
    vm, dist_vector = 100, dir = c(sin(a), cos(a), 0))$gamma, numeric(1))
  for (p in list(.r3d4_tilted, c(30, 40, 0, 1, 0.5), c(30, 0, 40, 1, 0.5),
                 c(30, 0, 90, 0.5, 1), c(120, 25, 70, 0.6, 0.3),
                 c(0, 0, 0, 1, 0.1), c(30, 0, 0, 0.5, 0.1), c(30, 50, 0, 0.5, 1),
                 c(30, 50, 70, 1, 1), c(30, 0, 40, 0.5, 0.5), c(30, 180, 0, 0.5, 0.1))) {
    same <- isTRUE(all.equal(cv(.r3d4_vm(anis = p)), cv(.r3d4_vm(anis = p[c(1, 4)])),
                             tolerance = 1e-8))
    expect_identical(.vgm_is_tilted(.r3d4_vm(anis = p)), !same, info = toString(p))
  }
  expect_false(.vgm_is_tilted(.r3d4_vm()))
  expect_false(.vgm_is_tilted(NULL))
  # One tilted component of several, and a tilted component of no sill.
  nest <- function(sill) gstat::vgm(sill, "Sph", 200, add.to = .r3d4_vm(),
                                    anis = .r3d4_tilted)
  expect_true(.vgm_is_tilted(nest(0.5)))
  expect_false(.vgm_is_tilted(nest(0)))
})

test_that("a tilted model is refused where its correlation is used", {
  skip_if_not_installed("gstat")
  skip_if_not_installed("sp")
  d <- .r3d4_layer()
  sac <- .r3d4_sac(.r3d4_vm(anis = .r3d4_tilted))
  expect_error(.r3d4_quiet(kriging_adequacy(d$pts, "v", d$cells, sac = sac, k = 3)),
               "kriging_adequacy\\(\\): .*ang2, ang3, anis2")
  expect_error(.r3d4_quiet(summarize_by_cell(d$pts, "v", deff = "variogram", sac = sac)),
               "summarize_by_cell\\(\\): .*ang2, ang3, anis2")
  expect_error(.r3d4_quiet(resolution_profile(d$pts, "v", levels = c(4, 9), sac = sac)),
               "resolution_profile\\(\\): .*ang2, ang3, anis2")
})

test_that("terms with no effect in the plane change nothing", {
  skip_if_not_installed("gstat")
  skip_if_not_installed("sp")
  d <- .r3d4_layer()
  run <- function(p) {
    sac <- .r3d4_sac(.r3d4_vm(anis = p))
    k <- .r3d4_quiet(kriging_adequacy(d$pts, "v", d$cells, sac = sac, k = 3))
    attr(k, "variogram") <- NULL   # the model as given
    .r3d4_quiet(list(
      k,
      attr(summarize_by_cell(d$pts, "v", deff = "variogram", sac = sac), "deff_applied"),
      resolution_profile(d$pts, "v", levels = c(4, 9), estimate = NULL,
                         sac = sac)$reliability))
  }
  flat <- run(c(30, 0.5))
  expect_equal(run(c(30, 0, 0, 0.5, 0.1)), flat)
  expect_equal(run(c(30, 50, 0, 0.5, 1)), flat)
})

test_that("a tilted model that is not used is not refused", {
  skip_if_not_installed("gstat")
  d <- .r3d4_layer()
  sac <- function(p) .r3d4_sac(
    .r3d4_vm(anis = p), NA_real_,
    rejected_reason = "fitted range exceeds the largest lag fitted")
  cp <- function(p) .r3d4_quiet(resolution_profile(
    d$pts, "v", levels = c(4, 9), estimate = NULL, sac = sac(p)))$cp
  expect_equal(cp(.r3d4_tilted), cp(c(0, 0.9)))
  expect_no_error(.r3d4_quiet(summarize_by_cell(
    d$pts, "v", deff = "variogram", sac = sac(.r3d4_tilted))))
})

test_that("a tilted model's line is labelled as its east-west section", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("gstat")
  p <- plot(.r3d4_sac(.r3d4_vm(anis = c(0, 80, 0, 1, 0.1)), variogram = data.frame(
    np = c(50, 80, 90), dist = c(50, 150, 300), gamma = c(0.3, 0.6, 0.8))))
  expect_match(p$labels$caption, "east-west")
})
