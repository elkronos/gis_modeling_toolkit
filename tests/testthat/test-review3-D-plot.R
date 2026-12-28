# The model line of an anisotropic variogram is drawn in one direction.

test_that("an anisotropic model's line is labelled as its east-west section", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("gstat")
  sac <- function(ratio)
    structure(900, class = c("sac_range", "numeric"), crs = sf::st_crs(32632),
              variogram = data.frame(np = c(50, 80, 90), dist = c(50, 150, 300),
                                     gamma = c(0.3, 0.6, 0.8)),
              variogram_model = gstat::vgm(0.9, "Exp", 300, 0.1, anis = c(0, ratio)))
  expect_match(plot(sac(0.2))$labels$caption, "east-west")
  expect_null(plot(sac(1))$labels$caption)
  # Beside a second variogram, whose caption it follows.
  p <- .draw_sac_variogram(sac(1), "Residual variogram", overlay = sac(0.2))
  expect_match(p$labels$caption, "Hollow points")
  expect_match(p$labels$caption, "east-west")
  p <- .draw_sac_variogram(sac(1), "Residual variogram", overlay = sac(1))
  expect_false(grepl("east-west", p$labels$caption))
})
