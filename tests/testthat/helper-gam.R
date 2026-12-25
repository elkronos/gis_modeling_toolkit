# A layer with one predictor effect (0.4 on the link scale), a smooth surface
# and a response of each kind drawn from them.
mk_gam_pts <- function(n = 220, seed = 4) {
  set.seed(seed)
  x <- runif(n); y <- runif(n); a <- rnorm(n)
  eta <- 0.4 * a + sin(5 * x) + cos(4 * y)
  sf::st_as_sf(
    data.frame(x = 5e5 + 1000 * x, y = 5e6 + 1000 * y, a = a,
               g = rep(c("u", "v"), length.out = n),
               price   = 10 + eta + rnorm(n, 0, 0.3),
               cases   = rpois(n, exp(0.5 + eta)),
               present = rbinom(n, 1, plogis(eta)),
               share   = plogis(eta + rnorm(n, 0, 0.3)),
               cost    = rgamma(n, 5, 5 / exp(eta))),
    coords = c("x", "y"), crs = 32632)
}
