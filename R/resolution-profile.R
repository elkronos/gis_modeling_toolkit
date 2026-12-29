# =============================================================================
# Resolution profile: every candidate level count, scored on several criteria
# at once, with the bounds the data impose and the region over which the
# criteria are flat.  determine_optimal_levels() answers "which k"; this
# answers "what does each k cost and buy", which is the question a
# tessellation's resolution has to be defended on.
# =============================================================================

#' Mean correlation between two random points in a rectangle
#'
#' The separations of two uniform points along the sides are independent, each
#' with density \eqn{2(1 - d/s)/s} on \eqn{(0, s)}, so the mean is a double
#' integral over them.  It is taken by the midpoint rule on a
#' \eqn{q \times q} grid whose steps shrink towards zero separation
#' (\eqn{d = s u^3}), where a correlation with a range short against the
#' block has its mass.  The mean over the pairs of a regular grid of points
#' missed that mass: at a range parameter of 1 percent of the side it gave an
#' eighth of the value.  For a square cell
#' this is the quantity Krige's additivity relation needs.  The variance of
#' the average of a stationary field over a block is the partial sill times
#' this mean correlation.
#'
#' @param cor_fn Correlation function of distance, from
#'   \code{.structured_correlation_fn()}: 1 at distance zero, without the
#'   nugget.  One with a \code{"cor_sep"} attribute (an anisotropic model)
#'   is read at the separations along the sides, which are the axes of the
#'   coordinates, averaged over their two relative signs.
#' @param sx,sy Rectangle sides in the coordinate units.
#' @param q Steps along each side.  At 100 the value is within 0.1 percent of
#'   the integral for an exponential correlation with a range parameter down
#'   to 1 percent of the side.
#' @return A scalar in \eqn{[0, 1]}.
#' @keywords internal
#' @noRd
.rbar_rect <- function(cor_fn, sx, sy, q = 100L) {
  if (!is.finite(sx) || !is.finite(sy) || sx <= 0 || sy <= 0) return(NA_real_)
  u <- (seq_len(q) - 0.5) / q
  t <- u^3                                    # separation as a share of the side
  w <- (1 - t) * u^2                          # density times the step's length
  w <- w / sum(w)
  cor_sep <- attr(cor_fn, "cor_sep", exact = TRUE)
  r <- if (is.function(cor_sep)) {
    dx <- rep(t * sx, times = q); dy <- rep(t * sy, each = q)
    (cor_sep(dx, dy) + cor_sep(dx, -dy)) / 2
  } else {
    d <- sqrt(outer((t * sx)^2, (t * sy)^2, `+`))
    as.numeric(cor_fn(as.numeric(d)))
  }
  ok <- is.finite(r)
  if (!any(ok)) return(NaN)
  ww <- as.numeric(outer(w, w))
  sum(r[ok] * ww[ok]) / sum(ww[ok])
}


#' The correlation of a variogram's structured part
#'
#' \code{.vgm_correlation_fn()} gives the correlation of two observations,
#' \eqn{c r(h) / (c_0 + c)}: the nugget is in its denominator, as the design
#' effects need it.  Krige's relation, as \code{.reliability_at()} applies it,
#' has the nugget in a term of its own and needs \eqn{r(h)}, which is 1 at
#' distance zero.  Given the first, it charged the nugget twice, and
#' \code{reliability} read 0.40 where 40 simulated fields gave 0.70 (nugget
#' twice the partial sill, 9 points a cell).
#'
#' @param cor_fn From \code{.vgm_correlation_fn()}.
#' @param nugget,psill Nugget and total partial sill of the same model.
#' @return A function of distance.  For an anisotropic model it carries the
#'   \code{"cor_sep"} attribute of \code{cor_fn}, rescaled the same way:
#'   without it \code{reliability} was that of the isotropic model at the
#'   major range, whatever the ratio.
#' @keywords internal
#' @noRd
.structured_correlation_fn <- function(cor_fn, nugget, psill) {
  force(cor_fn)
  up <- (nugget + psill) / psill
  out <- function(h) pmin(as.numeric(cor_fn(h)) * up, 1)
  cor_sep <- attr(cor_fn, "cor_sep", exact = TRUE)
  if (is.function(cor_sep))
    attr(out, "cor_sep") <- function(dx, dy) pmin(as.numeric(cor_sep(dx, dy)) * up, 1)
  out
}


#' Rectangle of least area around a polygon
#'
#' Over the directions of the edges of the polygon's convex hull, the
#' rectangle with one side along an edge that holds the hull and has the
#' least area, which is the rectangle of least area around the polygon.
#' Rotating calipers over the hull's vertices in R, so a hull of many
#' vertices (points along a transect) costs time in proportion to their
#' number.  The vertices are taken about the centre of their bounding box,
#' so the projections keep their digits at a large offset.
#'
#' @param domain A polygon (sfc).
#' @return A list: \code{L} and \code{W}, the long and short side
#'   (\code{L >= W}); \code{a} and \code{b}, unit vectors along them; \code{u0} and
#'   \code{v0}, the rectangle's least coordinates along \code{a} and
#'   \code{b}; and \code{centre}, the origin of those coordinates.  The
#'   sides are \code{NA} when the hull is not a polygon (points on a line).
#' @keywords internal
#' @noRd
.least_area_rect <- function(domain) {
  none <- list(L = NA_real_, W = NA_real_)
  hull <- sf::st_convex_hull(sf::st_union(sf::st_geometry(domain)))
  if (length(hull) != 1L || !inherits(hull[[1L]], "POLYGON")) return(none)
  xy <- hull[[1L]][[1L]][, 1:2, drop = FALSE]        # exterior ring, closed
  if (!all(is.finite(xy))) return(none)
  centre <- c((min(xy[, 1]) + max(xy[, 1])) / 2, (min(xy[, 2]) + max(xy[, 2])) / 2)
  p <- cbind(xy[, 1] - centre[1], xy[, 2] - centre[2])
  p <- p[-nrow(p), , drop = FALSE]
  # Drop repeated vertices, then turn the ring anticlockwise.
  nxt <- c(seq_len(nrow(p))[-1L], 1L)
  p <- p[p[, 1] != p[nxt, 1] | p[, 2] != p[nxt, 2], , drop = FALSE]
  n <- nrow(p)
  if (n < 3L) return(none)
  nx <- c(2:n, 1L)
  if (sum(p[, 1] * p[nx, 2] - p[nx, 1] * p[, 2]) < 0) p <- p[n:1, , drop = FALSE]
  if (sum(p[, 1] * p[nx, 2] - p[nx, 1] * p[, 2]) <= 0) return(none)
  d <- p[nx, , drop = FALSE] - p
  e <- d / sqrt(d[, 1]^2 + d[, 2]^2)                  # unit edge directions
  at <- function(k) (k - 1L) %% n + 1L
  # For each edge i: the vertex farthest along it (ia), the vertex least
  # along it (ib) and the vertex farthest across it (ic, on the inner side
  # of an anticlockwise ring).  Each moves forward round the ring as the
  # edge does, so each is advanced while that improves it.
  along  <- function(k, i) p[k, 1] * e[i, 1] + p[k, 2] * e[i, 2]
  across <- function(k, i) (p[k, 1] - p[i, 1]) * -e[i, 2] + (p[k, 2] - p[i, 2]) * e[i, 1]
  pa <- p %*% e[1L, ]
  ia <- which.max(pa); ib <- which.min(pa)
  ic <- which.max((p[, 1] - p[1L, 1]) * -e[1L, 2] + (p[, 2] - p[1L, 2]) * e[1L, 1])
  best <- Inf; out <- none
  for (i in seq_len(n)) {
    s <- 0L
    while (s < n && along(at(ia + 1L), i) >= along(ia, i)) { ia <- at(ia + 1L); s <- s + 1L }
    s <- 0L
    while (s < n && along(at(ib + 1L), i) <= along(ib, i)) { ib <- at(ib + 1L); s <- s + 1L }
    s <- 0L
    while (s < n && across(at(ic + 1L), i) >= across(ic, i)) { ic <- at(ic + 1L); s <- s + 1L }
    su <- along(ia, i) - along(ib, i)
    sv <- across(ic, i)
    if (su * sv < best) {
      best <- su * sv
      ei <- e[i, ]; ni <- c(-ei[2], ei[1])
      v0 <- p[i, 1] * ni[1] + p[i, 2] * ni[2]
      u0 <- along(ib, i)
      out <- if (su >= sv) {
        list(L = su, W = sv, a = ei, b = ni, u0 = u0, v0 = v0, centre = centre)
      } else {
        list(L = sv, W = su, a = ni, b = ei, u0 = v0, v0 = u0, centre = centre)
      }
    }
  }
  out
}


#' Mean correlation between two random points in a polygon
#'
#' The domain term of Krige's relation, \eqn{\bar r(V)}, over the study area
#' itself rather than its bounding box: quadrature on a regular grid of about
#' \eqn{q^2} points clipped to \code{domain}.  The profile measures the
#' domain's area on the convex hull, and a bounding box that the hull fills
#' only partly (a diagonal strip, a triangle) spreads the pairs further apart
#' than the domain does, which made \eqn{\bar r(V)} too small, the
#' between-cell variance too large and reliability too high at coarse levels.
#' Measured on 600 points in a 3000 x 120 strip, reliability picked 8 cells
#' axis-aligned and 2 rotated by 45 degrees (10 and 8 on a square), while
#' the hull's area did not move; over the hull both orientations pick 6
#' (10 on the square).  The grid holds no
#' pair closer than its spacing, where most of the value lies when the range
#' is short against the domain; that part is added from a square of the same
#' area, whose value \code{.rbar_rect()} gives, less what a grid as fine
#' gives on it.
#'
#' The grid is laid over the bounding box, at a spacing \eqn{s} that follows
#' the domain's area, where the domain's width (the short side of its
#' rectangle of least area) is at least \eqn{2s}: two or more rows of nodes
#' cross it.  A thinner domain (a transect, a road corridor) is laid out in
#' the frame of that rectangle instead, with long side \eqn{L} and short side
#' \eqn{W}: a spacing \eqn{t = \sqrt{L W} / q}, \eqn{k = \max(1, \lfloor W /
#' t \rfloor)} equal bands along it, and about \eqn{q^2 / k} nodes in each,
#' a rank-1 lattice over a quarter of the band mirrored in its two
#' midlines, so the nodes spread over the band's width and do not depend on
#' which way the frame's axes point.  A strip narrower than \eqn{t} is one
#' band.  Nodes on the bands' centre lines would read a hull that tapers (a
#' wedge, a lens) along those lines only.  On the box, the rows of a strip
#' at a slant crossed part of its length, or fewer than 10 nodes fell inside
#' and the box's value was used, and a strip along an axis narrower than
#' \eqn{s / 2} stopped \code{seq()}.
#'
#' @param cor_fn Correlation function of distance; its \code{"cor_sep"}
#'   attribute, where it has one, is read instead.
#' @param domain A polygon (sfc) in the coordinate units of \code{cor_fn}.
#' @param area Its area.
#' @param q Grid points per side of a square of the same area.
#' @return A scalar in \eqn{[0, 1]}; the bounding box's value when too few
#'   grid points fall inside (a domain with next to no area).
#' @keywords internal
#' @noRd
.rbar_domain <- function(cor_fn, domain, area, q = 20L) {
  bb <- sf::st_bbox(domain)
  w  <- as.numeric(bb[["xmax"]] - bb[["xmin"]]); h <- as.numeric(bb[["ymax"]] - bb[["ymin"]])
  if (!is.finite(area) || area <= 0 || !is.finite(w) || !is.finite(h) || w <= 0 || h <= 0)
    return(.rbar_rect(cor_fn, w, h))
  # Spacing for about q^2 points inside the domain, but never more than 40
  # q^2 grid nodes over the box, so a sliver of a hull costs no more than a
  # point-in-polygon test on 16,000 points.
  s  <- max(sqrt(area) / q, sqrt(w * h / (40 * q^2)))
  # The box grid where two or more of its rows cross the domain: its width,
  # the short side of its rectangle of least area, at least 2 s.  A convex
  # domain's area is at most its diameter (at most the box's diagonal) times
  # its width, so a large enough area settles that without the rectangle.
  fits <- w >= s / 2 && h >= s / 2
  rect <- NULL
  if (fits && area / sqrt(w^2 + h^2) < 2 * s) {
    rect <- .least_area_rect(domain)
    fits <- is.finite(rect$W) && rect$W >= 2 * s
  }
  if (fits) {
    gx <- seq(bb[["xmin"]] + s / 2, bb[["xmax"]], by = s)
    gy <- seq(bb[["ymin"]] + s / 2, bb[["ymax"]], by = s)
    g  <- as.matrix(expand.grid(x = gx, y = gy))
  } else {
    # A domain narrower than two steps of the box grid: bands along its
    # rectangle of least area, rotated back to the CRS frame.
    if (is.null(rect)) rect <- .least_area_rect(domain)
    if (!is.finite(rect$W) || !is.finite(rect$L) || rect$W <= 0)
      return(.rbar_rect(cor_fn, w, h))
    sp <- sqrt(rect$L * rect$W) / q
    k  <- max(1L, as.integer(floor(rect$W / sp)))
    nq <- max(1L, as.integer(round(q^2 / (4 * k))))
    # In each of k equal bands across: nq nodes of a rank-1 lattice over a
    # quarter of the band (node j at the centre of step j along it, and at
    # frac((j - 0.5) * phi) / 2 of the band across, phi the golden ratio's
    # conjugate) and their mirror images in the band's two midlines.  The
    # nodes spread over the band's width, so a hull that tapers (a wedge, a
    # lens) is read over its area and not along a centre line, and the
    # mirrors make them the same nodes whichever way the frame's axes point.
    j  <- seq_len(nq)
    u1 <- (j - 0.5) * rect$L / (2 * nq)
    v1 <- (((j - 0.5) * ((sqrt(5) - 1) / 2)) %% 1) / 2
    uq <- c(u1, rect$L - u1, u1, rect$L - u1)
    vq <- c(v1, v1, 1 - v1, 1 - v1)
    f  <- cbind(rect$u0 + rep(uq, times = k),
                rect$v0 + rect$W * (rep(seq_len(k) - 1L, each = 4L * nq) + rep(vq, times = k)) / k)
    g  <- cbind(x = rect$centre[1] + f[, 1] * rect$a[1] + f[, 2] * rect$b[1],
                y = rect$centre[2] + f[, 1] * rect$a[2] + f[, 2] * rect$b[2])
  }
  inside <- lengths(sf::st_intersects(
    sf::st_as_sf(as.data.frame(g), coords = c("x", "y"), crs = sf::st_crs(domain)),
    domain)) > 0L
  m <- sum(inside)
  if (m < 10L) return(.rbar_rect(cor_fn, w, h))
  cor_sep <- attr(cor_fn, "cor_sep", exact = TRUE)
  pairs_mean <- function(g) {
    r <- if (is.function(cor_sep)) {
      p <- .pair_separations(g)
      cor_sep(p$dx, p$dy)
    } else as.numeric(cor_fn(as.numeric(stats::dist(g))))
    mean(r[is.finite(r)])
  }
  out <- pairs_mean(g[inside, , drop = FALSE])
  if (!fits) return(out)
  # What the grid misses of pairs closer than its spacing, read off a square
  # of the same area under a grid as fine, where the value is known.
  side <- sqrt(area)
  k    <- max(2L, as.integer(round(sqrt(m))))
  u    <- (seq_len(k) - 0.5) * side / k
  miss <- .rbar_rect(cor_fn, side, side) - pairs_mean(as.matrix(expand.grid(u, u)))
  if (is.finite(miss)) out <- min(max(out + miss, 0), 1)
  out
}


#' Analytic reliability of cell means at a candidate resolution
#'
#' Krige's additivity relation splits the point-support variance of a field
#' over a domain \eqn{V} into a between-block and a within-block part,
#' \eqn{D^2(0|V) = D^2(v|V) + D^2(0|v)}, and both parts are computable from a
#' fitted variogram for any block size before anything is aggregated
#' (Cressie 1996).  With partial sill \eqn{c}, nugget \eqn{c_0}, mean
#' within-block correlation \eqn{\bar r(v)} and mean within-domain correlation
#' \eqn{\bar r(V)}:
#' \itemize{
#'   \item between-cell variance of the true block means:
#'     \eqn{c\,(\bar r(v) - \bar r(V))};
#'   \item sampling variance of a cell mean around its block mean, from
#'     \eqn{n} points treated as exchangeable within the block:
#'     \eqn{(c_0 + c\,(1 - \bar r(v))) / n}.
#' }
#' The reliability is the first over their sum: the share of the spread in
#' the cell means that is signal rather than sampling noise, the same
#' quantity as the shrinkage factor of Fay and Herriot (1979).  It falls
#' toward zero as cells grow to the domain (nothing left between them) and
#' as cells shrink to a handful of points (all noise), so it has an interior
#' optimum, unlike "minimise the SE of the cell means", which bigger cells
#' always win.
#'
#' Validated by simulation before it went on the profile (exponential fields,
#' 600 points on a 1000-unit extent, 5-8 replicates each, empirical
#' reliability from the true block means of a fine grid): analytic and
#' empirical argmax 6 vs 5 at effective range 300 with nugget 0.3, 5 vs 5
#' with nugget 2, and at effective range 90 an analytic optimum of 13 inside
#' a band flat to within 2 percent from 6 to 24, against an empirical argmax
#' of 5 that varied from 2 to 6 across replicates.  The curve is broad: read
#' the flat region, not the argmax.
#'
#' @param L Number of cells.
#' @param area Domain area in coordinate units squared.
#' @param n_total Points in the layer.
#' @param nugget,psill Nugget and total partial sill of the variogram model.
#' @param cor_fn Correlation function of distance without the nugget, from
#'   \code{.structured_correlation_fn()}.
#' @param rbar_V Mean within-domain correlation (precomputed).
#' @return A scalar in \eqn{[0, 1]}, or \code{NA_real_}.
#' @keywords internal
#' @noRd
.reliability_at <- function(L, area, n_total, nugget, psill, cor_fn, rbar_V) {
  if (!is.finite(L) || L < 1 || !is.finite(area) || area <= 0) return(NA_real_)
  s  <- sqrt(area / L)
  n  <- n_total / L
  rv <- .rbar_rect(cor_fn, s, s)
  if (!is.finite(rv) || !is.finite(rbar_V)) return(NA_real_)
  between <- psill * (rv - rbar_V)
  noise   <- (nugget + psill * (1 - rv)) / n
  if (!is.finite(between) || !is.finite(noise) || between <= 0) return(0)
  between / (between + noise)
}


# -----------------------------------------------------------------------------
# A ladder set by a size, the estimate's columns, and the two bounds on cost
# -----------------------------------------------------------------------------

#' A refused value in the words of an error message
#'
#' @param x The value the caller passed.
#' @return One string: a string in its quotes, numbers as they print (the
#'   first six of them), \code{numeric(0)} for a vector of no length, and the
#'   class of anything else.
#' @keywords internal
#' @noRd
.got_text <- function(x) {
  if (is.null(x)) return("NULL")
  if (!(is.character(x) || is.numeric(x) || is.logical(x)) || is.object(x))
    return(sprintf("an object of class %s", class(x)[1L]))
  if (!length(x)) return(sprintf("%s(0)", class(x)[1L]))
  # Each number as it prints alone: format() of the vector would pad them to
  # a common number of decimals.
  v <- if (is.character(x)) ifelse(is.na(x), "NA", sprintf("\"%s\"", x))
       else vapply(x, function(one) format(one), "")
  txt <- paste(utils::head(v, 6L), collapse = ", ")
  if (length(v) > 6L) txt <- paste0(txt, ", ...")
  if (length(v) > 1L) sprintf("c(%s)", txt) else txt
}


#' Items joined as a sentence lists them
#'
#' @param x Character vector, at least one item.
#' @return \code{a}; \code{a and b}; \code{a, b and c}.
#' @keywords internal
#' @noRd
.and_text <- function(x) {
  k <- length(x)
  if (k <= 1L) return(paste(x))
  paste(paste(x[-k], collapse = ", "), "and", x[k])
}


#' Whether a value is the string "auto"
#'
#' Read by its value alone.  A string taken from a named vector or list
#' (\code{cfg["sac"]}) carries a name, and one built by another package can
#' carry a class; \code{identical(x, "auto")} is \code{FALSE} of both.
#'
#' @param x The value the caller passed.
#' @return \code{TRUE} or \code{FALSE}.
#' @keywords internal
#' @noRd
.is_auto <- function(x)
  is.character(x) && length(x) == 1L && identical(as.character(unclass(x)), "auto")


#' Rows per cell, in the words of a message
#'
#' @param x The number of rows per cell.
#' @return \code{"3 rows per cell"}, \code{"1.03 rows per cell"}; \code{"1 row
#'   per cell"} when the number prints as 1.
#' @keywords internal
#' @noRd
.per_cell_text <- function(x) {
  v <- sprintf("%.3g", x)
  paste(v, if (identical(v, "1")) "row" else "rows", "per cell")
}


#' Whether a size is the default, by its value
#'
#' The prints, the notes and the plot of a profile name where a size came
#' from by its value: 4.5 rows per cell, or the seven sizes of the plain
#' mean's ladder, is the default whoever named it, and any other size is one
#' the caller asked for.  The record of a count keeps the value and not who
#' gave it, so the value is all there is to go by.
#'
#' @param x A size, or every size of a ladder (never one size of a longer
#'   ladder).
#' @return \code{TRUE} or \code{FALSE}; \code{FALSE} for \code{NA},
#'   \code{NULL} or anything not numeric.
#' @keywords internal
#' @noRd
.size_is_default <- function(x) {
  if (!is.numeric(x) || !length(x) || anyNA(x)) return(FALSE)
  x <- sort(as.numeric(x), decreasing = TRUE)
  if (length(x) == 1L) x == .OBS_PER_CELL_DEFAULT
  else length(x) == length(.OBS_PER_CELL_LADDER) && all(x == .OBS_PER_CELL_LADDER)
}


#' Where a size came from, in the words of a print
#'
#' @param x A size.
#' @return \code{", the default"} or \code{" asked"}, to follow the size in
#'   a line (\code{.size_is_default()}).
#' @keywords internal
#' @noRd
.size_source_text <- function(x) if (.size_is_default(x)) ", the default" else " asked"


#' The finest level of a ladder of sizes
#'
#' The count the finest size gives, held to the most centres k-means can
#' place.  It needs the rows and the sizes alone, so the guards on the cost
#' of a ladder of sizes read it before anything is estimated;
#' \code{.size_ladder()} returns the same number as its \code{ceiling}.
#'
#' @param n The rows a size divides.
#' @param sizes Rows per cell.
#' @param cap The most centres k-means can place.
#' @return One integer, 2 or more.
#' @keywords internal
#' @noRd
.finest_level <- function(n, sizes, cap)
  as.integer(min(.count_at(n, min(sizes)), max(2L, as.integer(cap))))


#' The levels of a ladder of sizes, its verdict, and what is said of it
#'
#' The level of a size \code{s} is the count \code{.count_at()} gives for it,
#' held to the most centres k-means can place.  The finest size takes the
#' part \code{min_cell_n} has on the automatic ladder: it sets the ceiling,
#' \code{supported} and the warning.  One event raises one warning, and
#' the sizes held for the same reason raise one between them.
#' \describe{
#'   \item{Fewer than two cells of the finest size, or one distinct
#'     location}{\code{spatialkit_not_supported}; the ladder is the one level
#'     of 2 cells and \code{supported} is \code{FALSE}.  Nothing else is
#'     raised.}
#'   \item{A coarser size gives fewer than two cells}{Given as a number: its
#'     level is 2, with \code{spatialkit_size_not_reached}.  From
#'     \code{"auto"}: the size is dropped and nothing is said, since the
#'     caller did not ask for it.}
#'   \item{A size asks for more cells than can be placed}{Its level is the
#'     most that can, with \code{spatialkit_size_not_reached}.}
#'   \item{The range floor is above the finest level}{
#'     \code{spatialkit_not_supported}, as on the automatic ladder.}
#' }
#'
#' @param sizes Rows per cell, largest first, without repeats.
#' @param sizes_auto Whether they came from \code{obs_per_cell = "auto"}.
#' @param n The rows a size divides: those with a response, or every point.
#' @param n_points,n_distinct The layer's points and its distinct locations.
#' @param cap The most centres k-means can place on them.
#' @param floor_raw The range floor, a double (2 without a range).
#' @param range_eff The range it came from, for the message.
#' @param support_what,rows_carry What \code{n} counts and what a counted row
#'   carries, in the words of the messages.
#' @return A list: \code{levels} (sorted, distinct), \code{size_levels} (the
#'   level of each size, named by size; \code{NA} for a size dropped),
#'   \code{ceiling} (the finest level), \code{ceiling_from}, \code{supported}
#'   and \code{too_few}.
#' @keywords internal
#' @noRd
.size_ladder <- function(sizes, sizes_auto, n, n_points, n_distinct, cap, floor_raw,
                         range_eff, support_what, rows_carry) {
  cap    <- as.integer(cap)
  wanted <- round(n / sizes)                 # the cells each size asks for
  s_min  <- sizes[length(sizes)]
  want   <- wanted[length(sizes)]            # of the finest size
  too_few   <- min(want, cap) < 2
  supported <- !too_few && floor_raw <= max(2, min(want, cap))
  ceiling_from <- if (cap < 2L) "fewer than two distinct locations"
                  else if (want < 2) "fewer than two cells of the size"
                  else if (want > cap) "distinct locations"
                  else "obs_per_cell"
  size_levels <- pmin(.count_at(n, sizes), max(2L, cap))
  if (!too_few && isTRUE(sizes_auto)) size_levels[wanted < 2] <- NA_integer_
  names(size_levels) <- as.character(sizes)
  levels <- sort(unique(size_levels[!is.na(size_levels)]))
  finest <- max(levels)
  size_text <- function(s) format(s)

  if (too_few && cap < 2L) {
    .warn_classed("spatialkit_not_supported",
                  paste0("resolution_profile(): the %d points sit on %d distinct location%s, ",
                         "so there is no ladder of cell counts to choose from. The profile ",
                         "scores 2 cells so that level is still visible, and `supported` is ",
                         "FALSE. A tessellation needs points at two locations or more."),
                  n_points, n_distinct, if (n_distinct == 1L) "" else "s",
                  data = list(reason = ceiling_from, n = n, min_cell_n = NA_integer_,
                              obs_per_cell = s_min))
  } else if (too_few) {
    # The largest size that still gives two cells: round(n / s) is 2 from
    # n / s = 1.5 up.  Written to two decimals, rounded down.
    most <- floor(n / 1.5 * 100) / 100
    .warn_classed("spatialkit_not_supported",
                  paste0("resolution_profile(): %d %s at obs_per_cell = %s make%s %d cell%s, and ",
                         "it takes two, so there is no cell count of that size. The profile ",
                         "scores 2 cells (%s) so that level is still visible, ",
                         "and `supported` is FALSE. %s"),
                  n,
                  if (n == 1L) sub("^rows", "row", sub("^points$", "point", support_what))
                  else support_what,
                  size_text(s_min), if (n == 1L) "s" else "", as.integer(want),
                  if (want == 1) "" else "s", .per_cell_text(n / 2),
                  if (most < 1)
                    sprintf("Two cells take %s on at least two rows, whatever `obs_per_cell` is.",
                            rows_carry)
                  else sprintf("An `obs_per_cell` of at most %s gives two cells here.",
                               format(most)),
                  data = list(reason = ceiling_from, n = n, min_cell_n = NA_integer_,
                              obs_per_cell = s_min))
  } else {
    # One warning for each reason, naming every size it holds: the sizes
    # held to the same count differ in one number, and seven warnings that
    # say so one size at a time said nothing the one does not.  One size
    # keeps the words it had.  The fields `obs_per_cell` and `wanted` are
    # vectors, one element a size, in the order of the ladder.
    sizes_text <- function(j) .and_text(vapply(sizes[j], size_text, character(1)))
    asks_text  <- function(j) {
      w <- as.integer(wanted[j])
      if (min(w) == max(w)) sprintf("%d cells each", min(w))
      else sprintf("%d to %d cells", min(w), max(w))
    }
    few <- which(wanted < 2 & !isTRUE(sizes_auto))
    many <- which(!(wanted < 2 & !isTRUE(sizes_auto)) & wanted > cap)
    if (length(few) == 1L)
      .warn_classed("spatialkit_size_not_reached",
                    paste0("resolution_profile(): obs_per_cell = %s on %d rows is fewer ",
                           "than two cells; two cells are used (%s)."),
                    size_text(sizes[few]), n, .per_cell_text(n / 2),
                    data = list(obs_per_cell = sizes[few], wanted = as.integer(wanted[few]),
                                used = 2L, reason = "fewer than two cells"))
    else if (length(few) > 1L)
      .warn_classed("spatialkit_size_not_reached",
                    paste0("resolution_profile(): obs_per_cell = %s on %d rows are each fewer ",
                           "than two cells; two cells are used for each (%s)."),
                    sizes_text(few), n, .per_cell_text(n / 2),
                    data = list(obs_per_cell = sizes[few], wanted = as.integer(wanted[few]),
                                used = 2L, reason = "fewer than two cells"))
    # With no location repeated the bound is one short of the points, which
    # stats::kmeans() needs.
    place_on <- if (n_distinct < n_points)
      sprintf("the layer's %d distinct locations", n_distinct)
    else sprintf("%d points", n_points)
    if (length(many) == 1L)
      .warn_classed("spatialkit_size_not_reached",
                    paste0("resolution_profile(): obs_per_cell = %s asks for %d cells, more ",
                           "than k-means can place on %s; %d cells are used (%s)."),
                    size_text(sizes[many]), as.integer(wanted[many]), place_on,
                    cap, .per_cell_text(n / cap),
                    data = list(obs_per_cell = sizes[many], wanted = as.integer(wanted[many]),
                                used = cap, reason = "more cells than can be placed"))
    else if (length(many) > 1L)
      .warn_classed("spatialkit_size_not_reached",
                    paste0("resolution_profile(): obs_per_cell = %s ask for %s, more than ",
                           "k-means can place on %s; %d cells are used for each (%s)."),
                    sizes_text(many), asks_text(many), place_on,
                    cap, .per_cell_text(n / cap),
                    data = list(obs_per_cell = sizes[many], wanted = as.integer(wanted[many]),
                                used = cap, reason = "more cells than can be placed"))
    # Where the finest size asks for more cells than k-means can place, the
    # finest level is the most it can, and the warning names that bound: it
    # said "60 points at obs_per_cell = 3 support at most 5 ... the 5 cells
    # that size gives" of a size that asks for 20 on 5 distinct locations.
    held <- want > cap
    held_by <- if (n_distinct < n_points) "the distinct locations allow"
               else "k-means can fit to the points"
    if (!supported)
      .warn_classed("spatialkit_not_supported",
                    paste0("resolution_profile(): cells no wider than the autocorrelation ",
                           "range (%s) would need at least %.0f of them, but %s. The data ",
                           "cannot support a tessellation that respects their own ",
                           "correlation structure; the profile scores %s so ",
                           "the cost of each level is still visible."),
                    .fmt_len(range_eff), floor_raw,
                    if (held)
                      sprintf(paste0("obs_per_cell = %s asks for %d cells of the %d %s, and ",
                                     "k-means can place at most %d on %s"),
                              size_text(s_min), as.integer(want), n, support_what, cap, place_on)
                    else sprintf("%d %s at obs_per_cell = %s support at most %d",
                                 n, support_what, size_text(s_min), finest),
                    if (length(levels) == 1L && held) sprintf("the %d cells %s", levels, held_by)
                    else if (length(levels) == 1L) sprintf("the %d cells that size gives", levels)
                    else if (held)
                      sprintf("the %d to %d cells the sizes give, the finest held to the %d %s",
                              min(levels), max(levels), finest, held_by)
                    else sprintf("the %d to %d cells the sizes give", min(levels), max(levels)),
                    data = list(reason = "floor above ceiling", n = n,
                                min_cell_n = NA_integer_, obs_per_cell = s_min))
  }
  list(levels = levels, size_levels = size_levels, ceiling = finest,
       ceiling_from = ceiling_from, supported = supported, too_few = too_few)
}


#' The most point-to-centre comparisons a fit at a fixed size may make
#'
#' @return \code{getOption("spatialkit.fit_work_max")}, or
#'   \code{.FIT_WORK_MAX} when the option is not set.  A value that is not
#'   one number is an error and not a silent return to the default.
#' @keywords internal
#' @noRd
.fit_work_max <- function() {
  lim <- getOption("spatialkit.fit_work_max", .FIT_WORK_MAX)
  if (!is.numeric(lim) || length(lim) != 1L || is.na(lim) || lim < 0)
    stop("options(spatialkit.fit_work_max = ) must be a single number of comparisons, ",
         "0 or more; got ", .got_text(lim), ".", call. = FALSE)
  as.numeric(lim)
}


#' Stop before partition fits that compare too many points with centres
#'
#' On a ladder of sizes the count of cells grows with the rows, so a step
#' that compares every point with every centre is quadratic in the rows.
#' Which fits have such a step:
#' \describe{
#'   \item{kind \code{"kmeans"}, either starting rule}{\code{stats::kmeans()}
#'     compares points with centres in every pass, and a k-means++ start
#'     makes one pass over the points per centre.}
#'   \item{kind \code{"density"} from k-means++ starts, with \pkg{FNN}}{The
#'     passes use a kd-tree; the start makes one draw per centre over all the
#'     locations.}
#'   \item{kind \code{"density"} without \pkg{FNN}}{Every pass compares every
#'     location with every centre, and a start takes up to \code{iter_max}
#'     passes: the count is that worst case.}
#'   \item{kind \code{"density"} from random starts, with \pkg{FNN}}{None,
#'     and no work is counted.}
#' }
#' The work is the points times the cells of the finest level times the
#' starts, times \code{iter_max} in the third case.
#'
#' @param n_points The rows the centres are fitted to.
#' @param cells The finest level.
#' @param nstart Number of starts, as resolved.
#' @param part The partition record: \code{kind} and \code{init}.
#' @param iter_max The iteration limit of a start.
#' @param use_fnn Whether \pkg{FNN} is used.  Evaluated for the kind
#'   \code{"density"}, and for the kind \code{"kmeans"} only when the call
#'   stops.
#' @return \code{NULL}, invisibly; an error of class
#'   \code{spatialkit_work_limit} when the work is above
#'   \code{.fit_work_max()}, with \code{work}, \code{limit}, \code{what}
#'   (\code{"partition fit"}), \code{kind}, \code{init}, \code{nstart} and
#'   \code{fnn}.
#' @keywords internal
#' @noRd
.fit_guard <- function(n_points, cells, nstart, part, iter_max, use_fnn) {
  density <- identical(part$kind, "density")
  # `use_fnn` is read here for the density kind alone, whose count depends on
  # it.  For the kind "kmeans" it is read only when the call stops, for the
  # condition's `fnn`, so a k-means profile that passes has not asked.
  slow <- density && !isTRUE(use_fnn)
  if (density && !slow && identical(part$init, "random")) return(invisible(NULL))
  passes <- if (slow) as.numeric(iter_max) else 1
  work   <- as.numeric(n_points) * as.numeric(cells) * as.numeric(nstart) * passes
  limit  <- .fit_work_max()
  if (!(work > limit)) return(invisible(NULL))
  fnn <- isTRUE(use_fnn)
  one <- identical(as.integer(nstart), 1L)
  with <- if (density && !fnn)
    sprintf("%d start%s of up to %d pass%s each", as.integer(nstart), if (one) "" else "s",
            as.integer(iter_max), if (identical(as.integer(iter_max), 1L)) "" else "es")
  else sprintf("%d %s%s start%s", as.integer(nstart), if (density) "density-weighted " else "",
               if (identical(part$init, "random")) "random" else "k-means++",
               if (one) "" else "s")
  # The random starts of the density kind have no such step only with FNN,
  # which installs with spatialkit: where it could not be loaded the way on
  # says to reinstall it first.
  nums <- .count_text(c(work, limit))
  msg <- sprintf(paste0("resolution_profile(): fitting %d cells to %d rows with %s is %s ",
                        "point-to-centre comparisons, above the limit of %s ",
                        "(options(spatialkit.fit_work_max = )). Ways on: fewer starts ",
                        "(`nstart`), which keep the best of fewer; a coarser `obs_per_cell`; ",
                        "partition = \"density\" with init = \"random\", which has no step ",
                        "that compares every point with every centre and leaves a cell without ",
                        "a point more often%s; or a higher limit."),
                 as.integer(cells), as.integer(n_points), with, nums[1L], nums[2L],
                 if (fnn) "" else paste0(" (it needs FNN, which installs with spatialkit and ",
                                         "could not be loaded: reinstall it)"))
  stop(errorCondition(msg, class = "spatialkit_work_limit", call = NULL,
                      work = work, limit = limit, what = "partition fit",
                      kind = part$kind, init = part$init, nstart = as.integer(nstart),
                      fnn = fnn))
}


#' The estimate's numbers at one level of a profile
#'
#' Each scored row of the layer goes to its nearest centre, which is the
#' Voronoi cell the seeding functions hand on and \code{build_tessellation()}
#' draws.  Centres that hold no scored row are dropped and the rest numbered
#' in the order of their centres.  Then the engine gives the numbers
#' (\code{.pool_fit()}).  The cluster vector of the fit is not read: on a
#' subsample it covers the subsample only, and a start cut off at its
#' iteration limit can leave a row outside its nearest centre's cell.
#'
#' @param xy Two-column matrix of the scored rows' coordinates.
#' @param y Their values.
#' @param centres Two-column matrix of the level's centres.
#' @param estimate \code{"mean"} or \code{"pooled"}.
#' @param use_fnn Whether \pkg{FNN} is used.  The numbers are the same
#'   without it.
#' @param cache The environment the levels of one profile share for the
#'   nearest other location of a location.
#' @return A list: \code{cells} (the cells that hold a scored row),
#'   \code{scored_per_cell} (rows over those cells), \code{loo} and
#'   \code{loo_se} (the leave-one-out error of the estimate and its standard
#'   error over rows), \code{share_alone} (the share of rows that are the
#'   only scored row of their cell), \code{own_weight} (the median own weight
#'   of a pooled value; \code{NA} under plain means and for a constant
#'   column), \code{sigma2}, \code{tau2} (\code{NA} under plain means) and
#'   \code{f_p}.
#' @keywords internal
#' @noRd
.estimate_at_level <- function(xy, y, centres, estimate, use_fnn, cache) {
  N  <- length(y)
  g  <- .nearest_centre(xy[, 1L], xy[, 2L], centres[, 1L], centres[, 2L], use_fnn)
  u  <- sort(unique(g))
  gi <- match(g, u)
  K  <- length(u)
  fit <- .pool_fit(y, gi, K, xy, want = estimate, use_fnn = use_fnn, cache = cache,
                   caller = "resolution_profile")
  pooled <- identical(estimate, "pooled")
  list(cells = K, scored_per_cell = N / K,
       loo    = if (pooled) fit$loo_pooled else fit$loo_mean,
       loo_se = if (pooled) fit$loo_pooled_se else fit$loo_mean_se,
       share_alone = sum(fit$n == 1L) / N,
       own_weight  = if (pooled && !isTRUE(fit$constant)) stats::median(fit$w) else NA_real_,
       sigma2 = fit$sigma2, tau2 = if (pooled) fit$tau2 else NA_real_, f_p = fit$f_p)
}


#' Score candidate cell counts on several criteria
#'
#' Scores candidate numbers of cells (levels) for a layer of points, so that
#' the count chosen, by \code{\link{select_resolution}()} or by eye, can be
#' defended with the whole profile in place of one criterion's optimum.
#'
#' Called with a numeric response, no predictors and none of
#' \code{levels}, \code{n_levels}, \code{min_cell_n}, \code{sample_n} or
#' \code{range_floor}, the profile is one level: the count that gives 4.5
#' rows per cell (\code{obs_per_cell = "auto"}), scored for pooled values
#' (\code{estimate = "auto"}) by the leave-one-out error \code{loo}, with
#' no variogram fitted (\code{sac = "auto"}), in cells of the density kind
#' (\code{partition = "density"}) kept from 3 k-means++ starts
#' (\code{nstart = NULL}).  \code{cp} and \code{reliability} need the
#' variogram and \code{elbow} needs a curve, so the three are \code{NA}
#' there; \code{moran_z} is computed.  \code{\link{select_resolution}()}
#' reads the count off it by the size.
#'
#' Any of those five ladder arguments, \code{obs_per_cell = NULL}, or a
#' call with no estimate (no response, \code{predictor_vars}, or a logical
#' or wholly missing response) gives a ladder of counts (see "The ladder
#' and its bounds").  At every level the profile then scores the
#' within-cluster sum of squares of the coordinates and its elbow, Mallows'
#' \eqn{C_p} of the piecewise-constant approximation of the response by
#' cell means, Moran's \eqn{z} of the cell means and their reliability, and,
#' with an estimate, the leave-one-out error of the cell value.  Mallows
#' (1973) presents \eqn{C_p} itself as a display of the bias-variance
#' trade-off across candidates, and the profile is that display, with the
#' other criteria alongside.
#'
#' \code{print()} gives a header that states the ladder and its bounds, the
#' variogram (or why none was fitted), what was scored and on how many
#' starts, what one cell for the whole layer scores, the estimate, whether
#' the WSS curve has an elbow and, under \code{select_on = "split"}, the
#' rows of each half; then the table, one row per level, at \code{digits}
#' significant digits.
#'
#' @section The partition:
#' The cells at every level are the Voronoi cells of a set of centres: a
#' point belongs to the centre nearest to it.  \code{partition} says what the
#' centres minimise, and every level of the ladder is built with the same
#' kind.
#' \describe{
#'   \item{\code{"kmeans"}}{The sum, over the points, of the
#'     squared distance to the nearest centre.  The centres follow the square
#'     root of the point density.  The cells are compact, smaller where the
#'     points are dense and larger where they are sparse, and a cell in a
#'     dense place holds several times the points of a cell in a sparse
#'     place.}
#'   \item{\code{"density"} (default)}{The same sum with each point weighted
#'     by its local density to the power \code{density_power}.  The local
#'     density at a point is the number of points in the disc that reaches
#'     its \code{density_k}-th nearest neighbour, over the area of that disc.
#'     With \code{density_power = 1} the centres follow the point density
#'     itself.  The cells are compact: many small ones where the points are
#'     dense, a few large ones where they are sparse.  They hold about the
#'     same number of points each once there are more cells than dense
#'     places (clusters of points).  With fewer cells than dense places a
#'     cell takes in whole clusters, large and small, and the counts are
#'     about as uneven as under \code{"kmeans"}.  \code{density_power = 0}
#'     weights every point alike, which is the objective of
#'     \code{"kmeans"}; a power above 1 goes past equal counts and gives the
#'     cells of dense places fewer points than those of sparse places.}
#' }
#' A ladder starts at 2 cells, so its low levels are usually below the
#' number of dense places, and the columns \code{cell_n_min} and
#' \code{cell_n_median} show where the two kinds part.
#'
#' The density kind is the default.  The default size, 4.5 rows per cell,
#' puts the count above the number of dense places on a layer whose
#' clusters hold more than a few observations each, so the default kind and
#' the default count go together.  A coarse ladder the caller sets (with
#' \code{levels}, large sizes, or the low levels of the automatic ladder)
#' may not, and at those levels the density kind does not even the counts.
#' \code{partition = "kmeans"} gives plain k-means cells, from 25 k-means++
#' starts unless \code{nstart} says otherwise.
#'
#' \code{init} says how each of the \code{nstart} starts is drawn before it
#' is refined; the best start is kept.  \code{"kmeans++"} draws the centres
#' one at a time, each a point taken in proportion to its squared distance
#' from the centres already drawn (times its weight, under
#' \code{"density"}), which spreads the start over the points.
#' \code{"random"} draws \code{k} distinct locations at random, as
#' \code{\link[stats]{kmeans}()} does.
#'
#' A start of the kind \code{"kmeans"} is refined by
#' \code{\link[stats]{kmeans}()} (Hartigan and Wong), for at most 50
#' iterations from a k-means++ start and 100 from a random one.  A start of
#' the kind \code{"density"} is refined by Lloyd's iteration, for at most 100
#' steps: each point goes to its nearest centre, each centre moves to the
#' weighted mean of its points, and a centre left without a point stays
#' where it is.  \code{iter_max} sets another limit.  The start with the
#' lowest sum is kept (under the density kind a later start replaces an
#' earlier one only when its sum is lower by more than one part in ten
#' million, so of starts whose sums agree to rounding the first is kept), and
#' a kept start that was cut off at the limit is reported (see
#' "Conditions"): its centres are those of the last step.  A large layer can
#' need more steps than the default limit.
#'
#' The density kind depends on the points alone.  It works on the distinct
#' locations in coordinate order (see below for first coordinates equal but
#' for their last bits), so the order of the rows does not matter.  Its
#' tolerances do not depend on the unit of the coordinates: the neighbour
#' distance is not taken below a millionth of the extent of the points (the
#' diagonal of their bounding box), the iteration stops when no centre moves
#' by \eqn{10^{-12}} of it, and the tie rules below are fractions of the
#' extent or of the quantities they compare.  On gridded locations many
#' points are equally near two neighbours or two centres, and the last bits
#' of the coordinates, which move with the unit and the origin, would settle
#' those ties.  So squared distances within one part in ten million of each
#' other count as equal, a tie between neighbours goes to the lower first
#' coordinate and then the lower second, a tie between centres goes to the
#' lower-numbered one (between centres a squared distance ties with the least
#' when it is no more than the square of the least distance lengthened by a
#' margin, plus one part in ten million of the least squared distance; the
#' margin is one part in 1e10 of the largest coordinate of the centres, at
#' most a millionth of the diagonal of their bounding box and at least four
#' times the spacing of doubles at that coordinate), first coordinates
#' within that part of the extent count as equal when the rows and the
#' locations are put in order, and so do weights within that part of each
#' other when the first k-means++ centre is drawn.  The cells are then the
#' same in another unit or with another origin as long as no coordinate
#' moves by more than about a two-hundred-millionth of the distance between
#' neighbouring locations, but for one case: the margin of the centres grows
#' with their largest coordinate (about 0.46 mm at a UTM northing near
#' 4,550 km, about half a micrometre once the origin lies next to data 5 km
#' across), and the rows are given to the centres in the layer's own
#' coordinates, so a row whose distances to two centres differ by less than
#' the margin with one origin and by more with another goes to the
#' lower-numbered centre with the first and to the nearer with the second.
#' The rounding PROJ leaves when it changes the unit or the false origin,
#' about \eqn{10^{-9}} m, is below that for locations more than about a
#' quarter of a metre apart.  Coordinates rounded more coarsely can give
#' other cells: a lattice at 250 m with its coordinates stored in feet to
#' four decimals does.  Points at one location count as that many points at
#' it and share a cell; the neighbour distance is measured to the
#' \code{density_k}-th nearest \emph{other} location, so it is not zero
#' where locations repeat.  The neighbour searches use \pkg{FNN} when it is
#' installed.  The result is the same without it; the search then takes
#' time that grows with the square of the number of points.
#'
#' The kind \code{"kmeans"} meets the same ties inside
#' \code{\link[stats]{kmeans}()}, which settles them by the last bits of the
#' coordinates and takes no tolerance.  So it is handed the coordinates
#' centred on the middle of their bounding box, divided by its diagonal and
#' rounded to \eqn{2^{-30}} of it (about a billionth); the starts are drawn
#' from those coordinates and ranked by their sums, and the cells it returns
#' are read back in the layer's own coordinates, so the centres, \code{wss}
#' and every column are in its unit.  The rows are put in order as for the
#' density kind.  The cells are then the same in another unit or with
#' another origin unless the change moves a coordinate across the middle of
#' a rounding step, which the rounding PROJ leaves (about \eqn{10^{-9}} m)
#' does more often the smaller the extent.  Distinct locations that would
#' round to one point keep their coordinates unrounded, so they stay
#' distinct.  \code{stats::kmeans()} also settles such ties by the last bits
#' of its own compiled arithmetic, which differ between platforms, so on a
#' layer where ties decide cells the kind \code{"kmeans"} can return other
#' cells on another platform from the same coordinates and \code{seed}, and
#' with them every column read off the cells.
#'
#' The columns keep their meaning under \code{"density"}, because each is
#' read off the cells and not off the way they were drawn.  \code{wss} is the
#' within-cell sum of squares of the coordinates with every point counted
#' once, taken about each cell's mean, so \code{wss} and \code{elbow}
#' compare between kinds; the weighted sum the centres minimise is kept in
#' \code{attr(, "partition")$objective}, and \code{wss_spread} is its spread
#' over the starts.  \code{cp}, \code{moran_z} and the test against one cell
#' need cells drawn without the response, which both kinds give.
#' \code{reliability} is computed for square cells of the level's average
#' area and count and never reads the cells, so it is the same number under
#' either kind.  The \code{elbow} is found more readily under
#' \code{"density"} where the points cluster: once each cluster has its
#' centres, further centres go into the clusters, the sparse ground between
#' them keeps its sum of squares, and the curve flattens.
#'
#' A profile of the density kind, or of either kind from random starts,
#' carries \code{attr(, "partition")}, and
#' \code{\link{select_resolution}()}, the seeding functions and
#' \code{\link{build_tessellation}()} hand that record on with the cells
#' (see "Value").  A result with no such record was built by plain k-means:
#' from k-means++ starts when it comes from a profile, and from random
#' starts when a seeding function fitted it.
#'
#' @section The ladder and its bounds:
#' This is the ladder of a call that sets \code{levels}, \code{n_levels},
#' \code{min_cell_n}, \code{sample_n} or \code{range_floor}, or passes
#' \code{obs_per_cell = NULL}, and of a call with no estimate: one without
#' a response, with \code{predictor_vars}, or with a logical or wholly
#' missing response.  Cells are clusters of the (projected)
#' coordinates of the kind \code{partition} names, fitted at each level as
#' the best of \code{nstart} k-means++ starts (see
#' \code{\link{determine_optimal_levels}} for why) unless \code{init} says
#' otherwise (see "The partition").  Levels are spaced
#' logarithmically, because cell diameter scales as \eqn{L^{-1/2}}: a unit
#' step wastes fits at large \eqn{L} and starves resolution at small.  The
#' ladder runs from 2 to a ceiling the data impose.  The ceiling is
#' \code{floor(n / min_cell_n)}: cells with fewer than \code{min_cell_n}
#' rows on average have too little support.  With a \code{response_var},
#' \eqn{n} is the number of rows of the layer (not of the subsample) that
#' are scored: those with a response and, with \code{predictor_vars}, every
#' predictor, since the cell means the criteria read are built from those
#' rows alone.  \code{ceiling_from} is then \code{"min_cell_n (rows with a
#' response)"} when some rows are not scored (the label is the same when it
#' is a predictor they lack), and a warning of class
#' \code{spatialkit_response_ceiling} gives both counts and names the bound
#' in force.  Without a
#' \code{response_var}, or when no row has a response, \eqn{n} is every
#' point.  The ceiling is also held to the number of distinct locations, one
#' cell on each, and to one short of the number of points, which
#' \code{stats::kmeans()} needs.  The count \eqn{n / L} is the rows per cell
#' only when the scored rows are spread over the whole extent.
#' Where they sit in one part of it, the cells elsewhere hold none and the
#' occupied cells hold more than \eqn{n / L}, so the ceiling is lower than
#' those cells need: \code{cells_resp} and \code{cell_resp_mean} give the
#' cells that hold a scored row and the scored rows per such cell at each
#' level (of the subsample, when the cells are fitted to one), and
#' profiling the scored rows alone bounds the ladder by the area they
#' cover.
#'
#' When fewer than two cells meet \code{min_cell_n}
#' (\code{floor(n / min_cell_n) < 2}), or the layer has one distinct
#' location, there is no ladder: the profile scores two cells so that level
#' is still visible (or the \code{levels} asked for, as given),
#' \code{supported} is \code{FALSE}, \code{ceiling_from}
#' is \code{"fewer than two supported cells"} (or \code{"fewer than two
#' distinct locations"}) and a warning of class
#' \code{spatialkit_not_supported} names both numbers.
#'
#' \code{min_cell_n} sets the ceiling of this ladder.  It is a mean number
#' of rows per cell and not a minimum: a cell of a level at the ceiling can
#' hold fewer (\code{cell_n_min}).  It is floored to a whole number, so 4.5
#' is read as 4.  With \code{levels} it does not choose the levels scored,
#' and it still sets \code{bounds$ceiling}, \code{supported} and the
#' \code{spatialkit_not_supported} warning.
#'
#' The range floor is \code{ceiling(area / range^2)} when an autocorrelation
#' range is available: cells wider than the range average over more than one
#' patch of the field.  It is reported in the bounds and the print, and by
#' default it is not applied: the ladder starts at 2.  When the layer
#' supports the floor and it lies between the ladder's ends, the floor is
#' one of the ladder's levels all the same (so the ladder can have one more
#' level than \code{n_levels}): \code{select_resolution(criterion =
#' "reliability")} reads from the floor up and returns the floor itself, not
#' the next level the spacing happened to put above it.  The range is an
#' estimate, and a response with no spatial structure can still be given
#' one, so a ladder started at the floor can leave out the coarse counts
#' such a response supports.  \code{range_floor = TRUE} starts the ladder
#' at the floor when the layer supports it and it lies below the ceiling.
#' When
#' the floor exceeds the ceiling the data cannot support a tessellation
#' that respects their own correlation structure; that is reported as a
#' finding (a warning of class \code{spatialkit_not_supported}, and
#' \code{attr(x, "bounds")$supported} is \code{FALSE}) and the ladder runs
#' from 2 to the ceiling (or the \code{levels} asked for are scored, as
#' given), so the profile still shows what each level costs.
#' A floor equal to the ceiling would leave one level and nothing to compare
#' it with, so that ladder starts at 2 as well.  On a layer larger than
#' \code{sample_n} the ceiling is also held to half the subsample's scored
#' rows (two per cell, the least a fitted cell can be scored on; half the
#' subsample without a response); \code{ceiling_from} is then
#' \code{"sample_n"}, a floor above that raises a warning of class
#' \code{spatialkit_floor_above_ceiling} with a request to raise
#' \code{sample_n}, and it does not make \code{supported} \code{FALSE}.
#'
#' The floor moves with the range estimate, and the ceiling with \eqn{n}.
#' To compare profiles of similar data (the folds of a cross-validation,
#' say), pass the same \code{levels} to each.  \code{reliability} is the one
#' criterion that still reads the floor: \code{\link{select_resolution}()}
#' holds it to the levels at or above the floor by default, so its pick can
#' differ widely between two such profiles when the floor is supported on
#' one and not on the other; pass \code{range_floor = FALSE}
#' there to read the whole ladder.
#'
#' A ladder that \code{obs_per_cell} sets is a ladder of sizes (see
#' "Observations per cell").  It has one level per size \eqn{s},
#' \code{max(2, round(n / s))} cells, held to the most centres k-means can
#' place: the distinct locations, and one short of the points.  Its centres
#' are fitted to every row.  No subsample is drawn, and \code{n_levels},
#' \code{min_cell_n}, \code{sample_n} and \code{range_floor} are not read.
#' The finest size takes the part \code{min_cell_n} has on the ladder above:
#' \code{bounds$ceiling} is the finest level, and \code{supported} is
#' \code{FALSE} when the finest size gives fewer than two cells or the range
#' floor is above the finest level.  The range floor is reported and not
#' applied.
#'
#' A ladder of sizes under \code{sac = "auto"} fits no variogram, so
#' \code{cp} and \code{reliability} are \code{NA} at every level there, and
#' \code{attr(, "cp_noise")} says why.  \code{sac = NULL}, or a \code{sac} of
#' the caller's own, gives them.  \code{sac = "auto"} and
#' \code{obs_per_cell = "auto"} are the defaults, so the default profile
#' has neither column.
#'
#' @section Observations per cell:
#' \code{obs_per_cell} sets the ladder by a size: the mean number of rows a
#' cell is to hold.  The level of a size \eqn{s} is
#' \code{max(2, round(n / s))} cells, with \eqn{n} the rows the size
#' divides (see the argument).  A size says how many observations a cell
#' value is to stand on, and that is the caller's choice: no criterion makes
#' it.  Under a size neither the cells, which are fitted to the coordinates,
#' nor their number, which is a count of rows, depend on the values of the
#' response.  Under \code{select_resolution(criterion = "loo")} the count
#' does.
#'
#' For pooled values the leave-one-out error tends to keep falling as the
#' cells shrink, so its minimum tends to be the finest size offered, and the
#' end of the ladder would then choose the count (see "How this was
#' checked").  \code{select_resolution(criterion = "size")} therefore sets
#' the count of pooled values from a size, 4.5 unless another is given, and
#' \code{criterion = "loo"} reads the lowest error for plain means.
#'
#' Two columns say what a size leaves a cell value to stand on.
#' \code{share_alone} is the share of the scored rows that are the only
#' scored row of their cell: the plain mean of such a cell is one
#' observation, and its pooled value has the smallest own weight a cell can
#' have.  \code{own_weight} is the median weight a pooled value gives the
#' cell's own mean: at 1 the pooled values are the plain means, and at 0
#' each is the mean of the cell's neighbours.
#'
#' \code{obs_per_cell = "auto"}, the default, is resolved against the other
#' ladder arguments, in this order.  Whether the caller supplied an argument
#' is what counts, so a value a wrapper passes on counts as supplied.
#' \enumerate{
#'   \item With \code{levels}, \code{"auto"} is \code{NULL}: the levels are
#'     scored as given.  A numeric \code{obs_per_cell} beside \code{levels}
#'     is an error, since each sets the ladder.
#'   \item With \code{n_levels}, \code{min_cell_n}, \code{sample_n} or
#'     \code{range_floor} supplied, \code{"auto"} is \code{NULL}: those
#'     arguments describe the ladder of "The ladder and its bounds", and the
#'     caller gets it, with the estimate's columns when there is an
#'     estimate.
#'   \item Otherwise \code{"auto"} is 4.5 when the estimate is
#'     \code{"pooled"}, the seven sizes 18, 12, 9, 6, 4.5, 3 and 2 when it
#'     is \code{"mean"}, and \code{NULL} without an estimate.
#'   \item A numeric \code{obs_per_cell} beside \code{n_levels},
#'     \code{min_cell_n}, \code{sample_n} or \code{range_floor = TRUE} sets
#'     the ladder, with a warning of class \code{spatialkit_ladder_unused}
#'     that names the arguments that are not read.
#' }
#'
#' On a ladder of sizes the centres are fitted to every row and the count of
#' cells grows with the rows, so a step that compares every point with every
#' centre grows with the square of the rows.  \code{partition = "kmeans"}
#' has such a step in every pass and in a k-means++ start.  \code{partition
#' = "density"} has it in a k-means++ start and, without \pkg{FNN}, in every
#' pass; with \pkg{FNN} and \code{init = "random"} it has none.  The profile
#' stops before any fit, with an error of class
#' \code{spatialkit_work_limit}, when the points times the cells of the
#' finest level times \code{nstart} (times \code{iter_max} for the density
#' kind without \pkg{FNN}) is above
#' \code{getOption("spatialkit.fit_work_max", 1e10)}.  The message names the
#' ways on: fewer starts, which keep the best of fewer; a coarser size;
#' \code{partition = "density"} with \code{init = "random"}, which leaves a
#' cell without a point more often (see \code{spatialkit_empty_cells} under
#' "Conditions") and, where \pkg{FNN} could not be loaded, needs it
#' reinstalled first; or a higher limit.  The work and the limit are written
#' in full, so that a work just above the limit does not print as the limit.
#' The limit counts the finest level, and a ladder of several sizes fits
#' every one of its levels.  At the default size the work grows with the
#' square of the rows, and a call just below the limit runs for a long time
#' and prints nothing while it runs.  \link{spatialkit-options} describes
#' both limits.
#'
#' Without \pkg{FNN} the density kind also finds its weights by comparing
#' every pair of distinct locations.  A profile on a ladder of sizes stops,
#' with the same class, when the square of their number is above
#' \code{getOption("spatialkit.exact_pairs_max", 2e9)}, which is about
#' 44,700 locations.  The result of every search is the same with and
#' without the package.  \code{moran_i} and \code{moran_z} need \pkg{FNN}
#' and \pkg{Matrix} at a level where more than 5,000 cells hold a scored
#' row.  Without them a ladder of sizes has \code{NA} in both columns
#' there, with a warning of class \code{spatialkit_moran_skipped}, and so
#' does a ladder set any other way (see "Conditions").
#' At a level of up to 5,000 such cells, when either package is missing, the
#' neighbour weights of the cell means are held as a dense matrix of cells
#' by cells.
#'
#' @section The criteria:
#' \code{select_resolution()} reads \code{cp} by default on a profile
#' without an estimate; on one with an estimate it reads the size (pooled
#' values) or \code{loo} (plain means).  \code{reliability}
#' needs a variogram range and is \code{NA} without one; \code{elbow} is
#' \code{NA} unless the points cluster; and \code{moran_z} is a diagnostic
#' of the cell means, which no function reads as a count rule by default.
#' With an \code{estimate} the profile has a fifth column, \code{loo}, which
#' is the last entry.  Each entry below says what the column measures and
#' what it returns.
#' \describe{
#'   \item{\code{elbow}}{How far the WSS curve sags below a power law: on
#'     log-log axes, \eqn{\log} WSS below the straight line from \eqn{k = 1}
#'     (the total sum of squares) to the last level, in natural-log units
#'     (larger is better).  Points with no cluster structure have a WSS close
#'     to \eqn{c/k}, which is straight on those axes, so the column is
#'     \code{NA} at every level unless the largest sag reaches
#'     \eqn{\log 1.25}, and the print says there is no elbow (the rule is
#'     given in
#'     \code{\link{determine_optimal_levels}}).  The
#'     classical chord on linear axes found a "knee" on such a layer anyway,
#'     at about \eqn{\sqrt{L_{first} L_{last}}}, where the ladder's ends put
#'     it.  A level whose WSS is 0 (to within \eqn{10^{-12}} of the total),
#'     one cell on every distinct location, which the ladder reaches when
#'     locations repeat, is left out of the line; when the other levels have
#'     no elbow, that fall to zero is the elbow, and its sag is measured with
#'     the WSS floored at \eqn{10^{-12}} of the total, which puts it far
#'     above any other level's.  Geometry only; it knows nothing of the
#'     response.  It is \code{NA} unless the points cluster, and where they
#'     do it names the number of clusters, which is usually the first level
#'     or two of the ladder.}
#'   \item{\code{cp}}{Mallows' \eqn{C_p} of the piecewise-constant
#'     approximation of the response (or of its OLS residuals on
#'     \code{predictor_vars}) by cell means: \eqn{RSS(L)/n + 2 \tau^2 L / n},
#'     with \eqn{\tau^2} the nugget of the fitted variogram (lower is better).
#'     It estimates the error of re-measuring the sampled sites: each scored
#'     row observed again at its own location, with fresh noise of variance
#'     \eqn{\tau^2}, and predicted by the mean of its cell.  For an
#'     observation at a new location the penalty needs the spread of the
#'     field inside a cell as well, which the nugget leaves out.  This
#'     \eqn{\tau^2} is the nugget, the noise of one measurement; it is not
#'     the \code{tau2} of a pooled value, which is the mean squared distance
#'     between a cell's level and its target.  When the
#'     cells are fitted to a subsample of \eqn{m} of the
#'     \eqn{N} points with a response, the penalty is split between the two:
#'     \eqn{RSS(L)/m + \tau^2 L_m / m + \tau^2 L / N}, where the first two
#'     terms estimate the approximation error from the subsample (adding back
#'     the optimism of its own cell means, over the \eqn{L_m} cells its scored
#'     points fall in) and the last is the variance of cell means built from
#'     all \eqn{N}, which is what the tessellation will carry.  With no
#'     subsample it is the formula above.  Where some points have no
#'     response, \eqn{L} in that last term counts the cells that hold one
#'     with a response, since the others carry no mean.
#'     On a smooth field with little noise the approximation keeps improving
#'     as cells shrink and the penalty is too small to stop it, so the
#'     minimum of \eqn{C_p} is the support ceiling and \code{min_cell_n} is
#'     what is choosing; \code{select_resolution()} says so when that
#'     happens.  \eqn{C_p} has an interior minimum when the nugget is a
#'     large share of the sill.  A nugget of 0, or
#'     of at most \eqn{10^{-4}} of the sill, which
#'     \code{\link{estimate_sac_range}()} marks as \code{nugget_at_bound}, is
#'     the fit's lower bound and not an estimate, and as \eqn{\tau^2} it would
#'     leave no penalty, so that \eqn{C_p} would descend to the ceiling
#'     whatever the field: \eqn{C_p} does not take it.  When the variogram
#'     gives no nugget (none was fitted, its nugget is at that bound, its fit
#'     has no minimum inside the ranges searched, its range is below the
#'     shortest lag, it found no spatial structure, or \code{sac} is a range
#'     alone), \eqn{\tau^2} is Mallows' own choice instead: the residual mean
#'     square \eqn{RSS / (m - L_m)} of the finest level whose cells hold at
#'     least two scored rows on average.  It counts the structure within
#'     those cells as noise too, so on average it is no smaller than the
#'     nugget and errs towards fewer cells.  When no level's cells hold that
#'     many, or the finest that does has a residual mean square of 0 to
#'     within the rounding of the values scored (as when each of its cells
#'     holds one location whose rows carry one value), \code{cp} is
#'     \code{NA} at every level, as it is for a
#'     constant response, which the profile warns about.  Whatever its source,
#'     \eqn{\tau^2} is held to the semivariance of nearest-neighbour pairs the
#'     variogram carries (\code{attr(sac, "short_lag_semivariance")}, see
#'     \code{\link{sac_nugget}}): a semivariance does not fall as the lag
#'     shrinks, so it bounds the nugget from above, and a larger
#'     \eqn{\tau^2} is contradicted by the closest pairs and stops \eqn{C_p}
#'     early.  A semivariance of 0 holds nothing.  When \eqn{\tau^2} is not
#'     the nugget as it stands, a warning of class \code{spatialkit_cp_noise}
#'     says where it came from, and \code{attr(, "cp_noise")} records the
#'     source and, when the semivariance held it, the number it replaced.
#'     Its minimum is often a bound, the support ceiling when the nugget is a
#'     small share of the sill, and \code{select_resolution()} then names the
#'     bound in \code{edge}.  The
#'     same formula at one cell,
#'     with the total sum of squares as its RSS, is kept in
#'     \code{attr(, "one_cell")}, with the p-value at every level of the F
#'     test of that level's cell means against one mean.  A level has to
#'     beat one cell: \code{select_resolution()} returns
#'     \code{structured = FALSE} when \eqn{C_p} at one cell is within
#'     \code{tol} of the optimum, or when the cell means at the optimum
#'     differ from one mean by no more than chance allows, because one mean
#'     for the whole layer then predicts as well as the cells and the count
#'     is not identified (see \code{\link{select_resolution}} for the
#'     rule).}
#'   \item{\code{moran_z}}{A diagnostic of the cell means: the standardised
#'     deviate of Moran's I on the cell
#'     means, or with \code{predictor_vars} on the residuals of the cell
#'     means regressed on the cell-mean predictors, over the 8 nearest
#'     neighbours of each cell.  It tests whether neighbouring cell means
#'     are independent.  It does not measure what the cells leave
#'     unexplained, and it does not say how well they represent the
#'     response.  On any autocorrelated response it grows as the cells get
#'     finer than the range, because neighbouring cells then resemble each
#'     other, and it has almost no
#'     power below about 20 cells, where the 8-neighbour graph between cells
#'     is close to complete and Moran's I sits near \eqn{-1/(L - 1)}
#'     whatever the data.  The level with the smallest \eqn{|z|} is
#'     therefore among the coarsest it is computed at on a structured
#'     response, whatever the layer and its ceiling, and arbitrary on a
#'     response with no structure, where
#'     \eqn{z} is calibrated and flat in \eqn{L}.
#'     \code{select_resolution()} refuses to read it as a criterion unless
#'     asked with \code{diagnostic = TRUE}, and neither \code{summary()} nor
#'     the functions that take a profile as a cell count read it by
#'     default.  \code{NA} at nine cells or fewer.}
#'   \item{\code{reliability}}{The between-cell signal's share of the spread
#'     in the cell means, from the fitted variogram alone via Krige's
#'     additivity relation (Cressie 1996), for square cells of the level's
#'     average area holding the level's average share of the layer's points
#'     with a response (larger is better).  With an anisotropic variogram
#'     in \code{sac} the squares' sides run along the axes of the CRS the
#'     profile is computed in.
#'     This is the shrinkage factor of Fay and Herriot (1979).  The curve
#'     has an interior optimum, a broad one, which can lie below the range
#'     floor.  \code{select_resolution()} reads it at the levels at or above
#'     the floor (its \code{range_floor} argument), and what it returns is
#'     then often the floor, which is a level of every ladder the profile
#'     builds: the coarsest count the range allows, with the range choosing
#'     rather than the curve.  Report the flat region with the count.  The
#'     domain term is taken over
#'     the convex hull the area is measured on, so rotating the layer does
#'     not move it.  \code{NA} without a usable variogram, and when the
#'     variogram's range was rejected (see \code{sac}).}
#'   \item{\code{loo}}{With an \code{estimate}: the leave-one-out mean
#'     squared error of that cell value (lower is better).  It estimates the
#'     squared error of predicting one further observation, at a location
#'     drawn the way the data's locations were, by the value of the cell it
#'     falls in.  That error depends on the cell value, so the column is
#'     computed for the estimate the profile is given and for no other.
#'     Each scored row of the layer is predicted by the value of its cell
#'     computed without it, in the cell of its nearest centre, which is the
#'     cell the seeds will build.  Under \code{"mean"} a row in a cell of
#'     two or more is predicted by the mean of the others, and a row alone
#'     in its cell by the mean of the cell of its nearest other scored row.
#'     Under \code{"pooled"} the cell's mean and its own weight are computed
#'     again without the row; the spread inside the cells, the spread
#'     between a cell and its target and the targets are held; and a cell
#'     left empty takes its target.  It needs no variogram.  It describes
#'     locations among the observations and says nothing of a location away
#'     from them: it is a criterion for comparing levels where data are
#'     near, not an estimate of the error of a map.  \code{loo_se} is the
#'     standard error, over rows, of that level's mean squared error.  It is
#'     not the standard error of a difference between two levels, whose
#'     errors come from the same rows.  \code{scored_per_cell} counts the
#'     rows \code{loo} read, every scored row of the layer, over the cells
#'     that hold one; \code{cell_resp_mean} counts the rows the other
#'     response criteria read, which are the subsample's when the cells are
#'     fitted to one.  For pooled values its minimum tends to be the finest
#'     size offered (see "How this was checked"), so a size sets the count,
#'     and \code{select_resolution(criterion = "size")} reads it.}
#' }
#' \code{cp} and \code{reliability} answer different questions: how well the
#' cells represent the field, and whether the cell values are distinguishable
#' from noise.  They can disagree, and the profile shows both.
#'
#' @section Conditions:
#' What changes the meaning of a result is raised as an R warning with a
#' class, so \code{tryCatch()}, \code{withCallingHandlers()} and
#' \code{options(warn = 2)} see it without matching message text; the rest
#' is logged (see \code{\link{spatialkit_quiet}}).  These are the classes
#' this function raises; \link{spatialkit-conditions} lists every class the
#' package raises.
#' \describe{
#'   \item{\code{spatialkit_not_supported}}{\code{supported} is \code{FALSE},
#'     because the range floor exceeds the
#'     ceiling or because fewer than two cells meet \code{min_cell_n}.}
#'   \item{\code{spatialkit_floor_above_ceiling}}{The range floor lies
#'     above the ceiling that \code{sample_n} sets on a layer that supports
#'     it, so the floor is above every level and is not applied;
#'     \code{supported} stays \code{TRUE}.  The condition carries
#'     \code{reason} (\code{"sample_n"}), \code{floor}, \code{ceiling},
#'     \code{n} and \code{n_sample}.  Raise \code{sample_n}.}
#'   \item{\code{spatialkit_response_ceiling}}{Rows that are not scored (no
#'     response, or with \code{predictor_vars}
#'     a predictor missing) lowered the ceiling.  The message names the
#'     bound in force, \code{min_cell_n} or, on a subsample, \code{sample_n};
#'     the condition carries \code{n}, \code{n_response}, \code{ceiling},
#'     \code{ceiling_from}, \code{n_sample} and \code{n_scored}.}
#'   \item{\code{spatialkit_constant_response}}{The scored variable is
#'     constant to within rounding (a response the
#'     predictors fit exactly leaves such residuals), so \code{cp},
#'     \code{moran_i} and \code{moran_z} are \code{NA} at every level.  On
#'     a profile with an \code{estimate} whose rows are constant too, so are
#'     \code{loo} and \code{loo_se}, and for pooled values
#'     \code{own_weight}; the message names them.  \code{summary()} of such a
#'     profile stops with an error that says the response is constant.  Both
#'     tests read the raw values and, where those show no spread, the values
#'     centred on their median and scaled, so 1e15 plus a spread of 1 is not
#'     constant while values that differ only by their rounding (0.1 beside
#'     0.3 / 3) are; residuals are read against the rounding of the
#'     regression and of the response, and where the residuals of the raw
#'     values show no spread, they are those of a fit to the response less
#'     its median.  The test for \code{cp} reads the scored rows of the
#'     subsample and the estimate's every row of the layer (of its selection
#'     half under \code{select_on = "split"}) with a value: where the first
#'     finds the response constant and the second does not, the message
#'     says that \code{loo} is scored, and the print does not call the
#'     response a constant.}
#'   \item{\code{spatialkit_empty_cells}}{Under \code{partition =
#'     "density"}: a centre holds no point, so there are fewer occupied cells
#'     than the count.  A centre that loses its points stays where it is, and
#'     the start that is kept is the one with the lowest sum, whether or not
#'     all its centres hold points.  It happens at high counts, mostly from
#'     \code{init = "random"}.  The condition carries \code{level}, the
#'     count, and \code{empty}.}
#'   \item{\code{spatialkit_not_converged}}{The start that was kept was cut
#'     off at the iteration limit, so its centres are those of the last step
#'     and a longer run can still move points between cells.  Not raised for
#'     the kind \code{"kmeans"} from k-means++ starts under
#'     \code{iter_max = NULL}.  The condition carries \code{level} (every
#'     level it happened at), \code{iter} and \code{iter_max}.  Raise
#'     \code{iter_max}.}
#'   \item{\code{spatialkit_ladder_unused}}{A numeric \code{obs_per_cell}
#'     sets the ladder, and the caller also supplied \code{n_levels},
#'     \code{min_cell_n}, \code{sample_n} or
#'     \code{range_floor = TRUE}, which are then not read.  The condition
#'     carries \code{unused} (the argument names) and \code{obs_per_cell}.}
#'   \item{\code{spatialkit_size_not_reached}}{On a ladder of sizes: a size
#'     does not give the count it asks for.
#'     Either a size given as a number gives fewer than two cells while a
#'     finer one does not, and its level is 2 (\code{reason} is
#'     \code{"fewer than two cells"}); or a size asks for more cells than
#'     k-means can place, and its level is the most that can (\code{reason}
#'     is \code{"more cells than can be placed"}).  It is raised once for
#'     each reason, naming every size held for it.  The condition carries
#'     \code{obs_per_cell} and \code{wanted} (one element for each such
#'     size, in the order of the ladder), \code{used} and \code{reason}.
#'     When the finest size
#'     gives fewer than two cells the warning is
#'     \code{spatialkit_not_supported}, with \code{obs_per_cell} among its
#'     fields and \code{min_cell_n} \code{NA}; and
#'     \code{spatialkit_response_ceiling} is not raised on such a ladder,
#'     since a size already counts the rows with a response.}
#'   \item{\code{spatialkit_repeated_locations}}{With an \code{estimate}:
#'     scored rows share a location.  Each row is
#'     left out alone and the others at its location stay, so \code{loo}
#'     then describes a further observation at a place already observed.
#'     Raised once, after the levels are scored, and not when \code{loo} is
#'     \code{NA} at every level.  The condition carries \code{n} (the rows
#'     that share a location), \code{total} (the rows \code{loo} read) and
#'     \code{column}.}
#'   \item{\code{spatialkit_no_scored_rows}}{Under \code{select_on = "split"}:
#'     no row of the selection half has a
#'     response, and the rows of the layer with one are all in the
#'     estimation half.  \code{rss}, \code{cp}, \code{moran_i} and
#'     \code{moran_z}, which read the selection half, are \code{NA} at
#'     every level.  With an \code{estimate}, whose check that it has rows
#'     to read is made on the layer, \code{loo} and the estimate's other
#'     columns read no row and are \code{NA} at every level too.  With
#'     \code{predictor_vars} a row counts when it has a response and every
#'     predictor.  Not raised when no row of the layer has a response.
#'     Raised once, after the levels are scored.  The condition carries
#'     \code{reason}
#'     (\code{"no response in the selection half"}), \code{n} (0, the rows
#'     of the selection half scored), \code{selection} (the rows of the
#'     selection half), \code{n_response} (the rows of the layer with a
#'     response) and \code{column}.  Raised too, with or without the split,
#'     when rows of the layer have a response and none of them every
#'     predictor: then \code{reason} is \code{"no row with a response and
#'     every predictor"}, \code{n_response} the rows with a finite
#'     response, and \code{selection} \code{NA} without the split.}
#'   \item{\code{spatialkit_pool_unavailable}}{With an \code{estimate}: the
#'     values of the response lie beyond what
#'     the arithmetic of the estimate holds, values so large, or so close to
#'     their median, that the squares of many such values can overflow or
#'     lose their precision, so \code{loo}, \code{loo_se} and
#'     \code{own_weight} are \code{NA} at every level.  Where the test for
#'     \code{cp} finds such a response constant, \code{cp}, \code{moran_i}
#'     and \code{moran_z} are \code{NA} for the same reason, and this message
#'     names them in place of \code{spatialkit_constant_response}.  The
#'     message gives the bounds; the response rescaled by a power of ten is
#'     scored.  Raised once, after the levels are scored.  The condition
#'     carries \code{reason} (\code{"values out of range"}) and
#'     \code{columns}, the response, as
#'     \code{\link{summarize_by_cell}(estimate = "pooled")} raises the class
#'     for its pooled columns.}
#'   \item{\code{spatialkit_moran_skipped}}{With a level of more than 5,000
#'     cells, on any ladder, when
#'     \pkg{FNN} cannot be loaded or \pkg{Matrix} is not installed:
#'     \code{moran_i} and \code{moran_z} are \code{NA} at a level where
#'     more than 5,000 cells hold a scored row, and every other column is
#'     computed.  Raised once,
#'     before the first fit, when such a level can occur: the cells that
#'     hold a scored row are counted after a level's fit, so where rows
#'     without a response leave fewer of them the two columns are computed
#'     after all.  The condition carries \code{limit}, \code{levels} (the
#'     levels above the limit) and \code{missing}.}
#'   \item{\code{spatialkit_variogram_unusable}}{The variogram, the one
#'     estimated or \code{sac}, gives no usable range
#'     (\code{rejected_reason} of \code{\link{estimate_sac_range}()}), so
#'     \code{reliability} is \code{NA}, and the message says whether
#'     \code{cp} may still take its nugget.  The condition carries
#'     \code{reason}, \code{converged} (whether the variogram model
#'     converged; \code{NA} when it does not say), \code{nugget} and
#'     \code{nugget_used}.}
#'   \item{\code{spatialkit_cp_noise}}{\code{cp} does not take the variogram's
#'     nugget as it stands.  Its
#'     noise variance is the residual mean square of the finest level
#'     (the variogram gives no nugget, or its nugget is at the fit's lower
#'     bound), or the semivariance of nearest-neighbour pairs, which holds
#'     the nugget or that residual mean square where they are larger; or
#'     there is none and \code{cp} is \code{NA} at every level: the finest
#'     level whose cells hold two scored rows on average has a residual mean
#'     square of 0 to within rounding, or, with the nugget at its bound, no
#'     level's cells hold that many.  The
#'     condition carries \code{source}, \code{value} and \code{level} (as
#'     \code{attr(, "cp_noise")} holds them; with no noise variance
#'     \code{source} and \code{value} are \code{NA}, and \code{level} is the
#'     level whose residual mean square is 0 to within rounding, or
#'     \code{NA}), \code{cap} (the
#'     semivariance, \code{NA} when the variogram carries none),
#'     \code{uncapped_source} and \code{uncapped_value} (what \code{cp}
#'     would take without the hold, and with no noise variance what it
#'     refused: the nugget at its bound, or that residual mean square).}
#' }
#' The other warnings of this function (points dropped, a variogram of
#' another variable) are R warnings without a class; rows left out for a
#' missing response, a rising WSS curve and a subsample too small to reach
#' the floor are logged only.
#'
#' One refusal is an error with a class, \code{spatialkit_work_limit}:
#' \code{resolution_profile()} stops before a step whose count of
#' comparisons is above a limit.  The condition carries \code{work} (the
#' count), \code{limit} and \code{what} (the step).  On a ladder that
#' \code{obs_per_cell} sets, the count of cells grows with the rows, so two
#' costs are bounded before the variogram is estimated and before any fit.
#' The fits: the points times the cells of
#' the finest level times \code{nstart} may not pass
#' \code{getOption("spatialkit.fit_work_max", 1e10)}
#' (\code{what = "partition fit"}; the condition also carries \code{kind},
#' \code{init}, \code{nstart} and \code{fnn}).  That product counts the
#' step in which every point is compared with every centre, which
#' \code{partition = "kmeans"} has in every pass and in a k-means++ start,
#' and \code{partition = "density"} has in a k-means++ start.  Without
#' \pkg{FNN} the density kind compares every point with every centre in
#' every pass, and the product is multiplied by \code{iter_max}; with
#' \pkg{FNN} and \code{init = "random"} it has no such step and nothing is
#' counted.  The density kind's weights: without \pkg{FNN} they come from a
#' search that compares every pair of distinct locations, and the square of
#' their number may not pass \code{getOption("spatialkit.exact_pairs_max",
#' 2e9)} (\code{what = "density weights"}); \code{density_power = 0} has no
#' weights and no such search.  With an \code{estimate} and without
#' \pkg{FNN}, on any ladder, the same limit bounds the three exact searches
#' the estimate's columns make: each scored row's nearest centre, each cell's
#' nearest cells, and, under \code{"mean"}, the nearest other location of a
#' row alone in its cell.  The result of every search is the same with and
#' without \pkg{FNN}.
#'
#' The warnings of the pooled values and of the count record, which
#' \code{\link{summarize_by_cell}()} raises, are listed on its page.
#'
#' @section How this was checked:
#' The sizes for pooled values were compared in a simulation of 200 layers,
#' each 1,500 clustered observations of a field with covariance
#' \code{exp(-d / 100)} plus noise on a square of side 1,000
#' (\href{https://github.com/elkronos/gis_modeling_toolkit/blob/main/dev/sim-pooled-values.R}{\code{dev/sim-pooled-values.R}}
#' in the package's GitHub repository; \code{\link{summarize_by_cell}}
#' describes it), profiled at the sizes 18, 12, 9, 6, 4.5, 3 and 2 with
#' \code{partition = "density"}.  The lowest \code{loo} of the pooled value
#' was at the size 2 on 176 layers, at 3 on 22 and at 4.5 on 2.  That of the
#' plain mean was at 2 on none: it was at 6 on 86 layers, at 4.5 on 51, at 9
#' on 49, at 12 on 12, and at 18 and at 3 on one each.  These figures are of
#' those seven sizes and say nothing of another ladder.
#'
#' @param data_sf An sf object of points (other geometries are reduced to
#'   representative points with \code{\link{coerce_to_points}()}).  Features
#'   without a location, as given, once projected or in the CRS of
#'   \code{sac}, are dropped with a warning, and a layer that mixes XY and
#'   XYZ geometries or carries M is read in x and y (see
#'   \link{spatialkit-geometry}).
#' @param response_var Name of the response column (numeric or logical), or
#'   \code{NULL}.  Enables \code{cp} and \code{moran_z}, and, when it is
#'   numeric, the
#'   pooled estimate the default profile scores by \code{loo}.  A variogram
#'   estimated from it also gives the range floor the bounds report and
#'   \code{reliability}; it is estimated on a ladder of counts or when
#'   \code{sac} asks for it, and not on the default ladder of one size, so
#'   \code{cp} and \code{reliability} are \code{NA} there.  Rows
#'   where it, or a predictor, is missing or non-finite stay in the geometry
#'   and are left out of the OLS fit, the RSS, \code{cp}, \code{moran_z} and
#'   the count the support ceiling divides by \code{min_cell_n}; a logged
#'   warning gives their number, and an R warning says so when they lower
#'   the ceiling.
#' @param predictor_vars Optional predictor column names (numeric or
#'   logical).  With them, \code{cp} scores the OLS residuals of the response
#'   on the predictors, the variogram is estimated from those residuals, and
#'   \code{moran_z} regresses the cell means on the cell-mean predictors.
#' @param levels Optional integer vector of level counts to score, replacing
#'   the ladder; values below 2, above the number of distinct locations, or
#'   at or above the number of points, are dropped with a warning (k-means
#'   cannot place more centres than there are distinct points, and
#'   \code{stats::kmeans()} refuses as many centres as points).  The points
#'   are those the levels are fitted to, so a layer of more than
#'   \code{sample_n} points needs a larger \code{sample_n} for levels above
#'   it.  When none is left the call stops
#'   with an error, before the variogram is estimated or read, so it raises
#'   no warning about the variogram.
#' @param n_levels Number of levels on the ladder.  Default 20.  The ladder
#'   has fewer when rounding puts two of them on one count, and one more
#'   when the range floor is added as a level (see "The ladder and its
#'   bounds").  Supplying it, or \code{min_cell_n}, \code{sample_n},
#'   \code{levels} or \code{range_floor}, gives that ladder in place of the
#'   ladder of sizes \code{obs_per_cell = "auto"} would set.
#' @param min_cell_n Minimum average number of rows per cell that a level
#'   must keep (scored rows when \code{response_var} is given: those with a
#'   response and every predictor; points otherwise); sets the ceiling.
#'   Default 9.  A layer that cannot give two cells that many is profiled at
#'   two cells, or at the \code{levels} asked for, with
#'   \code{supported = FALSE} and a warning.  It is floored to a whole
#'   number, and it is not read on a ladder \code{obs_per_cell} sets (see
#'   "The ladder and its bounds").
#' @param sample_n Points are subsampled to this many before the k-means
#'   fits, as in \code{determine_optimal_levels()}, on the ladder of "The
#'   ladder and its bounds"; on a ladder of sizes, the default, the centres
#'   are fitted to every row.  Default 1500.  The
#'   columns read off the fitted cells (\code{wss}, the \code{cell_} and
#'   \code{cells_} columns, \code{rss}, \code{moran_i}, \code{moran_z})
#'   describe the subsample; the bounds, \code{supported}, the variance term
#'   of \code{cp} and \code{reliability} describe the whole layer, so the
#'   answer does not change with \code{sample_n} except through the fits.
#'   The fits are those of the subsample, which \code{seed} draws, so on a
#'   layer of more than \code{sample_n} points the count read off the
#'   profile can move with \code{seed} and with \code{sample_n}.
#'   The level \code{\link{select_resolution}()} chooses off such a profile
#'   without an estimate is refitted to every point before its seeds are
#'   handed on (see \code{refit_rows} under "Value"); a profile with an
#'   estimate scores it on every row in the cells of the centres fitted, and
#'   hands those centres on.
#' @param nstart Starts per level, at most 1,000,000; the best is kept.  They are k-means++
#'   starts unless \code{init} says otherwise.  \code{NULL} (default) is the
#'   kind's own number: 3 for the kind \code{"density"} and 25 for the kind
#'   \code{"kmeans"}.  A number is run under either \code{partition}.
#'   \code{attr(, "nstart")} holds the number that was run.
#' @param seed RNG seed for the subsample and the restarts; restored
#'   afterwards.  Default 123.  The rows are put in coordinate order before
#'   either, so the profile does not depend on the order they come in.  Each
#'   level's restarts run on a stream of their own, seeded from \code{seed}
#'   and the level, so for one \code{seed} a level gets the same cells on
#'   any ladder that holds it and is fitted to the same rows, and with them
#'   the same \code{wss}, \code{rss}, \code{moran_z} and the other columns
#'   read off its cells.  On a layer of more than \code{sample_n} rows a
#'   ladder of counts is fitted to a subsample and a ladder of sizes to every
#'   row, so there the two can give a level other cells.
#'   \code{cp} also reads its noise variance, which without a usable
#'   variogram comes from the ladder's finest level
#'   (\code{attr(, "cp_noise")}).
#' @param sac Optional \code{sac_range} object from
#'   \code{\link{estimate_sac_range}()} to take the range, nugget and
#'   correlation function from.  Pass one fitted with \code{detrend =
#'   "reml"}, say.  It must describe the variable the profile scores: the
#'   raw response without \code{predictor_vars}, the residuals on them with;
#'   a sac whose \code{detrended} attribute says otherwise is used with a
#'   warning.  Its range is read in its own CRS (\code{attr(sac, "crs")}),
#'   to which the points are transformed first, so the area, the floor and
#'   \code{cell_diam_median} are then in that CRS's units.  A model whose
#'   3-D anisotropy terms (\pkg{gstat}'s \code{ang2}, \code{ang3},
#'   \code{anis2}) change distances in x and y is an error.  A sac whose
#'   range was rejected (\code{NA} with a \code{rejected_reason}) gives
#'   \code{cp} its nugget (held to the semivariance of nearest-neighbour
#'   pairs, and not at all when it is at the fit's lower bound), with a
#'   warning, and leaves \code{reliability}
#'   \code{NA}, since that needs the range; one whose model did not converge
#'   (its fit has no minimum inside the ranges searched, so its nugget and
#'   sill are not fitted values), or whose range is below the shortest lag
#'   fitted (a structure that cannot be told from a nugget, so the nugget is
#'   not identified either),
#'   gives neither, and \code{cp} takes its noise variance from the finest
#'   level (see \code{cp} above).  Whether the model converged is read from
#'   the model (\code{attr(attr(sac, "variogram_model"), "converged")}, which
#'   \code{\link{estimate_sac_range}()} sets and describes), not from the
#'   reason: the reason names one ground for the refusal, and such a fit is
#'   refused as past the largest lag.  The warning then names both.  A
#'   sac that carries no such flag (one made by hand, or built from REML
#'   parameters) is judged by its
#'   reason.  Under \code{select_on = "split"} the sac must come from
#'   the selection half alone: run the profile once without it, fit the sac
#'   on \code{data_sf[attr(p, "split")$selection, ]} and pass it to a second
#'   call with the same \code{seed}, which makes the same split.  When
#'   \code{NULL} and a response is given, one is estimated on the subsample
#'   (its selection half under \code{"split"}) with the same
#'   \code{predictor_vars}.  A plain number is taken as the range alone, in
#'   the units of the CRS the profile is computed in (metres for lon/lat
#'   input): it gives the range floor, \code{reliability}, which needs a
#'   fitted model, is \code{NA}, and \code{cp} takes its noise variance from
#'   the finest level whose cells hold at least two scored rows on average
#'   (see \code{cp} above).  A sac refused because the response shows no spatial
#'   structure (either of the two \code{rejected_reason} values of
#'   \code{\link{estimate_sac_range}()} that say so; the model it attaches
#'   is a pure nugget) gives \code{cp} no
#'   nugget either, and \code{select_resolution()} then returns
#'   \code{structured = FALSE}.  A \code{units} object is refused
#'   rather than read as a number in whatever unit it was written in.
#'   The string \code{"auto"}, the default, is \code{NULL} on every ladder
#'   but one that \code{obs_per_cell} sets.  On that ladder no variogram is
#'   estimated or
#'   read: \code{cp} and \code{reliability} are \code{NA} at every level,
#'   \code{cp} takes no noise variance from the finest level in its place,
#'   \code{attr(, "cp_noise")} is a list whose \code{source} is
#'   \code{"none"} and whose \code{reason} says why, and the
#'   \code{variogram} and \code{sac} attributes are \code{NULL}.  The
#'   other columns do not read the variogram and are the numbers
#'   \code{sac = NULL} gives.  \code{sac = NULL} estimates the variogram on
#'   a ladder of sizes too, and gives \code{cp} and \code{reliability}
#'   there.
#' @param select_on \code{"all"} (default) profiles every point;
#'   \code{"split"} reads the response on one spatially blocked half only
#'   (the OLS fit, the variogram, \code{rss}, \code{cp} and \code{moran_z})
#'   and returns the other half as the set to estimate on, in the
#'   \code{"split"} attribute.  The cells, \code{wss}, \code{elbow}, and the
#'   extent and point counts behind the bounds, \code{cp}'s variance term and
#'   \code{reliability} still come from every point, because the
#'   tessellation the count is for is built on every point: the levels are
#'   cell counts for the whole layer, and the estimation half's response
#'   never touches them.  See the "Post-selection inference" section of
#'   \code{\link{determine_optimal_levels}}; the profile reads the response
#'   whenever \code{response_var} is given.
#' @param range_floor \code{FALSE} (default) starts the ladder at 2 whatever
#'   the range, and the range floor is reported in the bounds and the print
#'   without being applied.  \code{TRUE} starts the ladder at the floor when
#'   the data support it and the floor is below the ceiling; an estimated
#'   range then sets the fewest cells any criterion can choose (see "The
#'   ladder and its bounds").
#' @param partition What the centres of the cells minimise, at every level
#'   of the ladder.  \code{"density"} (default): the sum of squared
#'   distances from the points to their nearest centre, each point weighted
#'   by its local density to the power \code{density_power}; compact cells
#'   that, at the default power, hold about the same number of points each
#'   once there are more cells than dense places, and counts about as uneven
#'   as \code{"kmeans"} gives below that.  \code{"kmeans"}: the same sum
#'   unweighted; compact cells whose counts are several times higher in
#'   dense places than in sparse ones, from 25 starts under
#'   \code{nstart = NULL}.  See "The partition".
#' @param init How each start is drawn.  \code{"kmeans++"} (default): the
#'   centres one at a time, each in proportion to its squared distance from
#'   those already drawn, times its weight under \code{partition =
#'   "density"}.  \code{"random"}: \code{k} distinct locations at random, as
#'   \code{\link[stats]{kmeans}()} draws them.
#' @param density_power For \code{partition = "density"}: the power the local
#'   density is raised to for a point's weight, a number from 0 to 2.
#'   Default 1, which evens out the cell counts once the cells outnumber the
#'   dense places (see "The partition").  \code{0} weights every
#'   point alike, the objective of \code{"kmeans"} (reached by Lloyd's
#'   iteration, so the centres are close to that kind's and not equal to
#'   them); values between give counts between the two; values above 1 give
#'   the cells of dense places fewer points than those of sparse places.
#'   Setting it under \code{partition = "kmeans"}, which does not read it,
#'   is a warning.
#' @param density_k For \code{partition = "density"}: the number of nearest
#'   neighbours the local density is read from.  Default 8.  It is held to
#'   one fewer than the distinct locations.  A small number follows the
#'   density closely and noisily; a large one smooths it.  Setting it under
#'   \code{partition = "kmeans"} is a warning.
#' @param iter_max The most iterations a start runs for: a single positive
#'   whole number, or \code{NULL} (default) for the kind's own limit, 50 for
#'   \code{partition = "kmeans"} from k-means++ starts and 100 for random
#'   starts and for \code{partition = "density"}.  A kept start that was cut
#'   off at the limit is a warning of class
#'   \code{"spatialkit_not_converged"}, except for the kind \code{"kmeans"}
#'   from k-means++ starts under \code{iter_max = NULL}, which reports
#'   nothing.
#' @param estimate The cell value the profile scores, which is the one
#'   \code{\link{summarize_by_cell}()} is to report: \code{"auto"}
#'   (default; see below), \code{NULL} for none, \code{"mean"} for the
#'   plain mean of a cell's rows, \code{"pooled"} for the mean pulled toward
#'   the mean of the 8 nearest cells.  With an estimate the profile gains
#'   five columns and \code{attr(, "estimate")} (see "Value"), and every
#'   column and attribute it has without one is unchanged.  \code{loo} is
#'   the leave-one-out mean squared error of that estimate: each row predicted
#'   by the value of its cell computed without it.  Under \code{"mean"} a
#'   row in a cell of two or more is predicted by the mean of the others,
#'   and a row alone in its cell by the mean of the cell of its nearest
#'   other row.  Under \code{"pooled"} the cell's mean and its own weight
#'   are computed again without the row, and the spread inside the cells,
#'   the spread between a cell and its target, and the targets are held.
#'   It is computed on every row of the layer with a finite response (of the
#'   selection half under \code{select_on = "split"}), not on the subsample
#'   the centres were fitted to, and each row is scored in the cell of its
#'   nearest centre, the cell \code{\link{get_voronoi_seeds}()} hands on.
#'   It needs no variogram.  Rows at one location are left out one at a
#'   time.  \code{"auto"} is \code{"pooled"} when there is a numeric
#'   \code{response_var} with a finite value and no \code{predictor_vars},
#'   and \code{NULL} otherwise.  \code{NULL} scores none and gives the
#'   profile without the five columns.
#'   \code{"mean"} and \code{"pooled"} are
#'   errors without a \code{response_var}, with \code{predictor_vars} (the
#'   profile would then score residuals, and the summary reports cell values
#'   of the response), with a logical response, and with a response that has
#'   no finite value.  Under \code{select_on = "split"} a selection half
#'   with no finite response is not an error: the five columns are
#'   \code{NA} at every level, with a warning of class
#'   \code{spatialkit_no_scored_rows}.
#' @param obs_per_cell Rows per cell: \code{"auto"} (default; see below);
#'   \code{NULL} for the ladder described under "The ladder and its
#'   bounds", whatever the other arguments are; or one number or several, each
#'   at least 1 (fractions are
#'   allowed), for a ladder of sizes.  The level of a size \eqn{s} is
#'   \code{max(2, round(n / s))} cells, with \eqn{n} the rows that have a
#'   response (and, with \code{predictor_vars}, every predictor), or every
#'   point when there is no \code{response_var} or no row has a response.
#'   Under \code{select_on = "split"} \eqn{n} counts the rows of both
#'   halves, since the cells are built on every point.  On a ladder of sizes
#'   the centres are fitted to every row, no subsample is drawn, and
#'   \code{n_levels}, \code{min_cell_n}, \code{sample_n} and
#'   \code{range_floor} are not read: supplying \code{n_levels},
#'   \code{min_cell_n}, \code{sample_n} or \code{range_floor = TRUE} beside
#'   a numeric \code{obs_per_cell} is a warning of class
#'   \code{spatialkit_ladder_unused}, and \code{levels} beside it is an
#'   error.  A level is held to the most centres k-means can place (the
#'   distinct locations, and one short of the points).  \code{"auto"} is
#'   \code{NULL} when \code{levels} is given or the caller supplies any of
#'   those four arguments; otherwise 4.5 when the estimate is
#'   \code{"pooled"}, the seven sizes 18, 12, 9, 6, 4.5, 3 and 2 when it is
#'   \code{"mean"}, and \code{NULL} without an estimate.  The cost of a
#'   ladder of sizes is bounded before any fit (see "Conditions").
#' @return A data.frame of class \code{resolution_profile}, one row per
#'   level.  Columns a missing input leaves undefined are \code{NA}.
#'   \describe{
#'     \item{\code{levels}}{The number of cells.}
#'     \item{\code{wss}}{The within-cell sum of squares of the coordinates,
#'       every point counted once, under either \code{partition}.}
#'     \item{\code{wss_spread}}{The relative spread of WSS across the
#'       restarts; under \code{partition = "density"}, of the weighted sum
#'       the starts minimise.}
#'     \item{\code{elbow}}{The sag of the WSS curve below a power law (see
#'       "The criteria").}
#'     \item{\code{cell_n_min}, \code{cell_n_median}}{The fewest and the
#'       median points per cell.}
#'     \item{\code{cell_diam_median}}{Twice the median RMS radius of the
#'       cells, in coordinate units: about 0.8 of the side of a square cell
#'       of the same area, and less for finer cells, so a size to compare
#'       levels by rather than a width.}
#'     \item{\code{rss}, \code{cp}}{The residual sum of squares of the
#'       scored rows about their cell means, and Mallows' \eqn{C_p}.}
#'     \item{\code{moran_i}, \code{moran_z}}{Moran's I of the cell means and
#'       its standardised deviate.}
#'     \item{\code{reliability}}{The between-cell signal's share of the
#'       spread in the cell means.}
#'     \item{\code{cells_resp}}{The cells that hold at least one scored
#'       row.}
#'     \item{\code{cell_resp_mean}}{The scored rows per such cell; compare it
#'       with \code{min_cell_n}.}
#'   }
#'   Like the other columns read off the fitted cells, \code{cells_resp}
#'   and \code{cell_resp_mean} count rows of the subsample when the layer is
#'   larger than \code{sample_n}: the cells of the layer then hold about
#'   \code{n_response / n_scored} times as many scored rows as
#'   \code{cell_resp_mean} shows (under \code{select_on = "split"},
#'   \code{split$n_response / n_scored}: both count the rows of the
#'   selection half).
#'
#'   With an \code{estimate} the frame has five more columns, after
#'   \code{cell_resp_mean}:
#'   \describe{
#'     \item{\code{scored_per_cell}}{The rows \code{loo} read over the cells
#'       that hold one; the layer's counterpart of \code{cell_resp_mean},
#'       which counts the subsample's rows.}
#'     \item{\code{loo}}{The leave-one-out mean squared error of the
#'       estimate; lower is better.}
#'     \item{\code{loo_se}}{The standard error over rows of that level's mean
#'       squared error.  It is not the standard error of a difference
#'       between two levels, whose errors come from the same rows.}
#'     \item{\code{share_alone}}{The share of the scored rows that are the
#'       only scored row of their cell.}
#'     \item{\code{own_weight}}{The median over cells of the weight a pooled
#'       value gives the cell's own mean; \code{NA} under \code{"mean"}.}
#'   }
#'   \code{loo}, \code{loo_se} and \code{own_weight} are \code{NA} at a level
#'   where no cell holds two scored rows, at every level when the response
#'   is constant over the rows \code{loo} reads, and at every level when
#'   those rows' values lie beyond what the arithmetic of the estimate holds
#'   (\code{spatialkit_pool_unavailable}).  All five are \code{NA} at every
#'   level when no row of the selection half has a response
#'   (\code{select_on = "split"}; \code{spatialkit_no_scored_rows}).
#'
#'   Attributes:
#'   \describe{
#'     \item{\code{bounds}}{A list: \code{floor}, \code{ceiling},
#'       \code{ceiling_from} (\code{"min_cell_n"},
#'       \code{"min_cell_n (rows with a response)"},
#'       \code{"distinct locations"}, \code{"sample_n"},
#'       \code{"fewer than two supported cells"} or
#'       \code{"fewer than two distinct locations"}, whichever bound it),
#'       \code{supported},
#'       \code{area}, \code{range}, \code{n} (the points in the layer),
#'       \code{n_sample} (the points the k-means fits ran on),
#'       \code{n_distinct}, \code{min_cell_n}, \code{range_floor} (the
#'       argument),
#'       \code{n_response} (the rows of the layer that carry a response and,
#'       with \code{predictor_vars}, every predictor, which the support
#'       ceiling counts; \code{NA} without a \code{response_var}),
#'       \code{n_scored} (the rows of the subsample the response criteria
#'       read; \code{NA} without a \code{response_var}), \code{levels_given}
#'       (whether \code{levels} set the ladder), \code{predictors} (whether
#'       \code{predictor_vars} were given) and, where rows have a response
#'       and none of them every predictor, \code{n_response_only} (the rows
#'       with a finite response), and, where the range floor lies above the
#'       ceiling, \code{floor_applied} (\code{FALSE}: the floor is above
#'       every level and is not applied, whatever \code{range_floor} is).
#'       On a ladder that \code{obs_per_cell} sets, \code{bounds} describes
#'       that ladder: \code{ceiling} is the finest level; \code{ceiling_from}
#'       is \code{"obs_per_cell"}, \code{"distinct locations"},
#'       \code{"fewer than two cells of the size"} or
#'       \code{"fewer than two distinct locations"}; \code{supported} is
#'       \code{FALSE} when the
#'       finest size gives fewer than two cells or the range floor is above
#'       the finest level; \code{levels_given} is \code{TRUE};
#'       \code{n_sample} is every point; \code{min_cell_n} holds the
#'       argument, which is not read; and two fields are added,
#'       \code{obs_per_cell} (the sizes, largest first) and
#'       \code{size_levels} (the level of each, named by size; \code{NA} for
#'       a size of \code{"auto"} that gives fewer than two cells and was left
#'       out).}
#'     \item{\code{variogram}}{A list with \code{nugget}, \code{psill},
#'       \code{range} (\code{NA} when rejected), \code{model} and
#'       \code{detrended} (whether the sac says it is a variogram of
#'       residuals; \code{NA} when it does not say); \code{NULL} when none
#'       was usable.}
#'     \item{\code{variable}}{\code{"response"}, \code{"residuals"} or
#'       \code{NA}.}
#'     \item{\code{wss_bumps}, \code{nstart}}{The number of rising steps on
#'       the WSS curve, and the starts run per level.}
#'     \item{\code{sac}}{The range object used.}
#'     \item{\code{split}}{With \code{select_on = "split"}: a
#'       \code{spatialkit_split} with \code{selection} and
#'       \code{estimation} (integer row positions in \code{data_sf}), the
#'       \code{method} and \code{seed} that made them, and with a response
#'       \code{n_response}, the rows of the selection half with a finite
#'       response and every predictor, counted on the layer before any
#'       subsample.}
#'     \item{\code{cp_noise}}{A list with \code{source}
#'       (\code{"variogram nugget"},
#'       \code{"finest-level residual mean square"} or
#'       \code{"short-lag semivariance"}), \code{value} (the
#'       \eqn{\tau^2} used) and \code{level} (the level it was read at, or
#'       \code{NA}).  Under the short-lag semivariance it also has
#'       \code{cap}, that semivariance, and \code{uncapped}, a list of the
#'       \code{source}, \code{value} and \code{level} it held.  When the
#'       finest level whose cells hold two scored rows on average has a
#'       residual mean square of 0 to within rounding, \code{source} and
#'       \code{value} are \code{NA}, and the list has \code{level} (that
#'       level), \code{rows_per_cell} (its scored rows a cell), \code{rms}
#'       (its residual mean square: 0, or the rounding it was read as) and
#'       \code{reason}, which \code{select_resolution()} gives.  On a ladder
#'       of sizes under \code{sac = "auto"} it is a list whose \code{source}
#'       is \code{"none"} and whose \code{reason} says why.  \code{NULL} when
#'       \code{cp} has no noise variance for another reason; see \code{cp}
#'       under "The criteria".}
#'     \item{\code{one_cell}}{What one cell for the whole layer scores, the
#'       reference a level has to beat: a list with \code{n} (the scored
#'       rows), \code{rss} (their total sum of squares), \code{cp} (the same
#'       formula at one cell, or \code{NA} when \code{cp} has no noise
#'       variance), \code{constant} (whether the scored variable is constant
#'       to within rounding), \code{cp_levels} (the \code{cp} column it
#'       belongs to) and \code{f_p} (named by level, the p-value of the F
#'       test of that level's cell means against one mean,
#'       \eqn{(TSS - RSS) / (L - 1)} over \eqn{RSS / (m - L)} on the \eqn{L}
#'       cells that hold a scored row and the \eqn{m} scored rows).
#'       \code{NULL} without a response.}
#'     \item{\code{centres}, \code{centres_crs}, \code{hull}}{A list named by
#'       level of the two-column matrices of the scored partitions' centres,
#'       the CRS they are in, and the convex hull of the points profiled (an
#'       \code{sfc} in that CRS).  A k-means partition is the Voronoi
#'       partition of its centres, so these seed the cells each level was
#'       scored on: \code{select_resolution()} returns the chosen level's as
#'       \code{$seeds}, and \code{\link{get_voronoi_seeds}()} and
#'       \code{\link{voronoi_seeds_kmeans}()} use them when given the
#'       selection or the profile.  The centres carry the hull as their
#'       \code{"cover"} attribute, which those two functions hand on so that
#'       Voronoi cells built on the seeds reach the edge of the points.}
#'     \item{\code{refit_rows}}{When the centres were fitted to a subsample
#'       and the profile has no estimate: a list with \code{xy}, the
#'       coordinates of every point in the CRS of the centres, and
#'       \code{iter_max}, the iteration limit of the fits, from which
#'       \code{\link{select_resolution}()} refits the level it chooses to
#'       every point.  The seeds are then the chosen level's centres refitted
#'       to every point, whose cells are not the cells scored (see
#'       \code{\link{select_resolution}}, "Value").}
#'     \item{\code{partition}}{On a profile built with \code{partition =
#'       "density"} or \code{init = "random"}: a list with \code{kind},
#'       \code{init}, \code{density_power} and \code{density_k} (both
#'       \code{NA} for \code{kind = "kmeans"}); for \code{kind = "density"},
#'       \code{objective}, the weighted sum the centres minimise, named by
#'       level; \code{iter_max}, the iteration limit; and \code{iter} and
#'       \code{converged}, the iterations each level's kept start took and
#'       whether it stopped before the limit, named by level.  The selection
#'       carries the first four as \code{$partition}, its seeds and the seeds
#'       the seeding functions return as \code{attr(, "partition")}, and a
#'       Voronoi tessellation built on them as \code{params$partition}.  A
#'       profile of the kind \code{"kmeans"} from k-means++ starts has no
#'       such attribute, and neither has anything made from it.}
#'     \item{\code{estimate}}{With an \code{estimate}: a list with
#'       \code{value} (\code{"mean"} or \code{"pooled"}), \code{neighbours}
#'       (8, or \code{NA} under \code{"mean"}), \code{response} (the column),
#'       \code{n} (the rows \code{loo} read), \code{rows} (\code{"all"} or
#'       \code{"selection half"}), \code{features} (\code{"points"}, or
#'       \code{"other"} when the layer held features that were reduced to
#'       points), \code{seed}, \code{constant}, \code{loo_one_cell} and
#'       \code{loo_one_cell_se} (the same error with one mean for all those
#'       rows, the reference a level has to beat; \code{NA} for a constant
#'       response, for fewer than two rows and for values beyond the
#'       arithmetic of the estimate), \code{loo_levels} (the \code{loo}
#'       column those references belong to, named by level), and, named by
#'       level, \code{sigma2} (the spread of the rows about their cell's
#'       mean), \code{tau2} (the mean squared distance between a cell's level
#'       and its target; \code{NA} under \code{"mean"}), \code{cells} (the
#'       cells that hold a scored row) and \code{f_p} (the p-value of the F
#'       test of those cells' means against one mean).  \code{constant} says
#'       whether the response is constant over those rows by the estimate's
#'       test, which reads the raw values and the values centred on their
#'       median and scaled, so that 1e15 plus a spread of 1 is not constant
#'       while values that differ only by their rounding, 0.1 beside 0.3 / 3,
#'       are; it is \code{FALSE} for fewer than two rows.
#'       \code{one_cell$constant}, the test for \code{cp}, reads the scored
#'       rows of the subsample the same way, and residuals against the
#'       rounding of the regression and of the response.}
#'   }
#' @references
#' Cressie, N. (1996). Change of support and the modifiable areal unit
#' problem. \emph{Geographical Systems}, 3(2--3), 159--180.
#'
#' Fay, R. E. and Herriot, R. A. (1979). Estimates of income for small places:
#' an application of James-Stein procedures to census data. \emph{Journal of
#' the American Statistical Association}, 74(366), 269--277.
#' \doi{10.1080/01621459.1979.10482505}
#'
#' Mallows, C. L. (1973). Some comments on \eqn{C_p}. \emph{Technometrics},
#' 15(4), 661--675. \doi{10.1080/00401706.1973.10489103}
#' @family resolution
#' @seealso \code{\link{select_resolution}()} to read a level and its flat
#'   region off the profile; \code{\link{summary.resolution_profile}()} for
#'   every criterion's pick side by side;
#'   \code{\link{determine_optimal_levels}()} for a count from the
#'   coordinates alone; \code{\link{build_tessellation}()} and
#'   \code{\link{get_voronoi_seeds}()}, which accept the profile or a
#'   \code{select_resolution()} result directly as \code{approx_n_cells}
#'   and \code{n}.
#' @examplesIf requireNamespace("gstat", quietly = TRUE) && (!nzchar(Sys.getenv("OMP_THREAD_LIMIT")) || requireNamespace("RhpcBLASctl", quietly = TRUE))
#' \dontshow{
#' # Some OpenMP builds of BLAS hang when OMP_THREAD_LIMIT is below the number of
#' # threads they ask for, as on two of CRAN's machines. One thread avoids it.
#' if (!interactive() && requireNamespace("RhpcBLASctl", quietly = TRUE))
#'   RhpcBLASctl::omp_set_num_threads(1L)
#' }
#' library(sf)
#' # An exponential field with range parameter 200 (true effective range
#' # 600 m) on a 1 km square, with a nugget of 0.6 on a unit sill.
#' set.seed(4)
#' n <- 400
#' xy <- data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000))
#' D  <- as.matrix(dist(xy))
#' xy$z <- as.numeric(t(chol(exp(-D / 200) + diag(0.6, n))) %*% rnorm(n))
#' pts <- st_as_sf(xy, coords = c("x", "y"), crs = 32632)
#'
#' # The default profile: one level at 4.5 rows per cell, scored for
#' # pooled values, in density-weighted cells, with no variogram.
#' prof1 <- resolution_profile(pts, response_var = "z")
#' prof1
#' select_resolution(prof1)   # the count the size gives
#'
#' # A ladder of counts for plain means: n_levels asks for the ladder and
#' # estimate = NULL scores no cell value, so cp is the rule that goes
#' # with it.
#' prof <- resolution_profile(pts, response_var = "z", n_levels = 12,
#'                            estimate = NULL)
#' prof
#' # Three of the criteria, one row per level.
#' as.data.frame(prof)[, c("levels", "cp", "reliability", "moran_z")]
#' attr(prof, "bounds")$floor   # the range floor: reported, not applied
#' select_resolution(prof, criterion = "cp")
#' @export
resolution_profile <- function(data_sf, response_var = NULL, predictor_vars = NULL,
                               levels = NULL, n_levels = 20L, min_cell_n = 9L,
                               sample_n = 1500L, nstart = NULL, seed = 123L,
                               sac = "auto", select_on = c("all", "split"),
                               range_floor = FALSE,
                               partition = c("density", "kmeans"),
                               init = c("kmeans++", "random"),
                               density_power = 1, density_k = 8L,
                               iter_max = NULL,
                               estimate = "auto", obs_per_cell = "auto") {
  # A tie of a neighbour search that the rounding of the coordinates can
  # have parted is said once, when the call returns (.tie_watch()).
  tie_end <- .tie_watch("resolution_profile", "data_sf")
  on.exit(tie_end(returnValue(tie_end), data_sf), add = TRUE)
  # Which of the arguments that describe the automatic ladder the caller
  # supplied.  Read first, before any of them is altered: `obs_per_cell` is
  # resolved against them below.  A value a wrapper passes on counts as
  # supplied.
  ladder_given <- c(n_levels = !missing(n_levels), min_cell_n = !missing(min_cell_n),
                    sample_n = !missing(sample_n), range_floor = !missing(range_floor))
  select_on <- match.arg(select_on)
  partition <- match.arg(partition)
  # As match.arg() reads it, with a message that names this function when
  # the value is not one of the two.
  init <- if (identical(init, .partition_inits())) init[1L]
          else .match_init(init, "resolution_profile")
  # Whether the caller set the ladder: select_resolution() holds `reliability`
  # to the range floor only on a ladder this function built.
  levels_given <- !is.null(levels)
  if (!inherits(data_sf, "sf"))
    stop("resolution_profile(): `data_sf` must be an sf object.", call. = FALSE)
  data_sf <- .int64_to_double(data_sf, c(response_var, predictor_vars))
  if (!is.logical(range_floor) || length(range_floor) != 1L || is.na(range_floor))
    stop("resolution_profile(): `range_floor` must be TRUE or FALSE.", call. = FALSE)
  if (!is.numeric(min_cell_n) || length(min_cell_n) != 1L || !is.finite(min_cell_n) ||
      min_cell_n < 1)
    stop("resolution_profile(): `min_cell_n` must be a single number >= 1.", call. = FALSE)
  # NULL is the kind's own number of starts: the 25 this function has always
  # run for the kind "kmeans", .NSTART_DENSITY for the kind "density".  The
  # number it resolves to is the one the result records.
  if (is.null(nstart))
    nstart <- if (identical(partition, "density")) .NSTART_DENSITY else 25L
  if (!is.numeric(nstart) || length(nstart) != 1L || !is.finite(nstart) || nstart < 1)
    stop("resolution_profile(): `nstart` must be NULL or a single number >= 1.", call. = FALSE)
  if (nstart > 1e6)
    stop("resolution_profile(): `nstart` can be at most 1,000,000.", call. = FALSE)
  nstart <- as.integer(nstart)
  # The kind of partition every level of the ladder is built with, and how its
  # starts are drawn (R/partition.R).  `part` is the record the profile, its
  # selections and the seeds made from them carry.
  part <- .check_partition_args(partition, init, density_power, density_k,
                                "resolution_profile")
  # The present kind, the best of `nstart` k-means++ starts, leaves no record:
  # a profile made with it is the object it always was.
  part_default <- identical(part$kind, "kmeans") && identical(part$init, "kmeans++")
  # Iterations per start, unless `iter_max` sets them.  50 for k-means from
  # k-means++ starts, as always.  Random starts lie further from an optimum,
  # and Lloyd's iteration of the density kind takes more steps than Hartigan
  # and Wong's: 100 for both.  Over 192 density runs on 300 to 6,000 points
  # (uniform and clustered, 2 to 667 cells) the longest took 66 steps to stop
  # moving, and 5 percent took more than 40.  Larger layers take more: a
  # start that is cut off is reported after the sweep.
  if (!is.null(iter_max))
    iter_max <- .check_whole_count(iter_max, "iter_max", "resolution_profile",
                                   "iterations", null_ok = TRUE)
  part_iter <- if (!is.null(iter_max)) iter_max else if (part_default) 50L else 100L
  # These three used to fail deep inside seq() or an if() with R's own message,
  # and a fractional min_cell_n printed a ceiling that did not match it.
  if (!is.numeric(n_levels) || length(n_levels) != 1L || !is.finite(n_levels) || n_levels < 2)
    stop("resolution_profile(): `n_levels` must be a single number >= 2.", call. = FALSE)
  if (!is.numeric(sample_n) || length(sample_n) != 1L || !is.finite(sample_n) || sample_n < 3)
    stop("resolution_profile(): `sample_n` must be a single number >= 3.", call. = FALSE)
  # Above R's largest integer as.integer() gives NA.  The steps of the ladder
  # are rounded to whole counts, so 100,000 of them give every count a layer
  # can use.
  min_cell_n <- as.integer(min(floor(min_cell_n), .Machine$integer.max))
  n_levels   <- min(n_levels, 1e5)
  has_resp <- !is.null(response_var)
  has_pred <- !is.null(predictor_vars) && length(predictor_vars) > 0L
  if (has_pred && !has_resp)
    stop("resolution_profile(): `predictor_vars` needs a `response_var`.", call. = FALSE)
  # as.numeric() strips a `units` object to its number in whatever unit it
  # was written in, so set_units(1.5, "km") became a range of 1.5 CRS units
  # (metres): a floor of 41 million cells, with nothing said.  Refused by
  # name, as fold_separation() and cv_block_size_sweep() refuse it; and a
  # character string, which as.numeric() also read, with it.
  # "auto" is resolved once the ladder is known: no variogram on a ladder
  # `obs_per_cell` sets, and NULL on every other.  Until then it is NULL, so
  # that nothing below reads it as a variogram the caller supplied.
  sac_auto <- .is_auto(sac)
  if (!is.null(sac) && !sac_auto && (inherits(sac, "units") || !is.numeric(sac)))
    stop("resolution_profile(): `sac` must be NULL, \"auto\", an estimate_sac_range() ",
         "result, or a plain number in the units of the CRS the profile is computed ",
         "in (metres for lon/lat input); got ",
         if (inherits(sac, "units")) format(sac)
         else sprintf("an object of class %s", class(sac)[1L]),
         ".", call. = FALSE)
  if (sac_auto) sac <- NULL
  # `estimate` and `obs_per_cell`: what the arguments alone decide is checked
  # here, after every check above; what needs the response, once it is read.
  # A string is read by its value alone, as match.arg() reads `partition`:
  # one taken from a named vector (cfg["estimate"]) or carrying a class is
  # the string it holds.  Every comparison below is identical(), which a
  # name or a class defeats, so both are dropped here, once.
  if (is.character(estimate)) estimate <- as.character(unclass(estimate))
  if (!is.null(estimate) &&
      !(is.character(estimate) && length(estimate) == 1L && !is.na(estimate) &&
          estimate %in% c("mean", "pooled", "auto")))
    stop(sprintf(paste0("resolution_profile(): `estimate` must be NULL, \"mean\", ",
                        "\"pooled\" or \"auto\"; got %s."), .got_text(estimate)),
         call. = FALSE)
  est_named <- !is.null(estimate) && !identical(estimate, "auto")
  if (est_named && !has_resp)
    stop("resolution_profile(): `estimate` names the value of a response, so it needs ",
         "a `response_var`.", call. = FALSE)
  if (est_named && has_pred)
    stop("resolution_profile(): `estimate` cannot be combined with `predictor_vars`. ",
         "With predictors the profile scores the residuals of the response on them, ",
         "and the summary reports region values of the response itself, so the ",
         "criterion would be computed for a number nobody reports. Drop ",
         "`predictor_vars`, or leave `estimate` NULL.", call. = FALSE)
  obs_auto <- .is_auto(obs_per_cell)
  # Plain numbers: a `units` object is numeric too, and comparing one with 1
  # stops in that package's words, which name neither argument nor function.
  if (!is.null(obs_per_cell) && !obs_auto &&
      !(is.numeric(obs_per_cell) && !is.object(obs_per_cell) &&
          length(obs_per_cell) >= 1L &&
          all(is.finite(obs_per_cell)) && all(obs_per_cell >= 1)))
    stop(sprintf(paste0("resolution_profile(): `obs_per_cell` must be NULL, \"auto\", or ",
                        "numbers of at least 1 (observations per cell; fractions are ",
                        "allowed); got %s."), .got_text(obs_per_cell)), call. = FALSE)
  if (!is.null(obs_per_cell) && !obs_auto && levels_given)
    stop("resolution_profile(): pass one of `obs_per_cell` and `levels`: each sets the ",
         "ladder.", call. = FALSE)

  # A layer that mixes XY and XYZ (or XYM) geometries is read in x and y,
  # before the coerce and again after it: sf reads a layer in the dimension
  # of its first geometry.  So is one whose geometries carry M, which GEOS
  # refuses at the hull and in the coerce (.xy_if_mixed_or_m()).  The
  # profile does not return the layer, so no warning.  A row without a
  # location (an empty point, or a coordinate that is not finite or lies
  # beyond 1e150) is read on the coordinates as given: it is emptied here,
  # before the coerce and the projection, which could otherwise bring it
  # back finite, and the layer is then read as it is read with that row
  # empty.  A row at 1e200 kept as a point made the WSS NA at every level.
  # Points in an sfc_GEOMETRY column are read as the same points in
  # sfc_POINT (.typed_points()): sf::st_coordinates() refuses that class.
  data_sf <- .empty_unlocated(.xy_if_mixed_or_m(.typed_points(data_sf)))
  # Whether the layer came as points: a feature that is not one is scored at
  # the point it is reduced to, and the record of an estimate says so.
  was_points <- all(sf::st_geometry_type(data_sf, by_geometry = TRUE) == "POINT")
  # A polygon s2 cannot take a centroid of in degrees is refused in this
  # function's words, naming `data_sf` (.pointize_auto()).
  if (!was_points)
    data_sf <- .xy_if_mixed(.pointize_auto(data_sf, "resolution_profile", "`data_sf`"))
  # The bound is read again after the projection, which can take a location
  # away (a latitude beyond 90 comes back NaN).
  data_sf <- ensure_projected(data_sf)
  xy <- sf::st_coordinates(data_sf)[, 1:2, drop = FALSE]
  ok_xy <- .located_rows(data_sf)
  if (!all(ok_xy)) {
    # An R warning, as in determine_optimal_levels(): a log line alone could
    # not be caught, and spatialkit_quiet() hid it.
    .warn_and_log("resolution_profile(): dropping %d point(s) without a location (%s).",
                  sum(!ok_xy), .UNLOCATED_WHAT)
    data_sf <- data_sf[ok_xy, , drop = FALSE]
    xy <- xy[ok_xy, , drop = FALSE]
  }
  if (nrow(xy) < 3L)
    stop("resolution_profile(): fewer than three points.", call. = FALSE)

  # Sample splitting, on the full layer before the subsample, so the
  # positions index `data_sf` as passed (rows dropped above excepted).
  # The cells are geometry, and the tessellation the count is for is built on
  # every point, so the partitions, the WSS and the bounds keep the whole
  # layer; only what reads the response is held to the selection half
  # (`in_sel`, below).  The profile used to run on the half alone, and the
  # count it chose for the half's extent, point count and clusters was then
  # applied to the whole layer.
  split <- NULL
  in_sel <- NULL
  if (identical(select_on, "split")) {
    split <- .spatial_half_split(data_sf, seed = seed, caller = "resolution_profile")
    in_sel <- seq_len(nrow(xy)) %in% split$selection
    if (!all(ok_xy)) {
      # Positions refer to the layer after the drop; map them back.
      kept <- which(ok_xy)
      split$selection  <- kept[split$selection]
      split$estimation <- kept[split$estimation]
    }
    # The split cannot tell which rows a supplied variogram was fitted on, and
    # the floor, Cp's penalty and reliability all come from it: one fitted on
    # the whole layer carries the estimation half's response into the choice.
    if (!is.null(sac))
      .log_warn(paste0("resolution_profile(): select_on = \"split\" with a supplied ",
                       "`sac`: it sets the floor, Cp's penalty and reliability, so it ",
                       "must be fitted on the selection half alone, ",
                       "data_sf[attr(x, \"split\")$selection, ] (the split is the same ",
                       "for the same layer and seed). One fitted on the whole layer lets ",
                       "the estimation half's response steer the count."))
  }

  # A supplied variogram's range is a length in the CRS it was fitted in
  # (estimate_sac_range() records it as attr(sac, "crs")), and the area, the
  # floor and every distance below are measured in data_sf's.  Read in another
  # projection it moved the floor, the verdict and the reliability optimum
  # without a word: a range in US feet put the floor of a metre layer at 2
  # where the same range in metres put it at 8.  Work in the variogram's CRS,
  # as summarize_by_cell() does.  After the split, so the halves are the ones
  # a first call without the sac returned; a sac with no recorded, or a
  # geographic, CRS is taken as it is.
  sac_crs <- if (!is.null(sac)) attr(sac, "crs") else NULL
  if (inherits(sac_crs, "crs") && !is.na(sac_crs) && !isTRUE(sf::st_is_longlat(sac_crs)) &&
      !is.na(sf::st_crs(data_sf)) && !isTRUE(sf::st_crs(data_sf) == sac_crs)) {
    .log_info("resolution_profile(): working in the CRS of `sac` (%s), in which its range is a length.",
              sac_crs$input %||% "unnamed")
    # The split's boxes are in data_sf's CRS: kept as given, with the row
    # positions in the layer as passed, so a half that loses a row below is
    # boxed again without it.
    geom_given <- sf::st_geometry(data_sf)
    pos_given  <- which(ok_xy)
    data_sf <- .transform_or_stamp(data_sf, sac_crs, what = "data_sf",
                                   caller = "resolution_profile")
    xy <- sf::st_coordinates(data_sf)[, 1:2, drop = FALSE]
    # The rows without a location as given were dropped above, before this
    # move; a row the move leaves without one (a coordinate that is not
    # finite or lies beyond 1e150 in the CRS of `sac`) is dropped as they
    # were, and the halves of the split lose it too.
    ok_sac <- .located_rows(data_sf)
    if (!all(ok_sac)) {
      .warn_and_log(paste0("resolution_profile(): dropping %d point(s) without a location ",
                           "in the CRS of `sac` (%s)."),
                    sum(!ok_sac), .UNLOCATED_WHAT)
      gone <- which(ok_xy)[!ok_sac]
      ok_xy[gone] <- FALSE
      data_sf <- data_sf[ok_sac, , drop = FALSE]
      xy <- xy[ok_sac, , drop = FALSE]
      if (!is.null(split)) {
        in_sel <- in_sel[ok_sac]
        split$selection  <- setdiff(split$selection, gone)
        split$estimation <- setdiff(split$estimation, gone)
        halves <- list(selection = split$selection, estimation = split$estimation)
        split$extent <- lapply(halves, function(i)
          sf::st_bbox(geom_given[match(i, pos_given)]))
        sizes <- lengths(halves, use.names = FALSE)
        split$balance <- max(sizes) / min(sizes)
      }
      if (nrow(xy) < 3L)
        stop("resolution_profile(): fewer than three points in the CRS of `sac`.",
             call. = FALSE)
    }
  }

  resp <- NULL; pred <- NULL
  if (has_resp) {
    df <- sf::st_drop_geometry(data_sf)
    if (length(response_var) != 1L)
      stop("resolution_profile(): `response_var` must be a single column name.",
           call. = FALSE)
    if (!(response_var %in% names(df)))
      stop(sprintf("resolution_profile(): column '%s' not found.", response_var), call. = FALSE)
    if (!(is.numeric(df[[response_var]]) || is.logical(df[[response_var]])))
      stop(sprintf("resolution_profile(): `response_var` must be numeric or logical; '%s' is %s.",
                   response_var, class(df[[response_var]])[1L]), call. = FALSE)
    resp <- as.numeric(df[[response_var]])
    if (has_pred) {
      missing_p <- setdiff(predictor_vars, names(df))
      if (length(missing_p))
        stop("resolution_profile(): predictor_vars ",
             paste(sQuote(missing_p), collapse = ", "), " not found.", call. = FALSE)
      non_num <- predictor_vars[!vapply(predictor_vars, function(v)
        is.numeric(df[[v]]) || is.logical(df[[v]]), logical(1))]
      if (length(non_num))
        stop("resolution_profile(): `predictor_vars` must be numeric or logical; ",
             paste(sQuote(non_num), collapse = ", "), " not.", call. = FALSE)
      pred <- as.matrix(df[, predictor_vars, drop = FALSE])
      storage.mode(pred) <- "double"
    }
  }

  # The estimate the profile scores, now that the response is read.  "auto"
  # is the pooled value wherever naming it would not be an error, and no
  # estimate otherwise, so a call that runs without the argument runs with
  # "auto".
  est <- estimate
  if (!is.null(est)) {
    resp_logical <- has_resp && is.logical(df[[response_var]])
    resp_any     <- has_resp && any(is.finite(resp))
    if (identical(est, "auto")) {
      est <- if (has_resp && !has_pred && !resp_logical && resp_any) "pooled" else NULL
    } else {
      if (resp_logical)
        stop(sprintf(paste0("resolution_profile(): `estimate` scores the cell value ",
                            "summarize_by_cell() reports, and that function summarises ",
                            "numeric columns only; '%s' is logical. Convert it with ",
                            "as.numeric() first, or leave `estimate` NULL."), response_var),
             call. = FALSE)
      if (!resp_any)
        stop(sprintf(paste0("resolution_profile(): `estimate` needs rows with a value of ",
                            "'%s', and none has a finite one."), response_var), call. = FALSE)
    }
  }
  # The ladder `obs_per_cell` sets: sizes, largest first, or none.  "auto"
  # gives way to a ladder the caller describes (`levels`, or any of the four
  # arguments of the automatic ladder), and is otherwise the size that goes
  # with the estimate: one for pooled values, seven for plain means, none
  # without an estimate.
  # (`ladder_sizes`, not `sizes`: the sweep below keeps the points per cell
  # of a level under that name.)
  ladder_sizes <- NULL
  sizes_auto <- FALSE
  if (obs_auto) {
    if (!levels_given && !any(ladder_given)) {
      ladder_sizes <- if (identical(est, "pooled")) .OBS_PER_CELL_DEFAULT
                      else if (identical(est, "mean")) .OBS_PER_CELL_LADDER
      sizes_auto <- !is.null(ladder_sizes)
    }
  } else if (!is.null(obs_per_cell)) {
    ladder_sizes <- sort(unique(as.numeric(obs_per_cell)), decreasing = TRUE)
    # `range_floor = FALSE` asks for what a ladder of sizes does anyway.
    unused <- names(ladder_given)[ladder_given &
                                    (names(ladder_given) != "range_floor" | range_floor)]
    if (length(unused))
      .warn_classed("spatialkit_ladder_unused",
                    paste0("resolution_profile(): %s %s not read when `obs_per_cell` sets ",
                           "the ladder: the levels are the sizes asked for, and the centres ",
                           "are fitted to every row. Leave `obs_per_cell` NULL for the ",
                           "ladder %s."),
                    .and_text(sprintf("`%s`", unused)),
                    if (length(unused) > 1L) "are" else "is",
                    if (length(unused) > 1L) "they describe" else "it describes",
                    data = list(unused = unused, obs_per_cell = ladder_sizes))
  }
  size_ladder <- !is.null(ladder_sizes)
  # No variogram is estimated or read on a ladder of sizes under sac = "auto".
  no_vg <- sac_auto && size_ladder

  cleanup <- .with_seed(seed)
  on.exit(cleanup(), add = TRUE)

  # Rows the response criteria can read: a finite response and, with
  # predictors, finite predictors.  The rest stay in the geometry.
  resp_ok <- NULL
  if (has_resp) {
    resp_ok <- is.finite(resp)
    if (has_pred) resp_ok <- resp_ok & apply(is.finite(pred), 1L, all)
    if (!all(resp_ok))
      .log_warn(paste0("resolution_profile(): %d of %d row(s) have a missing or ",
                       "non-finite %s; they stay in the geometry but are left out ",
                       "of the OLS fit, the RSS, Cp, Moran's z and the rows the ",
                       "support ceiling counts."),
                sum(!resp_ok), length(resp_ok),
                if (has_pred) "response or predictor" else "response")
  }

  # The bounds describe the layer the cells will be built on and aggregated
  # over, so they are read off every point: the extent, the distinct
  # locations and the number of points that carry a response.  Only the
  # k-means work below runs on the subsample.  The support ceiling, the
  # verdict, Cp's penalty and the reliability used to take n from the
  # subsample, which capped every layer larger than sample_n at
  # floor(sample_n / min_cell_n) cells and made the answer depend on sample_n.
  # The support ceiling counts the rows that carry a response (`n_support`),
  # as Cp's variance term and the reliability do: a cell's mean is built from
  # those rows.  It used to count every point, so 900 points with a response
  # on 225 got a ceiling of 100 "from min_cell_n = 9" at 2.25 scored rows per
  # cell, and at a Cp pick of 84 cells summarize_by_cell() returned 4 cells
  # with no mean and 21 with no interval.  A geometry-only profile counts
  # every point, and so does one in which no row has a response: nothing can
  # be scored there, and the geometry columns keep their ladder.
  n_all  <- nrow(xy)
  n_resp <- if (has_resp) sum(resp_ok) else n_all
  n_support <- if (has_resp && n_resp > 0L) n_resp else n_all
  # The rows with a finite response, whatever the predictors hold.  Where
  # the predictors leave none of them complete, the layer has a response and
  # nothing is scored, which spatialkit_no_scored_rows says below and the
  # bounds record (`n_response_only`) carries for summary() and
  # select_resolution().
  n_resp_only <- if (has_resp) as.integer(sum(is.finite(resp))) else NA_integer_
  no_complete <- has_resp && has_pred && n_resp == 0L && n_resp_only > 0L
  hull <- sf::st_convex_hull(sf::st_union(sf::st_geometry(data_sf)))
  # In the CRS's unit squared, as the range and every distance below are in
  # its unit: sf::st_area() gives square metres for a unit it has no name
  # for (a +to_meter of 1e6, or 3.28), which put a floor of 3 at 31 in units
  # of 3.28 m and stopped the profile in units of 1000 km (.planar_area()).
  area <- suppressWarnings(.planar_area(hull))
  bb   <- sf::st_bbox(data_sf)
  bbw  <- as.numeric(bb["xmax"] - bb["xmin"]); bbh <- as.numeric(bb["ymax"] - bb["ymin"])
  if (!is.finite(area) || area <= 0) area <- bbw * bbh
  # Counted as stats::kmeans() is handed them (.n_locations()), so the count
  # does not move with the unit or the origin.
  n_uniq_all <- .n_locations(xy)

  # Subsample, keeping everything aligned, from the rows in a canonical order:
  # the subsample and every k-means++ draw index rows, so the same layer with
  # its rows permuted used to get different cells and a different count (a
  # WSS 2.6 percent apart and Cp picks of 222, 173 and 135 cells over
  # permutations of one 2000-point layer).  Coordinates first; the response
  # and the predictors break ties between repeat visits to one location.
  # Every point is reordered even with no subsample to draw.  First
  # coordinates equal but for their last bits are one column, ordered by the
  # second coordinate (.near_columns()): on gridded locations those bits move
  # with the unit and the origin, and with them the rows a subsample draws.
  ord <- do.call(order, c(list(.near_columns(xy[, 1], xy[, 2]), xy[, 2], xy[, 1]),
                          if (has_resp) list(resp),
                          if (has_pred) lapply(seq_len(ncol(pred)), function(j) pred[, j])))
  # What the estimate's columns read: every row of the layer with a finite
  # response (of the selection half under select_on = "split"), in that
  # order.  Kept here, before the subsample overwrites the layer's
  # coordinates, response and flags with its own.
  lay <- NULL
  if (!is.null(est)) {
    scored <- resp_ok[ord]
    if (!is.null(in_sel)) scored <- scored & in_sel[ord]
    lay <- list(xy = unname(xy[ord[scored], , drop = FALSE]), y = resp[ord[scored]])
  }
  # Under select_on = "split", the rows of the selection half with a finite
  # response (and every predictor), counted on the layer before the
  # subsample: with an estimate, the rows it reads.  Kept on the split
  # (`n_response`), where summary() and select_resolution() read that the
  # half has none, with or without an estimate.
  n_sel_resp <- NA_integer_
  if (has_resp && !is.null(in_sel)) {
    n_sel_resp <- as.integer(sum(resp_ok & in_sel))
    split$n_response <- n_sel_resp
  }
  # A size is a number of rows of the layer, so the centres of a ladder of
  # sizes are fitted to every row: no subsample is drawn, and `sample_n` is
  # not read.
  idx <- if (!size_ladder && n_all > sample_n) ord[sample(seq_len(n_all), sample_n)] else ord
  # The centres of such a ladder are fitted to the subsample, and at a few
  # subsample rows per cell they are far from the centres a fit to every row
  # gives: a few steps of the kind's own iteration on every row, from the
  # same centres, lower the rows' within-cell sum of squares a long way.
  # Without an estimate every column is read off the subsample, so
  # select_resolution() refits the level it chooses to every point before
  # its seeds are handed on (.refit_level()), from the coordinates kept
  # here, in the same order, with the same iteration limit.  An estimate is
  # scored on every row of the layer (`lay`) in the cells of the centres as
  # fitted, so those are the cells its record describes and the cells
  # summarize_by_cell() checks: they are handed on as they are, and nothing
  # is kept to refit them.
  refit_rows <- if (length(idx) < n_all && is.null(est))
    list(xy = unname(xy[ord, , drop = FALSE]), iter_max = as.integer(part_iter))
  else NULL
  # The layer's rows with a response, for the cells that carry a mean (`cp`).
  xy_resp <- if (has_resp && n_resp > 0L && n_resp < n_all)
    unname(xy[resp_ok, , drop = FALSE])
  xy <- xy[idx, , drop = FALSE]
  data_sf <- data_sf[idx, , drop = FALSE]
  if (has_resp) { resp <- resp[idx]; resp_ok <- resp_ok[idx] }
  if (has_pred) pred <- pred[idx, , drop = FALSE]
  if (!is.null(in_sel)) in_sel <- in_sel[idx]
  n <- nrow(xy)
  # The integer that seeds each level's partition (see the loop over the
  # levels below), drawn after the subsample and before anything that runs
  # only on some calls (the variogram).  Every level drew from the one
  # stream in ladder order, so a level's cells, and every column read off
  # them, depended on which other levels the ladder held: on twelve
  # clusters the 20-cell level of the ladder 10, 20, 30, 40 and of the
  # ladder 20, 30, 40 had other cells, and dropping low levels that did
  # not win moved the count select_resolution() chose.  The bound keeps the
  # integer plus any level (at most n - 1) an integer.
  level_seed <- sample.int(.Machine$integer.max - n, 1L)

  # The variable the cells have to represent: the response, or what the
  # predictors leave of it.  Rows with a non-finite value drop out of the RSS
  # and the Moran statistic but stay in the geometry, and so, under
  # select_on = "split", do the rows of the estimation half.
  # A response whose raw values lose their spread to rounding (1e15 plus a
  # spread of 1) is scored about its centre (.regression_centre()), so that
  # the OLS fit and Moran's regression on an intercept do not work on the
  # rounding of the offset.  Nothing read off `y` changes under a shift.
  # The centre is 0 for every other response, except where the residuals of
  # the raw values show no spread (below).
  variable <- NA_character_
  y <- NULL
  y_centre <- 0
  resid_fit <- NULL
  if (has_resp) {
    use <- if (is.null(in_sel)) resp_ok else resp_ok & in_sel
    y <- rep(NA_real_, n)
    y_centre <- .regression_centre(resp[use])
    y[use] <- resp[use] - y_centre
    variable <- "response"
    # No complete row: there is nothing to fit, and nothing is scored.  The
    # fit on zero rows raised base R's bare "number of rows of result is not
    # a multiple of vector length" and logged that the raw response was
    # scored, which no row was.
    if (has_pred && any(use)) {
      # Fitted on the complete rows only.  lm.fit() refuses any NA, and a
      # first fit on every row turned one missing value into "the OLS fit
      # failed": the raw response, trend and all, was then scored against a
      # variogram estimate_sac_range() had fitted to the residuals.
      # A predictor at an offset (1e8 plus a spread of 1), which the raw fit
      # drops as collinear with the intercept or fits on the rounding of the
      # offset, is fitted about its centre (.lm_fit_centred()), and so is
      # the refit below.
      X_fit <- cbind(1, pred[use, , drop = FALSE])
      fit <- NULL
      centres <- NULL
      if (sum(use) > ncol(pred) + 1L) {
        kept <- .lm_fit_centred(X_fit, resp[use] - y_centre)
        fit <- kept$fit
        X_fit <- kept$X
        centres <- kept$centres
      }
      # A response whose raw values show their spread through a trend (1e15
      # plus 1e5 times a predictor plus a spread of 1) is fitted on its raw
      # values, and the rounding of that fit at the offset is of the order
      # of the spread.  So where its residuals show no spread to the raw
      # bound of the test for `cp` below, the fit is taken again about the
      # response's centre (.residual_centre()), and those residuals are
      # scored and tested.  Where they show spread nothing changes.
      if (!is.null(fit) && !inherits(fit, "try-error") && y_centre == 0) {
        e0 <- fit$residuals
        if (isTRUE(sum((e0 - mean(e0))^2) <= 100 * .Machine$double.eps^2 *
                     max(sum(e0^2), sum(resp[use]^2)))) {
          c0 <- .residual_centre(resp[use])
          fit0 <- if (c0 != 0)
            try(stats::lm.fit(x = X_fit, y = resp[use] - c0), silent = TRUE)
          if (!is.null(fit0) && !inherits(fit0, "try-error")) {
            fit <- fit0
            y_centre <- c0
          }
        }
      }
      if (!is.null(fit) && !inherits(fit, "try-error")) {
        y[use] <- fit$residuals
        # The fit, for the test for `cp` below (.residuals_rounding()), on
        # the predictors as given where they were centred
        # (.rounding_design()).
        rd <- .rounding_design(X_fit, fit$coefficients, centres)
        resid_fit <- list(yd = resp[use] - y_centre, X = rd$X, b = rd$b)
        # The size of each row's terms in the fit as taken, which bounds the
        # rounding of its residual: rows of one location and one value have
        # residuals that differ by that rounding alone, and the fallback for
        # Cp's noise variance reads their sum of squares as 0.
        b_fit <- as.numeric(fit$coefficients)
        b_fit[!is.finite(b_fit)] <- 0
        resid_fit$size <- rep(NA_real_, n)
        resid_fit$size[use] <- abs(resid_fit$yd) + drop(abs(X_fit) %*% abs(b_fit))
        variable <- "residuals"
      } else {
        .log_warn(paste0("resolution_profile(): the OLS fit on `predictor_vars` failed ",
                         "on the %d complete row(s); scoring the raw response."),
                  sum(use))
      }
    }
  }

  # The distinct locations.  `n_uniq_all` is the layer's (see above);
  # `n_uniq` is the subsample's, the locations k-means can place centres on.
  n_uniq  <- .n_locations(xy)
  if (n == n_all) n_uniq_all <- n_uniq
  # k-means can put a centre on every distinct location but no more, and
  # stats::kmeans() refuses as many centres as points (see the present
  # ladder's ceiling, below).
  k_cap_all    <- min(n_uniq_all, n_all - 1L)

  # The two optional backends.  Each is asked for once, when a step first
  # needs the answer, and every later step is handed that answer: the fits,
  # each row's nearest centre, the estimate's fit, Moran's z and the guards.
  # These are the answers each of those steps reads by default, and a step
  # that never reads one never asks: a geometry-only profile of the kind
  # "kmeans" loads neither package, as it never has.
  backend <- local({
    known <- c(FNN = NA, Matrix = NA)
    function(pkg) {
      if (is.na(known[[pkg]])) known[[pkg]] <<- isTRUE(.has_backend(pkg))
      known[[pkg]]
    }
  })
  # Without FNN each scored row is compared with every centre of a level to
  # find its own.  The finest level is the largest such search.
  centre_guard <- function(finest)
    if (!is.null(est) && !backend("FNN"))
      .work_guard(as.numeric(length(lay$y)) * finest, .exact_pairs_max(),
                  what = "nearest centre", caller = "resolution_profile",
                  search = sprintf("finding the nearest of %d centres for each of %d rows",
                                   finest, length(lay$y)))
  # On a ladder of sizes the count grows with the rows, so two costs that the
  # subsample bounds on every other ladder are bounded here: the search
  # behind the density kind's weights without FNN, which compares every pair
  # of distinct locations, and the fits themselves.  The finest level follows
  # from the rows and the finest size alone (.size_ladder() gives the same
  # number below), so the guards run before the variogram is estimated: a
  # call one of them stops has fitted nothing and raised no warning about a
  # column it never returns.
  if (size_ladder) {
    finest <- .finest_level(n_support, ladder_sizes, k_cap_all)
    if (identical(part$kind, "density") && density_power > 0 && !backend("FNN"))
      .work_guard(as.numeric(n_uniq_all)^2, .exact_pairs_max(), what = "density weights",
                  caller = "resolution_profile",
                  search = sprintf(paste0("the neighbour search behind the weights of ",
                                          "partition = \"density\", over %d distinct locations,"),
                                   n_uniq_all))
    .fit_guard(n_all, finest, nstart, part, part_iter, backend("FNN"))
    centre_guard(finest)
  }

  # The rows of the subsample the response criteria read (under select_on =
  # "split", those of the selection half): what a fitted cell is scored on.
  n_scored <- if (has_resp) sum(is.finite(y)) else NA_integer_
  # On every other ladder the finest level is known before the variogram
  # too: the largest of the caller's `levels` the locations allow, or else
  # the ceiling, and neither reads the variogram.  So `levels` is checked,
  # and the estimate's search of each scored row's nearest centre bounded,
  # before the variogram is estimated and read.  They came after it, and a
  # call they stopped had warned what `cp` and `reliability` would take from
  # a variogram that no column ever read.
  if (!size_ladder) {
    by_support <- floor(n_support / min_cell_n)
    # The ceiling is the smallest of what the layer's point count supports,
    # what its distinct locations allow and, when the fits run on a subsample,
    # what the subsample can fit: two of its points per cell.  k-means can put
    # a centre on every distinct location but no more, and stats::kmeans()
    # refuses as many centres as points, so that bound is the distinct
    # locations when some repeat and one short of the points when none do.  It
    # used to be one short of the distinct locations in every case, which
    # dropped k = 5 on five stations visited thirty times each.  Which bound
    # holds is recorded (below), because the print and the "bound is
    # choosing" notes name it.
    k_cap_fit    <- min(n_uniq, n - 1L)
    data_ceiling <- min(by_support, k_cap_all)
    # Two scored subsample rows per cell, not two subsample points: with 20,000
    # points, a response on 5,000 and sample_n = 1500, half the subsample left
    # about 0.5 scored rows per cell at a ceiling of 750.
    fit_rows     <- if (has_resp && n_resp > 0L) n_scored else n
    fit_cap      <- if (n < n_all) min(floor(fit_rows / 2), k_cap_fit) else Inf
    # A ladder the caller set is scored as given.  Settled here, before the
    # messages below, because they name it: with `levels = 2:4` on ten points
    # the warning said "the profile scores 2 cells" over a table of three
    # levels.
    if (levels_given) {
      levels <- sort(unique(trunc(as.numeric(levels))))
      # The bound is the subsample's where there is one.  A level above it
      # used to vanish from the table without a word, though the layer has
      # the points for it.
      gone   <- levels[levels < 2L | levels > k_cap_fit]
      levels <- as.integer(levels[levels >= 2L & levels <= k_cap_fit])
      why <- if (length(gone))
        sprintf("%s: a level needs 2 to %d cells here%s",
                paste(format(gone, scientific = FALSE, trim = TRUE), collapse = ", "), as.integer(k_cap_fit),
                if (n < n_all && any(gone > k_cap_fit & gone <= k_cap_all))
                  sprintf(paste0(", the most the subsample of %d of the %d ",
                                 "points can hold. Raise `sample_n` for more"),
                          n, n_all)
                else "")
      if (!length(levels))
        stop("resolution_profile(): no usable value in `levels`",
             if (is.null(why)) "" else paste0(" (", why, ")"), ".", call. = FALSE)
      if (length(gone))
        .warn_and_log("resolution_profile(): dropped from `levels`: %s.", why)
    }
    # Fewer than two cells that meet min_cell_n, or one distinct location, is
    # no ladder at all.  The ceiling used to be raised to 2 without a word:
    # ten points at min_cell_n = 9 came back as "ceiling 2 from min_cell_n",
    # supported.
    too_few <- data_ceiling < 2
    ceiling_L    <- max(2L, as.integer(min(data_ceiling, fit_cap)))
    # The ladder built below ends at the ceiling.
    centre_guard(if (levels_given) max(levels) else ceiling_L)
  }

  # Variogram: supplied, or estimated on the subsample (its selection half
  # under select_on = "split": the range reads the response).
  vg <- NULL
  # The messages below name the variogram as the caller knows it: their own
  # `sac`, or the one estimated here.  They said "`sac`" either way, and
  # told a caller who had passed none to pass a different one.
  sac_given <- !is.null(sac)
  sac_what  <- if (sac_given) "`sac`"
               else "the variogram estimated from `response_var` (attr(<profile>, \"sac\"))"
  if (!no_vg && is.null(sac) && has_resp && requireNamespace("gstat", quietly = TRUE)) {
    # Whatever the estimate prints to standard output is held here and logged
    # once: neither suppressWarnings() nor spatialkit_quiet() reaches a
    # print().  estimate_sac_range() fits its model without gstat's iterative
    # fit, whose "a possible solution MIGHT be to scale semivariances and/or
    # distances" this was written for (nine times on one profile of 2,634
    # points), so nothing is expected here now.
    printed <- character(0)
    sac <- tryCatch({
      sac_est <- NULL
      printed <- utils::capture.output(
        sac_est <- suppressWarnings(estimate_sac_range(
          if (is.null(in_sel)) data_sf else data_sf[in_sel, , drop = FALSE],
          response_var,
          predictor_vars = if (has_pred) predictor_vars else NULL,
          seed = seed)),
        type = "output")
      sac_est
    }, error = function(e) {
      .log_warn("resolution_profile(): estimate_sac_range() failed (%s); no variogram-based columns.",
                conditionMessage(e))
      NULL
    })
    if (length(printed))
      .log_info("resolution_profile(): the variogram fit printed %d line(s) to the console, held back here: %s",
                length(printed), paste(unique(printed), collapse = " | "))
  }
  range_eff <- NA_real_
  # What Cp's noise variance may not exceed, and whether the variogram's
  # nugget is the fit's lower bound (both read off `sac` below).
  cp_cap <- NA_real_
  nugget_bound <- FALSE
  if (!is.null(sac)) {
    vm <- attr(sac, "variogram_model")
    r  <- suppressWarnings(as.numeric(sac))[1L]
    if (is.finite(r) && r > 0) range_eff <- r
    # A REJECTED range (NA with a `rejected_reason`) still carries a model,
    # as evidence for the rejection, and that model used to be read as if it
    # had been accepted: reliability then took a correlation function whose
    # range could be many times the extent, which pins its optimum to the
    # first level, and nothing said so.  Here the nugget, fitted at the short
    # lags, still serves Cp; the correlation function, which is the
    # unidentified range, does not.  Three refusals are whole.  A model
    # marked as not converged: its nugget and sill are where the fit stopped
    # without a minimum.  A range below the shortest lag: the structure
    # cannot be told from a nugget, so the split between the two is exactly
    # what is not identified.  On white noise detrended by REML that model's
    # nugget was 6e-7 on a sill of 0.99, and Cp, with no penalty, ran to the
    # support ceiling (7 cells with the nugget at 0.98).  And a layer with no
    # spatial structure, further down.
    rejected <- attr(sac, "rejected_reason")
    rejected <- if (!is.finite(r) && length(rejected)) as.character(rejected)[1L] else NULL
    # Whether the model converged is read off the model, not off the reason.
    # estimate_sac_range() gives a refusal one reason and marks the model
    # besides: attr(model, "converged") is FALSE when the least-squares
    # criterion is still falling at an edge of the ranges searched (a
    # variogram with no sill inside four cutoffs), and such a fit is refused
    # as "fitted range exceeds the largest lag fitted".  Its nugget is then
    # that edge and not a fitted value: with an east-west trend on an
    # exponential field (300 points, 25 draws) Cp was given nuggets of
    # 1.18-1.62 where the field's was 0.1.  See .vgm_converged().  A sac that
    # carries no flag (made by hand, built from REML parameters, or saved
    # before the flag existed) is judged by its reason; and a reason that
    # says the fit did not converge, which only a stored object carries, is
    # believed whatever the flag says.
    not_converged <- !is.null(rejected) &&
      (isFALSE(.vgm_converged(vm)) || grepl("converge", rejected, fixed = TRUE))
    cor_fn <- if (is.data.frame(vm)) .vgm_correlation_fn(vm) else NULL
    # A refused range leaves the correlation function unused, tilted or not.
    if (!is.null(cor_fn) && is.null(rejected))
      .refuse_tilted_vgm(vm, "resolution_profile")
    if (!is.null(cor_fn)) {
      vg <- list(nugget = .vgm_nugget_of(vm),
                 psill  = sum(as.numeric(vm$psill[as.character(vm$model) != "Nug"])),
                 range  = range_eff, model = vm, cor_fn = cor_fn,
                 detrended = if (length(attr(sac, "detrended")) == 1L)
                   as.logical(attr(sac, "detrended")) else NA)
      if (!is.finite(vg$nugget)) vg$nugget <- 0
      if (!is.finite(vg$psill) || vg$psill <= 0) vg <- NULL
      else vg$cor_fn <- .structured_correlation_fn(cor_fn, vg$nugget, vg$psill)
    }
    # The semivariance of nearest-neighbour pairs, which estimate_sac_range()
    # computes with no model (attr(sac, "short_lag_semivariance")).  A
    # semivariance does not fall as the lag shrinks, so it bounds the nugget
    # from above, and Cp's noise variance is held to it whatever its source.
    # A noise variance above it is contradicted by the closest pairs: one
    # that is too large stops Cp early.  A value of 0 holds nothing: it would
    # take away the penalty that the refusal of a nugget at its bound keeps.
    cp_cap <- suppressWarnings(as.numeric(attr(sac, "short_lag_semivariance",
                                               exact = TRUE))[1L])
    if (length(cp_cap) != 1L || !is.finite(cp_cap) || cp_cap <= 0) cp_cap <- NA_real_
    # A nugget at the fit's lower bound (0, or at most 1e-4 of the sill) is
    # the bound and not an estimate: estimate_sac_range() marks it as
    # `nugget_at_bound`, and a sac that carries no mark is judged by the same
    # rule.  As Cp's noise variance it is no penalty at all, and Cp then fell
    # with every finer level to the ceiling whatever the field.  Cp does not
    # take it: its noise variance comes from the finest level instead (see
    # below).  Its range and sill still serve `reliability`.  Anything up to
    # 1e-4 of the sill: a REML fit stops short of its bound, and a nugget of
    # 6e-7 on a sill of 0.99 slipped past a test for exactly 0.
    nugget_bound <- .nugget_at_bound(vg, sac)
    # What a warning that refuses the nugget says of Cp's noise variance.
    held <- if (is.finite(cp_cap))
      sprintf(", held to the semivariance of nearest-neighbour pairs (%.3g)", cp_cap)
    else ""
    # What `cp` is left with when the variogram gives it no nugget, one clause
    # for every refusal and log line below: the fallback reads the finest
    # level whose cells hold at least two scored rows on average, and with
    # none (only finer `levels` were asked for, or the response is missing on
    # most rows) `cp` is NA at every level.  "From the finest level" alone
    # was untrue there.
    cp_finest <- sprintf(paste0("`cp` takes its noise variance from the finest level whose ",
                                "cells hold at least two scored rows on average%s, and is NA ",
                                "at every level when none does"), held)
    if (!is.null(vg) && !is.null(rejected)) {
      # Classed, so a script can tell this outcome from the others without
      # reading the text: the variogram gives no usable range, and `reason`
      # says why.  `nugget_used` is whether Cp may still take its nugget.
      unusable <- function(fmt, ..., nugget_used)
        .warn_classed("spatialkit_variogram_unusable", fmt, ...,
                      data = list(reason = rejected, converged = .vgm_converged(vm),
                                  nugget = vg$nugget, nugget_used = nugget_used))
      if (not_converged) {
        # Both facts are named: why the range was refused, and that the fit
        # behind it did not converge, which the reason leaves out whenever it
        # names the other ground.  The close says what `cp` is left with in
        # every case.  The fallback further down reads the residual mean
        # square of the finest level whose cells hold at least two scored
        # rows on average, and where no level does (only finer `levels` were
        # asked for, or the response is missing on most rows) `cp` is NA at
        # every level.  "From the finest level" alone was untrue there, and
        # more sacs arrive here now that the model's own verdict is read: one
        # refused as past the lags gave `cp` 0.82 and 0.87 from its nugget of
        # 0.5 at 200 and 250 cells of 300 points, and gives NA.
        unusable(paste0("resolution_profile(): %s reports no usable range (%s)%s; ",
                        "its nugget and sill are where the fit stopped without ",
                        "reaching a minimum, not ",
                        "fitted values, so neither is used: `reliability` is NA and ",
                        "%s."),
                 sac_what, rejected,
                 if (grepl("converge", rejected, fixed = TRUE)) ""
                 else ", and its variogram model did not converge",
                 cp_finest, nugget_used = FALSE)
        vg <- NULL
      } else if (grepl("shortest lag", rejected, fixed = TRUE)) {
        unusable(paste0("resolution_profile(): %s reports no usable range (%s): ",
                        "a structure that dies out before the closest pairs of ",
                        "points cannot be told from a nugget, so its nugget (%.3g) ",
                        "is not identified either: `reliability` is NA and %s."),
                 sac_what, rejected, vg$nugget, cp_finest, nugget_used = FALSE)
        vg <- NULL
      } else if (.sac_no_structure(sac)) {
        # A variogram refused because the response shows no spatial structure
        # (.sac_no_structure(), R/utils.R).  estimate_sac_range() attaches a
        # pure nugget to that refusal, which has no correlation function and
        # does not reach this branch: it takes the log line below.  This is
        # for a sac that says so and still carries a model with a range (one
        # built by hand, or stored by a version that attached the fitted
        # model).  On white noise such a model's nugget is whatever a
        # spurious short range left of the variance: 0 to 0.65 against a true
        # 1 on simulated layers, with which Cp ran to 24 to 100 cells of 100.
        # Its nugget is no more identified than its range, so Cp takes its
        # noise variance from the finest level, as for a range below the
        # shortest lag.
        unusable(paste0("resolution_profile(): %s reports no usable range (%s), ",
                        "so its nugget (%.3g) is not a fitted value either: ",
                        "`reliability` is NA and %s."),
                 sac_what, rejected, vg$nugget, cp_finest, nugget_used = FALSE)
        vg <- NULL
      } else if (nugget_bound) {
        # The range is refused and the nugget is the fit's bound: Cp takes
        # neither (see the rule above), and the warning on its noise variance
        # follows the sweep.
        unusable(paste0("resolution_profile(): %s reports no usable range (%s), and ",
                        "its nugget (%.3g) is at the fit's lower bound, which is not an ",
                        "estimate: `reliability` needs the range and is NA, and %s."),
                 sac_what, rejected, vg$nugget, cp_finest, nugget_used = FALSE)
        vg$cor_fn <- NULL
      } else {
        unusable(paste0("resolution_profile(): %s reports no usable range (%s). ",
                        "`cp` still takes its nugget (%.3g), fitted at the short lags%s; ",
                        "`reliability` needs the range and is NA."),
                 sac_what, rejected, vg$nugget,
                 if (is.finite(cp_cap) && vg$nugget > cp_cap)
                   sprintf(", held to the semivariance of nearest-neighbour pairs (%.3g)", cp_cap)
                 else "",
                 nugget_used = TRUE)
        vg$cor_fn <- NULL
      }
    } else if (is.null(vg)) {
      if (.sac_no_structure(sac))
        .log_info(paste0("resolution_profile(): %s found no spatial structure (%s), ",
                         "and its model is a pure nugget; `reliability` is NA and %s."),
                  sac_what, rejected %||% "no reason recorded", cp_finest)
      else
        .log_info(paste0("resolution_profile(): the variogram carries no usable model; ",
                         "`reliability` is NA and %s."), cp_finest)
    }
    # The variogram has to describe the variable the profile scores.  A
    # residual variogram's nugget put into Cp for the raw response (or the
    # reverse) moved the Cp pick from 2-4 cells to the ceiling of 44 in five
    # of five simulated fields, silently.  A hand-built sac that does not say
    # which it is cannot be checked.
    if (!is.null(vg) && !is.na(vg$detrended) && !is.na(variable) &&
        !identical(vg$detrended, identical(variable, "residuals")))
      .warn_and_log(paste0("resolution_profile(): %s is a variogram of %s, but the ",
                           "profile scores %s, so `cp` and `reliability` take their ",
                           "nugget, sill and range from a different variable. Pass a ",
                           "`sac` fitted to %s."),
                    sac_what,
                    if (vg$detrended) "detrended residuals" else "the raw response",
                    if (identical(variable, "residuals"))
                      "the OLS residuals on `predictor_vars`" else "the raw response",
                    if (identical(variable, "residuals"))
                      "the same residuals (predictor_vars as here)"
                    else "the raw response (no predictor_vars)")
  }

  # Bounds.  `area`, `n_uniq_all`, `n_all` and `k_cap_all` are the layer's
  # and `n_uniq` the subsample's (see above); `n_scored` is the subsample's
  # scored rows (above).
  # What a row has to carry to be scored, in the words of the messages: with
  # predictors a row with a response and no predictor is left out as well,
  # and "450 of the 900 points carry a response" was said of a layer on
  # which every point had one.
  rows_carry <- if (has_pred) "a response and every predictor" else "a response"
  # Kept as a double until the comparison: a short range on a continental
  # extent puts area / range^2 past .Machine$integer.max, and as.integer() of
  # that is NA, which turned the "not supported" branch into an abort.
  floor_raw <- if (is.finite(range_eff) && range_eff > 0)
    max(2, ceiling(area / range_eff^2)) else 2
  floor_L   <- if (floor_raw <= .Machine$integer.max) as.integer(floor_raw) else NA_integer_
  support_what <- if (n_support < n_all) paste("rows with", rows_carry) else "points"
  if (size_ladder) {
    # A ladder of sizes: the levels are the counts the sizes give, scored as
    # given, and the finest size takes the part `min_cell_n` has in the
    # ceiling, the verdict and the warning (.size_ladder()).
    sl <- .size_ladder(ladder_sizes, sizes_auto, n_support, n_all, n_uniq_all, k_cap_all,
                       floor_raw, range_eff, support_what, rows_carry)
    levels       <- sl$levels
    supported    <- sl$supported
    ceiling_L    <- sl$ceiling
    ceiling_from <- sl$ceiling_from
  } else {
    # The ceiling, its parts and the caller's `levels` were settled before
    # the variogram (above); which bound sets the ceiling is recorded here.
    ceiling_from <- if (k_cap_all < 2L) "fewer than two distinct locations"
                    else if (by_support < 2) "fewer than two supported cells"
                    else if (fit_cap < data_ceiling) "sample_n"
                    else if (by_support <= k_cap_all)
                      (if (n_support < n_all) "min_cell_n (rows with a response)" else "min_cell_n")
                    else "distinct locations"
    # Said when the rows that are not scored moved the ceiling, in terms of
    # the bound in force.  It used to name min_cell_n whichever bound held:
    # with 20,000 points, 5,000 scored and sample_n = 1500 it read "185 cells,
    # not the 750 that every point at min_cell_n = 9 would give", where both
    # numbers are sample_n's (half the 370 scored subsample rows, and half the
    # subsample) and min_cell_n allows 555 and 2,222.
    if (n_support < n_all && !too_few) {
      all_fit_cap <- if (n < n_all) min(floor(n / 2), k_cap_fit) else Inf
      all_by      <- min(floor(n_all / min_cell_n), k_cap_all)
      all_ceiling <- max(2L, as.integer(min(all_by, all_fit_cap)))
      all_what    <- if (all_fit_cap < all_by) "half the subsample"
                     else sprintf("every point at min_cell_n = %d", min_cell_n)
      # On a subsample `cell_resp_mean` counts subsample rows, and the cells of
      # the layer hold more by this factor (12.3 against 167 in the case above).
      # Under the split both count the selection half's rows: `n_scored` is
      # that half's rows of the subsample, so the layer's are that half's too
      # (`n_sel_resp`).  Over the rows of both halves the factor came out about
      # twice as large.  With no scored row of the subsample there is no
      # factor, and the sentence that gives it is left out: it printed
      # "about NA times as many".
      split_rows <- !is.na(n_sel_resp)
      per_layer <- if (n < n_all && isTRUE(n_scored > 0L))
        (if (split_rows) n_sel_resp else n_support) / n_scored else NA_real_
      if (all_ceiling != ceiling_L) {
        msg <- if (identical(ceiling_from, "sample_n"))
          sprintf(paste0("resolution_profile(): %s, so the ceiling is %d cells, two scored ",
                         "subsample rows per cell, not the %d that %s would give. `sample_n` ",
                         "sets this ceiling, not `min_cell_n`: the layer's %d rows with %s ",
                         "support %d cells at min_cell_n = %d, and a larger `sample_n` raises ",
                         "the ceiling towards that.%s"),
                  # Under the split the ceiling counts the selection half's
                  # rows of the subsample, the rows the criteria read: "0 of
                  # the 500 points of the subsample carry a response" was said
                  # of a subsample in which about half of them did, all in the
                  # estimation half.
                  if (split_rows)
                    sprintf(paste0("%d of the %d points of the subsample carry %s in the ",
                                   "selection half, the half the criteria read under ",
                                   "select_on = \"split\" (%d of the layer's %d carry %s ",
                                   "in either half)"),
                            n_scored, n, rows_carry, n_support, n_all, rows_carry)
                  else
                    sprintf("%d of the %d points of the subsample carry %s (%d of the layer's %d)",
                            n_scored, n, rows_carry, n_support, n_all),
                  ceiling_L, all_ceiling, all_what,
                  n_support, rows_carry, as.integer(min(by_support, k_cap_all)), min_cell_n,
                  if (is.finite(per_layer))
                    sprintf(paste0(" `cell_resp_mean` counts the scored rows of the subsample ",
                                   "per occupied cell; the cells of the layer hold about %.3g ",
                                   "times as many."), per_layer)
                  else "")
        else
          sprintf(paste0("resolution_profile(): %d of the %d points carry %s, so the ceiling ",
                         "is %d cells, not the %d that %s would give: the cell means the ",
                         "criteria score are built from the rows with %s. Where those rows ",
                         "sit in one part of the extent the cells elsewhere hold none, and ",
                         "this ceiling is lower than the occupied cells need; ",
                         "`cell_resp_mean` gives the scored rows per occupied cell at each ",
                         "level%s, and a profile of the rows with %s alone bounds the ladder ",
                         "by the area they cover."),
                  n_support, n_all, rows_carry, ceiling_L, all_ceiling, all_what, rows_carry,
                  if (is.finite(per_layer))
                    sprintf(" (rows of the subsample; the cells of the layer hold about %.3g times as many)",
                            per_layer)
                  else "",
                  rows_carry)
        .warn_classed("spatialkit_response_ceiling", "%s", msg,
                      data = list(n = n_all, n_response = n_support, ceiling = ceiling_L,
                                  ceiling_from = ceiling_from, n_sample = n,
                                  n_scored = as.integer(n_scored)))
      }
    }
    # The verdict is about the data, so it is taken against the layer's
    # ceiling; a subsample too small to reach the floor is a setting to change,
    # and is said separately.
    supported <- !too_few && floor_raw <= max(2, data_ceiling)
    # R warnings with a class, not log lines: `supported = FALSE` changes what
    # every count read off the profile means, and a log line reaches neither
    # tryCatch() nor options(warn = 2).
    # A ladder the caller set is scored as given, and said to be.
    given_text <- function()
      sprintf("The %d level%s asked for in `levels` (%s) %s scored as given",
              length(levels), if (length(levels) == 1L) "" else "s",
              if (length(levels) == 1L) sprintf("%d cells", levels)
              else sprintf("%d to %d cells", min(levels), max(levels)),
              if (length(levels) == 1L) "is" else "are")
    if (too_few) {
      # The largest min_cell_n that leaves two cells.  Below one there is none:
      # a single scored row was told to "lower `min_cell_n` (at most 0 here)".
      half <- as.integer(floor(n_support / 2))
      .warn_classed("spatialkit_not_supported",
                    paste0("resolution_profile(): %s, so %s. %s, and `supported` is FALSE. %s"),
                    if (k_cap_all < 2L)
                      sprintf("the %d points sit on %d distinct location%s", n_all, n_uniq_all,
                              if (n_uniq_all == 1L) "" else "s")
                    else sprintf("%d %s at min_cell_n = %d support%s %d cell%s, and it takes two",
                                 n_support,
                                 if (n_support == 1L) sub("^rows", "row", sub("^points$", "point", support_what))
                                 else support_what,
                                 min_cell_n, if (n_support == 1L) "s" else "",
                                 as.integer(by_support), if (by_support == 1) "" else "s"),
                    if (levels_given) "no cell count meets `min_cell_n`"
                    else "there is no ladder of cell counts to choose from",
                    if (levels_given) given_text()
                    else "The profile scores 2 cells so that level is still visible",
                    if (k_cap_all < 2L) "A tessellation needs points at two locations or more."
                    else if (half < 1L)
                      sprintf("Two cells take %s on at least two rows, whatever `min_cell_n` is.",
                              rows_carry)
                    else sprintf("Lower `min_cell_n` (at most %d here), or add %s.", half,
                                 support_what),
                    data = list(reason = ceiling_from, n = n_support, min_cell_n = min_cell_n))
    } else if (!supported)
      # The bound named is the one that sets the data's ceiling, by the test
      # `ceiling_from` takes, and a ladder the caller set is said to be
      # scored as given.  The warning used to name min_cell_n whichever bound
      # held ("60 points at min_cell_n = 9 support at most 5", where 9 allows
      # 6 and 5 distinct locations set the 5), and said "the profile runs
      # from 2 to 6" over the levels 4 and 5 the caller had asked for.
      .warn_classed("spatialkit_not_supported",
                    paste0("resolution_profile(): cells no wider than the autocorrelation ",
                           "range (%s) would need at least %.0f of them, but %s. The data ",
                           "cannot support a tessellation that respects their own ",
                           "correlation structure; %s so the cost of each level is still ",
                           "visible."),
                    .fmt_len(range_eff), floor_raw,
                    if (by_support <= k_cap_all)
                      sprintf("%d %s at min_cell_n = %d support at most %d", n_support,
                              support_what, min_cell_n, as.integer(data_ceiling))
                    else if (k_cap_all < n_uniq_all)
                      sprintf(paste0("k-means can fit at most %d cells to the %d points, one ",
                                     "short of the points"), k_cap_all, n_all)
                    else
                      sprintf("the %d points sit on %d distinct locations, which allow at most %d cells",
                              n_all, n_uniq_all, k_cap_all),
                    if (levels_given) sub("^The", "the", given_text())
                    else sprintf("the profile runs from 2 to %d", ceiling_L),
                    data = list(reason = "floor above ceiling", n = n_support,
                                min_cell_n = min_cell_n))
    else if (floor_raw > ceiling_L)
      # A classed warning, as for the data's own ceiling: the floor is above
      # every level, so it is not applied, and select_resolution() cannot
      # hold `reliability` to it.  It was a log line alone, which reaches
      # neither tryCatch() nor options(warn = 2).
      .warn_classed("spatialkit_floor_above_ceiling",
                    paste0("resolution_profile(): cells no wider than the autocorrelation ",
                           "range (%s) need at least %.0f of them, which the %d %s ",
                           "support, but k-means on the %d-point subsample can fit at ",
                           "most %d; raise `sample_n`. %s."),
                    .fmt_len(range_eff), floor_raw, n_support, support_what, n, ceiling_L,
                    if (levels_given) given_text()
                    else sprintf("The profile runs from 2 to %d", ceiling_L),
                    data = list(reason = "sample_n", floor = floor_raw, ceiling = ceiling_L,
                                n = n_support, n_sample = n))
    # With range_floor = FALSE, the default, the ladder starts at 2 whatever the
    # range, and the floor is only reported.  The range is an estimate.  It is
    # re-estimated on every subset, and a floor that applies on one fold and
    # not on the next starts their ladders at different levels: reliability and
    # the elbow, which sit near the bottom of a ladder, then move between folds
    # with the ladder's start.  And on a response with no structure a
    # spurious range of 40 to 122 km started 11 of 100 white-noise ladders at
    # 11 to 98 cells of 100, where Cp then took the floor or a level beside it.
    # A floor equal to the ceiling is not applied either: it left a ladder of
    # one level (3 cells at 30 points, 5 at 45), "the only level scored".
    lo <- if (range_floor && supported && floor_raw < ceiling_L) floor_L else 2L
    if (range_floor && supported && floor_raw == ceiling_L && ceiling_L > 2L && !levels_given)
      .log_info(paste0("resolution_profile(): the range floor (%d cells) equals the ",
                       "ceiling, which would leave one level and nothing to compare ",
                       "it with; the ladder runs from 2 to %d."), ceiling_L, ceiling_L)
    if (!levels_given) {
      levels <- unique(as.integer(round(exp(seq(log(lo), log(ceiling_L),
                                                length.out = max(2L, as.integer(n_levels)))))))
      # The floor is a rung of the ladder whenever the layer supports it and it
      # lies between the ladder's ends, applied or not.  select_resolution()
      # holds `reliability` to the levels at or above the floor, and without a
      # rung on it the pick was the next rung up: 54 cells for a floor of 45,
      # 81 for 68 at the default 20 levels, and a step of the ladder is a
      # factor of 4.5 at 5 levels.  One level more for the other criteria.
      floor_rung <- if (supported && is.finite(range_eff) && !is.na(floor_L) &&
                        floor_L > lo && floor_L < ceiling_L) floor_L else NULL
      levels <- sort(unique(c(lo, levels, floor_rung, ceiling_L)))
    }
  }
  bounds <- list(floor = floor_L, ceiling = ceiling_L, ceiling_from = ceiling_from,
                 supported = supported, area = area, range = range_eff, n = n_all,
                 n_sample = n, n_distinct = n_uniq_all, min_cell_n = min_cell_n,
                 range_floor = range_floor,
                 n_response = if (has_resp) as.integer(n_resp) else NA_integer_,
                 n_scored = as.integer(n_scored),
                 levels_given = levels_given || size_ladder,
                 predictors = has_pred)
  # The rows with a finite response alone, where the predictors leave none
  # of them complete: read by .no_complete_row().  Recorded in that case
  # only, so the record of every other profile is as it was.
  if (no_complete) bounds$n_response_only <- n_resp_only
  # A range floor above the ceiling is above every level, so nothing applies
  # it, whatever `range_floor` says: the bounds said TRUE of such a floor
  # under range_floor = TRUE, and a reader of `floor` alone could take it
  # for the ladder's start.  Recorded in that case only, as above.
  if (is.finite(range_eff) && range_eff > 0 && floor_raw > ceiling_L)
    bounds$floor_applied <- FALSE
  # The sizes, largest first, and the level each gives: NA for a size that
  # was dropped.
  if (size_ladder) {
    bounds$obs_per_cell <- ladder_sizes
    bounds$size_levels  <- sl$size_levels
  }

  # Over the hull the area is measured on, not its bounding box (see
  # .rbar_domain()); reliability needs an identified range.
  rbar_V <- if (!is.null(vg$cor_fn)) .rbar_domain(vg$cor_fn, hull, area) else NA_real_
  pred_for_moran <- if (has_pred) pred else matrix(numeric(0), nrow = n, ncol = 0L)

  # The sweep.
  m <- length(levels)
  out <- data.frame(levels = levels, wss = NA_real_, wss_spread = NA_real_,
                    elbow = NA_real_, cell_n_min = NA_integer_,
                    cell_n_median = NA_real_, cell_diam_median = NA_real_,
                    rss = NA_real_, cp = NA_real_, moran_i = NA_real_,
                    moran_z = NA_real_, reliability = NA_real_,
                    cells_resp = NA_integer_, cell_resp_mean = NA_real_)
  # One cell for the whole layer: the level every other has to beat.  Its RSS
  # is the total sum of squares of the scored rows, exact and free; its Cp is
  # filled in below, once the noise variance is known.  The ladder has no
  # such level, so on a response with no spatial structure the argmin over
  # it, which is noise, used to be reported with nothing to say that one
  # mean does as well (picks of 2 to 750 cells over 29 white-noise layers).
  one_cell <- NULL
  is_const <- FALSE
  # The engine's test of a constant column, on the rows the estimate's
  # columns read: on the raw values and on the column centred and scaled, as
  # .pool_fit() reads it (.constant_column()).  It takes two rows to be
  # constant, as it does for `one_cell`: one scored row is too few rows, and
  # the constant-response warning is not raised for it.  Computed here,
  # before that warning, which names the estimate's columns when this test
  # leaves them NA.  Values beyond what the engine's arithmetic holds leave
  # them NA too (`est_range`), with a warning of their own after the sweep.
  est_sc    <- if (!is.null(est) && length(lay$y) >= 2L) .spread_scaled(lay$y)
  est_const <- !is.null(est_sc) && .constant_column(lay$y, est_sc)
  est_range <- !is.null(est_sc) && !est_const && .pool_out_of_range(lay$y, est_sc)
  if (!is.null(y) && sum(is.finite(y)) >= 2L) {
    y1 <- y[is.finite(y)]
    one_cell <- list(n = length(y1), rss = sum((y1 - mean(y1))^2), cp = NA_real_)
    # Constant to within rounding: no level fits it better than another, the
    # variogram has nothing to fit and the fallback noise variance is 0.
    # Rounding is measured on the scale of the response: OLS residuals of a
    # response the predictors fit exactly are all rounding error, of size
    # 1e-15, and against their own sum of squares they never looked constant
    # (Cp was then computed with a noise variance of 7.9e-31).
    # A response is first read against 100 eps^2 times the sum of squares of
    # its values.  On raw values far from 0 that bound calls a column
    # constant that is not (1e15 plus a spread of 1, eight units in the last
    # place), so where it finds no spread the response is read again as the
    # estimate's test reads it, centred and scaled (.constant_column()), with
    # values beyond the arithmetic left constant, as they were, for the
    # warning after the sweep.  Where the raw values show spread nothing
    # changes.
    # Residuals are read against the rounding of the regression and of the
    # raw response alone (.residuals_rounding()), which holds the residuals
    # of exact fits whatever the number of predictors and rows.  The bound
    # on the response's sum of squares held some and not others (7 w - 2 w2
    # on w and w2 left a sum of squares more than twice it), and those were scored on
    # their rounding while estimate_sac_range() refused the same layer.
    r1 <- resp[is.finite(y)]
    one_cell$constant <- if (identical(variable, "residuals"))
      .residuals_rounding(y1, r1, resid_fit$yd, resid_fit$X, resid_fit$b)
    else if (one_cell$rss <= 100 * .Machine$double.eps^2 * max(sum(y1^2), sum(r1^2))) {
      sc1 <- .spread_scaled(r1)
      .constant_column(r1, sc1) || .pool_out_of_range(r1, sc1)
    } else FALSE
    is_const <- isTRUE(one_cell$constant)
    # Nothing is scored on a constant: `cp`, `moran_i` and `moran_z` stay NA
    # (see the sweep), which is what the message says.  A response called
    # constant here was once given a finite `cp` computed from its rounding
    # error, and a count of 2.  The
    # estimate's `loo` and `loo_se`, and the pooled value's `own_weight`, are
    # NA too when the estimate's own test finds the column constant; the
    # message names them then, and only then, since the two tests read
    # different rows.  The two tests read the values the same way, so they
    # disagree where they read different rows: the test for `cp` the scored
    # rows of the subsample, the estimate's every row of the layer with a
    # value (of the selection half under the split).  Where the subsample is
    # constant and the layer is not, `loo` is scored, and the message says
    # so.  On values beyond the arithmetic (1e200 times a spread of 1) the
    # warning of those values, after the sweep, names `cp`'s columns too.
    est_spread <- !is.null(est_sc) && !est_const
    if (is_const && est_spread && !est_range)
      .warn_classed("spatialkit_constant_response",
                    paste0("resolution_profile(): the test for `cp` finds the response ",
                           "constant over the %d scored row(s)%s (its total sum of squares, ",
                           "%.3g, is rounding error at most on their scale), so `cp`, ",
                           "`moran_i` and `moran_z` are NA at every level. The estimate ",
                           "reads the %d row(s) %s with a value, and finds spread there: ",
                           "`loo` is scored."),
                    one_cell$n, if (n < n_all) " of the subsample" else "", one_cell$rss,
                    length(lay$y),
                    if (is.null(in_sel)) "of the layer" else "of the layer's selection half",
                    data = list(n = one_cell$n))
    else if (is_const && !est_spread)
      .warn_classed("spatialkit_constant_response",
                    paste0("resolution_profile(): the %s is constant over the %d ",
                           "scored row(s) (its total sum of squares, %.3g, is ",
                           "rounding error at most), so no cell count fits it better ",
                           "than another: %s are NA at every level."),
                    if (identical(variable, "residuals")) "OLS residual of the response on `predictor_vars`"
                    else "response", one_cell$n, one_cell$rss,
                    if (!est_const) "`cp`, `moran_i` and `moran_z`"
                    else if (identical(est, "pooled"))
                      "`cp`, `moran_i`, `moran_z`, `loo`, `loo_se` and `own_weight`"
                    else "`cp`, `moran_i`, `moran_z`, `loo` and `loo_se`",
                    data = list(n = one_cell$n))
  }
  # Moran's z of the cell means needs FNN and Matrix above .KNN_DENSE_MAX
  # cells.  On a ladder of sizes that is 22,500 rows away at 4.5 per cell, so
  # there the step is left out at such a level, with one warning here, before
  # any fit.  Every other ladder does the same while .moran_skip_any_ladder()
  # is TRUE; with it FALSE such a ladder stops with the error of
  # .build_knn_weights().
  # The step is left out by the cells that hold a scored row, which are known
  # only after a level's fit, so the warning says what is known here: where
  # that happens.  It is raised when it can happen: the step runs at all (a
  # response that is not constant), and both a level and the scored rows are
  # above the limit.  Only then are the two backends asked for here.
  moran_off <- (size_ladder || .moran_skip_any_ladder()) && !is.null(y) && !is_const &&
    max(levels) > .KNN_DENSE_MAX && isTRUE(n_scored > .KNN_DENSE_MAX) &&
    !(backend("FNN") && backend("Matrix"))
  if (moran_off) {
    lacking <- c(if (!backend("FNN")) "FNN", if (!backend("Matrix")) "Matrix")
    # FNN is in Imports, so it is installed and could not be loaded; Matrix
    # is suggested, so it may not be installed.
    .warn_classed("spatialkit_moran_skipped",
                  paste0("resolution_profile(): `moran_i` and `moran_z` will be NA at a level ",
                         "where more than %d cells hold a scored row (this ladder reaches %d ",
                         "cells), because %s: Moran's z of the cell means needs FNN to find ",
                         "each cell's neighbours and Matrix to hold them. Every other column ",
                         "is computed."),
                  .KNN_DENSE_MAX, max(levels),
                  paste(c(if ("FNN" %in% lacking) "FNN could not be loaded",
                          if ("Matrix" %in% lacking) "Matrix is not installed"),
                        collapse = " and "),
                  data = list(limit = .KNN_DENSE_MAX,
                              levels = as.integer(levels[levels > .KNN_DENSE_MAX]),
                              missing = lacking))
  }
  # The estimate's columns, one value per level, and what every level is
  # compared with: one mean for all the rows `loo` reads.
  est_cols <- NULL
  est_one <- c(NA_real_, NA_real_)
  est_cache <- NULL
  if (!is.null(est)) {
    na_m <- rep(NA_real_, m)
    est_cols <- list(scored_per_cell = na_m, loo = na_m, loo_se = na_m, share_alone = na_m,
                     own_weight = na_m, sigma2 = na_m, tau2 = na_m,
                     cells = rep(NA_integer_, m), f_p = na_m)
    n_lay <- length(lay$y)
    # The error of one mean, unless the engine's test (`est_const`, above)
    # finds the column constant or its values lie beyond the arithmetic
    # (`est_range`).  As .pool_fit() computes it: on the column centred and
    # scaled, and put back in its units, where the raw values have no spread
    # by the test and the scaled column has.
    if (n_lay >= 2L && !est_const && !est_range) {
      raw1 <- .no_spread(sum((lay$y - mean(lay$y))^2), lay$y)
      v1   <- if (raw1) est_sc$y else lay$y
      e1   <- (v1 - mean(v1)) * n_lay / (n_lay - 1)
      est_one <- .loo_mean_square(e1) * (if (raw1) est_sc$scale^2 else 1)
    }
    # A row alone in its region is predicted, under plain means, from the
    # region of its nearest other row.  The nearest other location of a
    # location is the same at every level, so every level's fit shares one
    # cache: filled here in one search with FNN, and on first need without.
    est_cache <- new.env(parent = emptyenv())
    if (identical(est, "mean") && n_lay >= 2L && !est_const && !est_range && backend("FNN"))
      .nearest_other(lay$xy, rep.int(1L, n_lay), seq_len(n_lay), backend("FNN"), est_cache,
                     "resolution_profile")
  }
  # The centres of the partition each level was scored on.  A k-means
  # partition is the Voronoi partition of its centres, so these are the cells
  # the criteria judged; get_voronoi_seeds() and voronoi_seeds_kmeans() hand
  # them on (via select_resolution()) instead of running a k-means of their
  # own, whose cells were not the ones scored.
  centres <- vector("list", m)
  names(centres) <- as.character(levels)
  # Rows and occupied cells behind each level's RSS, for Cp's fallback noise
  # estimate below.
  m_ok_v <- rep(NA_real_, m); L_ok_v <- rep(NA_real_, m)
  # What the columns mean under partition = "density".  The cells are then
  # the Voronoi cells of centres that minimise a density-weighted sum, and
  # each column is still read off those cells:
  #   wss, elbow    The within-cell sum of squares of the coordinates, every
  #                 point counted once, about each cell's own mean.  That is
  #                 what the kind "kmeans" reports (its centres are the cell
  #                 means), so the column and the elbow read from it compare
  #                 between kinds, and the curve still starts from the total
  #                 sum of squares at one cell.  The weighted sum the centres
  #                 minimise is not a sum of squares of the layer: it weights
  #                 a point by its density, and its one-cell value is not the
  #                 total sum of squares.  It is kept in attr(, "partition").
  #                 The elbow rule's threshold holds on points with no
  #                 clusters: over 100 uniform layers of 400 to 1,500 points
  #                 the largest sag was 0.006 under "kmeans" and 0.048 under
  #                 "density", against the log(1.25) = 0.22 an elbow takes,
  #                 and on 60 layers of 800 points whose density varies
  #                 without clusters (a gradient, two plateaus, a radial
  #                 fall) an elbow was read on 0 and on 2.  Read off the
  #                 weighted sum it was read on 10 of those 60, which is the
  #                 other reason to read the unweighted one.  Where the
  #                 points do cluster the density kind's curve bends more
  #                 sharply: past the number of clusters its centres go into
  #                 the clusters, and the sparse ground keeps its sum of
  #                 squares.  On 30 layers of 3 to 8 clusters over a sparse
  #                 background an elbow was read on 24 against 10.
  #   wss_spread    The spread, over the starts, of what the starts minimise
  #                 and are ranked by: the weighted sum.
  #   cell_n_*, cell_diam_median, cells_resp, cell_resp_mean
  #                 Counts and sizes of the cells, whatever drew them.
  #   rss, cp       The cells are drawn from the coordinates alone under
  #                 either kind (the weights are a function of the
  #                 coordinates), so the cell means are a linear fit with one
  #                 parameter per occupied cell, which is all Mallows' Cp
  #                 assumes.  Its variance term, tau^2 times the cells over
  #                 the rows, is the sum over the cells of (rows in the cell
  #                 / rows) x tau^2 / (rows in the cell), and holds however
  #                 the rows are shared out.
  #   moran_i, moran_z, the F test against one cell
  #                 Statistics of the cell means under the hypothesis of no
  #                 structure, valid for any cells drawn without the
  #                 response.  Moran's z assumes cell means of equal
  #                 variance, which cells of about equal counts come closer
  #                 to.
  #   reliability   Not read off the cells at all: it is computed for square
  #                 cells of the level's average area that hold the level's
  #                 average count, so it is the same number under either
  #                 kind.  The cells of the density kind match its counts
  #                 more closely and its areas less.
  # Nothing here is undefined under the density kind, so no column is NA for
  # the kind's sake.  A level at which no start gives a partition is NA under
  # either kind.
  objective_v <- rep(NA_real_, m)
  # Iterations the kept start of each level took, and whether it stopped
  # before the limit.
  iter_v <- rep(NA_integer_, m); converged_v <- rep(NA, m)
  # Occupied cells per level.  Every cell of the kind "kmeans" holds a point;
  # a centre of the density kind that loses its points stays where it is,
  # and its cell then adds no mean to Cp's variance term.
  L_fit_v <- as.numeric(levels)
  for (i in seq_len(m)) {
    L  <- levels[i]
    # A stream of its own for each level, the stream put back after it: a
    # level gets the same cells on every ladder that holds it.
    restore_stream <- .with_seed(level_seed + L)
    kb <- tryCatch(
      .partition_centres(xy, L, partition = part$kind, init = part$init,
                         nstart = nstart, iter.max = part_iter,
                         density_power = density_power, density_k = density_k,
                         use_fnn = backend("FNN")),
      finally = restore_stream())
    if (is.null(kb)) {
      .log_warn("resolution_profile(): %s failed at %d cells; that level is NA.",
                if (identical(part$kind, "density")) "the density-weighted k-means"
                else "k-means", L)
      next
    }
    cl <- kb$cluster
    centres[[i]] <- kb$centers
    out$wss[i]        <- kb$wss
    out$wss_spread[i] <- kb$spread
    objective_v[i]    <- kb$objective
    iter_v[i]         <- as.integer(kb$iter)
    converged_v[i]    <- isTRUE(kb$converged)
    sizes <- tabulate(cl, nbins = L)
    L_fit <- sum(sizes > 0L)
    # Nor has a cell whose points all lack a response a mean: with a response
    # over a quarter of the extent, counting those cells put the minimum of
    # `cp` at 48 cells where the error it estimates was least at 81.
    L_fit_v[i] <- if (is.null(xy_resp)) L_fit
      else if (n == n_all) length(unique(cl[resp_ok]))
      else length(unique(.nearest_centre(xy_resp[, 1L], xy_resp[, 2L],
                                         kb$centers[, 1L], kb$centers[, 2L],
                                         backend("FNN"))))
    if (L_fit < L)
      .warn_classed("spatialkit_empty_cells",
                    paste0("resolution_profile(): at %d cells, %d of the centres hold no ",
                           "point (a centre that loses its points stays where it is), so ",
                           "the level has %d occupied cells: `cell_n_min` is 0 there, and ",
                           "`cp` counts the occupied cells."),
                    L, L - L_fit, L_fit,
                    data = list(level = as.integer(L), empty = as.integer(L - L_fit)))
    out$cell_n_min[i]    <- as.integer(min(sizes))
    out$cell_n_median[i] <- stats::median(sizes)
    rad <- sqrt(kb$withinss / pmax(sizes, 1L))
    out$cell_diam_median[i] <- 2 * stats::median(rad[sizes >= 2L])
    if (!is.null(y)) {
      okr <- is.finite(y)
      m_ok <- sum(okr)
      L_ok <- length(unique(cl[okr]))             # cells holding a scored row
      out$cells_resp[i] <- L_ok
      if (L_ok > 0L) out$cell_resp_mean[i] <- m_ok / L_ok
      if (m_ok > L_ok) {
        cm  <- stats::ave(y[okr], cl[okr])
        out$rss[i] <- sum((y[okr] - cm)^2)
        m_ok_v[i] <- m_ok; L_ok_v[i] <- L_ok
        # Cp is computed after the sweep, once its noise variance is known.
      }
      # Moran's I of cell means that differ by rounding error alone is
      # rounding error too.
      # Left NA as well where the neighbour weights of more than
      # .KNN_DENSE_MAX cell means cannot be built (`moran_off`, above).  On a
      # ladder of sizes the cell means come from grouped sums: the loop makes
      # a pass over all the rows for every cell, which is quadratic in the
      # rows at a fixed size.
      if (!is_const && !(moran_off && L_ok > .KNN_DENSE_MAX)) {
        mi <- .morans_i_for_k(xy[okr, , drop = FALSE], y[okr],
                              pred_for_moran[okr, , drop = FALSE], cl[okr],
                              grouped = size_ladder, use_fnn = backend("FNN"),
                              use_matrix = backend("Matrix"))
        out$moran_i[i] <- mi[["I"]]
        out$moran_z[i] <- mi[["z"]]
      }
    }
    # The layer's point count: the cell means are built from every point,
    # not from the subsample the partition was fitted on.
    if (!is.null(vg$cor_fn))
      out$reliability[i] <- .reliability_at(L, area, n_resp, vg$nugget, vg$psill,
                                            vg$cor_fn, rbar_V)
    # The estimate, last: on every scored row of the layer, each in the cell
    # of its nearest centre.  It draws no random number and changes nothing
    # above, so the columns a profile has without an estimate are the same
    # numbers with one.
    if (!is.null(est) && length(lay$y)) {
      lv <- .estimate_at_level(lay$xy, lay$y, kb$centers, est, backend("FNN"), est_cache)
      for (nm in names(est_cols)) est_cols[[nm]][i] <- lv[[nm]]
    }
  }
  # Under select_on = "split" the estimate reads the rows of the selection
  # half that have a response, and the check that `estimate` has rows to read
  # is made on the layer.  A layer whose rows with a response all lie in the
  # estimation half passed it, and the profile returned a `loo` read off no
  # row with nothing said.  The columns stay NA, and this says why.  Without
  # an estimate `rss`, `cp` and the Moran columns are NA for the same reason,
  # and this says so too.  Not raised when no row of the layer has a
  # response: then the split is not the reason.  Raised after the sweep, so a
  # call a guard stops says nothing of columns it never returns.
  # So is a layer whose rows have a response and none of them every
  # predictor, with or without the split: the same columns are NA at every
  # level for the same want, and the layer, not the split, is the cause.
  if (no_complete) {
    .warn_classed("spatialkit_no_scored_rows",
                  paste0("resolution_profile(): no row of the layer has a finite value of ",
                         "'%s' and of every predictor, so `rss`, `cp`, `moran_i` and ",
                         "`moran_z` are NA at every level. The %d row%s with a finite ",
                         "value of '%s' %s a predictor that is missing or not finite."),
                  response_var, n_resp_only, if (n_resp_only == 1L) "" else "s",
                  response_var, if (n_resp_only == 1L) "has" else "each have",
                  data = list(reason = "no row with a response and every predictor", n = 0L,
                              selection = if (!is.null(split)) length(split$selection)
                                          else NA_integer_,
                              n_response = n_resp_only, column = response_var))
  } else if (!is.null(split) && has_resp && n_resp > 0L && identical(n_sel_resp, 0L)) {
    n_sel <- length(split$selection)
    .warn_classed("spatialkit_no_scored_rows",
                  paste0("resolution_profile(): no row of the selection half has a finite ",
                         "value of '%s'%s, so %s. Under select_on = \"split\" the response is ",
                         "read on the selection half alone (%d row%s); the %d row%s with %s %s ",
                         "in the estimation half."),
                  response_var, if (has_pred) " and of every predictor" else "",
                  if (!is.null(est))
                    paste0("`loo`, `loo_se`, `scored_per_cell`, `share_alone` and `own_weight` ",
                           "are NA at every level, and so are `rss`, `cp`, `moran_i` and ",
                           "`moran_z`, which also read the selection half")
                  else paste0("`rss`, `cp`, `moran_i` and `moran_z`, which read the selection ",
                              "half, are NA at every level"),
                  n_sel, if (n_sel == 1L) "" else "s",
                  as.integer(n_support), if (n_support == 1L) "" else "s",
                  if (has_pred) "them" else "a finite value",
                  if (n_support == 1L) "is" else "are all",
                  data = list(reason = "no response in the selection half", n = 0L,
                              selection = n_sel, n_response = as.integer(n_support),
                              column = response_var))
  }
  # Values beyond what the engine's arithmetic holds: every level's fit
  # refuses them (.pool_fit(), "values out of range"), and this says why the
  # estimate's columns are NA.  After the sweep, for the same reason.
  # Where the test for `cp` found the response constant on such values, its
  # columns are NA for the same reason, and this names them too.
  if (est_range)
    .warn_classed("spatialkit_pool_unavailable",
                  paste0("resolution_profile(): the values of '%s' lie beyond what the ",
                         "arithmetic of the %s holds, which is values up to %s in ",
                         "absolute value whose largest distance from their median is at ",
                         "least %s; beyond these bounds the squares of many values can ",
                         "overflow or lose their precision. So %s are NA at every level. ",
                         "Rescaled by a power of ten to within that, the response is scored."),
                  response_var, if (is_const) "profile" else "estimate",
                  .bound_text(.POOL_Y_MAX), .bound_text(.POOL_Y_MIN),
                  paste0(if (is_const) "`cp`, `moran_i`, `moran_z`, " else "",
                         if (identical(est, "pooled")) "`loo`, `loo_se` and `own_weight`"
                         else "`loo` and `loo_se`"),
                  data = list(reason = "values out of range", columns = response_var))
  # Each row is left out alone, and the other rows at its location stay.
  # Said once, after the levels are scored and where one of them has a
  # `loo`: on a constant response, and where no level could be scored, the
  # sentence would describe a number the profile does not hold.
  if (!is.null(est) && any(is.finite(est_cols$loo))) {
    repeated <- .repeated_rows(lay$xy)
    if (repeated > 0L)
      .warn_classed("spatialkit_repeated_locations",
                    paste0("resolution_profile(): %d of the %d rows with a value of '%s' ",
                           "share a location with another row. The leave-one-out error ",
                           "leaves one row out and keeps the others at its location, so it, ",
                           "and an interval built from it, describes a further observation ",
                           "at a place already observed, not an observation at a new place."),
                    repeated, length(lay$y), response_var,
                    data = list(n = as.integer(repeated), total = length(lay$y),
                                column = response_var))
  }

  # Cp's noise variance.  From the variogram's nugget when it gives one; when
  # it gives none (no variogram, a fit that did not converge, a range refused
  # as below the shortest lag, no model at all) Cp used to be NA at every
  # level.  The fallback is Mallows' own choice:
  # the residual mean square of the most flexible model, here the finest
  # level whose cells hold at least two scored rows on average.  It counts
  # the structure within those cells as noise as well, so on average it is
  # no smaller than the nugget and errs towards fewer cells.  A nugget at the
  # fit's lower bound is not taken (`nugget_bound`, above), and the fallback
  # stands in for it too.
  cp_noise <- if (!is.null(vg) && !is_const && !nugget_bound)
    list(source = "variogram nugget", value = vg$nugget, level = NA_integer_)
  else NULL
  # A ladder of sizes under sac = "auto" fits no variogram, and `cp` gets no
  # noise variance from the finest level in its place: on such a ladder that
  # level is one the caller chose, so the number would be set by the ladder
  # asked for.  The reason is recorded where the noise variance would be.
  if (no_vg)
    cp_noise <- list(source = "none", value = NA_real_, level = NA_integer_,
                     reason = paste0("no variogram: a size ladder fits one only when ",
                                     "`sac` is given"))
  # Why the variogram gave Cp no nugget, when the fallback stands in.  A
  # variogram that found no spatial structure does carry a model, the pure
  # nugget summarize_by_cell() and kriging_adequacy() use, so "no usable
  # variogram model" was untrue of it and contradicted the line logged
  # above.  What it lacks is a nugget apart from the sill.
  why_none <- function()
    if (is.null(sac))
      "no variogram was fitted (gstat is not installed, or estimate_sac_range() failed; see the log)"
    else if (!is.data.frame(attr(sac, "variogram_model")))
      sprintf("%s carries no variogram model and so no nugget", sac_what)
    else if (.sac_no_structure(sac))
      sprintf("%s found no spatial structure and gives no nugget that can be told from the sill",
              sac_what)
    else sprintf("%s gives no usable variogram model", sac_what)
  why <- NULL
  # The level the fallback reads when its residual mean square is 0, as it is
  # when each cell of that level holds one location whose rows carry one
  # value.  A noise variance of 0 is no penalty, so Cp is NA at every level,
  # as with no level to read; this keeps which level it was, for the
  # warning, the print and select_resolution().
  zero_rms <- NULL
  if (is.null(cp_noise) && !is.null(y) && !is_const && !no_vg) {
    dfree <- m_ok_v - L_ok_v
    cand  <- which(is.finite(out$rss) & is.finite(dfree) & dfree >= L_ok_v)
    if (length(cand)) {
      j  <- cand[which.max(levels[cand])]
      s2 <- out$rss[j] / dfree[j]
      # A residual sum of squares within the rounding of the values scored is
      # 0: residuals of an OLS fit on rows of one location and one value
      # differ in their last bits (a mean square of 2.4e-31 on values of 1),
      # and as a noise variance that rounding left Cp no penalty.  The bound
      # is the constant-response test's, 100 eps^2 times the values' sum of
      # squares, and for residuals also the rounding of the fit's terms
      # (.residuals_rounding()), .FIT_EPS eps times the size of each row's.
      # Both sides are taken in units of the power of two at or below the
      # largest of those sizes, so that squares beyond the largest double do
      # not make the bound infinite.
      ok_y <- is.finite(y)
      size <- abs(y[ok_y])
      if (!is.null(resid_fit$size)) size <- pmax(size, resid_fit$size[ok_y])
      a <- suppressWarnings(max(size[is.finite(size)]))
      a <- if (is.finite(a) && a > 0) 2^floor(log2(a)) else 1
      tiny <- max(100 * .Machine$double.eps^2 * sum((y[ok_y] / a)^2),
                  if (!is.null(resid_fit$size))
                    (.FIT_EPS * .Machine$double.eps)^2 * sum((resid_fit$size[ok_y] / a)^2)
                  else 0)
      rounding <- is.finite(s2) && s2 > 0 && isTRUE(out$rss[j] / a / a <= tiny)
      if (is.finite(s2) && s2 > 0 && !rounding) {
        cp_noise <- list(source = "finest-level residual mean square", value = s2,
                         level = as.integer(levels[j]))
        why <- if (!is.null(vg))
          sprintf(paste0("the variogram's nugget (%.2g against a sill of %.3g) is at the ",
                         "fit's lower bound, which is not an estimate and as a noise ",
                         "variance would leave Cp no penalty"),
                  vg$nugget, vg$nugget + vg$psill)
        else why_none()
      } else if (isTRUE(out$rss[j] == 0) || rounding) {
        zero_rms <- list(level = as.integer(levels[j]), rows_per_cell = m_ok_v[j] / L_ok_v[j],
                         rms = if (rounding) s2 else 0)
        zero_rms$text <- sprintf(paste0("the finest level whose cells hold at least two scored ",
                                        "rows on average (%d cells, %.3g scored rows a cell) has ",
                                        "a residual mean square of 0%s, which as a noise variance ",
                                        "would leave `cp` no penalty"),
                                 zero_rms$level, zero_rms$rows_per_cell,
                                 if (rounding) sprintf(" to within rounding (%.3g)", s2) else "")
      }
    }
  }
  # Held to the semivariance of nearest-neighbour pairs (`cp_cap`, above),
  # whatever the source: the record keeps the value it replaced.
  uncapped <- NULL
  if (!is.null(y) && !is.null(cp_noise) && is.finite(cp_noise$value) && is.finite(cp_cap) &&
      cp_noise$value > cp_cap) {
    uncapped <- cp_noise[c("source", "value", "level")]
    cp_noise <- list(source = "short-lag semivariance", value = cp_cap, level = NA_integer_,
                     cap = cp_cap, uncapped = uncapped)
  }
  # Said when Cp does not take the variogram's nugget as it stands: the
  # fallback, the cap, and a nugget at its bound with no level to fall back
  # on.  One classed warning for the noise variance Cp was given, with where
  # it came from.
  if (!is.null(why) || !is.null(uncapped)) {
    rms <- if (!is.null(uncapped)) uncapped else cp_noise
    sl_dist <- suppressWarnings(as.numeric(attr(sac, "short_lag_dist", exact = TRUE))[1L])
    cap_text <- sprintf(paste0("the semivariance of nearest-neighbour pairs (%.3g%s), which ",
                               "bounds %s from above"),
                        cp_cap,
                        if (length(sl_dist) == 1L && is.finite(sl_dist))
                          sprintf(" at a median separation of %.3g", sl_dist) else "",
                        if (identical(rms$source, "variogram nugget")) "the nugget"
                        else "the noise variance")
    msg <- if (identical(rms$source, "variogram nugget"))
      sprintf(paste0("resolution_profile(): the variogram's nugget (%.3g) is above %s, so ",
                     "`cp` takes that semivariance as its noise variance. ",
                     "attr(<profile>, \"cp_noise\") records both."),
              rms$value, cap_text)
    else if (is.null(uncapped))
      sprintf(paste0("resolution_profile(): %s, so `cp` takes its noise variance from the ",
                     "residual mean square of the finest level (%d cells: %.3g), Mallows' ",
                     "own choice. It counts the structure within those cells as noise too, ",
                     "so it errs towards fewer cells; attr(<profile>, \"cp_noise\") ",
                     "records it.%s"),
              why, rms$level, rms$value,
              if (is.null(vg$cor_fn)) " `reliability` needs the variogram's range and is NA."
              else "")
    else
      sprintf(paste0("resolution_profile(): %s, so `cp` takes its noise variance from %s, ",
                     "in place of the residual mean square of the finest level (%d cells: ",
                     "%.3g), Mallows' own choice, which is above it. attr(<profile>, ",
                     "\"cp_noise\") records both.%s"),
              why, cap_text, rms$level, rms$value,
              if (is.null(vg$cor_fn)) " `reliability` needs the variogram's range and is NA."
              else "")
    .warn_classed("spatialkit_cp_noise", "%s", msg,
                  data = list(source = cp_noise$source, value = cp_noise$value,
                              level = cp_noise$level, cap = cp_cap,
                              uncapped_source = rms$source, uncapped_value = rms$value))
  } else if (!is.null(zero_rms)) {
    # The fallback found its level and that level's residual mean square is
    # 0.  "No level's cells hold two scored rows" was said here, and nothing
    # at all when the variogram gave no nugget, after a warning that `cp`
    # takes its noise variance from that level.
    zero_rms$why <- if (!is.null(vg))
      sprintf(paste0("the variogram's nugget (%.2g against a sill of %.3g) is at the fit's ",
                     "lower bound, which is not an estimate"), vg$nugget, vg$nugget + vg$psill)
    else why_none()
    .warn_classed("spatialkit_cp_noise",
                  "resolution_profile(): %s, and %s, so `cp` is NA at every level.%s",
                  zero_rms$why, zero_rms$text,
                  if (is.null(vg$cor_fn)) " `reliability` needs the variogram's range and is NA."
                  else "",
                  data = list(source = NA_character_, value = NA_real_, level = zero_rms$level,
                              cap = cp_cap,
                              uncapped_source = "finest-level residual mean square",
                              uncapped_value = zero_rms$rms))
  } else if (nugget_bound && !is.null(vg) && !is.null(y) && !is_const && is.null(cp_noise))
    .warn_classed("spatialkit_cp_noise",
                  paste0("resolution_profile(): the variogram's nugget (%.2g against a sill ",
                         "of %.3g) is at the fit's lower bound, which is not an estimate, and ",
                         "no level's cells hold at least two scored rows on average to take ",
                         "a noise variance from, so `cp` is NA at every level."),
                  vg$nugget, vg$nugget + vg$psill,
                  data = list(source = NA_character_, value = NA_real_, level = NA_integer_,
                              cap = cp_cap, uncapped_source = "variogram nugget",
                              uncapped_value = vg$nugget))
  # The record of that level, set after the warnings, which read
  # `cp_noise` NULL.  Its `value` is NA, so `cp` and Cp at one cell stay NA.
  if (!is.null(zero_rms))
    cp_noise <- list(source = NA_character_, value = NA_real_, level = zero_rms$level,
                     rows_per_cell = zero_rms$rows_per_cell, rms = zero_rms$rms,
                     reason = paste0(zero_rms$why, ", and ", zero_rms$text))
  # Cp for the cells of the whole layer, estimated from the subsample.  RSS /
  # m + tau^2 L_ok / m estimates the approximation error plus tau^2 (it adds
  # back the optimism of the subsample's own cell means, tau^2 per cell);
  # tau^2 L / N is the sampling variance of cell means built from the
  # layer's N rows with a response.  With no subsample (m = N, L_ok = L) it
  # is Mallows' RSS / n + 2 tau^2 L / n.
  if (!is.null(y) && !is_const && !is.null(cp_noise) && is.finite(cp_noise$value)) {
    fin_cp <- is.finite(out$rss) & is.finite(m_ok_v) & m_ok_v > 0
    out$cp[fin_cp] <- out$rss[fin_cp] / m_ok_v[fin_cp] +
      cp_noise$value * (L_ok_v[fin_cp] / m_ok_v[fin_cp] + L_fit_v[fin_cp] / n_resp)
  }

  # Cp at one cell, by the formula of the sweep (L = L_ok = 1) and with the
  # noise variance the levels were given.  `cp_levels` ties it to the column
  # it belongs to: select_resolution() compares the two only while that
  # column is the one computed here.
  if (!is.null(one_cell)) {
    if (!is.null(cp_noise) && is.finite(cp_noise$value))
      one_cell$cp <- one_cell$rss / one_cell$n +
        cp_noise$value * (1 / one_cell$n + 1 / n_resp)
    one_cell$cp_levels <- stats::setNames(out$cp, levels)
    # Whether a level's cells differ from one mean by more than chance: the
    # F test of the cell means, (TSS - RSS) / (cells - 1) over RSS / (rows -
    # cells), on the cells that hold a scored row.  The cells are fitted to
    # the coordinates alone, so with no spatial structure in the scored
    # variable the statistic has its F distribution at every level, and the
    # test needs no noise variance.  select_resolution() reads it at the Cp
    # optimum: a comparison of Cp at one cell with Cp there has no sampling
    # error in it, and none at all to work with when Cp's noise variance is
    # 0 (Cp is then RSS / n, which falls with every finer level).
    df1 <- L_ok_v - 1; df2 <- m_ok_v - L_ok_v
    f_p <- rep(NA_real_, m)
    f_ok <- !is_const & is.finite(out$rss) & is.finite(df1) & df1 >= 1 & is.finite(df2) & df2 >= 1
    if (any(f_ok)) {
      f_stat <- ((one_cell$rss - out$rss[f_ok]) / df1[f_ok]) / (out$rss[f_ok] / df2[f_ok])
      f_p[f_ok] <- stats::pf(pmax(f_stat, 0), df1[f_ok], df2[f_ok], lower.tail = FALSE)
    }
    one_cell$f_p <- stats::setNames(f_p, levels)
  }
  attr(out, "one_cell") <- one_cell

  # The elbow over the ladder, and the bumps on it.  The sag of log WSS below
  # the straight line from k = 1 to the last level on log-log axes (see
  # .elbow_sag()); NA at every level when the curve has no elbow.  On linear
  # axes the chord from the first level to the last always has a point
  # furthest below it, at about sqrt(first x last level) on a layer with no
  # cluster structure, so min_cell_n and the range floor chose the "elbow",
  # and a geometry-only profile handed that count to build_tessellation().
  # Anchored at k = 1, whose WSS is the total sum of squares and exact,
  # rather than at the first level: the ladder often starts at the range
  # floor, and a uniform square's WSS sits above c / k at k = 2 (two halves
  # keep 5/8 of the total, not 1/2), so a chord from 2 finds a "knee" at its
  # four quadrants.
  fin <- is.finite(out$wss)
  # A level with a WSS of 0 (to within 1e-12 of the total) has a cell on
  # every distinct location.  It is left out of the line, which log(0) would
  # take with it, and when the rest of the curve has no elbow it is the
  # elbow, the fall to zero being the sharpest bend there is (see
  # .elbow_read()).  Leaving it out alone made five stations visited thirty
  # times each a layer with no elbow.
  if (any(fin)) {
    tss <- sum(sweep(xy, 2L, colMeans(xy))^2)
    rd  <- .elbow_read(c(1L, levels[fin]), c(tss, out$wss[fin]))
    if (rd$structured)
      out$elbow[fin] <- rd$sag[-1L]
    else if (sum(!rd$zero[-1L]) >= 2L)
      .log_info(paste0("resolution_profile(): the WSS curve has no elbow (on log-log ",
                       "axes it falls in a straight line, as it does for points with ",
                       "no cluster structure); `elbow` is NA."))
  }
  wss_bumps <- .wss_bumps(out$wss[fin])
  if (wss_bumps > 0L && part_default)
    .log_warn(paste0("resolution_profile(): the WSS curve rises at %d step(s) of ",
                     "the ladder even with %d k-means++ restarts; the elbow and ",
                     "the neighbouring levels' spread are partly optimisation noise."),
              wss_bumps, nstart)
  else if (wss_bumps > 0L && identical(part$kind, "kmeans"))
    .log_warn(paste0("resolution_profile(): the WSS curve rises at %d step(s) of ",
                     "the ladder even with %s per level; the elbow and the ",
                     "neighbouring levels' spread are partly optimisation noise."),
              wss_bumps, .partition_label(part, nstart))
  else if (wss_bumps > 0L)
    # The density kind minimises the weighted sum, so a rise of the
    # unweighted one is not by itself a start that went wrong; a rise of the
    # weighted sum is.
    .log_warn(paste0("resolution_profile(): the WSS curve rises at %d step(s) of ",
                     "the ladder. The centres of partition = \"density\" minimise the ",
                     "density-weighted sum (attr(<profile>, \"partition\")$objective), ",
                     "which rises at %d step(s) with %s per level; the elbow is read ",
                     "off the unweighted curve and is that much less sure."),
              wss_bumps, .wss_bumps(objective_v[is.finite(objective_v)]),
              .partition_label(part, nstart))

  # A level whose kept start was cut off at the iteration limit: its centres
  # are those of the last step, and a longer run can still move points
  # between cells.  Said for every call but the one this function has always
  # made (k-means from k-means++ starts with its own limit), whose result and
  # conditions are unchanged.
  cut_off <- which(converged_v %in% FALSE)
  if (length(cut_off) && (!part_default || !is.null(iter_max)))
    .warn_not_converged("resolution_profile", levels[cut_off], iter_v[cut_off], part_iter,
                        part$kind, "iter_max", of = m)

  # The record of the kind that built the regions.  Absent for the present
  # kind, so that a profile made with it is unchanged; .partition_record()
  # reads either.  The weighted sum each level's centres minimise goes with
  # it under the density kind, since `wss` there is the unweighted one, and
  # so do the iterations each level's kept start took and whether it stopped
  # before the limit.
  part_attr <- NULL
  if (!part_default) {
    part_attr <- part[.partition_fields()]
    if (identical(part$kind, "density"))
      part_attr$objective <- stats::setNames(objective_v, levels)
    part_attr$iter_max  <- as.integer(part_iter)
    part_attr$iter      <- stats::setNames(iter_v, levels)
    part_attr$converged <- stats::setNames(converged_v, levels)
  }

  # The estimate's five columns, after the columns a profile has without one.
  if (!is.null(est))
    for (nm in c("scored_per_cell", "loo", "loo_se", "share_alone", "own_weight"))
      out[[nm]] <- est_cols[[nm]]

  out <- structure(out,
            class      = c("resolution_profile", "data.frame"),
            bounds     = bounds,
            variogram  = if (is.null(vg)) NULL
                         else vg[c("nugget", "psill", "range", "model", "detrended")],
            variable   = variable,
            wss_bumps  = wss_bumps,
            nstart     = nstart,
            sac        = sac,
            split      = split,
            cp_noise   = cp_noise,
            centres    = centres,
            centres_crs = sf::st_crs(data_sf),
            # The convex hull of every point profiled, in that CRS: the ground
            # the scored centres stand for.  get_voronoi_seeds() hands it on as
            # the seeds' cover when it is given the profile and neither points
            # nor a boundary, so their Voronoi cells reach the points' hull and
            # not only the centres'.
            hull       = hull)
  if (!is.null(part_attr)) attr(out, "partition") <- part_attr
  # What the estimate's columns were computed for and against.
  if (!is.null(est)) {
    attr(out, "estimate") <- list(
      value        = est,
      neighbours   = if (identical(est, "pooled")) .POOL_NEIGHBOURS else NA_integer_,
      response     = response_var,
      n            = length(lay$y),
      rows         = if (is.null(split)) "all" else "selection half",
      features     = if (was_points) "points" else "other",
      seed         = seed,
      constant     = est_const,
      loo_one_cell = est_one[1L], loo_one_cell_se = est_one[2L],
      loo_levels   = stats::setNames(est_cols$loo, levels),
      sigma2       = stats::setNames(est_cols$sigma2, levels),
      tau2         = stats::setNames(est_cols$tau2, levels),
      cells        = stats::setNames(est_cols$cells, levels),
      f_p          = stats::setNames(est_cols$f_p, levels))
  }
  # Every point's coordinates, when the centres were fitted to a subsample:
  # what select_resolution() refits the chosen level to.
  if (!is.null(refit_rows)) attr(out, "refit_rows") <- refit_rows
  out
}


# Whether no row of a split profile's selection half has a response (and
# every predictor) while the layer has rows with one: the case of
# spatialkit_no_scored_rows.  Read off the split's count (`n_response`), and
# off the estimate's record for a profile kept from before the split carried
# that count.
.split_no_response <- function(x) {
  sp  <- attr(x, "split", exact = TRUE)
  est <- attr(x, "estimate", exact = TRUE)
  b   <- attr(x, "bounds", exact = TRUE)
  (is.list(sp) && isTRUE(sp$n_response == 0L) && is.list(b) && isTRUE(b$n_response > 0L)) ||
    (is.list(est) && isTRUE(est$n == 0L) && identical(est$rows, "selection half"))
}


# Whether rows of the layer have a response and none of them every
# predictor: the other case of spatialkit_no_scored_rows, where the layer and
# not the split is the cause.  Read off the bounds record (`n_response` and
# `n_response_only`).
.no_complete_row <- function(x) {
  b <- attr(x, "bounds", exact = TRUE)
  is.list(b) && isTRUE(b$predictors) && isTRUE(b$n_response == 0L) &&
    isTRUE(b$n_response_only > 0L)
}

# The rows of that case, in words: "the 400 rows with a response each have a
# predictor that is missing or not finite".
.no_complete_text <- function(x) {
  k <- as.integer(attr(x, "bounds", exact = TRUE)$n_response_only)
  sprintf("the %d row%s with a response %s a predictor that is missing or not finite",
          k, if (k == 1L) "" else "s", if (k == 1L) "has" else "each have")
}


# Whether a variogram's nugget is at the fit's lower bound: marked so by
# estimate_sac_range() (`nugget_at_bound`), or at most 1e-4 of the sill.
# `vg` is the profile's variogram (`nugget`, `psill`), `sac` the range it
# came from.  Read by resolution_profile(), where Cp does not take such a
# nugget, and by the print method, which marks it.
.nugget_at_bound <- function(vg, sac) {
  !is.null(vg) &&
    (isTRUE(attr(sac, "nugget_at_bound", exact = TRUE)) ||
       isTRUE(vg$nugget <= 1e-4 * (vg$nugget + vg$psill)))
}


#' @rdname resolution_profile
#' @param x A \code{resolution_profile}, for \code{print()}.
#' @param digits For \code{print()}: significant digits for the table.
#'   Default 3.
#' @param ... Ignored.
#' @export
print.resolution_profile <- function(x, digits = 3L, ...) {
  b <- attr(x, "bounds")
  # `[` keeps the class here.  A column subset such as `x[, 1:3]` loses the
  # attributes and can lose the `levels` column the ladder line is built from;
  # a row subset keeps both, and prints honestly below (its ladder line is the
  # rows it has, its floor and ceiling are the run's).  The one row subset that
  # cannot print is the empty one: min() and max() of no levels are Inf and
  # -Inf, and `%d` refuses those.  knitr calls print() on a data frame without
  # being asked, so every one of these paths is reachable from a document.
  if (nrow(x) == 0L) {
    cat("Resolution profile: 0 levels (an empty subset)\n")
    return(invisible(x))
  }
  if (is.null(b) || !("levels" %in% names(x))) {
    cat("Resolution profile (subset; the ladder summary is not carried by a",
        "subset)\n\n")
    print(as.data.frame(unclass(x)), row.names = FALSE)
    return(invisible(x))
  }
  # `n` is the layer; the k-means fits may have run on a subsample of it.
  n_fit <- b$n_sample %||% b$n
  # The rows the support ceiling counts, when they are fewer than the points.
  n_rsp <- b$n_response %||% NA_integer_
  some_missing <- isTRUE(n_rsp > 0L && n_rsp < b$n)
  too_few <- b$ceiling_from %in% c("fewer than two supported cells",
                                   "fewer than two distinct locations")
  # What a row carries to be counted: with predictors, a predictor missing
  # leaves it out as much as a response missing does.
  carry <- if (isTRUE(b$predictors)) "with a response and every predictor" else "with a response"
  # What was fitted to the subsample, by the kind that built the cells: the
  # density kind's centres are not a k-means fit, and the header called them
  # one.
  fitted <- if (identical(attr(x, "partition", exact = TRUE)$kind, "density"))
    "density-weighted k-means" else "k-means"
  cat("Resolution profile:", nrow(x), if (nrow(x) == 1L) "level on" else "levels on", b$n,
      if (isTRUE(n_fit < b$n) && some_missing)
        sprintf("points (%d %s; %s fitted to a subsample of %d)\n", n_rsp, carry, fitted, n_fit)
      else if (isTRUE(n_fit < b$n))
        sprintf("points (%s fitted to a subsample of %d)\n", fitted, n_fit)
      else if (some_missing) sprintf("points (%d %s)\n", n_rsp, carry)
      else "points\n")
  # A ladder `obs_per_cell` set: its levels are the counts the sizes give,
  # so the line names the sizes and the rows they divide, and no ceiling.
  if (!is.null(b$obs_per_cell)) {
    n_div <- if (isTRUE(n_rsp > 0L)) n_rsp else b$n
    # The sizes that have a level: a size of "auto" that gave fewer than two
    # cells was left out of the ladder, and is left out of its line.
    built <- if (length(b$size_levels) == length(b$obs_per_cell))
      b$obs_per_cell[!is.na(b$size_levels)] else b$obs_per_cell
    cat(sprintf("  ladder      : %s cells (obs_per_cell = %s on the %d %s; centres fitted to every row; floor %s)%s\n",
                if (min(x$levels) == max(x$levels)) sprintf("%d", max(x$levels))
                else sprintf("%d to %d", min(x$levels), max(x$levels)),
                paste(vapply(built, function(s) format(s), ""), collapse = ", "),
                n_div,
                if (isTRUE(n_rsp > 0L)) paste(if (n_div == 1L) "row" else "rows", carry)
                else "points",
                if (!is.finite(b$range)) "2 (no range)"
                else paste0(if (is.na(b$floor)) sprintf("beyond integer range from range %s", .fmt_len(b$range))
                            else sprintf("%d from range %s", b$floor, .fmt_len(b$range)),
                            ", not applied"),
                if (!isTRUE(b$supported) && identical(b$ceiling_from, "fewer than two distinct locations"))
                  "  -- the points sit on one location: not supported"
                else if (!isTRUE(b$supported) && identical(b$ceiling_from, "fewer than two cells of the size"))
                  "  -- fewer than two cells of the size: not supported"
                else if (!isTRUE(b$supported)) "  -- floor above the finest level: not supported"
                else ""))
  } else {
    cat(sprintf("  ladder      : %d to %d cells (floor %s, ceiling %d%s)%s\n",
                min(x$levels), max(x$levels),
                if (!is.finite(b$range)) "2 (no range)"
                else paste0(if (is.na(b$floor)) sprintf("beyond integer range from range %s", .fmt_len(b$range))
                            else sprintf("%d from range %s", b$floor, .fmt_len(b$range)),
                            if (isFALSE(b$range_floor)) ", not applied" else ""),
                b$ceiling,
                # With no location repeated the cap is one short of the points
                # (stats::kmeans() needs fewer centres than points), and "from
                # 30 distinct locations" named a number that did not bind.
                if (identical(b$ceiling_from, "distinct locations") &&
                    isTRUE(b$ceiling < (b$n_distinct %||% NA_integer_)))
                  sprintf(", one short of the %d points", b$n)
                else if (identical(b$ceiling_from, "distinct locations"))
                  sprintf(" from %d distinct locations", b$n_distinct %||% NA_integer_)
                else if (identical(b$ceiling_from, "sample_n") &&
                         isTRUE((b$n_scored %||% NA_integer_) < n_fit))
                  sprintf(" from the %d scored rows of the %d-point subsample", b$n_scored, n_fit)
                else if (identical(b$ceiling_from, "sample_n"))
                  sprintf(" from the %d-point subsample", n_fit)
                else if (identical(b$ceiling_from, "min_cell_n (rows with a response)"))
                  sprintf(" from min_cell_n = %d on the %d rows %s",
                          b$min_cell_n, n_rsp, carry)
                else if (identical(b$ceiling_from, "fewer than two supported cells"))
                  sprintf(": fewer than two cells meet min_cell_n = %d", b$min_cell_n)
                else if (identical(b$ceiling_from, "fewer than two distinct locations"))
                  ": the points sit on one location"
                else sprintf(" from min_cell_n = %d", b$min_cell_n),
                # "no ladder" is said of a ladder the profile built, one level
                # of 2 cells; levels the caller asked for are in the table.
                if (!isTRUE(b$supported) && isTRUE(too_few) && isTRUE(b$levels_given))
                  "  -- levels as given: not supported"
                else if (!isTRUE(b$supported) && isTRUE(too_few)) "  -- no ladder: not supported"
                else if (!isTRUE(b$supported)) "  -- floor above ceiling: not supported"
                else if (isTRUE(b$floor > b$ceiling)) "  -- floor above ceiling: raise sample_n"
                else ""))
  }
  vg <- attr(x, "variogram", exact = TRUE)
  cn <- attr(x, "cp_noise", exact = TRUE)
  # Where Cp's noise variance came from when it is not the nugget as it
  # stands: the residual mean square of a level, or the semivariance of
  # nearest-neighbour pairs that holds either of the two (see
  # resolution_profile()).
  rms_at <- function(level) sprintf("the residual mean square at %d cells", level)
  noise <- if (identical(cn$source, "finest-level residual mean square"))
    sprintf("cp's noise variance %.3g is %s", cn$value, rms_at(cn$level))
  else if (identical(cn$source, "short-lag semivariance"))
    sprintf("cp's noise variance %.3g is the semivariance of nearest-neighbour pairs, below %s (%.3g)",
            cn$value,
            if (identical(cn$uncapped$source, "finest-level residual mean square"))
              rms_at(cn$uncapped$level) else "the nugget",
            cn$uncapped$value)
  else NULL
  # The nugget is still the variogram's when Cp takes another number: it is
  # then at the fit's lower bound, unless the cap replaced it.  With no noise
  # variance at all (`cp_noise` NULL) the nugget is marked by the rule the
  # profile applied (.nugget_at_bound()), and on a profile of a response
  # that is not constant the line says that `cp` is NA for want of a level
  # to fall back on, as the warning did.  A record with no source is the
  # level the fallback read and found a residual mean square of 0 at, and
  # the line names it.
  zero <- is.list(cn) && identical(cn$source, NA_character_) &&
    isTRUE(is.finite(cn$level)) && isTRUE(is.finite(cn$rows_per_cell))
  zero_text <- if (zero)
    sprintf(paste0("cp is NA at every level: the residual mean square at %d cells (%.3g scored ",
                   "rows a cell), the finest level whose cells hold two on average, is 0%s"),
            as.integer(cn$level), cn$rows_per_cell,
            if (isTRUE(cn$rms > 0)) sprintf(" to within rounding (%.3g)", cn$rms) else "")
  no_noise <- (is.null(cn) || zero) && .nugget_at_bound(vg, attr(x, "sac", exact = TRUE))
  bound <- (!is.null(vg) && !is.null(noise) &&
              !identical(cn$uncapped$source, "variogram nugget")) || no_noise
  one_c <- attr(x, "one_cell", exact = TRUE)
  cp_none <- no_noise && !is.na(attr(x, "variable") %||% NA_character_) &&
    !(is.list(one_c) && isTRUE(one_c$constant))
  cat(sprintf("  variogram   : %s\n",
              if (is.null(vg))
                (if (!is.null(noise))
                   sprintf("none usable (reliability is NA; %s)", noise)
                 else if (zero)
                   sprintf("none usable (reliability is NA; %s)", zero_text)
                 # A ladder of sizes that was given no `sac` fits none.
                 else if (identical(cn$source, "none"))
                   paste0("none fitted: a size ladder fits one only when `sac` is given ",
                          "(cp and reliability are NA)")
                 else "none usable (cp and reliability are NA)")
              else
                paste0(sprintf("nugget %.3g%s, partial sill %.3g, range %s", vg$nugget,
                               if (bound) " (at the fit's lower bound)" else "", vg$psill,
                               if (is.finite(vg$range)) .fmt_len(vg$range)
                               else "unidentified"),
                       if (!is.null(noise)) paste0("; ", noise)
                       else if (cp_none && zero) paste0("; ", zero_text)
                       else if (cp_none)
                         paste0("; cp is NA at every level: no level's cells hold two ",
                                "scored rows on average")
                       else "")))
  # The kind that built the cells: unrecorded for k-means from k-means++
  # starts, whose line is the one it always was.
  part <- attr(x, "partition", exact = TRUE)
  # The steps the WSS curve rises at are counted between levels, so on a
  # profile with fewer than two levels that have a WSS (the default ladder of
  # one size among them) there is no step to count and no clause, nor on a
  # curve that rises at none.  They are
  # counted over the levels printed: a subset of the rows keeps the whole
  # ladder's count in its attributes, and on a whole profile the two agree.
  if ("wss" %in% names(x)) {
    wss <- if ("levels" %in% names(x)) x$wss[order(x$levels)] else x$wss
    wss <- wss[is.finite(wss)]
    n_wss <- length(wss)
    bumps <- .wss_bumps(wss)
  } else {
    n_wss <- nrow(x)
    bumps <- attr(x, "wss_bumps")
  }
  cat(sprintf("  scored on   : %s; %s per level%s\n",
              if (is.na(attr(x, "variable"))) "geometry only" else attr(x, "variable"),
              if (is.list(part) && !is.null(part$kind)) .partition_label(part, attr(x, "nstart"))
              else sprintf("%d k-means++ restart%s", attr(x, "nstart"),
                           if (identical(as.integer(attr(x, "nstart")), 1L)) "" else "s"),
              # A curve that never rises says nothing here, so the clause
              # is printed only when it counts a rise.
              if (n_wss >= 2L && isTRUE(bumps > 0L))
                sprintf("; WSS rises at %d step(s)", bumps)
              else ""))
  # What one cell for the whole layer scores: the ladder starts at 2, so the
  # level every other has to beat is not a row of the table.
  one <- attr(x, "one_cell", exact = TRUE)
  if (is.list(one) && is.finite(one$rss %||% NA_real_)) {
    # rss and cp in one notation (.one_notation()).
    with_cp <- !isTRUE(one$constant) && is.finite(one$cp %||% NA_real_)
    nums <- .one_notation(c(one$rss, if (with_cp) one$cp), digits)
    # A response the test for `cp` finds constant on the subsample and the
    # estimate's does not on the layer is not called a constant beside a
    # `loo` that is scored.
    case <- .cp_constant_case(one, attr(x, "estimate", exact = TRUE))
    cat(sprintf("  one cell    : rss %s%s (one mean for the layer; a level has to beat it)\n",
                nums[1L],
                if (identical(case, "rows")) ", constant on the rows the test for cp reads"
                else if (identical(case, "beyond")) ", values out of range"
                else if (isTRUE(one$constant)) ", a constant"
                else if (with_cp) sprintf(", cp %s", nums[2L])
                else ""))
  }
  # The estimate the profile scores, the rows its leave-one-out error reads,
  # and that error with one mean for all of them.
  est <- attr(x, "estimate", exact = TRUE)
  # Under the split a selection half with no response leaves `loo` no row to
  # read; the line says that, and not "fewer than two rows".
  if (is.list(est) && !is.null(est$value) && isTRUE(est$n == 0L) &&
      identical(est$rows, "selection half"))
    cat(sprintf("  estimate    : %s; loo NA: no row of the selection half has a response\n",
                if (identical(est$value, "pooled"))
                  sprintf("pooled toward the %d nearest cells", est$neighbours)
                else "plain means"))
  else if (is.list(est) && !is.null(est$value))
    cat(sprintf("  estimate    : %s; loo on %d row%s of the %s; one cell: loo %s\n",
                if (identical(est$value, "pooled"))
                  sprintf("pooled toward the %d nearest cells", est$neighbours)
                else "plain means",
                est$n, if (isTRUE(est$n == 1L)) "" else "s",
                if (identical(est$rows, "selection half")) "selection half" else "layer",
                if (isTRUE(est$constant)) "NA (the response is constant)"
                else if (isTRUE(est$n < 2L)) "NA (fewer than two rows)"
                else if (.estimate_beyond_range(est)) "NA (the values are out of range)"
                else format(signif(est$loo_one_cell, digits))))
  if (all(c("elbow", "wss") %in% names(x)) && !any(is.finite(x$elbow)) &&
      sum(is.finite(x$wss)) >= 2L)
    cat("  elbow       : none; the WSS curve falls as it does with no cluster structure\n")
  sp <- attr(x, "split")
  if (!is.null(sp))
    cat(sprintf("  split       : response read on %d points; estimate on the other %d (attr \"split\")\n",
                length(sp$selection), length(sp$estimation)))
  cat("\n")
  tab <- as.data.frame(unclass(x))
  attributes(tab)[setdiff(names(attributes(tab)), c("names", "row.names", "class"))] <- NULL
  num <- vapply(tab, is.double, logical(1))
  tab[num] <- lapply(tab[num], signif, digits = digits)
  print(tab, row.names = FALSE)
  invisible(x)
}


# A flat region is every level within `tol` of the optimum, and the criterion
# curves are not monotone, so the region is a SET and routinely has holes in
# it: over 25 simulated fields, 9 of 100 criterion bands skipped at least one
# rung, one of them printing as "12 to 19" while rejecting five of the seven
# levels inside that range.  Adjacency is a fact about the ladder rather than
# about the numbers (19 and 21 are neighbours when nothing was scored between
# them), so the ladder has to come in with the band.
# The levels a criterion actually scored, read off the named value vector
# select_resolution() carries.
.scored_levels <- function(values) {
  if (is.null(values)) return(integer(0))
  as.integer(names(values))[is.finite(values)]
}

.band_runs <- function(flat, ladder) {
  flat <- sort(unique(as.integer(flat)))
  if (!length(flat)) return(NULL)
  # `ladder` is the levels the criterion was SCORED at, not every level on the
  # profile: a level k-means failed at is NA for every criterion, and treating
  # it as a rejection would print a hole the criterion never made.
  # Sorted here, not trusted: a profile re-sorted by a criterion column
  # (`prof[order(prof$cp), ]`) keeps its class and hands its levels over in
  # that order, and adjacency read off an unsorted ladder split every band.
  ladder <- sort(unique(as.integer(ladder)))
  pos <- match(flat, ladder)
  if (anyNA(pos)) return(data.frame(from = min(flat), to = max(flat)))
  cuts <- c(0L, which(diff(pos) != 1L), length(pos))
  do.call(rbind, lapply(seq_len(length(cuts) - 1L), function(i) {
    r <- flat[(cuts[i] + 1L):cuts[i + 1L]]
    data.frame(from = min(r), to = max(r))
  }))
}

# A band is a set of levels on a discrete ladder, drawn on a continuous axis.
# A run of a single level has zero width and vanishes, so each run is widened
# to the half-gap either side: the shading then covers the rungs it names and
# stops halfway to the ones it does not.  The end rungs mirror their one
# neighbouring gap so they get a band the same shape as the rest.
.band_rects <- function(flat, scored, ladder = scored, log_x = FALSE) {
  # Two ladders: adjacency (whether a gap is a rejection) is read off the
  # levels the criterion was SCORED at, while the half-gaps are measured on
  # the full ladder the axis shows, so an unscored rung between two accepted
  # ones is not shaded over and an end rung mirrors its real neighbour.
  runs <- .band_runs(flat, scored)
  if (is.null(runs)) return(NULL)
  lv <- sort(unique(as.numeric(ladder)))
  plain <- data.frame(xmin = runs$from, xmax = runs$to)
  if (length(lv) < 2L) return(plain)
  mid <- if (isTRUE(log_x)) function(a, b) sqrt(a * b) else function(a, b) (a + b) / 2
  inner <- mid(lv[-length(lv)], lv[-1L])
  edges <- c(if (isTRUE(log_x)) lv[1L]^2 / inner[1L] else 2 * lv[1L] - inner[1L],
             inner,
             if (isTRUE(log_x)) lv[length(lv)]^2 / inner[length(inner)]
             else 2 * lv[length(lv)] - inner[length(inner)])
  i <- match(runs$from, lv); j <- match(runs$to, lv)
  if (anyNA(i) || anyNA(j) || !all(is.finite(edges))) return(plain)
  data.frame(xmin = edges[i], xmax = edges[j + 1L])
}


.band_label <- function(flat, ladder) {
  runs <- .band_runs(flat, ladder)
  if (is.null(runs)) return("none")
  paste(ifelse(runs$from == runs$to, as.character(runs$from),
               sprintf("%d to %d", runs$from, runs$to)), collapse = ", ")
}


#' Choose a cell count from a resolution profile
#'
#' Picks the level a criterion prefers, together with the \emph{flat region}:
#' every level whose criterion value is within \code{tol} of the optimum.
#' Report the flat region with the count.
#' On the default profile, one size scored for pooled values, the default
#' criterion is that size: it returns the count the size gives, with no
#' optimum and no flat region (see "A profile built with an estimate"); what
#' follows is about the criteria read on a ladder of counts.  When the
#' optimum sits at an end of the levels the criterion was scored at,
#' the result says so and names the bound, because a bound is then doing the
#' choosing rather than the criterion (see
#' \code{\link{resolution_profile}} for what each criterion measures and
#' what it returns in practice).  The functions that take the result as a
#' cell count raise that as a warning of class
#' \code{spatialkit_bound_chosen}.
#'
#' @section What each criterion returns:
#' \describe{
#'   \item{\code{cp}}{The level that minimises Mallows' \eqn{C_p}: the count
#'     at which re-measuring the sampled sites, each predicted by its cell's
#'     mean, has the least estimated error (\code{\link{resolution_profile}}
#'     says what that leaves out for a new location).  On a smooth response
#'     with little noise that is the support ceiling.  The result also says whether the optimum beats one
#'     cell for the whole layer (\code{attr(profile, "one_cell")}), in
#'     \code{structured}.  It is \code{TRUE} when two things hold:
#'     \eqn{C_p} at one cell is above the optimum by more than \code{tol},
#'     and the cell means at the optimum differ from one mean by more than
#'     chance allows.  The second is the F test of the cells against one
#'     mean, \eqn{(TSS - RSS) / (L - 1)} over \eqn{RSS / (m - L)}, at 5
#'     percent after a Bonferroni adjustment for the levels the optimum was
#'     searched over (\code{structure_p} is the adjusted p-value).  The
#'     cells are fitted to the coordinates alone, so the test holds its
#'     level on a response with no spatial structure whatever \eqn{C_p}'s
#'     noise variance is, and it is what decides when that variance is 0:
#'     \eqn{C_p} is then \eqn{RSS / n}, which falls with every finer level
#'     by chance alone, and the first comparison says nothing.
#'     When either fails, \code{structured} is \code{FALSE}: one mean for
#'     the whole layer predicts as well as any level scored, so the
#'     response shows no spatial structure the cells can use and the count
#'     is not identified.  \code{structured} is also \code{FALSE} when the
#'     profile's variogram was refused for showing no spatial structure.
#'     \code{best} is still the argmin.  The F distribution is exact for a
#'     Gaussian response.  The test has little power on a small layer, so a
#'     \code{FALSE} there is weak evidence that there is no structure.}
#'   \item{\code{reliability}}{The level of highest reliability at or above
#'     the range floor the profile reports (when the layer supports the floor
#'     and the profile built its own ladder).  The reliability curve often
#'     peaks below the floor, and the floor is a level of every such ladder,
#'     so the result is often the floor, the coarsest count the range
#'     allows, with \code{edge} naming it (on a profile whose k-means failed at that
#'     level, the first level above it).  \code{range_floor = FALSE} reads
#'     every level and returns the curve's own maximum, which can be a count
#'     below the floor.}
#'   \item{\code{elbow}}{The number of clusters of the points, when they
#'     cluster; an error otherwise, because the column is \code{NA} at every
#'     level unless the WSS curve bends.}
#'   \item{\code{moran_z}}{Refused unless \code{diagnostic = TRUE}.  It is
#'     the level at which neighbouring cell means (or, with predictors,
#'     their regression residuals) are least autocorrelated.  \eqn{|z|} is
#'     near 0 at 10 to 20 cells whatever the data and grows as cells get
#'     finer than the range, so its minimum is usually the first level it
#'     can be computed at, or one near it, and it says nothing about how
#'     well the cells represent the response.}
#'   \item{\code{loo}}{The level with the lowest leave-one-out error of the
#'     estimate the profile was built for
#'     (\code{\link{resolution_profile}(estimate = )}); of levels with the
#'     same error, the one with the fewest cells.  The flat region is every
#'     level whose error is within \code{tol} of the lowest.  The column
#'     needs no variogram.  \code{structured} is read as for \code{cp}, with
#'     the leave-one-out error in place of \eqn{C_p}: it is \code{TRUE} when
#'     the error of one mean for all scored rows is above the optimum by
#'     more than \code{tol} and the F test of the cells at the optimum
#'     against one mean, adjusted for the levels searched, has
#'     \eqn{p < 0.05}; \code{one_cell} then holds the error of one mean.
#'     Under this criterion the count depends on the values of the response.
#'     When the profile's estimate is the pooled value and the lowest error
#'     is at the finest level scored, a note says that the end of the ladder
#'     chose the count.  For pooled values the error tends to keep falling to
#'     the finest level (see "How this was checked" in
#'     \code{\link{resolution_profile}}).  On a ladder \code{obs_per_cell}
#'     set, an optimum at
#'     an end has the \code{edge} \code{"the finest size offered
#'     (obs_per_cell)"} or \code{"the coarsest size offered
#'     (obs_per_cell)"}; a finest level the profile held to the most cells
#'     k-means can place keeps the label of the support ceiling.}
#'   \item{\code{size}}{The count a size gives,
#'     \code{max(2, round(n / obs_per_cell))}, with \code{n} the rows the
#'     size divides: the rows with a response, or every point for a profile
#'     without one.  No optimum is searched for.  The level returned is the
#'     first of three that applies: the level the profile built for that
#'     size; the count itself, when the profile has a partition at it;
#'     otherwise the built level nearest to the count on the log scale (of
#'     two as near, the one with fewer cells), with a warning of class
#'     \code{spatialkit_size_not_reached}, which says so when the count is
#'     more than k-means can place on the layer.  It reads any profile, one
#'     built without a response or without an estimate included, but not a
#'     column subset, which has lost the row count.  \code{flat} is the level,
#'     \code{value} the rows per cell it leaves (\code{n / best}), and
#'     \code{at_ceiling}, \code{at_floor} and \code{edge} are \code{NA}: no
#'     bound chose anything, so the functions that take the selection as a
#'     count raise no \code{spatialkit_bound_chosen}.  Under this rule
#'     neither the cells, which are fitted to the coordinates, nor their
#'     number, which is a count of rows, depend on the values of the
#'     response.
#'     A size does not ask whether the response has structure the cells can
#'     use, so \code{structured} asks it separately, on a profile built with
#'     an \code{estimate}.  It is \code{FALSE} when the leave-one-out error
#'     of one mean for all scored rows is within \code{tol} of the error at
#'     the level, or below it, or when the F test of the cells at the level
#'     against one mean has \eqn{p \ge 0.05}.  The count stands either way,
#'     since a size set it and no criterion: \code{structured = FALSE} says
#'     that the cell values will say little that one mean for the layer does
#'     not.  The functions that take the selection as a count then raise
#'     \code{spatialkit_no_structure}.  On a profile without an estimate
#'     \code{structured} is \code{NA}.}
#'   \item{\code{auto}}{The rule that goes with the profile's estimate:
#'     \code{"size"} for a profile built with \code{estimate = "pooled"},
#'     \code{"loo"} for \code{estimate = "mean"}, and \code{"cp"} for a
#'     profile without an estimate.  A column subset of a profile has lost
#'     the record of its estimate and is read by \code{"cp"}.
#'     \code{criterion} in the result is the criterion applied, never
#'     \code{"auto"}.}
#' }
#'
#' @section A profile built with an estimate:
#' This function's default criterion is \code{"auto"}: \code{"size"} for a
#' profile of pooled values, \code{"loo"} for one of plain means and
#' \code{"cp"} for a profile without an estimate.  A profile built with
#' \code{estimate} that is passed straight to
#' \code{\link{get_voronoi_seeds}()}, \code{\link{voronoi_seeds_kmeans}()} or
#' \code{\link{build_tessellation}()} as the count is read the same way, so
#' \code{select_resolution(profile)} and the profile itself give the same
#' count.  A profile of pooled values built with a ladder argument
#' (\code{n_levels} and the others) is read by the size as well: the
#' default returns the level nearest the count the size gives, on the
#' automatic ladder its top level, with \code{spatialkit_size_not_reached}.
#' \code{criterion = "cp"} reads \eqn{C_p} on a profile that has it.
#' \code{cp} is computed on such a profile as on any other and scores plain
#' means; when the profile's estimate is the pooled value the
#' result's note says so.
#'
#' \code{"cp"} and \code{"reliability"} cannot be read off a profile whose
#' ladder \code{obs_per_cell} set under \code{sac = "auto"}.  Such a profile
#' fits no variogram, both columns are \code{NA} at every level, and the
#' call is an error that names the ways to get them: build the profile with
#' \code{sac = NULL}, with a \code{sac} of your own, or with
#' \code{obs_per_cell = NULL}.  The default profile is such a profile.  On a
#' ladder of one size that has a
#' variogram either criterion returns the one level, with \code{edge}
#' \code{"the only level scored"}.
#'
#' For a ladder of one size, \code{summary()} of the profile lists each
#' criterion that is finite at the level and says that the size set the
#' count, and \code{plot()} draws each as one point, with no selected level
#' and no flat region.  When none is finite, as on a constant response, where
#' \code{loo} is \code{NA} too, or when no row of the selection half has a
#' response (\code{select_on = "split"}), \code{summary()} stops with an
#' error that says so.  In that last case \code{"cp"} and \code{"moran_z"},
#' and \code{"loo"} with an \code{estimate}, are errors that give the same
#' reason, except \code{"cp"} on a size ladder that fitted no variogram,
#' which gives the size ladder's reason, as above.
#'
#' @param profile A \code{resolution_profile}.
#' @param criterion Which rule sets the count: \code{"cp"} (minimised),
#'   \code{"reliability"} (maximised at or above the range floor),
#'   \code{"elbow"} (maximised), \code{"loo"} (the leave-one-out error of
#'   the profile's estimate, minimised), \code{"size"} (the count
#'   \code{obs_per_cell} gives), \code{"auto"} (\code{"size"} for a profile
#'   of pooled values, \code{"loo"} for one of plain means, \code{"cp"} for
#'   a profile without an estimate) or, with \code{diagnostic = TRUE},
#'   \code{"moran_z"} (\eqn{|z|} minimised).  Default \code{"auto"}.
#' @param tol Width of the flat region.  For \code{cp}, \code{reliability}
#'   and \code{loo} it is relative to the optimum's value (\code{0.02} keeps
#'   levels within 2 percent of it); for \code{elbow} and \code{moran_z},
#'   whose optimum can be zero, it is relative to the criterion's range over
#'   the ladder.  Under \code{"size"} there is no flat region, and
#'   \code{tol} is the margin by which the cells have to beat one mean for
#'   \code{structured} and nothing else.
#' @param range_floor For \code{criterion = "reliability"} only.
#'   \code{TRUE} (default) reads the criterion at the levels at or above
#'   the range floor in \code{attr(profile, "bounds")}.  It applies when the
#'   layer supports the floor, some scored level
#'   reaches it, and the profile built its own ladder (a ladder set with
#'   \code{levels} is read as given).  A floor above every level scored
#'   (above the ceiling, say) is not held: every level is read,
#'   \code{range_floor} in the result is \code{NA}, and \code{note} says
#'   so in an element named \code{floor}.  \code{FALSE} reads every level.
#' @param diagnostic \code{criterion = "moran_z"} is refused, with an error
#'   of class \code{spatialkit_diagnostic_criterion} that says what the
#'   column measures, unless this is \code{TRUE}: \code{moran_z} is a
#'   diagnostic of the cell means, not a count rule.  Default \code{FALSE}.
#' @param obs_per_cell For \code{criterion = "size"}: the mean number of
#'   rows per cell wanted, a single number of at least 1 (fractions are
#'   allowed).  \code{NULL} (default) is the profile's own size when it was
#'   built at exactly one (\code{\link{resolution_profile}(obs_per_cell =
#'   )}), and 4.5 otherwise.  Given with a criterion that is not
#'   \code{"size"} it is an error.
#' @return A list of class \code{resolution_selection} with these elements:
#'   \describe{
#'     \item{\code{best}}{The level.}
#'     \item{\code{flat}}{The levels in the flat region, ascending: a set,
#'       which can skip a rung.}
#'     \item{\code{criterion}}{The criterion applied, never \code{"auto"}.}
#'     \item{\code{value}}{The optimum.}
#'     \item{\code{at_ceiling}, \code{at_floor}}{Whether the optimum is the
#'       last or first of the levels this criterion was read at, which for
#'       \code{moran_z} starts above nine cells and for \code{reliability} at
#'       the range floor; both \code{NA} under \code{"size"}, which searches
#'       for no optimum.}
#'     \item{\code{edge}}{Which bound that is, in words: the support ceiling,
#'       the subsample's ceiling, the range floor, the ladder's own end, the
#'       finest or the coarsest size offered on a ladder \code{obs_per_cell}
#'       set, the only level scored, or the first or last level the
#'       criterion is computable at; \code{NA} for an interior optimum and
#'       under \code{"size"}.}
#'     \item{\code{n_levels}}{The levels on the profile.}
#'     \item{\code{values}}{The criterion at every level, \code{NA} where it
#'       could not be computed.}
#'     \item{\code{structured}}{For \code{cp}: \code{FALSE} when \code{cp} at
#'       one cell is not above the optimum by more than \code{tol} (below it
#'       included), when the cell means at the optimum differ from one mean
#'       by no more than chance allows, or when the variogram found no
#'       spatial structure; \code{TRUE} when the optimum beats one cell on
#'       both counts (see "What each criterion returns").  For \code{loo}
#'       and \code{size} on a profile built with \code{estimate}:
#'       \code{FALSE} when the leave-one-out error of one mean for all scored
#'       rows is within \code{tol} of the error at \code{best}, or below it,
#'       or when the cell means at \code{best} differ from one mean by no
#'       more than chance allows; \code{TRUE} when the cells beat one mean on
#'       both counts.  \code{TRUE} for an \code{elbow}; \code{NA} for
#'       \code{reliability} and \code{moran_z}, and for a profile that
#'       carries no one-cell value.}
#'     \item{\code{one_cell}}{\code{cp} at one cell under \code{cp}; the
#'       leave-one-out error of one mean for all scored rows under
#'       \code{loo} and \code{size}; \code{NA} otherwise.}
#'     \item{\code{structure_p}}{The p-value of the F test of the cells at
#'       \code{best} against one mean, multiplied by the number of levels
#'       searched and capped at 1 (a size searches one level); \code{NA}
#'       where \code{structured} is not read off \code{cp} or the
#'       leave-one-out error.}
#'     \item{\code{range_floor}}{The floor \code{reliability} was held to, or
#'       \code{NA}.}
#'     \item{\code{note}}{What the flags mean, in words: a character vector,
#'       one note an element; \code{NULL} when there is nothing to say.  The
#'       notes written under \code{"loo"} and \code{"size"}, for a
#'       profile built with \code{estimate} or with one size, and about the
#'       range floor, carry names:
#'       \code{size} (the size that set the count), \code{held} (a size the
#'       profile held to the most cells k-means can place),
#'       \code{structure} (why the count is not identified), \code{finest}
#'       (the lowest error of pooled values is at the finest level scored),
#'       \code{estimate} (\code{cp} scores plain means, on a profile of
#'       pooled values), \code{ladder} (the ladder is one size) and
#'       \code{floor} (under \code{reliability} with \code{range_floor =
#'       TRUE}: the range floor lies above every level scored, so it was not
#'       held; \code{structured} is \code{NA} there).  A note
#'       of \code{cp} or \code{moran_z} about the criterion itself has no
#'       name.  The warning of class \code{spatialkit_no_structure} that the
#'       functions taking the selection as a count raise carries every note
#'       but those named \code{size}, \code{held}, \code{finest},
#'       \code{estimate} and \code{ladder}.}
#'     \item{\code{seeds}}{An sf POINT layer, with \code{seed_id}, of the
#'       centres of the partition the profile scored at \code{best}, in the
#'       CRS it was computed in; \code{NULL} for a profile that does not
#'       carry them.  See "Seeds" below.}
#'     \item{\code{partition}}{For a profile built with \code{partition =
#'       "density"} or \code{init = "random"}: \code{kind}, \code{init},
#'       \code{density_power} and \code{density_k}.  The seeds carry it as
#'       \code{attr(, "partition")}; the cells are those the profile built,
#'       whatever kind built them.  It stays the last element.}
#'   }
#'   For \code{"loo"} and \code{"size"}, and for any criterion on a profile
#'   built with \code{estimate}, the list has these elements after
#'   \code{seeds}:
#'   \describe{
#'     \item{\code{estimate}}{The profile's, \code{"mean"} or
#'       \code{"pooled"}; \code{NA} for a profile without one.}
#'     \item{\code{obs_per_cell}}{Rows per cell at \code{best}: the rows a
#'       size divides over \code{best}; \code{NA} for an object that keeps
#'       no row count.}
#'     \item{\code{obs_per_cell_asked}}{The size asked for; \code{NA} unless
#'       the criterion is \code{"size"}.}
#'     \item{\code{scored_per_cell}}{The profile's column at \code{best}: the
#'       rows the leave-one-out error read over the cells that hold one.  It
#'       is not \code{obs_per_cell}: it leaves out rows the error did not
#'       read and cells that hold none of them, as under
#'       \code{select_on = "split"}.}
#'     \item{\code{loo}, \code{loo_one_cell}}{The leave-one-out error at
#'       \code{best} and that of one mean for all scored rows.}
#'     \item{\code{share_alone}, \code{own_weight}}{The profile's columns at
#'       \code{best}.}
#'     \item{\code{count_rule}}{A list of class \code{spatialkit_count_rule}
#'       that records how the count was set: \code{rule} (the criterion
#'       applied), \code{estimate} (the estimate the rule was computed for:
#'       the profile's for \code{"size"} and \code{"loo"}, \code{"mean"} for
#'       \code{"cp"}, \code{NA} otherwise), \code{cells},
#'       \code{obs_per_cell}, \code{obs_per_cell_asked}, \code{response},
#'       \code{n} (the rows the size divides), \code{n_points}, \code{n_fit}
#'       (the rows the centres were fitted to; fewer than \code{n_points}
#'       for a subsample), \code{seed}, \code{features}, \code{scored} (what
#'       the profile scored at \code{best} for its estimate:
#'       \code{estimate}, \code{n}, \code{cells}, \code{loo}, \code{loo_se},
#'       \code{loo_one_cell}, \code{share_alone}, \code{own_weight},
#'       \code{structured}, \code{rows} and \code{centres}, the matrix of the
#'       centres the rows were scored in, in \code{crs} and in the profile's
#'       order; \code{NULL} without an estimate), \code{partition},
#'       \code{crs} and \code{scored_cells} (\code{NA}: the record stands for
#'       a count).}
#'   }
#'   A \code{"cp"} selection off a profile without an estimate has
#'   \code{count_rule} as well, after \code{seeds}, and nothing else of
#'   this list: its \code{estimate} is \code{"mean"}, since \eqn{C_p} scores
#'   plain means, and \code{scored} is \code{NULL}.  Under \code{"loo"} and
#'   \code{"size"} \code{one_cell} holds the leave-one-out error of one mean
#'   and \code{range_floor} is \code{NA}.
#'
#'   \code{seeds} carries the same record as \code{attr(, "count_rule")}
#'   with \code{scored_cells = TRUE}, since they are the centres that were
#'   scored, or \code{FALSE} when they were refitted to every point, since
#'   they are then other cells built from the count.  The record travels on
#'   with the seeds, the cells and the assigned layer to
#'   \code{\link{summarize_by_cell}()}, which warns when it reports another
#'   cell value than the count was chosen for (class
#'   \code{spatialkit_estimate_mismatch}) and when the cells or rows it is
#'   given are not the ones the count was scored on
#'   (\code{spatialkit_cells_differ}).
#'
#'   Seeds: the Voronoi cells of the seeds are the cells that were scored;
#'   \code{\link{get_voronoi_seeds}(method = "kmeans", n = <this>)} and
#'   \code{\link{voronoi_seeds_kmeans}(k = <this>)} return them.  On a
#'   profile without an estimate whose centres were fitted to a subsample
#'   (\code{n_sample} below \code{n} in \code{attr(profile, "bounds")}) the
#'   seeds are those centres refitted to every point: the kind's own
#'   iteration (Hartigan and Wong's for \code{"kmeans"}, Lloyd's on every
#'   point's density weights for \code{"density"}) run from the centres
#'   scored, with the profile's iteration limit and no random draw.  Where
#'   Hartigan and Wong's algorithm refuses the centres, Lloyd's iteration
#'   with every weight one runs in its place, and a log line says so.  Such
#'   seeds carry \code{attr(, "refit")}: \code{rows} (the points),
#'   \code{subsample} (the points the profile fitted to), \code{kind},
#'   \code{iter}, \code{iter_max}, \code{converged}, \code{wss_scored} (the
#'   within-cell sum of squares of every point in the cells of the centres
#'   scored, each cell about its own mean) and \code{wss} (the same of the
#'   refitted cells).  Their cells are then not the cells scored, and the
#'   count is still the one the subsample gave; the centres scored are
#'   \code{attr(profile, "centres")[[as.character(best)]]}.  The refit reads
#'   every point's coordinates from \code{attr(profile, "refit_rows")}; on a
#'   profile without that attribute the centres scored are the seeds, and a
#'   log line says so.  The refit is not run either, and the centres scored
#'   are the seeds, when it would pass the work limits of a profile's own
#'   fits (see "Conditions" in \code{\link{resolution_profile}}); a log line
#'   says so.  A profile with an estimate scores it on every row of the
#'   layer in the cells of the centres fitted to the subsample, so its seeds
#'   are those centres, whose cells are the cells scored.  \code{summary()}
#'   and \code{plot()} of a profile read no seeds and refit nothing.
#' @family resolution
#' @examplesIf requireNamespace("gstat", quietly = TRUE) && (!nzchar(Sys.getenv("OMP_THREAD_LIMIT")) || requireNamespace("RhpcBLASctl", quietly = TRUE))
#' \dontshow{
#' # Some OpenMP builds of BLAS hang when OMP_THREAD_LIMIT is below the number of
#' # threads they ask for, as on two of CRAN's machines. One thread avoids it.
#' if (!interactive() && requireNamespace("RhpcBLASctl", quietly = TRUE))
#'   RhpcBLASctl::omp_set_num_threads(1L)
#' }
#' library(sf)
#' # An exponential field with range parameter 200 (true effective range
#' # 600 m) on a 1 km square, with a nugget of 0.6 on a unit sill.
#' set.seed(4)
#' n <- 400
#' xy <- data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000))
#' D  <- as.matrix(dist(xy))
#' xy$z <- as.numeric(t(chol(exp(-D / 200) + diag(0.6, n))) %*% rnorm(n))
#' pts <- st_as_sf(xy, coords = c("x", "y"), crs = 32632)
#'
#' # The default profile is one size scored for pooled values, and the
#' # default criterion, "auto", reads it by that size.
#' select_resolution(resolution_profile(pts, response_var = "z"))
#'
#' # A ladder of counts for plain means, read by Mallows' Cp.
#' prof <- resolution_profile(pts, response_var = "z", n_levels = 12,
#'                            estimate = NULL)
#' sel <- select_resolution(prof, criterion = "cp")
#' sel               # the level, and the flat region around it
#' sel$flat          # every level within `tol` of the optimum
#' sel$edge          # the bound the optimum sits on; NA when interior
#' sel$structured    # FALSE when one cell for the layer does as well
#'
#' # Reliability prefers coarse cells: it is read at or above the floor the
#' # autocorrelation range sets, and the result says in words when the
#' # floor is choosing.
#' rel <- select_resolution(prof, criterion = "reliability")
#' rel
#' rel$at_floor
#' rel$edge
#' @export
select_resolution <- function(profile,
                              criterion = c("auto", "cp", "reliability", "elbow",
                                            "moran_z", "loo", "size"),
                              tol = 0.02, range_floor = TRUE, diagnostic = FALSE,
                              obs_per_cell = NULL) {
  # A tie of a neighbour search that the rounding of the coordinates can
  # have parted is said once, when the call returns (.tie_watch()).
  tie_end <- .tie_watch("select_resolution", "the points of `profile`", plural = TRUE)
  on.exit(tie_end(returnValue(tie_end), attr(profile, "centres_crs", exact = TRUE)), add = TRUE)
  if (!inherits(profile, "resolution_profile"))
    stop("select_resolution(): `profile` must come from resolution_profile().",
         call. = FALSE)
  criterion <- match.arg(criterion)
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol < 0)
    stop("select_resolution(): `tol` must be a single non-negative number.", call. = FALSE)
  if (!is.logical(range_floor) || length(range_floor) != 1L || is.na(range_floor))
    stop("select_resolution(): `range_floor` must be TRUE or FALSE.", call. = FALSE)
  if (!is.logical(diagnostic) || length(diagnostic) != 1L || is.na(diagnostic))
    stop("select_resolution(): `diagnostic` must be TRUE or FALSE.", call. = FALSE)
  if (!is.null(obs_per_cell) &&
      !(is.numeric(obs_per_cell) && !is.object(obs_per_cell) && length(obs_per_cell) == 1L &&
        is.finite(obs_per_cell) && obs_per_cell >= 1))
    stop(sprintf(paste0("select_resolution(): `obs_per_cell` must be NULL or a single ",
                        "number of at least 1; got %s."), .got_text(obs_per_cell)),
         call. = FALSE)
  # The estimate the profile scores, when it names one.  "auto" is the rule
  # that goes with it: a size for pooled values, the leave-one-out minimum
  # for plain means, and Cp for a profile that names none (one built without
  # `estimate`, and a column subset, which has lost its attributes).
  est <- attr(profile, "estimate", exact = TRUE)
  est_value <- .profile_estimate(profile)
  asked <- criterion
  if (criterion == "auto")
    criterion <- if (identical(est_value, "pooled")) "size"
                 else if (identical(est_value, "mean")) "loo"
                 else "cp"
  # "auto" is the default, and match.arg() gives it whether the caller named
  # it or not, so it is called the default and not something asked for, as
  # the default size is (.size_source_text()).
  if (!is.null(obs_per_cell) && criterion != "size")
    stop(sprintf(paste0("select_resolution(): `obs_per_cell` is read by criterion = \"size\" ",
                        "only, and %s."),
                 if (asked == "auto")
                   sprintf("criterion = \"auto\", the default, reads this profile by \"%s\"",
                           criterion)
                 else sprintf("criterion = \"%s\" was asked for", asked)),
         call. = FALSE)
  # `[` keeps the class, so a subset arrives here looking like a profile.  An
  # empty one or a column subset missing the criterion used to fall through to
  # the "NA at every level" error below, which sends the user off to add a
  # response or fix a variogram when the real problem is the object.
  if (nrow(profile) == 0L)
    stop("select_resolution(): `profile` has no levels; it is an empty subset ",
         "of a resolution profile.", call. = FALSE)
  if (criterion == "size")
    return(.select_size(profile, obs_per_cell, tol, est_value))
  if (criterion == "loo" && !"loo" %in% names(profile))
    stop(paste0("select_resolution(): `profile` has no `loo` column; build it with ",
                "resolution_profile(estimate = \"mean\") or estimate = \"pooled\"."),
         call. = FALSE)
  if (!criterion %in% names(profile) || !"levels" %in% names(profile))
    stop(sprintf(paste0("select_resolution(): `profile` has no `%s` column%s; ",
                        "it is a column subset of a resolution profile. Pass ",
                        "the profile resolution_profile() returned."),
                 if (criterion %in% names(profile)) "levels" else criterion,
                 if (!criterion %in% names(profile) && !"levels" %in% names(profile))
                   " (nor `levels`)" else ""),
         call. = FALSE)
  v <- as.numeric(profile[[criterion]])
  if (criterion == "moran_z") v <- abs(v)
  ok <- is.finite(v)
  one <- attr(profile, "one_cell", exact = TRUE)
  # The sizes of a ladder `obs_per_cell` set, when the profile is on one.
  ladder_sizes <- if (is.list(attr(profile, "bounds", exact = TRUE)))
    attr(profile, "bounds", exact = TRUE)$obs_per_cell else NULL
  # A constant response is its own case: Cp is NA because no level fits a
  # constant better than another, and the message used to ask for "a level
  # whose cells hold two scored rows", which every level of that profile had.
  # Where the estimate's test finds spread on the rows it reads, the message
  # says what each test found.
  case <- .cp_constant_case(one, est)
  if (!any(ok) && criterion %in% c("cp", "moran_z") && identical(case, "beyond"))
    stop(sprintf(paste0("select_resolution(): `%s` is NA at every level because the values ",
                        "of the response lie beyond what the arithmetic of the profile ",
                        "holds, which is values up to %s in absolute value whose largest ",
                        "distance from their median is at least %s. Rescaled by a power of ",
                        "ten to within that, the response is scored."),
                 criterion, .bound_text(.POOL_Y_MAX), .bound_text(.POOL_Y_MIN)),
         call. = FALSE)
  if (!any(ok) && criterion %in% c("cp", "moran_z") && identical(case, "rows"))
    stop(sprintf(paste0("select_resolution(): `%s` is NA at every level because the test ",
                        "for `cp` finds the response constant on the %d scored row(s) it ",
                        "reads: its total sum of squares is rounding error at most on their ",
                        "scale. The estimate reads %d row(s), and finds spread there, so ",
                        "`loo` is scored: select_resolution(criterion = \"loo\") reads it."),
                 criterion, as.integer(one$n), as.integer(est$n)),
         call. = FALSE)
  if (!any(ok) && criterion %in% c("cp", "moran_z") && is.list(one) && isTRUE(one$constant))
    stop(sprintf(paste0("select_resolution(): `%s` is NA at every level because the %s is ",
                        "constant: its total sum of squares is rounding error at most, ",
                        "so no cell count fits it better than another."),
                 criterion,
                 if (identical(attr(profile, "variable"), "residuals"))
                   "OLS residual of the response on the predictors" else "response"),
         call. = FALSE)
  # The same for the leave-one-out error, whose reference is the estimate's:
  # the rows it read do not vary.
  if (!any(ok) && criterion == "loo" && is.list(est) && isTRUE(est$constant))
    stop(sprintf(paste0("select_resolution(): `%s` is NA at every level because the %s is ",
                        "constant: its total sum of squares is rounding error at most, ",
                        "so no cell count fits it better than another."),
                 criterion, "response"),
         call. = FALSE)
  # And values beyond what the estimate's arithmetic holds: every level's
  # fit refused them.
  if (!any(ok) && criterion == "loo" && .estimate_beyond_range(est))
    stop(sprintf(paste0("select_resolution(): `loo` is NA at every level because the values ",
                        "of the response lie beyond what the arithmetic of the estimate ",
                        "holds, which is values up to %s in absolute value whose largest ",
                        "distance from their median is at least %s. Rescaled by a power of ",
                        "ten to within that, the response is scored."),
                 .bound_text(.POOL_Y_MAX), .bound_text(.POOL_Y_MIN)),
         call. = FALSE)
  # And under the split, a selection half with no response: the error read
  # no row at all, and "a cell that holds two rows" is not what it lacks.
  if (!any(ok) && criterion == "loo" && is.list(est) && isTRUE(est$n == 0L) &&
      identical(est$rows, "selection half"))
    stop(paste0("select_resolution(): `loo` is NA at every level because no row of the ",
                "selection half has a response: under select_on = \"split\" the profile ",
                "scores the estimate on that half alone."),
         call. = FALSE)
  # A ladder of sizes that was given no `sac` fitted no variogram, so Cp has
  # no noise variance and the reliability no range.  Said here, with the
  # ways to get the column, and not as a profile that lacks a response.
  if (!any(ok) && criterion %in% c("cp", "reliability") &&
      identical(attr(profile, "cp_noise", exact = TRUE)$source, "none"))
    stop(sprintf(paste0("select_resolution(): `%s` is NA at every level: this profile is on ",
                        "a size ladder (obs_per_cell = %s), which fits no variogram unless ",
                        "`sac` is given, and `%s` takes its %s from one. Build the profile ",
                        "with `sac = NULL` to have the variogram estimated, with a `sac` of ",
                        "your own, or with obs_per_cell = NULL for the automatic ladder; ",
                        "criterion = \"size\" reads this profile."),
                 criterion, .got_text(ladder_sizes), criterion,
                 if (criterion == "cp") "noise variance" else "range"),
         call. = FALSE)
  # A layer whose rows have a response and none of them every predictor
  # leaves `cp` and `moran_z` NA, with or without the split: "it needs a
  # response" sent the caller to look for a response that the layer has.
  if (!any(ok) && criterion %in% c("cp", "moran_z") && .no_complete_row(profile))
    stop(sprintf(paste0("select_resolution(): `%s` is NA at every level because no row of the ",
                        "layer has a response and every predictor: %s."),
                 criterion, .no_complete_text(profile)),
         call. = FALSE)
  # Under the split, a selection half with no response leaves `cp` and
  # `moran_z` NA too, with or without an estimate, for the same reason.
  if (!any(ok) && criterion %in% c("cp", "moran_z") && .split_no_response(profile))
    stop(sprintf(paste0("select_resolution(): `%s` is NA at every level because no row of the ",
                        "selection half has a response%s: under select_on = \"split\" the ",
                        "profile reads the response on that half alone."),
                 criterion,
                 if (isTRUE(attr(profile, "bounds", exact = TRUE)$predictors))
                   " and every predictor" else ""),
         call. = FALSE)
  # The finest level whose cells hold two scored rows on average has a
  # residual mean square of 0, so `cp` has no noise variance though the
  # layer meets every need the general message names.
  cn0 <- attr(profile, "cp_noise", exact = TRUE)
  if (!any(ok) && criterion == "cp" && is.list(cn0) && identical(cn0$source, NA_character_) &&
      is.character(cn0$reason) && length(cn0$reason) == 1L)
    stop(sprintf("select_resolution(): `cp` is NA at every level: %s.", cn0$reason),
         call. = FALSE)
  if (!any(ok))
    stop(sprintf(paste0("select_resolution(): `%s` is NA at every level%s."),
                 criterion,
                 switch(criterion,
                        cp = paste0(" (it needs a response, and a level whose cells hold ",
                                    "two scored rows each on average for its noise ",
                                    "variance when the variogram gives no nugget)"),
                        reliability = " (it needs a usable variogram with an identified range)",
                        moran_z = " (it needs a response and more than nine cells)",
                        elbow = paste0(" (the WSS curve has no elbow: on log-log axes it ",
                                       "falls in a straight line, as it does for points ",
                                       "with no cluster structure, so the geometry names ",
                                       "no cell count)"),
                        loo = paste0(" (it needs a level at which some cell holds two ",
                                     "rows with a response)"),
                        "")), call. = FALSE)
  maximise <- criterion %in% c("reliability", "elbow")
  lv <- profile$levels
  bounds <- attr(profile, "bounds")
  with_pred <- identical(attr(profile, "variable"), "residuals")
  # moran_z is Moran's z of the cell means.  Its smallest |z| is where that
  # test has least power, about 10 to 20 cells, whatever the layer, and it
  # used to be handed over as a cell count like any other criterion's.
  what_z <- if (with_pred)
    "the residuals of the cell means regressed on the cell-mean predictors"
  else "the cell means"
  if (criterion == "moran_z" && !diagnostic)
    stop(errorCondition(
      sprintf(paste0("select_resolution(): `moran_z` is a diagnostic, not a count rule, ",
                     "and is read only when asked for with `diagnostic = TRUE`. It is ",
                     "Moran's z of %s over each cell's 8 nearest cells: a test of whether ",
                     "neighbouring cells are independent. It is near 0 at about 10 to 20 ",
                     "cells whatever the data, where that neighbour graph is close to ",
                     "complete, and grows as the cells get finer than the range, so its ",
                     "smallest |z| (here at %d cells; it is computable from %d and the ",
                     "ladder runs to %d) does not say how well the cells represent the ",
                     "response. `cp` does."),
              what_z, as.integer(lv[ok][which.min(v[ok])]), as.integer(min(lv[ok])),
              as.integer(max(lv))),
      class = "spatialkit_diagnostic_criterion", call = NULL))
  # Reliability tends to peak at a few cells, below the range floor, so on a
  # ladder from 2 its maximum is a count whose cells are wider than the
  # range.  It is read at or above the floor the profile reports, which is
  # where the ladder itself used to start.  A ladder the caller set with
  # `levels` is read as given, as it always was.
  held_floor <- NA_integer_
  if (criterion == "reliability" && range_floor && is.list(bounds) &&
      isTRUE(bounds$supported) && isFALSE(bounds$levels_given) &&
      is.finite(bounds$range %||% NA_real_) && is.finite(bounds$floor %||% NA_integer_) &&
      any(ok & lv >= bounds$floor)) {
    ok <- ok & lv >= bounds$floor
    held_floor <- as.integer(bounds$floor)
  }
  # A floor above every level scored cannot be held, and reliability is then
  # read at every level, where its optimum is a count whose cells are wider
  # than the range.  The result said nothing of it: `range_floor` was NA, as
  # it is when the floor is not asked for.  A floor past the integer range
  # is NA in the bounds and is read from the area and the range.
  floor_note <- NULL
  if (criterion == "reliability" && range_floor && is.na(held_floor) && is.list(bounds) &&
      isFALSE(bounds$levels_given) && is.finite(bounds$range %||% NA_real_) &&
      bounds$range > 0) {
    fl <- if (is.finite(bounds$floor %||% NA_integer_)) as.numeric(bounds$floor)
          else if (is.finite(bounds$area %||% NA_real_))
            max(2, ceiling(bounds$area / bounds$range^2))
          else NA_real_
    if (is.finite(fl) && !any(ok & lv >= fl))
      floor_note <- sprintf(
        paste0("the range floor (%.0f cells, area / range^2) lies above every level %s, ",
               "so it was not held: reliability was read at every level, and its ",
               "optimum is a count whose cells are wider than the range."),
        fl,
        if (fl > max(lv))
          sprintf("of the ladder (%d to %d cells)", as.integer(min(lv)), as.integer(max(lv)))
        else sprintf("at which reliability is finite (the finest is %d cells)",
                     as.integer(max(lv[ok]))))
  }
  opt <- if (maximise) max(v[ok]) else min(v[ok])
  best <- lv[ok][if (maximise) which.max(v[ok]) else which.min(v[ok])]
  # Of levels with the same leave-one-out error, the one with the fewest
  # cells, whatever order the rows of the profile are in.
  if (criterion == "loo") best <- min(lv[ok][v[ok] == opt])
  flat <- if (criterion %in% c("cp", "reliability", "loo")) {
    if (maximise) lv[ok][v[ok] >= opt * (1 - tol)] else lv[ok][v[ok] <= opt * (1 + tol)]
  } else {
    band <- tol * diff(range(v[ok]))
    if (maximise) lv[ok][v[ok] >= opt - band] else lv[ok][v[ok] <= opt + band]
  }
  # A negative optimum sends the multiplicative threshold PAST the optimum, so
  # not even the argmin qualifies and the band comes back empty.  The optimum
  # is within any tolerance of itself by definition, so that is the floor.
  if (!length(flat)) flat <- best
  # The edge flags are relative to the levels this criterion was SCORED at,
  # not to the ladder: Moran's z is NA at nine cells or fewer, and an optimum
  # at the first level it could be computed at is a bound choosing just as
  # much as the ladder's end is.  `edge` then says WHICH bound, read off the
  # profile's own record of why the ladder stops where it does, because the
  # notes used to name "the support ceiling (n / min_cell_n)" for a ladder
  # the caller had set with `levels =`.
  scored <- lv[ok]
  at_ceiling <- best == max(scored); at_floor <- best == min(scored)
  edge <- .ladder_edge(best, scored, lv, bounds, held_floor = held_floor)
  # Whether the criterion found anything to choose on.  For Cp: does any
  # level beat one cell for the whole layer by more than `tol`?  When one
  # cell is inside the flat region, one mean predicts as well as the cells
  # and the argmin is a draw from the noise.  Compared only while the `cp`
  # column is the one the one-cell value was computed with (a profile whose
  # column was edited has no such reference).
  structured <- NA
  one_cp <- NA_real_
  structure_p <- NA_real_
  note <- NULL
  # Whether a note of Cp's already says that the count is not identified.
  said_unidentified <- FALSE
  if (criterion == "cp") {
    ref <- if (is.list(one)) one$cp_levels else NULL
    same <- is.list(one) && is.finite(one$cp %||% NA_real_) && !is.null(ref) &&
      all(as.character(lv) %in% names(ref)) &&
      isTRUE(all.equal(unname(ref[as.character(lv)]), as.numeric(profile[["cp"]])))
    if (same) {
      one_cp <- one$cp
      # Two things have to hold for the count to be called identified.  Cp at
      # the optimum is below Cp at one cell by more than `tol`; and the cell
      # means there differ from one mean by more than chance, by the F test
      # the profile kept at every level, at 5 percent after a Bonferroni
      # adjustment for the levels the optimum was searched over.  The first
      # alone has no sampling error in it: on white noise it called the count
      # identified on 14 percent of layers of 60 points, 10 of 120 and 5 of
      # 300 (both together: 2, 4 and 3), and on every layer whose Cp had a
      # noise variance of 0, where Cp is RSS / n and a finer level beats one
      # cell by more than `tol` by chance alone.
      beats <- !(one_cp <= opt * (1 + tol))
      n_searched <- sum(ok)
      p_raw <- if (is.null(one$f_p)) NA_real_ else unname(one$f_p[as.character(best)])[1L]
      if (is.finite(p_raw)) structure_p <- min(1, p_raw * n_searched)
      by_chance <- is.finite(structure_p) && structure_p >= 0.05
      structured <- if (!beats || by_chance) FALSE
                    else if (is.finite(structure_p)) TRUE
                    else NA
      p_text <- if (is.finite(structure_p))
        sprintf("p = %s after adjusting for the %d level%s searched",
                format(signif(structure_p, 2)), n_searched, if (n_searched == 1L) "" else "s")
      else ""
      # Cp's noise variance, when it is no penalty at all.
      cn <- attr(profile, "cp_noise", exact = TRUE)
      vgm <- attr(profile, "variogram", exact = TRUE)
      no_penalty <- is.list(cn) && is.finite(cn$value %||% NA_real_) &&
        (cn$value <= 0 ||
           (is.list(vgm) && is.finite(vgm$psill %||% NA_real_) &&
              cn$value <= 1e-4 * (cn$value + vgm$psill)))
      said_unidentified <- !beats || by_chance
      # The two numbers in one notation (.one_notation()).  The rule is
      # one_cp <= opt * (1 + tol), so one cell may be below the optimum or a
      # little above it, and the sentence says the rule, not "within".
      nums <- .one_notation(c(one_cp, opt))
      if (!beats)
        note <- sprintf(paste0("Cp at one cell (%s) is not above the optimum (%s) by more ",
                               "than %s%%: one mean for the whole layer predicts as well as ",
                               "any level scored, so the response shows no spatial structure ",
                               "the cells can use and the count is not identified."),
                        nums[1L], nums[2L], format(100 * tol))
      else if (by_chance)
        note <- sprintf(paste0("the cell means at %d cells differ from one mean for the ",
                               "whole layer by no more than chance allows (F test of the ",
                               "cells against one mean, %s), so the response shows no ",
                               "spatial structure the cells can use and the count is not ",
                               "identified. %s"),
                        as.integer(best), p_text,
                        if (no_penalty)
                          paste0("Cp's noise variance is 0: Cp has no penalty and falls ",
                                 "with every finer level whatever the response.")
                        else sprintf(paste0("Cp at one cell is %s against %s at the optimum, ",
                                            "a gap that chance produces on a layer of this size."),
                                     nums[1L], nums[2L]))
      else if (isTRUE(structured) && no_penalty)
        note <- sprintf(paste0("Cp's noise variance is 0, so Cp is RSS / n and falls with ",
                               "every finer level by chance alone: its comparison with one ",
                               "cell says nothing, and `structured` rests on the F test of ",
                               "the cells against one mean alone (%s)."), p_text)
      else if (is.na(structured))
        note <- paste0("Cp at one cell is above the optimum by more than `tol`, but the ",
                       "profile carries no F test of the cells against one mean at this ",
                       "level, so whether that is more than chance is not known.")
    }
    sac_prof <- attr(profile, "sac", exact = TRUE)
    why_sac  <- attr(sac_prof, "rejected_reason")
    # The notes are pasted one after the other into the warning
    # get_voronoi_seeds() raises, so after another note this one is a
    # sentence of its own, and after one that already says the count is not
    # identified it does not say so again.
    if (.sac_no_structure(sac_prof)) {
      structured <- FALSE
      why_text <- as.character(why_sac)[1L]
      note <- c(note,
        if (said_unidentified)
          sprintf("The profile's variogram found no spatial structure in the response either (%s).",
                  why_text)
        else sprintf(paste0("%s profile's variogram found no spatial structure in the response ",
                            "(%s), so the count is not identified."),
                     if (length(note)) "The" else "the", why_text))
    }
  } else if (criterion == "elbow") {
    structured <- TRUE
  } else if (criterion == "moran_z") {
    note <- sprintf(paste0("moran_z is a diagnostic, not a count rule: this is the level ",
                           "at which %s are least autocorrelated across neighbouring ",
                           "cells, not the level that represents the response best."),
                    what_z)
  } else if (criterion == "loo") {
    # The same two questions as for Cp, asked of the leave-one-out error of
    # the profile's estimate: is it below that of one mean for every scored
    # row by more than `tol`, and do the cell means at the optimum differ
    # from one mean by more than chance, after the adjustment for the levels
    # searched.  Read only while the `loo` column is the one the references
    # were recorded with.
    n_searched <- sum(ok)
    st <- .estimate_structure(profile, best, tol, n_searched = n_searched)
    structured  <- st$structured
    one_cp      <- st$one_cell
    structure_p <- st$structure_p
    p_text <- if (is.finite(structure_p))
      sprintf("p = %s after adjusting for the %d level%s searched",
              format(signif(structure_p, 2)), n_searched, if (n_searched == 1L) "" else "s")
    else ""
    # As for Cp: the two numbers in one notation, and the rule said as it
    # is, one_cell <= opt * (1 + tol), which holds where one mean is lower.
    nums <- .one_notation(c(one_cp, opt))
    if (isFALSE(st$beats))
      note <- c(structure = sprintf(
        paste0("the leave-one-out error at one cell (%s) is not above the optimum (%s) ",
               "by more than %s%%: one mean for the whole layer predicts as well as any ",
               "level scored, so the response shows no spatial structure the cells can ",
               "use and the count is not identified."),
        nums[1L], nums[2L], format(100 * tol)))
    else if (isFALSE(structured))
      note <- c(structure = sprintf(
        paste0("the cell means at %d cells differ from one mean for the whole layer by ",
               "no more than chance allows (F test of the cells against one mean, %s), so ",
               "the response shows no spatial structure the cells can use and the count ",
               "is not identified. The leave-one-out error at one cell is %s against %s ",
               "at the optimum, a gap that chance produces on a layer of this size."),
        as.integer(best), p_text, nums[1L], nums[2L]))
    else if (isTRUE(st$beats) && is.na(structured))
      note <- c(structure = paste0(
        "the leave-one-out error at one cell is above the optimum by more than `tol`, ",
        "but the profile carries no F test of the cells against one mean at this level, ",
        "so whether that is more than chance is not known."))
    # For pooled values the error can keep falling to the end of the ladder.
    # When it did, the ladder's end set the count.
    if (identical(est_value, "pooled") && best == max(lv[ok]))
      note <- c(note, finest = paste0(
        "the lowest leave-one-out error of the pooled value is at the finest level ",
        "scored, so the end of the ladder chose the count. criterion = \"size\" sets ",
        "it by a size."))
  }
  # Cp scores plain means whatever the profile's estimate is.
  if (criterion == "cp" && identical(est_value, "pooled"))
    note <- c(note, estimate = paste0(
      "cp scores plain means, and this profile's estimate is the pooled value; ",
      "criterion = \"size\" is the rule for it."))
  # A ladder of one size is one level, so the criterion had nothing to choose
  # among.
  if (criterion %in% c("cp", "reliability") && length(ladder_sizes) == 1L)
    note <- c(note, ladder = sprintf(
      paste0("the ladder is one size (obs_per_cell = %s), so %s had one level to choose ",
             "from. Build the profile with obs_per_cell = NULL, or with several sizes, ",
             "for a ladder %s can choose on."),
      .got_text(ladder_sizes), criterion, criterion))
  if (!is.null(floor_note)) note <- c(note, floor = floor_note)
  sel <- structure(list(best = as.integer(best), flat = sort(as.integer(flat)),
                 criterion = criterion, value = opt,
                 at_ceiling = at_ceiling, at_floor = at_floor, edge = edge,
                 n_levels = length(lv),
                 values = stats::setNames(v, lv),
                 structured = structured, one_cell = one_cp,
                 structure_p = structure_p,
                 range_floor = held_floor, note = note,
                 # The centres of the partition this level was scored on, for
                 # get_voronoi_seeds() and voronoi_seeds_kmeans() to seed the
                 # same cells from.  NULL for a profile made before they were
                 # kept.
                 seeds = .profile_seeds(profile, best)),
            class = "resolution_selection")
  .selection_close(sel, profile, est_value, tol)
}


#' The estimate a profile names, by value
#'
#' @param profile A \code{resolution_profile}, or a subset of one.
#' @return \code{"mean"} or \code{"pooled"}; \code{NA} for a profile built
#'   without an estimate, for a column subset, which has lost the attribute,
#'   and for an attribute that names neither.
#' @keywords internal
#' @noRd
.profile_estimate <- function(profile) {
  est <- attr(profile, "estimate", exact = TRUE)
  if (is.list(est) && is.character(est$value) && length(est$value) == 1L &&
      est$value %in% c("mean", "pooled"))
    as.character(unclass(est$value)) else NA_character_
}


# Whether a profile's estimate is NA at every level because the response's
# values lie beyond what the engine's arithmetic holds (.pool_out_of_range()).
# It is the one case in which the estimate has two rows or more, a column
# that is not constant, and no error of one mean.
.estimate_beyond_range <- function(est)
  is.list(est) && isFALSE(est$constant) && isTRUE(est$n >= 2L) &&
    !is.finite(as.numeric(est$loo_one_cell %||% NA_real_)[1L])


# What a profile's two tests of a constant found, where the test for `cp`
# (`one`, the "one_cell" attribute) finds the response constant: "constant"
# when the estimate's test agrees or there is no estimate of two rows or
# more to ask; "beyond" when the estimate's values lie beyond the engine's
# arithmetic (.estimate_beyond_range()); "rows" when the estimate's test
# finds spread on the rows it reads (every row of the layer with a value,
# where the test for `cp` reads the subsample's), so that `loo` is scored.
# NA when the test for `cp` does not find it constant.
.cp_constant_case <- function(one, est) {
  if (!(is.list(one) && isTRUE(one$constant))) return(NA_character_)
  if (.estimate_beyond_range(est)) "beyond"
  else if (is.list(est) && isFALSE(est$constant) && isTRUE(est$n >= 2L)) "rows"
  else "constant"
}


#' Whether `loo` is read where no criterion is named
#'
#' \code{summary()} and \code{plot()} of a profile take \code{loo} into
#' their default set where it is the leave-one-out error
#' \code{resolution_profile()} wrote: the profile names an estimate, or the
#' object is a column subset that kept \code{loo} and none of \code{cp},
#' \code{reliability} and \code{elbow}.  A column called \code{loo} that a
#' caller added to a profile built without an estimate is read only when
#' \code{criteria} names it, so the table and the plot of such a profile are
#' the ones they were before the column had a meaning here.
#'
#' @param profile A \code{resolution_profile}, or a subset of one.
#' @return \code{TRUE} or \code{FALSE}.
#' @keywords internal
#' @noRd
.loo_by_default <- function(profile)
  "loo" %in% names(profile) &&
    (is.list(attr(profile, "estimate", exact = TRUE)) ||
       !any(c("cp", "reliability", "elbow") %in% names(profile)))


# The names select_resolution() gives the notes it writes about something
# other than whether the count is identified: the size that set the count, a
# size the profile held, an optimum at the finest level of a pooled profile,
# the estimate `cp` scores, and a ladder of one size.  The note that says why
# a count is not identified is named `structure` under "size" and "loo" and
# has no name under the criteria that wrote one before.  The warning raised
# when the count becomes cells pastes every note but these five.
.NOTES_NOT_STRUCTURE <- c("size", "held", "finest", "estimate", "ladder")


#' What a selection carries beyond the criterion's own answer
#'
#' On the path that names an estimate (the profile carries one, or the
#' criterion is \code{"loo"} or \code{"size"}) the selection gains what the
#' profile scored at the chosen level and the record of how the count was
#' set, and its seeds carry that record.  The kind that built the profile's
#' cells, when the profile records one, is the last element either way.  A
#' selection from a profile without an estimate by \code{"cp"} gains the
#' record alone, since \eqn{C_p} scores plain means; one by
#' \code{"reliability"}, \code{"elbow"} or \code{"moran_z"} gains nothing
#' but that kind.
#'
#' @param sel The selection, with the elements every criterion returns.
#' @param profile The \code{resolution_profile} it was read off.
#' @param est_value The profile's estimate, \code{"mean"} or
#'   \code{"pooled"}; \code{NA} for a profile that names none.
#' @param tol The tolerance of the call.
#' @param asked The size asked for; \code{NA} unless the criterion is
#'   \code{"size"}.
#' @return The selection.
#' @keywords internal
#' @noRd
.selection_close <- function(sel, profile, est_value, tol, asked = NA_real_) {
  if (!is.na(est_value) || sel$criterion %in% c("loo", "size")) {
    best <- sel$best
    n    <- .count_rule_rows(attr(profile, "bounds", exact = TRUE))
    est  <- attr(profile, "estimate", exact = TRUE)
    sel$estimate           <- est_value
    # Rows per cell at the count chosen: the rows a size divides over the
    # centres asked for.  `scored_per_cell` is another number: the rows the
    # leave-one-out error read, over the cells that hold one.
    sel$obs_per_cell       <- if (is.na(n)) NA_real_ else n / best
    sel$obs_per_cell_asked <- as.numeric(asked)
    sel$scored_per_cell    <- .profile_at(profile, best, "scored_per_cell")
    sel$loo                <- .profile_at(profile, best, "loo")
    sel$loo_one_cell       <- if (!is.na(est_value) && "loo" %in% names(profile))
      as.numeric(est$loo_one_cell %||% NA_real_)[1L] else NA_real_
    sel$share_alone        <- .profile_at(profile, best, "share_alone")
    sel$own_weight         <- .profile_at(profile, best, "own_weight")
    # Whether the cells at this count beat one mean for the profile's
    # estimate.  "size" and "loo" asked that themselves; under another
    # criterion it is asked here of the one level chosen.
    scored_structured <- if (sel$criterion %in% c("loo", "size")) sel$structured
                         else .estimate_structure(profile, best, tol, n_searched = 1L)$structured
    rec <- .count_rule_new(profile, rule = sel$criterion, cells = best,
                           obs_per_cell_asked = asked, structured = scored_structured,
                           scored_cells = NA)
    sel$count_rule <- rec
    # Assigned only to seeds there are: `sel$seeds <- NULL` would drop the
    # element a selection without seeds keeps.
    if (inherits(sel$seeds, "sf")) sel$seeds <- .count_rule_on_seeds(sel$seeds, rec)
  } else if (identical(sel$criterion, "cp")) {
    # Cp scores plain means, so a count it chose on a profile without an
    # estimate carries a record too: summarize_by_cell() then warns when it
    # pools on it.  Such a profile scored no estimate, so the record has no
    # `scored` list, and the selection gains nothing else.
    rec <- .count_rule_new(profile, rule = "cp", cells = sel$best, scored_cells = NA)
    sel$count_rule <- rec
    if (inherits(sel$seeds, "sf")) sel$seeds <- .count_rule_on_seeds(sel$seeds, rec)
  }
  # The kind that built the profile's cells, when it is not the present one
  # (see resolution_profile()): the selection names it, and its seeds carry
  # it on.
  part <- attr(profile, "partition", exact = TRUE)
  if (is.list(part) && !is.null(part$kind))
    sel$partition <- part[.partition_fields()]
  sel
}


#' Put a selection's record on its seeds
#'
#' The seeds of a selection are the centres the profile scored at the
#' count, and the record says so (\code{scored_cells = TRUE}).  Centres the
#' selection refitted to every point (\code{attr(, "refit")}, see
#' \code{.refit_level()}) are other cells built from the count, and the
#' record says that (\code{FALSE}): the numbers it keeps describe the cells
#' the profile scored, so \code{summarize_by_cell()} does not check the
#' refitted cells against them.
#'
#' @param seeds The selection's seeds, an sf layer.
#' @param rec The record.
#' @return \code{seeds}, with \code{attr(, "count_rule")} set.
#' @keywords internal
#' @noRd
.count_rule_on_seeds <- function(seeds, rec) {
  rec$scored_cells <- is.null(attr(seeds, "refit", exact = TRUE))
  attr(seeds, "count_rule") <- rec
  seeds
}


#' The count a size gives, read off a profile
#'
#' \code{select_resolution(criterion = "size")}.  The count is
#' \code{.count_at(n, obs_per_cell)}, with \code{n} the rows the size
#' divides, and the level returned is the first of three that applies: the
#' level the profile built for that size; the count itself, when the profile
#' has a partition at it; the built level nearest to the count on the log
#' scale, with a warning.  No optimum is searched for, so no bound can
#' choose the count and the edge flags are \code{NA}.
#'
#' A size does not ask whether the response has structure the cells can
#' use, so that is asked separately, of the profile's estimate at the level
#' returned: \code{.estimate_structure()} with one level searched.
#'
#' @param profile A \code{resolution_profile}.
#' @param obs_per_cell The size asked for, or \code{NULL} for the profile's
#'   own size when it was built at exactly one, and
#'   \code{.OBS_PER_CELL_DEFAULT} otherwise.
#' @param tol The margin of the structure test.
#' @param est_value The profile's estimate, or \code{NA}.
#' @return A \code{resolution_selection}.
#' @keywords internal
#' @noRd
.select_size <- function(profile, obs_per_cell, tol, est_value) {
  bounds <- attr(profile, "bounds", exact = TRUE)
  n <- .count_rule_rows(bounds)
  if (is.na(n))
    stop(paste0("select_resolution(): criterion = \"size\" needs the number of rows the ",
                "size divides, which a profile keeps in attr(, \"bounds\"); this object ",
                "has none (it is a column subset of a resolution profile). Pass the ",
                "profile resolution_profile() returned."), call. = FALSE)
  if (!"levels" %in% names(profile))
    stop(paste0("select_resolution(): `profile` has no `levels` column; it is a column ",
                "subset of a resolution profile. Pass the profile resolution_profile() ",
                "returned."), call. = FALSE)
  sizes <- bounds$obs_per_cell
  size  <- if (!is.null(obs_per_cell)) as.numeric(obs_per_cell)
           else if (length(sizes) == 1L) as.numeric(sizes)
           else .OBS_PER_CELL_DEFAULT
  k_star <- .count_at(n, size)
  lv <- profile$levels
  # The levels at which a partition was built.
  built <- if ("wss" %in% names(profile)) is.finite(suppressWarnings(as.numeric(profile$wss)))
           else rep(TRUE, length(lv))
  if (!any(built))
    stop(paste0("select_resolution(): no level of `profile` has a partition (`wss` is NA ",
                "at every level), so no level can stand for a size."), call. = FALSE)
  # (i) The level the profile built for this size.  It is the count the size
  # gives unless the profile held the size to the most cells k-means can
  # place; the profile said so when it was built, so nothing is raised here.
  at <- match(size, as.numeric(sizes))
  own <- if (!is.na(at) && length(bounds$size_levels) == length(sizes))
    as.integer(bounds$size_levels[[at]]) else NA_integer_
  held <- FALSE
  if (!is.na(own) && own %in% lv[built]) {
    best <- own
    held <- best != k_star
  } else if (k_star %in% lv[built]) {
    # (ii) The count itself is a level.
    best <- k_star
  } else {
    # (iii) The built level nearest to the count on the log scale; of two as
    # near, the one with fewer cells.  Ratios, not differences of logarithms:
    # 2 and 8 are as near to 4 as each other, and their logarithms differ
    # from log(4) by amounts that need not round alike.
    cand <- sort(unique(lv[built]))
    best <- cand[which.min(pmax(cand, k_star) / pmin(cand, k_star))]
    # The most cells k-means can place on the layer: its distinct locations
    # where some repeat, one short of the points where none does.  A profile
    # fitted to every point counted the locations; one fitted to a subsample
    # counted the subsample's, and one short of the points is then still a
    # bound.  A count above it is one no profile scores, and the advice to
    # build one at that size is left out.
    one <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
    repeats <- one(bounds$n) && one(bounds$n_distinct) && one(bounds$n_sample) &&
      bounds$n_sample >= bounds$n && bounds$n_distinct < bounds$n
    cap <- if (!one(bounds$n)) NA_integer_
           else if (repeats) as.integer(bounds$n_distinct)
           else as.integer(bounds$n) - 1L
    .warn_classed("spatialkit_size_not_reached",
                  paste0("select_resolution(): obs_per_cell = %s asks for %d cells, which ",
                         "is not a level of this profile; the nearest level, %d cells (%s), ",
                         "is used. %s"),
                  format(size), k_star, as.integer(best), .per_cell_text(n / best),
                  if (!is.na(cap) && k_star > cap)
                    sprintf(paste0("That count is more than k-means can place on %s (%d ",
                                   "cells), so no profile scores it."),
                            if (repeats)
                              sprintf("the layer's %d distinct locations",
                                      as.integer(bounds$n_distinct))
                            else sprintf("%d points", as.integer(bounds$n)), cap)
                  else sprintf("Build the profile with obs_per_cell = %s to score that count.",
                               format(size)),
                  data = list(obs_per_cell = size, wanted = k_star, used = as.integer(best),
                              reason = "not a level"))
  }
  best <- as.integer(best)
  # The default size is called that whoever named it; any other size is one
  # the caller gave, here or to the profile.
  note <- c(size = sprintf("the count is set by obs_per_cell = %s, %s; no criterion chose it.",
                           format(size),
                           if (.size_is_default(size)) "the default"
                           else "the caller's choice"))
  if (held)
    note <- c(note, held = sprintf(
      paste0("the profile holds this size to %d cells, the most k-means can place on ",
             "this layer; obs_per_cell = %s asks for %d."), best, format(size), k_star))
  # Whether cells of this size beat one mean for the whole layer.  The count
  # stands either way: a size set it and no criterion.  The two errors are
  # written in one notation (.one_notation()), as on the print's loo line.
  st <- .estimate_structure(profile, best, tol, n_searched = 1L)
  if (isFALSE(st$structured)) {
    nums <- .one_notation(c(st$loo, st$one_cell))
    note <- c(note, structure = paste0(
      if (isFALSE(st$beats))
        sprintf(paste0("at %d cells the leave-one-out error of the %s (%s) is not below ",
                       "that of one mean for the whole layer (%s) by more than %s%%"),
                best, if (identical(est_value, "pooled")) "pooled value" else "plain mean",
                nums[1L], nums[2L], format(100 * tol))
      else
        sprintf(paste0("the cell means at %d cells differ from one mean for the whole ",
                       "layer by no more than chance allows (F test, p = %s)"),
                best, format(signif(st$structure_p, 2))),
      ": the response shows no spatial structure that cells of this size can use."))
  }
  sel <- structure(list(best = best, flat = best,
                 criterion = "size", value = n / best,
                 at_ceiling = NA, at_floor = NA, edge = NA_character_,
                 n_levels = length(lv),
                 values = stats::setNames(n / lv, lv),
                 structured = st$structured, one_cell = st$one_cell,
                 structure_p = st$structure_p,
                 range_floor = NA_integer_, note = note,
                 seeds = .profile_seeds(profile, best)),
            class = "resolution_selection")
  .selection_close(sel, profile, est_value, tol, asked = size)
}


#' The scored partition's centres at one level, as an sf POINT layer
#'
#' On a profile whose centres were fitted to a subsample, and which kept
#' every point's coordinates for it (\code{attr(, "refit_rows")}), the
#' centres are first refitted to every point (\code{.refit_level()}) and
#' carry what that did as \code{attr(, "refit")}.
#'
#' @param profile A \code{resolution_profile}.
#' @param L The level (cell count).
#' @return An sf POINT layer of \code{L} centres in the CRS the profile was
#'   computed in, or \code{NULL} when the profile does not carry them.
#' @keywords internal
#' @noRd
.profile_seeds <- function(profile, L) {
  cen <- attr(profile, "centres", exact = TRUE)
  xy  <- if (is.list(cen)) cen[[as.character(L)]] else NULL
  if (!is.matrix(xy) || nrow(xy) < 1L || ncol(xy) < 2L) return(NULL)
  refit <- if (isTRUE(.refit_state$off)) NULL else .refit_level(profile, xy)
  if (!is.null(refit)) xy <- refit$centers
  crs <- attr(profile, "centres_crs", exact = TRUE)
  s <- sf::st_as_sf(data.frame(seed_id = seq_len(nrow(xy)), x = xy[, 1L], y = xy[, 2L]),
                    coords = c("x", "y"),
                    crs = if (inherits(crs, "crs")) crs else sf::NA_crs_)
  attr(s, "nstart") <- attr(profile, "nstart", exact = TRUE)
  # The ground the centres stand for: the hull of the points profiled.  A
  # select_resolution() result holds these centres and not the profile, so
  # without it a selection given to get_voronoi_seeds() with neither points
  # nor a boundary had no cover to hand on.
  attr(s, "cover")  <- attr(profile, "hull", exact = TRUE)
  # The kind that built the cells these centres seed, when the profile
  # records one.
  part <- attr(profile, "partition", exact = TRUE)
  if (is.list(part) && !is.null(part$kind))
    attr(s, "partition") <- part[.partition_fields()]
  if (!is.null(refit)) attr(s, "refit") <- refit$record
  s
}


# summary() and plot() of a profile read every criterion through
# select_resolution() and use no seeds, so they ask it not to refit
# (.without_refit()): on a large layer a refit is the costliest step of a
# selection.
.refit_state <- new.env(parent = emptyenv())
.refit_state$off <- FALSE

#' Evaluate an expression in which select_resolution() refits nothing
#'
#' @param expr The expression.
#' @return Its value.  The seeds of a selection made inside are the centres
#'   the profile scored, as they were before any refit.
#' @keywords internal
#' @noRd
.without_refit <- function(expr) {
  old <- .refit_state$off
  .refit_state$off <- TRUE
  on.exit(.refit_state$off <- old, add = TRUE)
  force(expr)
}


#' Refit a level of a profile fitted to a subsample to every point
#'
#' The centres a profile fits to a subsample of \code{sample_n} points are
#' far from the centres a fit to every point gives: at a few subsample rows
#' per cell every point of the layer, given to its nearest centre, sits in
#' cells whose within-cell sum of squares a few more steps on every point
#' lowers a long way.  A profile without an estimate reads every column off
#' the subsample, and keeps every point's coordinates for this
#' (\code{attr(, "refit_rows")}); one with an estimate scored it on every
#' row in the cells of the centres as fitted, keeps none, and is not
#' refitted.  The level chosen is refitted to every point by the
#' kind's own iteration, from the centres scored: \code{stats::kmeans()}
#' (Hartigan and Wong, in the frame of \code{.kmeans_frame()}, centres
#' included) for the kind \code{"kmeans"}, Lloyd's iteration on
#' the density weights of every point for the kind \code{"density"}, with
#' the profile's iteration limit.  No start is drawn, so no random number
#' is used, and the count is the level's.  Where Hartigan and Wong's
#' algorithm refuses the centres (two centres in one place, or within one
#' rounding step of that frame, or a centre with no point of the layer
#' nearest it), Lloyd's iteration with every
#' weight one is run in its place, with a log line.
#'
#' The work is bounded as a profile bounds its fits: the points times the
#' centres (times the iteration limit for the density kind without
#' \pkg{FNN}) may not pass \code{getOption("spatialkit.fit_work_max")}, and
#' without \pkg{FNN} the square of the distinct locations may not pass
#' \code{getOption("spatialkit.exact_pairs_max")} for the density weights.
#' Above either the centres are handed on as scored, with a logged warning.
#'
#' @param profile A \code{resolution_profile}.
#' @param centres The level's scored centres, a two-column matrix.
#' @return \code{NULL} when the profile was not fitted to a subsample, keeps
#'   no coordinates of its points (a profile with an estimate, or one built
#'   before the refit, which a log line names), or the refit is not run;
#'   otherwise a list
#'   with \code{centers}, the refitted centres, and \code{record}, which
#'   the seeds carry as \code{attr(, "refit")}: \code{rows} (the points
#'   refitted to), \code{subsample} (the points the profile fitted to),
#'   \code{kind}, \code{iter}, \code{iter_max}, \code{converged},
#'   \code{wss_scored} (the within-cell sum of squares of every point in the
#'   cells of the scored centres, each cell about its own mean) and
#'   \code{wss} (the same of the refitted cells).
#' @keywords internal
#' @noRd
.refit_level <- function(profile, centres) {
  rows <- attr(profile, "refit_rows", exact = TRUE)
  b    <- attr(profile, "bounds", exact = TRUE)
  if (!is.list(rows) || !is.matrix(rows$xy) || !is.list(b)) {
    # A profile without an estimate fitted to a subsample that keeps no
    # coordinates was built before the refit: its centres are handed on as
    # they were then, and the log says why.
    one <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
    if (is.list(b) && one(b$n_sample) && one(b$n) && b$n_sample < b$n &&
        is.null(attr(profile, "estimate", exact = TRUE)))
      .log_info(paste0("select_resolution(): this profile was fitted to a subsample of %d ",
                       "of %d points and keeps no coordinates of its points (attr(, ",
                       "\"refit_rows\"), which a profile built by this version of spatialkit ",
                       "carries), so the seeds are the centres fitted to the subsample, not ",
                       "refitted to every point."),
                as.integer(b$n_sample), as.integer(b$n))
    return(NULL)
  }
  xy <- rows$xy
  n  <- nrow(xy)
  if (!(is.numeric(b$n_sample) && length(b$n_sample) == 1L && b$n_sample < n)) return(NULL)
  centres <- unname(centres[, 1:2, drop = FALSE])
  L <- nrow(centres)
  if (L < 2L || L > n) return(NULL)
  part <- .partition_record(profile)
  density <- identical(part$kind, "density")
  iter_max <- rows$iter_max %||% 50L
  use_fnn <- .has_backend("FNN")
  # The bounds of the profile's own fits (see .fit_guard()).
  work <- as.numeric(n) * L * (if (density && !use_fnn) iter_max else 1)
  n_u  <- if (density && !use_fnn && part$density_power > 0)
    sum(!duplicated(complex(real = xy[, 1L], imaginary = xy[, 2L]))) else 0
  if (work > .fit_work_max() || as.numeric(n_u)^2 > .exact_pairs_max()) {
    .log_warn(paste0("select_resolution(): refitting %d cells to the %d points would pass a ",
                     "limit of the work a fit may do (options(spatialkit.fit_work_max = ), ",
                     "spatialkit.exact_pairs_max), so the seeds are the centres fitted to ",
                     "the subsample of %d."), L, n, as.integer(b$n_sample))
    return(NULL)
  }
  # Every point in the cells of the scored centres, each cell about its own
  # mean: what the refit is measured against.
  wss_of <- function(a) {
    m  <- rowsum(xy, a, reorder = TRUE) / as.numeric(tabulate(a)[sort(unique(a))])
    mu <- m[match(a, as.integer(rownames(m))), , drop = FALSE]
    sum((xy - mu)^2)
  }
  a0 <- .nearest_centre(xy[, 1L], xy[, 2L], centres[, 1L], centres[, 2L], use_fnn)
  fit <- NULL
  if (!density) {
    # In the frame of .kmeans_frame(), centres included, as the profile's own
    # fits; the centres and the sum come back in the layer's coordinates.
    fr <- .kmeans_frame(xy)
    km <- tryCatch(.kmeans_back(suppressWarnings(stats::kmeans(fr$z, centers = fr$to(centres),
                                                               iter.max = iter_max)), xy),
                   error = function(e) NULL)
    if (!is.null(km))
      fit <- list(centers = unname(km$centers[, 1:2, drop = FALSE]), wss = km$tot.withinss,
                  iter = min(as.integer(km$iter), as.integer(iter_max)),
                  converged = is.null(km$ifault) || identical(as.integer(km$ifault), 0L))
  }
  if (is.null(fit)) {
    if (!density)
      .log_info(paste0("select_resolution(): Hartigan and Wong's algorithm refuses the %d ",
                       "centres scored as a start, so they are refitted to the %d points by ",
                       "Lloyd's iteration in its place."), L, n)
    dk <- .density_kmeans(xy, L, power = if (density) part$density_power else 0,
                          k_nn = if (density) part$density_k else 8L,
                          iter.max = iter_max, use_fnn = use_fnn, centers = centres)
    if (!is.null(dk))
      fit <- list(centers = unname(dk$centers), wss = dk$wss, iter = as.integer(dk$iter),
                  converged = isTRUE(dk$converged))
  }
  if (is.null(fit) || !all(is.finite(fit$centers))) {
    .log_warn(paste0("select_resolution(): the refit of %d cells to the %d points failed; the ",
                     "seeds are the centres fitted to the subsample of %d."),
              L, n, as.integer(b$n_sample))
    return(NULL)
  }
  list(centers = fit$centers,
       record = list(rows = as.integer(n), subsample = as.integer(b$n_sample),
                     kind = if (density) "density" else "kmeans",
                     iter = fit$iter, iter_max = as.integer(iter_max),
                     converged = fit$converged, wss_scored = wss_of(a0), wss = fit$wss))
}

# Which bound an optimum at the end of the scored levels is sitting on.  NA
# when it is interior.  The wording is shared by the print methods, the
# profile plot's caption and the tessellation builders' provenance note.
.ladder_edge <- function(best, scored, ladder, bounds, held_floor = NA_integer_) {
  if (best == max(scored) && best == min(scored) &&
      (!is.finite(held_floor) || length(unique(ladder)) < 2L))
    return("the only level scored")
  # The first level at or above the range floor, for a criterion read from
  # the floor up (reliability): the floor is the bound there, whether or not
  # the ladder has a rung exactly on it.
  if (is.finite(held_floor) && best == min(scored))
    return(if (best == held_floor) "the range floor (area / range^2)"
           else "the first level at or above the range floor (area / range^2)")
  # A ladder `obs_per_cell` set ends where the sizes asked for end: no
  # ceiling of support and no range floor bounds it.  One case apart: a
  # finest size the profile held to the most cells k-means can place.  That
  # level is the layer's bound and not the caller's, and it keeps the label
  # of the support ceiling.
  size_ladder <- is.list(bounds) && !is.null(bounds$obs_per_cell)
  size_held <- size_ladder && identical(bounds$ceiling_from, "distinct locations")
  if (best == max(scored)) {
    if (max(scored) < max(ladder))
      return("the last level the criterion is computable at")
    if (size_ladder && !size_held) return("the finest size offered (obs_per_cell)")
    # Where min_cell_n and the distinct locations set the same ceiling
    # (`ceiling_from` names min_cell_n then), the label names the locations:
    # neither `levels` past the ceiling nor a lower min_cell_n moves a bound
    # the locations set, and the hint of the min_cell_n label offered both
    # (45 rows on 5 stations at min_cell_n = 9).
    at_cap <- is.list(bounds) &&
      startsWith(as.character(bounds$ceiling_from %||% ""), "min_cell_n") &&
      isTRUE(bounds$ceiling >= min(bounds$n_distinct %||% NA_integer_,
                                   (bounds$n %||% NA_integer_) - 1L))
    if (is.list(bounds) && identical(as.integer(max(ladder)), as.integer(bounds$ceiling)))
      return(if ((identical(bounds$ceiling_from, "distinct locations") || at_cap) &&
                 isTRUE(bounds$ceiling < (bounds$n_distinct %||% NA_integer_)))
               "the support ceiling (one short of the points, the most k-means can fit)"
             else if (identical(bounds$ceiling_from, "distinct locations") || at_cap)
               "the support ceiling (as many cells as the distinct locations allow)"
             else if (identical(bounds$ceiling_from, "sample_n") &&
                      isTRUE((bounds$n_scored %||% NA_integer_) < (bounds$n_sample %||% NA_integer_)))
               "the subsample's ceiling (two scored subsample rows per cell; raise sample_n)"
             else if (identical(bounds$ceiling_from, "sample_n"))
               "the subsample's ceiling (two subsample points per cell; raise sample_n)"
             else if (identical(bounds$ceiling_from, "min_cell_n (rows with a response)"))
               (if (isTRUE(bounds$predictors))
                  "the support ceiling (rows with a response and every predictor / min_cell_n)"
                else "the support ceiling (rows with a response / min_cell_n)")
             else "the support ceiling (n / min_cell_n)")
    return("the last level of the ladder")
  }
  if (best == min(scored)) {
    if (min(scored) > min(ladder))
      return("the first level the criterion is computable at")
    if (size_ladder) return("the coarsest size offered (obs_per_cell)")
    if (is.list(bounds) && isTRUE(bounds$supported) && is.finite(bounds$range %||% NA) &&
        !isFALSE(bounds$range_floor) &&
        identical(as.integer(min(ladder)), as.integer(bounds$floor)))
      return("the range floor (area / range^2)")
    return("the first level of the ladder")
  }
  NA_character_
}


#' The numbers of one printed line, in one notation
#'
#' \code{format(signif(x, digits))} writes each number in the notation that
#' is shorter for it, so two numbers of one line could come out as
#' "90200000" and "1.09e+08".  When some of the finite numbers come out in
#' scientific notation and some do not, all are written in it with up to
#' \code{digits} significant digits and no trailing zeros, as
#' \code{format(signif(x, digits))} writes such a number ("1.1e+08");
#' otherwise each is written as \code{format(signif(x, digits))} writes it,
#' so a line whose numbers already share a notation prints as it did.
#'
#' @param x A numeric vector: the numbers of one line.
#' @param digits Significant digits.
#' @return A character vector of the length of \code{x}.
#' @keywords internal
#' @noRd
.one_notation <- function(x, digits = 3L) {
  x <- as.numeric(x)
  each <- vapply(x, function(v) format(signif(v, digits)), character(1))
  sci <- grepl("e", each, fixed = TRUE)
  fin <- is.finite(x)
  if (!any(sci) || all(sci[fin])) return(each)
  vapply(x, function(v)
    if (is.finite(v)) format(signif(v, digits), scientific = TRUE)
    else format(v), character(1))
}


# What to do about an optimum on a bound, by the bound.  Shared by the print
# method and by the warning the functions that take the count raise.  At the
# support ceiling, levels the caller names past it are scored as given and
# leave the levels below it as they are; a lower min_cell_n raises the
# ceiling too, but builds another ladder.
.edge_hint <- function(edge) {
  if (is.null(edge) || is.na(edge)) return("")
  if (grepl("min_cell_n", edge, fixed = TRUE))
    paste0(" Pass `levels` that run past this count to see whether the criterion keeps ",
           "going; a lower min_cell_n raises the ceiling too, but moves every level below it.")
  else if (grepl("raise sample_n", edge, fixed = TRUE))
    " Raise sample_n to see whether the criterion keeps going."
  else if (grepl("range floor", edge, fixed = TRUE))
    " Fewer cells would be wider than the range and average over more than one patch of the field."
  else if (grepl("only level", edge, fixed = TRUE))
    " One level leaves nothing to compare it with."
  else if (grepl("(obs_per_cell)", edge, fixed = TRUE))
    " `obs_per_cell` sets the sizes offered; how small a cell may be is the caller's choice."
  else ""
}


#' @export
print.resolution_selection <- function(x, ...) {
  cat(sprintf("Resolution by %s: %d cells\n", x$criterion, x$best))
  by_size <- identical(x$criterion, "size")
  rec <- if (inherits(x$count_rule, "spatialkit_count_rule")) x$count_rule else NULL
  # A size has no flat region: its line gives the size asked for and the
  # rows per cell the count leaves.
  if (by_size) {
    # The default size is called that whoever named it, as the selection's
    # note and the count record's print call it; any other size is one the
    # caller asked for (.size_source_text()).
    asked <- x$obs_per_cell_asked %||% NA_real_
    n_div <- if (is.null(rec)) NA_integer_ else rec$n
    cat(sprintf("  size        : %s%s (obs_per_cell); %s rows / %d cells = %.2f\n",
                paste(format(asked), if (isTRUE(asked == 1)) "row per cell" else "rows per cell"),
                .size_source_text(asked),
                format(n_div), x$best, x$value))
  } else {
    cat(sprintf("  flat region : %s (%d of %d level%s)\n",
                .band_label(x$flat, .scored_levels(x$values)),
                length(x$flat), x$n_levels, if (isTRUE(x$n_levels == 1L)) "" else "s"))
  }
  # The kind that built the cells, when the profile recorded one; a selection
  # from a k-means profile prints as it always did.
  if (is.list(x$partition) && !is.null(x$partition$kind))
    cat(sprintf("  cells       : %s\n", .partition_label(x$partition)))
  # strwrap() collapses runs of spaces, so the aligned label is put back
  # after wrapping rather than wrapped with the sentence.
  say <- function(text, label = "note", width = 62) {
    body <- strwrap(text, width = width)
    cat(paste0(c(sprintf("  %-12s: ", label), rep("                ", length(body) - 1L)), body),
        sep = "\n")
  }
  # Seeds refitted to every point, from centres the profile fitted to a
  # subsample: they are not the cells the criterion was read on.
  refit <- if (inherits(x$seeds, "sf")) attr(x$seeds, "refit", exact = TRUE) else NULL
  if (is.list(refit))
    say(do.call(sprintf, c(list(paste0(
      "refitted to all %d points from the centres scored on a subsample of %d ",
      "(within-cell sum of squares %s, against %s in the scored cells)"),
      as.integer(refit$rows), as.integer(refit$subsample)),
      as.list(.one_notation(c(refit$wss, refit$wss_scored))))),
      label = "seeds")
  # What the profile scored at this count for its estimate, under the two
  # criteria that read it.
  est <- x$estimate %||% NA_character_
  if (x$criterion %in% c("size", "loo") && length(est) == 1L && !is.na(est)) {
    cat(sprintf("  estimate    : %s\n",
                if (identical(est, "pooled"))
                  sprintf("pooled toward the %d nearest cells", .POOL_NEIGHBOURS)
                else "plain means"))
    alone <- x$share_alone %||% NA_real_
    # The rows the leave-one-out error read and the cells that hold one.  The
    # line says so where they are not every row and every cell: under the
    # split the error read one half of the rows, and a centre with no scored
    # row near it (rows without a response) is a cell the share says nothing
    # of.
    scored <- if (!is.null(rec) && is.list(rec$scored)) rec$scored else NULL
    half <- identical(scored$rows, "selection half")
    occupied <- scored$cells %||% NA_integer_
    fewer <- length(occupied) == 1L && is.finite(occupied) && occupied < x$best
    per <- x$scored_per_cell %||% NA_real_
    if (is.finite(alone)) {
      w <- x$own_weight %||% NA_real_
      say(paste0(if (half)
                   sprintf("in the selection half (%s rows%s, %.2f per cell): ",
                           format(scored$n),
                           if (fewer) sprintf(" in %d of the %d cells", occupied, x$best) else "",
                           per)
                 else if (fewer)
                   sprintf("in the %d of the %d cells that hold a scored row (%.2f per cell): ",
                           occupied, x$best, per)
                 else "",
                 sprintf("%.1f%% of the rows are alone in their cell", 100 * alone),
                 if (is.finite(w)) sprintf("; median own weight %.2f", w) else ""),
          label = "at this size", width = 76)
    }
    # Left out when the profile has neither number: a constant response, or
    # under the split a selection half with no response.
    loo <- x$loo %||% NA_real_
    one <- x$loo_one_cell %||% NA_real_
    if (isTRUE(is.finite(loo)) || isTRUE(is.finite(one))) {
      both <- .one_notation(c(loo, one))
      cat(sprintf("  loo         : %s (one cell for %s: %s)\n",
                  both[1L], if (half) "that half" else "the layer", both[2L]))
    }
  }
  edge <- x$edge %||% NA_character_
  if (!is.na(edge))
    say(sprintf("the optimum is %s; the bound is choosing, not the criterion.%s",
                edge, .edge_hint(edge)))
  # What `structured = FALSE` and a diagnostic criterion mean, in words.
  for (nt in x$note) say(nt)
  invisible(x)
}


#' Compare every criterion's pick on a resolution profile
#'
#' \code{\link{select_resolution}()} reads one criterion at a time.  This puts
#' the count criteria in one table: the level each prefers, the flat region
#' around it, and whether a ladder bound is doing the choosing rather than
#' the criterion.  The closing line gives the levels that lie in \emph{every}
#' flat region, the cell counts no criterion objects to.
#'
#' Read the table with what each criterion returns in mind (see
#' \code{\link{resolution_profile}()}): \code{reliability} is read at or
#' above the range floor and often returns it, \code{elbow} is absent unless
#' the points cluster, and
#' \code{cp}'s optimum is often the support ceiling.  \code{moran_z} is a
#' diagnostic of the cell means and not a count rule, so it is not in the
#' default set; named in \code{criteria} it gets a row, and it is left out
#' of the closing comparison.
#'
#' The criterion curves are not monotone, so a flat region can skip rungs
#' of the ladder, and the table lists the levels it accepts
#' (\code{"26, 31"}) rather than a range (\code{"26 to 31"}) that would
#' include the levels it rejected.
#'
#' The levels common to every flat region are often none.  The criteria
#' answer different questions: how well the cells represent the field
#' (\eqn{C_p}), whether the cell values are distinguishable from noise
#' (\code{reliability}), and where the within-cluster sum of squares bends
#' (\code{elbow}).  An empty set means the criteria favour different
#' counts, and the print gives the spread between the picks.
#'
#' A flat region can be wide, and the choice within it is the analyst's;
#' \code{\link{plot.resolution_profile}()} draws the curves the regions were
#' read from.
#'
#' A profile whose ladder is one size (\code{obs_per_cell} set to one
#' number, or the default profile) has one level, and the size set it.  The
#' table then has one row per criterion that is finite at that level, and
#' the line under it says
#' that the count is set by the size and that no criterion chooses among
#' levels.  The result carries the size as \code{attr(, "obs_per_cell")}.
#'
#' @param object A \code{\link{resolution_profile}()}.
#' @param criteria Character vector, any of \code{"cp"},
#'   \code{"reliability"}, \code{"elbow"}, \code{"moran_z"}, \code{"loo"}.
#'   Default: every one of \code{"cp"}, \code{"reliability"},
#'   \code{"elbow"} and \code{"loo"} that is finite at some level
#'   (\code{loo} is a column of a profile built with \code{estimate}; a
#'   column of that name on a profile built without one is read only when
#'   named here).
#'   \code{"moran_z"}, a diagnostic, is read only when named here.
#'   \code{"size"} and \code{"auto"} are not criteria of the table: a size
#'   sets the count and has no flat region to compare.
#' @param tol Passed to \code{\link{select_resolution}()} for the flat
#'   region.  Default 0.02.
#' @param ... Ignored.
#' @return A data.frame of class \code{resolution_summary}, one row per
#'   criterion in the order given, with columns \code{criterion},
#'   \code{best}, \code{flat_min}, \code{flat_max}, \code{n_flat},
#'   \code{value} (the optimum itself, on that criterion's own scale and so
#'   not comparable across rows, which is why the print method leaves it out),
#'   \code{at_floor}, \code{at_ceiling}, \code{edge} (which bound an
#'   edge optimum sits on, as \code{\link{select_resolution}()} reports it;
#'   \code{NA} when interior) and \code{structured} (as
#'   \code{select_resolution()} reports it: \code{FALSE} for a \code{cp}
#'   that one cell matches, and where the cells beat one cell but the F test
#'   does not tell their means from one mean or, for \code{cp}, the
#'   profile's variogram found no spatial structure).  Attributes:
#'   \code{bands} (a named list holding each
#'   criterion's flat region in full, since \code{flat_min} and
#'   \code{flat_max} are only its ends and the region can have holes in it),
#'   \code{common} (the levels in every flat region of the count criteria,
#'   \code{moran_z} left out; an integer vector that is
#'   empty when the regions do not overlap), \code{scored} (the levels each
#'   criterion returned a finite value at, which is what decides whether a gap
#'   in a flat region is a rejection or a level nothing was computed at),
#'   \code{ladder} (every level on the profile), \code{n_levels}, \code{tol}
#'   and \code{variable} (what the criteria were scored on), and, only when
#'   some row has \code{structured} \code{FALSE} although its cells beat one
#'   cell by more than \code{tol}, \code{not_identified} (a character vector
#'   named by criterion that says why: the F test, or for \code{cp} the
#'   profile's variogram).  The print method recomputes the closing
#'   comparison from \code{bands}, so a row subset of the result prints its
#'   own comparison.
#' @family resolution
#' @seealso \code{\link{select_resolution}()} for one criterion, with the
#'   per-level values attached; \code{\link{plot.resolution_profile}()} for
#'   the curves behind these flat regions.
#' @examplesIf requireNamespace("gstat", quietly = TRUE) && (!nzchar(Sys.getenv("OMP_THREAD_LIMIT")) || requireNamespace("RhpcBLASctl", quietly = TRUE))
#' \dontshow{
#' # Some OpenMP builds of BLAS hang when OMP_THREAD_LIMIT is below the number of
#' # threads they ask for, as on two of CRAN's machines. One thread avoids it.
#' if (!interactive() && requireNamespace("RhpcBLASctl", quietly = TRUE))
#'   RhpcBLASctl::omp_set_num_threads(1L)
#' }
#' library(sf)
#' # An exponential field with range parameter 200 (true effective range
#' # 600 m) on a 1 km square, with a nugget of 0.6 on a unit sill.
#' set.seed(4)
#' n <- 400
#' xy <- data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000))
#' D  <- as.matrix(dist(xy))
#' xy$z <- as.numeric(t(chol(exp(-D / 200) + diag(0.6, n))) %*% rnorm(n))
#' pts <- st_as_sf(xy, coords = c("x", "y"), crs = 32632)
#' prof <- resolution_profile(pts, response_var = "z", n_levels = 12,
#'                            estimate = NULL)
#'
#' s <- summary(prof)
#' s
#' attr(s, "common")   # the levels every flat region accepts, if any
#' attr(s, "bands")    # each criterion's flat region in full
#' @export
summary.resolution_profile <- function(object, criteria = NULL, tol = 0.02, ...) {
  if (!inherits(object, "resolution_profile"))
    stop("summary.resolution_profile(): `object` must come from resolution_profile().",
         call. = FALSE)
  # `[` keeps the class, so a subset arrives here looking like a profile.
  if (nrow(object) == 0L || !("levels" %in% names(object)))
    stop("summary.resolution_profile(): `object` has no levels to summarise; it is an ",
         if (nrow(object) == 0L) "empty" else "incomplete",
         " subset of a resolution profile.", call. = FALSE)
  # `tol` is checked here as well as in select_resolution(), because the try()
  # below would otherwise swallow that check and report a bad tolerance as a
  # fault in the profile's data.
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol < 0)
    stop("summary.resolution_profile(): `tol` must be a single non-negative number.",
         call. = FALSE)
  # `loo` is the leave-one-out error of the estimate a profile was built for.
  # A profile without one has no such column, and a column of that name a
  # caller added to it is read only when named (.loo_by_default()), so its
  # table is unchanged.
  selectable <- c("cp", "reliability", "elbow", "moran_z", "loo")
  # moran_z is a diagnostic of the cell means, not a count rule: its smallest
  # |z| usually sits below Cp's flat region, which left the default table's
  # "in every flat region" line empty.  It is read when named, and then kept
  # out of the closing comparison.
  count_rules <- setdiff(selectable, "moran_z")
  # A ladder of one size is one level: the size set the count, and no
  # criterion has levels to choose among.
  bounds <- attr(object, "bounds", exact = TRUE)
  one_size <- if (is.list(bounds) && length(bounds$obs_per_cell) == 1L)
    as.numeric(bounds$obs_per_cell) else NULL
  # A criterion the caller named is reported on by select_resolution() itself,
  # whose message says which input it is missing.  Only the defaulted set is
  # filtered here, and then a failure is unexpected rather than informative.
  explicit <- !is.null(criteria)
  if (explicit) {
    # setdiff() coerces, so a factor used to pass the check below and then die
    # inside match.arg() with no mention of this function.
    if (!is.character(criteria))
      stop("summary.resolution_profile(): `criteria` must be a character vector; got ",
           class(criteria)[1L], ".", call. = FALSE)
    if (!length(criteria))
      stop("summary.resolution_profile(): `criteria` is empty. Name at least one of ",
           paste(selectable, collapse = ", "), ", or leave it NULL for every one ",
           "the profile can score.", call. = FALSE)
    if (anyDuplicated(criteria))
      stop("summary.resolution_profile(): `criteria` repeats ",
           paste(unique(criteria[duplicated(criteria)]), collapse = ", "),
           ". A criterion counted twice agrees with itself, which would make the ",
           "closing comparison meaningless.", call. = FALSE)
  } else {
    read <- if (.loo_by_default(object)) count_rules else setdiff(count_rules, "loo")
    criteria <- read[vapply(read, function(cn)
      cn %in% names(object) &&
        any(is.finite(suppressWarnings(as.numeric(object[[cn]])))), logical(1))]
  }
  bad <- setdiff(criteria, selectable)
  # What select_resolution(criterion = "auto") reads this profile by.
  est_value <- .profile_estimate(object)
  auto_is <- if (identical(est_value, "pooled")) "size"
             else if (identical(est_value, "mean")) "loo"
             else "cp"
  if (length(bad))
    stop("summary.resolution_profile(): unknown criteria: ", paste(bad, collapse = ", "),
         ". Choose from ", paste(selectable, collapse = ", "), ".",
         # "auto" names the rule that goes with the profile's estimate; said
         # with what it is on this profile.
         if ("auto" %in% bad)
           sprintf(paste0(" \"auto\" names no criterion of the table; on this profile ",
                          "select_resolution() takes it as \"%s\"."), auto_is)
         else "",
         # A size sets the count; it has no optimum and no flat region to put
         # beside the others'.
         if ("size" %in% bad || ("auto" %in% bad && auto_is == "size"))
           paste0(" A size sets the count and has no flat region to compare; ",
                  "select_resolution(criterion = \"size\") reads it.")
         else "",
         call. = FALSE)
  if (!length(criteria)) {
    # Two different faults reach here, and the wrong message sends the caller
    # off to fix the data when the object is what is wrong.
    if (!any(setdiff(selectable, "loo") %in% names(object)))
      stop("summary.resolution_profile(): `object` carries none of the ",
           "criterion columns (", paste(setdiff(selectable, "loo"), collapse = ", "),
           "); it is a column subset of a resolution profile. Pass the ",
           "profile resolution_profile() returned.", call. = FALSE)
    # A constant response is said as such: then no criterion that reads the
    # response can be finite, and the generic sentence named neither the
    # cause nor `loo`.
    one_c <- attr(object, "one_cell", exact = TRUE)
    est_c <- attr(object, "estimate", exact = TRUE)
    constant <- (is.list(one_c) && isTRUE(one_c$constant)) ||
      (is.list(est_c) && isTRUE(est_c$constant))
    n_const <- if (is.list(one_c) && isTRUE(one_c$constant)) one_c$n else est_c$n
    # So is a selection half with no response under select_on = "split": the
    # layer has rows with one, all in the estimation half, and "cp needs a
    # response" sent the caller to look for a response that is there.
    # Read off the split's count, so with or without an estimate.
    split_none <- .split_no_response(object)
    split_pred <- isTRUE(attr(object, "bounds", exact = TRUE)$predictors)
    # And a layer whose rows have a response and none of them every
    # predictor: "cp needs a response" was false there too.
    none_complete <- .no_complete_row(object)
    # And values beyond what the estimate's arithmetic holds: `loo` is NA for
    # that, and not because the test for `cp` finds the response constant.
    beyond <- .estimate_beyond_range(est_c)
    # Where the test for `cp` finds such values constant, they are not called
    # constant: both tests are NA for the values' size.
    beyond_all <- beyond && identical(.cp_constant_case(one_c, est_c), "beyond")
    stop("summary.resolution_profile(): no count criterion is finite at any level. ",
         if (none_complete)
           sprintf(paste0("No row of the layer has a response and every predictor (%s), so ",
                          "no criterion that reads the response is finite: cp and moran_z ",
                          "are NA at every level, and reliability needs a usable variogram; ",
                          "elbow, read off the points alone, is NA when the WSS curve has ",
                          "no elbow."),
                   .no_complete_text(object))
         else if (split_none)
           sprintf(paste0("No row of the selection half has a response%s, and under ",
                          "select_on = \"split\" the response is read on that half alone, ",
                          "so no criterion that reads it is finite: %s are NA at every ",
                          "level, and reliability needs a usable variogram of that half; ",
                          "elbow, read off the points alone, is NA when the WSS curve has ",
                          "no elbow."),
                   if (split_pred) " and every predictor" else "",
                   if ("loo" %in% names(object)) "cp, loo and moran_z" else "cp and moran_z")
         else if (beyond_all)
           sprintf(paste0("The values of the response lie beyond what the arithmetic of the ",
                          "profile holds, which is values up to %s in absolute value whose ",
                          "largest distance from their median is at least %s, so no ",
                          "criterion that reads them is finite: %s are NA at every level, and ",
                          "reliability needs a usable variogram of them; elbow, read off the ",
                          "points alone, is NA when the WSS curve has no elbow. Rescaled by a ",
                          "power of ten to within that, the response is scored."),
                   .bound_text(.POOL_Y_MAX), .bound_text(.POOL_Y_MIN),
                   if ("loo" %in% names(object)) "cp, loo and moran_z" else "cp and moran_z")
         else if (constant)
           sprintf(paste0("The %s is constant over the %d scored row%s, so no criterion ",
                          "that reads it is finite: %s are NA at every level, and ",
                          "reliability needs a usable variogram of it; elbow, read off the ",
                          "points alone, is NA when the WSS curve has no elbow."),
                   if (identical(attr(object, "variable"), "residuals"))
                     "OLS residual of the response on `predictor_vars`"
                   else "response",
                   as.integer(n_const), if (identical(as.integer(n_const), 1L)) "" else "s",
                   if ("loo" %in% names(object) && !beyond) "cp, loo and moran_z"
                   else "cp and moran_z")
         else paste0("cp needs a response, reliability a usable variogram; a geometry-only ",
                     "profile carries elbow alone, ",
                     "and elbow is NA when the WSS curve has no elbow."),
         if (beyond && !beyond_all)
           sprintf(paste0(" loo is NA at every level because the values of the response lie ",
                          "beyond what the arithmetic of the estimate holds, which is values ",
                          "up to %s in absolute value whose largest distance from their ",
                          "median is at least %s."),
                   .bound_text(.POOL_Y_MAX), .bound_text(.POOL_Y_MIN))
         else "",
         if ("moran_z" %in% names(object) &&
             any(is.finite(suppressWarnings(as.numeric(object[["moran_z"]])))))
           " moran_z is finite, and is a diagnostic: name it in `criteria` to see it."
         else "",
         if (!is.null(one_size))
           sprintf(paste0(" The ladder is one size (obs_per_cell = %s); the count is set ",
                          "by the size, and select_resolution(criterion = \"size\") reads it."),
                   format(one_size))
         else if (is.list(bounds) && length(bounds$obs_per_cell))
           # Several sizes: the three criteria can all be NA for a reason the
           # sentences above do not give.
           sprintf(paste0(" The profile is on a ladder of sizes (obs_per_cell = %s)%s; ",
                          "select_resolution(criterion = \"size\") reads it."),
                   .got_text(bounds$obs_per_cell),
                   if (identical(attr(object, "cp_noise", exact = TRUE)$source, "none"))
                     paste0(", which fits no variogram unless `sac` is given, so it has no ",
                            "cp and no reliability")
                   else "")
         else "",
         call. = FALSE)
  }

  sels <- if (explicit)
    # Naming moran_z in `criteria` is the request select_resolution() asks for.
    # No seeds are read here, so no level is refitted (.without_refit()).
    .without_refit(lapply(criteria, function(cn)
      select_resolution(object, criterion = cn, tol = tol, diagnostic = TRUE)))
  else {
    got <- .without_refit(lapply(criteria, function(cn)
      try(select_resolution(object, criterion = cn, tol = tol), silent = TRUE)))
    ok <- !vapply(got, inherits, logical(1), "try-error")
    if (!any(ok))
      stop("summary.resolution_profile(): no criterion could be read off this profile.",
           call. = FALSE)
    got[ok]
  }

  out <- data.frame(
    criterion  = vapply(sels, function(s) s$criterion, character(1)),
    best       = vapply(sels, function(s) as.integer(s$best), integer(1)),
    flat_min   = vapply(sels, function(s) min(s$flat), integer(1)),
    flat_max   = vapply(sels, function(s) max(s$flat), integer(1)),
    n_flat     = vapply(sels, function(s) length(s$flat), integer(1)),
    value      = vapply(sels, function(s) as.numeric(s$value), numeric(1)),
    at_floor   = vapply(sels, function(s) isTRUE(s$at_floor), logical(1)),
    at_ceiling = vapply(sels, function(s) isTRUE(s$at_ceiling), logical(1)),
    edge       = vapply(sels, function(s) s$edge %||% NA_character_, character(1)),
    structured = vapply(sels, function(s) as.logical(s$structured %||% NA)[1L], logical(1)),
    stringsAsFactors = FALSE)

  # The levels no criterion objects to.  Intersecting the regions rather than
  # the picks is the point: a single level chosen by one criterion says
  # nothing about whether the others can live with it.
  cnames <- vapply(sels, function(s) s$criterion, character(1))
  bands  <- stats::setNames(lapply(sels, function(s) s$flat), cnames)
  scored <- stats::setNames(lapply(sels, function(s) .scored_levels(s$values)), cnames)
  # Over the count criteria: a diagnostic has no say in which counts they
  # agree on (its own band when it is the only row).
  common <- Reduce(intersect, bands[if (any(cnames %in% count_rules)) cnames %in% count_rules
                                    else TRUE])
  lv <- as.integer(object$levels)
  # The whole ladder, not its ends: the print method needs it to tell a band
  # with a hole in it from a solid run, and `[` on the result keeps it, so a
  # subset can still be read honestly.
  out <- structure(out, class = c("resolution_summary", "data.frame"),
            common = sort(unique(as.integer(common))), bands = bands,
            scored = scored, ladder = lv,
            n_levels = nrow(object), tol = tol, variable = attr(object, "variable"))
  # The kind that built the cells, when the profile recorded one; the summary
  # of a k-means profile is the object it always was.
  part <- attr(object, "partition", exact = TRUE)
  if (is.list(part) && !is.null(part$kind))
    attr(out, "partition") <- part[.partition_fields()]
  # The one size of the ladder, for the print method's line; absent on every
  # other ladder.
  if (!is.null(one_size)) attr(out, "obs_per_cell") <- one_size
  # Why a count is not identified where its cells do beat one cell for the
  # whole layer by more than `tol` (the rule of select_resolution()): the F
  # test does not tell the cell means from one mean, or, for cp, the
  # profile's variogram found no spatial structure.  By criterion, and only
  # when such a row exists, so the summary of any other profile is the
  # object it was; the print method says it in place of "one cell ... does
  # as well", which is untrue of these rows.
  why <- vapply(sels, function(s) {
    one <- as.numeric(s$one_cell %||% NA_real_)[1L]
    val <- as.numeric(s$value %||% NA_real_)[1L]
    if (!isFALSE(as.logical(s$structured %||% NA)[1L]) || !is.finite(one) ||
        !is.finite(val) || one <= val * (1 + tol))
      return(NA_character_)
    p <- as.numeric(s$structure_p %||% NA_real_)[1L]
    f_test <- is.finite(p) && p >= 0.05
    vgm <- identical(s$criterion, "cp") &&
      .sac_no_structure(attr(object, "sac", exact = TRUE))
    if (!f_test && !vgm) return(NA_character_)
    paste0(if (f_test)
             sprintf("the F test does not tell the cell means from one mean (p = %s)",
                     format(signif(p, 2))),
           if (f_test && vgm) ", and " else "",
           if (vgm) "the profile's variogram found no spatial structure in the response"
           else "")
  }, character(1))
  names(why) <- out$criterion
  if (any(!is.na(why))) attr(out, "not_identified") <- why[!is.na(why)]
  out
}


#' @export
print.resolution_summary <- function(x, ...) {
  need <- c("criterion", "best", "flat_min", "flat_max", "n_flat",
            "at_floor", "at_ceiling")
  # `[` keeps the class, so a column subset arrives here looking like a
  # summary.  It drops every custom attribute while keeping the columns, so
  # BOTH have to be checked: a subset that merely drops `value` keeps all of
  # the columns below and then hands min()/max() no levels, which are Inf and
  # -Inf, which "%d" refuses.  knitr prints a data frame without being asked,
  # so this path is reachable from a document.
  if (!all(need %in% names(x)) || !length(attr(x, "ladder"))) {
    cat("Resolution picks (subset; the comparison is not carried by a column subset)\n\n")
    print(as.data.frame(unclass(x)), row.names = FALSE)
    return(invisible(x))
  }
  lad <- attr(x, "ladder"); bands <- attr(x, "bands"); scored <- attr(x, "scored")
  n_lv <- attr(x, "n_levels") %||% length(lad)
  rungs_of <- function(cn) if (!is.na(cn) && !is.null(scored[[cn]])) scored[[cn]] else lad
  band_of <- function(i) {
    cn <- x$criterion[i]
    # A row index past the last row (`s[2, ]` of a one-row table) is a row of
    # NA, which seq() refuses.
    if (is.na(cn) || !is.finite(x$flat_min[i]) || !is.finite(x$flat_max[i])) return("none")
    b <- if (!is.null(bands[[cn]])) bands[[cn]] else seq(x$flat_min[i], x$flat_max[i])
    .band_label(b, rungs_of(cn))
  }
  cat(sprintf("Resolution picks: %d criteri%s over %d level%s (%s cells)\n\n",
              nrow(x), if (nrow(x) == 1L) "on" else "a",
              n_lv, if (n_lv == 1L) "" else "s",
              if (min(lad) == max(lad)) sprintf("%d", as.integer(min(lad)))
              else sprintf("%d to %d", as.integer(min(lad)), as.integer(max(lad)))))
  # The kind that built the cells, when the profile recorded one.
  part <- attr(x, "partition", exact = TRUE)
  if (is.list(part) && !is.null(part$kind))
    cat(sprintf("  cells: %s\n\n", .partition_label(part)))
  tab <- data.frame(
    criterion = x$criterion,
    best = x$best,
    `flat region` = vapply(seq_len(nrow(x)), band_of, character(1)),
    `levels in flat region` = x$n_flat,
    check.names = FALSE, stringsAsFactors = FALSE)
  print(tab, row.names = FALSE)
  # The notes go under the table rather than in a column of it: a listed band
  # such as "19 to 21, 26, 31 to 33" is wide, and a fifth column of sentences
  # pushed the whole thing past eighty characters and wrapped it.
  # One line per distinct bound, naming the criteria sitting on it.  `edge`
  # is absent from an object built before it existed; the flags still say
  # that a bound chose, just not which.
  edge <- if ("edge" %in% names(x)) x$edge
          else ifelse(x$at_ceiling, "the last level of the ladder",
                      ifelse(x$at_floor, "the first level of the ladder", NA_character_))
  on_edge <- !is.na(edge)
  # One blank line between the table and the first note, whichever it is.
  gap <- FALSE
  open_notes <- function() if (!gap) { cat("\n"); gap <<- TRUE }
  # A ladder of one size has one level, and it is the size that set it: said
  # in place of "the optimum is the only level scored".
  one_size <- attr(x, "obs_per_cell", exact = TRUE)
  if (is.numeric(one_size) && length(one_size) == 1L) {
    open_notes()
    cat(strwrap(sprintf(paste0("the ladder is one size (obs_per_cell = %s); the count is ",
                               "set by the size, and no criterion chooses among levels."),
                        format(one_size)),
                width = 78, prefix = "  ", exdent = 2), sep = "\n")
  } else if (any(on_edge)) {
    # Wrapped, because with four criteria named one line reached 87
    # columns, which is the wrapping this block was moved here to avoid.
    open_notes()
    for (e in unique(edge[on_edge]))
      cat(strwrap(sprintf("%s: the optimum is %s.",
                          paste(x$criterion[on_edge & edge == e], collapse = ", "), e),
                  width = 78, prefix = "  ", exdent = 2), sep = "\n")
    cat("  There the bound is choosing, not the criterion.\n")
  }
  # A count one cell matches is not identified, whatever the table shows.  A
  # row whose cells beat one cell and still are not identified says why
  # (attr(, "not_identified")), one line a criterion.
  if ("structured" %in% names(x) && any(x$structured %in% FALSE)) {
    why <- attr(x, "not_identified", exact = TRUE)
    unstructured <- x$criterion[x$structured %in% FALSE]
    told <- unstructured[unstructured %in% names(why)]
    as_well <- setdiff(unstructured, told)
    open_notes()
    if (length(as_well))
      cat(strwrap(sprintf(paste0("%s: one cell for the whole layer does as well, so the ",
                                 "response shows no spatial structure the cells can use ",
                                 "and this count is not identified."),
                          paste(as_well, collapse = ", ")),
                  width = 78, prefix = "  ", exdent = 2), sep = "\n")
    for (cn in told)
      cat(strwrap(sprintf(paste0("%s: the cells beat one cell for the whole layer, but %s, ",
                                 "so no spatial structure the cells can use is shown and ",
                                 "this count is not identified."),
                          cn, why[[cn]]),
                  width = 78, prefix = "  ", exdent = 2), sep = "\n")
  }
  # moran_z gets its row when asked for, and no part in the comparison: it is
  # a diagnostic of the cell means, and its band says nothing about which
  # counts represent the response.
  rule <- !is.na(x$criterion) & x$criterion != "moran_z"
  if (any(x$criterion %in% "moran_z")) {
    open_notes()
    cat(strwrap(paste0("moran_z is a diagnostic of the cell means, not a count rule",
                       if (sum(rule) > 1L) "; it is left out of the comparison below." else "."),
                width = 78, prefix = "  ", exdent = 2), sep = "\n")
  }
  # With one criterion there is nothing to compare: the spread is zero and the
  # intersection is that criterion's own band, so the closing block is skipped.
  if (sum(rule) > 1L) {
    crit <- x$criterion[rule]
    # Recomputed from the rows in hand rather than read off the attribute.
    # `[` carries `common` through a row subset unchanged, so a two-criterion
    # slice of a four-criterion table used to print the parent's verdict: on
    # 25 simulated fields that was wrong for 39 of 250 subsets, denying an
    # overlap the two rows above it plainly showed.
    cm <- if (!is.null(bands) && all(crit %in% names(bands)))
      sort(unique(Reduce(intersect, bands[crit])))
    else sort(unique(attr(x, "common")))
    cat("\n")
    rng <- range(x$best[rule])
    # Picks that agree are one count, as the header writes one level.
    if (isTRUE(rng[1L] == rng[2L]))
      cat(sprintf("  every pick is %d cells\n", rng[1L]))
    else
      cat(sprintf("  picks span %d to %d cells (%.1fx)\n", rng[1L], rng[2L],
                  rng[2L] / max(rng[1L], 1L)))
    if (length(cm))
      cat(sprintf("  in every flat region: %s (%d level%s)\n",
                  .band_label(cm, Reduce(intersect, lapply(crit, rungs_of))),
                  length(cm), if (length(cm) == 1L) "" else "s"))
    else
      cat("  no level is in every flat region: the criteria disagree over the\n",
          "  whole ladder. plot() draws the curves they were read from.\n", sep = "")
  }
  invisible(x)
}


# What a count refused for being NA is, when determine_optimal_levels()
# handed it on: one sentence with a space before it, or "" for any other
# value.  Shared by .resolve_cell_count() and by voronoi_seeds_kmeans() and
# voronoi_seeds_random(), which take the count as `k`.
.no_count_note <- function(x) {
  if (isFALSE(attr(x, "structured", exact = TRUE)))
    paste0(" It is what determine_optimal_levels() returns at its default, ",
           "on_no_elbow = \"na\", when the points name no count: the WSS ",
           "curve has no elbow, or there is no ladder long enough to show ",
           "one. Pass a number.")
  else ""
}


#' Resolve a cell count from a number or from a level-selection result
#'
#' The functions that need a cell count (\code{build_tessellation()}'s
#' \code{approx_n_cells}, \code{get_voronoi_seeds()}'s \code{n}) accept,
#' besides a number, the object the level-selection step produced:
#' \code{determine_optimal_levels()}'s integer vector of ranked candidates
#' (the first is used), a \code{resolution_selection} (its \code{$best}), or a
#' \code{resolution_profile} (read with \code{select_resolution()}: by
#' \code{cp} when it names no estimate, by \code{criterion = "auto"} when it
#' names one).  The count and where it came from are
#' returned so the caller can record both on its output.
#'
#' Whether the profile carries an \code{"estimate"} attribute is tested
#' first, and a profile that has one goes straight to
#' \code{select_resolution(x, criterion = "auto")}: a size for pooled
#' values, the leave-one-out minimum for plain means.  The test that some
#' criterion is finite, below, is not applied to it: a profile of one size
#' that fitted no variogram has no \code{cp}, \code{reliability} or
#' \code{elbow} and still has a count.  An error \code{select_resolution()}
#' raises on the way is passed on as it is.
#'
#' A profile without an estimate is read by \code{cp} or not at all, with
#' one exception: a
#' geometry-only profile whose one finite criterion is \code{elbow} is read
#' by that, since it is the only thing such a profile can mean.  A profile
#' whose \code{cp} is \code{NA} at every level while \code{reliability} (or
#' \code{elbow} beside a response) is finite stops with an error of class
#' \code{spatialkit_no_default_criterion} naming what is available, as
#' \code{select_resolution()} on the same object does.  \code{moran_z} is a
#' diagnostic and is never read here.
#'
#' A count that a bound of the ladder chose is raised as a warning of class
#' \code{spatialkit_bound_chosen} (fields \code{edge}, \code{criterion},
#' \code{n}), and a count that one cell matches as one of class
#' \code{spatialkit_no_structure}: the caller of the tessellation functions
#' is then told by an R condition.
#'
#' @param x \code{NULL}, a number, a numeric vector, a
#'   \code{resolution_selection} or a \code{resolution_profile}.
#' @param arg,caller Names for the messages.
#' @return \code{NULL} when \code{x} is \code{NULL}; otherwise a list with
#'   \code{n} (a single number), \code{from} (a character description, or
#'   \code{NULL} when \code{x} was a plain number), \code{seeds} (the
#'   centres of the partition the profile scored at \code{n} cells, from
#'   \code{.profile_seeds()}, or \code{NULL} when \code{x} carries none) and,
#'   for a selection or a profile, \code{criterion}, \code{edge},
#'   \code{at_floor}, \code{at_ceiling} and \code{structured} as
#'   \code{select_resolution()} reports them (\code{NULL} otherwise), and
#'   \code{count_rule}, the selection's record of how the count was set
#'   (\code{NULL} for a number, and for a selection that carries none).
#' @keywords internal
#' @noRd
.resolve_cell_count <- function(x, arg, caller) {
  if (is.null(x)) return(NULL)
  from <- NULL
  seeds <- NULL
  sel <- NULL
  edge_note <- function(sel) {
    e <- sel$edge %||% NA_character_
    if (is.na(e)) "" else sprintf(", an optimum at %s", e)
  }
  # Whether a selection's count was set by a size.  The size is then part of
  # the rule, and the provenance note names it with the criterion.
  by_size <- function(sel) {
    asked <- sel$obs_per_cell_asked %||% NA_real_
    identical(sel$criterion, "size") && is.numeric(asked) && length(asked) == 1L &&
      is.finite(asked)
  }
  # The call that made a selection, as the provenance note writes it.
  call_text <- function(sel) {
    if (by_size(sel))
      sprintf("select_resolution(criterion = \"size\", obs_per_cell = %s)",
              format(sel$obs_per_cell_asked))
    else sprintf("select_resolution(criterion = \"%s\")", sel$criterion)
  }
  if (inherits(x, "resolution_selection")) {
    n <- x$best
    sel <- x
    # For every criterion but a size this is the line it always was, whatever
    # the selection holds as its `criterion`.
    from <- if (by_size(x)) paste0(call_text(x), edge_note(x))
            else sprintf("select_resolution(criterion = \"%s\")%s", x$criterion, edge_note(x))
    seeds <- x$seeds
  } else if (inherits(x, "resolution_profile") &&
             !is.null(attr(x, "estimate", exact = TRUE))) {
    # A profile that names an estimate is read by the rule that goes with
    # it: a size for pooled values, the leave-one-out minimum for plain
    # means (criterion = "auto").  Tested first, before any criterion is
    # asked to be finite: a profile of one size that fitted no variogram has
    # no `cp`, `reliability` or `elbow` and still has a count, and so does a
    # pooled profile of a constant response.  An error select_resolution()
    # raises on the way is passed on as it is.
    sel <- select_resolution(x, criterion = "auto")
    n <- sel$best
    seeds <- sel$seeds
    from <- sprintf("resolution_profile() read with %s%s", call_text(sel), edge_note(sel))
    .log_info("%s(): `%s` is a resolution profile; read with %s: %d cells.",
              caller, arg, call_text(sel), n)
  } else if (inherits(x, "resolution_profile")) {
    # A profile without an estimate is read by cp, as the default criterion
    # of select_resolution() reads one.  It
    # used to fall through cp, reliability, elbow, moran_z to the first that
    # was finite somewhere, with an INFO log line the console does not show:
    # a geometry-only profile given a variogram was read by reliability and
    # handed on 13 cells where the response profile of the same layer gives
    # 100, and a response profile with no cp was read by moran_z.
    # select_resolution() on either object is an error, and so is this.
    finite_in <- function(cn) cn %in% names(x) &&
      any(is.finite(suppressWarnings(as.numeric(x[[cn]]))))
    usable <- Filter(finite_in, c("cp", "reliability", "elbow"))
    geometry_only <- is.na(attr(x, "variable") %||% NA_character_)
    # The sizes of a ladder `obs_per_cell` set.  Such a profile has a count,
    # the one a size gives, though none of the three criteria may be finite
    # on it: a ladder of sizes fits no variogram unless `sac` is given, and
    # one size is one level, which has no WSS curve.
    ladder_sizes <- if (is.list(attr(x, "bounds", exact = TRUE)))
      attr(x, "bounds", exact = TRUE)$obs_per_cell else NULL
    # A geometry-only profile of a layer with no cluster structure lands here
    # too: its elbow is NA rather than the sqrt(first x last level) the
    # linear chord rule used to hand on as if the data had chosen it.
    if (!length(usable))
      stop(sprintf(paste0("%s(): `%s` is a resolution profile with no criterion finite at ",
                          "any level, so no cell count can be read off it.%s%s"),
                   caller, arg,
                   if (length(ladder_sizes))
                     sprintf(paste0(" It is on a ladder of sizes (obs_per_cell = %s) and was ",
                                    "built without an `estimate`, so it is read by `cp`, or by ",
                                    "`elbow` when it has no `response_var`, and neither is ",
                                    "finite on it%s. A size reads it: pass ",
                                    "select_resolution(<profile>, criterion = \"size\") as ",
                                    "`%s`, or pass a number."),
                             .got_text(ladder_sizes),
                             if (!geometry_only &&
                                 identical(attr(x, "cp_noise", exact = TRUE)$source, "none"))
                               paste0(" (a ladder of sizes fits no variogram unless `sac` is ",
                                      "given, and `cp` takes its noise variance from one)")
                             else "",
                             arg)
                   else if (geometry_only)
                     paste0(" It is geometry-only, and its WSS curve has no elbow: the ",
                            "points have no cluster structure to choose a count. Pass a ",
                            "number, or profile with a `response_var`.")
                   else "",
                   if (finite_in("moran_z"))
                     paste0(" (`moran_z` is finite on it, but it is a diagnostic of the ",
                            "cell means and is not read as a count.)")
                   else ""), call. = FALSE)
    # The one fall-through kept: a geometry-only profile whose only finite
    # criterion is the elbow can mean nothing else.
    crit <- if ("cp" %in% usable) "cp"
            else if (geometry_only && identical(usable, "elbow")) "elbow"
            else NULL
    if (is.null(crit))
      stop(errorCondition(
        sprintf(paste0("%s(): `%s` is a resolution profile whose `cp`, the criterion a ",
                       "profile is read by, is NA at every level%s, so no cell count is ",
                       "read off it. Finite on it: %s. To use one, pass ",
                       "select_resolution(<profile>, criterion = \"%s\") as `%s`; or ",
                       "pass a number.%s"),
                caller, arg,
                if (geometry_only) " (the profile has no `response_var`)" else "",
                paste(usable, collapse = ", "), usable[[1L]], arg,
                # A ladder of sizes has one more reader.
                if (length(ladder_sizes))
                  sprintf(paste0(" The profile is on a ladder of sizes (obs_per_cell = %s): ",
                                 "criterion = \"size\" reads it by a size."),
                          .got_text(ladder_sizes))
                else ""),
        class = "spatialkit_no_default_criterion", call = NULL))
    sel <- select_resolution(x, criterion = crit)
    n <- sel$best
    seeds <- sel$seeds
    from <- sprintf("resolution_profile() read with select_resolution(criterion = \"%s\")%s",
                    sel$criterion, edge_note(sel))
    .log_info("%s(): `%s` is a resolution profile; read with select_resolution(criterion = \"%s\"): %d cells.",
              caller, arg, sel$criterion, n)
  } else if (is.numeric(x) && length(x) >= 1L && !is.list(x)) {
    n <- x[[1L]]
    if (length(x) > 1L) {
      from <- sprintf("the first of %d ranked candidates (%s)", length(x),
                      paste(format(x, trim = TRUE), collapse = ", "))
      .log_info("%s(): `%s` holds %d candidates, as determine_optimal_levels() returns them; using the first (%s).",
                caller, arg, length(x), format(n))
    }
  } else {
    stop(sprintf(paste0("%s(): `%s` must be a number, the integer vector ",
                        "determine_optimal_levels() returns, a select_resolution() ",
                        "result or a resolution_profile(); got an object of class %s."),
                 caller, arg, paste(class(x), collapse = "/")), call. = FALSE)
  }
  # The integer ceiling matters as much as the floor: every consumer of this
  # count reaches as.integer() eventually, which turns anything above
  # .Machine$integer.max into NA and then aborts inside a clamp that names
  # neither the argument nor the cause.
  if (is.numeric(n) && length(n) == 1L && is.finite(n) && n > .Machine$integer.max)
    stop(sprintf(paste0("%s(): `%s` must resolve to at most %s cells (R's ",
                        "largest integer); got %s."),
                 caller, arg, format(.Machine$integer.max), format(n)),
         call. = FALSE)
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1)
    stop(sprintf("%s(): `%s` must resolve to a positive number of cells; got %s.%s",
                 caller, arg, paste(format(n), collapse = ", "),
                 .no_count_note(x)), call. = FALSE)
  # Seeds only when they are the partition at exactly this count; a selection
  # edited by hand, or one whose level had no successful k-means, has none.
  if (!inherits(seeds, "sf") || nrow(seeds) != n) seeds <- NULL
  # The count is about to become cells.  When a bound of the ladder chose
  # it, or one cell does as well, the caller is told by an R warning with a
  # class: a count that sat at the ceiling used to be marked by nothing but
  # the text of attr(, "n_from").
  if (!is.null(sel)) {
    e <- sel$edge %||% NA_character_
    if (length(e) == 1L && !is.na(e))
      .warn_classed("spatialkit_bound_chosen",
                    paste0("%s(): `%s` is %d cells, the optimum of `%s`, and that optimum is ",
                           "%s: the bound chose the count, not the criterion.%s Pass a ",
                           "number as `%s` to set the count yourself."),
                    caller, arg, as.integer(n), sel$criterion %||% "the criterion", e,
                    .edge_hint(e), arg,
                    data = list(edge = e, criterion = sel$criterion, n = as.integer(n)))
    # The notes that say why the count is not identified: every note of the
    # selection, as before, but the ones select_resolution() writes about
    # something else (which rule set the count, a size the profile held, the
    # end of the ladder, which estimate the criterion scores, a ladder of one
    # size).  Those carry one of five names and are left out here.  A note
    # without a name, or with any other, is pasted as it always was, so a
    # selection whose notes the caller wrote is told in the caller's words.
    why <- sel$note
    other <- names(why) %in% .NOTES_NOT_STRUCTURE
    if (any(other)) {
      why <- why[!other]
      if (!length(why)) why <- NULL
    }
    if (isFALSE(sel$structured) && by_size(sel))
      # A size set this count and no criterion, so the count stands; what
      # the caller is told is that the cells will say little.  A selection
      # that names "size" and no size asked for is not one this function
      # wrote, and is told in the present words.
      .warn_classed("spatialkit_no_structure",
                    paste0("%s(): `%s` is %d cells, set by obs_per_cell = %s, and %s The ",
                           "count stands, since a size set it and no criterion; the cell ",
                           "values will say little that one mean for the layer does not."),
                    caller, arg, as.integer(n), format(sel$obs_per_cell_asked %||% NA_real_),
                    paste(why %||% paste0("one mean for the whole layer predicts a left-out ",
                                          "observation as well as cells of this size do."),
                          collapse = " "),
                    data = list(criterion = sel$criterion, n = as.integer(n),
                                one_cell = sel$one_cell))
    else if (isFALSE(sel$structured))
      .warn_classed("spatialkit_no_structure",
                    paste0("%s(): `%s` is %d cells, the optimum of `%s`, but %s Pass a ",
                           "number as `%s` if a count is wanted on other grounds."),
                    caller, arg, as.integer(n), sel$criterion %||% "the criterion",
                    paste(why %||% paste0("one cell for the whole layer does as well, ",
                                          "so the count is not identified."),
                          collapse = " "),
                    arg,
                    data = list(criterion = sel$criterion, n = as.integer(n),
                                one_cell = sel$one_cell))
  }
  list(n = as.numeric(n), from = from, seeds = seeds,
       criterion = sel$criterion, edge = sel$edge, at_floor = sel$at_floor,
       at_ceiling = sel$at_ceiling, structured = sel$structured,
       # How the count was set, for the functions that turn it into cells:
       # NULL for a number, and for a count "reliability", "elbow" or
       # "moran_z" read off a profile without an estimate.
       count_rule = sel$count_rule)
}
