# R/cell-values-at.R
# -----------------------------------------------------------------------------
# The value of a cell at other locations
# -----------------------------------------------------------------------------
# cell_values_at() gives new locations the value and interval of their cell,
# by the rule the held-out rows of an evaluation are scored with: the cell
# of the nearest seed (or the polygon that holds the location), and for a
# location in no cell, or in a cell with neither a scored row nor a value,
# the cell of the nearest scored row.  Beside each value it returns the
# location's distance from the nearest observation.


#' The columns of a summary that hold a column's cell value
#'
#' The response's columns are read before a predictor's, and within either
#' the pooled value before the plain mean.
#'
#' @param nms The names of the summary's columns.
#' @param v The summarised column.
#' @return \code{NULL} when the summary holds neither value of \code{v};
#'   otherwise a list: \code{value} (the column's name), \code{estimate}
#'   (\code{"pooled"} or \code{"mean"}) and \code{lo}, \code{hi} (the names
#'   of the interval's columns, or \code{NULL} when the summary does not hold
#'   both beside a pooled value).
#' @keywords internal
#' @noRd
.values_at_columns <- function(nms, v) {
  for (p in c("resp_", "pred_")) {
    pooled <- paste0("..pooled_", p, v)
    plain  <- paste0(p, "mean_", v)
    if (pooled %in% nms) {
      lo <- paste0("..obs_lo_", p, v)
      hi <- paste0("..obs_hi_", p, v)
      both <- all(c(lo, hi) %in% nms)
      return(list(value = pooled, estimate = "pooled",
                  lo = if (both) lo, hi = if (both) hi))
    }
    if (plain %in% nms)
      return(list(value = plain, estimate = "mean", lo = NULL, hi = NULL))
  }
  NULL
}


#' The geometry of a layer, one point per feature
#'
#' @param layer An sf layer.
#' @param arg The argument of \code{cell_values_at()} the layer is, with its
#'   backquotes.
#' @param beside As for \code{.pointize_auto()}: \code{points}, for the
#'   layers read as it is.
#' @return An sf layer with the geometry column and no other, row for row
#'   with \code{layer}.  A feature that is not a point is reduced to one by
#'   \code{coerce_to_points(, "auto")}, whose conditions are passed on but
#'   for its refusal of a polygon s2 cannot take a centroid of in degrees,
#'   or of a centroid GEOS puts outside its feature, which is raised again
#'   naming \code{cell_values_at()} and \code{arg}
#'   (\code{.pointize_auto()}); an empty geometry stays an empty point.  A
#'   layer whose geometries do not all have one dimension, or whose
#'   geometries carry M, which GEOS does not read, is read in XY
#'   (\code{.xy_if_mixed_or_m()}), and so is
#'   the point layer reduced from it when its points do not: the point on the
#'   surface of a POLYGON Z, and the empty point of an empty LINESTRING Z, are
#'   XY beside the POINT Z rows that are kept.
#' @keywords internal
#' @noRd
.values_at_points <- function(layer, arg, beside = layer) {
  g <- .xy_if_mixed_or_m(sf::st_sf(geometry = sf::st_geometry(layer)))
  if (nrow(g) > 0L && !all(sf::st_geometry_type(g, by_geometry = TRUE) == "POINT"))
    g <- .xy_if_mixed(.pointize_auto(g, "cell_values_at", arg, beside = beside))
  g
}


#' A point layer where the scored rows are read
#'
#' @param pts A layer of points, as \code{.values_at_points()} returns it.
#' @param arg The argument the layer came from, for the messages.
#' @param what What the layer holds, in the words of the messages.
#' @param crs The working CRS; \code{NA} when the coordinates of
#'   \code{points} are used as they are.
#' @param points_crs The CRS of \code{points} as it was passed.
#' @param as_lonlat Whether \code{points} carries no CRS and its coordinates
#'   were taken for longitude and latitude.
#' @return \code{pts} in the CRS the scored rows are measured in.  A layer
#'   without a CRS beside \code{points} without one is read as
#'   \code{points} was read: as EPSG:4326 when \code{as_lonlat}, and as it is
#'   otherwise.  Beside \code{points} with a CRS, seeds without one are read
#'   by \code{.values_at_bare_seeds()}, and any other layer is refused.
#' @keywords internal
#' @noRd
.values_at_place <- function(pts, arg, what, crs, points_crs, as_lonlat) {
  # The rows a move leaves without a location are read again after it and
  # reported or refused in cell_values_at()'s words (.values_at_xy()), so
  # the movers' warning about them is not given as well: the move of seeds
  # without a CRS below (.transform_or_stamp()) and ensure_projected().
  done <- .answer_for_classed("spatialkit_rows_unplaced")
  on.exit(done(), add = TRUE)
  if (is.na(sf::st_crs(pts)) && !is.na(points_crs)) {
    if (!identical(arg, "seeds"))
      stop(sprintf(paste0("cell_values_at(): `%s` has no CRS and `points` has one; set it ",
                          "with sf::st_set_crs() so the %s can be placed."), arg, what),
           call. = FALSE)
    pts <- .values_at_bare_seeds(pts, points_crs, crs)
  }
  own <- sf::st_crs(pts)
  if (is.na(own)) {
    if (as_lonlat) {
      # Read as `points` was read, unless the coordinates cannot be in
      # longitude and latitude (x outside -180 to 360, y beyond 90 north or
      # south): `newdata` at x 5e5, y 4e6 beside `points` in degrees was
      # labelled EPSG:4326 and every row came back NA, with no word about it.
      .refuse_lonlat_stamp(.looks_like_lonlat(pts)$bb, 4326,
                           caller = "cell_values_at", what = arg)
      pts <- sf::st_transform(sf::st_set_crs(pts, 4326), crs)
    }
    return(pts)
  }
  if (is.na(crs))
    stop(sprintf(paste0("cell_values_at(): `%s` has a CRS and `points` has none; set the ",
                        "CRS of `points` with sf::st_set_crs() so the %s can be placed."),
                 arg, what), call. = FALSE)
  ensure_projected(pts, target_crs = crs)
}


#' Seeds without a CRS beside `points` with one
#'
#' Read as \code{build_tessellation()} reads a boundary without a CRS beside
#' points with one (\code{.resolve_crsless_pair()}).  Beside a projected
#' CRS, coordinates that look like lon/lat are taken as EPSG:4326 and
#' transformed to it, and others are given it (\code{.transform_or_stamp()},
#' which warns either way).  Beside a geographic CRS, coordinates within the
#' lon/lat envelope are given that CRS, with a warning, and others are
#' refused: the CRS they are in cannot be read off them, and degrees stamped
#' on them would put every seed off the globe, so that every location would
#' be filled.  \code{.crsless_boundary_as_lonlat()} is not called, since its
#' texts name \code{boundary} and \code{points_sf}.
#'
#' The seeds that have a location are read; those without one (an empty
#' point, a coordinate that is not finite or lies beyond \code{.POOL_XY_MAX})
#' are given the same CRS and stay without one.  The readers leave such
#' coordinates out of the box they read (\code{.looks_like_lonlat()}); the
#' split also keeps those seeds out of any move, which can bring a coordinate
#' beyond the bound back finite.
#'
#' @param pts The seeds, as \code{.values_at_points()} returns them.
#' @param points_crs The CRS of \code{points}.
#' @param crs The working CRS, named in the refusal as the one the summary
#'   measured in.
#' @return \code{pts} with a CRS.
#' @keywords internal
#' @noRd
.values_at_bare_seeds <- function(pts, points_crs, crs) {
  xy <- .values_at_xy(pts)
  at <- is.finite(xy[, 1L]) & is.finite(xy[, 2L])
  if (any(at) && !all(at)) {
    out <- sf::st_set_crs(pts, points_crs)
    g <- sf::st_geometry(out)
    g[at] <- sf::st_geometry(.values_at_bare_seeds(pts[at, , drop = FALSE], points_crs, crs))
    return(sf::st_set_geometry(out, g))
  }
  if (!isTRUE(sf::st_is_longlat(points_crs)))
    return(.transform_or_stamp(pts, points_crs, what = "seeds", caller = "cell_values_at"))
  bb <- .looks_like_lonlat(pts)$bb
  if (!is.null(bb) && !(bb[["xmin"]] >= -180 && bb[["xmax"]] <= 180 &&
                        bb[["ymin"]] >= -90 && bb[["ymax"]] <= 90))
    stop(sprintf(paste0("cell_values_at(): `seeds` has no CRS and its coordinates (xmin=%.6g, ",
                        "xmax=%.6g, ymin=%.6g, ymax=%.6g) are not lon/lat, but `points` is in ",
                        "a geographic CRS (%s), so the seeds cannot be placed. Set the CRS ",
                        "their coordinates are in with sf::st_set_crs() (the summary measured ",
                        "in %s)."),
                 bb[["xmin"]], bb[["xmax"]], bb[["ymin"]], bb[["ymax"]],
                 .fold_crs_label(points_crs), .fold_crs_label(crs)), call. = FALSE)
  if (!is.null(bb))
    .warn_and_log(paste0("cell_values_at(): `seeds` has no CRS; its coordinates fit the lon/lat ",
                         "envelope (xmin=%.2f, xmax=%.2f, ymin=%.2f, ymax=%.2f) and `points` is ",
                         "in %s, so the seeds are taken to be in that CRS. Set their CRS with ",
                         "sf::st_set_crs() to suppress this."),
                  bb[["xmin"]], bb[["xmax"]], bb[["ymin"]], bb[["ymax"]],
                  .fold_crs_label(points_crs))
  sf::st_set_crs(pts, points_crs)
}


#' The coordinates of a point layer
#'
#' Points in an \code{sfc_GEOMETRY} column are read as the same points in
#' \code{sfc_POINT} (\code{.typed_points()}): \code{sf::st_coordinates()}
#' refuses that class.
#'
#' @param pts A layer of points.
#' @return A two-column matrix, one row per point; \code{NA} for an empty
#'   point and for one with a coordinate beyond \code{.POOL_XY_MAX}, from
#'   which no distance can be taken.
#' @keywords internal
#' @noRd
.values_at_xy <- function(pts) {
  if (nrow(pts) == 0L) return(matrix(numeric(0), 0L, 2L))
  xy  <- unname(sf::st_coordinates(.typed_points(pts))[, 1:2, drop = FALSE])
  far <- abs(xy[, 1L]) > .POOL_XY_MAX | abs(xy[, 2L]) > .POOL_XY_MAX
  xy[which(far | !is.finite(xy[, 1L]) | !is.finite(xy[, 2L])), ] <- NA_real_
  xy
}


#' The extent the tie step of a point search is a part of
#'
#' The diagonal of the points' bounding box, or \code{.edge_tol()} of that
#' box divided by \code{.TIE_TOL}, whichever is more, so the step of
#' \code{.near_columns()} is never less than a ten-millionth of the diagonal
#' or the margin of \code{.edge_tol()}.  That margin is one part in 1e10 of
#' the largest coordinate, at most a millionth of the diagonal and at least
#' four units in the last place of the largest coordinate.
#' Points that all lie within the last bits of each other (two records of one
#' station, alone in the layer) have a box whose diagonal is itself
#' last-bits small, and with that diagonal alone those bits, which move with
#' the unit and the origin, would part them into two columns.
#'
#' @param x,y Finite coordinates of the points.
#' @return One number, in the units of the coordinates.
#' @keywords internal
#' @noRd
.near_points_extent <- function(x, y) {
  if (!length(x)) return(0)
  rx <- range(x); ry <- range(y)
  max(sqrt(diff(rx)^2 + diff(ry)^2), .edge_tol(.xy_box(x, y)) / .TIE_TOL)
}


#' The nearest centre of every point, where many points can tie
#'
#' The answer of \code{.nearest_centre()}: the nearest centre by squared
#' distance in R's arithmetic, squared distances within \code{.TIE_TOL} (one
#' part in ten million) of the least, plus the margin \code{tol} on the
#' distance (\code{.tie_bound()}), counting as a tie, and a tie to the
#' lower centre number.  That function searches a point whose two nearest
#' centres tie against every centre, which is the right trade where the
#' centres are a partition's and few points tie.  Here the centres can be
#' every scored location of a layer and the points a grid laid over them, so
#' that most points tie; searched that way the time grows with the points
#' times the centres.  A tied point is given a longer shortlist from the
#' kd-tree instead, twice as long each round, until its furthest member is
#' beyond the tie bound of its nearest with one part in a thousand million
#' more on its relative part: every centre that ties with the nearest is then on the
#' list, and the lowest-numbered of them is taken.  A point whose shortlist
#' would hold every centre is searched exactly.
#'
#' @param x,y Coordinates of the points.
#' @param cx,cy Coordinates of the centres.
#' @param use_fnn Whether to use \pkg{FNN}.  Without it, and for up to 16
#'   centres, the search is \code{.nearest_centre()}'s exact one.
#' @param tol The length margin of the tie, \code{.centres_tol()} of all
#'   the centres of the search.
#' @return Integer vector: the centre of each point.
#' @keywords internal
#' @noRd
.values_at_nearest <- function(x, y, cx, cy, use_fnn, tol = .centres_tol(cx, cy)) {
  K <- length(cx)
  if (!isTRUE(use_fnn) || K <= 16L)
    return(.nearest_centre(x, y, cx, cy, use_fnn = FALSE, tol = tol))
  cen  <- cbind(cx, cy)
  out  <- integer(length(x))
  todo <- seq_along(x)
  k <- 2L
  while (length(todo)) {
    if (k >= K) {
      out[todo] <- .nearest_exact(x[todo], y[todo], cx, cy, tol)
      break
    }
    qx <- x[todo]; qy <- y[todo]
    nn <- matrix(FNN::get.knnx(cen, cbind(qx, qy), k = k)$nn.index, length(todo), k)
    d2 <- matrix((qx - cx[nn])^2 + (qy - cy[nn])^2, length(todo), k)
    best <- do.call(pmin, lapply(seq_len(k), function(j) d2[, j]))
    far  <- do.call(pmax, lapply(seq_len(k), function(j) d2[, j]))
    # The lowest-numbered of the centres that tie with the nearest.
    nn[d2 > .tie_bound(best, tol)] <- K + 1L
    pick <- do.call(pmin, lapply(seq_len(k), function(j) nn[, j]))
    done <- far > .tie_bound(best, tol, slack = 1e-9)
    out[todo[done]] <- pick[done]
    todo <- todo[!done]
    k <- 2L * k
  }
  out
}


#' The centres the profile scored, when the seeds are those centres
#'
#' The seeds of a \code{select_resolution()} result, and the seeds
#' \code{get_voronoi_seeds()} hands on from one, are the centres the profile
#' scored, and come back in the CRS of the points they were placed for.  Put
#' back in the CRS the profile measured in, they differ from the centres by
#' the rounding of the two transformations, which can settle a tie between
#' two seeds the other way, and a caller may hand them in another order
#' (sorted by their cell, say), which settles a tie by that order.  The
#' centres as the record holds them, in its order, settle it as the profile
#' did.
#'
#' @param rule The summary's record of the count, or \code{NULL}.
#' @param seed_xy The seeds' coordinates in the working CRS, one row per row
#'   of \code{seeds}.
#' @param crs The working CRS.
#' @param use_fnn Whether \pkg{FNN} is used, as the call's other searches
#'   are told.
#' @return When the record sits beside the centres
#'   (\code{.scored_centres()}), the working CRS is the record's (or both
#'   have none), and the seeds are the centres (\code{.seeds_as_centres()}):
#'   a list of \code{centres}, the record's, and \code{seed}, for each centre
#'   the row of \code{seeds} that is it.  \code{NULL} otherwise, and the
#'   seeds are searched as they are.
#' @keywords internal
#' @noRd
.values_at_centres <- function(rule, seed_xy, crs, use_fnn = .has_backend("FNN")) {
  cen <- .scored_centres(rule)
  if (is.null(cen)) return(NULL)
  if (!inherits(crs, "crs") || is.na(crs) != is.na(rule$crs)) return(NULL)
  if (!is.na(crs) && !isTRUE(crs == rule$crs)) return(NULL)
  of <- .seeds_as_centres(seed_xy, cen, use_fnn)
  if (is.null(of)) return(NULL)
  list(centres = cen, seed = of)
}


#' Seeds with an NA ID outside every cell, and the cells no seed names
#'
#' \code{build_tessellation()} gives each seed of a seed layer the cell it
#' generates, but points it does not take for seeds (points placed by hand,
#' a selection's seeds bound with \code{rbind()}) are indexed by the cell
#' that holds them, and one outside a boundary that is not convex is
#' \code{NA} although its cell is built, unless it lies within a thousandth
#' of the median cell width of a cell, whose ID it then takes.  Such a seed
#' with an \code{NA} ID lies in no cell, and
#' its cell is a polygon of \code{values} whose ID no seed carries.  Every
#' point of a Voronoi cell is nearer its own seed than any other, so a point
#' inside that polygon finds its seed.  A seed with an \code{NA} ID that lies
#' in a cell was given \code{NA} by its caller, since \code{index} gives a
#' point in a cell that cell; it keeps it.
#'
#' @param seed_ids The seeds' IDs as text, \code{NA} for none.
#' @param seed_xy The seeds' coordinates in the working CRS
#'   (\code{.values_at_xy()}).
#' @param values The summary.
#' @param id_col The ID column.
#' @param crs The working CRS.
#' @param frame The CRS the polygons of \code{values} are read in when they
#'   have none: the one the rows were assigned in.
#' @return \code{NULL} when \code{values} carries no polygons, no seed with
#'   an \code{NA} ID and a location lies outside them, or every polygon is
#'   named by a seed with a location (one without names no location, so
#'   the cell whose ID it carries is still free); otherwise a list:
#'   \code{lost}, the rows of those seeds; \code{xy}, a point inside each
#'   polygon no seed names, in the working CRS; \code{id}, the IDs of those
#'   polygons as text.
#' @keywords internal
#' @noRd
.values_at_free_cells <- function(seed_ids, seed_xy, values, id_col, crs, frame) {
  lost <- which(is.na(seed_ids) & is.finite(seed_xy[, 1L]) & is.finite(seed_xy[, 2L]))
  if (!length(lost) || !inherits(values, "sf") || nrow(values) == 0L) return(NULL)
  vid <- .id_as_character(values[[id_col]])
  # Polygons that mix XY and XYZ (or XYM), or that carry M, are read in x and
  # y, as `newdata` and the seeds are: sf and GEOS read a mixed layer in the
  # dimension of its first geometry and stopped on it, and GEOS does not read
  # M ("GEOS does not support XYM or XYZM geometries").
  g   <- .xy_if_mixed_or_m(sf::st_geometry(values))
  keep <- !is.na(vid) & !sf::st_is_empty(g) &
    sf::st_geometry_type(g, by_geometry = TRUE) %in% c("POLYGON", "MULTIPOLYGON")
  # A grouped summary has a row per group: one polygon per cell.
  keep <- keep & !duplicated(ifelse(keep, vid, NA_character_), incomparables = NA)
  named <- seed_ids[is.finite(seed_xy[, 1L]) & is.finite(seed_xy[, 2L])]
  free <- keep & !(vid %in% named)
  if (!any(free)) return(NULL)
  g <- g[keep]; vid <- vid[keep]; free <- free[keep]
  # The polygons in the working CRS.  Without a CRS they are read where the
  # rows were assigned, as the search by the polygons reads them.
  if (is.na(sf::st_crs(g)) && !is.na(frame)) g <- sf::st_set_crs(g, frame)
  if (is.na(crs)) {
    g <- suppressWarnings(sf::st_set_crs(g, sf::NA_crs_))
  } else if (is.na(sf::st_crs(g))) {
    g <- sf::st_set_crs(g, crs)
  } else if (!isTRUE(sf::st_crs(g) == crs)) {
    # A polygon with a vertex that is not finite or lies beyond 1e150, read
    # as given, comes back empty and gives no free cell: moved as it was, it
    # came back as a smaller shape.  One with a location that the working
    # CRS cannot place in full comes back empty, or without the vertices it
    # cannot place, and a warning names its row of `values`.
    g0 <- g
    g  <- .transform_keep_unlocated(g0, crs)
    .warn_rows_unplaced(g0, g, caller = "cell_values_at", arg = "values",
                        remedy = .UNPLACED_REMEDY, at = which(keep),
                        n = length(keep))
  }
  at <- sf::st_as_sf(data.frame(x = seed_xy[lost, 1L], y = seed_xy[lost, 2L]),
                     coords = c("x", "y"), crs = sf::st_crs(g))
  lost <- lost[lengths(sf::st_intersects(at, g)) == 0L]
  if (!length(lost)) return(NULL)
  inner <- suppressWarnings(sf::st_point_on_surface(g[free]))
  ok <- !sf::st_is_empty(inner)
  if (!any(ok)) return(NULL)
  xy <- unname(sf::st_coordinates(inner[ok])[, 1:2, drop = FALSE])
  list(lost = lost, xy = xy, id = vid[free][ok])
}


#' The error for seeds of which no ID is the ID of a cell of `values`
#'
#' @param seed_ids The seeds' IDs as text, \code{NA} for none.
#' @param id_col The ID column.
#' @param polygons Whether \code{values} carries cell polygons, so that a
#'   seed with an \code{NA} ID outside all of them was offered the cell it
#'   generates (\code{.values_at_free_cells()}) before the check.
#' @param nowhere Whether some seed without a location has the ID of a cell
#'   of \code{values}.
#' @param crs With \code{nowhere}, the working CRS when the seeds with the
#'   IDs of cells have a location as given and none once placed in it;
#'   \code{NULL} when they have none as given.
#' @param seeds_crs With \code{crs}, the CRS of \code{seeds} as passed.
#' @return The message.  Seeds whose IDs of cells are all on seeds without
#'   a location are told so, with the CRS they were placed in and their own
#'   when they had one as given; seeds whose IDs are all \code{NA} are told
#'   what gives a point placed by hand its cell; other seeds how to set the
#'   column.
#' @keywords internal
#' @noRd
.values_at_no_seed_cell <- function(seed_ids, id_col, polygons, nowhere = FALSE,
                                   crs = NULL, seeds_crs = NULL) {
  set <- sprintf(paste0("Set the column from the tessellation the cells of `values` came ",
                        "from (seeds$%s <- tess$index)."), id_col)
  if (nowhere && !is.null(crs)) {
    at  <- .fold_crs_label(crs)
    own <- .fold_crs_label(seeds_crs)
    return(sprintf(paste0("cell_values_at(): every seed in `seeds` with the ID of a cell of ",
                          "`values` has no location once placed in %s, the CRS the summary ",
                          "measured in (a coordinate there is not finite or lies beyond ",
                          "1e150), so no location could take its own cell's value. %s Set ",
                          "the CRS the seeds' coordinates are in with sf::st_set_crs(), or ",
                          "pass the seeds the cells were built on and set the column from ",
                          "that tessellation (seeds$%s <- tess$index)."),
                   if (is.na(at)) "the working CRS" else at,
                   if (is.na(own)) "`seeds` has no CRS." else sprintf("`seeds` is in %s.", own),
                   id_col))
  }
  if (nowhere)
    return(sprintf(paste0("cell_values_at(): every seed in `seeds` with the ID of a cell of ",
                          "`values` has no location (an empty point, or a coordinate that ",
                          "is not finite or lies beyond 1e150), so no location could take ",
                          "its own cell's value. Pass the seeds the cells were built on, ",
                          "with their points, and set the column from that tessellation ",
                          "(seeds$%s <- tess$index)."), id_col))
  if (!length(seed_ids) || !all(is.na(seed_ids)))
    return(sprintf(paste0("cell_values_at(): no seed in `seeds$%s` has the ID of a cell of ",
                          "`values`, so no location could take its own cell's value. %s"),
                   id_col, set))
  head <- sprintf(paste0("cell_values_at(): every ID in `seeds$%s` is NA, so no location ",
                         "could take its own cell's value."), id_col)
  if (polygons)
    return(paste(head, paste0("With the cell polygons in `values` a seed with an NA ID that ",
                              "lies outside all of them is given the cell it generates when ",
                              "it is the nearest seed of the point inside one cell no seed ",
                              "names, and of no other such point, and none of these seeds ",
                              "is."), set))
  paste(head, set, paste0("A point placed by hand outside the boundary is NA there: with the ",
                          "cell polygons in `values` (built with `cells_sf`) it is given the ",
                          "cell it generates when step 3 of ?cell_values_at can tell which, ",
                          "and passed through get_voronoi_seeds(method = ",
                          "\"provided\", seeds = ) before the tessellation it has that cell ",
                          "in `index`."))
}


#' Cell IDs written in the class of a summary's ID column
#'
#' IDs are matched as text.  An ID that matches a row of the summary is that
#' row's.  One that matches none (a cell the summary has no row for) is
#' converted from its text: to a number for a numeric column, to a level
#' added to the levels for a factor.
#'
#' @param text Character vector of IDs, \code{NA} for none.
#' @param ids The summary's ID column.
#' @return A vector of the class of \code{ids}, as long as \code{text}, when
#'   every ID can be written in that class.  When one that matches no row
#'   cannot (a string that is no number or a fraction beside an integer
#'   column, a string that is not the text of a number beside a double one,
#'   any ID beside a column of another class than character, factor, integer
#'   and double), the result is \code{text}: an ID is never turned into
#'   another ID or into \code{NA}.
#' @keywords internal
#' @noRd
.values_at_ids <- function(text, ids) {
  at   <- match(text, .id_as_character(ids), incomparables = NA)
  miss <- which(!is.na(text) & is.na(at))
  if (is.character(ids)) return(text)
  if (is.factor(ids)) {
    lev <- c(levels(ids), setdiff(unique(text[miss]), levels(ids)))
    return(factor(text, levels = lev, ordered = is.ordered(ids)))
  }
  out <- ids[at]
  if (!length(miss)) return(out)
  read <- if (is.integer(ids) && !is.object(ids)) suppressWarnings(as.integer(text[miss]))
          else if (is.double(ids) && !is.object(ids)) suppressWarnings(as.numeric(text[miss]))
          else NULL
  # Written back, the number has to be the ID it was read from.
  if (is.null(read) || !identical(.id_as_character(read), text[miss])) return(text)
  out[miss] <- read
  out
}


#' Read cell values at new locations
#'
#' Gives each location of `newdata` the value of the cell it lies in, read
#' from a [summarize_by_cell()] result: the pooled value when the summary
#' holds one, the plain mean otherwise, with the interval for one
#' observation when the summary holds it. Beside each value it returns the
#' location's distance from the nearest observation, since a cell's value
#' describes the part of the cell where its observations lie.
#'
#' The function works in six steps.
#'
#' 1. *The working CRS.* The CRS the summary measured in: the one in
#'    `attr(values, "count_rule")` when that record names a projected CRS,
#'    else the one in `attr(values, "pooled")`, else the CRS of `points`
#'    when it is projected and the one [ensure_projected()] picks for it
#'    when it is not. `points`, `newdata` and `seeds` are transformed to it.
#'    `newdata`, `seeds` and `points` are read in x and y: a layer whose
#'    points, or the points taken from its other features, do not all have
#'    the same dimensions (some with a Z or M coordinate) is read without its
#'    Z and M, since sf reads a layer in the dimension of its first point.
#'    So is a layer of points, polygons or lines in `newdata` or `points`
#'    whose geometries carry M (XYM or XYZM), which GEOS does not read.
#'    So are the polygons of `values` when they do not all have the same
#'    dimensions. Polygons of `values` whose geometries carry M are read in
#'    x and y as well.
#'    When neither `points` nor `newdata` has a CRS the coordinates are used
#'    as they are, unless those of `points` look like longitude and latitude:
#'    both are then read as EPSG:4326, as [summarize_by_cell()] reads
#'    `points`, with [ensure_projected()]'s warning; `newdata` or `seeds`
#'    with an x outside -180 to 360 or a y beyond 90 north or south cannot
#'    be in degrees, and stop the call. `seeds` without a CRS
#'    beside `points` with one are read as [build_tessellation()] reads a
#'    boundary without a CRS, with a warning: beside a projected CRS,
#'    coordinates that look like longitude and latitude are taken as
#'    EPSG:4326 and transformed, and others are taken to be in the CRS of
#'    `points`; beside a geographic CRS, coordinates within the ranges of
#'    longitude and latitude are taken to be in it, and others stop the call.
#'    `newdata` without a CRS beside `points` with one stops the call.
#' 2. *The scored rows.* The rows of `points` with a finite `response_var`,
#'    a cell ID and a location: a point whose coordinates are finite and
#'    within 1e150, as given and in the working CRS. Their distinct
#'    locations are the observations every distance below is taken from.
#' 3. *The cell of a location.* With `seeds`, the cell of the nearest seed.
#'    That is the Voronoi cell before its clip to the cover, so every
#'    location has one, unless its nearest seed has an `NA` ID: a location
#'    nearest such a seed has no cell. [build_tessellation()] gives each
#'    seed of a layer it takes for seeds (see [create_voronoi_polygons()])
#'    the cell it generates, a seed outside a boundary that is not convex (a
#'    k-means centre over a bay) included, and `NA` only to a seed whose
#'    cell the clip removed whole. Other points, such as points placed by
#'    hand, are indexed by the cell that holds them, so one outside a
#'    boundary that is not convex is `NA` although its cell is built. One
#'    that lies in no cell but within a thousandth of the median cell width
#'    of a cell takes the ID of the nearest cell instead, which beside a
#'    boundary that is not convex can be the cell of another seed; two
#'    seeds with one ID stop the call (see `seeds`). When `values` carries
#'    the cell polygons, a seed that is `NA` is given its cell here: a
#'    seed with an `NA` ID that lies in no polygon of `values` takes the
#'    ID of the polygon, among those no seed names, that a point inside
#'    it finds as its nearest seed. That is the cell the seed generates,
#'    since every point of a Voronoi cell is nearer its own seed than any
#'    other. A seed that the points inside several such polygons find as
#'    their nearest seed generates at most one of them (the seeds of the
#'    others are missing from `seeds` or have no location), and nothing says
#'    which: it keeps its `NA` ID, with a warning, so the locations nearest
#'    it have no cell and are filled (step 5). A seed with an `NA` ID inside
#'    a polygon keeps it, and so does one whose cell `values` does not hold.
#'    Without `seeds`, the polygon of
#'    `values` that holds the location, by [assign_features_to_polygons()]
#'    with its default `tie_break` and the summary's record of the count, so
#'    a location on the edge between two cells the profile scored is placed
#'    as that function places such a row (see "Ties"); a location in no
#'    polygon has no cell. Polygons without a CRS are read as that function
#'    read them for the rows of `points`: the locations are handed to it in
#'    the CRS of `points`, whatever CRS `newdata` arrived in. Where that
#'    join runs on the sphere and s2 refuses a polygon of `values` (see
#'    "Joins in longitude and latitude" in [assign_features_to_polygons()]),
#'    the call stops with an
#'    error of class `"spatialkit_cells_degenerate"` that gives the rows of
#'    `values` s2 refuses (`rows` on the condition), names the cause and
#'    says to transform `values` to a projected CRS.
#' 4. *The value.* The cell's pooled value of `response_var`,
#'    `..pooled_<prefix><response_var>` with the prefix `resp_` or `pred_`,
#'    when `values` has that column; otherwise its mean,
#'    `<prefix>mean_<response_var>`. The column `estimate` says which. For a
#'    column summarised as response and as predictor the response's columns
#'    are read. The interval is the cell's `..obs_lo_<prefix><response_var>`
#'    and `..obs_hi_<prefix><response_var>` when `values` has them.
#' 5. *The fill.* A location with no cell, or whose cell holds no scored row
#'    and has no value in `values`, takes the value and interval of the cell
#'    of its nearest scored row. `filled` is then `TRUE` and `filled_from` is
#'    that cell's ID. The ID column still holds the location's own cell, as
#'    step 3 finds it, so the two columns together say where a location lies
#'    and where its value came from. A cell that holds a scored row is not
#'    filled. Where `values`
#'    has no value for such a cell (the summary could not compute the pooled
#'    columns, or has no row for the cell), its locations have `value = NA`
#'    and `filled = FALSE`; a filled value is `NA` in the same case, when
#'    the cell it is taken from has none.
#' 6. *The distance.* `dist_nearest` is the distance from the location to
#'    the nearest location of a scored row, in the units of the working CRS.
#'    `dist_ratio` is that distance over the layer's spacing: the median,
#'    over the distinct locations of the scored rows, of the distance to the
#'    nearest other one.
#'
#' Cell IDs are matched as text. The ID column of `values` is character when
#' the summary joined a `cells_sf` whose IDs were of another class than the
#' assigned layer's, while `points` and `seeds` keep the class they had; the
#' IDs of all three are written out as text before any match, and both ID
#' columns returned have the class of the ID column of `values` wherever
#' that class can hold every ID (see Value).
#'
#' @section Ties:
#' A distance to a seed, a centre or a scored location counts as the same as
#' the least when its square is no more than the square of the least distance
#' lengthened by a margin, plus one part in ten million of the least squared
#' distance. The margin is one part in 1e10 of the largest coordinate of the
#' seeds, centres or scored locations searched, at most a millionth of the
#' diagonal of their bounding box and at least four times the spacing of
#' doubles at that coordinate. A location the same distance from two seeds takes the one
#' that comes first in `seeds`. For the seeds of a [select_resolution()]
#' result that is the lower-numbered centre, the rule [resolution_profile()]
#' scores with. When the summary's record of the count holds the centres the
#' profile scored and `seeds` are those centres (the seeds a selection
#' carries, or those a seeding function returns for it), in any order and any
#' CRS, the distances are taken to the centres as the record holds them, a tie
#' goes to the lower-numbered centre, and each centre gives the ID of the seed
#' that stands at it. Seeds count as the centres when they are as many and
#' each lies at a different centre, within a thousandth of its distance from
#' the next nearest one, so a seed that came back from another CRS with its
#' coordinates rounded, or seeds sorted by their cell, do not settle a tie
#' another way. A location on the edge between two such cells then takes the
#' cell [assign_features_to_polygons()] gives a row there, with `seeds` and
#' without. Other seeds, among them a subset of the centres, are searched as
#' given. A location the same distance from two locations of scored rows takes
#' the one in the lower column (x values within one part in ten million of the
#' diagonal of the scored locations' bounding box, or within one part in 1e10
#' of their largest coordinate (at most a millionth of that diagonal,
#' and at least four times the spacing of doubles at that coordinate) where
#' that is more, counting as one), then the
#' one lower in y, y values read the same way; among scored rows at one
#' location that lie in different cells, the cell that comes first in the
#' order of the IDs (ascending for numbers, the C-locale order for strings,
#' the order of the levels for a factor), and the same among locations in one
#' column and one row (two records of one station that differ only in the
#' last bits of their coordinates, which are the same distance from any
#' location, however near, while they lie within the margin of each
#' other). Neither rule depends on the order of
#' the rows of `points`, or on whether the \pkg{FNN} package is installed. A
#' tie is a tie between distances computed from the coordinates in the working
#' CRS, so on gridded locations the same layer in another projected CRS can
#' put a location on a boundary in the other cell; another unit or origin of
#' the same CRS moves only the last bits of the distances and settles the ties
#' the same way, with one exception. The margin grows with the largest
#' coordinate (about 0.46 mm at a UTM northing near 4,550 km, about half a
#' micrometre once the origin lies next to data 5 km across), so a location
#' whose distances to two of them differ by less than the margin with one
#' origin and by more with another is a tie with the first, settled as
#' above, and takes the nearer with the second.
#'
#' @section Away from the observations:
#' The value and the interval describe locations among the observations.
#' The interval's two ends are quantiles of leave-one-out errors, each the
#' error of predicting an observation from the others around it, so it says
#' nothing of a location far from every observation: a gap in the layer, or
#' ground beyond its edge. Away from the observations no interval here is
#' calibrated. `dist_nearest` and `dist_ratio` say how far each location is
#' from the data. No threshold is applied to either and no location is
#' flagged or left out. [area_of_applicability()] and [fold_separation()]
#' are the tools for deciding where a prediction applies.
#'
#' The interval's coverage falls as `dist_ratio` grows; "How this was
#' checked" gives the figures.
#'
#' @section Without the FNN package:
#' The function makes three nearest-neighbour searches: each location's
#' nearest scored location, each location's nearest seed (and that of a
#' point inside each cell no seed names, when a seed with an `NA` ID lies
#' outside every cell; see step 3), and each scored location's nearest
#' other one (for the spacing). With \pkg{FNN} each uses
#' a kd-tree. Without it each compares every pair, and a search that would
#' compare more than `getOption("spatialkit.exact_pairs_max", 2e9)` pairs
#' stops the call first, with an error of class `spatialkit_work_limit`
#' that names the search (the fields `work`, `limit` and `what`). The search
#' for the spacing does not depend on the number of locations asked for:
#' above about 44,700 distinct scored locations the call stops without
#' \pkg{FNN} however few they are. The result is the same with and without
#' the package.
#'
#' @section How this was checked:
#' A simulation shows how the interval's coverage falls with `dist_ratio`
#' ([`dev/sim-pooled-values.R`](https://github.com/elkronos/gis_modeling_toolkit/blob/main/dev/sim-pooled-values.R)
#' in the package's GitHub repository; "How this was checked" in
#' [summarize_by_cell()] describes it). Each of 200 layers has 1,500
#' clustered observations in 333 cells, 300 further observations held out
#' at random among them and 300 held out as a block, which leaves a gap in
#' the layer. Over the held-out observations of all layers, the interval at
#' `obs_level = 0.90` held 91.5 percent of those with a `dist_ratio` below
#' 1, 89.2 percent from 1 to 2, 83.9 percent from 2 to 4, 77.9 percent from
#' 4 to 8 and 69.5 percent above 8. It held 89.6 percent of the observations
#' held out at random and 75.1 percent of those in the block.
#'
#' @param newdata The locations: an sf layer. A feature that is not a point
#'   is reduced to one with [`coerce_to_points(, "auto")`][coerce_to_points];
#'   a collection holding a polygon s2 cannot take a centroid of in
#'   longitude and latitude (edges that cross), or whose centroid GEOS puts
#'   outside it, stops the call with the error of class
#'   `spatialkit_features_degenerate`, raised in this function's name and
#'   naming its rows of `newdata`. No column of it is read. With no CRS
#'   while `points` has one, the call stops. A layer whose geometries mix dimensions or carry M (XYM or
#'   XYZM) is read in x and y (step 1).
#' @param values The [summarize_by_cell()] result for `points`. It must hold
#'   the ID column and a cell value of `response_var`: the pooled value
#'   (`estimate = "pooled"`) or the mean (the default `agg_funs`). With
#'   `seeds = NULL` it must also carry the cell polygons, which it does when
#'   it was made with `cells_sf`. A `values` with no row, or whose IDs are
#'   all `NA`, stops the call, with or without `seeds`. Its polygons are
#'   read in x and y when they mix dimensions or carry M (XYM or XYZM).
#' @param points The assigned layer `values` was computed from: an sf layer
#'   with the ID column and `response_var`, and at least one scored row.
#' @param response_var Name of the summarised column wanted: the response,
#'   or a predictor.
#' @param id_col Name of the ID column, found as [summarize_by_cell()] finds
#'   it: when `points` has no column of that name, the first of `"poly_id"`,
#'   `"polygon_id"` and `"cell_id"` it has. It cannot have the name of
#'   another column of the result (`value`, `estimate`, `obs_lo`, `obs_hi`,
#'   `filled`, `filled_from`, `dist_nearest`, `dist_ratio`).
#' @param seeds `NULL`, or the seeds the cells were built on: an sf POINT
#'   layer with a column named as the ID column that gives each seed's cell.
#'   For cells from `tess <- build_tessellation(seeds)` that is
#'   `seeds$cell_id <- tess$index` when the ID column is `"cell_id"`. For
#'   seeds a seeding function returned and the seeds of a
#'   [select_resolution()] result, `index` gives each seed the cell it
#'   generates. Other points are indexed by the cell that holds them, and
#'   one outside the boundary is `NA`, or the ID of the nearest cell, which
#'   can be the cell of another seed, when it lies within a thousandth of
#'   the median cell width of it; with the cell polygons in `values` a seed
#'   that is `NA` is given its cell when step 3 can tell which it is (it is
#'   not when the points inside several cells no seed names find it as
#'   their nearest seed), and without them the locations nearest it have
#'   none. Passed through `get_voronoi_seeds(method =
#'   "provided", seeds = )` before the tessellation, points placed by hand
#'   are seeds (see [create_voronoi_polygons()]). Two seeds at different
#'   locations with one ID are an error; seeds that share a location share
#'   its cell, as `index` gives them. `NA` marks a seed without a cell.
#'   When no seed with a location has the ID of a cell of `values` (an ID
#'   column from another tessellation, IDs that are all `NA`, or the IDs of
#'   cells on seeds with an empty point or a coordinate that is not finite
#'   or lies beyond 1e150, as given or once placed in the working CRS, such
#'   as metres given EPSG:4326), counting the cells step 3 gives seeds outside
#'   the polygons, the call stops, since no location could take its own
#'   cell's value; one seed with such an ID and a location is enough, and a
#'   seed whose ID `values` has no row for stands for a cell without a
#'   value. Without a CRS beside `points` with one, the seeds are read as
#'   step 1 says.
#'
#' @return A data frame with one row per row of `newdata`, in its order:
#'   \describe{
#'     \item{the ID column}{The cell the location lies in, under the name of
#'       the ID column; `NA` for a location in no cell.}
#'     \item{`value`}{The cell's value, or for a filled row the value of the
#'       cell in `filled_from`.}
#'     \item{`estimate`}{`"pooled"` or `"mean"`: which value of the summary
#'       `value` is.}
#'     \item{`obs_lo`, `obs_hi`}{The interval for one observation, when
#'       `values` holds it.}
#'     \item{`filled`}{`TRUE` when the location has no cell, or its cell
#'       neither a scored row nor a value, and the value is that of the cell
#'       of the nearest scored row.}
#'     \item{`filled_from`}{For a filled row, the ID of the cell the value
#'       came from; `NA` otherwise.}
#'     \item{`dist_nearest`}{Distance to the nearest location of a scored
#'       row, in the units of the working CRS.}
#'     \item{`dist_ratio`}{`dist_nearest` over the spacing; `NA` when the
#'       scored rows sit on one location.}
#'   }
#'   A row of `newdata` with an empty geometry, or with a coordinate that is
#'   not finite or lies beyond 1e150 as given or in the working CRS, has `NA`
#'   in every column. The two ID
#'   columns have the class of the ID column of `values`; when a cell that
#'   `values` has no row for has an ID that class cannot hold (a string
#'   beside numbers), both are character.
#'
#'   What produced the frame is in `attr(, "values_at")`, a list of class
#'   `"spatialkit_values_at"` with a print method: `assignment` (`"seeds"`
#'   or `"polygons"`), `crs` (the working CRS), `column` (`response_var`),
#'   `estimate`, `obs_level` (the level of the interval columns; `NULL`
#'   without them, and `NA` when `values` holds them and no longer says at
#'   what level), `n` (the scored rows), `locations` (their distinct
#'   locations), `spacing` (what `dist_ratio` divides by; `NA` with one
#'   location),
#'   `filled` (how many rows of `newdata` were filled) and `count_rule` (the
#'   summary's record of how the cell count was set, or `NULL`). It describes
#'   the call: a subset of the frame's rows keeps it as it is.
#'
#'   The function raises no classed warning of its own; the warning that
#'   says how `seeds` without a CRS were read (step 1) and the one that
#'   counts the seeds outside the polygons of `values` left without a cell
#'   (step 3) are plain ones. It passes on the conditions that
#'   [coerce_to_points()], a CRS transformation and
#'   [assign_features_to_polygons()] raise, with two exceptions. The error of class `spatialkit_features_degenerate` with which
#'   [coerce_to_points()] refuses a polygon s2 cannot take a centroid of, or
#'   a centroid GEOS puts outside its feature, is raised in this function's
#'   name, with the same class and fields, naming `newdata` or `points` and
#'   its rows. The warning
#'   [assign_features_to_polygons()] raises when no location at all falls in
#'   a polygon is neither raised nor logged, since every such row has
#'   `filled = TRUE`, which says the same row by row.
#' @examples
#' library(sf)
#' set.seed(1)
#' n <- 400
#' east  <- runif(n, 0, 1e4)
#' north <- runif(n, 0, 1e4)
#' all_pts <- st_as_sf(
#'   data.frame(x = 5e5 + east, y = 5e6 + north,
#'              income = 30 + 5 * sin(east / 2000) + 5 * cos(north / 1500) +
#'                rnorm(n)),
#'   coords = c("x", "y"), crs = 32632
#' )
#' pts    <- all_pts[1:350, ]
#' newpts <- all_pts[351:400, ]
#'
#' # The count from a size, the cells, the observations in them, the values,
#' # all at the defaults: pooled values at 4.5 observations per cell.
#' prof  <- resolution_profile(pts, "income")
#' sel   <- select_resolution(prof)
#' seeds <- get_voronoi_seeds(method = "kmeans", n = sel, sample_points = pts)
#' tess  <- build_tessellation(seeds, method = "voronoi", quiet = TRUE)
#' asg   <- assign_features_to_polygons(pts, tess$cells, polygon_id_col = "cell_id")
#' out   <- summarize_by_cell(asg, "income", id_col = "cell_id",
#'                            cells_sf = tess$cells, obs_level = 0.90)
#'
#' # The value at other locations, each placed in the cell of its nearest
#' # seed.  `tess$index` gives the cell of each seed.
#' seeds$cell_id <- tess$index
#' at <- cell_values_at(newpts, out, asg, "income", id_col = "cell_id",
#'                      seeds = seeds)
#' head(at)
#' attr(at, "values_at")
#'
#' # Without the seeds a location is placed in the polygon that holds it.  One
#' # beyond the layer's edge lies in no polygon: it is filled from the cell of
#' # the nearest observation, and `dist_ratio` says how far that is.
#' beyond <- st_sf(geometry = st_sfc(st_point(c(5e5 + 2e4, 5e6 + 5e3)), crs = 32632))
#' cell_values_at(rbind(st_sf(geometry = st_geometry(newpts[1:2, ])), beyond),
#'                out, asg, "income", id_col = "cell_id")
#' @family assign and summarise
#' @seealso [summarize_by_cell()], which computes `values`;
#'   [build_tessellation()], whose `index` gives each seed's cell;
#'   [area_of_applicability()] and [fold_separation()] for where a
#'   prediction applies.
#' @export
cell_values_at <- function(newdata, values, points, response_var, id_col = "poly_id",
                           seeds = NULL) {
  # ---- the arguments ---------------------------------------------------------
  if (!inherits(newdata, "sf"))
    stop("cell_values_at(): `newdata` must be an sf object.", call. = FALSE)
  if (!inherits(points, "sf"))
    stop("cell_values_at(): `points` must be an sf object.", call. = FALSE)
  if (!is.data.frame(values))
    stop("cell_values_at(): `values` must be the summarize_by_cell() result for ",
         "`points` (a data frame).", call. = FALSE)
  if (!is.character(response_var) || length(response_var) != 1L ||
      is.na(response_var) || !nzchar(response_var))
    stop("cell_values_at(): `response_var` must be a single column name (a character ",
         "string).", call. = FALSE)
  if (!is.character(id_col) || length(id_col) != 1L || is.na(id_col) || !nzchar(id_col))
    stop("cell_values_at(): `id_col` must be a single column name (a character string).",
         call. = FALSE)
  # Points in an sfc_GEOMETRY column are read as the same points in sfc_POINT
  # (.typed_points()): sf::st_coordinates() and sf::st_transform() stop on
  # that class.  The result is a frame of values, so no layer is returned.
  newdata <- .typed_points(newdata)
  points  <- .typed_points(points)
  seeds   <- .typed_points(seeds)

  # The ID column, found in `points` as summarize_by_cell() finds it; the
  # summary's own ID column carries that name.
  rows <- sf::st_drop_geometry(points)
  id_candidates <- unique(c(id_col, "poly_id", "polygon_id", "cell_id"))
  id_found <- id_candidates[id_candidates %in% names(rows)]
  if (!length(id_found))
    stop("cell_values_at(): could not find an ID column in `points`. Looked for: ",
         paste(id_candidates, collapse = ", "), ".", call. = FALSE)
  id_col <- id_found[[1L]]
  if (!(id_col %in% names(values)))
    stop(sprintf(paste0("cell_values_at(): `values` has no ID column '%s', the ID column ",
                        "of `points`; it must be the summarize_by_cell() result for ",
                        "`points`."), id_col), call. = FALSE)
  points <- .int64_ids(.int64_to_double(points, response_var), id_col)
  rows   <- .int64_ids(.int64_to_double(rows, response_var), id_col)
  values <- .int64_ids(.int64_to_double(values, setdiff(names(values), id_col)), id_col)
  seeds  <- .int64_ids(seeds, id_col)
  # The frame returned names its first column after the ID column, so that
  # name cannot be another column's.
  reserved <- c("value", "estimate", "obs_lo", "obs_hi", "filled", "filled_from",
                "dist_nearest", "dist_ratio")
  if (id_col %in% reserved)
    stop(sprintf(paste0("cell_values_at(): the ID column is named '%s', which is a column ",
                        "of the result (%s). Rename it in `points`, `values` and `seeds`."),
                 id_col, paste(reserved, collapse = ", ")), call. = FALSE)
  if (!(response_var %in% names(rows)))
    stop(sprintf("cell_values_at(): `points` has no column '%s'.", response_var),
         call. = FALSE)

  cols <- .values_at_columns(names(values), response_var)
  # summarize_by_cell() summarises numeric columns only and skips any other
  # with a warning, so for a logical, factor or character column no summary
  # gives `values` a cell value, and the advice below would send the caller
  # round in a circle.  The way to numbers depends on the class: as.numeric()
  # gives a factor's level codes, not its labels, and NA for text that is
  # not a number.
  if (is.null(cols) && !is.numeric(rows[[response_var]])) {
    v <- rows[[response_var]]
    how <- if (is.logical(v)) {
      "Convert it to numbers first (as.numeric()) and summarise it again."
    } else if (is.factor(v)) {
      paste0("On a factor as.numeric() gives the level codes, not the labels: where the ",
             "labels are numbers, convert it with as.numeric(as.character()) and summarise ",
             "it again; a factor of categories has no cell mean.")
    } else if (is.character(v)) {
      paste0("Where it holds numbers written as text, convert it with as.numeric() and ",
             "summarise it again; a column of labels has no cell mean.")
    } else {
      "Convert it to numbers first and summarise it again."
    }
    stop(sprintf(paste0("cell_values_at(): '%s' is a %s column of `points`, and ",
                        "summarize_by_cell() summarises numeric columns only, so `values` ",
                        "has no cell value of it. %s"),
                 response_var, if (is.factor(v)) "factor" else class(v)[1L], how),
         call. = FALSE)
  }
  if (is.null(cols)) {
    # The names of the role the column has in `values`: a predictor's when the
    # summary holds another statistic of it as a predictor and none as the
    # response, the response's otherwise.
    of_it <- endsWith(names(values), paste0("_", response_var))
    p <- if (any(of_it & startsWith(names(values), "pred_")) &&
             !any(of_it & startsWith(names(values), "resp_"))) "pred_" else "resp_"
    stop(sprintf(paste0("cell_values_at(): `values` has no cell value of '%s' (neither ",
                        "`..pooled_%s` nor `%s`). Summarise it with summarize_by_cell() ",
                        "first, with the mean in `agg_funs` or with estimate = \"pooled\"."),
                 response_var, paste0(p, response_var),
                 paste0(p, "mean_", response_var)), call. = FALSE)
  }

  # A `values` with no cell ID (no row, or every ID NA) has no cell a
  # location could be placed in, with or without seeds: every location would
  # be filled from the cell of its nearest scored row, which `values` has no
  # row for, and take NA.  NA is dropped before the IDs are read as text,
  # which reads a double NaN as "NaN": NaN is no ID either.
  of_values <- values[[id_col]]
  of_values <- .id_as_character(of_values[!is.na(of_values)])
  if (!length(of_values))
    stop(sprintf(paste0("cell_values_at(): `values` has no cell ID (it has no row, or its ",
                        "ID column '%s' is all NA), so no location could take its own ",
                        "cell's value; it must be the summarize_by_cell() result for ",
                        "`points`."), id_col), call. = FALSE)

  by_seeds <- !is.null(seeds)
  if (!by_seeds) {
    # A polygon counts when it has a location, as a seed does below: a
    # `values` whose polygons are all empty (POLYGON EMPTY, or MULTIPOLYGON
    # of empty parts) placed no location in a cell, and every location was
    # filled from its nearest scored row with nothing said.  Some empty
    # polygons are cells without a place, and a location in no polygon is
    # filled as it is beside them.
    polygons <- inherits(values, "sf") && nrow(values) > 0L &&
      all(sf::st_geometry_type(values, by_geometry = TRUE) %in% c("POLYGON", "MULTIPOLYGON") |
            sf::st_is_empty(values)) &&
      any(.located_rows(.drop_empty_parts(values)))
    if (!polygons)
      stop(sprintf(paste0("cell_values_at(): `values` carries no cell polygons, so a ",
                          "location cannot be placed in a cell. Build `values` with ",
                          "`cells_sf`, or pass the seeds the cells were built on as ",
                          "`seeds` (seeds$%s <- tess$index)."), id_col), call. = FALSE)
  } else {
    if (!inherits(seeds, "sf") || !(id_col %in% names(sf::st_drop_geometry(seeds))) ||
        !all(sf::st_geometry_type(seeds, by_geometry = TRUE) == "POINT"))
      stop(sprintf(paste0("cell_values_at(): `seeds` must be an sf POINT layer with a ",
                          "column '%s' that gives each seed's cell; for cells from ",
                          "build_tessellation(seeds), set seeds$%s <- tess$index."),
                   id_col, id_col), call. = FALSE)
    # Seeds that mix XY and XYZ (or XYM) points are read in XY: sf reads a
    # layer in the dimension of its first point.
    seeds <- .xy_if_mixed(seeds)
    seed_ids <- .id_as_character(seeds[[id_col]])
    # Seeds at different locations with one ID are refused, and counted: every
    # seed whose ID another seed elsewhere carries.  Seeds on one location
    # are not: build_tessellation() gives them one cell, and `index` repeats
    # its ID for each of them.
    shared <- unique(seed_ids[duplicated(seed_ids) & !is.na(seed_ids)])
    if (length(shared)) {
      at_seed <- sf::st_coordinates(seeds)[, 1:2, drop = FALSE]
      among   <- which(seed_ids %in% shared)
      first   <- among[match(seed_ids[among], seed_ids[among])]
      apart   <- !((at_seed[among, 1L] == at_seed[first, 1L] &
                    at_seed[among, 2L] == at_seed[first, 2L]) %in% TRUE)
      twice   <- sum(seed_ids[among] %in% seed_ids[among][apart])
      if (twice > 0L)
        # Points placed by hand can repeat an ID in `index` with no fault of
        # the caller's: build_tessellation() gives a point that is not a seed
        # and lies in no cell, but within a thousandth of the median cell
        # width of one, the nearest cell (.build_point_cell_index()), which
        # beside a boundary that is not convex can be another point's cell.
        stop(sprintf(paste0("cell_values_at(): %d seeds have the cell of another in ",
                            "`seeds$%s`; each seed stands for one cell. Set the column ",
                            "from the tessellation built on these seeds ",
                            "(seeds$%s <- tess$index). Points placed by hand are ",
                            "indexed by the cell that holds them, and one that lies in ",
                            "no cell but within a thousandth of the median cell width ",
                            "of another seed's cell takes that cell in `index`; passed ",
                            "through get_voronoi_seeds(method = \"provided\", seeds = ) ",
                            "before build_tessellation(), each takes the cell it ",
                            "generates."),
                     twice, id_col, id_col), call. = FALSE)
    }
    # Seeds of which no ID is a cell of `values` (an ID column from elsewhere,
    # the index of another tessellation, IDs all NA) would leave every
    # location without its cell's value: each would be filled from its
    # nearest scored row.  NA is dropped on both sides (`of_values` holds no
    # NA), since NA %in% NA is TRUE.  One seed with a location and a cell's
    # ID is enough: a seed whose ID `values` has no row for stands for a cell
    # without a value (step 5).
    # Only a seed with a location counts.  One without (an empty point, a
    # coordinate that is not finite or lies beyond .POOL_XY_MAX, as
    # .values_at_xy() reads it) is the nearest seed of no location, and is
    # given no cell in step 3.  The coordinates are read as given, before any
    # CRS work, and again once the seeds are placed in the working CRS.
    # A seed with an NA ID outside every polygon of `values` is given the
    # cell it generates in step 3, when that step can tell which (the point
    # inside one cell no seed names finds it, and no other such point
    # does), and points placed by hand outside the
    # boundary can all be such seeds.  Beside polygons the check then
    # waits for that step and reads the IDs it gives; other seeds are refused
    # here, before any CRS work or search.
    located <- local({
      at <- .values_at_xy(seeds)
      is.finite(at[, 1L]) & is.finite(at[, 2L])
    })
    of_cells <- function(ids, among) any(ids[among & !is.na(ids)] %in% of_values)
    has_polygons <- inherits(values, "sf") &&
      any(sf::st_geometry_type(values, by_geometry = TRUE) %in% c("POLYGON", "MULTIPOLYGON"))
    ids_named <- of_cells(seed_ids, located)
    ids_later <- !ids_named && anyNA(seed_ids[located]) && has_polygons
    if (!ids_named && !ids_later)
      stop(.values_at_no_seed_cell(seed_ids, id_col, polygons = has_polygons,
                                   nowhere = of_cells(seed_ids, !located)), call. = FALSE)
  }

  points_crs <- sf::st_crs(points)
  if (is.na(sf::st_crs(newdata)) && !is.na(points_crs))
    stop("cell_values_at(): `newdata` has no CRS and `points` has one; set it with ",
         "sf::st_set_crs() so the locations can be placed.", call. = FALSE)

  # ---- 1. the working CRS ----------------------------------------------------
  # The record's, else the pooled record's, each when it is a projected CRS;
  # else what the summary's own rule gives for `points`.
  rule   <- .count_rule_get(values)
  pooled <- attr(values, "pooled")
  measured <- function(crs)
    inherits(crs, "crs") && !is.na(crs) && !isTRUE(sf::st_is_longlat(crs))
  crs_given <- if (!is.null(rule) && measured(rule$crs)) rule$crs
               else if (is.list(pooled) && measured(pooled$crs)) pooled$crs
               else NULL
  at_rows <- .pooled_xy(points, crs_given, "cell_values_at", "`points`")
  crs     <- at_rows$crs
  # Points without a CRS whose coordinates the step above took for lon/lat
  # have moved; a layer without a CRS beside them is read the same way.
  as_lonlat <- FALSE
  if (is.na(points_crs) && !is.na(crs) && nrow(points) > 0L) {
    raw <- .values_at_xy(suppressWarnings(.values_at_points(points, "`points`")))
    as_lonlat <- isTRUE(any(at_rows$xy != raw, na.rm = TRUE))
  }
  # The CRS the coordinates of `points` are read in, which is where the rows
  # were assigned from: polygons of `values` without a CRS are read in it.
  frame <- if (!is.na(points_crs)) points_crs
           else if (as_lonlat) sf::st_crs(4326) else crs

  # ---- 2. the scored rows and their distinct locations -----------------------
  y      <- rows[[response_var]]
  row_id <- rows[[id_col]]
  xy     <- at_rows$xy
  scored <- is.numeric(y) & is.finite(y) & !is.na(row_id) &
    is.finite(xy[, 1L]) & is.finite(xy[, 2L])
  n_scored <- sum(scored)
  if (n_scored == 0L)
    stop(sprintf(paste0("cell_values_at(): `points` has no row with a value of '%s', a ",
                        "cell and a location."), response_var), call. = FALSE)
  sx  <- xy[scored, 1L]
  sy  <- xy[scored, 2L]
  sid <- row_id[scored]
  # The cells in the order of their IDs, and the rows by location and then by
  # cell: the first row of a location is the one in the first of those cells.
  # The locations are in column order (.near_columns(): x values within
  # .TIE_TOL of the extent are one column), then in row order (y values read
  # the same way), then by the first cell in ID order among the rows at each
  # location, then by exact y and x, so rows at one location stay together.
  # The extent is the diagonal of the scored locations' bounding box, or
  # the margin of an edge (.edge_tol()) over .TIE_TOL where that is more
  # (.near_points_extent()).  The search below gives a tie to the lower
  # location number, and in exact x or y order the last bits of the
  # coordinates, which move with the unit and the origin, chose between
  # two locations of a column (a lattice moved to another false origin) or
  # two that lie within those bits of each other (two records of one
  # station), not the lower one or the one in the first cell.
  cells <- unique(sid)
  cells <- cells[order(cells, method = "radix")]
  gi    <- match(sid, cells)
  ex    <- .near_points_extent(sx, sy)
  at    <- order(sy, sx)
  loc   <- integer(n_scored)
  loc[at] <- cumsum(c(TRUE, sx[at][-1L] != sx[at][-n_scored] |
                            sy[at][-1L] != sy[at][-n_scored]))
  lo_gi <- as.integer(tapply(gi, loc, min))[loc]
  o     <- order(.near_columns(sx, sy, ex), .near_columns(sy, sx, ex), lo_gi, sy, sx, gi)
  sx <- sx[o]; sy <- sy[o]
  first <- c(TRUE, sx[-1L] != sx[-n_scored] | sy[-1L] != sy[-n_scored])
  ux <- sx[first]
  uy <- sy[first]
  U  <- length(ux)
  u_cell <- .id_as_character(cells)[gi[o][first]]

  # ---- the locations asked for -----------------------------------------------
  m     <- nrow(newdata)
  where <- .values_at_points(newdata, "`newdata`", beside = points)
  placed <- .values_at_place(where, "newdata", "locations", crs, points_crs, as_lonlat)
  q     <- .values_at_xy(placed)
  # A row of `newdata` without a location as given has none here either, though
  # a move between CRSs can bring a coordinate beyond 1e150 back finite.
  q[is.na(.values_at_xy(where)[, 1L]), ] <- NA_real_
  live  <- which(is.finite(q[, 1L]) & is.finite(q[, 2L]))
  qx <- q[live, 1L]
  qy <- q[live, 2L]

  if (by_seeds) {
    seed_xy <- .values_at_xy(.values_at_place(.values_at_points(seeds, "`seeds`", beside = points),
                                              "seeds", "seeds", crs, points_crs, as_lonlat))
    # A seed without a location as given has none here either, though a move
    # between CRSs can bring a coordinate beyond 1e150 back finite.
    seed_xy[!located, ] <- NA_real_
    seed_at <- which(is.finite(seed_xy[, 1L]) & is.finite(seed_xy[, 2L]))
    seed_on <- seq_len(nrow(seed_xy)) %in% seed_at
    # The check of the seeds' IDs, on the seeds that have a location in the
    # working CRS: coordinates finite as given can leave the globe there
    # (metres stamped EPSG:4326, a latitude beyond 90).
    if (ids_named && !of_cells(seed_ids, seed_on))
      stop(.values_at_no_seed_cell(seed_ids, id_col, polygons = has_polygons, nowhere = TRUE,
                                   crs = crs, seeds_crs = sf::st_crs(seeds)), call. = FALSE)
    # Seeds with an NA ID outside every cell of `values`, whose cells may be
    # there with no seed naming them (see .values_at_free_cells()).  Looked
    # for also without a location to place when the check of the seeds' IDs
    # waits for them, so that its verdict does not depend on `newdata`.
    free <- if (length(live) || ids_later)
      .values_at_free_cells(seed_ids, seed_xy, values, id_col, crs, frame)
    n_free <- if (is.null(free)) 0L else nrow(free$xy)
  }

  # ---- the bound on the exact searches ----------------------------------------
  # All three before any of them starts.  The third does not depend on the
  # locations asked for.  The seeds' search counts the points inside the
  # cells no seed names as well, when there are any.
  use_fnn <- .has_backend("FNN")
  if (!use_fnn) {
    limit <- .exact_pairs_max()
    n_loc <- function(k) sprintf("%s location%s", format(k), if (k == 1L) "" else "s")
    .work_guard(as.numeric(length(live)) * U, limit, what = "nearest scored location",
                caller = "cell_values_at",
                search = sprintf("finding the nearest of %d scored location%s for %s", U,
                                 if (U == 1L) "" else "s", n_loc(length(live))))
    if (by_seeds)
      .work_guard(as.numeric(length(live) + n_free) * length(seed_at), limit,
                  what = "nearest seed", caller = "cell_values_at",
                  search = sprintf("finding the nearest of %d seed%s for %s%s",
                                   length(seed_at), if (length(seed_at) == 1L) "" else "s",
                                   n_loc(length(live)),
                                   if (n_free == 0L) ""
                                   else sprintf(" and %d cell%s no seed names", n_free,
                                                if (n_free == 1L) "" else "s")))
    if (U > 1L)
      .work_guard(as.numeric(U) * U, limit, what = "spacing", caller = "cell_values_at",
                  search = sprintf(paste0("the spacing of the scored rows (the nearest other ",
                                          "of each of %d scored locations)"), U))
  }

  # ---- 3. the cell of a location ----------------------------------------------
  cell <- rep(NA_character_, length(live))
  if (by_seeds) {
    left <- integer(0)
    if (length(seed_at) && n_free > 0L) {
      # A seed with an NA ID outside every cell takes the ID of the cell it
      # generates: the cell no seed names that a point inside it finds as its
      # nearest seed.  Seeds at its location share it, as `index` gives them.
      # A seed that the points inside several such cells find generates at
      # most one of them (the seeds of the others are missing or have no
      # location), and nothing says which: it keeps its NA ID, whatever the
      # order of the rows of `values`.
      own <- seed_at[.values_at_nearest(free$xy[, 1L], free$xy[, 2L], seed_xy[seed_at, 1L],
                                        seed_xy[seed_at, 2L], use_fnn)]
      mine <- own %in% free$lost
      many <- unique(own[mine][duplicated(own[mine])])
      at_seed <- function(s)
        free$lost[seed_xy[free$lost, 1L] == seed_xy[s, 1L] &
                  seed_xy[free$lost, 2L] == seed_xy[s, 2L]]
      given <- integer(0)
      for (k in which(mine & !(own %in% many))) {
        here <- at_seed(own[k])
        seed_ids[here] <- free$id[k]
        given <- c(given, here)
      }
      for (s in many) left <- c(left, at_seed(s))
      if (length(given))
        .log_info(paste0("cell_values_at(): %d seed(s) with an NA ID lie outside every cell ",
                         "of `values`; each takes the ID of the cell it generates, which no ",
                         "other seed names."), length(given))
    }
    # The check of the seeds' IDs that waited for the step above.
    if (ids_later && !of_cells(seed_ids, seed_on))
      stop(.values_at_no_seed_cell(seed_ids, id_col, polygons = TRUE,
                                   nowhere = of_cells(seed_ids, !located)), call. = FALSE)
    if (length(left))
      warning(sprintf(paste0("cell_values_at(): %d seed%s with an NA ID outside every cell of ",
                             "`values` %s the nearest seed of the points inside more than one ",
                             "cell of `values` that no seed names, so %s given none of them; ",
                             "the locations nearest %s have no cell and are filled from the ",
                             "cell of their nearest scored row."),
                      length(left), if (length(left) == 1L) "" else "s",
                      if (length(left) == 1L) "is" else "are each",
                      if (length(left) == 1L) "it is" else "they are",
                      if (length(left) == 1L) "it" else "them"),
              call. = FALSE)
    if (length(live) && length(seed_at)) {
      # Seeds that are the centres the profile scored, in any order, are
      # searched at the centres as the record holds them and in its order, so
      # a location the same distance from two goes where the profile and the
      # assignment put it, whatever rounding a change of CRS brought to the
      # seeds.  Each centre takes the ID of the seed that is it.
      as_cen <- .values_at_centres(rule, seed_xy, crs, use_fnn)
      if (is.null(as_cen)) {
        if (!is.null(.scored_centres(rule)))
          .log_info(paste0("cell_values_at(): the %d seeds are not the %d centres the ",
                           "summary's record holds, so they are searched as given, and a ",
                           "location the same distance from two seeds takes the one that ",
                           "comes first in `seeds`."),
                    nrow(seed_xy), nrow(.scored_centres(rule)))
        j <- .values_at_nearest(qx, qy, seed_xy[seed_at, 1L], seed_xy[seed_at, 2L], use_fnn)
        cell <- seed_ids[seed_at][j]
      } else {
        cen <- as_cen$centres
        j <- .values_at_nearest(qx, qy, cen[, 1L], cen[, 2L], use_fnn)
        cell <- seed_ids[as_cen$seed[j]]
      }
    }
  } else if (length(live)) {
    # The assignment is given the points and no column of `newdata`, so none
    # can collide with the ID column, and the cells' polygons with their IDs
    # and no other column or class of `values`.  A row of `values` without
    # an ID is no cell.
    feat <- where[live, , drop = FALSE]
    has_id   <- !is.na(values[[id_col]])
    cells_at <- sf::st_sf(
      stats::setNames(data.frame(values[[id_col]][has_id], stringsAsFactors = FALSE), id_col),
      geometry = sf::st_geometry(values)[has_id])
    # With the summary's record of the count, which the rows were assigned
    # with: a location on the edge between two cells the profile scored goes
    # where the profile put such a row.
    cells_at <- .count_rule_put(cells_at, rule)
    # Points without a CRS are given `frame` beside polygons that carry one,
    # and not left for the assignment to stamp with the polygons' CRS.
    # Polygons without a CRS take the CRS of the features handed to that
    # function, so the points go there in `frame`, as the rows did, whatever
    # CRS `newdata` arrived in.
    if (is.na(sf::st_crs(feat))) {
      if (!is.na(sf::st_crs(cells_at)) && !is.na(frame)) feat <- sf::st_set_crs(feat, frame)
    } else if (is.na(sf::st_crs(cells_at)) && !is.na(frame) && sf::st_crs(feat) != frame) {
      feat <- sf::st_transform(feat, frame)
    }
    # That function's warning that no feature falls in any polygon is neither
    # raised nor logged: every such row is returned with filled = TRUE.  Its
    # other warnings pass.
    # When s2 refuses polygons of `values` in degrees, that function's error
    # named `polygons_sf` and said to assign again, where the caller passed
    # `values` and asked for no assignment; it is raised again in this
    # function's words, with the rows of `values`.
    answered <- .answer_for_classed("spatialkit_unassigned")
    # A row that function's move cannot place in full is named as a row of
    # `newdata` or of `values`, in this function's words.
    in_words <- .unplaced_in_words_of("cell_values_at", list(
      features_sf = list(arg = "newdata", at = live, n = nrow(newdata)),
      polygons_sf = list(arg = "values", at = which(has_id), n = nrow(values))))
    held <- tryCatch(
      assign_features_to_polygons(feat, cells_at, polygon_id_col = id_col,
                                  keep_unassigned = TRUE, quiet = TRUE),
      spatialkit_cells_degenerate = function(e)
        .raise_cells_degenerate(
          e$parent, which(has_id)[e$rows], e$reasons, e$n, "cell_values_at", "`values`",
          "the placement of the locations in its polygons",
          "call cell_values_at() again; the locations are then placed in that CRS",
          no_crs = is.na(sf::st_crs(cells_at)),
          of = if (all(has_id)) NULL
               else sprintf("the %d polygons of `values` that carry an ID", e$n),
          s2_forced = isTRUE(e$s2_forced)),
      finally = { answered(); in_words() })
    if (nrow(held) != length(live))
      stop("cell_values_at(): the assignment returned ", nrow(held), " rows for ",
           length(live), " locations.", call. = FALSE)
    cell <- .id_as_character(held[[id_col]])
  }

  # ---- 5 and 6. the nearest scored row, and how far it is ----------------------
  near <- if (length(live)) .values_at_nearest(qx, qy, ux, uy, use_fnn) else integer(0)
  dist <- sqrt((qx - ux[near])^2 + (qy - uy[near])^2)
  spacing <- NA_real_
  if (U > 1L) {
    other   <- .nearest_location_search(cbind(ux, uy), seq_len(U), use_fnn,
                                        caller = "cell_values_at")
    spacing <- stats::median(sqrt((ux - ux[other])^2 + (uy - uy[other])^2))
  }

  # ---- 4 and 5. the value, the cell's own or the nearest scored row's ----------
  value_ids <- .id_as_character(values[[id_col]])
  val <- as.numeric(values[[cols$value]])
  row_of <- function(id) match(id, value_ids, incomparables = NA)
  # Filled: no cell, or a cell with no value in `values` and no scored row.
  # A cell that holds a scored row keeps what `values` has for it, be it NA.
  filled <- is.na(val[row_of(cell)]) & !(cell %in% .id_as_character(cells))
  from   <- ifelse(filled, u_cell[near], NA_character_)
  taken  <- row_of(ifelse(filled, from, cell))

  # ---- the frame: one row per row of `newdata` ---------------------------------
  whole <- function(x, na) { out <- rep(na, m); out[live] <- x; out }
  ids   <- .values_at_ids(c(whole(cell, NA_character_), whole(from, NA_character_)),
                          values[[id_col]])
  has_interval <- !is.null(cols$lo)
  out <- data.frame(id = ids[seq_len(m)],
                    value = whole(val[taken], NA_real_),
                    estimate = whole(rep(cols$estimate, length(live)), NA_character_),
                    stringsAsFactors = FALSE)
  if (has_interval) {
    out$obs_lo <- whole(as.numeric(values[[cols$lo]])[taken], NA_real_)
    out$obs_hi <- whole(as.numeric(values[[cols$hi]])[taken], NA_real_)
  }
  out$filled       <- whole(filled, NA)
  out$filled_from  <- ids[m + seq_len(m)]
  out$dist_nearest <- whole(dist, NA_real_)
  out$dist_ratio   <- whole(dist / spacing, NA_real_)
  names(out)[1L] <- id_col

  obs_level <- if (!has_interval) NULL
               else if (is.list(pooled) && is.numeric(pooled$obs_level) &&
                        length(pooled$obs_level) == 1L) pooled$obs_level
               else NA_real_
  attr(out, "values_at") <- structure(
    list(assignment = if (by_seeds) "seeds" else "polygons",
         crs        = crs,
         column     = response_var,
         estimate   = cols$estimate,
         obs_level  = obs_level,
         n          = n_scored,
         locations  = U,
         spacing    = spacing,
         filled     = sum(filled),
         count_rule = rule),
    class = "spatialkit_values_at")
  out
}


#' @export
print.spatialkit_values_at <- function(x, ...) {
  label  <- function(name) sprintf("  %-12s: ", name)
  indent <- strrep(" ", 16L)
  count  <- function(k, what)
    sprintf("%s %s%s", format(k), what, if (isTRUE(k == 1L)) "" else "s")
  cat(sprintf("Cell values at other locations: %s, the %s\n", x$column,
              if (identical(x$estimate, "pooled")) "pooled value" else "plain mean"))
  cat(label("cell"),
      if (identical(x$assignment, "seeds"))
        "of the nearest seed (the Voronoi cell before its clip to the cover)"
      else "the polygon of `values` that holds the location",
      "\n", sep = "")
  if (!is.null(x$obs_level))
    cat(label("interval"),
        if (is.numeric(x$obs_level) && length(x$obs_level) == 1L && !is.na(x$obs_level))
          paste0(.level_text(x$obs_level), "% ")
        else "",
        "for ONE OBSERVATION (obs_lo, obs_hi), centred on the value\n", sep = "")
  crs <- .fold_crs_label(x$crs)
  cat(label("scored rows"), count(x$n, "row"), " at ", count(x$locations, "location"),
      if (is.na(crs)) ", coordinates without a CRS" else paste0(", measured in ", crs),
      "\n", sep = "")
  cat(label("spacing"),
      if (is.na(x$spacing))
        "not available: the scored rows sit on one location, so dist_ratio is NA"
      else paste0(format(signif(x$spacing, 4)), ", the median distance from a scored ",
                  "location to the\n", indent, "nearest other; dist_ratio is ",
                  "dist_nearest over it"),
      "\n", sep = "")
  cat(label("filled"),
      if (isTRUE(x$filled == 0L)) "no location"
      else paste0(count(x$filled, "location"), if (isTRUE(x$filled == 1L)) " has" else " have",
                  " no cell with a value and ",
                  if (isTRUE(x$filled == 1L)) "takes" else "take", " that of\n", indent,
                  "the cell of the nearest scored row (filled_from)"),
      "\n", sep = "")
  rule <- x$count_rule
  if (is.list(rule) && length(rule$cells) == 1L && length(rule$rule) == 1L)
    cat(label("count"), count(rule$cells, "cell"), ", set by ", rule$rule,
        " (the summary's record, in `count_rule`)\n", sep = "")
  if (!is.null(x$obs_level))
    cat("Away from the observations no interval here is calibrated.\n")
  invisible(x)
}
