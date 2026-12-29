# -----------------------------------------------------------------------------
# CRS handling shared by the tessellation builders
# -----------------------------------------------------------------------------

#' Give a CRS-less points layer or boundary the other one's CRS
#'
#' When exactly one of the two has a CRS, the other is interpreted from it
#' the way harmonize_crs() does, warning either way: coordinates that look
#' like lon/lat are taken as EPSG:4326 and reprojected, anything else is
#' stamped.  Before this, the builders handed sf two layers in different CRSs
#' and every method stopped with sf's bare "st_crs(x) == st_crs(y) is not
#' TRUE": UTM points read from a CSV with a UTM boundary, or projected points
#' with a boundary read from a file that lost its .prj.  A CRS-less points
#' layer that does not look like lon/lat cannot be put in a GEOGRAPHIC
#' boundary's CRS (stamping degrees onto UTM numbers is wrong), so that is
#' refused with a message that says what to do.  The mirror case, a CRS-less
#' boundary given with points in a GEOGRAPHIC CRS, is read in that CRS when
#' its coordinates fit the lon/lat envelope and refused otherwise (see
#' .crsless_boundary_as_lonlat()); the builders settle it before they project
#' the points, so the boundary is read in the points' own CRS and not in the
#' projected one picked for them.
#'
#' @param points,boundary sf layers; \code{boundary} may be \code{NULL}.
#' @param caller Function name for the messages.
#' @return A list with \code{points} and \code{boundary}.
#' @keywords internal
#' @noRd
.resolve_crsless_pair <- function(points, boundary, caller) {
  if (is.null(boundary)) return(list(points = points, boundary = boundary))
  pcrs <- sf::st_crs(points)
  bcrs <- sf::st_crs(boundary)
  if (is.na(bcrs) && !is.na(pcrs)) {
    boundary <- if (isTRUE(sf::st_is_longlat(pcrs)))
      .crsless_boundary_as_lonlat(boundary, pcrs, caller)
    else
      .transform_or_stamp(boundary, pcrs, "boundary", caller)
  } else if (is.na(pcrs) && !is.na(bcrs)) {
    if (isTRUE(sf::st_is_longlat(bcrs)) && !isTRUE(.looks_like_lonlat(points)$lonlat))
      stop(sprintf(paste0(
        "%s(): `points_sf` has no CRS and its coordinates do not look like ",
        "lon/lat, but `boundary` is in a geographic CRS (%s), so the two ",
        "cannot be placed in one space. Set the CRS of `points_sf` with ",
        "sf::st_crs(), or pass a boundary in the points' own projected CRS."),
        caller, .fold_crs_label(bcrs)), call. = FALSE)
    points <- .transform_or_stamp(points, bcrs, "points_sf", caller)
    attr(points, "crs_assumed") <- NULL
  }
  list(points = points, boundary = boundary)
}


#' Read a CRS-less boundary in the lon/lat CRS of the points it came with
#'
#' The points are in (or were taken as) a geographic CRS, so a CRS-less
#' boundary given with them is in degrees too if it can be: when its
#' bounding box fits the lon/lat envelope it is given the points' CRS.  The
#' full lon/lat heuristic is not asked, because the points settle what
#' .looks_like_lonlat() has to guess: a one-degree tile with integer corners
#' fails that heuristic, and was stamped with the UTM zone picked for the
#' points instead, which read it as a one-metre square (every point outside
#' it, all 50 indexed NA).  A boundary outside the envelope is in some other
#' unit, and the CRS it is in cannot be known: stamping the points' projected
#' working CRS on it was right only when that zone happened to be the user's.
#' That, and stamping degrees on it (a metre polygon then transformed to
#' nothing and was refused as "not polygonal"), are refused with an error
#' naming both layers.  The box is the one \code{.looks_like_lonlat()} reads,
#' over the coordinates that have a location; a boundary with no such
#' coordinate is refused too.
#'
#' @param boundary CRS-less sf/sfc polygon layer.
#' @param crs_ll The points' geographic \code{sf::crs}.
#' @param caller Function name for the messages.
#' @param assumed Logical; the points had no CRS either and were taken as
#'   lon/lat.  The boundary is then given the same assumption without a
#'   warning of its own (the points' warning names it), as before.
#' @return \code{boundary} with \code{crs_ll} set.
#' @keywords internal
#' @noRd
.crsless_boundary_as_lonlat <- function(boundary, crs_ll, caller, assumed = FALSE) {
  bb <- .looks_like_lonlat(boundary)$bb
  pts_txt <- if (assumed) "has no CRS either and was taken as lon/lat (EPSG:4326)"
             else sprintf("is in a geographic CRS (%s)", .fold_crs_label(crs_ll))
  # No box: no coordinate of the boundary has a location (it has no rows, or
  # each coordinate is not finite or lies beyond 1e150).  Read as inside the
  # envelope, such a boundary was given the points' CRS in silence, and one
  # in metres with a single infinite vertex with it.
  if (is.null(bb))
    stop(sprintf(paste0(
      "%s(): `boundary` has no CRS and no coordinate that is finite and within ",
      "1e150, so it cannot be read as lon/lat beside `points_sf`, which %s. ",
      "Pass a boundary with coordinates that are finite and within 1e150, ",
      "or set its CRS with sf::st_crs()."),
      caller, pts_txt), call. = FALSE)
  in_env <- bb[["xmin"]] >= -180 && bb[["xmax"]] <= 180 &&
            bb[["ymin"]] >= -90  && bb[["ymax"]] <= 90
  if (!in_env)
    stop(sprintf(paste0(
      "%s(): `boundary` has no CRS and its coordinates (xmin=%.6g, xmax=%.6g, ",
      "ymin=%.6g, ymax=%.6g) are not lon/lat, but `points_sf` %s, so the two ",
      "cannot be placed in one space. Set the CRS of `boundary`%s with ",
      "sf::st_crs()."),
      caller, bb[["xmin"]], bb[["xmax"]], bb[["ymin"]], bb[["ymax"]], pts_txt,
      if (assumed) " and of `points_sf`" else ""),
      call. = FALSE)
  if (!assumed)
    .warn_and_log(paste0(
      "%s(): `boundary` has no CRS; its coordinates look like lon/lat (they fit ",
      "the lon/lat envelope: xmin=%.2f, xmax=%.2f, ymin=%.2f, ymax=%.2f) and ",
      "`points_sf` is in %s, so the boundary is taken to be in that CRS. Set ",
      "the boundary's CRS explicitly with sf::st_crs() to suppress this."),
      caller, bb[["xmin"]], bb[["xmax"]], bb[["ymin"]], bb[["ymax"]],
      .fold_crs_label(crs_ll))
  sf::st_set_crs(boundary, crs_ll)
}


#' Refuse a `boundary` that is not an sf/sfc layer, naming a tessellation
#'
#' A whole build_tessellation() result passed as `boundary` got a warning
#' about stamping a CRS followed by sf's bare "no applicable method for
#' 'st_crs<-' applied to an object of class \"list\"".  .assert_sf() already
#' recognises that list elsewhere; say the same here.
#'
#' @param boundary The argument (may be \code{NULL}).
#' @param caller Function name for the message.
#' @param label Argument name for the message.
#' @param what The kind of layer, for the message.
#' @keywords internal
#' @noRd
.check_boundary_arg <- function(boundary, caller, label = "boundary",
                                what = "polygon") {
  if (is.null(boundary) || inherits(boundary, c("sf", "sfc"))) return(invisible())
  stop(sprintf("%s(): `%s` must be an sf or sfc %s layer%s.", caller, label, what,
               .tess_hint(boundary, "$boundary")),
       call. = FALSE)
}

#' The ".assert_sf()" hint for a whole build_tessellation() result
#' @param x The argument.
#' @param slot The component to name ("$cells" or "$boundary").
#' @return The hint, with a leading space, or "".
#' @keywords internal
#' @noRd
.tess_hint <- function(x, slot = "$cells") {
  if (!inherits(x, c("sf", "sfc")) && is.list(x) && !is.null(x$cells))
    sprintf(" (this looks like a build_tessellation() result; pass its `%s`)", slot)
  else ""
}


#' Is `crs` a geographic (lon/lat) CRS?
#' @keywords internal
#' @noRd
.is_geographic_crs <- function(crs) {
  cc <- tryCatch(sf::st_crs(crs), error = function(e) sf::NA_crs_)
  !is.na(cc) && isTRUE(sf::st_is_longlat(cc))
}


#' Return a layer built in a projected CRS in the geographic CRS asked for
#'
#' A geographic \code{crs} names the CRS a tessellation is returned in; the
#' cells are built in metres (see build_tessellation()).  Long edges are
#' densified first, to a hundredth of the layer's extent, so a straight edge
#' in the working projection keeps its course in lon/lat instead of being
#' read as a great circle between its two ends.
#'
#' @param x sf layer (or \code{NULL}).
#' @param crs_out The geographic \code{sf::crs}, or \code{NULL} for no change.
#' @keywords internal
#' @noRd
.to_output_crs <- function(x, crs_out) {
  if (is.null(x) || is.null(crs_out)) return(x)
  bb  <- sf::st_bbox(x)
  ext <- max(as.numeric(bb["xmax"] - bb["xmin"]), as.numeric(bb["ymax"] - bb["ymin"]))
  if (is.finite(ext) && ext > 0) x <- sf::st_segmentize(x, dfMaxLength = ext / 100)
  sf::st_transform(x, crs_out)
}


#' Which centre of a record each point is
#'
#' @param pts Points, in the working CRS.
#' @param rec Their record of the count, or \code{NULL}.
#' @return For each centre the row of \code{pts} that is it, when the record
#'   sits beside the centres a profile scored (\code{.scored_centres()}),
#'   \code{pts} are in the record's CRS (or both have none), and the points
#'   are those centres (\code{.seeds_as_centres()}); \code{NULL} otherwise.
#' @keywords internal
#' @noRd
.centres_of_seeds <- function(pts, rec) {
  cen <- .scored_centres(rec)
  if (is.null(cen) || nrow(pts) != nrow(cen)) return(NULL)
  crs <- sf::st_crs(pts)
  if (is.na(crs) != is.na(rec$crs) || (!is.na(crs) && !isTRUE(crs == rec$crs))) return(NULL)
  if (!all(sf::st_geometry_type(pts, by_geometry = TRUE) == "POINT")) return(NULL)
  .seeds_as_centres(unname(sf::st_coordinates(pts)[, 1:2, drop = FALSE]), cen)
}


#' Seeds moved onto the centres they stand for
#'
#' Seeds whose record sits beside the centres a profile scored
#' (\code{.scored_centres()}), in the record's CRS (or both without one),
#' and that are those centres (\code{.seeds_as_centres()}): each seed is
#' given the coordinates of its centre as the record holds them.  Seeds that
#' went through another CRS and back differ from them by the rounding of the
#' two transformations, a few millimetres at most, and the cells drawn on
#' them would put a point the same distance from two centres that far
#' inside one cell.
#'
#' @param pts The seeds, in the working CRS.
#' @param rec Their record of the count, or \code{NULL}.
#' @return \code{pts}, its rows, columns and order unchanged, with the
#'   centres' coordinates when the seeds are the centres; \code{pts} as it
#'   is otherwise.
#' @keywords internal
#' @noRd
.seeds_at_centres <- function(pts, rec) {
  of <- .centres_of_seeds(pts, rec)
  if (is.null(of)) return(pts)
  cen <- .scored_centres(rec)
  crs <- sf::st_crs(pts)
  xy  <- unname(sf::st_coordinates(pts)[, 1:2, drop = FALSE])
  at <- integer(nrow(cen))
  at[of] <- seq_len(nrow(cen))
  if (identical(xy, cen[at, , drop = FALSE])) return(pts)
  geom <- sf::st_geometry(sf::st_as_sf(data.frame(x = cen[at, 1L], y = cen[at, 2L]),
                                       coords = c("x", "y"), crs = crs))
  sf::st_set_geometry(pts, geom)
}


#' The record of a count, as a layer of seeds carries it
#'
#' Seeds fewer or more than the record's count are not the centres the
#' profile scored, whatever the record they carry says: a caller who cuts a
#' selection's seeds down (`sel$seeds[1:16, ]`) keeps its record, which
#' survives row subsetting.  Their record is read with `scored_cells =
#' FALSE`, as [get_voronoi_seeds()] (`method = "provided"`) marks such seeds,
#' so their cells are built as other seeds' are and do not claim to be the
#' cells the profile scored.
#'
#' @param x The seeds, as given.
#' @return The record (\code{.count_rule_get()}), with \code{scored_cells}
#'   \code{FALSE} when the number of rows of \code{x} differs from its
#'   \code{cells}; \code{NULL} when \code{x} carries none.
#' @keywords internal
#' @noRd
.seeds_count_rule <- function(x) {
  rec <- .count_rule_get(x)
  if (!is.null(rec) && !identical(nrow(x), as.integer(rec$cells)))
    rec$scored_cells <- FALSE
  rec
}


#' Keep the polygonal part of each clipped cell
#'
#' \code{st_intersection()} returns a GEOMETRYCOLLECTION for a cell whose
#' overlap with the boundary is an area plus a line or point where the cell
#' also touches the boundary from outside: on an L-shaped boundary, the cell
#' over the inner corner.  Keeping only POLYGON and MULTIPOLYGON rows dropped
#' such a cell whole, area and all, and every point in it was left with no
#' cell (ten of thirty points on a 4 x 4 L with cells of side 2).  Each
#' collection is replaced by its polygonal parts, one row per cell still; a
#' row with no area (a line or point only) and an empty row are dropped as
#' before.
#'
#' @param x sf layer of clipped cells.
#' @return \code{x} with every row POLYGON or MULTIPOLYGON and non-empty.
#' @keywords internal
#' @noRd
.keep_polygonal <- function(x) {
  g <- sf::st_geometry(x)
  if (!length(g)) return(x)
  gtypes <- as.character(sf::st_geometry_type(g, by_geometry = TRUE))
  gc <- which(gtypes == "GEOMETRYCOLLECTION")
  if (length(gc)) {
    geoms <- lapply(seq_along(g), function(i) g[[i]])
    for (i in gc) {
      # sf warns "x contains no geometries of specified type" for a
      # collection of lines and points whatever `warn` says; such a row is
      # dropped below, which is the point.
      parts <- suppressWarnings(sf::st_collection_extract(g[i], "POLYGON", warn = FALSE))
      parts <- parts[!sf::st_is_empty(parts)]
      if (!length(parts)) next
      geoms[[i]] <- if (length(parts) == 1L) parts[[1L]]
                    else sf::st_combine(parts)[[1L]]
      gtypes[i] <- if (length(parts) == 1L) "POLYGON" else "MULTIPOLYGON"
    }
    sf::st_geometry(x) <- sf::st_sfc(geoms, crs = sf::st_crs(g))
  }
  keep <- gtypes %in% c("POLYGON", "MULTIPOLYGON") & !sf::st_is_empty(x)
  x[keep, , drop = FALSE]
}


# -----------------------------------------------------------------------------
# Cover: the ground the cells of a seeded tessellation have to hold
# -----------------------------------------------------------------------------
#
# Voronoi cells built with no boundary are clipped to the convex hull of their
# generators, grown by 2% of its diagonal.  That is right when the generators
# are the observations.  When they are seeds (k-means centres, random points in
# a boundary, the centres a resolution profile scored) the seeds lie inside
# the data, so the cells stopped short of it: 3,000 uniform points lost 72% of
# their rows to assign_features_to_polygons() at 4 seeds, 25% at 25 and 4% at
# 100, and the route build_tessellation()'s own warnings prescribe (profile,
# selection, seeds, cells) lost 15% at 41 cells, with no condition raised.
# The rows lost are the edge of the study area, so the cell means moved too.
#
# The seeders therefore attach the ground the seeds stand for as
# attr(seeds, "cover"): the boundary they were drawn in, or the convex hull of
# the points they were clustered from.  create_voronoi_polygons() derives its
# default boundary from that (or from a `cover` argument) instead of from the
# seeds' own hull.

#' The cover of a layer, as geometry in the layer's own CRS
#'
#' For a polygon layer, its polygons as they are; for anything else (points),
#' the planar convex hull of the coordinates as given, which is a POINT or a
#' LINESTRING when they have no area.  The hull is taken on the bare numbers,
#' CRS set aside, and the layer's CRS is set on it after: the question is
#' which coordinates it has to hold, and sf would otherwise build a spherical
#' hull for lon/lat.  \code{.cover_follow()} moves the cover into the cells'
#' CRS with its edges read as straight lines in these coordinates.  The edges
#' of a spherical hull are great circles, which bow toward the pole, so read
#' that way they leave out points near a long edge (of 800 points over the
#' conterminous United States one fell in no cell at 44 and at 178 seeds).
#' Round a pole the spherical hull, read so, is a thin band that holds none
#' of the seeds, and round the globe it is the full sphere; the builders set
#' either aside.
#'
#' For lon/lat points the hull is taken on their longitudes from -180 to 180
#' or from 0 to 360, whichever spans fewer degrees, unless they span no more
#' as given (see \code{.lon_narrowest()}): points on both sides of 180
#' degrees get the hull of their longitudes from 0 to 360 (-170 as 190), so
#' its longitudes run past 180.  Taken from -180 to 180, the hull of such
#' points ran the long way round the globe, and moved into a projection
#' centred on the points, as the CRS chosen for them is, it no longer held
#' them: of 600 points between 170 E and 170 W and 45 S and 45 N, 32 fell in
#' no cell at 10 seeds, in cells more than ten times the area of the points'
#' hull.
#'
#' @param x An sf or sfc layer, or \code{NULL}.
#' @return An sfc in the CRS of \code{x}, or \code{NULL} when \code{x} is not
#'   a layer or holds no usable geometry.
#' @keywords internal
#' @noRd
.cover_of <- function(x) {
  if (is.null(x) || !inherits(x, c("sf", "sfc"))) return(NULL)
  g <- sf::st_geometry(x)
  g <- g[!sf::st_is_empty(g)]
  if (!length(g)) return(NULL)
  types <- as.character(sf::st_geometry_type(g, by_geometry = TRUE))
  if (all(types %in% c("POLYGON", "MULTIPOLYGON"))) return(g)
  xy <- sf::st_coordinates(g)
  if (ncol(xy) < 2L) return(NULL)
  xy <- xy[is.finite(xy[, 1L]) & is.finite(xy[, 2L]), 1:2, drop = FALSE]
  if (!nrow(xy)) return(NULL)
  if (isTRUE(sf::st_is_longlat(g))) xy[, 1L] <- .lon_narrowest(xy[, 1L])
  sf::st_set_crs(sf::st_convex_hull(sf::st_sfc(sf::st_multipoint(unname(xy)))),
                 sf::st_crs(g))
}


#' Longitudes as given, or from -180 to 180 or 0 to 360, whichever spans least
#'
#' A hull in degrees runs from the least longitude to the greatest.  Points
#' on both sides of 180 degrees given from -180 to 180 span nearly 360
#' degrees, the long way round; from 0 to 360 (-170 as 190) they span the
#' short way.  Longitudes that span no more as given than either
#' way are returned as given, so 0 to 360 longitudes over the Pacific stay as
#' they are; otherwise the narrower of the two, -180 to 180 on a tie.  Both
#' stay within -180 to 360, the longitudes \code{sf::st_is_longlat()} takes
#' without a warning.
#'
#' @param lon Finite longitudes in degrees.
#' @return \code{lon}, as given or moved by multiples of 360.
#' @keywords internal
#' @noRd
.lon_narrowest <- function(lon) {
  w180 <- ((lon + 180) %% 360) - 180
  w360 <- lon %% 360
  span <- function(x) max(x) - min(x)
  if (span(lon) <= min(span(w180), span(w360)) + 1e-9) return(lon)
  if (span(w360) < span(w180) - 1e-9) w360 else w180
}


#' Put a cover in the CRS its generators are now in
#'
#' The cover came with the generators (as an attribute of the seeds, or as
#' the `cover` argument), and the builders then project, stamp or transform
#' the generators.  This moves the cover the same way.
#' \itemize{
#'   \item A cover with no CRS is read in the coordinates of the generators
#'     as they arrived: a cover the seeders attached was built there, and a
#'     `cover` argument is documented so.  When the generators had no CRS
#'     either and have one now, they were either stamped as they were or
#'     taken as lon/lat and projected; which, is read off whether their
#'     coordinates moved, and the cover is given the same reading.
#'   \item When the generators are still in an unnamed planar space, so is
#'     the cover, whatever CRS it carried.
#'   \item When both have a CRS and they differ, the cover is transformed,
#'     with \code{.transform_keep_unlocated()}: a row with a coordinate that
#'     is not finite or lies beyond 1e150, read as given, comes back empty,
#'     never as the rest of the feature or at the finite place a move from
#'     another projected CRS gives it.  A
#'     polygon or hull gets vertices along its edges first (in its own
#'     coordinates, a two-hundredth of its extent apart), because a straight
#'     edge in one CRS is not straight in another: across the conterminous
#'     United States the middle of a lon/lat hull's northern edge would
#'     otherwise sit hundreds of kilometres inside the points it was drawn
#'     round, once projected.
#'   \item A lon/lat cover whose longitudes run past 180 degrees (the hull
#'     \code{.cover_of()} takes of points on both sides of 180) goes into a
#'     CRS that joins the two sides of 180 as it is.  A CRS that splits the
#'     map there, as Web Mercator (the CRS for points spread round the globe)
#'     does, would send the part past 180 to the far side of the map and
#'     draw its edges across it, so the cover is cut at 180 first and that
#'     part moved back by 360 degrees: it arrives in two pieces, one at each
#'     side of the map, as the points do.  The cut comes before the vertices
#'     are added, so the edges along 180 get them as well.
#' }
#'
#' A row of the cover with a location that the working CRS cannot place in
#' full comes back empty, or without the vertices it cannot place, and a
#' warning of class \code{"spatialkit_rows_unplaced"} names it in the words
#' of \code{caller} (\code{.warn_rows_unplaced()}).
#'
#' @param cover sfc geometry of the cover.
#' @param pts_in The generators as the calling function received them.
#' @param pts_now The generators in the working CRS.
#' @param caller The function the user called, for the warning.
#' @param label The cover as the warning names it.
#' @return The cover as an sfc in the CRS of \code{pts_now}.
#' @keywords internal
#' @noRd
.cover_follow <- function(cover, pts_in, pts_now, caller = "spatialkit",
                          label = "`cover`") {
  g <- sf::st_geometry(cover)
  crs_in <- sf::st_crs(pts_in); crs_now <- sf::st_crs(pts_now)
  if (is.na(sf::st_crs(g))) {
    if (!is.na(crs_in)) {
      g <- sf::st_set_crs(g, crs_in)
    } else if (!is.na(crs_now)) {
      b0 <- unname(as.numeric(sf::st_bbox(pts_in)))
      b1 <- unname(as.numeric(sf::st_bbox(pts_now)))
      moved <- !isTRUE(all.equal(b0, b1))
      g <- sf::st_set_crs(g, if (moved) sf::st_crs(4326) else crs_now)
    }
  }
  if (is.na(crs_now)) return(sf::st_set_crs(g, NA))
  if (sf::st_crs(g) == crs_now) return(g)
  types <- as.character(sf::st_geometry_type(g, by_geometry = TRUE))
  if (!all(types %in% c("POINT", "MULTIPOINT"))) {
    bb  <- sf::st_bbox(g)
    ext <- max(as.numeric(bb[["xmax"]] - bb[["xmin"]]),
               as.numeric(bb[["ymax"]] - bb[["ymin"]]))
    # Cut before the vertices are added, so the edges the cut makes along
    # 180 get them too: in Mollweide or Equal Earth the 180th meridian is a
    # curve, and an edge along it with no vertices but its two ends is a
    # chord that leaves out the points near 180.
    if (isTRUE(sf::st_is_longlat(g)) && isTRUE(bb[["xmax"]] > 180) &&
        !.joins_across_180(sf::st_crs(g), crs_now, c(bb[["ymin"]], bb[["ymax"]])))
      g <- .cut_at_180(g)
    if (is.finite(ext) && ext > 0) {
      crs_g <- sf::st_crs(g)
      g <- sf::st_set_crs(sf::st_segmentize(sf::st_set_crs(g, NA),
                                            dfMaxLength = ext / 200), crs_g)
    }
  }
  out <- .transform_keep_unlocated(g, crs_now)
  .warn_rows_unplaced(g, out, caller = caller, arg = "cover", label = label,
                      remedy = .UNPLACED_REMEDY)
  out
}


#' Does a CRS join the two sides of the 180th meridian?
#'
#' A projection centred on the data, or on a pole, puts (180, lat) and
#' (-180, lat) at one point; Web Mercator and the other world maps centred
#' on the prime meridian put them at the two sides of the map.  Tested at
#' the cover's lowest, middle and highest latitudes (kept 1 degree off the
#' poles): joined where the two points land closer than a millionth of the
#' length of one degree of the parallel there.
#'
#' @param crs_ll The geographic CRS of the cover.
#' @param crs The CRS the cover goes to.
#' @param lat The cover's lowest and highest latitudes.
#' @return \code{TRUE} or \code{FALSE}; \code{FALSE} when the points cannot
#'   be moved there.
#' @keywords internal
#' @noRd
.joins_across_180 <- function(crs_ll, crs, lat) {
  lat <- pmin(pmax(c(lat, mean(lat)), -89), 89)
  if (!all(is.finite(lat))) return(FALSE)
  at <- function(lon) lapply(lat, function(p) sf::st_point(c(lon, p)))
  xy <- tryCatch(sf::st_coordinates(sf::st_transform(
    sf::st_sfc(c(at(180), at(-180), at(179)), crs = crs_ll), crs))[, 1:2, drop = FALSE],
    error = function(e) NULL)
  if (is.null(xy) || !all(is.finite(xy))) return(FALSE)
  i <- seq_along(lat)
  apart <- function(a, b) sqrt(rowSums((xy[a, , drop = FALSE] - xy[b, , drop = FALSE])^2))
  degree <- apart(i, 2L * length(lat) + i)
  all(degree > 0 & apart(i, length(lat) + i) <= 1e-6 * degree)
}


#' Cut a lon/lat cover at 180 degrees and move the part past it back by 360
#'
#' @param g An sfc in a geographic CRS whose longitudes run past 180.
#' @return An sfc in the same CRS: the part of \code{g} up to 180 as it
#'   was, and the part past 180 moved back by 360 degrees.
#' @keywords internal
#' @noRd
.cut_at_180 <- function(g) {
  crs_g <- sf::st_crs(g)
  h  <- sf::st_union(sf::st_set_crs(g, NA))
  bb <- sf::st_bbox(h)
  dim0 <- max(sf::st_dimension(h), na.rm = TRUE)
  box <- function(x0, x1) sf::st_as_sfc(sf::st_bbox(c(
    xmin = x0, ymin = bb[["ymin"]] - 1, xmax = x1, ymax = bb[["ymax"]] + 1)))
  side <- function(x) {
    x <- x[!sf::st_is_empty(x)]
    if (length(x) && any(sf::st_geometry_type(x) == "GEOMETRYCOLLECTION"))
      x <- suppressWarnings(sf::st_collection_extract(
        x, c("POINT", "LINESTRING", "POLYGON")[dim0 + 1L]))
    x[sf::st_dimension(x) == dim0]
  }
  near <- side(sf::st_intersection(h, box(min(bb[["xmin"]], 180) - 1, 180)))
  far  <- side(sf::st_intersection(h, box(180, bb[["xmax"]] + 1)))
  if (length(far)) far <- far - c(360, 0)
  sf::st_set_crs(sf::st_union(c(near, far)), crs_g)
}


#' The margin a Voronoi frame grows by
#'
#' 2 percent of the diagonal of the generators' hull or of the cover, with
#' no floor in the units of the CRS (as \code{.edge_tol()}): a floor of 1
#' unit grew a 500 m layer in a kilometre CRS by 20 m where it grows by
#' 15.9 m in metres, and its edge cells took another shape.  A diagonal of
#' 0 (one location) has no size to take 2 percent of; its hull, a point,
#' is grown by 0.02 units as before, so the cells keep an area.
#'
#' @param diag The diagonal, in the units of the CRS.
#' @return A distance in the units of the CRS; not finite when \code{diag}
#'   is not.
#' @keywords internal
#' @noRd
.voronoi_grow <- function(diag) {
  if (isTRUE(diag == 0)) 0.02 else 0.02 * diag
}


#' The boundary a cover gives, in the working CRS
#'
#' The cover's convex hull (points) or its polygons, grown by 2 percent of
#' its diagonal, the margin a hull of the generators themselves gets.  The
#' margin is what keeps every observation inside after the cover has been
#' through a CRS change; an unbuffered hull built in the cover's CRS and
#' used in the seeds' can leave observations outside.  Generators the cover does not hold keep their ground: their hull
#' is added, so the cells are never smaller than the ones the generators'
#' own hull gave.
#'
#' @param cover The cover as an sfc in the CRS of \code{pts}.
#' @param pts The generators in the working CRS.
#' @return A one-row sf polygon layer, or \code{NULL} when the cover gives no
#'   usable polygon; \code{attr(, "none_inside")} is \code{TRUE} when the
#'   cover held none of the generators and was set aside for that.
#' @keywords internal
#' @noRd
.cover_boundary <- function(cover, pts) {
  build <- function() {
    g <- cover[!sf::st_is_empty(cover)]
    if (!length(g)) return(NULL)
    types <- as.character(sf::st_geometry_type(g, by_geometry = TRUE))
    u <- if (all(types %in% c("POLYGON", "MULTIPOLYGON")))
      sf::st_union(.safe_make_valid(g))
    else sf::st_convex_hull(sf::st_combine(g))
    # 2% of the diagonal with no floor in the units of the CRS (.voronoi_grow()).
    grow_of <- function(x) {
      bb <- sf::st_bbox(x)
      .voronoi_grow(sqrt(as.numeric(bb[["xmax"]] - bb[["xmin"]])^2 +
                         as.numeric(bb[["ymax"]] - bb[["ymin"]])^2))
    }
    grow <- grow_of(u)
    if (!is.finite(grow)) return(NULL)
    gp <- sf::st_geometry(pts)
    gp <- gp[!sf::st_is_empty(gp)]
    # Judged against the grown cover, so a generator on its edge is inside.
    inside <- lengths(sf::st_intersects(
      gp, suppressWarnings(sf::st_buffer(u, dist = grow)))) > 0L
    if (length(gp) && !any(inside)) return(structure(list(), none_inside = TRUE))
    if (!all(inside)) {
      u    <- sf::st_union(c(u, sf::st_convex_hull(sf::st_combine(gp))))
      grow <- grow_of(u)
    }
    b <- .safe_make_valid(suppressWarnings(sf::st_buffer(u, dist = grow)))
    b <- sf::st_sf(geometry = sf::st_sfc(sf::st_union(b)[[1L]], crs = sf::st_crs(pts)))
    ok <- nrow(b) == 1L && !sf::st_is_empty(b) &&
      as.character(sf::st_geometry_type(b)) %in% c("POLYGON", "MULTIPOLYGON") &&
      isTRUE(suppressWarnings(as.numeric(sf::st_area(sf::st_set_crs(b, NA)))) > 0)
    if (ok) b else NULL
  }
  tryCatch(build(), error = function(e) NULL)
}


#' Does this layer look like seeds placed inside some other data?
#'
#' \code{get_voronoi_seeds()}, \code{voronoi_seeds_kmeans()} and
#' \code{voronoi_seeds_random()} return \code{seed_id} and \code{method}
#' columns, and the k-means route adds \code{attr(, "kmeans")} or
#' \code{attr(, "n_from")}.  Only k-means and random seeds count: they are
#' placed inside a cloud or a boundary by construction.  Seeds a caller
#' provided (\code{method = "provided"}) may be the observation sites
#' themselves, whose own hull is the right boundary.
#' @keywords internal
#' @noRd
.looks_like_seeds <- function(x) {
  if (!is.null(attr(x, "kmeans", exact = TRUE)) ||
      !is.null(attr(x, "n_from", exact = TRUE))) return(TRUE)
  if (!inherits(x, "sf") || !all(c("seed_id", "method") %in% names(x))) return(FALSE)
  m <- x[["method"]]
  is.character(m) && length(m) > 0L && all(m %in% c("kmeans", "random"))
}


#' Is this layer seeds, each of which stands for the cell it generates?
#'
#' The question \code{create_voronoi_polygons()} asks before it fills
#' \code{index}.  A seed stands for its cell: a k-means seed outside a
#' boundary that is not convex (a mean of observations around a bay) still
#' has a cell, the part of the study area nearer it than any other seed, and
#' \code{index} gives it that cell.  An observation outside the boundary
#' lies outside the study area, and \code{index} gives it \code{NA}.  The
#' points are seeds when a seeding function returned them (columns
#' \code{seed_id} and \code{method}, all \code{"kmeans"}, \code{"random"}
#' or \code{"provided"}, or one of the attributes the seeding functions set:
#' \code{"kmeans"}, \code{"n_from"} or \code{"cover"}), when they carry the
#' record of a count and are its seeds (a \code{seed_id} column, or the
#' centres the record holds), or when a \code{cover} is passed with them,
#' which is given for seeds.  The record alone does not make seeds:
#' \code{assign_features_to_polygons()} puts the cells' record on the
#' observations it returns.
#'
#' @param x The points, as they arrived.
#' @param cover The \code{cover} argument, or \code{NULL}.
#' @param pts The points in the working CRS, where they are compared with
#'   the centres of their record.
#' @keywords internal
#' @noRd
.seed_layer <- function(x, cover = NULL, pts = x) {
  if (!is.null(cover) || .looks_like_seeds(x)) return(TRUE)
  if (inherits(attr(x, "cover", exact = TRUE), c("sf", "sfc"))) return(TRUE)
  rec <- .count_rule_get(x)
  if (!is.null(rec) && (inherits(x, "sf") && "seed_id" %in% names(x) ||
                        !is.null(.centres_of_seeds(pts, rec))))
    return(TRUE)
  if (!inherits(x, "sf") || !all(c("seed_id", "method") %in% names(x))) return(FALSE)
  m <- x[["method"]]
  is.character(m) && length(m) > 0L && all(m %in% c("kmeans", "random", "provided"))
}


#' Count the points of a `cover` argument that the cells do not hold
#'
#' Wherever `cover` does not size the cells it is only checked against them:
#' Voronoi cells built in a `boundary`, a grid (laid over the boundary) and
#' Delaunay triangles (which span the hull of the generators).  Polygon covers
#' are not checked.  The warning says what set the cells for the method that
#' ran, and what to change: the advice to leave `boundary` out so the cells
#' are built to hold `cover` is true of Voronoi cells only, and was given for
#' a grid, and for triangles built with no boundary at all.
#'
#' @param cover The `cover` argument (or \code{NULL}).
#' @param cells The cells, in the working CRS.
#' @param pts_in,pts_now The generators as received and in the working CRS.
#' @param caller Function name for the warning.
#' @param method The tessellation method the cells were built with.
#' @param clipped For \code{method = "triangles"}: were the triangles clipped
#'   to a boundary?
#' @return \code{NULL} when there is nothing to check, else the count.
#' @keywords internal
#' @noRd
.cover_points_outside <- function(cover, cells, pts_in, pts_now, caller,
                                  method = "voronoi", clipped = FALSE) {
  if (is.null(cover) || !inherits(cover, c("sf", "sfc"))) return(NULL)
  g <- sf::st_geometry(cover)
  types <- as.character(sf::st_geometry_type(g, by_geometry = TRUE))
  if (!length(g) || !all(types %in% c("POINT", "MULTIPOINT"))) return(NULL)
  g <- tryCatch(.cover_follow(g, pts_in, pts_now, caller = caller),
                error = function(e) NULL)
  if (is.null(g)) return(NULL)
  cells_cmp <- cells
  if (is.na(sf::st_crs(g)) != is.na(sf::st_crs(cells_cmp)))
    cells_cmp <- sf::st_set_crs(cells_cmp, sf::st_crs(g))
  idx <- .build_point_cell_index(sf::st_sf(geometry = g), cells_cmp, warn = FALSE,
                                 caller = caller)
  n_out <- sum(is.na(idx) & !sf::st_is_empty(g))
  if (n_out > 0L) {
    # What set the cells, and what would make them hold the cover, by method.
    why <- switch(
      method,
      voronoi   = "`boundary` sets the cells, and it does not hold them",
      triangles = if (isTRUE(clipped))
        paste0("the triangles span the convex hull of `points_sf`, clipped to ",
               "`boundary`, and that does not hold them")
      else "the triangles span the convex hull of `points_sf`, and it does not hold them",
      "the grid is laid over `boundary`, and it does not hold them")
    fix <- switch(
      method,
      voronoi   = paste0("Pass a boundary that holds the observations, or leave ",
                         "`boundary` out so the cells are built to hold `cover`"),
      triangles = paste0("`cover` sizes nothing for method = \"triangles\": use ",
                         "method = \"voronoi\" with no `boundary`, whose cells are ",
                         "built to hold `cover`, or triangulate points whose hull ",
                         "holds the observations"),
      paste0("`cover` sizes nothing for a grid: pass a boundary that holds the ",
             "observations"))
    .warn_classed("spatialkit_unassigned", paste0(
      "%s(): %d of the %d `cover` point(s) (%.1f%%) fall outside every cell: ",
      "%s. They will be left out by assign_features_to_polygons(). %s; ",
      "`params$cover_outside` records the count."),
      caller, n_out, length(g), 100 * n_out / length(g), why, fix,
      data = list(n = n_out, total = length(g)))
  }
  n_out
}


#' Project a lon/lat boundary for a grid of equal-area cells
#'
#' The CRS ensure_projected() picks for distances, unless that CRS distorts
#' areas across the boundary by more than \code{.area_error_tol}, in which
#' case the equal-area choice (\code{purpose = "area"}) is used.  A UTM zone
#' on a local extent is within a quarter of a percent and is kept, so local
#' grids are unchanged; Web Mercator over near-global extents (whole cells
#' differing five-fold in area) and a zone stretched past its width are not.
#' Projected input is returned as it is.  Used by create_grid_polygons() and
#' create_grid_polygons_cached(), so the two lay a grid in the same CRS, and
#' (through .equal_area_grid_crs()) by build_tessellation().
#'
#' @param boundary sf polygon layer.
#' @param caller Function name for the log line.
#' @keywords internal
#' @noRd
.project_for_grid <- function(boundary, caller = "create_grid_polygons") {
  crs0 <- sf::st_crs(boundary)
  boundary <- .follow_edges(boundary, NULL)
  proj <- .join_at_180(boundary, ensure_projected(boundary))
  if (is.na(crs0) && identical(attr(proj, "crs_assumed"), "EPSG:4326")) {
    ll   <- .follow_edges(sf::st_set_crs(boundary, 4326), NULL)
    proj <- .join_at_180(ll, ensure_projected(ll))
  }
  lonlat <- .is_longlat(boundary) ||
    (is.na(crs0) && identical(attr(proj, "crs_assumed"), "EPSG:4326"))
  if (!lonlat) return(proj)
  src <- if (is.na(crs0)) sf::st_set_crs(boundary, 4326) else boundary
  eq  <- .equal_area_grid_crs(proj, src, caller)
  if (is.null(eq)) return(proj)
  if (is.na(crs0)) attr(eq, "crs_assumed") <- "EPSG:4326"
  eq
}


#' The equal-area layer to lay a grid in, when the distance CRS will not do
#'
#' @param proj The boundary in the automatically chosen (distance) CRS.
#' @param src The same boundary in lon/lat.
#' @param caller Function name for the log line.
#' @param points The points the boundary goes with, for \code{.follow_edges()}.
#' @return \code{NULL} when the CRS of \code{proj} distorts areas across it by
#'   no more than \code{.area_error_tol}; otherwise \code{src} projected with
#'   \code{ensure_projected(purpose = "area")}, after a logged warning.
#' @keywords internal
#' @noRd
.equal_area_grid_crs <- function(proj, src, caller, points = NULL) {
  err <- .crs_area_error(proj, grid = TRUE)
  if (!is.finite(err) || err <= .area_error_tol) return(NULL)
  src <- .follow_edges(src, NULL, points)
  eq  <- .join_at_180(src, ensure_projected(src, purpose = "area"))
  .log_warn(paste0("%s(): %s distorts areas across this boundary by up to %.1f%%, ",
                   "so its cells would not be equal-area; laying the grid in %s ",
                   "(ensure_projected(purpose = \"area\")) instead. Pass `crs` ",
                   "to choose the CRS yourself."),
            caller, .fold_crs_label(proj), 100 * err, .fold_crs_label(eq))
  eq
}

# -----------------------------------------------------------------------------
# Clip Target
# -----------------------------------------------------------------------------

#' Build the area to tessellate within, from points or a boundary
#'
#' Builds the area that the hex and square cells of
#' [build_tessellation()] are clipped to.  With a `boundary` it is that
#' boundary, row for row; without one it is the axis-aligned bounding box of
#' `points_sf` in the working CRS.  Either can be buffered by `expand`.
#'
#' Use it to build the `boundary` that `method = "hex"` and `"square"`
#' require, to check that a study-area polygon contains the observations
#' before tessellating, or to pass the same envelope to
#' [create_voronoi_polygons()] and [create_grid_polygons()] so that two
#' tessellations of one dataset cover the same ground.
#'
#' It is not the target [build_tessellation()] derives on its own:
#' `method = "voronoi"` without a boundary clips to the convex hull of the
#' points (or of their `cover`, for seeds) buffered by 2 percent of its
#' diagonal, and there `expand` is always a distance.  A bounding box over a
#' non-rectangular point cloud includes corners with no data, so a hex or
#' square grid laid over it has cells that hold no points; pass the
#' study-area polygon when there is one.
#'
#' @section Points with no extent:
#' Points that all share one x or one y, or nearly so (the short side of
#' their bounding box below a millionth of the long side, or below about
#' 1.5e-154, a length whose square doubles cannot hold), get a small buffer
#' around them instead of a box.  When every point sits at one location, or
#' the share of their spread the buffer would take (5 percent, or a
#' fractional `expand`) is below that length, the box has no extent to take
#' a share of, and the target is a disk of radius 1 unit of the CRS around
#' it (1 m in a metre CRS, 1 km in a kilometre CRS), unless `expand` is 1 or
#' more, which is then the radius; the message says so.  Pass `boundary` for
#' a target of real size.
#'
#' @param points_sf An sf object with POINT/MULTIPOINT geometry. Points that
#'   mix XY and XYZ (or XYM), or that carry M, are read in x and y, since sf
#'   reads a layer in the dimension of its first geometry and GEOS refuses M.
#'   A point that is empty, or has a coordinate that is not finite or lies
#'   beyond 1e150, has no location and takes no part in the bounding box.
#'   With no `boundary`, points none of which has a location (as given, or
#'   after the move of lon/lat points into a projected CRS) are refused with
#'   an error that says so.
#'   Points that take the buffer, so far from the origin of their CRS that
#'   doubles there are spaced more than a millionth of the target's size
#'   apart (0.125 at 1e15, beside a disk of radius 1), give a buffer drawn
#'   at that rounding, with a warning of class `"spatialkit_xy_imprecise"`
#'   that gives the spacing and the radius. Where the buffer comes back
#'   empty or with no area, as a radius below that spacing can make it, the
#'   call stops with an error of class `"spatialkit_xy_imprecise_error"`.
#'   Shift such points nearer the origin, or pass `boundary`.
#' @param boundary Optional polygonal sf object. One with no CRS, given with
#'   points that have one, is interpreted in the points' own CRS, with a
#'   warning. With points in a projected CRS it is read as [harmonize_crs()]
#'   does: coordinates that look like lon/lat are taken as EPSG:4326 and
#'   reprojected, anything else is stamped with the points' CRS. With lon/lat
#'   points it is read as lon/lat when its coordinates fit the lon/lat
#'   envelope, and refused with an error otherwise.
#'   Rows without a location, rows the repair leaves without a polygon,
#'   vertices at a latitude beyond 90 and mixed dimensions are handled as
#'   "Boundaries" in [spatialkit-geometry] says.
#' @param expand A single non-negative number. Below 1 it is a fraction of
#'   the longer side of the bounding box (of `boundary` when one is given,
#'   otherwise of `points_sf`); 1 or more is a distance in the units of the
#'   CRS the target is built in. Default 0 (no buffer). Lon/lat input is
#'   first projected to a local projected CRS (see Value), so both forms are
#'   in that CRS's units.
#' @param quiet Logical; suppress this function's progress \code{message()}s.
#'   It does not silence R warnings, nor the package's console log echo
#'   (see \code{\link{spatialkit_quiet}} for that). Default \code{FALSE}.
#' @return An sf polygon layer representing the clip target. For lon/lat input
#'   the layer is returned in the automatically selected local projected CRS,
#'   not the input CRS; a message reports this unless `quiet = TRUE`.
#' @family cell building
#' @examples
#' library(sf)
#' set.seed(1)
#' pts <- st_as_sf(
#'   data.frame(x = 5e5 + runif(30, 0, 100), y = 5e6 + runif(30, 0, 100)),
#'   coords = c("x", "y"), crs = 32632
#' )
#' # No boundary: the bounding box, expanded by 10% of the extent
#' box <- clip_target_for(pts, expand = 0.1, quiet = TRUE)
#' st_area(box)
#' @export
clip_target_for <- function(points_sf, boundary = NULL, expand = 0, quiet = FALSE) {
  .msg <- function(...) if (!quiet) message(...)
  .assert_sf(points_sf, c("POINT", "MULTIPOINT"), "points_sf")
  .check_boundary_arg(boundary, "clip_target_for")
  # Points and a boundary that mix XY and XYZ (or XYM) geometries, or whose
  # geometries carry M, are read in XY (.xy_if_mixed_or_m()): sf reads a
  # layer in the dimension of its first geometry, so the move of points in
  # degrees stopped with "OGR error", and GEOS stopped on an XYZ ring among
  # XY ones and on M.  The target is new geometry, so nothing is said; the
  # points are flattened before ensure_projected(), which would warn of an
  # XY copy this function does not return.
  points_sf <- .xy_if_mixed_or_m(points_sf)
  if (!is.null(boundary)) boundary <- .xy_if_mixed_or_m(boundary)
  # A point with a coordinate that is not finite or lies beyond 1e150 has no
  # location.  It is read as given, before any move, and emptied
  # (.empty_unlocated()), so it takes no part in the box below, as an empty
  # point takes none: at Inf the buffer stopped with GEOS's message, and at
  # 1e200 the target had an infinite area.
  points_sf <- .empty_unlocated(points_sf)
  # With no `boundary` the target is built from the points alone, so points
  # none of which has a location are refused by name, as given here and
  # again after the move below, which empties a point it cannot place (a
  # latitude beyond 90): their box is NA, and the call stopped with R's
  # "missing value where TRUE/FALSE needed".
  no_point <- function(why)
    stop(sprintf(paste0("clip_target_for(): no point in `points_sf` has a location (%s), ",
                        "and with no `boundary` no clip target can be built from them."),
                 .BOUNDARY_UNLOCATED_WHY[[why]]), call. = FALSE)
  if (is.null(boundary) && nrow(points_sf) > 0L &&
      all(sf::st_is_empty(sf::st_geometry(points_sf))))
    no_point("given")
  # So is a row of `boundary`, which is then left out (.boundary_located()):
  # an empty row gave a target of area 0 or one with an empty line in it, and
  # a row with a vertex at 1e200 a target of area 5e204.  A boundary with no
  # row left, or in degrees with a latitude beyond 90 (a target a few metres
  # high), is refused.
  nothing <- "no clip target can be built from it"
  boundary <- .boundary_located(boundary, "clip_target_for", nothing)
  # .expand_distance() below TOLERATES a malformed `expand` by returning 0,
  # which turned `expand = c(0.05, 0.05)` into a silent no-op -- the returned
  # bbox was byte-identical to expand = 0, with no condition raised -- and a
  # degenerate bbox reached `if (expand == 0)` in the caller before that
  # tolerance applied, aborting on NA or on a length-2 vector.  Check once,
  # here, so both paths get the same answer.
  .check_scalar(expand, "expand", "clip_target_for", min = 0,
                what = "a single non-negative number (a fraction of the extent below 1, otherwise a distance)")

  .expand_distance <- function(ref_geom, expand) {
    if (!is.numeric(expand) || length(expand) != 1 || is.na(expand) || expand == 0) return(0)
    bb <- sf::st_bbox(ref_geom)
    dx <- as.numeric(bb$xmax - bb$xmin)
    dy <- as.numeric(bb$ymax - bb$ymin)
    if (expand > 0 && expand < 1) return(max(dx, dy) * expand)
    expand
  }

  # The fraction-of-extent form of `expand` is derived from the bounding box,
  # which for lon/lat data is measured in DEGREES -- but with s2 enabled
  # st_buffer() reads `dist` as METRES, so the two disagree by five orders of
  # magnitude.  Project to a local projected CRS first so the distance that is
  # computed and the distance that is buffered share the same units.  The
  # boundary is aligned to the projected points immediately below.  A
  # CRS-less one is read in the points' OWN lon/lat CRS first: read in the
  # projected CRS picked for them, a one-degree tile with integer corners
  # became a one-metre box near the zone's origin.
  if (!is.null(boundary) && .is_longlat(points_sf) && is.na(sf::st_crs(boundary)))
    boundary <- .crsless_boundary_as_lonlat(boundary, sf::st_crs(points_sf),
                                            "clip_target_for")
  if (.is_longlat(points_sf)) {
    .msg("clip_target_for(): input is lon/lat; projecting to a local projected ",
         "CRS so `expand` is measured in projected units. The returned clip ",
         "target uses that CRS, not the input CRS.")
    points_sf <- ensure_projected(points_sf)
  }

  crs_pts <- sf::st_crs(points_sf)

  if (!is.null(boundary)) {
    # .align_crs() leaves a CRS-less boundary as it is, so the target came
    # back with no CRS -- and for lon/lat points, in degrees, with `expand =
    # 20` buffering by 20 degrees rather than 20 metres.  Interpret it in the
    # points' (projected) CRS instead, as build_tessellation() does.
    if (is.na(sf::st_crs(boundary)) && !is.na(crs_pts))
      boundary <- .transform_or_stamp(boundary, crs_pts, "boundary", "clip_target_for")
    boundary <- .align_crs(boundary, points_sf, caller = "clip_target_for", arg = "boundary")
    # The move empties a row it cannot place.  No move here empties a row
    # with a location yet (a move into a projected CRS keeps a row at 1e20
    # as another shape); the test guards a move that empties it.
    boundary <- .boundary_located(boundary, "clip_target_for", nothing, moved = TRUE)
    if (!any(sf::st_geometry_type(boundary) %in% c("POLYGON", "MULTIPOLYGON")))
      stop("clip_target_for(): `boundary` must be polygonal.")
    # A row the repair leaves without a polygon (a ring with no height) is
    # left out (.boundary_repaired()): the target held it as a line.
    boundary <- .boundary_repaired(boundary, "clip_target_for", nothing)
    dist <- .expand_distance(boundary, expand)
    tgt <- if (dist != 0) suppressWarnings(sf::st_buffer(boundary, dist = dist)) else boundary
    return(sf::st_sf(geometry = sf::st_geometry(tgt)))
  }

  pts_geom <- sf::st_geometry(points_sf)
  if (length(pts_geom) == 0) stop("clip_target_for(): `points_sf` is empty.")
  if (all(sf::st_is_empty(pts_geom))) no_point("moved")

  bb <- sf::st_bbox(pts_geom)
  # Degenerate RELATIVE to the extent: points on a transect with
  # sub-millimetre numerical scatter gave a 1000 x 1e-6 sliver, over which a
  # hex or square grid sized by a count needed 166,536 cells for 25, or
  # stopped at `max_cells`.  The side is read against the span only.
  # all.equal() of its two ends compared them relative to their size, which
  # reads the origin: a 3 km x 2 km box at x = 1e12, or a 5 cm x 3 cm one at
  # y = 4e6, was called degenerate and got disks around the points.  A box
  # with no extent (span 0) is degenerate; points none of which has a
  # location never reach here (refused above).
  # A side shorter than a length whose square is a normal double
  # (.SQRT_XMIN, about 1.5e-154) counts as no side: the area of such a box
  # underflows, and .safe_make_valid() turned a box 1e-320 on a side into a
  # POINT.
  dx <- as.numeric(bb$xmax - bb$xmin)
  dy <- as.numeric(bb$ymax - bb$ymin)
  span <- max(dx, dy)
  zero_w <- !isTRUE(dx > 1e-6 * span) || !isTRUE(dx >= .SQRT_XMIN)
  zero_h <- !isTRUE(dy > 1e-6 * span) || !isTRUE(dy >= .SQRT_XMIN)

  if (zero_w || zero_h) {
    dist_use <- .expand_distance(points_sf, if (expand == 0) 0.05 else expand)
    # A share whose square is not a normal double is no length to buffer by:
    # GEOS drew a disk whose area underflowed, or a MULTIPOINT, or an empty
    # line, for points 1e-160, 1e-320 or 1e-310 apart.  Such points have no
    # extent to take a share of, as points at one location have none.
    if (!isTRUE(dist_use >= .SQRT_XMIN)) {
      # A box with no extent (every point at one location) has no length to
      # take a share of, so the disk has a radius of 1 unit of the CRS: 1 m
      # in a metre CRS, 1 km in a kilometre one.  The message gives that
      # size in the layer's unit and the ways to another one, and how far
      # apart the points are: the diagonal of their box.
      dist_use <- 1
      u <- if (is.na(crs_pts)) NA_character_
           else tryCatch(suppressWarnings(crs_pts$units_gdal), error = function(e) NULL)
      unit <- if (is.character(u) && length(u) == 1L && !is.na(u) && nzchar(u))
        sprintf("1 %s (1 unit of the CRS)", u)
      else if (is.na(crs_pts)) "1 unit of the coordinates (the points have no CRS)"
      else "1 unit of the CRS"
      .msg(sprintf(paste0(
        "clip_target_for(): degenerate bbox: %s, so the box has no extent to take a ",
        "share of; using a disk of radius %s around %s. Pass `boundary` for a ",
        "target of real size, or an `expand` of 1 or more, which is taken as the ",
        "radius in the units of %s."),
        if (span == 0) "the points sit at one location"
        else sprintf("the points lie within %s of each other", format(.bb_diagonal(bb))),
        unit, if (span == 0) "it" else "them",
        if (is.na(crs_pts)) "the coordinates" else "the CRS"))
    } else {
      .msg("clip_target_for(): degenerate bbox; using small buffer around points.")
    }
    # GEOS draws the buffer at the coordinates' size, where doubles are
    # spaced .ulp_of() apart: at 1e15, 0.125 apart, the disk of radius 1
    # had an area of 2.6875.  Where that spacing is more than a millionth of
    # the target's extent it is said (.warn_xy_imprecise()); `quiet` does
    # not silence it.
    spacing <- .warn_xy_imprecise(
      pts_geom, "clip_target_for", "points_sf", extent = span + 2 * dist_use,
      of = "the target's extent",
      reads = sprintf("so the buffer of radius %s around the points is drawn at that rounding",
                      format(signif(dist_use, 3))),
      remedy = "Shift the layer nearer the origin, or pass `boundary`.")$spacing
    tgt <- suppressWarnings(sf::st_buffer(sf::st_union(pts_geom), dist = dist_use))
    tgt <- .safe_make_valid(tgt)
    # A buffer whose radius is below that spacing can come back empty, or as
    # points or a line, with no area: two points 0.5 m apart at 1e15 gave
    # an empty LINESTRING.  No target is identified, and the call is refused
    # rather than return something that is not a polygon of positive area.
    area <- suppressWarnings(as.numeric(sum(sf::st_area(sf::st_set_crs(tgt, NA)))))
    if (all(sf::st_is_empty(tgt)) || !isTRUE(area > 0)) {
      got <- if (all(sf::st_is_empty(tgt))) "empty"
             else paste("a", paste(unique(as.character(sf::st_geometry_type(tgt))),
                                   collapse = "/"))
      msg <- if (isTRUE(spacing > dist_use))
        sprintf(paste0(
          "clip_target_for(): `points_sf` lies so far from the origin%s that its ",
          "coordinates lose their precision: they are rounded to %s, more than the ",
          "radius %s of the buffer around the points, which comes back %s with no ",
          "area, so no clip target can be drawn. Shift the layer nearer the origin, ",
          "or pass `boundary`."),
          if (is.na(crs_pts)) "" else " of its CRS",
          format(signif(spacing, 3)), format(signif(dist_use, 3)), got)
      else
        sprintf(paste0(
          "clip_target_for(): the buffer of radius %s around the points in ",
          "`points_sf` comes back %s with no area, so no clip target can be drawn. ",
          "Pass `boundary`."), format(signif(dist_use, 3)), got)
      stop(errorCondition(msg, class = "spatialkit_xy_imprecise_error", call = NULL))
    }
    sf::st_crs(tgt) <- crs_pts
    return(sf::st_sf(geometry = sf::st_geometry(tgt)))
  }

  tgt <- sf::st_as_sfc(bb, crs = crs_pts)
  dist <- .expand_distance(tgt, expand)
  if (dist != 0) tgt <- suppressWarnings(sf::st_buffer(tgt, dist = dist))
  tgt <- .safe_make_valid(tgt)
  sf::st_sf(geometry = tgt)
}

# -----------------------------------------------------------------------------
# Point-to-cell spatial index
# -----------------------------------------------------------------------------

#' Assign each point to its containing cell, returning cell_id values
#'
#' A point within the margin \code{.edge_tol()} takes from the cells'
#' bounding box of a cell is in it (\code{.edge_join()}), and a point in
#' several cells takes the smallest cell_id among them.  On a lattice the
#' points sit on the edges of
#' a grid laid over them, and a change of unit or a shift of the origin moves
#' the last bits of the coordinates, so the same point lay a hair inside one
#' cell in one frame and inside the other in the next.  A point in no cell
#' goes to the nearest cell when it is within a thousandth of the median cell
#' width of it, and among the cells as near to one part in ten million (plus
#' the same margin) to the smallest cell_id: a point outside the study area
#' beside a corner two cells share is the same distance from both, and the
#' last bits of the distances chose between them.  For cells in degrees the
#' nearest cell and the distances are taken on the sphere whatever
#' \code{sf::sf_use_s2()} says (\code{.with_s2()}), in metres, and the width
#' and the margin are taken as arcs of the sphere.  With no cell every point
#' is NA, and the warning says so.  The returned vector uses
#' the cell_id column of `cells_sf`, not raw row indices.
#'
#' @param pts An sf POINT object.
#' @param cells_sf An sf polygon object with a `cell_id` column.
#' @param warn Raise the classed warning when points fall outside every cell.
#'   \code{FALSE} for a caller that reports the count in its own words.
#' @param caller The function the user called, named in the warning and the
#'   log line: \code{"create_voronoi_polygons"} when that function was
#'   called directly.
#' @return Integer vector of cell_id values, one per row of `pts`, with
#'   \code{NA} for points that fall outside every cell, carrying the
#'   nearest-cell repairs as \code{attr(, "snapped")} (\code{n}, \code{which},
#'   \code{distance}); the callers move that record into \code{params}.
#' @keywords internal
#' @noRd
.build_point_cell_index <- function(pts, cells_sf, warn = TRUE,
                                    caller = "build_tessellation") {
  n <- nrow(pts)
  if (n == 0L)
    return(structure(integer(0),
                     snapped = list(n = 0L, which = integer(0), distance = numeric(0))))

  cell_ids <- cells_sf$cell_id
  # The margin of an edge is taken from the cells alone: a point without a
  # location (a coordinate beyond 1e150) would set it otherwise.  Rows
  # without a location are in no cell and are not searched.  With no cell
  # every point is in none, and is counted in the warning below: the early
  # return that stood here left zero cells with nothing said.
  has_cells <- nrow(cells_sf) > 0L
  etol    <- if (has_cells) .edge_tol(sf::st_bbox(cells_sf)) else NA_real_
  located <- .located_rows(pts)
  index   <- rep(NA_integer_, n)
  if (has_cells && any(located)) {
    at   <- which(located)
    hits <- attr(.edge_join(sf::st_geometry(pts)[at], cells_sf,
                            bb = sf::st_bbox(cells_sf)), "hits")
    # A point in several cells, or within the margin of their shared edge,
    # takes the smallest cell_id among them.
    index[at] <- vapply(hits, function(row_idx) {
      row_idx <- as.integer(row_idx)
      if (length(row_idx) == 0L) NA_integer_ else min(cell_ids[row_idx])
    }, integer(1))
  }

  # Points that fall in no cell.  For a Voronoi tessellation, or a grid clipped
  # to a boundary, "outside every cell" means outside the study area, and
  # snapping such a point to the NEAREST cell silently counts it as if it were
  # inside: a summary built from this index counted all 40 points of a layer
  # whose study area held 10, while assign_features_to_polygons() on the same
  # cells correctly reported 30 misses.  Nearest-cell assignment is still the
  # right repair for a point a hair outside a cell edge (floating-point, a
  # clipped sliver), so keep it -- but bound it by the cell size and say how
  # many points were snapped, and leave the genuinely-outside ones NA.
  unmatched <- if (has_cells) which(is.na(index) & located) else integer(0)
  snapped   <- list(n = 0L, which = integer(0), distance = numeric(0))
  # For cells in degrees the nearest cell, its distance and the candidates
  # of the tie are taken on the sphere whatever sf_use_s2() says, in metres,
  # as the package's other measures in degrees are (.with_s2()).  With s2
  # off sf handed these distances to lwgeom, which the package does not
  # depend on, and the call stopped with "there is no package called
  # 'lwgeom'".  The join above keeps the session's engine, as the clip does.
  in_degrees <- has_cells && isTRUE(sf::st_is_longlat(cells_sf))
  on_sphere  <- function(expr) if (in_degrees) .with_s2(expr) else expr
  if (length(unmatched) > 0L) {
    near  <- on_sphere(suppressWarnings(sf::st_nearest_feature(pts[unmatched, ], cells_sf)))
    valid <- is.finite(near)
    if (any(valid)) {
      d <- on_sphere(suppressWarnings(as.numeric(sf::st_distance(
        sf::st_geometry(pts[unmatched[valid], ]),
        sf::st_geometry(cells_sf)[near[valid]], by_element = TRUE))))
      # A tolerance of one thousandth of the median cell width: wide enough for
      # any rounding at a shared edge, far too narrow to swallow a point that
      # is genuinely outside the study area.  In degrees the distances are in
      # metres on the sphere, and the width is taken as an arc, with the
      # factor .snap_lowest_cell() and .edge_join() apply to the margin: a
      # width in degrees held against metres snapped a 0.1 degree grid within
      # 1e-4 m, not the 11 m the rule gives.
      cw  <- suppressWarnings(stats::median(vapply(
        sf::st_geometry(cells_sf), function(g) {
          bb <- sf::st_bbox(g)
          as.numeric(bb[["xmax"]] - bb[["xmin"]])
        }, numeric(1)), na.rm = TRUE))
      tol <- if (is.finite(cw) && cw > 0) cw / 1000 else 0
      if (in_degrees) tol <- tol * pi / 180 * 6371010
      snap <- valid
      snap[valid] <- is.finite(d) & d <= tol
      # The cell each snapped point goes to: among the cells as near as the
      # nearest, to one part in ten million plus the margin of an edge, the
      # smallest cell_id.  sf::st_nearest_feature() settled such a tie by
      # the last bits of the distances.
      d_all <- rep(NA_real_, length(unmatched)); d_all[valid] <- d
      to <- on_sphere(.snap_lowest_cell(sf::st_geometry(pts)[unmatched[snap]], cells_sf,
                                        d_all[snap], etol))
      miss <- is.na(to)
      to[miss] <- cell_ids[near[snap]][miss]
      index[unmatched[snap]] <- to
      # Which points were repaired, and how far outside each sat: the comment
      # above promised to say how many, and nothing did.
      snapped <- list(n = sum(snap), which = as.integer(unmatched[snap]),
                      distance = as.numeric(d_all[snap]))
      if (snapped$n > 0L)
        .log_info(paste0("%s(): %d point(s) sitting just outside ",
                         "every cell (at most %.3g %s, within a thousandth of ",
                         "the median cell width) were assigned to the nearest cell."),
                  caller, snapped$n, max(snapped$distance),
                  if (in_degrees) "m"
                  else { u <- sf::st_crs(cells_sf)$units_gdal
                         if (length(u) == 1L && !is.na(u)) u else "units" })
    }
  }
  # A point in no cell is a point every summary built from `index` leaves
  # out, so it is a warning the caller can catch, with the count; it was an
  # INFO line in the temp log, and nothing on the result held the number.
  n_out <- sum(is.na(index))
  if (n_out > 0L && isTRUE(warn)) {
    # A point without a location (an empty point, or a coordinate that is
    # not finite or lies beyond 1e150) is in no cell either, but for want of
    # a location, not for lying outside the study area.
    n_empty <- sum(is.na(index) & !.located_rows(pts))
    .warn_classed("spatialkit_unassigned", paste0(
      "%s(): %d of %d point(s) (%.1f%%) fall in no cell and ",
      "are NA in `index`; `params$n_outside` holds the count. %s"),
      caller, n_out, length(index), 100 * n_out / length(index),
      if (n_empty == n_out)
        sprintf("They have no location (%s), so there is nothing to index.",
                .UNLOCATED_WHAT)
      else paste0(
        if (n_empty > 0L) sprintf("%d of them have no location (%s); the rest lie ",
                                  n_empty, .UNLOCATED_WHAT)
        else "They lie ",
        "outside the ground the cells cover (the boundary, grown by `expand`). ",
        "Pass a boundary that holds them, or a larger `expand`, if they belong ",
        "to the study area."),
      data = list(n = n_out, total = length(index)))
  }

  attr(index, "snapped") <- snapped
  index
}


#' The Delaunay triangles of points, triangulated by GEOS in the frame of
#' .kmeans_frame()
#'
#' The fallback of \code{build_tessellation(method = "triangles")} when
#' \pkg{geometry} is not there.  \code{sf::st_triangulate()} is handed the
#' points centred on the middle of their bounding box, divided by its
#' diagonal and rounded to \code{.KMEANS_STEP}, so co-circular points are
#' split the same in any unit or origin, and each triangle is drawn on the
#' original coordinates of the points at its corners.
#'
#' @param coords Numeric matrix of finite coordinates, two columns.
#' @param crs The CRS of the triangles.
#' @return An sfc of POLYGON, possibly empty.
#' @keywords internal
#' @noRd
.triangulate_in_frame <- function(coords, crs) {
  z   <- .kmeans_frame(coords)$z
  key <- complex(real = z[, 1L], imaginary = z[, 2L])
  tri <- sf::st_triangulate(sf::st_sfc(sf::st_multipoint(unique(z))))
  tri <- sf::st_collection_extract(tri, "POLYGON", warn = FALSE)
  polys <- lapply(tri, function(t) {
    v  <- sf::st_coordinates(t)[1:3, 1:2, drop = FALSE]
    at <- match(complex(real = v[, 1L], imaginary = v[, 2L]), key)
    if (anyNA(at)) return(NULL)
    ring <- coords[c(at, at[1L]), , drop = FALSE]
    signed_area <- sum(ring[-4L, 1] * ring[-1L, 2] - ring[-1L, 1] * ring[-4L, 2]) / 2
    if (signed_area < 0) ring <- ring[4:1, , drop = FALSE]
    sf::st_polygon(list(unname(ring)))
  })
  sf::st_sfc(polys[!vapply(polys, is.null, logical(1))], crs = crs)
}


#' The cell a point just outside every cell is snapped to
#'
#' Among the cells whose distance from the point is within one part in ten
#' million of the least, plus \code{tol}, the smallest cell_id.  The
#' candidates are found with the point grown by a little more than that
#' reach (a buffer's sides lie inside its circle), and the distances are
#' then taken exactly; in degrees, with \code{sf::st_is_within_distance()}.
#'
#' @param g Points (sfc), each within the snapping distance of a cell.
#' @param cells_sf The cells, with a \code{cell_id} column.
#' @param d The least distance of each point from a cell.
#' @param tol The margin of an edge (\code{.edge_tol()}), in the units of
#'   the CRS.
#' @return Integer vector of cell_id values, one per point.
#' @keywords internal
#' @noRd
.snap_lowest_cell <- function(g, cells_sf, d, tol) {
  if (!length(g)) return(integer(0))
  gc <- sf::st_geometry(cells_sf)
  in_degrees <- isTRUE(sf::st_is_longlat(gc))
  # In degrees the distances are in metres on the sphere, and the margin is
  # taken as an arc, as .edge_join() does.
  if (in_degrees) tol <- tol * pi / 180 * 6371010
  reach <- d * (1 + .TIE_TOL) + tol
  cand <- if (in_degrees) {
    sf::st_is_within_distance(g, gc, dist = max(reach) * 1.01)
  } else {
    sf::st_intersects(sf::st_buffer(g, reach * 1.01), gc)
  }
  vapply(seq_along(g), function(i) {
    r <- as.integer(cand[[i]])
    if (!length(r)) return(NA_integer_)
    dd <- suppressWarnings(as.numeric(sf::st_distance(g[i], gc[r])))
    keep <- r[is.finite(dd) & dd <= min(dd, na.rm = TRUE) * (1 + .TIE_TOL) + tol]
    if (!length(keep)) NA_integer_ else as.integer(min(cells_sf$cell_id[keep]))
  }, integer(1))
}

# -----------------------------------------------------------------------------
# Voronoi Tessellation
# -----------------------------------------------------------------------------

#' Build Voronoi cells around points
#'
#' Gives every location in the study area to its nearest input point, so
#' each point gets one cell. Use it when the observations themselves define
#' the cells (sampling sites, monitoring stations, service points): cell size
#' then follows sampling density, with small cells where the points are dense
#' and large ones where they are sparse. Use [create_grid_polygons()] instead
#' for equal-area cells, or for a resolution that does not depend on where
#' the data are.
#'
#' [sf::st_voronoi()] builds the diagram. This function projects lon/lat
#' input, builds and buffers an envelope so edge cells are bounded, clips to
#' `boundary`, restores the point-to-cell correspondence that `st_voronoi()`
#' scrambles, and numbers the cells with stable `cell_id` values.
#'
#' The generators are the points' vertices, not the features. A MULTIPOINT
#' feature with several vertices therefore gets one cell per vertex, and its
#' `index` entry is the smallest `cell_id` among the cells it touches; the
#' others are referenced by no feature. Other functions in the package
#' ([prep_model_data()], [make_folds()]) reduce such a feature to its
#' centroid instead, so cast to POINT, or take centroids, first if one cell
#' per feature is what you want.
#'
#' With no `boundary` the cells are clipped to a boundary derived from the
#' data. For observations that is their own convex hull grown by 2 percent of
#' its diagonal, so every observation has a cell. Seeds are different: k-means
#' centres, random points in a study area and the centres a resolution
#' profile scored all lie inside the ground they stand for, and cells clipped
#' to the hull of the seeds leave the edge of that ground uncovered. The
#' boundary is therefore derived from the `cover` when
#' there is one: the argument, or the cover the seeding functions attach to
#' their result. A layer that looks like seeds and has neither a boundary nor
#' a cover (seeds bound with `rbind()`, which drops the attribute, or built
#' by hand) gets the seeds' own hull and a warning of class
#' `"spatialkit_no_cover"`.
#'
#' A seed stands for its cell, so `index` gives each seed the cell it
#' generates. A k-means seed is a mean of observations and can lie outside a
#' `boundary` that is not convex, in a bay or a bend of a coast (see
#' [get_voronoi_seeds()]). Its cell, the part of the study area nearer it
#' than any other seed, is built, and its `index` entry is that cell's
#' `cell_id`, although the seed lies in no cell. A seed is `NA` only when
#' every part of the study area is nearer another seed, so the clip removed
#' its cell whole, or when it has no location (its geometry is empty, or a
#' coordinate is not finite or lies beyond 1e150). The points are seeds when
#' a seeding function returned them ([get_voronoi_seeds()],
#' [voronoi_seeds_kmeans()], [voronoi_seeds_random()], `rbind()` of such
#' layers included), when they are the seeds of a [select_resolution()]
#' result, and when a `cover` is passed with them. A selection's seeds are
#' seeds by the attributes they carry, which `rbind()` and a write to a file
#' drop. Any other points are indexed by the cell that holds them, so a
#' point outside the study area is `NA`, unless it lies within a thousandth
#' of the median cell width of a cell, whose ID it then takes (see `index`
#' in [build_tessellation()]); that includes observations that
#' carry a selection's record of the count, as
#' [assign_features_to_polygons()] returns them. Seeds placed by hand, and
#' a selection's seeds that lost their attributes, are seeds once they pass
#' through `get_voronoi_seeds(method = "provided", seeds = )`.
#'
#' @param points_sf An sf object with POINT/MULTIPOINT geometries. Points with
#'   no CRS whose coordinates look like lon/lat (the heuristic
#'   [ensure_projected()] applies, with its warning) are taken as EPSG:4326
#'   and projected, as lon/lat points are. Points that mix XY and XYZ (or
#'   XYM), or that carry M, are read in x and y, since sf reads a layer in the
#'   dimension of its first geometry and GEOS refuses M; the attributes the
#'   seeding functions set on them are kept.
#' @param boundary Optional polygonal sf object. When exactly one of
#'   `points_sf` and `boundary` has a CRS, the other is interpreted in it, with
#'   a warning. CRS-less points, and a CRS-less boundary given with projected
#'   points, are read as [harmonize_crs()] does (lon/lat-looking coordinates
#'   are reprojected from EPSG:4326, others are stamped); CRS-less points that
#'   do not look like lon/lat cannot take a geographic boundary's CRS, and are
#'   refused with an error. A CRS-less boundary given with lon/lat points (or
#'   with CRS-less points taken as lon/lat) is read as lon/lat when its
#'   coordinates fit the lon/lat envelope, and refused with an error
#'   otherwise.
#'   Rows without a location, rows the repair leaves without a polygon,
#'   vertices at a latitude beyond 90 and mixed dimensions are handled as
#'   "Boundaries" in [spatialkit-geometry] says.
#' @param cover Optional sf or sfc layer the cells have to hold, read when
#'   there is no `boundary`: the observations (points), or a polygon. The
#'   boundary is then derived from it instead of from `points_sf`: the convex
#'   hull of the cover's points, or its polygons, grown by 2 percent of the
#'   diagonal. This is what seeds need, because seeds lie inside the data they
#'   stand for and their own hull stops short of it (see "Details").
#'   When `NULL`, the cover the seeding functions attach is used
#'   (`attr(points_sf, "cover")`, set by [get_voronoi_seeds()],
#'   [voronoi_seeds_kmeans()] and [voronoi_seeds_random()]). A cover with no
#'   CRS is read in the coordinates of `points_sf`, and one in another CRS is
#'   transformed. A generator outside the cover keeps its ground (the hull of
#'   the generators is added); a cover that holds none of the generators is
#'   set aside with a warning. With a `boundary`, the boundary sets the cells
#'   and `cover` is only checked against them: the number of its points that
#'   fall outside every cell is returned as `params$cover_outside`, with a
#'   warning of class `"spatialkit_unassigned"` when it is not 0 (a polygon
#'   cover is not checked). A cover, given or attached, that mixes XY and XYZ
#'   (or XYM) geometries, or that carries M, is read in x and y. A row of the
#'   cover with a coordinate that is not finite or lies beyond 1e150, read
#'   as given before any move, is read as an empty row.
#' @param expand Numeric; absolute distance, in the working CRS's units, by
#'   which the boundary (or the hull derived from the points) is grown before
#'   the diagram is built. With `clip = TRUE` the cells are clipped to the
#'   grown boundary, so they reach `expand` beyond the study area, and a point
#'   up to `expand` outside it gets a cell and an `index` value. The grown
#'   boundary is the one returned as `boundary`.
#' @param clip Logical; clip the cells to the boundary. Default `TRUE`.
#' @param keep_duplicates Logical. With \code{FALSE} (the default), points
#'   are merged before the diagram is built when they round to one point in
#'   coordinates centred on the middle of their bounding box, divided by its
#'   diagonal and rounded to 2^-30 of it, so points within about a billionth
#'   of the extent of each other count as coincident in any unit or origin
#'   and share one cell. With \code{TRUE} only points at exactly one
#'   location are merged. Every point is indexed to the cell that holds it.
#' @param crs Optional target CRS: anything [sf::st_crs()] accepts, including
#'   an sf or sfc layer, whose CRS is used. A projected CRS is the working
#'   CRS. A geographic one (EPSG:4326, say) is the CRS the result is returned
#'   in: the cells are built in the local projected CRS [ensure_projected()]
#'   picks for the points, so they are nearest-point cells on the ground, and
#'   are then transformed, with long edges densified. Seeds that are the
#'   centres a profile scored are built in the CRS the profile worked in
#'   instead (see "Seeds a profile scored"). Where four seeds stand the same
#'   distance from one point, as on gridded locations, two cells can meet
#'   there at two corners that differ only by rounding, which the transform
#'   to degrees can put at one point, and sf's spherical engine (s2) refuses
#'   such a cell. [assign_features_to_polygons()] joins the cells of the
#'   centres a profile scored in the CRS they were built in, while they
#'   carry the record that says so (`scored_cells = TRUE`).
#'   `sf::st_area()` and `sf::st_union()` stop on such a cell in degrees
#'   with s2's error. The package's other joins and measures of it stop with
#'   an error of class `"spatialkit_cells_degenerate"` ("Polygons in
#'   degrees" in [spatialkit-geometry] gives the exceptions). Transform the
#'   cells to a projected CRS first.
#' @param quiet Logical; suppress this function's progress \code{message()}s.
#'   It does not silence R warnings, nor the package's console log echo
#'   (see \code{\link{spatialkit_quiet}} for that). Default \code{FALSE}.
#' @section Seeds a profile scored:
#' The seeds of a [select_resolution()] result, and the seeds
#' [get_voronoi_seeds()] or [voronoi_seeds_kmeans()] return for one, are the
#' centres [resolution_profile()] scored, and their record of the count
#' (`attr(, "count_rule")`) says so (`scored_cells = TRUE`) and holds the
#' centres in the CRS the profile worked in. (On a profile without an
#' estimate fitted to a subsample the seeds are those centres refitted to
#' every point, which carry `attr(, "refit")`; their record says
#' `scored_cells = FALSE`, and their cells are built as other seeds' are.
#' So are seeds fewer or more than the record's count, such as a
#' selection's seeds cut down to some of its rows: they are not the centres
#' the profile scored, and their record is handed on with
#' `scored_cells = FALSE`, as [get_voronoi_seeds()] (`method = "provided"`)
#' marks such seeds.)
#' Unless a projected `crs` is
#' given, their cells are built in that CRS, whatever CRS the seeds arrive
#' in (degrees, or the CRS of a boundary they were placed in), and returned
#' in it, or in a geographic `crs` when one is given. When the seeds are
#' those centres (as many, each at a different centre, within a thousandth
#' of its distance from the next nearest), each is first put at its centre
#' as the record holds it, so rounding the seeds took on in another CRS
#' does not move an edge. The cells are then the cells each row was scored
#' in, and [assign_features_to_polygons()] gives a point on an edge between
#' two of them the cell the profile scored it in.
#' @section Points far from the origin of their CRS:
#' Points so far from the origin of their CRS that doubles there are spaced
#' more than a millionth of their extent apart (0.125 at 1e15, beside a layer
#' a few kilometres across) have the cells' edges and their own cells read
#' at that rounding, so two points that close can fall in one cell.  The
#' cells are built, and a warning of class \code{"spatialkit_xy_imprecise"}
#' gives the spacing and the extent.
#' @return A list with these elements:
#'   \describe{
#'     \item{\code{cells}}{The cells, one polygon per unique point, with a
#'       stable \code{cell_id}.}
#'     \item{\code{index}}{One \code{cell_id} per row of \code{points_sf}, and
#'       \code{NA} for a point that falls outside every cell: outside the
#'       study area (grown by \code{expand} when it is positive), and farther
#'       than a thousandth of the median cell width from the nearest cell, so
#'       a summary built from it counts only the points the tessellation
#'       covers.  Such points are counted in \code{params$n_outside}, and a
#'       warning of class \code{"spatialkit_unassigned"} gives their number.
#'       For seeds (see "Details") \code{index} holds the cell each seed
#'       generates, whether the seed lies inside the boundary or not, and
#'       \code{NA} only for a seed whose cell the clip removed whole or
#'       without a location (an empty geometry, or a coordinate that is not
#'       finite or lies beyond 1e150); \code{params$n_outside} counts those,
#'       the warning names them as seeds, and \code{params$snapped} lists
#'       only the seeds whose entry is the cell they were snapped to.}
#'     \item{\code{boundary}}{The boundary the cells were built in: the one
#'       supplied or derived, grown by \code{expand}.}
#'     \item{\code{method}}{\code{"voronoi"}.}
#'     \item{\code{params}}{The settings and diagnostics of the build,
#'       among them:
#'       \itemize{
#'         \item \code{boundary_source}: where the boundary came from,
#'           \code{"boundary"} (the argument), \code{"cover"} (the
#'           \code{cover} argument), \code{"seeds' cover"} (the cover
#'           attached to \code{points_sf}) or \code{"points"} (the hull of
#'           \code{points_sf} itself);
#'         \item \code{cover_outside}: the number of \code{cover} points
#'           outside every cell when a point \code{cover} was given with a
#'           \code{boundary}, and \code{NULL} otherwise;
#'         \item \code{partition}: present when \code{points_sf} is a layer
#'           of seeds that records the kind of partition that placed it
#'           (\code{attr(points_sf, "partition")}, see
#'           \code{\link{get_voronoi_seeds}()}), the same list, so the cells
#'           say what built them.  Seeds of plain k-means record nothing, and
#'           \code{params} then has no such element; neither has it for
#'           points that are not seeds;
#'         \item \code{count_rule}: present when \code{points_sf} carries the
#'           record of how its count was set (\code{attr(points_sf,
#'           "count_rule")}: the seeds of a \code{\link{select_resolution}()}
#'           result, or seeds a seeding function placed from one), the same
#'           list, with \code{scored_cells = FALSE} when the seeds are fewer
#'           or more than its count.  The cells carry it too, as
#'           \code{attr(cells, "count_rule")};
#'           \code{\link{assign_features_to_polygons}()} copies it to the
#'           rows it assigns, and \code{\link{summarize_by_cell}()} checks
#'           its result against it.
#'       }}
#'   }
#' @family cell building
#' @examples
#' library(sf)
#' set.seed(1)
#' pts <- st_as_sf(
#'   data.frame(x = 5e5 + runif(15, 0, 100), y = 5e6 + runif(15, 0, 100)),
#'   coords = c("x", "y"), crs = 32632
#' )
#' res <- create_voronoi_polygons(pts, quiet = TRUE)
#' res$cells   # one polygon per unique point, with stable cell_id
#' res$index   # cell_id assignment for each input point
#' @export
create_voronoi_polygons <- function(
    points_sf, boundary = NULL, expand = 0, clip = TRUE,
    keep_duplicates = FALSE, crs = NULL, quiet = FALSE, cover = NULL
) {
  .voronoi_polygons(points_sf, boundary = boundary, expand = expand, clip = clip,
                    keep_duplicates = keep_duplicates, crs = crs, quiet = quiet,
                    cover = cover, caller = "create_voronoi_polygons")
}

#' The body of create_voronoi_polygons(), with the name of the function called
#'
#' \code{create_voronoi_polygons()} and the voronoi route of
#' \code{build_tessellation()} both build their cells here.  The warnings
#' that count the points, seeds or \code{cover} points in no cell, the log
#' line on points assigned to the nearest cell, and the warning on cover
#' rows that cannot be moved name \code{caller}, the function the user
#' called: they named \code{build_tessellation()} on a direct call to
#' \code{create_voronoi_polygons()}, or \code{create_voronoi_polygons()}
#' on a call to \code{build_tessellation()}.  The other texts name
#' \code{create_voronoi_polygons()}, as they always have.
#'
#' @param points_sf,boundary,expand,clip,keep_duplicates,crs,quiet,cover As for
#'   \code{create_voronoi_polygons()}.
#' @param caller \code{"create_voronoi_polygons"} or
#'   \code{"build_tessellation"}.
#' @return What \code{create_voronoi_polygons()} returns.
#' @keywords internal
#' @noRd
.voronoi_polygons <- function(points_sf, boundary, expand, clip, keep_duplicates,
                              crs, quiet, cover, caller) {
  .assert_sf(points_sf, c("POINT", "MULTIPOINT"), "points_sf")
  .check_boundary_arg(boundary, "create_voronoi_polygons")
  .check_boundary_arg(cover, "create_voronoi_polygons", label = "cover",
                      what = "point or polygon")
  # The points, the boundary and the cover are read in XY when they mix XY
  # and XYZ (or XYM) geometries or carry M (.xy_if_mixed_or_m()): sf reads a
  # layer in the dimension of its first geometry, so the union, the
  # transform and the read of the coordinates stopped with GEOS's, sf's or
  # base R's message, GEOS stopped on M, and a mixed cover was set aside as
  # giving no polygon.  The cells are new geometry and none of the three is
  # returned, so nothing is said.  sf::st_zm() keeps the points' attributes,
  # their cover and count record among them.  A layer XY or XYZ throughout
  # takes its old path.  Points in an sfc_GEOMETRY column are read as the
  # same points in sfc_POINT, or sfc_MULTIPOINT (.typed_points()):
  # sf::st_union() of the hull stopped with "Not compatible with STRSXP" and
  # sf::st_coordinates() refuses that class.  A cover of such points is read
  # the same way.
  points_sf <- .xy_if_mixed_or_m(.typed_points(points_sf))
  if (!is.null(boundary)) boundary <- .xy_if_mixed_or_m(boundary)
  if (!is.null(cover)) cover <- .xy_if_mixed_or_m(.typed_points(cover))
  # A point with a coordinate that is not finite or lies beyond 1e150 has no
  # location.  It is read as given, before any move, and emptied
  # (.empty_unlocated()), so it takes no part in the hull, the Voronoi
  # diagram or the CRS chosen, and is NA in `index` and counted as an empty
  # point is.  Kept, it stopped st_voronoi() or the hull's buffer with
  # GEOS's message, and a northing of 1e200 in another CRS than the
  # boundary's was moved to a finite place.
  points_sf <- .empty_unlocated(points_sf)
  # So is a row of the cover: at Inf or 1e200 one point set the whole cover
  # aside ("gives no polygon"), and a polygon with such a vertex was moved
  # into the working CRS as a smaller shape, or one far larger.
  if (!is.null(cover)) cover <- .empty_unlocated(cover)
  # A row of `boundary` without a location is left out (.boundary_located()):
  # at Inf its cells moved, at 1e200 GEOS stopped, and with every row empty
  # the call returned 0 cells and blamed the seeds.  A boundary with no row
  # left, or in degrees with a latitude beyond 90, is refused.
  nothing_b <- "no cell can be built in it"
  boundary <- .boundary_located(boundary, "create_voronoi_polygons", nothing_b)
  if (nrow(points_sf) < 1) stop("create_voronoi_polygons(): `points_sf` has no rows.")
  # No point with a location builds no cell, with a boundary or without one.
  # Unchecked, the call gave zero cells with sf's bare "x contains no
  # geometries of specified type" when a boundary was given, and without one
  # stopped with GEOS's "BufferOp::getResultGeometry distance must be a
  # finite value" on the hull of no point.  Read as given here, and again
  # once the points are in the working CRS, where a move can leave a point
  # without a place (a latitude beyond 90 moved to EPSG:3857); that second
  # refusal says the move, since the points as given had a location.
  no_location <- function(x, moved = FALSE) {
    if (!any(.located_rows(x)))
      stop(if (moved)
             paste0("create_voronoi_polygons(): the move of `points_sf` to the CRS the ",
                    "cells are built in placed none of its points, so no cell can be built.")
           else
             paste0("create_voronoi_polygons(): no point of `points_sf` has a location ",
                    "(each is an empty point, or has a coordinate that is not finite or ",
                    "lies beyond 1e150), so no cell can be built."), call. = FALSE)
  }
  no_location(points_sf)
  .msg <- function(...) if (!quiet) message(...)
  # The ground the cells have to hold, when there is no boundary: the `cover`
  # argument, else the cover a seeding function attached.  Read before the
  # points are moved; it is put in the working CRS where it is used.
  pts_in <- points_sf
  cover_geom <- NULL
  cover_from <- NULL
  if (!is.null(cover)) {
    cover_geom <- sf::st_geometry(cover)
    cover_from <- "cover"
  } else if (inherits(attr(points_sf, "cover", exact = TRUE), c("sf", "sfc"))) {
    cover_geom <- .empty_unlocated(
      .xy_if_mixed_or_m(sf::st_geometry(attr(points_sf, "cover", exact = TRUE))))
    cover_from <- "seeds' cover"
  }
  seed_like <- .looks_like_seeds(points_sf)
  # The kind of partition that placed the seeds, when they record one (see
  # get_voronoi_seeds()): handed on in `params`, so the cells say what built
  # them.  Read before the points are moved, as the cover is.
  seed_partition <- attr(points_sf, "partition", exact = TRUE)
  # The record of how the seeds' count was set, when they carry one (a
  # selection's seeds, or seeds placed from a selection or a profile): handed
  # on in `params` and on the cells, so the summary can check that it is
  # given the cells and rows the count was scored on.  Seeds fewer or more
  # than the record's count are not the centres it scored, and the record
  # handed on says so (.seeds_count_rule()).
  seed_rule <- .seeds_count_rule(points_sf)
  # A layer as `crs` means its CRS (as ensure_projected(target_crs =) reads
  # it); passed on as it was, it stopped with "the condition has length > 1".
  if (inherits(crs, c("sf", "sfc"))) crs <- sf::st_crs(crs)

  # Seeds that are the centres a profile scored are drawn in the CRS it
  # scored them in (the record's), unless a projected `crs` names another:
  # their cells are then the cells each row was scored in.  Drawn in a CRS
  # ensure_projected() picked for the seeds' own extent, or in the CRS of a
  # boundary in another projection, a row near an edge could sit in the
  # neighbouring cell.
  scored_crs <- .scored_crs(seed_rule)
  pts <- points_sf
  crs_out <- NULL
  if (!is.null(crs)) {
    pts <- .transform_or_stamp(pts, crs, "points_sf", "create_voronoi_polygons")
    if (!is.null(boundary))
      boundary <- .transform_or_stamp(boundary, crs, "boundary", "create_voronoi_polygons")
    # A geographic `crs` is where the cells are RETURNED, not where they are
    # built: st_voronoi() on degrees is not a nearest-point partition (at
    # 55N, 21% of sampled locations sat in another point's cell) and s2 read
    # the degree-sized hull buffer below as metres.
    if (.is_geographic_crs(crs)) {
      crs_out <- sf::st_crs(pts)
      pts <- if (is.null(scored_crs)) ensure_projected(pts) else sf::st_transform(pts, scored_crs)
      if (!is.null(boundary))
        boundary <- .align_crs(boundary, pts, caller = "create_voronoi_polygons",
                               arg = "boundary")
    }
  } else {
    # A CRS-less boundary with lon/lat points is read in the points' own CRS
    # BEFORE they are projected (see .crsless_boundary_as_lonlat()).
    if (!is.null(boundary) && .is_longlat(pts) && is.na(sf::st_crs(boundary)))
      boundary <- .crsless_boundary_as_lonlat(boundary, sf::st_crs(pts),
                                              "create_voronoi_polygons")
    # CRS-less points get the lon/lat heuristic every other entry point
    # applies: .is_longlat() is FALSE for a missing CRS, so CRS-less degrees
    # were tessellated as planar, silently (18% of locations at 55N in a
    # cell that was not their nearest point's), while build_tessellation()
    # projected the very same points.
    if (!is.null(scored_crs) && !is.na(sf::st_crs(pts))) {
      if (!isTRUE(sf::st_crs(pts) == scored_crs)) pts <- sf::st_transform(pts, scored_crs)
    } else if (.is_longlat(pts) || is.na(sf::st_crs(pts))) {
      pts <- ensure_projected(pts)
    }
    if (!is.null(boundary)) {
      # A CRS-less boundary with points just taken as lon/lat gets the same
      # assumption, when its coordinates allow it, as in build_tessellation().
      if (identical(attr(pts, "crs_assumed"), "EPSG:4326") &&
          is.na(sf::st_crs(boundary)))
        boundary <- .crsless_boundary_as_lonlat(boundary, sf::st_crs(4326),
                                                "create_voronoi_polygons",
                                                assumed = TRUE)
      # One side with no CRS takes the other's (.align_crs() leaves it as it
      # is, and sf then refused the pair with its bare CRS-mismatch error).
      pair <- .resolve_crsless_pair(pts, boundary, "create_voronoi_polygons")
      pts <- pair$points; boundary <- pair$boundary
      # CRS-less lon/lat points that just took a geographic boundary's CRS.
      if (.is_longlat(pts)) pts <- ensure_projected(pts)
      boundary <- .align_crs(boundary, pts, caller = "create_voronoi_polygons",
                             arg = "boundary")
    }
  }
  # In the record's CRS, seeds that are its centres stand where the record
  # holds them, so the edges between their cells are where the profile drew
  # them, whatever rounding a trip through another CRS left on the seeds.
  pts <- .seeds_at_centres(pts, seed_rule)
  # Seeds stand for the cells they generate, and `index` gives each one its
  # own cell even when the seed lies outside the boundary (see .seed_layer()).
  # Asked here, where the points can be compared with their record's centres.
  seed_layer <- .seed_layer(points_sf, cover, pts)
  no_location(pts, moved = TRUE)

  boundary_source <- "boundary"
  if (is.null(boundary) && !is.null(cover_geom)) {
    # From the cover: its hull or polygons, in the working CRS, grown by 2% of
    # the diagonal (see .cover_boundary()).
    from_cover <- .cover_boundary(
      tryCatch(.cover_follow(cover_geom, pts_in, pts, caller = caller,
                             label = if (identical(cover_from, "cover")) "`cover`"
                                     else "the cover the seeds carry"),
               error = function(e) sf::st_sfc(crs = sf::st_crs(pts))),
      pts)
    if (inherits(from_cover, "sf")) {
      .msg(sprintf(paste0("create_voronoi_polygons(): deriving boundary from %s ",
                          "(its hull or polygons, grown by 2%% of the diagonal)."),
                   if (identical(cover_from, "cover")) "`cover`"
                   else "the cover the seeds carry"))
      boundary <- from_cover
      boundary_source <- cover_from
    } else {
      .warn_classed("spatialkit_no_cover", paste0(
        "create_voronoi_polygons(): %s %s, so it is set aside and the boundary ",
        "is derived from `points_sf` itself. Pass the observations, or the ",
        "study area, as `cover` or `boundary`."),
        if (identical(cover_from, "cover")) "`cover`" else "the cover the seeds carry",
        if (isTRUE(attr(from_cover, "none_inside")))
          "holds none of the points in `points_sf` (the two are in different places)"
        else "gives no polygon in the working CRS")
      seed_like <- FALSE     # said already; not twice
    }
  }
  if (is.null(boundary)) {
    .msg("create_voronoi_polygons(): deriving boundary via convex hull of points.")
    hull <- sf::st_convex_hull(sf::st_union(sf::st_geometry(pts)))
    # Buffer the hull slightly so edge Voronoi cells are not clipped to
    # degenerate slivers along the convex hull boundary.
    bb   <- sf::st_bbox(hull)
    diag <- sqrt((bb$xmax - bb$xmin)^2 + (bb$ymax - bb$ymin)^2)
    # Seeds with nothing to say what ground they stand for: the cells stop
    # at the seeds' own hull, which is inside the data.  This is the case the
    # cover exists to prevent, so it is said when it still happens.
    if (seed_like) {
      flat <- !isTRUE(suppressWarnings(
        as.numeric(sf::st_area(sf::st_set_crs(hull, NA)))) > 0)
      .warn_classed("spatialkit_no_cover", paste0(
        "create_voronoi_polygons(): `points_sf` is a layer of seeds (%d) with ",
        "no `boundary` and no cover, so the cells are clipped to the seeds' own ",
        "convex hull grown by 2%% of its diagonal%s. Seeds lie inside the data ",
        "they stand for, so observations near its edge will fall in no cell. ",
        "Pass the study area as `boundary`, or the observations as `cover`."),
        nrow(pts),
        if (flat) paste0(", and that hull has no area (one seed, two, or seeds ",
                         "on a line): the cells are a sliver")
        else "")
    }
    hull <- suppressWarnings(sf::st_buffer(hull, dist = .voronoi_grow(as.numeric(diag))))
    hull_sfc <- sf::st_sfc(hull, crs = sf::st_crs(pts))
    boundary <- sf::st_sf(geometry = hull_sfc)
    boundary_source <- "points"
  } else {
    # The moves above empty a row they cannot place.
    if (identical(boundary_source, "boundary"))
      boundary <- .boundary_located(boundary, "create_voronoi_polygons", nothing_b,
                                    moved = TRUE)
    if (!any(sf::st_geometry_type(boundary) %in% c("POLYGON", "MULTIPOLYGON")))
      stop("create_voronoi_polygons(): `boundary` must be polygonal.")
  }
  # A row of the caller's `boundary` the repair leaves without a polygon (a
  # ring with no height) is left out (.boundary_repaired()): alone, the
  # cells were clipped to a line and held none of the seeds.
  boundary <- if (identical(boundary_source, "boundary"))
    .boundary_repaired(boundary, "create_voronoi_polygons", nothing_b)
  else .safe_make_valid(boundary)

  # `isTRUE(is.numeric(expand)) && expand > 0` short-circuits to FALSE for a
  # character `expand`, dropping the requested expansion with no condition at
  # all, and raises R's own "'length = 2' in coercion to 'logical(1)'" for a
  # length-2 one -- an error for input that build_tessellation(method = "hex")
  # accepts without complaint.
  .check_scalar(expand, "expand", "create_voronoi_polygons", min = 0,
                what = "a single non-negative buffer distance")

  boundary_expanded <- if (expand > 0) {
    suppressWarnings(sf::st_buffer(boundary, dist = expand))
  } else boundary

  geom_pts <- sf::st_geometry(pts)
  pts_for_graph <- if (isTRUE(keep_duplicates)) geom_pts else .dedup_points(geom_pts)
  mp  <- sf::st_union(pts_for_graph)
  env <- sf::st_union(sf::st_geometry(boundary_expanded))
  cells <- .voronoi_diagram(mp, env)
  cells_sfc <- sf::st_sfc(cells, crs = sf::st_crs(pts))
  cells <- sf::st_sf(geometry = cells_sfc)
  cells <- .safe_make_valid(cells)
  # Each seed's own cell, carried through the clip.  A generator lies inside
  # its own Voronoi cell and in no other, so before the clip the cell a seed
  # touches is the cell it generates.  After the clip a seed outside a
  # boundary that is not convex (a k-means centre over a bay) lies in no
  # cell, although its cell is there: the part of the study area nearer it
  # than any other seed.  The row each clipped cell came from rides through
  # the clip in a column, which is dropped once the cells have their IDs.
  tagged <- seed_layer && nrow(cells) > 0L
  if (seed_layer) {
    generates <- sf::st_intersects(pts, cells)
    made <- rep(NA_integer_, nrow(cells))
  }
  if (tagged) cells$..generated <- seq_len(nrow(cells))

  if (clip) {
    clip_to <- if (expand > 0) boundary_expanded else boundary
    # Union the boundary first (as the Voronoi envelope above already does).
    # Intersecting against a multi-feature boundary splits every straddling
    # cell into one row per boundary feature and grafts the boundary's
    # attribute columns onto the result, breaking the documented
    # "one polygon per unique point" contract.
    clip_to <- sf::st_union(sf::st_geometry(clip_to))
    cells <- .clip_cells(cells, clip_to)
    # st_intersection can produce non-polygon slivers (LINESTRING, POINT)
    # and, for a cell that also touches the boundary from outside, a
    # GEOMETRYCOLLECTION holding its area; keep the polygonal part of each.
    cells <- .keep_polygonal(cells)
  }

  # The column comes off before the cells get their IDs.  Passed with it,
  # ensure_stable_poly_id() returns other row names and attributes, and on
  # a layer with a degenerate cell sf::st_centroid() stops where it does not
  # for the geometry alone, so the cells were not the cells the same points
  # get when they are not seeds.
  if (tagged) {
    from    <- cells$..generated
    cells   <- sf::st_sf(geometry = sf::st_geometry(cells))
    clipped <- sf::st_geometry(cells)
  }
  if (nrow(cells) > 0) {
    cells <- ensure_stable_poly_id(cells, id_col = "cell_id")
  } else {
    cells$cell_id <- integer(0)
  }
  if (tagged && nrow(cells) > 0L) {
    # ensure_stable_poly_id() repairs the cells (.make_valid_rows()) and puts
    # them in order, so each cell it returns is the repaired copy of one
    # clipped cell, which says which cell before the clip it is.  The same
    # repair here finds each of them.  The cells are in a projected CRS here
    # (lon/lat seeds are projected above), so both repairs are GEOS's.
    # `made` then holds the cell_id of each cell before the clip, and NA
    # where the clip left nothing of it.
    key  <- function(g) sf::st_as_binary(g, hex = TRUE)
    rows <- match(key(sf::st_geometry(cells)), key(.make_valid_rows(clipped)))
    hit  <- !is.na(rows)
    made[from[rows[hit]]] <- cells$cell_id[hit]
  }

  # Build point → cell index using cell_id values.  The snapping record rides
  # on `params`, not on `index`, so `index` stays a plain integer vector.
  # Seeds raise their own warning below.  The cells' edges are laid at the
  # coordinates' size and the points are read against them with a margin of
  # at least four units in the last place (.edge_tol()): at 1e15, 0.5 m, so
  # two points 0.25 m apart fell in one cell.  Where the spacing of doubles
  # at the points is more than a millionth of their extent it is said
  # (.warn_xy_imprecise()).
  .warn_xy_imprecise(pts, caller, "points_sf",
                     reads = "so the cells' edges and the points' cells are read at that rounding")
  index   <- .build_point_cell_index(pts, cells, warn = !seed_layer, caller = caller)
  snapped <- attr(index, "snapped")
  attr(index, "snapped") <- NULL
  if (seed_layer) {
    # Each seed's index is the cell it generates; a MULTIPOINT seed's is the
    # smallest cell_id among the cells its vertices generate, as it is among
    # the cells it lies in.  A seed whose cell is not known (an empty
    # geometry, a cell the clip removed, or one whose copy was not found
    # above) keeps what the search gave it, which is its own cell wherever
    # the seed lies in one.
    own <- vapply(generates, function(r) {
      ids <- made[as.integer(r)]
      ids <- ids[!is.na(ids)]
      if (length(ids)) min(ids) else NA_integer_
    }, integer(1))
    found <- index
    took  <- !is.na(own)
    index[took] <- own[took]
    # The record of the nearest-cell repair keeps the seeds whose index it
    # still gave.
    kept <- !is.na(index) & !is.na(found) & index == found
    keep <- snapped$which %in% which(kept)
    snapped <- list(n = sum(keep), which = snapped$which[keep],
                    distance = snapped$distance[keep])
    n_out <- sum(is.na(index))
    if (n_out > 0L) {
      n_empty <- sum(is.na(index) & !.located_rows(pts))
      .warn_classed("spatialkit_unassigned", paste0(
        "%s(): %d of %d seed(s) (%.1f%%) have no cell and are NA ",
        "in `index`; `params$n_outside` holds the count. %s"),
        caller, n_out, length(index), 100 * n_out / length(index),
        if (n_empty == n_out)
          sprintf("They have no location (%s), so there is nothing to index.",
                  .UNLOCATED_WHAT)
        else paste0(
          if (n_empty > 0L) sprintf("%d of them have no location (%s); the rest lie ",
                                    n_empty, .UNLOCATED_WHAT)
          else "They lie ",
          "outside the boundary (grown by `expand`), and every part of the study ",
          "area is nearer another seed, so the clip left nothing of their cells. ",
          "A seed outside the boundary whose cell reaches into it keeps that cell."),
        data = list(n = n_out, total = length(index)))
    }
  }
  # With a boundary given, a point `cover` is checked against the cells.
  cover_outside <- if (identical(boundary_source, "boundary"))
    .cover_points_outside(cover, cells, pts_in, pts, caller, method = "voronoi")
  else NULL

  res <- list(
    cells    = .to_output_crs(cells, crs_out),
    index    = index,
    # The boundary the cells were built in and clipped to.  With expand > 0
    # that is the grown one: returning the ungrown input described a study
    # area the cells overhang by `expand` (1.93 km^2 of cells against a
    # returned 1 km^2) and in which indexed points lay outside.
    boundary = .to_output_crs(boundary_expanded, crs_out),
    method   = "voronoi",
    params   = list(clip = clip, expand = expand, keep_duplicates = keep_duplicates,
                    snapped = snapped,
                    # Points of `points_sf` in no cell, where the boundary came
                    # from, and (with a boundary and a point cover) the cover
                    # points in no cell.
                    n_outside = sum(is.na(index)),
                    boundary_source = boundary_source,
                    cover_outside = cover_outside)
  )
  # Present only for seeds that record their kind; `params` is otherwise the
  # list it always was.
  if (is.list(seed_partition) && !is.null(seed_partition$kind))
    res$params$partition <- seed_partition
  # The same for the record of the count, which the cells carry as well: set
  # on them here, after they are in the CRS they are returned in.
  if (!is.null(seed_rule)) {
    res$params$count_rule <- seed_rule
    res$cells <- .count_rule_put(res$cells, seed_rule)
  }
  res
}

# -----------------------------------------------------------------------------
# Grid Tessellations (Hex / Square)
# -----------------------------------------------------------------------------

#' The error for polygons of a grid laid in degrees that s2 refuses
#'
#' create_grid_polygons() lays a grid sized by `cellsize` with a geographic
#' `crs` in degrees, and measures and joins on such cells, and on the
#' boundary they are clipped to, run with s2.  Three sites can meet a polygon
#' s2 refuses: `boundary` itself, after its repair (\code{site =
#' "boundary"}); the cells of the lattice before the clip, which s2's clip
#' stops on (\code{"lattice"}: a lattice that runs past latitude 90); and the
#' clipped cells, after their repeated vertices are dropped (\code{"grid"}).
#' The error is of class \code{"spatialkit_cells_degenerate"}
#' (\code{.raise_cells_degenerate()}) and carries \code{site}, so
#' build_tessellation(), which hands its arguments on, raises it again in its
#' own words.  The remedy names the arguments that lay the grid in a
#' projected CRS.
#'
#' @param parent s2's error.
#' @param rows,reasons,n The rows s2 refuses, its reason for each, and the
#'   number of polygons it was handed.
#' @param s2_forced Whether the session has \code{sf::sf_use_s2(FALSE)}.
#' @param site \code{"boundary"}, \code{"lattice"} or \code{"grid"}.
#' @param caller \code{"create_grid_polygons"} or \code{"build_tessellation"}.
#' @param clipped \code{FALSE} for a grid laid with \code{clip = FALSE}: its
#'   cells were not clipped, so the error does not say they were.
#' @param call_it \code{FALSE} to return the arguments of
#'   \code{.raise_cells_degenerate()} that depend on \code{site} and
#'   \code{caller} (\code{layer}, \code{task}, \code{of}, \code{source},
#'   \code{remedy}) as a list instead of raising the error.
#' @return Does not return, unless \code{call_it} is \code{FALSE}.
#' @keywords internal
#' @noRd
.grid_refused <- function(parent, rows, reasons, n, s2_forced = FALSE,
                          site = c("grid", "lattice", "boundary"),
                          caller = "create_grid_polygons", clipped = TRUE,
                          call_it = TRUE) {
  site  <- match.arg(site)
  count <- if (identical(caller, "build_tessellation")) "`approx_n_cells`"
           else "`target_cells` or `n`"
  plural <- function(k, one, many) sprintf("%d %s", k, if (k == 1L) one else many)
  args <- switch(site,
    boundary = list(
      layer = "`boundary`", task = "the clip of the grid to it",
      of = sprintf("the %s of `boundary`", plural(n, "polygon", "polygons")),
      source = ""),
    lattice = list(
      layer = "the grid", task = "the clip of the grid to `boundary`",
      of = sprintf("the %s of the grid laid in degrees over `boundary`, before its clip",
                   plural(n, "cell", "cells")),
      source = .GRID_DEGREES_SOURCE),
    grid = list(
      layer = "the grid", task = "a measure or a join on these cells",
      of = sprintf("the %s of the grid laid in degrees%s", plural(n, "cell", "cells"),
                   if (isTRUE(clipped)) " and clipped to `boundary`" else ""),
      source = if (isTRUE(clipped)) .GRID_DEGREES_SOURCE else ""))
  args$remedy <- sprintf(paste0(
    "Pass a projected `crs` and a `cellsize` in its units, or size the grid by %s, ",
    "which lays it in a projected CRS and returns it in degrees, and call %s() again%s."),
    count, caller,
    if (site == "boundary")
      "; `boundary` is then repaired in that CRS with sf::st_make_valid(), which splits crossing edges"
    else "")
  if (!isTRUE(call_it)) return(args)
  .raise_cells_degenerate(parent, rows, reasons, n, caller, args$layer, args$task,
                          again = NULL, of = args$of, s2_forced = s2_forced,
                          source = args$source, remedy = args$remedy, site = site)
}

# Where cells of a grid laid in degrees get two corners s2 reads as one
# point, for the error .grid_refused() raises.
.GRID_DEGREES_SOURCE <- paste0(
  "A grid laid in degrees and clipped to `boundary` can hold such corners where ",
  "the clip cuts a cell within rounding of one of its corners or edges. A corner ",
  "listed twice in a row, or within 1e-12 degrees of the one before it, is ",
  "dropped before this check, unless that leaves the cell fewer than three corners. ")

# Two corners of a clipped cell in degrees no farther apart than this, in x
# and in y, are read as one (.drop_repeated_vertices()): the clip writes
# corners 7e-15 degrees apart, which s2 reads as one point.  1e-12 degrees
# is under a micrometre on the ground.
.GRID_SAME_CORNER <- 1e-12


#' Create square or hexagonal grid polygons over a boundary
#'
#' Lays a regular grid of equal-area cells over `boundary` and clips it to that
#' boundary. Use it rather than [create_voronoi_polygons()] when you set the
#' cell size yourself instead of letting the observations set it: per-cell
#' rates comparable across the map, or a resolution that stays fixed as the
#' sample grows. Hexagons (`type = "hex"`) avoid the axis-aligned artefacts of
#' squares and put all six neighbours of a cell at the same distance.
#'
#' Size the grid with exactly one of `target_cells` (roughly how many cells
#' you want; the package derives the rest), `cellsize` (a fixed edge length
#' in CRS units) or `n` (a fixed number of columns and rows). When more than
#' one is given, `cellsize` wins over the other two and `n` wins over
#' `target_cells`; each argument ignored is named in a logged warning.
#'
#' @param boundary Polygonal sf or sfc object, the study area the grid is
#'   laid over and clipped to.
#'   Rows without a location, rows the repair leaves without a polygon,
#'   vertices at a latitude beyond 90 and mixed dimensions are handled as
#'   "Boundaries" in [spatialkit-geometry] says.
#'   A boundary without a CRS that `crs` stamps with a geographic CRS is
#'   tested for its latitude in the same way.
#' @param target_cells Optional approximate desired number of cells. Besides
#'   a number it accepts what `approx_n_cells` of [build_tessellation()]
#'   accepts and reads it the same way: the ranked levels of
#'   [determine_optimal_levels()] (the first is used), a
#'   [select_resolution()] result (its `$best`) or a [resolution_profile()],
#'   with the warnings and errors described there. The cell
#'   \emph{size} is derived from it as \code{sqrt(area / target_cells)}, where
#'   \code{area} is that of the boundary's bounding box, so square grids get
#'   square cells; for hex grids the count is adjusted for hexagonal packing
#'   density and the size rounded so that a whole number of hexagon widths
#'   spans the longer side of the box.  The size does not depend on which way
#'   the boundary lies; the count can, because hexagon rows are 0.87
#'   \code{cellsize} apart while columns are \code{cellsize} apart (about 10
#'   percent on a moderately elongated box, up to 1.7 times on a strip
#'   narrower than one hexagon).  The count is approximate: square cells
#'   over an elongated bounding box need more cells than rectangles would (a
#'   1000 x 1 strip at \code{target_cells = 9} gives cells of side 10.5 and
#'   about 95 of them), and clipping to an irregular boundary moves the
#'   count again.  Pass \code{cellsize} when the count matters more than the
#'   shape.
#' @param type Grid type: `"square"` (the default) or `"hex"`.
#' @param cellsize Optional numeric cell size (length 1 or 2), in the units of
#'   the working CRS. Takes precedence over `n` and `target_cells`: if
#'   either is also supplied, `cellsize` is used, the other is ignored and a
#'   warning is logged. Supply exactly
#'   one of `target_cells`, `cellsize` and `n`.  For `type = "hex"` a hexagon
#'   is defined by a single edge-to-edge distance, so only `cellsize[1]` is
#'   used and a differing `cellsize[2]` is ignored with a logged warning.
#'   A side of the boundary's bounding box that exceeds a whole number of
#'   square cells, of this size or of the size derived from `target_cells`,
#'   by no more than a margin of one part in 1e10 of the largest coordinate
#'   of the boundary, at most a millionth of the diagonal of its bounding
#'   box and at least four times the spacing of doubles at that coordinate,
#'   gets that number of cells, so a box of 9000 by 6000 at 1000 gets 9 by 6
#'   cells in any unit or origin, where rounding could add a row or column.
#'   A boundary so far from the origin of its coordinates that doubles there
#'   are spaced more than a millionth of its extent apart (0.125 at 1e15,
#'   beside a boundary a few kilometres across) has its grid lines rounded to
#'   that spacing; the grid is laid, and a warning of class
#'   `"spatialkit_xy_imprecise"` gives the spacing and the extent.
#' @param n Optional grid resolution (integer, length 1 or 2) giving the number
#'   of columns and rows to divide the boundary's bounding box into; the cell
#'   size is derived from it. [sf::st_make_grid()] derives hexagon placement
#'   from `cellsize` alone, so for `type = "hex"` `n` does not set the number of
#'   cells, although it does change the grid, because the `cellsize` derived
#'   from it is what the hexagons are built with. Ignored (with a logged
#'   warning) when `cellsize` is also supplied. Passing both would otherwise
#'   truncate the grid to `n[1]` x `n[2]` cells anchored at the bounding-box
#'   corner, covering only part of the boundary. Wins over `target_cells`,
#'   which is then ignored with a logged warning.
#' @param clip Logical; clip the grid to the boundary. Default `TRUE`. In a
#'   projected or CRS-less
#'   grid, a cell that meets the boundary only within a margin of the cell's
#'   edge (the margin `cellsize` gives: one part in 1e10 of the largest
#'   coordinate of the boundary, within its bounds; a
#'   cell whose edge lies on the boundary's edge up to rounding) is
#'   dropped, rather than kept as a sliver. The call stops when the clip
#'   leaves no cell, as it does when the lattice has none: in degrees with
#'   s2 on, a boundary edge that spans more than 180 degrees of longitude is
#'   read the short way round the globe, so a cell wider than that way can
#'   miss it.
#' @param crs Optional target CRS: anything [sf::st_crs()] accepts, including
#'   an sf or sfc layer, whose CRS is used. When `NULL` (default) a lon/lat
#'   boundary is projected with [ensure_projected()], which changes the CRS of the returned
#'   grid; a message reports this unless `quiet = TRUE`. When that CRS would
#'   distort cell areas across the boundary by more than 1 percent (Web
#'   Mercator over a near-global extent, a UTM zone stretched well past its
#'   width), `ensure_projected(purpose = "area")` is used instead, with a
#'   logged warning, so the cells stay equal-area; a local extent keeps its
#'   UTM zone. A geographic `crs` (EPSG:4326, say) is the CRS the grid is
#'   returned in: a grid sized by `target_cells` or `n` is laid in that
#'   projected CRS and then transformed, with long edges densified. A
#'   `cellsize` is in the units of `crs`, so with a geographic `crs` it is in
#'   degrees and the grid is laid in degrees, as asked; such cells are not
#'   equal-area. The edges of such a grid and of `boundary` that span more
#'   than a degree of longitude run straight in degrees, along the parallel.
#'   Over a boundary across longitude 180 the grid is laid across it, and
#'   its cells are returned with longitudes within 180. Write such a
#'   boundary past 180 (175 to 185) or cut at 180: an edge from 170 to -170
#'   is read the short way round, across 180, with a warning where the
#'   grid is laid so. A warning of class `"spatialkit_grid_partial"` says
#'   when the cells leave more than a percent of the boundary without one.
#'   With [sf::sf_use_s2()] on (the default) such a grid is
#'   clipped with sf's spherical engine s2, and s2 measures and joins its
#'   cells after; s2 refuses a polygon that is not valid on the sphere. The
#'   rows of `boundary` and the cells are checked with s2 whatever
#'   [sf::sf_use_s2()] says. Before the clip, a row of `boundary` that s2
#'   refuses is repaired, with crossing edges split. A cell that lists a
#'   corner twice in a row, or two corners within 1e-12 degrees of each
#'   other, which s2 reads as one point, is returned with one of them, which
#'   moves no corner and changes the cell's area by rounding. A row of
#'   `boundary`, or a cell, that s2 refuses even then (a cell of a grid laid
#'   past latitude 90, say) stops the call with an error of class
#'   `"spatialkit_cells_degenerate"` that names its rows and s2's reason, and
#'   says to pass a projected `crs` or to size the grid by `target_cells` or
#'   `n`.
#' @param quiet Logical; suppress this function's progress \code{message()}s.
#'   It does not silence R warnings, nor the package's console log echo
#'   (see \code{\link{spatialkit_quiet}} for that). Default \code{FALSE}.
#' @param max_cells Upper bound on the number of cells the grid may have,
#'   estimated from the boundary's bounding box before anything is built.
#'   Default \code{1e6}. A \code{cellsize} in the wrong units (metres on a
#'   boundary in kilometres, say) asks for a grid that cannot be built, and
#'   this refuses it with a message before memory is exhausted. Set to
#'   \code{Inf} to disable.
#' @return An sf polygon layer with one column, `poly_id`, numbering the
#'   cells in the order [sf::st_make_grid()] lays them (row by row from the
#'   bottom left). The numbering differs from that of
#'   [create_grid_polygons_cached()] and [ensure_stable_poly_id()], which
#'   sort cells by position; pass the result to [ensure_stable_poly_id()] for
#'   IDs that do not depend on how the grid was built. Use one builder
#'   throughout an analysis, since a summary keyed on the IDs of one drawn on
#'   the cells of the other puts the values on the wrong cells.
#' @family cell building
#' @examples
#' library(sf)
#' bnd <- st_sf(geometry = st_sfc(st_polygon(list(rbind(
#'   c(0, 0), c(100, 0), c(100, 100), c(0, 100), c(0, 0)
#' ))), crs = 32632))
#' grid_sq  <- create_grid_polygons(bnd, target_cells = 100, type = "square")
#' grid_hex <- create_grid_polygons(bnd, target_cells = 100, type = "hex")
#' nrow(grid_sq)
#' # The hex count runs above the target: clipping keeps every hexagon that
#' # overhangs the boundary, and that adds more, in proportion, at a small
#' # target_cells.
#' nrow(grid_hex)
#' @export
create_grid_polygons <- function(
    boundary, target_cells = NULL, type = c("square", "hex"),
    cellsize = NULL, n = NULL, clip = TRUE, crs = NULL, quiet = FALSE,
    max_cells = 1e6
) {
  type <- match.arg(type)
  .msg <- function(...) if (!quiet) message(...)

  .as_sf <- function(x) {
    if (inherits(x, "sf")) return(x)
    if (inherits(x, "sfc")) return(sf::st_sf(geometry = x))
    stop(paste0("create_grid_polygons(): 'boundary' must be an sf or sfc object",
                .tess_hint(x, "$boundary"), "."))
  }

  # A boundary that mixes XY and XYZ (or XYM) geometries is read in XY: sf
  # reads a layer in the dimension of its first geometry, and GEOS stopped on
  # an XYZ ring among XY ones.  So is a boundary whose polygons carry M, on
  # which GEOS stopped (.xy_if_mixed_or_m()).
  boundary <- .xy_if_mixed_or_m(.as_sf(boundary))
  # A row of `boundary` without a location (empty, or a vertex at Inf or
  # beyond 1e150) covers no ground and is left out, read as given
  # (.boundary_located()): at Inf the grid was laid over a box it moved.  A
  # boundary with no row left, or in degrees with a latitude beyond 90 (a
  # grid laid on the far meridian), is refused.
  nothing <- "no cell can be built in it"
  boundary <- .boundary_located(boundary, "create_grid_polygons", nothing)
  # A layer as `crs` means its CRS; passed on as it was, it stopped with "the
  # condition has length > 1".
  if (inherits(crs, c("sf", "sfc"))) crs <- sf::st_crs(crs)
  if (!all(as.character(sf::st_geometry_type(boundary, by_geometry = TRUE)) %in%
           c("POLYGON", "MULTIPOLYGON")))
    stop("create_grid_polygons(): 'boundary' must be polygonal (POLYGON/MULTIPOLYGON).")

  crs_out <- NULL
  if (!is.null(crs)) {
    stamped <- is.na(sf::st_crs(boundary))
    # A boundary stamped with a geographic `crs` and a y between 90 and 180
    # reaches the test below, which names its row (lat_max = 180).
    boundary <- .unwrap_moved(
      boundary, .transform_or_stamp(boundary, crs, "boundary", "create_grid_polygons",
                                    lat_max = 180))
    # A boundary without a CRS is stamped with `crs`: its coordinates are
    # those given, now read in that CRS, so a geographic one is tested for a
    # latitude beyond 90 here, before any move (.boundary_located()).
    if (stamped)
      boundary <- .boundary_located(boundary, "create_grid_polygons", nothing)
    # A geographic `crs` is where the grid is RETURNED.  Laid in degrees the
    # cells were neither square nor equal-area, and clipping them under s2
    # often stopped with "Edge 0 is degenerate" or left points inside the
    # boundary with no cell.  An explicit `cellsize` is in the units of
    # `crs`, degrees, so a grid sized by it is still laid in degrees.
    if (.is_geographic_crs(crs) && is.null(cellsize)) {
      crs_out  <- sf::st_crs(boundary)
      boundary <- .project_for_grid(boundary)
    }
  } else {
    crs_before <- sf::st_crs(boundary)
    boundary <- .project_for_grid(boundary)
    if (!identical(crs_before, sf::st_crs(boundary)))
      .msg("create_grid_polygons(): projecting `boundary` to a local projected ",
           "CRS; the returned grid uses that CRS. Pass `crs` to control it.")
  }
  # The moves above empty a row they cannot place.
  boundary <- .boundary_located(boundary, "create_grid_polygons", nothing, moved = TRUE)
  as_given <- boundary
  # The parts of a layer round the globe are kept apart: joined, they make a
  # band, which sf cannot hold as a polygon (s2 reads each of its two rings as
  # the ground beyond it).
  if (.is_longlat(boundary) && isTRUE(sf::sf_use_s2()) && isTRUE(clip) &&
      any(sf::st_geometry_type(boundary) == "MULTIPOLYGON") &&
      isTRUE(is.na(.lon_frame(boundary)$off)))
    boundary <- sf::st_sf(geometry = .turn_lon(boundary, 0))
  unrepaired <- boundary
  # A row the repair leaves without a polygon (a ring with no height) is
  # left out (.boundary_repaired()): the clip read it as a line.
  boundary <- .boundary_repaired(boundary, "create_grid_polygons", nothing)
  # A grid sized by `cellsize` with a geographic `crs` is laid in degrees,
  # and its clip to `boundary` and every measure on its cells run with s2.
  # In degrees, with s2 on, .safe_make_valid() is s2's rebuild, which
  # leaves crossing edges as they are: a bowtie boundary stopped the clip
  # with s2's bare "Loop 0 is not valid: Edge 0 crosses edge 2", where a
  # projected one is split by GEOS.  The rows s2 refuses are rebuilt with those edges split
  # (.boundary_mend()); a row s2 refuses even then stops the call with the
  # error .grid_refused() builds.  With clip = FALSE only the bounding box of
  # `boundary` is read, so it is left as it is.
  in_degrees <- .is_longlat(boundary)
  mend <- function(b) .boundary_mend(b, refuse = function(...)
    .grid_refused(..., site = "boundary", caller = "create_grid_polygons"),
    caller = "create_grid_polygons", nothing = nothing)
  if (in_degrees && isTRUE(clip)) boundary <- mend(boundary)

  bb <- sf::st_bbox(boundary)
  # Across longitude 180 the grid is laid where the boundary is in one piece
  # (.grid_frame()).  GEOS, with s2 off, reads the coordinates as they are.
  frame <- NULL
  if (in_degrees && isTRUE(sf::sf_use_s2()) && is.numeric(cellsize) &&
      length(cellsize) %in% 1:2 && all(is.finite(cellsize)) && all(cellsize > 0)) {
    # An edge wider than a degree is followed in degrees before the repair,
    # which gives a long edge a vertex halfway along its great circle.
    followed <- boundary
    if (any(.lon_steps(sf::st_geometry(unrepaired)) > 1 + 1e-9)) {
      followed <- unrepaired
      sf::st_geometry(followed) <- .along_parallels(sf::st_geometry(followed), short = TRUE)
      followed <- .boundary_repaired(followed, "create_grid_polygons", nothing)
      if (isTRUE(clip)) followed <- mend(followed)
      sf::st_geometry(followed) <- .joined_straight(sf::st_geometry(followed))
    }
    frame <- .grid_frame(boundary, followed, as_given, rep_len(cellsize, 2L),
                         identical(type, "hex"))
    if (!is.null(frame)) {
      boundary <- frame$boundary
      bb       <- frame$bb
    }
  }
  w  <- as.numeric(bb["xmax"] - bb["xmin"])
  h  <- as.numeric(bb["ymax"] - bb["ymin"])
  if (!(is.finite(w) && is.finite(h) && w > 0 && h > 0))
    stop("create_grid_polygons(): boundary bbox has non-positive extent.")
  # The grid's lines are laid at the coordinates' size, a corner plus a
  # multiple of the cell's side, and rounded to the spacing of doubles
  # there; where that is more than a millionth of the boundary's extent it
  # is said (.warn_xy_imprecise()).
  .warn_xy_imprecise(bb, "create_grid_polygons", "boundary")
  env <- sf::st_as_sfc(bb, crs = sf::st_crs(boundary))

  # Parse and validate `n` once, up front, so an invalid value is rejected the
  # same way whether or not `cellsize` was also supplied (it used to be
  # silently coerced to NULL in the cellsize branch and to error otherwise).
  if (!is.null(n)) {
    if (length(n) == 1L) n <- rep(n, 2L)
    n <- suppressWarnings(as.integer(n[1:2]))
    if (any(is.na(n)) || any(n < 1))
      stop("create_grid_polygons(): 'n' must be integer >= 1.", call. = FALSE)
  }

  # `target_cells` takes what `approx_n_cells` of build_tessellation() takes:
  # a number, the ranked levels of determine_optimal_levels() (the first is
  # used), a select_resolution() result or a resolution_profile().  A plain
  # number is checked below as before; anything else is read here as a
  # count, by the rule build_tessellation() applies, and only the count is
  # kept (.without_refit(): the seeds of a selection are not needed).
  if (!is.null(target_cells) &&
      !(is.numeric(target_cells) && length(target_cells) == 1L &&
        is.null(attributes(target_cells))))
    target_cells <- .without_refit(
      .resolve_cell_count(target_cells, "target_cells", "create_grid_polygons"))$n

  # Derive n and/or cellsize
  #
  # `cellsize_supplied` records whether the CALLER fixed the cell size, as
  # opposed to the package deriving it from `n` or `target_cells`.  It decides
  # whether `n` is forwarded to st_make_grid() below; see the note there.
  cellsize_supplied <- !is.null(cellsize)
  if (!is.null(cellsize)) {
    if (length(cellsize) == 1L) cellsize <- rep(cellsize, 2L)
    if (length(cellsize) != 2L || any(!is.finite(cellsize)) || any(cellsize <= 0))
      stop("create_grid_polygons(): 'cellsize' must be positive numeric (length 1 or 2).")
    if (!is.null(n)) {
      .log_warn(paste0("create_grid_polygons(): both `cellsize` and `n` were ",
                       "supplied; `cellsize` wins and `n` (%s) is ignored. ",
                       "Pass one or the other -- `n` would cap the grid at ",
                       "%d x %d cells anchored at the bbox corner, leaving ",
                       "most of the boundary uncovered."),
                paste(n, collapse = " x "), n[1L], n[2L])
      n <- NULL
    }
    # Same rule for `target_cells`, which reaches here as build_tessellation()'s
    # `approx_n_cells`.  Without this, build_tessellation(method = "hex",
    # approx_n_cells = 25, cellsize = 10) returned however many cells a
    # 10-unit lattice holds and said nothing about the 25.
    if (!is.null(target_cells)) {
      .log_warn(paste0("create_grid_polygons(): both `cellsize` and ",
                       "`target_cells` were supplied; `cellsize` wins and ",
                       "`target_cells` (%s) is ignored. Pass one or the other."),
                format(target_cells))
      target_cells <- NULL
    }
  } else if (!is.null(n)) {
    # `n` sizes the grid and `target_cells` is dropped, so say so, as the
    # `cellsize` branch above does for both.
    if (!is.null(target_cells)) {
      .log_warn(paste0("create_grid_polygons(): both `n` and `target_cells` ",
                       "were supplied; `n` wins and `target_cells` (%s) is ",
                       "ignored. Pass one or the other."),
                format(target_cells))
      target_cells <- NULL
    }
    cellsize <- c(w / n[1], h / n[2])
  } else {
    if (is.null(target_cells) || !is.finite(target_cells) || target_cells < 1)
      stop("create_grid_polygons(): supply either 'cellsize', 'n', or a positive 'target_cells'.")
    
    # For st_make_grid(), hex `cellsize` is the distance between opposite
    # edges, so a hexagon's area is (sqrt(3)/2) * cellsize^2 — smaller than
    # a square of the same cellsize.  A cellsize derived for N squares
    # therefore yields ~N / (sqrt(3)/2) hexagons.  Shrink the effective
    # target by that factor so the derived cellsize produces roughly
    # `target_cells` hexes (previously this divided instead of multiplying,
    # overshooting the requested count by ~33%).
    effective_target <- if (identical(type, "hex")) {
      target_cells * (sqrt(3) / 2)
    } else {
      target_cells
    }
    nx <- max(1L, round(sqrt(effective_target * (w / h))))
    ny <- max(1L, round(ceiling(effective_target / nx)))
    n  <- c(nx, ny)
    # cellsize = c(w/nx, h/ny) forces an exact tiling of the bbox, which means
    # the "square" grid is only square when w/nx happens to equal h/ny: on a
    # 2:1 boundary target_cells = 9 gave 50 x 33.3 cells, and on a 1000:1 strip
    # 10.5:1 rectangles and 95 cells for a requested 9.  Derive ONE edge from
    # the area per cell so the cells are square, as the type name and the
    # "equal-area cells" documentation both say, and let the grid overhang the
    # bbox (clip = TRUE trims it, and `n` is dropped below so st_make_grid()
    # covers the whole boundary).
    if (!identical(type, "hex")) {
      side <- sqrt((w * h) / effective_target)
      if (is.finite(side) && side > 0) {
        cellsize <- c(side, side)
        n <- NULL
      } else {
        cellsize <- c(w / nx, h / ny)
      }
    } else {
      # st_make_grid() builds hexagons from cellsize[1] alone, and that was
      # w / nx: the WIDTH of the box over a column count rounded, and floored
      # at 1, from the aspect ratio.  A tall narrow boundary therefore got
      # hexagons about as wide as the whole box -- a 1 x 1000 strip at target
      # 9 gave 1734 of them where the same strip lying flat gave 89.  Count
      # along the LONGER side instead.  For a boundary at least as wide as it
      # is tall that is exactly w / nx, so those grids are unchanged; a tall
      # one now gets hexagons of the same size as its lying-down twin (the
      # counts still differ, since hexagon rows and columns are spaced
      # differently).
      long <- max(w, h)
      side <- long / max(1L, round(sqrt(effective_target * long / min(w, h))))
      cellsize <- c(side, side)
    }
  }

  # st_make_grid(square = FALSE) uses only cellsize[1] for a hexagon -- the
  # distance between opposite edges -- so a length-2 `cellsize` had its second
  # component silently ignored while the max_cells estimate below used BOTH,
  # putting the estimate out by cellsize[2]/cellsize[1]: a grid refused at
  # max_cells = 200 via c(10, 10) was built (1,319 cells) via c(10, 100).
  # Collapse it here so the guard measures the grid that will actually be
  # built.
  if (identical(type, "hex") && length(cellsize) == 2L &&
      !isTRUE(all.equal(cellsize[1L], cellsize[2L]))) {
    if (cellsize_supplied)
      .log_warn(paste0("create_grid_polygons(): hexagonal cells are defined by a ",
                       "single edge-to-edge distance; using cellsize[1] = %s and ",
                       "ignoring cellsize[2] = %s."),
                format(cellsize[1L]), format(cellsize[2L]))
    cellsize[2L] <- cellsize[1L]
  }

  # Refuse an absurd grid before building it.  A `cellsize` in the wrong
  # units -- 10 on a boundary measured in metres that spans 100 km -- asks for
  # 1e8 polygons, which is ~80 GB and hours of st_make_grid() with nothing to
  # say until R itself fails to allocate.  Estimate the count from the bbox
  # first (hex cells are ~15% smaller, so the estimate is inflated by that).
  n_est <- ceiling(w / cellsize[1L]) * ceiling(h / cellsize[2L])
  if (identical(type, "hex")) n_est <- n_est / (sqrt(3) / 2)
  if (is.finite(max_cells) && n_est > max_cells) {
    # Name the argument that set the size.  The advice about the units of
    # `cellsize` was given when the size had been derived from `target_cells`
    # (build_tessellation()'s `approx_n_cells`) or `n`, which the caller had
    # passed instead: a count of 25 over a near-degenerate sliver.
    advice <- if (cellsize_supplied) {
      sprintf(paste0("Check that `cellsize` is in the boundary's CRS units ",
                     "(%s), or raise `max_cells` if the count is intended."),
              sf::st_crs(boundary)$units_gdal %||% "unknown")
    } else if (!is.null(target_cells)) {
      sprintf(paste0("That size was derived from `target_cells` = %s ",
                     "(`approx_n_cells` in build_tessellation())%s. Pass ",
                     "`cellsize`, or raise `max_cells` if the count is intended."),
              format(target_cells),
              if (n_est > 2 * target_cells)
                paste0(": square or hexagonal cells over a very elongated ",
                       "bounding box need far more of them than the count asked for")
              else "")
    } else {
      sprintf(paste0("That size was derived from `n` = %s. Pass a smaller `n` ",
                     "or a `cellsize`, or raise `max_cells` if the count is ",
                     "intended."),
              paste(n, collapse = " x "))
    }
    stop(sprintf(paste0("create_grid_polygons(): a cell size of %s x %s on a ",
                        "boundary of %s x %s would produce about %s cells, above ",
                        "`max_cells` = %s. %s"),
                 format(cellsize[1L], digits = 4), format(cellsize[2L], digits = 4),
                 format(w, digits = 4), format(h, digits = 4),
                 format(n_est, big.mark = ",", scientific = FALSE, digits = 3),
                 format(max_cells, big.mark = ",", scientific = FALSE),
                 advice),
         call. = FALSE)
  }

  grid_args <- list(x = env, what = "polygons",
                    square = identical(type, "square"))
  # REGRESSION NOTE -- do not "simplify" this back to passing both whenever
  # both are non-NULL.
  #
  # st_make_grid() does NOT ignore `n` when `cellsize` is given: for square
  # grids it uses `cellsize` for the cell dimensions AND `nx = n[1]`,
  # `ny = n[2]` for the counts, anchored at the bbox corner.  That is exactly
  # what we want when the PACKAGE derived `cellsize` from `n` (the `n` and
  # `target_cells` branches above): omitting `n` there makes sf recompute
  # nx = ceiling(w / cellsize[1]), which floating-point division pushes one
  # past the intended count (e.g. w = 100, n = 9 gives 100/(100/9) = 9.0000...4
  # -> 10 columns).
  #
  # It is exactly what we do NOT want when the CALLER supplied `cellsize`: an
  # unrelated `n` then truncates the grid to n[1] x n[2] cells in one corner
  # of the bbox and silently leaves the rest of the boundary uncovered
  # (cellsize = 25 with n = 2 on a 100x100 boundary covered 2500 of 10000 --
  # and clip = TRUE discards nothing, so it looks like an ordinary grid).
  # `n` is dropped with a warning in that branch above, so it is NULL here.
  #
  # For hex grids sf short-circuits to make_hex_grid() and reads `cellsize`
  # only, so the extra argument is inert there.
  #
  # Where `n` is not forwarded (a caller's `cellsize`, or the square side
  # derived from `target_cells`), sf counts the cells per side as
  # ceiling(w / cellsize) on the exact extent.  A side that is a whole number
  # of cells then gained a row or column whenever rounding put the quotient
  # a hair over that number (9.0000000000001741 for a 9000 m box at 1000 m
  # with the false origin moved by 0.1 m), and the clip kept that row or
  # column as cells of 1e-8 m^2.  A side that exceeds a whole number of
  # cells by no more than the margin of an edge is that number here
  # (.grid_side_counts()), and that count is passed with the cell size for a
  # square grid.  Hexagons are placed from `cellsize` alone; their slivers
  # are dropped after the clip (.drop_edge_slivers()).
  # A cell that goes round the globe is as wide as the boundary once clipped.
  if (in_degrees && isTRUE(clip) && identical(type, "square") && cellsize[1L] >= 360)
    cellsize[1L] <- w
  if (!is.null(cellsize)) grid_args$cellsize <- cellsize
  if (!is.null(n) && !cellsize_supplied) {
    grid_args$n <- n
  } else if (identical(type, "square") && !is.null(cellsize)) {
    grid_args$n <- .grid_side_counts(c(w, h), cellsize, bb)
  }
  grid_sfc <- do.call(sf::st_make_grid, grid_args)
  if (length(grid_sfc) == 0L)
    stop("create_grid_polygons(): st_make_grid() produced zero cells.")

  grid_sfc <- sf::st_sfc(grid_sfc, crs = sf::st_crs(boundary))
  # Round the globe the last column would lie on the first.
  if (isTRUE(frame$globe)) {
    cut <- suppressWarnings(sf::st_intersection(
      sf::st_set_crs(grid_sfc, NA),
      sf::st_as_sfc(sf::st_bbox(c(xmin = -180, ymin = -1e3, xmax = 180, ymax = 1e3)))))
    cut <- cut[sf::st_dimension(cut) == 2L]
    grid_sfc <- sf::st_set_crs(cut, sf::st_crs(boundary))
  }
  # `frame` is NULL where the lattice is laid and clipped as the box puts it.
  if (!is.null(frame)) {
    grid_sfc <- .along_parallels(grid_sfc)
    if (isTRUE(clip) && any(.lon_steps(sf::st_geometry(boundary)) > 1 + 1e-9))
      sf::st_geometry(boundary) <- .along_parallels(sf::st_geometry(boundary),
                                                    at = .lon_breaks(grid_sfc))
  }
  grid_sf <- sf::st_sf(poly_id = seq_along(grid_sfc), geometry = grid_sfc)

  if (isTRUE(clip)) {
    # Union first: a multi-feature boundary would otherwise split straddling
    # cells into one row per boundary feature and graft the boundary's
    # attribute columns onto the grid.
    clip_to <- sf::st_geometry(boundary)
    if (!isTRUE(frame$globe)) clip_to <- sf::st_union(clip_to)
    lattice <- .safe_make_valid(grid_sf)
    # In degrees s2 clips, and stopped with its bare message on a cell of the
    # lattice it refuses (a lattice laid past latitude 90).
    grid_sf <- withCallingHandlers(
      if (length(clip_to) > 1L) .clip_cells_parts(lattice, clip_to)
      else .clip_cells(lattice, clip_to),
      error = function(e) {
        if (!in_degrees) return()
        a <- .grid_refused(NULL, integer(0), character(0), nrow(lattice),
                           site = "lattice", call_it = FALSE)
        .stop_cells_degenerate(e, lattice, "create_grid_polygons", a$layer, a$task,
                               NULL, of = a$of, source = a$source, remedy = a$remedy,
                               site = "lattice")
      })
    # st_intersection can produce non-polygon slivers, and collections that
    # hold a cell's area; keep the polygonal part of each.
    grid_sf <- .keep_polygonal(grid_sf)
    # A cell whose edge lies on the boundary's edge but for rounding meets
    # the boundary only within the margin of that edge, and the clip kept
    # the part as a cell of 1e-8 m^2, in some units and origins and not in
    # others.  Such parts are dropped; a point on that edge is in the cell
    # beside it, within the margin (.build_point_cell_index()).
    if (!in_degrees)
      grid_sf <- .drop_edge_slivers(grid_sf, lattice, .edge_tol(bb))
    grid_sf$poly_id <- seq_len(nrow(grid_sf))
    # The refusal of zero cells holds after the clip as it does before it:
    # in degrees a boundary whose edges span more than 180 degrees of
    # longitude is clipped as a strip the lattice can miss whole, and the
    # grid came back with no row and nothing said.
    if (nrow(grid_sf) == 0L)
      stop(paste0(
        "create_grid_polygons(): the clip to `boundary` left zero cells.",
        if (in_degrees && isTRUE(sf::sf_use_s2()))
          paste0(" In degrees s2 reads each edge of `boundary` as the shorter ",
                 "great-circle arc, so an edge that spans more than 180 degrees of ",
                 "longitude runs the other way round the globe and the boundary s2 ",
                 "clips with lies outside the grid. Pass a projected `crs` and a ",
                 "`cellsize` in its units, or size the grid by `target_cells` or `n`, ",
                 "which lays it in a projected CRS and returns it in degrees.")
        else ""), call. = FALSE)
  }
  # The clip in degrees writes cells that list a corner twice in a row (a
  # ring that ends on its first vertex twice), which s2 refuses: on a plain
  # 0.5 degree square at cellsize 0.1 one square cell of 25 and three
  # hexagons of 39, and build_tessellation() then stopped with s2's bare
  # "Edge 5 is degenerate (duplicate vertex)".  The cells s2 refuses are
  # returned without the vertices that repeat the one before them, which
  # leaves their points in degrees and their areas as they were
  # (.s2_mend()).  The clip also writes two corners that differ by rounding
  # (7e-15 degrees on that square at cellsize 0.05, hexagon 128), which s2
  # reads as one point or as edges that cross; a cell s2 still refuses is
  # returned without the corners that lie within .GRID_SAME_CORNER degrees
  # of the one kept before them, which moves no corner and changes its area
  # by rounding.  A cell s2 refuses even then stops the call with the error
  # .grid_refused() builds, before anything measures it.  Cells s2 accepts
  # are returned as they were.
  if (!is.null(frame$off) && nrow(grid_sf))
    sf::st_geometry(grid_sf) <- .unturn_lon(sf::st_geometry(grid_sf), frame$off)
  # After the turn, whose rounding can close a part a few 1e-14 degrees wide.
  if (!is.null(frame) && isTRUE(clip) && nrow(grid_sf))
    grid_sf <- .without_touching(grid_sf)
  if (in_degrees && nrow(grid_sf)) {
    s2_forced <- !isTRUE(sf::sf_use_s2())
    g <- sf::st_geometry(grid_sf)
    m <- .mend_corners(g)
    if (length(m$refused)) {
      sub    <- m$g[m$refused]
      parent <- .with_s2(tryCatch({ suppressMessages(sf::st_as_s2(sub)); NULL },
                                  error = function(e) e))
      if (is.null(parent)) parent <- simpleError("s2 refuses the cell")
      why <- .with_s2(.s2_refused_rows(sub))
      .grid_refused(parent, m$refused,
                    if (!is.null(why) && length(why$rows) == length(m$refused)) why$reasons
                    else rep(conditionMessage(parent), length(m$refused)),
                    length(g), s2_forced, site = "grid", caller = "create_grid_polygons",
                    clipped = isTRUE(clip))
    }
    if (length(m$mended)) sf::st_geometry(grid_sf) <- m$g
    if (isTRUE(clip) && !s2_forced) .warn_grid_partial(grid_sf, clip_to, as_given)
  }
  .to_output_crs(grid_sf, crs_out)
}

#' Where a grid laid in degrees goes, for a boundary across longitude 180
#'
#' s2 writes a boundary across longitude 180 from -180 to 180, so its box runs
#' the long way round and a lattice laid from the west of that box, in steps
#' that do not end where the boundary does, left most of it without a cell and
#' said nothing.  The lattice stays where the box puts it when it reaches every
#' longitude of the boundary once.  Otherwise the boundary is turned to stand
#' clear of 180 (\code{.turn_lon()}), the grid is laid and clipped there, and
#' turned back.  A boundary round the globe or a pole has no longitude clear of
#' it: its box is every longitude (\code{.globe_box()}), and \code{globe} says
#' the lattice has to end where it began.
#'
#' A ring written with an edge wider than 180 degrees can mean the ground
#' across 180, as s2 and the rest of the package read it, or the long way
#' round.  A cell wider than the short way that leaves all of it out says the
#' long way was meant: the grid is laid as written, and the clip that leaves no
#' cell is refused.  Any other such ring is read the short way, with a warning.
#'
#' @param boundary The boundary in a geographic CRS, repaired.
#' @param followed The boundary with its edges followed in degrees, repaired.
#' @param given The boundary before its repair.
#' @param cellsize The cell width and height, checked.
#' @param hex Whether the cells are hexagons.
#' @return \code{NULL} to lay and clip the grid with the edges as s2 reads them;
#'   otherwise a list with \code{off}, the longitude turned to 0 (\code{NULL}
#'   for no turn), \code{boundary} and \code{bb}, both turned, and
#'   \code{globe}.
#' @keywords internal
#' @noRd
.grid_frame <- function(boundary, followed, given, cellsize, hex) {
  as_is <- list(off = NULL, globe = FALSE, boundary = followed, bb = sf::st_bbox(followed))
  g  <- sf::st_geometry(followed)
  fr <- .lon_frame(g)
  if (is.null(fr)) return(as_is)
  if (is.na(fr$off)) {
    return(list(off = 0, globe = TRUE, boundary = sf::st_sf(geometry = .turn_lon(g, 0)),
                bb = .globe_box(g, sf::st_geometry(given))))
  }
  turned <- .turn_lon(g, fr$off)
  # Parts cut at 180 meet there to the bit, so that they join.
  seam   <- 180 - fr$off - 360 * floor((180 - fr$off + 180) / 360)
  meet   <- function(p) {
    if (is.list(p)) return(structure(lapply(unclass(p), meet), class = class(p)))
    p[abs(p[, 1L] - seam) < 1e-9, 1L] <- seam
    p
  }
  turned <- sf::st_sfc(lapply(unclass(turned), meet), crs = sf::st_crs(turned))
  g  <- sf::st_geometry(boundary)
  bb <- sf::st_bbox(g)
  w <- as.numeric(bb[["xmax"]] - bb[["xmin"]])
  # The longitudes the lattice reaches as the box puts it, and those of each
  # polygon of the boundary, a whole number of turns apart.
  reach <- bb[["xmin"]] +
    c(0, if (hex) w else .grid_side_counts(c(w, 1), cellsize, bb)[1L] * cellsize[1L])
  arcs <- vapply(unclass(turned), function(s) range(s[[1L]][, 1L]), numeric(2)) + fr$off
  eps  <- 1e-9
  k    <- ceiling((reach[1L] - eps - arcs[1L, ]) / 360)
  inside <- arcs[2L, ] + 360 * k <= reach[2L] + eps
  # Hexagons stick out of the box by less than a cell.
  wide <- reach + if (hex) c(-1, 1) * cellsize[1L] else 0
  meets <- function(at, turns) any(vapply(-2:2, function(j) any(
    turns(j) & pmin(arcs[2L, ] + 360 * j, at[2L]) - pmax(arcs[1L, ] + 360 * j, at[1L]) > eps),
    logical(1)))
  long <- any(.lon_steps(sf::st_geometry(given)) > 180)
  # Where s2 wrote an edge the long way, the lattice can reach the boundary and
  # its cells, read the short way in turn, still miss it.
  if (all(inside) && !meets(wide, function(j) j != k)) {
    if (!any(.lon_steps(sf::st_geometry(followed)) > 180)) return(as_is)
    if (long && .lattice_covers(g, given, cellsize, hex, bb)) return(NULL)
  }
  if (long) {
    if (!meets(wide, function(j) TRUE) && cellsize[1L] >= fr$width) return(NULL)
    .warn_and_log(paste0(
      "create_grid_polygons(): `boundary` has an edge that spans more than 180 ",
      "degrees of longitude, so it is read the short way round, across longitude ",
      "180 (%.6g degrees wide), and the grid is laid there. Write the longitudes ",
      "past 180 (175 to 185) to say so, or add a vertex to the edge to have it ",
      "read the long way round."), fr$width)
  }
  list(off = fr$off, globe = FALSE, boundary = sf::st_sf(geometry = turned),
       bb = sf::st_bbox(turned))
}

#' Keep a move into degrees from making a boundary ambiguous
#'
#' A move writes a boundary across longitude 180 with edges from 175 to -175,
#' which read like the long way round.  One that had no such edge before the
#' move is written past 180 (175 to 185) instead.
#'
#' @param before,after The boundary before and after the move.
#' @return \code{after}.
#' @keywords internal
#' @noRd
.unwrap_moved <- function(before, after) {
  if (is.na(sf::st_crs(before)) || !.is_longlat(after) ||
      sf::st_crs(before) == sf::st_crs(after))
    return(after)
  g <- sf::st_geometry(after)
  a <- .across_180(g)
  ok <- if (.is_longlat(before))
    vapply(a$rows, function(i) max(.lon_steps(sf::st_geometry(before)[i])) <= 180, logical(1))
  else rep(TRUE, length(a$rows))
  if (!any(ok)) return(after)
  g[a$rows[ok]] <- sf::st_set_crs(a$unwrapped[ok], sf::st_crs(g))
  if (inherits(after, "sf")) sf::st_set_geometry(after, g) else g
}

# Whether the lattice laid from `bb` and clipped by s2 as it is covers the
# boundary, once.  FALSE without a trial for a lattice of over 1000 cells.
.lattice_covers <- function(g, given, cellsize, hex, bb) {
  n <- .grid_side_counts(as.numeric(c(bb[["xmax"]] - bb[["xmin"]],
                                      bb[["ymax"]] - bb[["ymin"]])), cellsize, bb)
  if (prod(as.numeric(n)) > 1000) return(FALSE)
  tryCatch({
    args <- list(sf::st_as_sfc(bb), cellsize = cellsize, square = !hex)
    if (!hex) args$n <- n
    cells <- sf::st_sf(geometry = do.call(sf::st_make_grid, args))
    cells <- .clip_cells(.safe_make_valid(cells), sf::st_union(g))
    # A cell s2 cannot measure counts nothing here; the grid refuses it by name.
    m     <- .mend_corners(sf::st_geometry(cells))
    cells <- m$g[setdiff(seq_along(m$g), m$refused)]
    # Over it, the cells lie on one another, or on ground outside.
    part <- sum(as.numeric(sf::st_area(cells))) / sum(.degree_areas(sf::st_geometry(given)))
    part >= 0.99 && part <= 1.02
  }, error = function(e) FALSE)
}

# `x` without the parts of its cells that only touch the boundary: the clip can
# write them as polygons with no width (1e-12 degrees or less), which hold no
# ground and which s2 refuses.
.without_touching <- function(x) {
  g    <- sf::st_geometry(x)
  thin <- function(p) {
    m <- p[[1L]]
    o <- m[1L, 1:2]
    a <- m[, 1L] - o[1L]; b <- m[, 2L] - o[2L]
    k <- nrow(m)
    area <- abs(sum(a[-k] * b[-1L] - a[-1L] * b[-k])) / 2
    area <= .GRID_SAME_CORNER * max(diff(range(a)), diff(range(b)))
  }
  bad <- .with_s2(.s2_refused(g))
  gone <- integer(0)
  for (i in bad) {
    p <- unclass(g[[i]])
    if (!inherits(g[[i]], "MULTIPOLYGON")) p <- list(p)
    p <- p[!vapply(p, thin, logical(1))]
    if (!length(p)) gone <- c(gone, i)
    else g[i] <- sf::st_sfc(if (length(p) == 1L) sf::st_polygon(p[[1L]])
                            else sf::st_multipolygon(p), crs = sf::st_crs(g))
  }
  if (length(bad)) sf::st_geometry(x) <- g
  if (length(gone)) x[-gone, ] else x
}

# `.s2_mend()` for clipped cells: a cell s2 still refuses loses the corners
# within .GRID_SAME_CORNER degrees of the one kept before them.
.mend_corners <- function(g) {
  m <- .with_s2(.s2_mend(g, split = FALSE))
  for (i in m$refused) {
    d <- tryCatch(.drop_repeated_vertices(m$g[i], tol = .GRID_SAME_CORNER),
                  error = function(e) NULL)
    if (!is.null(d) && !length(.with_s2(.s2_refused(d)))) {
      m$g[i]   <- d
      m$mended <- sort(c(m$mended, i))
      m$refused <- setdiff(m$refused, i)
    }
  }
  m
}

#' Clip a lattice in degrees to polygons that are not joined first
#'
#' @param cells The lattice, with \code{poly_id}.
#' @param parts An sfc of polygons.
#' @return The cells that meet a polygon, each cut to all of them, in the order
#'   of \code{cells}.
#' @keywords internal
#' @noRd
.clip_cells_parts <- function(cells, parts) {
  out <- .keep_polygonal(suppressWarnings(sf::st_intersection(cells, parts)))
  out <- out[order(out$poly_id), ]
  id  <- out$poly_id
  dup <- unique(id[duplicated(id)])
  if (!length(dup)) return(out)
  g <- .mend_corners(sf::st_geometry(out))$g
  for (i in dup) {
    at <- which(id == i)
    g[at[1L]] <- sf::st_union(g[at])
  }
  sf::st_set_geometry(out, g)[!duplicated(id), ]
}

#' Warn when a grid clipped in degrees leaves ground of its boundary out
#'
#' The cells are set against the largest polygon of the boundary as given,
#' measured from its corners without s2 (\code{.degree_areas()}), and against
#' the boundary they were clipped to.  Both can only be too small, where
#' polygons overlap or edges cross, so a shortfall is ground without a cell.
#'
#' @param cells The clipped cells.
#' @param clip_to,given The boundary clipped to, and as given.
#' @return \code{invisible(NULL)}.
#' @keywords internal
#' @noRd
.warn_grid_partial <- function(cells, clip_to, given) {
  # NA for cells s2 cannot measure; the caller has refused those.
  got  <- tryCatch(sum(as.numeric(sf::st_area(cells))), error = function(e) NA_real_)
  want <- max(.degree_areas(sf::st_geometry(given)),
              if (length(clip_to) == 1L) as.numeric(sf::st_area(clip_to)))
  if (!is.finite(got) || !is.finite(want) || got >= 0.99 * want) return(invisible(NULL))
  .warn_classed("spatialkit_grid_partial", paste0(
    "create_grid_polygons(): the cells of this grid, laid in degrees, cover ",
    "%.1f%% of `boundary` or less, so points in the rest of it have no cell. ",
    "Pass a projected `crs` and a `cellsize` in its units, or size the grid by ",
    "`target_cells` or `n`, which lays it in a projected CRS and returns it in ",
    "degrees."), floor(1000 * got / want) / 10)
  invisible(NULL)
}

# Square metres of each polygon of `g`, its edges straight in degrees and read
# the short way round: the integral of sin(latitude) over the longitudes, on
# s2's sphere.  A ring round a pole has no such area and counts 0.
.degree_areas <- function(g) {
  one <- function(r) {
    d <- diff(r[, 1L])
    d <- (d - 360 * round(d / 360)) * pi / 180
    if (!all(is.finite(r[, 1:2])) || abs(sum(d)) > 1e-6) return(0)
    y <- r[, 2L] * pi / 180
    a <- y[-length(y)]; b <- y[-1L]
    m <- ifelse(abs(b - a) < 1e-6, sin((a + b) / 2), (cos(a) - cos(b)) / (b - a))
    abs(sum(d * m))
  }
  poly <- function(p) { a <- vapply(p, one, numeric(1)); max(0, 2 * a[1L] - sum(a)) }
  as.numeric(unlist(lapply(unclass(g), function(s) {
    if (!length(s)) return(0)
    if (inherits(s, "MULTIPOLYGON")) vapply(unclass(s), poly, numeric(1)) else poly(unclass(s))
  }), use.names = FALSE)) * 6371010^2
}

# The degrees of longitude each edge of the polygons of `g` spans as written.
.lon_steps <- function(g) {
  s <- function(p) if (is.matrix(p)) abs(diff(p[, 1L])) else
    if (is.list(p)) unlist(lapply(unclass(p), s), use.names = FALSE)
  out <- unlist(lapply(unclass(g), s), use.names = FALSE)
  out <- out[is.finite(out)]
  if (length(out)) out else 0
}

#' Add vertices along the edges of polygons in degrees, on the lines between
#' their ends
#'
#' s2 reads an edge as the great circle between its ends.  Between two corners
#' 40 degrees apart at latitude 50 it runs 1.9 degrees north of the parallel, so
#' a box in degrees lost the ground along its south side, and the ground s2 gave
#' it north of its box had no cell.  Edges are read as straight in degrees, as
#' \code{.follow_edges()} reads a boundary's before a move.  Each new vertex is
#' computed from the edge's lower end, so an edge two polygons share is split
#' the same way in both.  Edges within a degree of longitude, along a meridian
#' or with an end at a pole (whose longitude says nothing) are left as they
#' are, and a boundary's edge that spans more than 180 degrees is read the
#' short way round, as s2 reads it.
#'
#' @param g An sfc of polygons in degrees.
#' @param at \code{NULL} to split an edge into equal parts of at most a degree;
#'   otherwise the sorted longitudes to split it at.
#' @param short Whether an edge wider than 180 degrees is read the short way
#'   round.  A cell's is not.
#' @return \code{g} with vertices added.
#' @keywords internal
#' @noRd
.along_parallels <- function(g, at = NULL, short = !is.null(at)) {
  eps <- 1e-9
  if (!is.null(at)) {
    at <- sort(c(at - 360, at, at + 360))
    at <- at[c(TRUE, diff(at) > eps)]
  }
  ring <- function(m) {
    if (is.list(m)) return(structure(lapply(unclass(m), ring), class = class(m)))
    k <- nrow(m)
    if (k < 2L) return(m)
    a  <- m[-k, , drop = FALSE]; b <- m[-1L, , drop = FALSE]
    d  <- b[, 1L] - a[, 1L]
    # A boundary's edge from 70 to -170 runs across 180, as s2 reads it.
    if (short) d <- d - 360 * round(d / 360)
    dx <- abs(d)
    go <- dx > 1 + eps & (!short | dx < 180) &
      pmax(abs(a[, 2L]), abs(b[, 2L])) < 90 - eps
    if (!any(go)) return(m)
    parts <- lapply(seq_len(k - 1L), function(i) {
      if (!go[i]) return(a[i, , drop = FALSE])
      flip <- d[i] < 0
      lo <- if (flip) b[i, ] else a[i, ]
      hi <- if (flip) a[i, ] else b[i, ]
      x <- if (is.null(at)) {
        n <- ceiling(dx[i] - eps)
        lo[1L] + dx[i] * seq_len(n - 1L) / n
      } else at[at > lo[1L] + eps & at < lo[1L] + dx[i] - eps]
      if (!length(x)) return(a[i, , drop = FALSE])
      s   <- (x - lo[1L]) / dx[i]
      new <- outer(1 - s, lo) + outer(s, hi)
      new[, 1L] <- if (max(lo[1L], hi[1L]) < lo[1L] + dx[i] - eps)
        ifelse(x > 180, x - 360, x) else x
      # A parallel stays one to the bit.
      if (lo[2L] == hi[2L]) new[, 2L] <- lo[2L]
      if (flip) new <- new[rev(seq_along(x)), , drop = FALSE]
      rbind(a[i, ], new, deparse.level = 0)
    })
    out <- rbind(do.call(rbind, parts), m[k, ], deparse.level = 0)
    dimnames(out) <- NULL
    out
  }
  # Only the geometries with such an edge are rebuilt.
  wide <- which(vapply(unclass(g), function(s) max(.lon_steps(list(s))), numeric(1)) > 1 + eps)
  if (length(wide))
    g[wide] <- sf::st_sfc(lapply(unclass(g[wide]), ring), crs = sf::st_crs(g))
  g
}

# `g` without the vertices .along_parallels() gave it, which its edges run
# through in a straight line in degrees, so that they can be split where the
# lattice is.  No edge grows to 179 degrees.
.joined_straight <- function(g) {
  ring <- function(m) {
    if (is.list(m)) return(structure(lapply(unclass(m), ring), class = class(m)))
    k <- nrow(m)
    if (k < 5L || !all(is.finite(m[, 1:2]))) return(m)
    d  <- diff(m[, 1L]); d <- d - 360 * round(d / 360)
    e  <- diff(m[, 2L])
    i  <- seq_len(k - 2L)
    on <- d[i] * d[i + 1L] > 0 &
      abs(d[i] * e[i + 1L] - e[i] * d[i + 1L]) < 1e-10 * pmin(abs(d[i]), abs(d[i + 1L]))
    keep <- c(TRUE, !on, TRUE)
    run <- abs(d[1L])
    for (v in 2:(k - 1L)) {
      if (!keep[v] && run + abs(d[v]) >= 179) keep[v] <- TRUE
      run <- if (keep[v]) abs(d[v]) else run + abs(d[v])
    }
    if (sum(keep) < 4L) return(m)
    m[keep, , drop = FALSE]
  }
  sf::st_sfc(lapply(unclass(g), ring), crs = sf::st_crs(g))
}

# The longitudes of the corners of `g`, sorted, those within rounding of one
# another taken once.
.lon_breaks <- function(g) {
  x <- sort(unique(unlist(lapply(unclass(g), function(s) s[[1L]][, 1L]), use.names = FALSE)))
  if (length(x) > 1L) x[c(TRUE, diff(x) > 1e-9)] else x
}

#' The number of square cells along each side of a grid
#'
#' \code{sf::st_make_grid()} counts \code{ceiling(span / cellsize)} cells on
#' a side, so a side that is a whole number of cells up to rounding gains a
#' row or column.  A side that exceeds a whole number of cells by no more
#' than the margin of an edge (\code{.edge_tol(bb)}) is that number here,
#' the rule \code{.block_occupied_fast()} applies to a quotient.  The margin
#' is absolute, so the strip of the boundary such a count leaves outside the
#' grid is never wider than the margin \code{.build_point_cell_index()}
#' joins a point to a cell with, however many cells the side holds.
#'
#' @param span The width and height of the bounding box.
#' @param cellsize The cell width and height.
#' @param bb The bounding box the margin is taken from.
#' @return Integer vector of two counts, each at least 1.
#' @keywords internal
#' @noRd
.grid_side_counts <- function(span, cellsize, bb) {
  q <- span / cellsize
  f <- floor(q)
  q <- ifelse(is.finite(q) & q - f <= .edge_tol(bb) / cellsize, f, q)
  as.integer(pmax(1, ceiling(q)))
}

#' Drop the parts of grid cells that lie within the margin of the cell's edge
#'
#' After the clip of a lattice to a boundary, a cell whose edge lies on the
#' boundary's edge up to rounding meets the boundary in a strip no wider
#' than that rounding.  Such a part lies wholly within \code{tol} of the
#' cell's edge, so it does not meet the cell shrunk by \code{tol}.  Only
#' parts whose area is at most the cell's bounding-box perimeter times
#' \code{tol} can be such strips, and only those are shrunk and tested.
#'
#' @param parts The clipped cells, with the \code{poly_id} of the lattice
#'   cell each came from.
#' @param lattice The lattice before the clip, with \code{poly_id}.
#' @param tol The margin of an edge (\code{.edge_tol()}).
#' @return \code{parts} without those strips.
#' @keywords internal
#' @noRd
.drop_edge_slivers <- function(parts, lattice, tol) {
  if (!nrow(parts) || !(tol > 0)) return(parts)
  bb  <- sf::st_bbox(sf::st_geometry(lattice)[1L])
  per <- 2 * (as.numeric(bb[["xmax"]] - bb[["xmin"]]) +
                as.numeric(bb[["ymax"]] - bb[["ymin"]]))
  # In the CRS's unit squared, as the bound is: sf::st_area() gives square
  # metres for a unit it has no name for, and a strip was kept in a unit of
  # 3.28 m that was dropped in metres (.planar_area()).
  a <- suppressWarnings(.planar_area(parts))
  cand <- which(is.finite(a) & a <= 1.01 * per * tol)
  if (!length(cand)) return(parts)
  cells <- sf::st_geometry(lattice)[match(parts$poly_id[cand], lattice$poly_id)]
  inner <- suppressWarnings(sf::st_buffer(cells, -tol))
  reach <- vapply(seq_along(cand), function(i)
    !sf::st_is_empty(inner[i]) &&
      lengths(sf::st_intersects(sf::st_geometry(parts)[cand[i]], inner[i])) > 0L,
    logical(1))
  drop <- cand[!reach]
  if (length(drop)) parts[-drop, , drop = FALSE] else parts
}


# -----------------------------------------------------------------------------
# Unified Tessellation Builder
# -----------------------------------------------------------------------------

#' Build Voronoi, triangle, hex or square cells from points
#'
#' Builds the cells the rest of the pipeline works on. It wraps the four tessellation methods behind one interface that handles
#' CRS projection, clipping and stable cell IDs the same way, and returns the
#' cells together with the point-to-cell index. The return shape does not
#' change with `method`, so comparing `"voronoi"` with `"hex"` takes one
#' argument. [create_voronoi_polygons()] and [create_grid_polygons()] are its
#' parts; [assign_features_to_polygons()] and [summarize_by_cell()] take its
#' cells next.
#'
#' @section Choosing a method:
#' `"voronoi"` gives one cell per point, so the resolution follows sampling
#' density. Use it when the observations themselves define the cells, or on
#' seeds placed with [get_voronoi_seeds()] to set the count. `"hex"` and
#' `"square"` give equal-area cells on a fixed grid, so you set the cell size
#' and the data do not; hexagons avoid the axis-aligned artefacts of squares
#' and put all six neighbours of a cell at the same distance. `"triangles"`
#' returns the Delaunay triangulation, for interpolation and adjacency work;
#' it is not meant as an aggregation unit.
#'
#' `"voronoi"` and `"triangles"` are built on the points' vertices: a
#' MULTIPOINT feature with several vertices gets one cell (or triangle
#' corner) per vertex, and its `index` entry is the smallest `cell_id` among
#' the cells it touches (see [create_voronoi_polygons()]). Points on one
#' circle, such as the four corners of each square of a lattice, have more
#' than one Delaunay triangulation. They are triangulated in coordinates
#' centred on the middle of their bounding box, divided by its diagonal and
#' rounded to multiples of 2^-30 of it, so they are split the same way in
#' any unit or origin, except for a point with a coordinate within rounding
#' error of the midpoint between two such multiples.
#'
#' @section Setting the cell count from a profile or selection:
#' `approx_n_cells` accepts, besides a number, what the level-selection step
#' returned: the integer vector of ranked candidates from
#' [determine_optimal_levels()] (its first element is used; its `NA` is
#' refused with a note on where it came from), a [select_resolution()] result
#' (its `$best`), or a [resolution_profile()]. A profile built without an
#' `estimate` is read with `select_resolution()` by `cp`; one built with
#' `estimate` is read by `criterion = "auto"`, the rule that goes with its
#' estimate: a size for pooled values, the lowest leave-one-out error for
#' plain means. The count used is returned as `params$approx_n_cells` and
#' where it came from as `params$approx_n_cells_from` (`NULL` for a plain
#' number).
#'
#' A count read off a selection or a profile raises a warning of class
#' `"spatialkit_bound_chosen"` when its optimum sits on a bound of the ladder
#' and one of class `"spatialkit_no_structure"` when one cell for the whole
#' layer scores as well (for a count set by a size: when cells of that size
#' predict no better than one mean; the count stands). A profile without an
#' estimate and with no `cp` to read is an error (class
#' `"spatialkit_no_default_criterion"` when another criterion is finite). See
#' [resolution_profile()].
#'
#' A count read off a profile or selection is a number of k-means cells:
#' every one occupied, and small where the points are dense. A lattice lays
#' that many equal cells over the whole boundary, so on clustered points many
#' of them hold no point; on evenly spread points it matches.
#' `params$cells_occupied` and `params$cells_empty` report how the points
#' filled the grid, and a count that came from a profile or selection warns
#' when fewer than three quarters of it are occupied. For cells that follow
#' the points, seed a Voronoi tessellation with
#' `get_voronoi_seeds(method = "kmeans", n = <the selection>, sample_points = <the points>)`:
#' given the `select_resolution()` result or the profile itself, it returns
#' the centres of the partition the profile scored, whose Voronoi cells are
#' the cells the criteria judged (refitted to every point when the profile,
#' without an estimate, was fitted to a subsample). Seeds made that way carry
#' the hull of `sample_points` as their cover, so the cells built on them hold
#' every point; made with neither `sample_points` nor a boundary, they carry
#' the hull of the points the profile was computed on.
#'
#' @section Coordinate reference systems:
#' When exactly one of `points_sf` and `boundary` has a CRS, the other is
#' interpreted in it, with a warning. CRS-less points, and a CRS-less boundary
#' given with projected points, are read as [harmonize_crs()] does; CRS-less
#' points that do not look like lon/lat cannot take a geographic boundary's
#' CRS and are refused with an error. A CRS-less boundary given with lon/lat
#' points is read as lon/lat when its coordinates fit the lon/lat envelope,
#' and refused with an error otherwise. When neither has one, both are read
#' by the lon/lat test of [ensure_projected()]: taken as EPSG:4326 and
#' projected when the points look like degrees (a boundary whose coordinates
#' do not fit the lon/lat envelope is then refused with an error), otherwise
#' left in the same unnamed planar space. A boundary without a CRS that `crs`
#' stamps with a geographic CRS is tested for a latitude beyond 90 as well.
#'
#' Whenever the local projected CRS of [ensure_projected()] is picked for
#' lon/lat points, or CRS-less ones taken as lon/lat (no `crs`, or a
#' geographic one), a hex or square grid with a boundary is laid in it unless
#' it distorts areas across the boundary by more than 1 percent (Web Mercator
#' over a near-global extent, say). The grid is then laid, and the points
#' indexed, in the equal-area CRS `ensure_projected(purpose = "area")` picks
#' for the boundary, with a logged warning, as [create_grid_polygons()] does,
#' so the cells stay equal-area.
#'
#' Seeds that carry the record of how their count was set
#' (`attr(, "count_rule")`) were scored in the CRS the profile worked in, each
#' row in the cell of its nearest centre. When the record says they are the
#' centres it scored and holds them (the seeds of a [select_resolution()]
#' result, or those a seeding function returns for one), `method = "voronoi"`
#' builds their cells in that CRS, with no `crs` or a geographic one, whatever
#' CRS the seeds arrive in, and returns them there or in the geographic `crs`;
#' see "Seeds a profile scored" in [create_voronoi_polygons()]. Voronoi cells
#' built in another projected CRS, named in `crs`, are the nearest-seed cells
#' of that CRS, so a row near a boundary can fall in the neighbouring cell,
#' and [summarize_by_cell()] then reports that the cells are not the ones
#' scored. Voronoi cells returned in a geographic `crs` can hold two corners
#' at one point where four seeds stand the same distance from a corner
#' (gridded locations), which sf's spherical engine (s2) refuses; "Polygons
#' in degrees" in [spatialkit-geometry] says what still stops on them.
#'
#' @section Points on edges and outside every cell:
#' The edge of a cell has a margin of one part in 1e10 of the largest
#' coordinate of the cells, at most a millionth of the diagonal of their
#' bounding box and at least four times the spacing of doubles at that
#' coordinate. A point within that margin of a cell's edge is in that cell,
#' and a point in two or more cells (on a shared edge, or within that margin
#' of it) takes the smallest `cell_id` among them, so a lattice point on a
#' cell edge takes the same cell in any unit or origin.
#'
#' A point outside every cell is snapped to the nearest cell only when it is
#' within a thousandth of the median cell width of it, and a point the same
#' distance from two cells, to one part in ten million, takes the smaller
#' `cell_id`. For cells in degrees the distances of the snap are taken on the
#' sphere, in metres, whatever [sf::sf_use_s2()] says, and the width is taken
#' as an arc of the sphere, as the margin is. Points outside the study area
#' are left as `NA`, so a summary built from `index` counts only the points
#' the tessellation covers. When any point is `NA`, a warning of class
#' `"spatialkit_unassigned"` gives the number
#' (`tryCatch(spatialkit_unassigned = )` catches it; the condition carries
#' `n` and `total`).
#'
#' For `"voronoi"` and seeds (a layer a seeding function returned, the seeds
#' of a [select_resolution()] result, or points given with a `cover`),
#' `index` holds the cell each seed generates, whether the seed lies inside
#' the boundary or not: a k-means seed outside a boundary that is not convex
#' has its cell, the part of the study area nearer it than any other seed.
#' Only a seed whose cell the clip removed whole, or one without a location
#' (an empty geometry, or a coordinate that is not finite or lies beyond
#' 1e150), is `NA`, and the warning then names seeds. See
#' [create_voronoi_polygons()].
#'
#' For `"voronoi"` and `"triangles"`, points so far from the origin of their
#' CRS that doubles there are spaced more than a millionth of their extent
#' apart (0.125 at 1e15, beside a layer a few kilometres across) have the
#' cells' edges and their own cells read at that rounding; the cells are
#' built, and a warning of class `"spatialkit_xy_imprecise"` gives the
#' spacing and the extent. For `"hex"` and `"square"` the grid's warning says
#' the same of the boundary (see [create_grid_polygons()]).
#'
#' @param points_sf An sf object with POINT/MULTIPOINT geometry. Points that
#'   mix XY and XYZ (or XYM), or that carry M, are read in x and y, since sf
#'   reads a layer in the dimension of its first geometry and GEOS refuses M.
#' @param boundary Polygonal sf/sfc study area. Required for
#'   `method = "hex"` and `method = "square"`, which have no extent of their
#'   own to lay a grid over and stop without it; pass the study-area polygon,
#'   or build one from the points with [clip_target_for()]. Optional for
#'   `method = "voronoi"` and `method = "triangles"`, which derive their extent
#'   from the points themselves (for `"voronoi"`, from `cover` when there is
#'   one) and use `boundary` only to clip the result when `clip = TRUE`. When
#'   `points_sf` holds seeds and not the observations, pass the study area
#'   here or the observations as `cover`: seeds lie inside the data, and cells
#'   clipped to the seeds' own hull leave its edge uncovered. "Coordinate
#'   reference systems" says how a boundary in another CRS, or with none, is
#'   read. Rows without a location, rows the repair leaves without a polygon,
#'   vertices at a latitude beyond 90 and mixed dimensions are handled as
#'   "Boundaries" in [spatialkit-geometry] says.
#' @param method One of `"voronoi"` (default), `"triangles"`, `"hex"` or
#'   `"square"`; see "Choosing a method".
#' @param approx_n_cells Approximate number of cells. Read by `method = "hex"`
#'   and `"square"` only: `"voronoi"` grows one cell per input point and
#'   `"triangles"` one triangle per neighbouring triple, so neither has a
#'   count to set, and both warn that the argument was ignored. For a Voronoi
#'   cell count, place the seeds with [get_voronoi_seeds()] and tessellate
#'   those, passing the study area as `boundary` or the observations as
#'   `cover` (seeds made from a boundary or from `sample_points` carry their
#'   cover with them). For hex grids the target is adjusted for packing
#'   density; the count after clipping to an irregular boundary can differ
#'   from it. A selection, a profile or the ranked levels of
#'   [determine_optimal_levels()] are read as "Setting the cell count from a
#'   profile or selection" says. [determine_optimal_levels()] returns `NA`,
#'   which this argument refuses, when its WSS curve has no elbow.
#' @param cellsize Numeric cell size, in the units of the working CRS.  Read by
#'   \code{method = "hex"} and \code{"square"} only; the other two methods warn
#'   that it was ignored.  When both \code{cellsize} and \code{approx_n_cells}
#'   are given, \code{cellsize} wins and \code{approx_n_cells} is ignored with
#'   a logged warning; supply one or the other.  With a geographic \code{crs}
#'   it is in that CRS's degrees, and the grid is laid in degrees, as
#'   [create_grid_polygons()] lays it; where s2 refuses a row of
#'   \code{boundary} or a cell even repaired, the call stops with an error of
#'   class \code{"spatialkit_cells_degenerate"} that says to pass a projected
#'   \code{crs} or to size the grid by \code{approx_n_cells}.  A side of the
#'   boundary's bounding box that exceeds a whole number of square cells by
#'   no more than a margin of one part in 1e10 of the largest coordinate of
#'   the boundary, at most a millionth of the diagonal of its bounding
#'   box and at least four times the spacing of doubles at that coordinate,
#'   gets that number of cells (see [create_grid_polygons()]).
#' @param cover Optional sf or sfc layer the cells have to hold: the
#'   observations (points), or a polygon. Read by `method = "voronoi"` when
#'   there is no `boundary`: the boundary is then derived from the cover (the
#'   convex hull of its points, or its polygons, grown by 2 percent of the
#'   diagonal) instead of from the hull of `points_sf`. Pass it when
#'   `points_sf` holds seeds. When `NULL`, the cover the seeding functions
#'   attach to their result is used (`attr(points_sf, "cover")`: the boundary
#'   the seeds were drawn in, or the hull of the points they were clustered
#'   from), so `build_tessellation(voronoi_seeds_kmeans(obs, k))` holds every
#'   observation without it; `rbind()` of seed layers drops that attribute.
#'   Seeds with neither a boundary nor a cover are tessellated over their own
#'   hull, with a warning of class `"spatialkit_no_cover"`. A cover with no
#'   CRS is read in the coordinates of `points_sf`; one in another CRS is
#'   transformed. With a `boundary` (and for the other methods) the cover
#'   sizes nothing: when it is a point layer, the number of its points that
#'   fall outside every cell is returned as `params$cover_outside`, with a
#'   warning of class `"spatialkit_unassigned"` when it is not 0. A cover,
#'   given or attached, that mixes XY and XYZ (or XYM) geometries, or that
#'   carries M, is read in x and y. A row of the cover with a coordinate
#'   that is not finite or lies beyond 1e150, read as given before any move,
#'   is read as an empty row. See [create_voronoi_polygons()].
#' @param expand Buffer distance, in the working CRS's units, by which the
#'   Voronoi boundary is grown before the diagram is built. Applied by
#'   `method = "voronoi"` only; the `"hex"`, `"square"` and `"triangles"`
#'   methods ignore it (the value you passed is still echoed back in
#'   `params$expand`). With `clip = TRUE` the cells are clipped to the grown
#'   boundary, which is the one returned as `boundary`: cells reach `expand`
#'   beyond the study area, and a point up to `expand` outside it is indexed.
#' @param clip Logical; clip the cells to the boundary. Default `TRUE`.
#' @param keep_duplicates Logical. With \code{FALSE} (the default), points
#'   are merged before a Voronoi diagram or a Delaunay triangulation is built
#'   when they round to one point in coordinates centred on the middle of
#'   their bounding box, divided by its diagonal and rounded to 2^-30 of it,
#'   so points within about a billionth of the extent of each other count as
#'   coincident in any unit or origin. With \code{TRUE} only points at
#'   exactly one location are merged. Every point is indexed to the cell
#'   that holds it.
#' @param crs Optional target CRS: anything [sf::st_crs()] accepts, including
#'   an sf or sfc layer, whose CRS is used. A projected CRS is the working
#'   CRS. A geographic one (EPSG:4326, say) is the CRS the result is returned
#'   in: the cells are built in the local projected CRS [ensure_projected()]
#'   picks for the points, indexed there, and then transformed with long edges
#'   densified, so Voronoi cells are nearest-point cells on the ground and
#'   grid cells are laid in metres rather than degrees. The exception is a hex
#'   or square grid sized by `cellsize`, which is in degrees and so is laid in
#'   degrees. "Coordinate reference systems" gives the equal-area grid, the
#'   CRS of seeds a profile scored, and what s2 refuses in degrees.
#' @param quiet Logical; suppress this function's progress \code{message()}s.
#'   It does not silence R warnings, nor the package's console log echo
#'   (see \code{\link{spatialkit_quiet}} for that). Default \code{FALSE}.
#' @return A list with components:
#'   \describe{
#'     \item{`cells`}{An sf polygon layer, one row per cell. It always carries
#'       a `cell_id` column; the `"hex"` and `"square"` methods also carry
#'       `poly_id`, which holds the same values and follows the numbering of
#'       [create_grid_polygons()], not that of
#'       [create_grid_polygons_cached()]. Pass `polygon_id_col = "cell_id"`
#'       to [assign_features_to_polygons()] and `id_col = "cell_id"` to
#'       [summarize_by_cell()] and [cell_values_at()] to keep that name
#'       through the pipeline. With the defaults, Voronoi and triangle cells,
#'       which carry only `cell_id`, have their IDs read from `cell_id` and
#'       returned as `poly_id`.}
#'     \item{`index`}{Integer vector of `cell_id` values, one per row of
#'       `points_sf`, and `NA` for a point that falls inside no cell, that is,
#'       one outside the study area. For seeds it holds the cell each seed
#'       generates. "Points on edges and outside every cell" gives the rules
#'       for points on an edge, points snapped to a cell, seeds and the
#'       warnings.}
#'     \item{`boundary`}{The boundary used (possibly derived and/or
#'       reprojected, and for `"voronoi"` grown by `expand`).}
#'     \item{`method`}{The method actually used.}
#'     \item{`params`}{The parameters the tessellation was built with, plus
#'       `snapped`, the record of that nearest-cell repair: a list with `n`,
#'       `which` (row positions in `points_sf`) and `distance` (how far
#'       outside every cell each sat, in CRS units, and in metres for cells
#'       in degrees; a point within the margin
#'       of an edge is in that cell and is not listed), which for seeds lists
#'       only those whose `index` entry is the cell they were snapped to;
#'       `n_outside`, the number
#'       of points of `points_sf` that fall in no cell (the `NA`s of
#'       `index`); and `cover_outside`, the number of `cover` points in no
#'       cell when a point `cover` was checked against the cells (`NULL`
#'       otherwise). For `"voronoi"` also `boundary_source`, where the
#'       boundary came from: `"boundary"`, `"cover"`, `"seeds' cover"` or
#'       `"points"`, and, when `points_sf` is a layer of seeds that records
#'       the kind of partition that placed it (see [get_voronoi_seeds()]),
#'       `partition`: that record, a list with `kind`, `init`,
#'       `density_power` and `density_k` and, for seeds a seeding function
#'       placed itself, `iter`, `iter_max` and `converged`. The cells are
#'       the Voronoi cells of the seeds whatever kind placed them. For
#'       `"hex"` and
#'       `"square"` also `cells_occupied` and `cells_empty`, the number of
#'       cells that hold at least one point and that hold none.
#'       `count_rule`, the record of how the count was set, is present on
#'       two paths, and the cells then carry it too as
#'       `attr(cells, "count_rule")`. For `"voronoi"`, when `points_sf`
#'       carries one (`attr(points_sf, "count_rule")`: the seeds of a
#'       [select_resolution()] result, or seeds [get_voronoi_seeds()] or
#'       [voronoi_seeds_kmeans()] placed from one): the record as the seeds
#'       carry it, whose `scored_cells` says whether these are the cells the
#'       profile scored, and `FALSE` when the seeds are fewer or more than
#'       its count. For `"hex"` and `"square"`, when `approx_n_cells`
#'       is a selection that carries a record, or a profile built with an
#'       `estimate`, and no `cellsize` is given: that record with
#'       `scored_cells` `FALSE`, since a lattice at that count is not the
#'       partition the profile scored. [assign_features_to_polygons()]
#'       copies the record to the rows it assigns, and [summarize_by_cell()]
#'       checks its result against it.}
#'   }
#' @family cell building
#' @examples
#' library(sf)
#' set.seed(1)
#' pts <- st_as_sf(
#'   data.frame(x = 5e5 + runif(20, 0, 100), y = 5e6 + runif(20, 0, 100)),
#'   coords = c("x", "y"), crs = 32632
#' )
#' tess <- build_tessellation(pts, method = "voronoi", quiet = TRUE)
#' tess$cells
#' @export
build_tessellation <- function(
    points_sf, boundary = NULL,
    method = c("voronoi", "triangles", "hex", "square"),
    approx_n_cells = NULL, cellsize = NULL, expand = 0,
    clip = TRUE, keep_duplicates = FALSE, crs = NULL, quiet = FALSE,
    cover = NULL
) {
  # A tie of a neighbour search that the rounding of the coordinates can
  # have parted is said once, when the call returns (.tie_watch()).
  tie_end <- .tie_watch("build_tessellation", "points_sf")
  on.exit(tie_end(returnValue(tie_end), points_sf), add = TRUE)
  .msg <- function(...) if (!quiet) message(...)
  method <- match.arg(method)
  # Polygon or line features are refused here, although make_folds(),
  # resolution_profile() and the other steps of the pipeline reduce them to
  # points on their own: say how to proceed, not only what was found.
  tryCatch(.assert_sf(points_sf, c("POINT", "MULTIPOINT"), "points_sf",
                      caller = "build_tessellation"),
           error = function(e) {
             gt <- if (inherits(points_sf, "sf"))
               as.character(sf::st_geometry_type(points_sf, by_geometry = TRUE))
             hint <- if (any(gt %in% c("POLYGON", "MULTIPOLYGON", "LINESTRING",
                                       "MULTILINESTRING")))
               paste0(" Reduce polygon or line features to points first, e.g. ",
                      "coerce_to_points(points_sf, \"auto\"), as make_folds() ",
                      "and resolution_profile() do.")
             else ""
             stop(paste0(conditionMessage(e), hint), call. = FALSE)
           })
  .check_boundary_arg(boundary, "build_tessellation")
  .check_boundary_arg(cover, "build_tessellation", label = "cover",
                      what = "point or polygon")
  # The points, the boundary and the cover are read in XY when they mix XY
  # and XYZ (or XYM) geometries or carry M (.xy_if_mixed_or_m()), before
  # any of them is moved, read or handed on: sf reads a layer in the
  # dimension of its first geometry, so the transform, the index and the
  # read of the coordinates stopped with sf's, GEOS's or base R's message,
  # and GEOS stopped on M.  The cells are new geometry and none of the three
  # is returned, so nothing is said.  A layer XY or XYZ throughout takes its
  # old path.  Points in an sfc_GEOMETRY column are read as the same points
  # in sfc_POINT, or sfc_MULTIPOINT (.typed_points()): sf::st_coordinates()
  # refuses that class, and on the column sf::st_cast() returns the union
  # and the joins stop with "Not compatible with STRSXP".  A cover of such
  # points is read the same way.
  points_sf <- .xy_if_mixed_or_m(.typed_points(points_sf))
  if (!is.null(boundary)) boundary <- .xy_if_mixed_or_m(boundary)
  if (!is.null(cover)) cover <- .xy_if_mixed_or_m(.typed_points(cover))
  # A point with a coordinate that is not finite or lies beyond 1e150 has no
  # location.  It is read as given, before any move, and emptied
  # (.empty_unlocated()), so every method reads it as an empty point: it
  # takes no part in the cells and is NA in `index`, counted with the empty
  # points.  A move into another CRS can put a northing of 1e200 at a
  # finite place.  A row of the cover is read the same way: one point at
  # Inf or 1e200 set the whole cover aside, and a polygon with such a vertex
  # was moved as a smaller shape, or one far larger.
  points_sf <- .empty_unlocated(points_sf)
  if (!is.null(cover)) cover <- .empty_unlocated(cover)
  # A row of `boundary` without a location is left out (.boundary_located()),
  # read as given: an empty row came out of the repair below as an empty
  # line, and the hex and square grids refused a square beside it as "not
  # polygonal".  A boundary with no row left, or in degrees with a latitude
  # beyond 90, is refused.
  nothing_b <- "no cell can be built in it"
  boundary <- .boundary_located(boundary, "build_tessellation", nothing_b)
  # A layer as `crs` means its CRS (as ensure_projected(target_crs =) reads
  # it); passed on as it was, it stopped with "the condition has length > 1".
  if (inherits(crs, c("sf", "sfc"))) crs <- sf::st_crs(crs)
  # The points as they arrived, and the cover that came with them: the
  # `cover` argument, else the one a seeding function attached.  Both are
  # read before the points are moved, and the cover is moved the same way
  # where it is used (see .cover_follow()).
  points_in  <- points_sf
  cover_attr <- attr(points_sf, "cover", exact = TRUE)
  cover_geom <- if (!is.null(cover)) sf::st_geometry(cover)
                else if (inherits(cover_attr, c("sf", "sfc")))
                  .empty_unlocated(.xy_if_mixed_or_m(sf::st_geometry(cover_attr)))
                else NULL

  # The level-selection step's own answer is accepted here, so the count
  # need not be carried between the two calls by hand.
  # Only the count is read here, never the seeds, so a selection off a
  # profile fitted to a subsample refits nothing (.without_refit()).
  n_cells <- .without_refit(
    .resolve_cell_count(approx_n_cells, "approx_n_cells", "build_tessellation"))
  approx_n_cells      <- if (is.null(n_cells)) NULL else n_cells$n
  approx_n_cells_from <- if (is.null(n_cells)) NULL else n_cells$from

  # `approx_n_cells` and `cellsize` size the hex and square lattices and
  # nothing else: Voronoi grows one cell per input point and Delaunay one
  # triangle per neighbouring triple, so neither has a count to set.  Both used
  # to be dropped in silence, so `build_tessellation(pts, method = "voronoi",
  # approx_n_cells = 25)` returned one cell per observation -- the degenerate
  # case -- with nothing to say 25 had been asked for.  Warn rather than stop:
  # the call still produces a valid tessellation, just not the one intended.
  #
  # Neither method records the ignored request in `params`: the voronoi
  # branch returns create_voronoi_polygons()'s own list, which has no slot
  # for either argument, and the triangles branch no longer echoes
  # `approx_n_cells` back (a count that sized nothing, beside the "count
  # used" the documentation says `params$approx_n_cells` holds).
  if (!method %in% c("hex", "square")) {
    ignored <- c(if (!is.null(approx_n_cells)) "approx_n_cells",
                 if (!is.null(cellsize)) "cellsize")
    if (length(ignored) > 0L)
      .warn_and_log(
        "build_tessellation(method = \"%s\") ignores the grid-sizing %s %s. `params` does not record the request either. %s",
        method,
        if (length(ignored) > 1L) "arguments" else "argument",
        paste(sprintf("`%s`", ignored), collapse = " and "),
        if (identical(method, "voronoi"))
          paste("Voronoi grows",
                "one cell per input point: to control the cell count, place",
                "seeds with get_voronoi_seeds() and tessellate those (given a",
                "select_resolution() result or a profile as `n`, it returns the",
                "centres of the partition that was scored), passing the study",
                "area as `boundary` or the observations as `cover` so the cells",
                "hold every observation, or use",
                "method = \"hex\" or \"square\".")
        else
          paste("Delaunay produces one triangle per neighbouring triple, so",
                "the count follows from the points; use method = \"hex\" or",
                "\"square\" to set it."))
  }

  # --- CRS handling ---
  crs_out <- NULL
  # Set when the working CRS is one ensure_projected() picked for lon/lat
  # points: a hex or square grid then gets the equal-area check below.
  lonlat_work <- FALSE
  boundary_ll <- NULL      # the boundary before alignment, for that check
  pts_out     <- NULL      # the points in `crs_out`, for the triangles
  projected_msg <- FALSE
  # Seeds that are the centres a profile scored are tessellated in the CRS
  # it scored them in (the record's), unless a projected `crs` names
  # another, so their Voronoi cells are the cells each row was scored in.
  # ensure_projected() picks a CRS for the seeds' own extent, which on a
  # wide lon/lat layer is not the one it picked for the points profiled, and
  # seeds placed in a boundary's CRS arrive in that one.
  scored_crs <- if (identical(method, "voronoi")) .scored_crs(.seeds_count_rule(points_sf))
                else NULL
  if (!is.null(crs)) {
    points_sf <- .transform_or_stamp(points_sf, crs, "points_sf", "build_tessellation")
    if (!is.null(boundary)) {
      stamped <- is.na(sf::st_crs(boundary))
      # A y between 90 and 180 reaches the test below, which names its row
      # (lat_max = 180).
      moved <- .transform_or_stamp(boundary, crs, "boundary", "build_tessellation",
                                   lat_max = 180)
      boundary <- if (is.null(cellsize)) moved else .unwrap_moved(boundary, moved)
      # A boundary without a CRS is stamped with `crs`, and a geographic one
      # is tested for a latitude beyond 90 before it is moved
      # (.boundary_located()), as a boundary given in it is.
      if (stamped)
        boundary <- .boundary_located(boundary, "build_tessellation", nothing_b)
    }
    # A geographic `crs` names the CRS the result is RETURNED in; the cells
    # are built in metres.  st_voronoi(), st_make_grid() and the hull buffer
    # all work on raw coordinates, so in degrees Voronoi cells stopped being
    # a nearest-point partition (21% of sampled locations at 55N sat in
    # another point's cell), grid cells were neither square nor equal-area,
    # and clipping them under s2 often stopped with "Edge 0 is degenerate"
    # or gave points inside the boundary an NA index.  Build in the local
    # projected CRS, index there, and transform at the end (finish() below).
    # An explicit `cellsize` is in the units of `crs`, degrees, so a lattice
    # sized by it is still laid in degrees, as asked.
    if (.is_geographic_crs(crs) &&
        !(method %in% c("hex", "square") && !is.null(cellsize))) {
      crs_out     <- sf::st_crs(points_sf)
      pts_out     <- points_sf
      boundary_ll <- boundary
      points_sf   <- if (is.null(scored_crs)) ensure_projected(points_sf)
                     else sf::st_transform(points_sf, scored_crs)
      lonlat_work <- TRUE
      if (!is.null(boundary))
        boundary <- .align_crs(boundary, points_sf, caller = "build_tessellation",
                               arg = "boundary")
    }
  } else {
    # ONE decision for points and boundary together.  A CRS-less layer goes
    # through the same lon/lat heuristic as everywhere else; if it is taken as
    # lon/lat, a CRS-less boundary is given the same interpretation before
    # being aligned, and if it is not, the boundary stays in the same unnamed
    # space (crs_arg = NA below tells create_grid_polygons() not to project it
    # on its own).  Deciding separately for the two -- points left as they
    # were, boundary projected inside create_grid_polygons() -- put grid and
    # points in different CRSs and hex/square died in st_intersects() on
    # input that voronoi/triangles accepted.
    lonlat_in <- .is_longlat(points_sf)
    # A CRS-less boundary given with lon/lat points is read in the points' OWN
    # CRS, before they are projected.  Resolved afterwards, against the
    # projected CRS picked for them, a one-degree tile with integer corners
    # (which the lon/lat heuristic declines) was stamped with that UTM zone,
    # read as a one-metre square, and every point was indexed NA.
    if (!is.null(boundary) && lonlat_in && is.na(sf::st_crs(boundary)))
      boundary <- .crsless_boundary_as_lonlat(boundary, sf::st_crs(points_sf),
                                              "build_tessellation")
    # Seeds that are the centres a profile scored, in a CRS: the record's.
    to_scored <- !is.null(scored_crs) && !is.na(sf::st_crs(points_sf))
    if (!to_scored && (lonlat_in || is.na(sf::st_crs(points_sf))))
      points_sf <- ensure_projected(points_sf)
    projected_msg <- lonlat_in
    assumed <- attr(points_sf, "crs_assumed")
    lonlat_work <- lonlat_in || identical(assumed, "EPSG:4326")
    if (to_scored && !isTRUE(sf::st_crs(points_sf) == scored_crs)) {
      # A boundary without a CRS is read in the CRS the seeds arrived in, and
      # then moved to the record's with them.
      seeds_in   <- points_sf
      points_sf  <- sf::st_transform(points_sf, scored_crs)
      projected_msg <- TRUE
      if (!is.null(boundary)) {
        boundary <- .resolve_crsless_pair(seeds_in, boundary, "build_tessellation")$boundary
        boundary <- .align_crs(boundary, points_sf, caller = "build_tessellation",
                               arg = "boundary")
      }
    } else if (!is.null(boundary)) {
      # Only a POSITIVE assumption is a CRS.  ensure_projected() records
      # "none" for CRS-less points it left planar, and st_crs("none") is an
      # error ("invalid crs: none"), so every method failed on CRS-less
      # planar points with a CRS-less boundary -- including the documented
      # boundary = clip_target_for(pts) -- and such data could not be gridded
      # at all.  Left alone, the two stay in the same unnamed space.  The
      # positive assumption is given to the boundary only when its
      # coordinates can be degrees: one in metres was stamped EPSG:4326,
      # transformed to nothing, and refused as "not polygonal".
      if (identical(assumed, "EPSG:4326") && is.na(sf::st_crs(boundary)))
        boundary <- .crsless_boundary_as_lonlat(boundary, sf::st_crs(4326),
                                                "build_tessellation", assumed = TRUE)
      # One side with no CRS takes the other's; .align_crs() leaves a
      # CRS-less side as it is, and sf then stopped every method with its
      # bare "st_crs(x) == st_crs(y) is not TRUE".
      pair <- .resolve_crsless_pair(points_sf, boundary, "build_tessellation")
      points_sf <- pair$points; boundary <- pair$boundary
      if (lonlat_work) boundary_ll <- boundary
      boundary <- .align_crs(boundary, points_sf, caller = "build_tessellation",
                             arg = "boundary")
    }
  }
  finish <- function(res) {
    if (!is.null(crs_out)) {
      res$cells    <- .to_output_crs(res$cells, crs_out)
      res$boundary <- .to_output_crs(res$boundary, crs_out)
    }
    # The record of how the count was set, on the cells as they are returned.
    if (!is.null(res$params$count_rule))
      res$cells <- .count_rule_put(res$cells, res$params$count_rule)
    res
  }
  if (!is.null(boundary)) {
    # The moves above empty a row they cannot place.
    boundary <- .boundary_located(boundary, "build_tessellation", nothing_b, moved = TRUE)
    if (!any(sf::st_geometry_type(boundary) %in% c("POLYGON", "MULTIPOLYGON")))
      stop("build_tessellation(): `boundary` must be polygonal.")
    # A row the repair leaves without a polygon (a ring with no height) is
    # left out (.boundary_repaired()): the hex and square grids refused a
    # square beside it as "not polygonal".
    boundary <- .boundary_repaired(boundary, "build_tessellation", nothing_b)
  }

  # A lattice over lon/lat data is laid where create_grid_polygons() would lay
  # it: in the CRS picked for the points unless that CRS distorts areas across
  # the boundary by more than .area_error_tol, and then in the equal-area one.
  # The CRS picked for the points is a DISTANCE choice, and handed to
  # create_grid_polygons() as `crs` it skipped that check: on a near-global
  # boundary the hexagons were laid in Web Mercator, whole cells differing
  # 5.75-fold in true area, where create_grid_polygons() on the same boundary
  # used Equal Earth (0.7%).  The points are indexed in the same CRS.
  if (lonlat_work && method %in% c("hex", "square") && !is.null(boundary)) {
    src <- if (!is.null(boundary_ll) && .is_longlat(boundary_ll)) boundary_ll
           else sf::st_transform(boundary, 4326)
    eq  <- .equal_area_grid_crs(boundary, src, "build_tessellation", points_sf)
    if (!is.null(eq)) {
      boundary  <- .safe_make_valid(eq)
      attr(boundary, "crs_choice") <- NULL
      points_sf <- sf::st_transform(points_sf, sf::st_crs(eq))
    }
  }
  # Named after the choice is made: the message said "a local UTM CRS"
  # whatever ensure_projected() had picked (Albers for North Carolina).
  if (projected_msg)
    .msg(sprintf("build_tessellation(): projecting points to %s.",
                 .fold_crs_label(points_sf)))

  # A CRS-less `points_sf` yields NA_crs_, which is a list rather than NULL and
  # so is not treated as "no CRS supplied" downstream -- create_voronoi_polygons()
  # would call st_transform() on a CRS-less object and fail.  Normalise to NULL.
  pts_crs <- sf::st_crs(points_sf)
  crs_arg <- if (is.na(pts_crs)) NULL else pts_crs

  # ---- Voronoi ----
  if (identical(method, "voronoi")) {
    # The cover goes down already in the working CRS: read there against the
    # projected points, a CRS-less cover would be stamped with the working
    # CRS, degrees and all.  A point `cover` goes as points, so its hull is
    # taken in the working CRS and holds them exactly.
    cover_now <- if (is.null(cover_geom)) NULL else
      tryCatch(.cover_follow(cover_geom, points_in, points_sf,
                             caller = "build_tessellation",
                             label = if (!is.null(cover)) "`cover`"
                                     else "the cover the seeds carry"),
               error = function(e) NULL)
    if (!is.null(cover_geom) && is.null(cover_now) && is.null(boundary))
      .warn_classed("spatialkit_no_cover", paste0(
        "build_tessellation(): %s could not be put in the working CRS (%s), so ",
        "it is set aside and the boundary is derived from `points_sf` itself. ",
        "Pass the study area as `boundary`."),
        if (!is.null(cover)) "`cover`" else "the cover the seeds carry",
        .fold_crs_label(points_sf))
    # The cover goes down the way it came: a `cover` the caller passed as the
    # argument, a cover the seeds carry as their attribute (now in the working
    # CRS).  Both used to go as the argument, so create_voronoi_polygons()
    # named a `cover` nobody had passed, in its message ("deriving boundary
    # from `cover`") and in its warning that the cover holds none of the
    # points.
    pts_v <- points_sf
    attr(pts_v, "cover") <- if (is.null(cover)) cover_now else NULL
    # The record of the kind that placed the seeds (attr(, "partition")) goes
    # down on the points themselves: the projections above keep it.  So does
    # the record of how their count was set; it is put back here as the
    # points arrived with it, whatever a projection did with it.
    pts_v <- .count_rule_put(pts_v, .count_rule_get(points_in))
    # Points that had a location as given and lost it in the move above (a
    # latitude beyond 90 moved to EPSG:3857) are refused here, in words
    # that say the move: create_voronoi_polygons() would read them as given
    # to it, empty, and say they were empty points.
    if (!any(.located_rows(pts_v)) && any(.located_rows(points_in)))
      stop(paste0("build_tessellation(voronoi): the move of `points_sf` to the CRS the ",
                  "cells are built in placed none of its points, so no cell can be built."),
           call. = FALSE)
    # The worker of create_voronoi_polygons(), so the warnings that count
    # points or seeds in no cell name build_tessellation(), the function
    # called.
    res <- .voronoi_polygons(
      points_sf = pts_v, boundary = boundary, expand = expand,
      clip = clip, keep_duplicates = keep_duplicates,
      crs = crs_arg, quiet = quiet,
      cover = if (is.null(cover)) NULL else cover_now,
      caller = "build_tessellation"
    )
    return(finish(res))
  }

  # ---- Hex / Square ----
  if (method %in% c("hex", "square")) {
    if (is.null(boundary))
      stop("build_tessellation(): `boundary` is required for hex/square grids.")
    # Pass the points' CRS through: without it create_grid_polygons() would
    # re-project the boundary on its own, leaving grid and points in different
    # CRSs and breaking the st_intersects() below.
    # A grid laid in degrees (a `cellsize` with a geographic `crs`) whose
    # boundary or cells s2 refuses stops create_grid_polygons() with an error
    # that names its arguments; it is raised again here in this function's
    # words, which name `approx_n_cells`.
    grid <- tryCatch(
      create_grid_polygons(
        boundary = boundary, target_cells = approx_n_cells,
        type = method, cellsize = cellsize, clip = clip,
        # NA (not NULL) when the points are CRS-less: keep the boundary in the
        # points' unnamed space instead of letting create_grid_polygons() run
        # its own projection heuristic on it.
        crs = if (is.null(crs_arg)) sf::NA_crs_ else crs_arg,
        quiet = quiet
      ),
      spatialkit_cells_degenerate = function(e) {
        # A refusal of a latitude beyond 90 is not s2's, so it is not raised
        # again as one.
        if (is.null(e$site) || identical(e$cause, "latitude")) stop(e)
        .grid_refused(e$parent, e$rows, e$reasons, e$n, isTRUE(e$s2_forced),
                      site = e$site, caller = "build_tessellation",
                      clipped = isTRUE(clip))
      })
    # Build point-to-cell index for grid tessellations
    id_col <- if ("poly_id" %in% names(grid)) "poly_id" else "cell_id"
    if (!id_col %in% names(grid)) {
      grid$cell_id <- seq_len(nrow(grid))
      id_col <- "cell_id"
    }
    # `cell_id` is the id column every other method returns, so keep it on the
    # grid too rather than dropping it after indexing: downstream helpers (and
    # plot_tessellation_map(fill_col = "cell_id")) can then treat all four
    # methods alike.  `poly_id` is retained for backward compatibility.
    if (id_col != "cell_id") {
      grid$cell_id <- grid[[id_col]]
    }
    # In degrees the index is s2's join, which stopped with s2's bare
    # message on a cell it refuses; such a cell gets the error that names it
    # (.stop_cells_degenerate()).
    index <- withCallingHandlers(
      .build_point_cell_index(points_sf, grid),
      error = function(e) {
        a <- .grid_refused(NULL, integer(0), character(0), nrow(grid),
                           site = "grid", caller = "build_tessellation",
                           clipped = isTRUE(clip), call_it = FALSE)
        .stop_cells_degenerate(e, grid, "build_tessellation", a$layer,
                               "the index of the points in the cells", NULL,
                               of = a$of, source = a$source, remedy = a$remedy,
                               site = "grid")
      })
    snapped <- attr(index, "snapped")
    attr(index, "snapped") <- NULL

    # How the points filled the lattice.  A count read off resolution_profile()
    # or select_resolution() is a number of k-means cells: all occupied, small
    # where the points are dense.  The same number of EQUAL cells over the
    # boundary leaves the gaps between clusters empty -- on six clusters in a
    # square, 33 of 77 hexagons held a point for a profile count of 56 -- and
    # nothing said so.  Report occupancy always, and warn when a count that
    # came from a profile or selection leaves under three quarters occupied
    # (evenly spread points fill 1.2 times the count).
    occupied <- length(unique(index[!is.na(index)]))
    if (!is.null(approx_n_cells_from) && is.null(cellsize) &&
        occupied < 0.75 * approx_n_cells)
      .warn_and_log(paste0(
        "build_tessellation(method = \"%s\"): %d of the %d cells hold a point, ",
        "against %s cells from %s. That count is of k-means cells, every one ",
        "occupied and dense where the points are; a lattice of equal cells ",
        "over clustered points leaves many empty. For cells that follow the ",
        "points, place seeds with get_voronoi_seeds(method = \"kmeans\", n = ",
        "<what you passed as approx_n_cells>, sample_points = <the points>) and ",
        "use method = \"voronoi\": from a profile or selection those seeds are ",
        "the centres of the partition it scored. Seeds made with `sample_points` ",
        "carry the points' hull as their cover; otherwise pass the study area ",
        "as `boundary`, or the observations as `cover`."),
        method, occupied, nrow(grid), format(approx_n_cells), approx_n_cells_from)

    res <- list(
      cells = grid, index = index, boundary = boundary, method = method,
      params = list(approx_n_cells = approx_n_cells,
                    approx_n_cells_from = approx_n_cells_from,
                    cellsize = cellsize,
                    clip = clip, keep_duplicates = keep_duplicates,
                    expand = expand, snapped = snapped,
                    cells_occupied = occupied,
                    cells_empty = nrow(grid) - occupied,
                    n_outside = sum(is.na(index)),
                    cover_outside = .cover_points_outside(
                      cover, grid, points_in, points_sf, "build_tessellation",
                      method = method))
    )
    # A lattice sized by a selection or a profile carries the record of how
    # that count was set, marked as not the cells the profile scored: a grid
    # at that count is another partition.  A `cellsize` sizes the lattice
    # itself, and the count then sized nothing.
    if (!is.null(n_cells$count_rule) && is.null(cellsize)) {
      rule <- n_cells$count_rule
      rule$scored_cells <- FALSE
      res$params$count_rule <- rule
    }
    return(finish(res))
  }

  # ---- Delaunay triangles ----
  if (identical(method, "triangles")) {
    pts <- if (isTRUE(keep_duplicates)) points_sf else .dedup_points(points_sf)
    # A layer that mixes POINT and MULTIPOINT is held by sf in an
    # sfc_GEOMETRY column, whose coordinates sf::st_coordinates() refuses
    # ("not implemented for objects of class sfc_GEOMETRY").  Its vertices
    # are read from the same features in sfc_MULTIPOINT, as a MULTIPOINT
    # layer's are: only the coordinates and the CRS of `pts` are read below.
    if (inherits(sf::st_geometry(pts), "sfc_GEOMETRY"))
      pts <- sf::st_cast(pts, "MULTIPOINT")
    coords <- sf::st_coordinates(pts)[, 1:2, drop = FALSE]
    # An EMPTY point (a null geometry read from a file) is an all-NA row here,
    # and the rank check below stopped on it with R's "NA/NaN/Inf in foreign
    # function call (arg 1)", where the other methods index it NA.  Only the
    # coordinates are filtered: for MULTIPOINT input they are one row per
    # vertex, so they cannot index `pts`, which is used below only for its
    # CRS and for st_union(), which drops empty points anyway.
    coords <- coords[stats::complete.cases(coords) & is.finite(coords[, 1L]) &
                       is.finite(coords[, 2L]), , drop = FALSE]
    # Vertices, not features: one MULTIPOINT of ten vertices was refused.
    if (nrow(unique(coords[, 1:2, drop = FALSE])) < 3L)
      stop("build_tessellation(triangles): need at least 3 unique points.")
    # Points on one line have no triangulation.  qhull returned a 0 x 3
    # matrix without an error, the fallback below then logged that
    # delaunayn() had failed, which it had not, and the call returned no cells
    # and an index of NAs (a single transect, 10 points on y = 0.5x).  Say so,
    # as the three-point rule above does.
    if (qr(scale(coords, scale = FALSE))$rank < 2L)
      stop("build_tessellation(triangles): the points are collinear, so their ",
           "Delaunay triangulation is empty. Use method = \"voronoi\", which ",
           "handles points on a line.", call. = FALSE)

    tri_sfc <- NULL
    why_geos <- "package 'geometry' is not installed"
    if (requireNamespace("geometry", quietly = TRUE)) {
      # Centre the points before qhull sees them.  It triangulates by lifting
      # each point onto x^2 + y^2, and at projected magnitudes (a UTM
      # northing near 5e6, or 9e6 south of the equator) the lift has no
      # precision left to separate points a few metres apart: they were
      # dropped as "coplanar" and never became vertices, with nothing said.
      # 200 points over 100 m at (5e5, 5e6) gave 26 triangles instead of 386,
      # yet every point still fell in one.  Translation does not change the
      # Delaunay triangulation.  The shift is the bbox midpoint, not the
      # mean: min and max do not depend on row order, so a permuted layer
      # hands qhull bit-identical coordinates and gets the same triangles
      # and cell_ids, as before.  The centred points are also divided by
      # the diagonal of their bounding box and rounded to .KMEANS_STEP of
      # it (.kmeans_frame()): the four corners of each square of a lattice
      # lie on one circle, qhull splits the square by the last bits of the
      # coordinates, and those bits move with the unit and the origin, so
      # the same lattice in US feet or with the false origin moved by 0.1 m
      # was split into other triangles, some of them flat.  In the frame the
      # lattice is the same in every unit and origin.  Rings below use the
      # original coordinates, so the output coordinates are untouched.
      # qhull also settles such ties by the order it is given the points in,
      # so it gets them sorted, whatever order the rows are in.
      z       <- .kmeans_frame(coords)$z
      by_xy   <- order(z[, 1L], z[, 2L])
      tri_idx <- try(geometry::delaunayn(z[by_xy, , drop = FALSE]), silent = TRUE)
      if (!inherits(tri_idx, "try-error")) tri_idx[] <- by_xy[tri_idx]
      why_geos <- if (inherits(tri_idx, "try-error"))
        sprintf("geometry::delaunayn() failed (%s)",
                trimws(conditionMessage(attr(tri_idx, "condition"))))
      else "geometry::delaunayn() returned no triangles"
      if (!inherits(tri_idx, "try-error") && length(tri_idx)) {
        polys <- vector("list", nrow(tri_idx))
        for (i in seq_len(nrow(tri_idx))) {
          idx <- tri_idx[i, ]
          ring <- rbind(coords[idx, , drop = FALSE], coords[idx[1], , drop = FALSE])
          
          signed_area <- sum(
            ring[-nrow(ring), 1] * ring[-1, 2] -
            ring[-1, 1] * ring[-nrow(ring), 2]
          ) / 2
          if (signed_area < 0) ring <- ring[rev(seq_len(nrow(ring))), ]

          polys[[i]] <- sf::st_polygon(list(ring))
        }
        tri_sfc <- sf::st_sfc(polys, crs = sf::st_crs(pts))
      }
    }

    if (is.null(tri_sfc)) {
      # Name the reason that applies: the message used to blame a missing
      # package or a failure whichever had happened.
      .log_warn(paste0(
        "build_tessellation(triangles): %s. Falling back to GEOS via ",
        "sf::st_triangulate() instead of qhull; the result is still the ",
        "Delaunay triangulation of the input points, but degenerate (e.g. ",
        "co-circular) configurations may be resolved differently."), why_geos)
      # st_triangulate() accepts a MULTIPOINT and returns the true Delaunay
      # triangulation of it.  Triangulating the convex-hull POLYGON instead
      # (as this used to) discards every interior point.  GEOS, like qhull,
      # is handed the points in the frame of .kmeans_frame(), and each
      # triangle is drawn on the original coordinates of its corners.
      tri_sfc <- .triangulate_in_frame(coords, sf::st_crs(pts))
      if (length(tri_sfc) == 0L)
        stop("build_tessellation(triangles): the Delaunay triangulation of ",
             "these points is empty (they are collinear to within rounding). ",
             "Use method = \"voronoi\".", call. = FALSE)
    }

    # Hull points on one line but for rounding, as on a lattice turned by some
    # angle, are closed with triangles of no height: 28 of 204 on a 12 x 9
    # lattice turned 20 degrees, one of them mended to a LINESTRING below, and
    # points were indexed to them.  They hold no ground.
    # Its height is measured against the longest side and against the
    # rounding of the coordinates, which is the larger of the two for a fine
    # lattice at a far origin.
    ulps <- 8 * .Machine$double.eps * max(abs(coords[, 1:2]))
    flat <- vapply(tri_sfc, function(g) {
      e    <- diff(g[[1L]][, 1:2])
      side <- sqrt(max(rowSums(e^2)))
      abs(e[1L, 1L] * e[2L, 2L] - e[1L, 2L] * e[2L, 1L]) <=
        side * max(2^-29 * side, ulps)
    }, logical(1))
    if (any(flat) && !all(flat)) tri_sfc <- tri_sfc[!flat]
    tri_sf <- sf::st_sf(geometry = .safe_make_valid(tri_sfc))
    if (!is.null(boundary) && isTRUE(clip)) {
      # Union first: a multi-feature boundary would otherwise split straddling
      # triangles into one row per boundary feature and graft the boundary's
      # attribute columns onto the result.
      clip_to <- sf::st_union(sf::st_geometry(boundary))
      tri_sf <- .clip_cells(tri_sf, clip_to)
      # Keep the polygonal part of each triangle (drop slivers, and keep the
      # area a GEOMETRYCOLLECTION holds) and non-empty rows.
      tri_sf <- .keep_polygonal(tri_sf)
    }
    tri_sf$cell_id <- seq_len(nrow(tri_sf))

    # Build point-to-cell index for triangles.  The triangles' edges are
    # drawn at the coordinates' size and the points read against them with
    # the margin of .edge_tol(), as the Voronoi cells are; where doubles at
    # the points do not hold a millionth of their extent it is said.
    .warn_xy_imprecise(points_sf, "build_tessellation", "points_sf",
                       reads = "so the cells' edges and the points' cells are read at that rounding")
    index   <- .build_point_cell_index(points_sf, tri_sf)
    snapped <- attr(index, "snapped")
    attr(index, "snapped") <- NULL

    # `approx_n_cells` sized nothing here (the call warned that it was
    # ignored), so it is not recorded as the count used; see the warning.
    res <- finish(list(
      cells = tri_sf, index = index, boundary = boundary, method = "triangles",
      params = list(clip = clip, keep_duplicates = keep_duplicates,
                    expand = expand, snapped = snapped,
                    n_outside = sum(is.na(index)),
                    cover_outside = .cover_points_outside(
                      cover, tri_sf, points_in, points_sf, "build_tessellation",
                      method = "triangles",
                      clipped = !is.null(boundary) && isTRUE(clip)))
    ))
    # The corners of a triangle are the points themselves.  After the round
    # trip through the working projection they sit ~1e-14 degrees off the
    # input points, and on the returned lon/lat layer a spatial join no longer
    # reproduced `index`: 6 of 150 points touched no triangle and 74 were
    # outside the one indexed.  Put the corners back on the input points.
    # sf refuses st_snap() on lon/lat, so it runs on the bare numbers: at a
    # tolerance of 1e-10 degrees (about 10 micrometres) planar and
    # geodesic distance do not differ.
    if (!is.null(pts_out) && nrow(res$cells) > 0L) {
      anchor <- sf::st_union(sf::st_set_crs(sf::st_geometry(pts_out), NA))
      g <- sf::st_snap(sf::st_set_crs(sf::st_geometry(res$cells), NA), anchor,
                       tolerance = 1e-10)
      sf::st_geometry(res$cells) <- .repair_in_plane(sf::st_set_crs(g, crs_out))
    }
    return(res)
  }

  stop("build_tessellation(): unknown method.")
}


#' The Voronoi cells of a set of points, checked to be a partition
#'
#' GEOS can return a diagram whose cells overlap, or leave some out, where
#' points lie on one circle but for rounding: a ring, or a lattice turned by
#' some angle.  An 18 x 6 lattice turned 15 degrees came back with cells of 11.8
#' times the area they stand in, and its 108 points in 53 of them, with
#' nothing raised.  A diagram with one cell per point whose areas sum to the
#' rectangle they fill is returned as it is.  Any other is drawn again with
#' each point moved by at most \code{2^-28} of the extent (then more, up to
#' \code{2^-22}), which parts the ties.  The moves follow the order of the
#' coordinates, not of the rows, and no random number is drawn.
#'
#' @param mp The points, one MULTIPOINT in an \code{sfc}.
#' @param env The envelope, an \code{sfc} polygon.
#' @return An \code{sfc} of polygons.
#' @keywords internal
#' @noRd
.voronoi_diagram <- function(mp, env) {
  draw <- function(m)
    sf::st_collection_extract(suppressWarnings(sf::st_voronoi(m, envelope = env)),
                              "POLYGON", warn = FALSE)
  xy <- unique(sf::st_coordinates(mp)[, 1:2, drop = FALSE])
  n  <- nrow(xy)
  tiles <- function(v) {
    if (length(v) != n) return(FALSE)
    if (n < 2L) return(TRUE)
    v  <- sf::st_set_crs(v, NA)
    bb <- as.numeric(sf::st_bbox(v))
    # About a corner, so that a far origin does not cancel in the areas.
    a  <- sum(as.numeric(sf::st_area(v - bb[1:2])))
    isTRUE(abs(a / ((bb[3L] - bb[1L]) * (bb[4L] - bb[2L])) - 1) < 1e-6)
  }
  first <- draw(mp)
  if (tiles(first)) return(first)
  f <- .kmeans_frame(xy)
  o <- order(order(f$z[, 1L], f$z[, 2L]))
  # Two irrational steps: neighbours in the order move in unlike directions.
  step <- cbind((o * 0.6180339887498949) %% 1 - 0.5,
                (o * 0.7548776662466927) %% 1 - 0.5)
  # Never by more than a hundredth of the way to the nearest other point, so
  # that each point stays in the cell drawn for it.
  near <- if (requireNamespace("FNN", quietly = TRUE)) FNN::get.knn(xy, k = 1L)$nn.dist[, 1L]
          else if (n <= .KNN_DENSE_MAX) apply(`diag<-`(as.matrix(stats::dist(xy)), Inf), 1L, min)
          else rep(Inf, n)
  for (size in 2^-c(28, 26, 24, 22)) {
    moved <- sf::st_multipoint(xy + pmin(size * f$scale, near / 100) * step)
    v <- draw(sf::st_sfc(moved, crs = sf::st_crs(mp)))
    if (tiles(v)) return(v)
  }
  .warn_and_log(paste0("create_voronoi_polygons(): the Voronoi diagram of these ",
                       "%d points could not be drawn as a partition: some cells ",
                       "overlap or are missing. Check the points for near-",
                       "duplicates, or move the origin nearer to them."), n)
  first
}


#' Cut cells to a region, overlaying only the ones its edge crosses
#'
#' \code{sf::st_intersection()} of every cell with the whole region costs the
#' cells times the region's vertices, though a cell inside the region is
#' returned as it is.  In degrees s2 cuts, as before, every cell.
#'
#' @param cells An \code{sf} polygon layer.
#' @param clip_to An \code{sfc} with one geometry.
#' @return The rows of \code{cells} that meet the region, cut to it.
#' @keywords internal
#' @noRd
.clip_cells <- function(cells, clip_to) {
  whole <- function() {
    # sf returns the parts of the only cell's intersection (a polygon, and a
    # line where the edges touch) as geometries of their own, and stopped on
    # the count.
    if (nrow(cells) == 1L && length(clip_to) == 1L) {
      part <- suppressWarnings(sf::st_intersection(sf::st_geometry(cells), clip_to))
      if (length(part) > 1L) {
        part <- part[sf::st_dimension(part) == 2L]
        if (!length(part)) return(cells[0L, ])
        return(sf::st_set_geometry(cells, if (length(part) == 1L) part
                                          else sf::st_combine(part)))
      }
    }
    suppressWarnings(sf::st_intersection(cells, clip_to))
  }
  if (length(clip_to) != 1L || isTRUE(sf::st_is_longlat(clip_to))) return(whole())
  hit <- sort(sf::st_intersects(clip_to, cells)[[1L]])
  cut <- setdiff(hit, sf::st_covers(clip_to, cells)[[1L]])
  g   <- sf::st_geometry(cells)
  if (length(cut)) {
    part <- suppressWarnings(sf::st_intersection(g[cut], clip_to))
    from <- attr(part, "idx")[, 1L]
    if (length(from) != length(cut) || !setequal(from, seq_along(cut)))
      return(whole())
    geoms <- unclass(g)[seq_along(g)]
    geoms[cut[from]] <- unclass(part)[seq_along(cut)]
    cells <- sf::st_set_geometry(cells, sf::st_sfc(geoms, crs = sf::st_crs(g)))
  }
  cells[hit, ]
}
