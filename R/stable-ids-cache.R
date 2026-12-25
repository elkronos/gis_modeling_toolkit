# -----------------------------------------------------------------------------
# Cache environment
# -----------------------------------------------------------------------------

#' Internal package cache environment
#' @format An environment.
#' @keywords internal
#' @noRd
.gmt_cache <- new.env(parent = emptyenv())

# -----------------------------------------------------------------------------
# Stable polygon IDs
# -----------------------------------------------------------------------------

#' Give cells IDs that follow their position
#'
#' Numbers the polygons of a layer from west to east, and from south to
#' north among polygons at the same longitude, by a representative point of
#' each (its centroid by default) taken by default in EPSG:4326
#' (`transform_for_sort`); ties go to the smaller area. The same polygons get
#' the same IDs whatever their row order or projection, except as
#' `transform_for_sort` says, so use it before joining summaries made from
#' different runs.
#'
#' @param polygons_sf An sf or sfc object containing polygonal features.
#'   Polygons that mix XY and XYZ (or XYM) geometries are keyed without Z
#'   and M, since sf reads a layer in the dimension of its first geometry
#'   (see \code{make_valid} for the rows returned).
#' @param id_col Name of the ID column to write. Default `"poly_id"`. An
#'   existing column of that name is replaced.
#' @param method The point each polygon is sorted by: `"centroid"`
#'   (default), `"surface_point"` (a point inside the polygon,
#'   [sf::st_point_on_surface()]) or `"bbox_center"` (the centre of its
#'   bounding box).
#' @param make_valid Logical; apply st_make_valid() first. Default TRUE.
#'   The copy the sort key is measured on is repaired as well, after it has
#'   been transformed (see Details); with \code{FALSE} neither is. On a layer
#'   in longitude and latitude with \code{sf::sf_use_s2()} on, the repair is
#'   s2's rebuild, which can move the corners of a polygon it rebuilds and
#'   return a POLYGON as a MULTIPOLYGON, so only the rows s2 or GEOS does
#'   not call valid are rebuilt, and the other rows are returned as they
#'   arrived. s2's rebuild does not split crossing edges, so a row it leaves
#'   invalid (crossing edges, parts that overlap) is repaired by GEOS on its
#'   coordinates, as with s2 off. A projected layer, or one in degrees
#'   with s2 off, is repaired by GEOS. The rows
#'   returned are the repaired polygons, made in x and y whenever
#'   \code{polygons_sf} carries Z or M: polygons that mix XY and XYZ (or XYM)
#'   geometries, and polygons that all carry Z or M, are repaired in XY and
#'   returned in XY, with a warning of class
#'   \code{"spatialkit_zm_dropped"}. With \code{FALSE} the rows come back
#'   with the geometry they arrived with, Z and M included. An empty polygon
#'   in Z or M has no coordinates to drop and raises no warning. An empty
#'   polygon is not repaired and comes back as it arrived. A ring of fewer
#'   than four points encloses no area and is dropped before the repair: GEOS
#'   stopped on a ring of two, and in degrees sf reads such a ring as the
#'   whole globe. A
#'   row the repair turns into a collection keeps its polygonal parts, and a
#'   row it leaves with no polygon at all (a ring with no area, which GEOS
#'   turns into lines or an empty collection) comes back as it arrived, with
#'   one warning of class \code{"spatialkit_cells_degenerate"} that gives its
#'   rows of \code{polygons_sf} (\code{rows}).
#' @param transform_for_sort CRS used only for computing sort-key coordinates.
#'   Default 4326. This is the whole mechanism by which the IDs are stable
#'   (sorting in one common CRS is what makes the same layer get the same IDs
#'   whichever projection it arrives in), so if the transform fails the
#'   function says so rather than quietly sorting in the input's own CRS. A
#'   transform that cannot place every polygon with a location (a projected
#'   layer far outside its CRS's area, whose rows PROJ returns empty) counts
#'   as failed in the same way: the whole layer is sorted in its own CRS, and
#'   the log says so. In a geographic CRS the
#'   sort key is rounded to 7 decimal degrees (about 1 cm) before ordering, so
#'   the floating-point noise of a round trip through a different projection
#'   does not reverse two neighbouring cells, except where two cells'
#'   centres lie within about that step of the same longitude, as fine cells
#'   stacked north-south near a projection's central meridian do. No
#'   rounding step removes that, so to match cells computed in different
#'   projections, join them on geometry rather than on the ID. The key is computed on the sphere (s2) whether or not
#'   \code{sf::sf_use_s2()} is on, so the session setting does not change the
#'   IDs. Set to NULL to sort in the input CRS, which gives IDs that are
#'   reproducible but not comparable across projections.
#'
#'   A key in a CRS that is not geographic (with NULL, for a layer without a
#'   CRS, after a failed transform, or in a projected sort CRS) is rounded to
#'   a step that grows with the magnitude of the coordinates: the power of
#'   two at or above 2^-44 of the layer's largest coordinate, never under
#'   1e-7 of its unit, so a layer within about 1.7e6 units of its origin is
#'   rounded to 7 decimals. Keys that tie at that step are ordered by keys
#'   rounded at the step of each polygon's own largest coordinate. Cells 1e12
#'   units out are then not ordered by the last bits of their centres, which
#'   doubles do not hold there, and take the order they have at the origin.
#' @details
#' A feature that is valid in its own CRS is not always one s2 can measure.
#' Only the vertices are transformed to the sort CRS, and on the sphere they
#' are joined by great-circle arcs, so a long edge that is straight in the
#' layer's CRS and passes about a metre from another vertex of the same ring
#' can end up on the other side of that vertex. The ring then crosses itself,
#' and s2 refuses it. The repair of the sort copy does not split crossing edges, so a feature s2
#' still refuses is handled on its own. Its sort copy is repaired a second
#' time with the crossing edges split. If s2 refuses that as well, or with
#' \code{make_valid = FALSE}, which asks for no repair, the feature's
#' centroid and area are measured as plane geometry in the layer's own CRS
#' and the centroid is transformed to the sort CRS. With the methods
#' \code{"surface_point"} and \code{"bbox_center"} only the area needs this,
#' because those points are not taken with s2.
#'
#' The function warns once, saying how many features took each route. Their
#' keys are close to the spherical ones and not equal to them, so a feature
#' measured in the plane can sort on the other side of a neighbour whose
#' centre is nearly at its own longitude. Every other feature's key is
#' unaffected, and the geometry returned is never the sort copy.
#'
#' A polygon of a layer in a geographic CRS with a vertex at a latitude
#' beyond 90 degrees is no place on the Earth. It is keyed as an empty
#' polygon is, after every polygon with a location, it is not repaired and
#' comes back as it came, and a warning of class `spatialkit_lat_beyond_90`
#' gives its rows of `polygons_sf` (`rows`).
#' @return An sf polygon layer re-ordered, with sequential IDs in `id_col`.
#'   Non-polygonal rows are dropped (with a warning), so the result can
#'   have fewer rows than the input; if no polygonal rows remain, an error is
#'   raised.
#' @family cell building
#' @examples
#' library(sf)
#' bnd <- st_sf(geometry = st_sfc(st_polygon(list(rbind(
#'   c(0, 0), c(100, 0), c(100, 100), c(0, 100), c(0, 0)
#' ))), crs = 32632))
#' g <- create_grid_polygons(bnd, target_cells = 9)
#' # Reverse the rows and re-derive the IDs: the same cell gets the same ID,
#' # which is the property a row-position ID does not have.  The check joins
#' # the two layers on geometry, because comparing sorted ID vectors would
#' # pass for any two permutations of 1:9.
#' fwd <- ensure_stable_poly_id(g)
#' rev <- ensure_stable_poly_id(g[nrow(g):1, ])
#' same_cell <- match(st_as_text(st_geometry(rev)), st_as_text(st_geometry(fwd)))
#' all(rev$poly_id == fwd$poly_id[same_cell])
#' @export
ensure_stable_poly_id <- function(polygons_sf,
                                  id_col = "poly_id",
                                  method = c("centroid", "surface_point",
                                             "bbox_center"),
                                  make_valid = TRUE,
                                  transform_for_sort = 4326) {
  # Normalize to sf
  if (inherits(polygons_sf, "sfc")) polygons_sf <- sf::st_as_sf(polygons_sf)
  if (!inherits(polygons_sf, "sf"))
    stop(paste0("ensure_stable_poly_id(): `polygons_sf` must be an sf/sfc object",
                .tess_hint(polygons_sf, "$cells"), "."))

  # Keep only polygon rows
  gtypes <- as.character(sf::st_geometry_type(polygons_sf, by_geometry = TRUE))
  keep   <- gtypes %in% c("POLYGON", "MULTIPOLYGON")
  if (any(!keep)) {
    dropped <- table(gtypes[!keep])
    .warn_and_log(
      "ensure_stable_poly_id(): dropping %d non-polygon row(s) (%s); only POLYGON/MULTIPOLYGON features are given IDs.",
      sum(!keep),
      paste(sprintf("%s: %d", names(dropped), as.integer(dropped)), collapse = ", ")
    )
  }
  given       <- polygons_sf
  polygons_sf <- polygons_sf[keep, , drop = FALSE]
  if (nrow(polygons_sf) == 0L)
    stop("ensure_stable_poly_id(): no polygon rows found.")

  # A polygon of a layer in a geographic CRS with a vertex at a latitude
  # beyond 90 degrees is no place on the Earth.  Its copies are emptied
  # before the repair and the key read them (.empty_unlocated(lat = TRUE)),
  # so it is keyed as an empty polygon is, after every polygon with a
  # location, and the row is returned as it came, with one warning that
  # names its rows.  Read as given, s2's repair took the vertex for a point
  # past the pole and the row was keyed and returned so, without a word, and
  # with make_valid = FALSE sf's bare "bounding box has potentially an
  # invalid value range for longlat data" was passed on.
  far <- .beyond_pole_rows(polygons_sf)
  .warn_beyond_pole(
    far, nrow(polygons_sf), "ensure_stable_poly_id", "polygons_sf",
    c("it is keyed as an empty polygon, after the polygons with a location, and returned as it came",
      "they are keyed as empty polygons, after the polygons with a location, and returned as they came"))

  # Polygons that mix XY and XYZ (or XYM) are keyed in x and y: sf reads a
  # layer in the dimension of its first geometry, so GEOS stopped on the
  # repair, the transform stopped with "OGR error", and s2 refused rings it
  # read out of step.  The repaired copy is returned, and for a mixed layer
  # it can only be made in XY, so it comes back in XY with a warning of class
  # "spatialkit_zm_dropped" (.xy_if_mixed_warn()).  Without the repair the
  # caller's rows come back with their Z, keyed from a copy in XY
  # (.xy_if_mixed()).
  # Polygons in one dimension that carry Z or M are repaired in XY too, with
  # a warning of the same class: GEOS 3.13 drops Z from every polygon it
  # repairs and refuses M, so the repaired rows came back in XY without a
  # word, or the call stopped on M.  Dropping Z and M first makes the rows
  # returned XY on every GEOS.  A layer XY throughout takes its old path.
  # The warnings are raised before the repair, whose suppressWarnings() would
  # otherwise take them as a lazily evaluated argument.
  if (isTRUE(make_valid)) {
    polygons_sf <- .xy_if_mixed_warn(
      polygons_sf, "ensure_stable_poly_id", "polygons_sf",
      why = paste0("which sf::st_make_valid() reads wrongly, so Z and M are ",
                   "dropped and the repaired polygons are returned in XY"))
    # An empty polygon in Z or M has no coordinates, so nothing is dropped
    # from it: it is flattened with the rest but not counted, as
    # .xy_if_mixed_warn() leaves such empties alone.
    g <- sf::st_geometry(polygons_sf)
    dims <- vapply(g, function(s) class(s)[1L], character(1), USE.NAMES = FALSE)
    if (any(dims != "XY")) {
      zm <- which(dims != "XY" & !sf::st_is_empty(g))
      if (length(zm))
        .warn_classed("spatialkit_zm_dropped",
                      paste0("ensure_stable_poly_id(): %d of the %d geometries of ",
                             "`polygons_sf` carry Z or M coordinates, and the repair ",
                             "with sf::st_make_valid() is made in x and y, so the ",
                             "repaired polygons are returned in XY. Pass make_valid = ",
                             "FALSE to have the rows returned with their Z and M, or ",
                             "drop them with sf::st_zm() first to silence this."),
                      length(zm), length(dims), data = list(rows = zm))
      polygons_sf <- sf::st_zm(polygons_sf, drop = TRUE, what = "ZM")
    }
    # In degrees with s2 on, only the rows s2 or GEOS calls invalid are
    # rebuilt; the rebuild moved the corners of every valid row
    # (.make_valid_rows()).  A row with a latitude beyond 90 is not
    # repaired: it is returned as it came, after the Z and M above.
    # A row the repair leaves with no polygon (GEOS gives a ring with no
    # area back as lines, or as an empty collection) is returned as it
    # arrived, with one warning that names its rows; an empty row is not
    # repaired.  Both came back as LINESTRING or GEOMETRYCOLLECTION rows of
    # a layer given as polygons, without a word.
    if (length(far)) {
      as_given <- sf::st_geometry(polygons_sf)[far]
      mended <- .make_valid_rows(.empty_unlocated(polygons_sf, far, lat = TRUE),
                                 report = TRUE)
      polygons_sf <- mended$x
      g <- sf::st_geometry(polygons_sf)
      g[far] <- as_given
      sf::st_geometry(polygons_sf) <- g
    } else {
      mended <- .make_valid_rows(polygons_sf, report = TRUE)
      polygons_sf <- mended$x
    }
    if (length(mended$no_area)) {
      rows <- which(keep)[mended$no_area]
      .warn_classed(
        "spatialkit_cells_degenerate",
        paste0("ensure_stable_poly_id(): %s of the %d of `polygons_sf` %s no area, ",
               "and the repair with sf::st_make_valid() leaves no polygon of %s. ",
               "%s returned as given, not repaired."),
        .rows_text(rows), length(keep), if (length(rows) == 1L) "has" else "have",
        if (length(rows) == 1L) "it" else "them",
        if (length(rows) == 1L) "It is" else "They are",
        data = list(rows = rows, n = length(keep),
                    reasons = rep("has no area", length(rows)),
                    site = "polygons_sf"))
    }
  }
  key_sf <- .empty_unlocated(.xy_if_mixed(polygons_sf), far, lat = TRUE)

  # A ring of fewer than four points encloses no area.  GEOS stops on a ring
  # of two ("Invalid number of points in LinearRing found 2"), and in degrees
  # sf reads such a ring as the whole globe and stops on it ("To set the crs
  # to NA, first remove the full polygons"), so the call ended in either
  # message, with any method.  Such rings are dropped from the key copy, and
  # a row left with none is keyed by the centre of the box of the points it
  # arrived with, moved to the sort CRS, with area 0 (below).
  short <- .drop_short_rings(sf::st_geometry(key_sf))
  boxed <- short$gone
  if (length(boxed))
    boxed_pts <- sf::st_sfc(
      lapply(boxed, function(i) .key_box_centre(sf::st_geometry(key_sf)[[i]])),
      crs = sf::st_crs(key_sf))
  if (length(short$rows)) sf::st_geometry(key_sf) <- short$g

  method <- match.arg(method)

  # Work on a transformed copy for the sort key.
  #
  # The transform is the whole mechanism by which the IDs are stable: sorting
  # on a common CRS is what makes the same layer get the same IDs whichever
  # projection it arrives in.  Falling back to the untransformed geometry
  # silently therefore does not degrade the result, it defeats the function's
  # purpose -- the IDs stop being comparable with any other run -- so say so.
  #
  # The key is measured in lon/lat, where sf routes st_centroid() and
  # st_area() to s2, or with sf_use_s2(FALSE) to lwgeom (not a dependency:
  # every Voronoi tessellation, projected ones included, died with "package
  # lwgeom required") and to planar arithmetic on degrees, which differs from
  # the spherical centroid by far more than the rounding step below, so a few
  # near-tied cells took different IDs in s2-on and s2-off sessions (4 of
  # 2,000 Voronoi cells).  s2 is switched on for this function only and
  # restored on exit, so the key is the same whatever sf_use_s2() says.
  if (!isTRUE(sf::sf_use_s2())) {
    suppressMessages(sf::sf_use_s2(TRUE))
    on.exit(suppressMessages(sf::sf_use_s2(FALSE)), add = TRUE)
  }
  sort_sf <- key_sf
  # PROJ does not always stop on a row it cannot move: a UTM layer shifted
  # 1e8 m from its false origin came back from st_transform() as empty rows
  # (NaN NaN), or a ring without the vertices PROJ could not place.  Every
  # key was then NaN and the IDs followed the row order, or GEOS stopped on
  # a ring left with two vertices.  A move that leaves a row with a
  # location unplaced (.rows_unplaced()) takes the fallback a move that
  # stops takes: the whole layer is keyed in its own CRS, so the keys of
  # one call stay comparable with each other, and the log says why.
  # A move that stops can first warn in GDAL's words ("GDAL Error 1: PROJ:
  # proj_create: ... Unknown projection"), which reached the caller beside
  # the log line that already gives the reason.  Its warnings are held and
  # passed on only when the move does not stop.
  if (!is.null(transform_for_sort) && !is.na(sf::st_crs(sort_sf))) {
    held  <- list()
    moved <- tryCatch(
      withCallingHandlers(sf::st_transform(sort_sf, transform_for_sort),
                          warning = function(w) {
                            held[[length(held) + 1L]] <<- w
                            invokeRestart("muffleWarning")
                          }),
      error = function(e) e)
    if (!inherits(moved, "error")) for (w in held) warning(w)
    why <- if (inherits(moved, "error")) conditionMessage(moved)
           else if (length(.rows_unplaced(sort_sf, moved)))
             "the sort CRS cannot place every row"
    if (is.null(why)) {
      sort_sf <- moved
    } else {
      .log_warn(paste0("ensure_stable_poly_id(): could not transform to the ",
                       "sort CRS (%s) -- %s. Sorting in the layer's own CRS ",
                       "instead, so the IDs assigned here are NOT comparable ",
                       "with IDs assigned to the same features in another ",
                       "projection."),
                paste(format(transform_for_sort), collapse = " "), why)
    }
  }

  # Validity is a property of the geometry in the CRS it is being measured
  # in, so the make_valid above (in the layer's own CRS) does not carry over.
  # Two vertices a centimetre apart in a projected CRS can land on the same
  # longitude and latitude, and s2 rejects the ring as degenerate: on a
  # clipped hex tessellation of North Carolina, 2 of 18 cells that are valid
  # projected are invalid once transformed, and st_centroid() on one of them
  # aborted this function rather than returning IDs.  Only the sort copy is
  # repaired here; the rows that come back are the repair made above, or with
  # make_valid = FALSE the caller's own.
  # A row the repair empties (a ring with no area, which s2's rebuild gives
  # back as an empty collection) is keyed by the centre of its box before
  # the repair, with area 0, below.  Keyed as an empty row, it sorted after
  # every row with a location and took its place among such rows from the
  # row order.
  emptied <- integer(0)
  if (isTRUE(make_valid)) {
    unrepaired <- sf::st_geometry(sort_sf)
    sort_sf <- .safe_make_valid(sort_sf)
    emptied <- which(sf::st_is_empty(sf::st_geometry(sort_sf)) &
                     !sf::st_is_empty(unrepaired))
  }

  # Representative points — all paths produce an sfc_POINT vector.  The
  # points and the area are each taken under tryCatch(), so that an error s2
  # raises over one feature can be dealt with below rather than ending the
  # call; when neither stops, they are what they always were.
  # The centroids and the points on the surface are taken of the geometry
  # column: sf::st_centroid() and sf::st_point_on_surface() of the sf layer
  # test st_dimension() of its rows, which is NA for an empty polygon, and
  # on a layer whose every row is empty (one polygon with a latitude beyond
  # 90, keyed as an empty one) they stopped with base R's "missing value
  # where TRUE/FALSE needed".  The points are the same for every other
  # layer.  sf's warning that a point on the surface in degrees "may not
  # give correct results" is not passed on (.key_surface_points()).
  rep_sfc <- tryCatch(switch(method,
    centroid      = suppressWarnings(sf::st_centroid(sf::st_geometry(sort_sf))),
    surface_point = .key_surface_points(sf::st_geometry(sort_sf)),
    bbox_center   = {
      geoms <- sf::st_geometry(sort_sf)
      sf::st_sfc(
        lapply(geoms, function(g) {
          bb <- sf::st_bbox(g)
          sf::st_point(c((bb["xmin"] + bb["xmax"]) / 2,
                         (bb["ymin"] + bb["ymax"]) / 2))
        }),
        crs = sf::st_crs(sort_sf)
      )
    }
  ), error = function(e) e)
  area <- tryCatch(suppressWarnings(as.numeric(sf::st_area(sort_sf))),
                   error = function(e) e)

  # The repair of the sort copy does not make every feature measurable on the
  # sphere.  st_transform() moves the vertices only, and in lon/lat s2 joins
  # them with great-circle arcs, so an edge that is straight in the layer's
  # own CRS takes a slightly different course.  Where a long edge passes
  # about a metre from another vertex of the same ring, that vertex can come
  # out on the other side of it, and the ring crosses itself.  s2 refuses
  # such a ring ("Loop 1 is not valid: Edge 36 crosses edge 52"), the repair
  # above rebuilds rings without splitting the edges that cross, and
  # st_centroid() and st_area() both stopped on it: 1 of 291 Voronoi cells of
  # Texas clipped to the state outline in EPSG:5070, valid there, in which a
  # 36.9 km cell edge passes 1.47 m from a vertex of the coastline and the
  # great circle through the edge's ends passes 0.37 m beyond that vertex.
  # A tessellation this package had just built therefore got no IDs at all.
  # .sort_key_with_refusals() measures the features s2 refuses another way
  # and leaves every other feature's key exactly as it is computed above.
  if (inherits(rep_sfc, "error") || inherits(area, "error")) {
    key <- .sort_key_with_refusals(sort_sf, key_sf, method, rep_sfc, area,
                                   repair = isTRUE(make_valid))
    rep_sfc <- key$points
    area    <- key$area
  }
  if (length(emptied) || length(boxed)) {
    pts <- lapply(seq_along(rep_sfc), function(i) rep_sfc[[i]])
    pts[emptied] <- lapply(emptied, function(i) .key_box_centre(unrepaired[[i]]))
    if (length(boxed)) {
      # The box centres were taken in the layer's CRS; a point the sort CRS
      # cannot place comes back empty and is keyed after every row with a
      # location, as an empty row is.
      if (sf::st_crs(boxed_pts) != sf::st_crs(sort_sf))
        boxed_pts <- tryCatch(
          suppressWarnings(sf::st_transform(boxed_pts, sf::st_crs(sort_sf))),
          error = function(e) sf::st_sfc(lapply(boxed_pts, function(p) sf::st_point()),
                                         crs = sf::st_crs(sort_sf)))
      pts[boxed] <- lapply(seq_along(boxed), function(k) boxed_pts[[k]])
    }
    rep_sfc <- sf::st_sfc(pts, crs = sf::st_crs(rep_sfc))
    area[c(emptied, boxed)] <- 0
  }

  # Sort key: x, y, area, original index
  xy <- suppressWarnings(sf::st_coordinates(rep_sfc))
  if (!is.matrix(xy) || nrow(xy) != nrow(polygons_sf))
    stop("ensure_stable_poly_id(): failed to compute representative coordinates.")

  area[!is.finite(area)] <- 0
  idx0 <- seq_len(nrow(polygons_sf))

  # Round the sort key before ordering.  The whole point of this function is
  # that "the same layer gets the same IDs whichever projection it arrives in",
  # and a raw double comparison cannot deliver that: cells in one column of a
  # grid share an exact x only in the CRS the grid was built in, and after a
  # round trip through another projection they differ by ~1e-11 degrees.  The
  # within-column order was then decided by that noise -- 14 of 16 cells got a
  # different ID depending on which CRS the layer arrived in, which is exactly
  # the failure the function exists to prevent.  7 decimals is about a
  # centimetre of longitude; the transform_for_sort default puts the key in
  # degrees, and the tie-break on area then index keeps the result total.
  # Rounding moves the problem to the step boundaries rather than removing
  # it: two cells whose longitudes differ by less than a step (fine cells in
  # one column near a central meridian) can still round apart in one CRS and
  # together in another -- 36 of 2,500 100 m cells did via EPSG:3035, and 6
  # decimals is no better -- which is why the documentation says "usually".
  #
  # A key in a CRS that is not geographic is in the layer's unit, and far
  # from the origin the last bits of a centre are noise: GEOS's centroids of
  # two cells of one grid column 1e12 m out differ in x by 1.2e-4 m, the
  # spacing of doubles there, far more than 1e-7, so the cells of a column
  # took their order from that noise and not from y, and the same grid got
  # other IDs at 1e12 than at the origin.  Such a key is rounded to a step
  # that grows with the magnitude of the coordinates (.key_steps(): the
  # power of two at or above 2^-44 of the largest, 256 to 512 times the
  # spacing of doubles there, never under 1e-7, which keeps 7 decimals for
  # a layer within about 1.7e6 units of its origin).  The first key takes
  # one step for the whole layer, so a column whose cells straddle a power
  # of two is not rounded at two steps.  Keys that tie there are ordered by
  # keys rounded at each feature's own step, so a polygon far out does not
  # leave the others' order to the rows.
  if (isTRUE(sf::st_is_longlat(sort_sf))) {
    ord <- order(round(xy[, 1], 7L), round(xy[, 2], 7L), signif(area, 9L), idx0)
  } else {
    ext <- .key_extent(sf::st_geometry(sort_sf), xy)
    own <- .key_steps(ext)
    lay <- .key_steps(max(ext))
    ord <- order(.key_round(xy[, 1], lay), .key_round(xy[, 2], lay),
                 .key_round(xy[, 1], own), .key_round(xy[, 2], own),
                 signif(area, 9L), idx0)
  }

  out <- .int64_restore(polygons_sf[ord, , drop = FALSE], given, which(keep)[ord])
  out[[id_col]] <- seq_len(nrow(out))
  out
}


#' Repair the rows ensure_stable_poly_id() returns
#'
#' In longitude and latitude with \code{sf::sf_use_s2()} on,
#' \code{.safe_make_valid()} is s2's rebuild, which rewrites every row it is
#' given: valid rows came back with their corners moved by up to 7e-8
#' degrees and a POLYGON as a MULTIPOLYGON, where GEOS's repair (s2 off, or a
#' projected layer) leaves the corners in place.  There only the rows s2 or
#' GEOS does not call valid are rebuilt, and the others are returned as they
#' arrived, as \code{.boundary_mend()} does.  GEOS's check reads the bare
#' coordinates on the plane: s2 reads rings without their orientation and
#' calls valid a hole outside its shell, a part inside another part and a
#' ring of collinear points, which GEOS calls invalid and s2's rebuild
#' mends.  s2's rebuild does not split crossing edges, so a row it leaves
#' invalid under either check (a bowtie, a figure eight, parts that overlap)
#' gets GEOS's repair of its coordinates, as with s2 off.  Everywhere else
#' every row is
#' repaired by GEOS, as before.  create_voronoi_polygons() repairs its
#' clipped cells with this as well, to find each cell
#' ensure_stable_poly_id() returns among them.
#'
#' The repair is kept only where it leaves a polygon.  An empty row is not
#' repaired: GEOS gave \code{POLYGON EMPTY} back as \code{LINESTRING
#' EMPTY}.  A row the repair turns into a collection keeps its polygonal
#' parts, and a row it leaves with no polygon at all (a ring with no area
#' gives lines, or an empty collection) is returned as it arrived, and its
#' position is reported (\code{report = TRUE}) for the caller to name.
#' A ring of fewer than four points encloses no area and is dropped before
#' the repair (\code{.drop_short_rings()}): GEOS stopped the whole repair on
#' a ring of two, and in degrees sf read one as the whole globe.  A row left
#' with no ring is one the repair leaves with no polygon.
#'
#' @param x An sf or sfc object.
#' @param report \code{TRUE} to return a list of \code{x} and
#'   \code{no_area}, the positions of the rows the repair left with no
#'   polygon.
#' @return \code{x}, of the same class, with the rows repaired; with
#'   \code{report = TRUE} a list as above.
#' @keywords internal
#' @noRd
.make_valid_rows <- function(x, report = FALSE) {
  g0    <- sf::st_geometry(x)
  short <- .drop_short_rings(g0)
  x_in  <- x
  if (length(short$rows)) {
    if (inherits(x, "sf")) sf::st_geometry(x_in) <- short$g else x_in <- short$g
  }
  out <- .make_valid_rows_all(x_in)
  g   <- sf::st_geometry(out)
  no_area <- integer(0)
  if (length(g)) {
    types <- as.character(sf::st_geometry_type(g, by_geometry = TRUE))
    empty <- sf::st_is_empty(g)
    was_empty <- sf::st_is_empty(g0)
    look <- which(was_empty | !(types %in% c("POLYGON", "MULTIPOLYGON")) | empty |
                  seq_along(g) %in% short$rows)
    # Rows already returned as they arrived need nothing.
    look <- look[!vapply(look, function(i) identical(g[[i]], g0[[i]]), logical(1))]
    if (length(look)) {
      geoms <- lapply(seq_along(g), function(i) g[[i]])
      for (i in look) {
        if (was_empty[i]) {
          geoms[[i]] <- g0[[i]]
          next
        }
        parts <- if (types[i] == "GEOMETRYCOLLECTION")
          suppressWarnings(sf::st_collection_extract(g[i], "POLYGON", warn = FALSE))
        else if (types[i] %in% c("POLYGON", "MULTIPOLYGON")) g[i]
        else NULL
        if (!is.null(parts)) parts <- parts[!sf::st_is_empty(parts)]
        if (length(parts)) {
          geoms[[i]] <- if (length(parts) == 1L) parts[[1L]]
                        else sf::st_combine(parts)[[1L]]
        } else {
          geoms[[i]] <- g0[[i]]
          no_area <- c(no_area, i)
        }
      }
      g <- sf::st_sfc(geoms, crs = sf::st_crs(g), precision = sf::st_precision(g))
      if (inherits(out, "sf")) sf::st_geometry(out) <- g else out <- g
    }
  }
  if (isTRUE(report)) list(x = out, no_area = no_area) else out
}


#' Drop the rings of fewer than four points
#'
#' A closed ring of two or three points encloses no area.  GEOS stops on a
#' ring of two ("Invalid number of points in LinearRing found 2"), and with
#' s2 on sf reads a polygon of one such ring in degrees as the whole globe
#' (\code{sf::st_is_full()}).  A shell that short takes its holes with it;
#' a polygon or a part left with no shell is dropped, so a row can be left
#' empty, in its own type and dimension.
#'
#' @param g An sfc.
#' @return A list: \code{g}, the sfc without those rings; \code{rows}, the
#'   positions changed; \code{gone}, those of them left empty.
#' @keywords internal
#' @noRd
.drop_short_rings <- function(g) {
  none <- list(g = g, rows = integer(0), gone = integer(0))
  if (!length(g)) return(none)
  n <- rapply(unclass(g), nrow, classes = "matrix", how = "unlist")
  if (!length(n) || all(n >= 4L)) return(none)
  short <- function(m) nrow(m) < 4L
  keep_polygon <- function(p) {
    if (!length(p) || short(p[[1L]])) return(NULL)
    p[!vapply(p, short, logical(1))]
  }
  geoms <- lapply(seq_along(g), function(i) g[[i]])
  rows <- integer(0)
  gone <- integer(0)
  for (i in seq_along(geoms)) {
    s <- geoms[[i]]
    d <- class(s)[1L]
    if (inherits(s, "POLYGON")) {
      if (!any(vapply(s, short, logical(1)))) next
      p <- keep_polygon(unclass(s))
      new <- if (is.null(p)) sf::st_polygon(dim = d) else sf::st_polygon(p, dim = d)
    } else if (inherits(s, "MULTIPOLYGON")) {
      if (!any(unlist(lapply(s, function(p) vapply(p, short, logical(1))))))
        next
      parts <- Filter(Negate(is.null), lapply(unclass(s), keep_polygon))
      new <- sf::st_multipolygon(parts, dim = d)
    } else {
      next
    }
    geoms[[i]] <- new
    rows <- c(rows, i)
    if (sf::st_is_empty(new)) gone <- c(gone, i)
  }
  if (!length(rows)) return(none)
  list(g = sf::st_sfc(geoms, crs = sf::st_crs(g), precision = sf::st_precision(g)),
       rows = rows, gone = gone)
}


#' The repair of every row, before the rows it leaves without a polygon are
#' put back (see \code{.make_valid_rows()})
#'
#' @param x An sf or sfc object.
#' @return \code{x}, of the same class, with the rows repaired.
#' @keywords internal
#' @noRd
.make_valid_rows_all <- function(x) {
  g <- sf::st_geometry(x)
  if (!length(g) || !.is_longlat(g) || !isTRUE(sf::sf_use_s2()))
    return(.safe_make_valid(x))
  invalid <- function(g) {
    ok <- tryCatch(suppressWarnings(sf::st_is_valid(g)),
                   error = function(e) rep(NA, length(g)))
    ok_geos <- tryCatch(suppressWarnings(sf::st_is_valid(sf::st_set_crs(g, NA))),
                        error = function(e) rep(NA, length(g)))
    !(ok %in% TRUE) | !(ok_geos %in% TRUE)
  }
  bad <- which(invalid(g))
  if (!length(bad)) return(x)
  g0 <- g
  g[bad] <- .safe_make_valid(g[bad])
  # s2's rebuild does not split crossing edges, so a bowtie, a figure eight
  # or a MULTIPOLYGON whose parts overlap came back with them, invalid under
  # s2 and GEOS, where with s2 off GEOS returns it valid.  Such a row gets
  # GEOS's repair of the coordinates it arrived with, which is what the call
  # gives with s2 off.  (.s2_mend(split = TRUE) is for s2 to measure: GEOS
  # does not read its loops that meet at a vertex, and it drops the overlap
  # of parts.)
  still <- bad[invalid(g[bad])]
  if (length(still)) {
    crs <- sf::st_crs(g)
    g[still] <- sf::st_set_crs(.safe_make_valid(sf::st_set_crs(g0[still], NA)), crs)
    left <- still[invalid(g[still])]
    if (length(left))
      .warn_and_log(paste0("ensure_stable_poly_id(): the repair could not make ",
                           "%d row(s) valid under both s2 and GEOS (rows %s); ",
                           "they are returned as GEOS repaired them."),
                    length(left), paste(left, collapse = ", "))
  }
  if (!inherits(x, "sf")) return(g)
  sf::st_geometry(x) <- g
  x
}


#' Positions of the features s2 refuses to take
#'
#' The conversion tried is the one \code{sf::st_centroid()} and
#' \code{sf::st_area()} make on lon/lat data with s2 on
#' (\code{sf::st_as_s2()}), so "refused" means exactly "the measurement
#' stops on this feature".  \code{sf::st_is_valid()} puts the same question
#' to s2 in one call but by another route, and a feature the two disagreed
#' about would bring the error back.  The whole vector is tried first and a
#' part that fails is halved, so one refused feature in a large layer costs a
#' few passes over it rather than one conversion per feature (0.8 s against
#' 17 s for one refused cell among 30,000).
#'
#' @param g An sfc vector in a geographic CRS.
#' @param idx Positions in \code{g} to examine.
#' @return Integer positions in \code{g}, ascending; \code{integer(0)} when
#'   s2 takes every feature.
#' @keywords internal
#' @noRd
.s2_refused <- function(g, idx = seq_along(g)) {
  if (!length(idx)) return(integer(0))
  # suppressMessages(): st_as_s2() announces a dropped Z or M coordinate on
  # every call, and this makes many.
  taken <- tryCatch({ suppressMessages(sf::st_as_s2(g[idx])); TRUE },
                    error = function(e) FALSE)
  if (taken) return(integer(0))
  if (length(idx) == 1L) return(idx)
  half <- seq_len(length(idx) %/% 2L)
  c(.s2_refused(g, idx[half]), .s2_refused(g, idx[-half]))
}


#' Second repair of one lon/lat feature: rebuild it with crossing edges split
#'
#' On lon/lat data with s2 on, \code{sf::st_make_valid()} is s2's rebuild and
#' passes its \code{...} to the rebuild's options, so
#' \code{split_crossing_edges = TRUE} has s2 put a vertex where two edges of
#' a ring cross and assemble the loops from the pieces.  This package does
#' not import s2 and needs no call into it for this.  The Texas cell (see
#' \code{ensure_stable_poly_id()}) comes back in four parts where it had two:
#' the part the long edge cut through is now two lobes and the 4 square
#' metres where the coastline vertex poked through, and the parts' areas sum
#' to within 40 square metres, in 2,949 square kilometres, of the signed area
#' of the rings as they stood.
#'
#' The result is for s2 to measure and for nothing else.  s2 can write loops
#' that meet at a vertex as the rings of one polygon, which GEOS does not
#' read as the same shape.
#'
#' @param g1 An sfc vector of length one in a geographic CRS; s2 must be on.
#' @return The repaired sfc of length one, or \code{NULL} when the repair
#'   stops, gives something other than a non-empty polygon, or gives a
#'   polygon s2 refuses as well.
#' @keywords internal
#' @noRd
.split_crossing_edges <- function(g1) {
  fixed <- tryCatch(
    suppressWarnings(sf::st_make_valid(g1, split_crossing_edges = TRUE)),
    error = function(e) NULL)
  if (is.null(fixed) || length(fixed) != 1L) return(NULL)
  polygonal <- as.character(sf::st_geometry_type(fixed)) %in%
    c("POLYGON", "MULTIPOLYGON")
  if (!polygonal || sf::st_is_empty(fixed) || length(.s2_refused(fixed)))
    return(NULL)
  fixed
}


#' Sort-key points and areas for a layer in which s2 refuses some features
#'
#' Called by \code{ensure_stable_poly_id()} when the representative points or
#' the areas of the sort copy could not be taken in one call.  The features
#' s2 refuses are found; each gets a second repair of its own
#' (\code{.split_crossing_edges()}), and one that s2 refuses after that too
#' is measured as plane geometry in the layer's own CRS.  Every other
#' feature is measured by the calls \code{ensure_stable_poly_id()} makes,
#' feature by feature the same numbers, so its key does not change.  One
#' warning says how many features took each route.  When s2 refuses none,
#' the error was not s2's, and the features are measured one by one
#' (\code{.sort_key_rowwise()}).  A feature whose point or area cannot be
#' taken on any route is keyed by the centre of its box with area 0.
#'
#' @param sort_sf The sort copy: the layer in the sort CRS, repaired once
#'   when \code{repair} is \code{TRUE}.
#' @param own_sf The layer in its own CRS, row for row with \code{sort_sf}.
#' @param method The representative-point method.
#' @param points,area What the caller's attempt gave: the sfc of points and
#'   the numeric areas, or the error either one raised.
#' @param repair Whether repairs were asked for (\code{make_valid}).  When
#'   \code{FALSE} the second repair is not tried either.
#' @return A list of \code{points}, an sfc_POINT vector in the sort CRS, and
#'   \code{area}, numeric; one of each per feature.
#' @keywords internal
#' @noRd
.sort_key_with_refusals <- function(sort_sf, own_sf, method, points, area,
                                    repair = TRUE) {
  cause <- if (inherits(points, "error")) points else area
  g <- sf::st_geometry(sort_sf)

  # Not every error is s2's.  sf sends lon/lat data to s2 and nothing else,
  # and of the three kinds of representative point only the centroid is
  # taken there: st_point_on_surface() is GEOS whatever the CRS, and the box
  # centre is arithmetic on the coordinates.  The area is s2's for all
  # three.  A feature whose point or area cannot be taken for another reason
  # (GEOS stops on a ring with fewer than three distinct vertices, say) is
  # keyed by the centre of its box in the copy's CRS with area 0, as an
  # empty row is keyed, after the measurements below.  Raising GEOS's error
  # again ended the call with a message about a ring the caller never saw,
  # and with no key for any feature.
  refused <- if (isTRUE(sf::st_is_longlat(g))) .s2_refused(g) else integer(0)
  if (!length(refused))
    return(.sort_key_rowwise(g, method, points, area))

  # The second repair goes to the refused features alone and to a copy that
  # only s2 measures.  Repairing the whole layer a second time happened to
  # leave the centroids and areas of the other 290 Texas cells bit for bit
  # the same, but nothing promises that of a rebuild, and a feature the
  # function could already key must keep the key it had.  With
  # make_valid = FALSE the caller asked for no repair, so none is tried and
  # the refused features go straight to the plane.
  s2_g  <- g
  split <- integer(0)
  if (isTRUE(repair)) {
    for (i in refused) {
      fixed <- .split_crossing_edges(g[i])
      if (is.null(fixed)) next
      s2_g[i] <- fixed
      split   <- c(split, i)
    }
  }
  planar <- setdiff(refused, split)
  sphere <- setdiff(seq_along(g), planar)

  n    <- length(g)
  pts  <- vector("list", n)
  area <- rep(NA_real_, n)
  # A feature whose area or centroid stops for a reason other than s2's
  # refusal is measured alone and, where it stops again, left NA here and
  # keyed by its box below (.key_area_rows(), .key_point_rows()).
  failed <- logical(n)
  if (length(sphere)) {
    a <- .key_area_rows(s2_g[sphere])
    area[sphere] <- a$area
    failed[sphere[a$failed]] <- TRUE
    if (identical(method, "centroid")) {
      p <- .key_point_rows(s2_g[sphere], "centroid")
      pts[sphere] <- p$points
      failed[sphere[p$failed]] <- TRUE
    }
  }

  if (length(planar)) {
    # Plane geometry on the layer's own coordinates.  The CRS is taken off
    # first, so that GEOS does the arithmetic whatever the CRS is: a layer
    # that arrived in lon/lat would otherwise go back to s2 for its centroid,
    # the very call that stopped, and to lwgeom, which is not a dependency,
    # for its area.  The area is therefore in the square of the layer's own
    # unit (square degrees for a lon/lat layer), not in square metres.  It is
    # the third key, consulted only between features whose points agree to
    # the centimetre, where all it has to be is the same number on every
    # call.
    own_g <- sf::st_geometry(own_sf)[planar]
    flat  <- sf::st_set_crs(own_g, NA)
    a <- .key_area_rows(flat)
    area[planar] <- a$area
    failed[planar[a$failed]] <- TRUE
    if (identical(method, "centroid")) {
      p  <- .key_point_rows(flat, "centroid")
      ok <- setdiff(seq_along(p$points), p$failed)
      if (length(ok)) {
        ctr <- sf::st_sfc(p$points[ok], crs = sf::st_crs(own_g))
        if (sf::st_crs(ctr) != sf::st_crs(g))
          ctr <- sf::st_transform(ctr, sf::st_crs(g))
        pts[planar[ok]] <- ctr
      }
      failed[planar[p$failed]] <- TRUE
    }
  }

  # The surface point and the box centre never went near s2: they are the
  # caller's, taken from the sort copy as on any other call, or, when that
  # call stopped, feature by feature.
  if (identical(method, "centroid")) {
    points <- pts
  } else if (inherits(points, "error")) {
    p <- .key_point_rows(g, method)
    points <- p$points
    failed[p$failed] <- TRUE
  } else if (any(failed)) {
    points <- lapply(seq_along(points), function(i) points[[i]])
  }
  for (i in which(failed)) {
    points[[i]] <- .key_box_centre(g[[i]])
    area[i] <- 0
  }
  if (!inherits(points, "sfc"))
    points <- sf::st_sfc(points, crs = sf::st_crs(g))

  .warn_and_log(
    paste0("ensure_stable_poly_id(): s2 refused %d of %d feature(s) on the ",
           "lon/lat copy the sort key is measured on (\"%s\"). Keyed from a ",
           "second repair of that copy with crossing edges split: %d%s. ",
           "Keyed from plane geometry in the layer's own CRS instead: %d. ",
           "These keys are close to the spherical ones but not exactly equal ",
           "to them.%s The keys of the features s2 accepted are the ones they ",
           "always had, their IDs follow from the order of all the keys, and ",
           "%s"),
    length(refused), n, conditionMessage(cause), length(split),
    if (isTRUE(repair)) "" else " (none is tried with make_valid = FALSE)",
    length(planar),
    # The second repair is made on the lon/lat copy, so its key is the same
    # whichever projection the layer arrives in.  The plane route is not: it
    # measures in the layer's own CRS, and the plane centroid of the Texas
    # cell this guard was written for lies 9 to 73 m from the spherical one
    # depending on that CRS.  A neighbour whose key falls inside that gap
    # changes places with it, which is the one promise of this function the
    # route cannot keep, so the warning says so whenever the route is taken.
    if (length(planar))
      paste0(" A feature keyed in the plane is measured in the CRS the layer ",
             "arrived in, so it can take another place in the order when the ",
             "same layer arrives in another projection, and the IDs between ",
             "the two places move with it.")
    else "",
    # The rows returned are not this copy.  With make_valid = TRUE they are
    # the repair .make_valid_rows() made in the layer's own CRS before the
    # key was taken, which for a row it rewrote is not the row as it arrived.
    if (isTRUE(repair))
      paste0("the rows returned are the repaired polygons, made in the layer's ",
             "own CRS (see `make_valid`), not the copy keyed here.")
    else "the geometry returned is the caller's own.")

  list(points = points, area = area)
}

#' The largest absolute coordinate of each feature of the sort copy
#'
#' The largest finite absolute value among a feature's coordinates and its
#' representative point, 0 when it has none.  It sets the rounding step of
#' the feature's key (\code{.key_steps()}).
#'
#' @param g The sort copy's geometry.
#' @param xy The representative points' coordinates, row for row with
#'   \code{g}.
#' @return Numeric, one value per feature.
#' @keywords internal
#' @noRd
.key_extent <- function(g, xy) {
  big <- function(v) {
    v <- as.numeric(v)
    v <- abs(v[is.finite(v)])
    if (length(v)) max(v) else 0
  }
  ext <- vapply(g, function(s) big(unlist(s)), numeric(1), USE.NAMES = FALSE)
  pmax(ext, apply(xy[, 1:2, drop = FALSE], 1L, big))
}


#' Round sort keys to their steps
#'
#' A step of 1e-7 rounds as \code{round(x, 7)} does, so a key in a layer
#' within about 1.7e6 units of its origin is the one it always was.
#'
#' @param x Numeric keys.
#' @param step Numeric steps, one or one per key (\code{.key_steps()}).
#' @return Numeric, the rounded keys.
#' @keywords internal
#' @noRd
.key_round <- function(x, step) {
  step <- rep_len(step, length(x))
  ifelse(step == 1e-7, round(x, 7L), round(x / step) * step)
}


#' Rounding steps of sort keys in a CRS that is not geographic
#'
#' The power of two at or above 2^-44 of the largest absolute coordinate,
#' never under 1e-7.  Powers of two make the features of one magnitude share
#' a step and make the rounded keys exact multiples of it.
#'
#' @param extent Numeric, the largest absolute coordinate of each feature
#'   (\code{.key_extent()}), or of the layer.
#' @return Numeric steps, one per feature.
#' @keywords internal
#' @noRd
.key_steps <- function(extent) {
  e <- ifelse(is.finite(extent) & extent > 0, extent, 1)
  pmax(1e-7, 2^(ceiling(log2(e)) - 44))
}


#' Points on the surface of the sort copy's features
#'
#' GEOS's point on the surface, planar in degrees on a lon/lat copy, taken of
#' the geometry so that sf has no attributes to warn about.  sf's warning
#' that such a point "may not give correct results for longitude/latitude
#' data" is not passed on: the key is a sort order in degrees, which the
#' help of \code{ensure_stable_poly_id()} states, and \code{.pooled_xy()}
#' muffles the same text.  The points are those of
#' \code{sf::st_point_on_surface()}, bit for bit.
#'
#' @param g An sfc of polygons.
#' @return An sfc_POINT, row for row with \code{g}.
#' @keywords internal
#' @noRd
.key_surface_points <- function(g) {
  withCallingHandlers(
    sf::st_point_on_surface(.drop_empty_parts(g)),
    warning = function(w)
      if (grepl("st_point_on_surface may not give correct results",
                conditionMessage(w), fixed = TRUE))
        invokeRestart("muffleWarning"))
}


#' The centre of a feature's box, the key of a feature that cannot be measured
#'
#' The same arithmetic as \code{method = "bbox_center"} of
#' \code{ensure_stable_poly_id()}.  An empty feature gives an empty point,
#' which sorts after every feature with a location.
#'
#' @param s An sfg.
#' @return A POINT sfg.
#' @keywords internal
#' @noRd
.key_box_centre <- function(s) {
  bb <- sf::st_bbox(s)
  sf::st_point(c((bb["xmin"] + bb["xmax"]) / 2,
                 (bb["ymin"] + bb["ymax"]) / 2))
}


#' Areas of the sort copy, feature by feature where the whole call stops
#'
#' @param g An sfc.
#' @return A list: \code{area}, numeric, row for row with \code{g}, NA
#'   where the area cannot be taken; \code{failed}, the positions where it
#'   cannot.
#' @keywords internal
#' @noRd
.key_area_rows <- function(g) {
  one <- function(x) tryCatch(suppressWarnings(as.numeric(sf::st_area(x))),
                              error = function(e) NULL)
  a <- one(g)
  if (!is.null(a)) return(list(area = a, failed = integer(0)))
  vals <- lapply(seq_along(g), function(i) one(g[i]))
  bad  <- vapply(vals, is.null, logical(1))
  list(area = vapply(vals, function(v) if (is.null(v)) NA_real_ else v, numeric(1)),
       failed = which(bad))
}


#' Representative points of the sort copy, feature by feature where the
#' whole call stops
#'
#' @param g An sfc.
#' @param method The representative-point method of
#'   \code{ensure_stable_poly_id()}.
#' @return A list: \code{points}, a list of POINT sfg (\code{NULL} where
#'   the point cannot be taken), row for row with \code{g}; \code{failed},
#'   the positions where it cannot.
#' @keywords internal
#' @noRd
.key_point_rows <- function(g, method) {
  take <- function(x) tryCatch(switch(method,
    centroid      = suppressWarnings(sf::st_centroid(x)),
    surface_point = .key_surface_points(x),
    bbox_center   = sf::st_sfc(lapply(x, .key_box_centre), crs = sf::st_crs(x))),
    error = function(e) NULL)
  as_list <- function(p) lapply(seq_along(p), function(i) p[[i]])
  p <- take(g)
  if (!is.null(p)) return(list(points = as_list(p), failed = integer(0)))
  pts <- lapply(seq_along(g), function(i) {
    q <- take(g[i])
    if (is.null(q)) NULL else q[[1L]]
  })
  list(points = pts, failed = which(vapply(pts, is.null, logical(1))))
}


#' Sort-key points and areas when the one-call measurement stopped on a
#' feature s2 does not refuse
#'
#' Each feature is measured alone; one whose point or area cannot be taken
#' (GEOS stops on a ring with fewer than three distinct vertices, say) gets
#' the centre of its box in the copy's CRS and area 0, as an empty row is
#' keyed.  Every other feature gets the numbers the one call gives.  No
#' warning: the order is total and the rows returned are not this copy.
#'
#' @param g The sort copy's geometry.
#' @param method The representative-point method.
#' @param points,area What the one call gave: an sfc and a numeric, or the
#'   error either raised.
#' @return A list of \code{points}, an sfc_POINT in the copy's CRS, and
#'   \code{area}, numeric.
#' @keywords internal
#' @noRd
.sort_key_rowwise <- function(g, method, points, area) {
  failed <- logical(length(g))
  if (inherits(area, "error")) {
    a <- .key_area_rows(g)
    area <- a$area
    failed[a$failed] <- TRUE
  }
  if (inherits(points, "error")) {
    p <- .key_point_rows(g, method)
    points <- p$points
    failed[p$failed] <- TRUE
  } else if (any(failed)) {
    points <- lapply(seq_along(points), function(i) points[[i]])
  }
  for (i in which(failed)) {
    points[[i]] <- .key_box_centre(g[[i]])
    area[i] <- 0
  }
  if (!inherits(points, "sfc"))
    points <- sf::st_sfc(points, crs = sf::st_crs(g))
  list(points = points, area = area)
}

# -----------------------------------------------------------------------------
# Cache key builder
# -----------------------------------------------------------------------------

#' Build a deterministic cache key from geometry, CRS, and parameters
#'
#' Uses digest on the binary WKB representation of geometry, which is much
#' faster on complex geometries than hashing WKT text.
#'
#' @param boundary An sf or sfc object.
#' @param type Character grid/tessellation type.
#' @param target_cells Approximate desired cells.
#' @param ... Additional parameters affecting the grid.
#' @param version The package version, hashed into the key so that a cache
#'   that outlives a package upgrade (one persisted by a user, say) cannot
#'   hand a grid built by an older \code{create_grid_polygons()} to a newer
#'   one.  An argument only so that tests can vary it.
#' @param s2_engine \code{NULL}, or the session's \code{sf::sf_use_s2()}
#'   setting for a grid returned in degrees, whose cells follow it (see
#'   create_grid_polygons_cached()).  Hashed only when not \code{NULL}, so
#'   every other key is the one it was before the argument existed.
#' @return A length-1 character vector.
#' @keywords internal
#' @noRd
.cache_key <- function(boundary, type, target_cells, ...,
                       version = .spatialkit_version(), s2_engine = NULL) {
  # The CRS's full WKT, not its `input` name.  A layer read from a file with
  # a custom CRS reports a generic name such as "unknown", so two different
  # site-centred CRSs with the same local boundary coordinates shared a key,
  # and the second site was handed the first one's grid, 11,000 km away.
  # The cost is a rebuild when one CRS arrives written two ways (an EPSG
  # code and the equivalent proj string).
  crs_obj <- sf::st_crs(boundary)
  crs_token <- if (!is.null(crs_obj) && !is.na(crs_obj) &&
                   !is.null(crs_obj$wkt) && nzchar(crs_obj$wkt)) crs_obj$wkt
               else "NA_CRS"

  # The binary (WKB) digest of the union of the rows, each repaired first as
  # create_grid_polygons() repairs them (.boundary_union()), so a boundary of
  # valid rows keeps the key it had.  The rows were unioned as they came, and
  # a boundary create_grid_polygons() builds a grid on (a bowtie row beside a
  # square) stopped here with GEOS's bare "TopologyException"; the fallback
  # unioned again and stopped the same way.  A key needs no topology: when
  # the union cannot be taken, the WKB of the rows is hashed, and
  # create_grid_polygons() gives the outcome it gives uncached.
  geom_hash <- tryCatch(
    digest::digest(sf::st_as_binary(.boundary_union(boundary))),
    error = function(e) digest::digest(sf::st_as_binary(sf::st_geometry(boundary)))
  )

  dots <- list(...)
  if (length(dots)) {
    nms <- names(dots)
    if (!is.null(nms)) {
      nms[is.na(nms) | !nzchar(nms)] <- ""
      dots <- dots[order(nms)]
    }
  }

  # `target_cells` goes into the hashed payload rather than into the key text:
  # as.integer() truncated it, so 25.2 and 25.7 collided on one key (the second
  # call silently got the first one's grid), and a NULL target_cells collapsed
  # paste0() to character(0), which crashes the exists() lookup downstream.
  # The "spatialkit_grid::" prefix marks the entry as ours, so
  # clear_grid_cache() can tell its own bindings from anything else living in
  # the environment it is handed.
  payload <- list(geom_hash = geom_hash, crs = crs_token,
                  target_cells = target_cells, args = dots,
                  version = as.character(version))
  if (!is.null(s2_engine)) payload$s2 <- isTRUE(s2_engine)
  paste0("spatialkit_grid::", type, "::", digest::digest(payload))
}

# The `crs` create_grid_polygons() is given in these arguments, read as it
# reads it: by name, partial name or position.  It is taken from a copy of
# create_grid_polygons() whose body returns it, so the arguments are matched
# to the builder's own formals.  NULL when no `crs` is given, and when the
# builder refuses the arguments; the builder then stops on them as it does
# uncached.
.grid_crs_arg <- function(boundary, ...) {
  crs_of <- create_grid_polygons
  body(crs_of) <- quote(crs)
  tryCatch(crs_of(boundary, ...), error = function(e) NULL)
}

# Whether create_grid_polygons() returns its grid in degrees for these
# arguments: a geographic `crs` (.grid_crs_arg(); a layer is read as its
# CRS), or a boundary that is still in degrees.  Arguments the builder
# refuses give FALSE here.
.grid_returned_in_degrees <- function(boundary, ...) {
  crs <- .grid_crs_arg(boundary, ...)
  .is_geographic_crs(crs) || .is_longlat(boundary)
}

# The installed version string; a separate function so that the key can be
# computed with the package loaded any way (installed or via pkgload).
.spatialkit_version <- function() {
  v <- tryCatch(as.character(utils::packageVersion("spatialkit")),
                error = function(e) NA_character_)
  if (is.na(v)) "unknown" else v
}

# Insertion order of each cache environment's entries, so that the oldest can
# be evicted when the cache is full.  Kept here, keyed by the environment's
# identity, rather than as a binding inside the cache environment: a user
# who hands over their own environment gets nothing written into it but the
# grids.  A recycled address is harmless because the order is re-derived
# from what is still bound before it is used, and .set_cache_order() registers
# a finalizer so an entry does not outlive the environment it describes.
.gmt_cache_meta <- new.env(parent = emptyenv())

.cache_env_id <- function(cache_env) format(cache_env)

.cache_order <- function(cache_env) {
  o <- get0(.cache_env_id(cache_env), envir = .gmt_cache_meta, inherits = FALSE)
  if (is.character(o)) o else character(0)
}

.set_cache_order <- function(cache_env, order) {
  id <- .cache_env_id(cache_env)
  # First time we record anything for this environment, arrange for its entry
  # to die with it.  Without this the registry grew one permanent character
  # vector per cache environment ever used -- the environments themselves are
  # collected, so no caller could name them to clear them, and
  # clear_grid_cache() only removes the entry for the environment it is
  # handed.  The finalizer takes the environment as its ARGUMENT rather than
  # closing over it, so registering it does not keep the environment alive.
  if (!exists(id, envir = .gmt_cache_meta, inherits = FALSE))
    reg.finalizer(cache_env, function(e) {
      eid <- format(e)
      if (exists(eid, envir = .gmt_cache_meta, inherits = FALSE))
        rm(list = eid, envir = .gmt_cache_meta)
    }, onexit = FALSE)
  assign(id, order, envir = .gmt_cache_meta)
  invisible(order)
}

# -----------------------------------------------------------------------------
# Cached grid builder
# -----------------------------------------------------------------------------

#' Create and cache grid polygons over a boundary
#'
#' Builds a grid with [create_grid_polygons()], gives it stable IDs with
#' [ensure_stable_poly_id()], and keeps it, so a repeat call with the same
#' arguments returns the kept grid.
#'
#' A grid returned in degrees (a geographic `crs` passed through `...`) is
#' cached once per [sf::sf_use_s2()] setting: a grid laid in degrees is
#' clipped by s2 with the setting on and by GEOS with it off, and
#' [ensure_stable_poly_id()] rebuilds the cells s2 or GEOS calls invalid
#' with s2's rebuild with the setting on and repairs every cell with GEOS with it off,
#' so the grid differs between the two settings. A call is handed the grid
#' of the session's setting. A grid laid and returned in a
#' projected CRS is clipped and repaired by GEOS under either setting and is
#' cached once.
#'
#' @param boundary An sf or sfc polygonal object. One that mixes XY and XYZ
#'   (or XYM) geometries, or whose geometries carry M (XYM or XYZM), is read
#'   without Z and M, as in [create_grid_polygons()], and shares its cache
#'   entry with the same boundary in XY.
#'   Its rows without a location, and those the repair leaves without a
#'   polygon, are left out, and a boundary with none left, or in a
#'   geographic CRS with a latitude beyond 90 degrees, is refused, as in
#'   [create_grid_polygons()]; a boundary shares its cache entry with its
#'   rows that have a location.
#' @param target_cells Approximate desired number of cells, or what
#'   `target_cells` of [create_grid_polygons()] accepts besides a number (a
#'   selection, a profile or ranked levels, read as a count first). Default
#'   `NULL`, as in [create_grid_polygons()], so the grid can be sized by
#'   `cellsize` or `n` passed through `...` instead.
#' @param type Grid type: `"square"` (the default) or `"hex"`, matching
#'   [create_grid_polygons()].
#' @param ... Further arguments to [create_grid_polygons()], such as
#'   `cellsize`, `n` or `crs`.
#' @param cache_env Environment the grids are kept in. The default is the
#'   package's own cache, which [clear_grid_cache()] empties; pass a new
#'   environment to keep a separate cache.
#' @param max_entries Maximum number of grids the cache holds.  Default 50.
#'   Once full, adding a grid evicts the one added earliest, so a loop over
#'   many boundaries holds at most this many grids (about 2 MB per 2,500-cell
#'   grid) rather than every grid it ever built for the life of the session.
#'   \code{\link{clear_grid_cache}} empties it outright.
#' @return An sf data frame with a stable `poly_id` column. The rows are
#'   re-ordered and re-numbered by [ensure_stable_poly_id()], which
#'   [create_grid_polygons()] does not do: the same cell therefore carries a
#'   different `poly_id` depending on which of the two builders produced
#'   it.  Use one builder throughout an analysis; joining a
#'   summary keyed on IDs from one onto geometries from the other draws the
#'   values on the wrong polygons.
#' @family cell building
#' @seealso [clear_grid_cache()] to empty the cache.
#' @examples
#' library(sf)
#' bnd <- st_sf(geometry = st_sfc(st_polygon(list(rbind(
#'   c(0, 0), c(100, 0), c(100, 100), c(0, 100), c(0, 0)
#' ))), crs = 32632))
#' g <- create_grid_polygons_cached(bnd, target_cells = 16, type = "hex")
#' # 27, not 16: clipping keeps every hexagon that overhangs the boundary,
#' # which adds more at a small target (see ?create_grid_polygons)
#' nrow(g)
#' # The IDs come from ensure_stable_poly_id(), so they follow the geometry:
#' # the same request with the boundary's vertices in another order gives the
#' # same ID to the same cell.
#' bnd2 <- st_sf(geometry = st_sfc(st_polygon(list(rbind(
#'   c(100, 100), c(0, 100), c(0, 0), c(100, 0), c(100, 100)
#' ))), crs = 32632))
#' g2 <- create_grid_polygons_cached(bnd2, target_cells = 16, type = "hex")
#' same_cell <- match(st_as_text(st_geometry(g2)), st_as_text(st_geometry(g)))
#' all(g2$poly_id == g$poly_id[same_cell])
#' @export
create_grid_polygons_cached <- function(boundary,
                                        target_cells = NULL,
                                        type = c("square", "hex"),
                                        ...,
                                        cache_env = .gmt_cache,
                                        max_entries = 50L) {
  type <- match.arg(type)
  if (!is.numeric(max_entries) || length(max_entries) != 1L ||
      !is.finite(max_entries) || max_entries < 1)
    stop("create_grid_polygons_cached(): `max_entries` must be a single number >= 1.",
         call. = FALSE)
  max_entries <- as.integer(max_entries)
  # A selection, a profile or the ranked levels of determine_optimal_levels()
  # is read as a count first, by the rule create_grid_polygons() applies, so
  # the key holds the count and the same grid is found whichever form gave it.
  if (!is.null(target_cells) &&
      !(is.numeric(target_cells) && length(target_cells) == 1L &&
        is.null(attributes(target_cells))))
    target_cells <- .without_refit(
      .resolve_cell_count(target_cells, "target_cells",
                          "create_grid_polygons_cached"))$n
  # A whole count is keyed as a double, so an integer such as a selection's
  # `$best` and the double read off the selection itself share one entry.
  if (is.integer(target_cells) && length(target_cells) == 1L &&
      is.null(attributes(target_cells)))
    target_cells <- as.numeric(target_cells)

  bnd <- if (inherits(boundary, "sfc")) sf::st_as_sf(boundary) else boundary
  if (!inherits(bnd, "sf"))
    stop(paste0("create_grid_polygons_cached(): 'boundary' must be sf/sfc POLYGON/MULTIPOLYGON",
                .tess_hint(bnd, "$boundary"), "."))
  # A boundary that mixes XY and XYZ (or XYM) polygons, or whose polygons
  # carry M, is read in XY (.xy_if_mixed_or_m()) before the projection and
  # the cache key, as create_grid_polygons() reads it: the union the key
  # hashes stopped on it with GEOS's message.  The grid is new geometry, so
  # nothing is said, and such a boundary shares its key with the same
  # boundary in XY.  A layer of points in an sfc_GEOMETRY column is read as
  # the same points in sfc_POINT (.typed_points()), so it gets
  # create_grid_polygons()'s refusal of a boundary that is not polygonal:
  # on the column sf::st_cast() returns, the cache key stopped first with
  # "Not compatible with STRSXP".
  bnd <- .xy_if_mixed_or_m(.typed_points(bnd))
  # Only the rows with a location, read as given, as create_grid_polygons()
  # reads them (.boundary_located()), so a square beside an empty row or a
  # row with a vertex at Inf shares its key with the square alone, and a
  # boundary with no row left, or in degrees with a latitude beyond 90, is
  # refused before the projection.
  nothing <- "no cell can be built in it"
  bnd <- .boundary_located(bnd, "create_grid_polygons_cached", nothing)
  # The key is taken on the boundary projected as create_grid_polygons()
  # projects it without `crs` (.project_for_grid()).  Without `crs` the grid
  # is built on that copy too, which is the projection the uncached builder
  # makes.  With `crs` the builder transforms the boundary to `crs` itself,
  # so it is handed the caller's boundary: built on the projected copy, a
  # boundary in degrees was transformed twice, and every corner of the grid
  # differed from the uncached grid's in the last bits.
  own <- bnd
  bnd <- .project_for_grid(bnd, "create_grid_polygons_cached")
  # The projection empties a row it cannot place.
  bnd <- .boundary_located(bnd, "create_grid_polygons_cached", nothing, moved = TRUE)
  build_on <- if (is.null(.grid_crs_arg(bnd, target_cells = target_cells,
                                        type = type, ...))) bnd else own

  # A grid returned in degrees (a geographic `crs` in `...`) follows the
  # session's sf::sf_use_s2(): laid in degrees it is clipped by s2 with s2 on
  # and by GEOS with s2 off, and ensure_stable_poly_id() below rebuilds the
  # cells s2 or GEOS calls invalid with s2's rebuild with s2 on and repairs
  # every cell with GEOS's with s2 off.  The two settings give two grids,
  # and a key without the setting handed back the grid of whichever setting
  # filled the cache first.  The setting goes into the key
  # of such a grid only; every other key is as it was, so a grid laid and
  # returned in a projected CRS (which does not depend on the setting) is
  # still found.
  s2_engine <- if (.grid_returned_in_degrees(bnd, target_cells = target_cells,
                                             type = type, ...))
    isTRUE(sf::sf_use_s2()) else NULL
  key <- .cache_key(bnd, type, target_cells, ..., s2_engine = s2_engine)

  if (exists(key, envir = cache_env, inherits = FALSE))
    return(get(key, envir = cache_env, inherits = FALSE))

  # ensure_stable_poly_id() is applied here and NOT in create_grid_polygons(),
  # so the same cell carried a different poly_id depending on which of the two
  # functions built it; mixing them (assign with one, join geometry with the
  # other) drew cell statistics on the wrong polygons for 8 of 9 cells.  The
  # cached builder is documented as memoizing create_grid_polygons(), so the
  # renumbering has to be visible in its documentation -- see @return -- and
  # callers must not mix the two builders for one analysis.
  out <- create_grid_polygons(build_on, target_cells = target_cells, type = type, ...)
  out <- ensure_stable_poly_id(out)

  # Evict the oldest entries first when the cache is full.  The order vector
  # is re-derived from what is actually bound, so an entry removed behind
  # our back (rm() by the user) does not count against the cap.
  order <- .cache_order(cache_env)
  order <- order[vapply(order, exists, logical(1), envir = cache_env,
                        inherits = FALSE)]
  while (length(order) >= max_entries) {
    rm(list = order[1L], envir = cache_env)
    order <- order[-1L]
  }
  assign(key, out, envir = cache_env)
  .set_cache_order(cache_env, c(order, key))
  out
}


#' Clear the in-session grid cache
#'
#' Empties the cache that [create_grid_polygons_cached()] fills, and returns
#' the number of grids removed.
#'
#' @param cache_env The cache to clear. The default is the package's own;
#'   pass an environment only if you passed the same one to
#'   `create_grid_polygons_cached(cache_env = )`.
#' @return Invisibly, the number of entries removed.
#' @family options and caches
#' @seealso [create_grid_polygons_cached()], which fills the cache.
#' @examples
#' library(sf)
#' bnd <- st_sf(geometry = st_sfc(st_polygon(list(rbind(
#'   c(0, 0), c(100, 0), c(100, 100), c(0, 100), c(0, 0)
#' ))), crs = 32632))
#' invisible(clear_grid_cache())   # start from an empty cache
#' g1 <- create_grid_polygons_cached(bnd, target_cells = 9)
#' g2 <- create_grid_polygons_cached(bnd, target_cells = 9)   # cache hit
#' print(clear_grid_cache())   # 1: the grid cached above
#' print(clear_grid_cache())   # 0: already empty
#' @export
clear_grid_cache <- function(cache_env = .gmt_cache) {
  # Only OUR entries.  rm(ls()) wiped every binding in the environment it was
  # given -- a user who passed their own workspace lost unrelated objects and
  # was told they were "entries removed".
  keys <- ls(envir = cache_env, all.names = TRUE)
  keys <- keys[startsWith(keys, "spatialkit_grid::")]
  if (length(keys)) rm(list = keys, envir = cache_env)
  if (exists(.cache_env_id(cache_env), envir = .gmt_cache_meta, inherits = FALSE))
    rm(list = .cache_env_id(cache_env), envir = .gmt_cache_meta)
  invisible(length(keys))
}
