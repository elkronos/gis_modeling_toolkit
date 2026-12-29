# -----------------------------------------------------------------------------
# CRS Selection
# -----------------------------------------------------------------------------

#' Evaluate an expression with sf's spherical engine (s2) switched on
#'
#' On lon/lat data sf hands st_area(), st_centroid(), st_union() and
#' st_sample() to s2 when \code{sf::sf_use_s2()} is TRUE.  With it FALSE,
#' areas and sampling need lwgeom, which this package does not depend on
#' ("package lwgeom required" from every Voronoi tessellation, even a
#' projected one, because the stable-ID sort key is measured in lon/lat), and
#' centroids and unions become planar arithmetic on degrees, which moves the
#' centre that picks a UTM zone and prints sf's warnings past \code{quiet}.
#' The package's own measurements on the sphere therefore run with s2 on
#' whatever the session says, and the session's setting is restored on the
#' way out, error or not.  Nothing is toggled when s2 is already on.
#'
#' @param expr Expression to evaluate.
#' @return The value of \code{expr}.
#' @keywords internal
#' @noRd
.with_s2 <- function(expr) {
  if (isTRUE(sf::sf_use_s2())) return(expr)
  suppressMessages(sf::sf_use_s2(TRUE))
  on.exit(suppressMessages(sf::sf_use_s2(FALSE)), add = TRUE)
  expr
}


#' Centre of a lon/lat layer on the sphere
#'
#' The centroid s2 gives for the union of the layer, which is what
#' \code{.pick_local_projected_crs()} has always used with s2 on (the
#' default).  Three things went wrong when it was taken with a bare
#' \code{st_centroid(st_union())}: with \code{sf_use_s2(FALSE)} the centre
#' was planar in degrees, so the UTM zone chosen for data near a zone edge
#' depended on a session option; sf's warning and message about that got past
#' \code{quiet}; and with s2 on, a polygon GEOS accepts but s2 rejects (a
#' repeated vertex, common in real shapefiles) stopped
#' \code{ensure_projected()} with "Edge 1 is degenerate" although a plain
#' \code{st_transform()} of it works.  Now s2 is always used, and a layer s2
#' rejects is repaired and tried again.  If s2 rejects the repaired layer
#' too, the features it refuses are repaired one by one (\code{.s2_mend()}:
#' without their repeated vertices, then with crossing edges split), and the
#' centre is the centroid of the union of the features s2 then accepts; a
#' log line names the features s2 still refuses, which are left out.  Only
#' when s2 accepts none of the features is the centre the normalised mean of
#' the vertices' unit vectors (for a point layer exactly what s2 returns),
#' which needs no valid geometry; each ring's closing vertex counts once
#' there, so the mean does not depend on where a ring starts, and a log
#' line says it was used.  A row with a coordinate that is not finite or lies
#' beyond \code{.POOL_XY_MAX} is read as an empty row
#' (\code{.empty_unlocated()}).
#'
#' @param x_ll An sf/sfc object in a geographic CRS.
#' @return A 1 x 2 matrix (\code{X}, \code{Y}) in degrees, possibly
#'   non-finite when no centre exists (the caller falls back then).
#' @keywords internal
#' @noRd
.lonlat_centre <- function(x_ll) {
  # A row without a location places nothing: it is read as an empty row.
  g <- sf::st_geometry(.empty_unlocated(x_ll))
  centre_of <- function(geom) {
    ctr <- sf::st_coordinates(sf::st_centroid(sf::st_union(geom)))
    if (!is.numeric(ctr) || length(ctr) < 2L) stop("no centroid")
    ctr[1L, 1:2, drop = FALSE]
  }
  ctr <- tryCatch(.with_s2(centre_of(g)), error = function(e) NULL)
  if (!is.null(ctr)) return(ctr)
  ctr <- tryCatch(.with_s2(centre_of(.safe_make_valid(g))), error = function(e) NULL)
  if (!is.null(ctr)) return(ctr)

  # One feature s2 refuses even repaired (a bowtie: s2's repair leaves it as
  # it is) sent the whole layer to the mean of its vertices, in silence: on
  # 100 one-degree squares, one of them drawn with 4,000 vertices, the
  # centre moved 4 degrees to that square, and ensure_projected() chose an
  # Albers CRS centred there in place of UTM zone 14.  The features s2
  # refuses are repaired one by one, and those it refuses even then are
  # left out of the centre, with a log line.
  rows_text <- function(r) {
    k <- length(r)
    if (k == 1L) sprintf("row %d", r)
    else if (k <= 6L) sprintf("rows %s and %d", paste(r[-k], collapse = ", "), r[k])
    else sprintf("rows %s and %d more", paste(r[1:6], collapse = ", "), k - 6L)
  }
  full <- which(!sf::st_is_empty(g))
  m    <- tryCatch(.with_s2(.s2_mend(g, split = TRUE)), error = function(e) NULL)
  keep <- if (is.null(m)) integer(0) else setdiff(full, m$refused)
  if (length(keep)) {
    ctr <- tryCatch(.with_s2(centre_of(m$g[keep])), error = function(e) NULL)
    # Counted over the features that are not empty: an empty row holds no
    # location, and counted in, the figures did not add up.
    if (!is.null(ctr) && length(m$refused))
      .log_info(paste0(".pick_local_projected_crs(): s2 refuses %d of the %s ",
                       "in longitude and latitude even repaired (%s); ",
                       "the centre that places the projection is taken over the ",
                       "other %d."),
                length(m$refused),
                if (length(full) < length(g))
                  sprintf("%d features that are not empty", length(full))
                else sprintf("%d features", length(g)),
                rows_text(m$refused), length(keep))
    if (!is.null(ctr)) return(ctr)
  }

  # The mean of the vertices' unit vectors, read feature by feature on a
  # layer of mixed types or of collections, which sf::st_coordinates()
  # refuses.  Each ring's closing vertex counts once: counted twice, the
  # mean moved with the vertex a ring starts at (a bowtie listed from each of
  # its four corners gave four centres and four Albers CRSs).
  use <- if (length(keep)) keep else full
  xy  <- tryCatch(.open_ring_xy(g[use]), error = function(e) matrix(numeric(0), 0L, 2L))
  lam <- xy[, 1L] * pi / 180; phi <- xy[, 2L] * pi / 180
  v   <- c(sum(cos(phi) * cos(lam)), sum(cos(phi) * sin(lam)), sum(sin(phi)))
  ctr <- matrix(if (nrow(xy) && sqrt(sum(v^2)) > 1e-12)
                  c(atan2(v[2L], v[1L]), atan2(v[3L], sqrt(v[1L]^2 + v[2L]^2))) * 180 / pi
                else c(NA_real_, NA_real_),
                1L, 2L, dimnames = list(NULL, c("X", "Y")))
  if (all(is.finite(ctr)))
    .log_info(paste0(".pick_local_projected_crs(): %s, so the centre that places ",
                     "the projection is the mean of the vertices of %s."),
              if (is.null(m)) "s2 stopped while the features it refuses were repaired"
              else if (length(keep))
                sprintf("s2 takes no union of the %d features it accepts", length(keep))
              else "s2 refuses every feature in longitude and latitude, even repaired",
              if (length(keep)) "those features" else "the layer")
  ctr
}


#' Whether an Albers conic with these standard parallels is a candidate
#'
#' The cone constant must be at least 0.05 in absolute value (parallels that
#' straddle the equator degenerate, and PROJ refuses lat_1 = -lat_2), and
#' both parallels must lie between -90 and 90: the fallback parallels
#' \code{lat - 5} and \code{lat + 5} pass a pole when the centre is within 5
#' degrees of it, and PROJ refuses them.  A conic at a pole is the polar
#' azimuthal case, which the Lambert azimuthal candidate centred there
#' covers.
#'
#' @param lat1,lat2 Standard parallels in degrees.
#' @return \code{TRUE} or \code{FALSE}.
#' @keywords internal
#' @noRd
.albers_parallels_ok <- function(lat1, lat2) {
  cone_n <- (sin(lat1 * pi / 180) + sin(lat2 * pi / 180)) / 2
  isTRUE(is.finite(cone_n) && abs(cone_n) >= 0.05 &&
           abs(lat1) <= 90 && abs(lat2) <= 90)
}

#' The largest offset of a longitude box from a meridian
#'
#' The largest distance in longitude, on the circle, from \code{cm} to any
#' longitude between \code{lon_min} and \code{lon_max}: 180 when the meridian
#' opposite \code{cm} lies in the box, otherwise the larger of the two ends'
#' offsets, each wrapped to 0 to 180.  The zone of the CRS chooser comes from
#' the centre on the sphere, which for a layer across a pole, or one whose
#' longitudes are given outside -180 to 180, can lie far outside the box, and
#' the unwrapped difference of the box's ends then came out above 180.
#'
#' @param lon_min,lon_max The box's ends in degrees, \code{lon_min <= lon_max}.
#' @param cm The meridian in degrees.
#' @return A number from 0 to 180, or a non-finite number when the box or
#'   \code{cm} is not finite.
#' @keywords internal
#' @noRd
.lon_offset_from <- function(lon_min, lon_max, cm) {
  wrap <- function(x) { d <- abs(x - cm) %% 360; pmin(d, 360 - d) }
  off <- max(wrap(lon_min), wrap(lon_max))
  if (!is.finite(off)) return(off)
  # The meridian opposite cm lies in the box when, measured eastwards from
  # lon_min, it comes no later than lon_max.
  if ((cm + 180 - lon_min) %% 360 <= lon_max - lon_min) 180 else off
}

#' Pick a sensible local projected CRS for an sf/sfc object
#'
#' Chooses an appropriate projected coordinate reference system for spatial
#' data, favouring a UTM zone based on the dataset's geographic centroid when
#' the extent is narrow enough for one.
#'
#' Beyond about 5 degrees from the central meridian of the candidate zone, the
#' zone, a Lambert azimuthal equal-area centred on the data and (unless its
#' cone constant degenerates) an Albers conic are each scored by
#' \code{.crs_distance_error()}, which projects representative points of the
#' data and compares planar with geodesic pairwise distances.  The least
#' distorting is returned, which may still be the zone.  Forcing continental
#' data into one UTM zone produces percent-scale distance errors that propagate
#' silently into variogram ranges, block sizes, GWR bandwidth and GP
#' length-scales; a badly chosen equal-area projection does the same, which is
#' why the choice is measured rather than assumed.  Only longitude offset
#' triggers the comparison: transverse Mercator error scales with distance from
#' the central meridian, so tall narrow north-south extents keep their zone
#' without being scored.
#'
#' Data straddling the antimeridian are detected from the one very large gap in
#' the sorted longitudes and given an equal-area projection centred on the true
#' extent, since Web Mercator (EPSG:3857) would SPLIT a wrapped layer.  Data
#' that span more than 180 degrees of longitude with no such gap surround a
#' pole; when every point also lies on one side of the equator, the layer
#' circles that pole (Antarctic stations, a pan-Arctic network) and gets a
#' Lambert azimuthal equal-area centred on it, provided that measures a
#' smaller distance error than the global fallback.  Only coverage that is
#' left -- spanning both hemispheres, or a low-latitude belt the polar
#' projection fits worse -- falls back to Web Mercator (Equal Earth for
#' \code{purpose = "area"}).
#'
#' Rows with a coordinate that is not finite or lies beyond
#' \code{.POOL_XY_MAX} take no part in the choice: it is made on the layer
#' with those rows emptied (\code{.empty_unlocated()}).  So do rows with a
#' vertex at a latitude beyond 90 (\code{.beyond_pole_features()}), read on
#' the copy in WGS84.
#'
#' On the comparison path and the \code{purpose = "area"} path a candidate
#' is used only if it places every located vertex of the layer
#' (\code{.places_vertices()}; a vertex at a latitude beyond 90 takes no
#' part, \code{.located_vertices()}).  One that does not gets
#' \code{distance_error} \code{NA}, is not chosen, and the log line names
#' it.  When no candidate places every vertex, the global fallback is used.
#' The Albers candidate is built only where \code{.albers_parallels_ok()}
#' holds for its standard parallels.
#'
#' @param x An sf or sfc object.
#' @return A list with \code{crs} (the chosen \code{sf::crs}) and
#'   \code{candidates}, a data.frame with one row per projection considered:
#'   \code{name}, \code{crs} (its definition as a string),
#'   \code{distance_error} (the measured worst-case relative distance error
#'   over sampled pairs, \code{NA} where it could not be measured) and
#'   \code{chosen}.  Where only one projection was in play (a zone kept on
#'   a local extent, the equal-area projection for a wrapped layer), that
#'   one is measured and reported alone; a layer circling a pole reports the
#'   polar projection and the global one it was measured against.
#'   \code{candidates} is \code{NULL} only where no local projection was
#'   chosen: non-geographic input, no finite centroid, or an extent that
#'   falls back to the global projection.
#' @keywords internal
#' @noRd
.pick_local_projected_crs <- function(x, purpose = c("distance", "area")) {
  purpose <- match.arg(purpose)
  if (!inherits(x, c("sf", "sfc"))) return(list(crs = sf::NA_crs_, candidates = NULL))
  crs <- sf::st_crs(x)
  if (!is.na(crs) && !.is_longlat(x)) return(list(crs = crs, candidates = NULL))
  x <- .typed_points(x)
  # Rows without a location (a coordinate that is not finite or lies beyond
  # .POOL_XY_MAX) take no part in the choice: the box, the longitudes of the
  # wrap test, the centre and the scores are read as with those rows empty.
  # Read, a longitude of 1e200 made a box "across the antimeridian" and a
  # lon_0 PROJ refuses, and a latitude of 1e200 moved the standard parallels
  # of every other row's projection.
  x <- .empty_unlocated(x)
  # The measured candidates travel back with the choice.  On the comparison
  # paths the warning quotes two of the figures and drops the rest; here
  # every candidate's error is kept, since the number that propagates into
  # ranges, block sizes, bandwidths and length-scales is worth having whether
  # or not it was large enough to change the choice.

  x_ll <- tryCatch({
    if (is.na(crs)) stop("No CRS set.")
    sf::st_transform(x, 4326)
  }, error = function(e) x)

  scored <- function(crs_obj, names, crs_list, err, best) {
    list(crs = crs_obj, candidates = data.frame(
      name = names,
      crs = vapply(crs_list, function(cc) cc$input %||% NA_character_, character(1)),
      distance_error = as.numeric(err),
      chosen = seq_along(names) == best,
      stringsAsFactors = FALSE))
  }

  # The global fallback: Web Mercator when distances are what matter (and
  # nothing local fits), Equal Earth when areas are -- Mercator's area
  # distortion is unbounded, while Equal Earth is equal-area by construction.
  global_crs <- function() {
    if (purpose == "area") {
      ee <- tryCatch(sf::st_crs("+proj=eqearth +datum=WGS84 +units=m +no_defs"),
                     error = function(e) sf::NA_crs_)
      if (!is.na(ee)) return(ee)
      return(sf::st_crs("+proj=moll +datum=WGS84 +units=m +no_defs"))
    }
    sf::st_crs(3857)
  }
  if (is.na(sf::st_crs(x_ll)) || !.is_longlat(x_ll))
    return(list(crs = global_crs(), candidates = NULL))
  # A row with a vertex at a latitude beyond 90 has no place on the Earth,
  # and no CRS places it: it takes no part in the choice either, the whole
  # row, as a row with a coordinate beyond 1e150.  Read, one station at
  # (-96, 95) among 39 over the conterminous United States moved the centre
  # and the Albers parallels (41.2 and 84.2 in place of 32.9 and 43.0), and
  # a swapped row at (40, -96) put the box 139 degrees from the zone's
  # central meridian.  Tested in degrees on the WGS84 copy; the layer
  # returned to the caller is not changed.
  x_ll <- .empty_unlocated(x_ll, which(.beyond_pole_features(sf::st_geometry(x_ll))))
  # No row has a location: nothing places a projection.  Read on, the centre
  # came out as NaN and the log line below quoted "lon = NaN, lat = NaN".
  # Empty parts are dropped first: sf::st_is_empty() calls a feature empty
  # when its first part is empty (.drop_empty_parts()).
  if (all(sf::st_is_empty(.drop_empty_parts(sf::st_geometry(x_ll))))) {
    .log_warn(paste0(
      ".pick_local_projected_crs(): no row has a location (each geometry is ",
      "empty, or has a coordinate that is not finite or lies beyond 1e150, ",
      "or a latitude beyond 90); falling back to %s."),
      if (purpose == "area") "Equal Earth" else "EPSG:3857")
    return(list(crs = global_crs(), candidates = NULL))
  }

  # On the sphere whatever sf_use_s2() says, and without failing on a polygon
  # s2 rejects: see .lonlat_centre().
  ctr <- .lonlat_centre(x_ll)
  if (!is.numeric(ctr) || length(ctr) < 2) return(list(crs = global_crs(), candidates = NULL))
  lon <- ctr[1]; lat <- ctr[2]

  # st_centroid() on empty or degenerate geometry can return NA/NaN, which
  # passes the is.numeric() check above.  A non-finite centroid cannot place
  # either a UTM zone or an equal-area projection, so fall back explicitly
  # rather than letting NA propagate into the comparisons below.
  if (!is.finite(lon) || !is.finite(lat)) {
    .log_warn(
      ".pick_local_projected_crs(): could not compute a finite centroid (lon = %s, lat = %s); falling back to %s.",
      format(lon), format(lat), if (purpose == "area") "Equal Earth" else "EPSG:3857"
    )
    return(list(crs = global_crs(), candidates = NULL))
  }

  # ---- Reject extents too wide for a single UTM zone ----
  # Transverse Mercator scale error grows with distance from the *central
  # meridian*: k = k0 * (1 + x^2 / (2 R^2)) where x ~ R * dlon * cos(lat).
  # Two consequences drive the logic below:
  #
  #   * Only the LONGITUDE offset matters.  Latitude span does not inflate the
  #     error -- cos(lat) shrinks x, so a tall narrow north-south extent is
  #     precisely what UTM is designed for (a 4-deg-wide, 60-deg-tall strip
  #     peaks at about +0.02%).  Switching such data to an equal-area
  #     projection would make it worse, not better: LAEA distorts distance by
  #     about -1.1% at 30 deg from its centre.
  #   * What matters is the offset from the CENTRAL MERIDIAN OF THE SELECTED
  #     ZONE, not the raw bbox span, because the centroid-derived zone is not
  #     generally centred on the data.
  #
  # Beyond about 5 deg from the central meridian (~0.3% error) an equal-area
  # projection centred on the data is the better choice.  Forcing CONUS into a
  # single zone puts the extent edge 31 deg off the meridian: about +7.5%.
  # That error is silent and it propagates -- estimate_sac_range() returns a
  # range in CRS units, make_folds(block_kfold) sizes blocks in CRS units, and
  # both the GWR bandwidth and the GP length-scale read projected coordinates.
  bb       <- sf::st_bbox(x_ll)
  lon_min  <- as.numeric(bb["xmin"]); lon_max <- as.numeric(bb["xmax"])
  span_lon <- lon_max - lon_min
  span_lat <- as.numeric(bb["ymax"] - bb["ymin"])

  # A bbox wider than a hemisphere is either global coverage or data merely
  # straddling the antimeridian.  The BOX cannot tell them apart -- but the
  # coordinates can: if the data wrap, the sorted longitudes contain one gap
  # far larger than any other (the empty stretch the box spans the wrong way
  # round), and the true extent is 360 minus that gap.  This matters because
  # EPSG:3857 is the one answer that is worse than doing nothing for wrapped
  # data: it SPLITS the layer, so two stations 41 km apart come out 40,068 km
  # apart and every distance downstream -- variogram range, block size, GWR
  # bandwidth, GP length-scale -- is destroyed.
  if (is.finite(span_lon) && span_lon > 180) {
    # Read feature by feature on a layer of mixed types or of collections,
    # which sf::st_coordinates() refuses: the refusal stopped
    # ensure_projected() on a box across 180 listed as a POLYGON beside a
    # MULTIPOLYGON.
    lons  <- .vertex_coords(sf::st_geometry(x_ll))[, 1L]
    lons  <- lons[is.finite(lons)]
    wrapped <- FALSE
    if (length(lons) > 1L) {
      # The gaps are read on the circle, so longitudes written from -180 to
      # 180 and from 0 to 360 give the same ones.
      lons    <- sort(unique(lons %% 360))
      gaps    <- c(diff(lons), lons[1L] + 360 - lons[length(lons)])
      max_gap <- max(gaps)
      # True span once the wrap is undone.  Treat it as wrapped only when
      # that span is comfortably smaller than a hemisphere, so genuinely
      # global coverage (many small gaps) still falls through.
      true_span <- 360 - max_gap
      wrapped   <- true_span <= 180
    }

    if (wrapped) {
      # The data start where the empty stretch ends, on its east side, and
      # run for the true span; the projection is centred half way along.  The
      # centre was the middle of the longitudes with 360 added to the
      # negative ones, which is right only when the box was cut at 180:
      # stations in Britain written from 352 to 360 and from 0 to 2 have no
      # negative longitude, so the projection was centred on 180, near their
      # antipode, and distances came out 0.8 to 1.3 times the true ones.
      # The CRS is centred with an explicit +lon_0, so transforming the
      # coordinates as given into it is correct: PROJ wraps longitudes
      # itself.
      lon_from <- lons[which.max(gaps) %% length(lons) + 1L]
      lon_ctr  <- ((lon_from + true_span / 2 + 180) %% 360) - 180
      over_180 <- (180 - lon_from) %% 360 <= true_span
      .log_warn(
        paste0(".pick_local_projected_crs(): the bounding box spans %.1f deg of ",
               "longitude, but the coordinates %s: the ",
               "true extent is %.1f deg. Using an equal-area projection centred ",
               "on lon_0=%.1f. (EPSG:3857 would have split the layer in two.)"),
        span_lon,
        if (over_180) "straddle the antimeridian" else
          "are written from 0 to 360 on both sides of longitude 0",
        true_span, lon_ctr
      )
      wrap_crs <- sf::st_crs(sprintf(
        "+proj=laea +lat_0=%f +lon_0=%f +datum=WGS84 +units=m +no_defs",
        lat, lon_ctr))
      return(scored(wrap_crs,
                    sprintf("Lambert azimuthal equal-area centred on (%.1f, %.1f)",
                            lon_ctr, lat),
                    list(wrap_crs), .crs_distance_error(x_ll, wrap_crs), 1L))
    }

    # No gap of 180 deg or more means the longitudes surround a pole.  With
    # every point on one side of the equator the layer circles THAT pole --
    # Antarctic stations, a pan-Arctic network -- and is not global coverage.
    # Web Mercator splits such a layer at +/-180 and stretches it towards the
    # pole: rings of Antarctic stations measured worst-case distance errors
    # of 15,000-20,000% in it (a 111 km pair came out 445 km, the South Pole
    # at y = -2.4e8 m), where a Lambert azimuthal centred on the pole gave
    # about 2%.  That projection is equal-area, so it serves purpose = "area"
    # too.  Its distortion grows away from the pole (about 40% for a belt
    # reaching the equator), so it is measured against the global fallback
    # and used only when it does better; data spanning both hemispheres never
    # get here and keep the global fallback as before.
    lat_min <- as.numeric(bb["ymin"]); lat_max <- as.numeric(bb["ymax"])
    if (is.finite(lat_min) && is.finite(lat_max) && (lat_min >= 0 || lat_max <= 0)) {
      north     <- lat_min >= 0
      polar_crs <- sf::st_crs(sprintf(
        "+proj=laea +lat_0=%d +lon_0=0 +datum=WGS84 +units=m +no_defs",
        if (north) 90L else -90L))
      glob      <- global_crs()
      glob_name <- if (purpose != "area") "Web Mercator (EPSG:3857)" else
        if (grepl("eqearth", glob$input, fixed = TRUE)) "Equal Earth" else "Mollweide"
      cands     <- list(
        list(name = sprintf("Lambert azimuthal equal-area centred on the %s Pole",
                            if (north) "North" else "South"),
             crs = polar_crs),
        list(name = glob_name, crs = glob))
      err <- vapply(cands, function(cd) .crs_distance_error(x_ll, cd$crs), numeric(1))
      if (is.finite(err[1L]) && (!is.finite(err[2L]) || err[1L] < err[2L])) {
        .log_warn(
          paste0(".pick_local_projected_crs(): longitude extent spans %.1f deg ",
                 "without straddling the antimeridian, and every point lies %s ",
                 "of the equator (latitude %.1f to %.1f): the layer circles the ",
                 "%s Pole. Using %s: measured worst-case distance error %.2f%% ",
                 "against %s for %s. Pass target_crs to ensure_projected() to ",
                 "override."),
          span_lon, if (north) "north" else "south", lat_min, lat_max,
          if (north) "North" else "South", cands[[1L]]$name, 100 * err[1L],
          if (is.finite(err[2L])) sprintf("%.2f%%", 100 * err[2L]) else "not measurable",
          cands[[2L]]$name)
        return(scored(polar_crs, vapply(cands, `[[`, character(1), "name"),
                      lapply(cands, `[[`, "crs"), err, 1L))
      }
    }

    .log_warn(
      paste0(".pick_local_projected_crs(): longitude extent spans %.1f deg and ",
             "the coordinates do not straddle the antimeridian, so this is ",
             "global coverage; no local projection fits it. Falling back to ",
             "%s. Pass target_crs to ensure_projected() to choose a ",
             "projection suited to your extent."),
      span_lon, if (purpose == "area") "Equal Earth (equal-area)" else "EPSG:3857"
    )
    return(list(crs = global_crs(), candidates = NULL))
  }

  # as.integer() is belt-and-braces: floor() already yields an integral double,
  # which sprintf("%d", ...) accepts, but making the type explicit removes the
  # dependency on that coercion in the log messages below.
  cand_zone <- as.integer(max(1, min(60, floor((lon + 180) / 6) + 1)))
  cand_cm   <- 6 * cand_zone - 183           # central meridian of that zone
  # The largest offset of the box from that meridian, on the circle.
  lon_off   <- .lon_offset_from(lon_min, lon_max, cand_cm)

  utm_epsg <- if (!is.na(lat) && lat < 0) 32700 + cand_zone else 32600 + cand_zone

  # A candidate is used only if it places every located vertex of the layer.
  # PROJ gives no coordinates for a point a UTM zone cannot place (about 90
  # degrees or more from its central meridian on the equator), and the
  # score left such points out: LINESTRING (0 0, 180 0) kept UTM zone 46,
  # scored without both of its ends, and ensure_projected() returned the
  # line empty, without a word.  The vertices are read once, and only where
  # candidates are compared.
  vtx <- NULL
  places <- function(cd) {
    if (is.null(vtx)) vtx <<- .located_vertices(x_ll)
    .places_vertices(vtx, sf::st_crs(x_ll), cd$crs)
  }
  # Named in the log line: the candidates that cannot place the layer.
  not_placed <- function(cands, placed, verb = "cannot")
    if (all(placed)) "" else
      sprintf(" %s %s place every location of the layer, so %s not used.",
              paste(vapply(cands[!placed], `[[`, character(1), "name"),
                    collapse = " and "),
              verb, if (sum(!placed) == 1L) "it is" else "they are")
  # No candidate places every vertex: the global fallback, as for global
  # coverage.
  none_placed <- function(cands) {
    .log_warn(
      paste0(".pick_local_projected_crs(): no candidate projection can place ",
             "every location of the layer (%s cannot). Falling back to %s. ",
             "Pass target_crs to ensure_projected() to choose a projection ",
             "suited to your extent."),
      paste(vapply(cands, `[[`, character(1), "name"), collapse = " and "),
      if (purpose == "area") "Equal Earth (equal-area)" else "EPSG:3857")
    list(crs = global_crs(), candidates = NULL)
  }

  if (purpose == "area") {
    # Areas are what matter, so the zone -- conformal, not equal-area -- is
    # not a candidate at any extent: a UTM zone's area scale runs from 0.9992
    # at the central meridian to about 1.002 at the zone edge, and far worse
    # beyond it.  Both equal-area candidates preserve area exactly; the one
    # kept is the one that distorts distances least, because everything else
    # in the package -- ranges, block sizes, bandwidths -- still reads
    # distances off the same coordinates.
    lat1 <- as.numeric(bb["ymin"]) + span_lat / 6
    lat2 <- as.numeric(bb["ymax"]) - span_lat / 6
    if (!is.finite(lat1) || !is.finite(lat2) || isTRUE(all.equal(lat1, lat2))) {
      lat1 <- lat - 5; lat2 <- lat + 5
    }
    cands <- list(list(
      name = sprintf("Lambert azimuthal equal-area centred on (%.1f, %.1f)", lon, lat),
      crs = sf::st_crs(sprintf(
        "+proj=laea +lat_0=%f +lon_0=%f +datum=WGS84 +units=m +no_defs", lat, lon))))
    if (.albers_parallels_ok(lat1, lat2)) {
      cands <- c(cands, list(list(
        name = sprintf("Albers equal-area (lat_1=%.1f, lat_2=%.1f, lon_0=%.1f)",
                       lat1, lat2, lon),
        crs = sf::st_crs(sprintf(
          paste0("+proj=aea +lat_1=%f +lat_2=%f +lat_0=%f +lon_0=%f ",
                 "+datum=WGS84 +units=m +no_defs"),
          lat1, lat2, lat, lon)))))
    }
    placed <- vapply(cands, places, logical(1))
    if (!any(placed)) return(none_placed(cands))
    err  <- vapply(seq_along(cands), function(i)
      if (placed[i]) .crs_distance_error(x_ll, cands[[i]]$crs) else NA_real_, numeric(1))
    best <- which.min(ifelse(is.finite(err), err, Inf))
    if (!length(best) || !is.finite(err[best])) best <- which(placed)[1L]
    .log_info(
      paste0(".pick_local_projected_crs(): purpose = \"area\": using %s ",
             "(equal-area; worst-case distance error %s over sampled pairs) ",
             "rather than UTM zone %d.%s"),
      cands[[best]]$name,
      if (is.finite(err[best])) sprintf("%.2f%%", 100 * err[best]) else "not measurable",
      cand_zone, not_placed(cands, placed)
    )
    return(scored(cands[[best]]$crs, vapply(cands, `[[`, character(1), "name"),
                  lapply(cands, `[[`, "crs"), err, best))
  }

  if (is.finite(lon_off) && lon_off > 5) {
    # Which projection is actually best is not something a rule of thumb gets
    # right.  The previous heuristic -- centroid latitude picks Albers or
    # LAEA, Albers' standard parallels come from the bbox -- could return a
    # projection an ORDER OF MAGNITUDE worse than the zone it was rejecting:
    # a trans-equatorial extent collapses the conic's cone constant (15.6%
    # distance error against UTM's 1.7%, and at lat_1 = -lat_2 exactly PROJ
    # refuses the string and every caller aborts with "invalid crs"), and a
    # very tall extent defeats any conic whatever its parallels.
    #
    # So measure it instead of guessing.  Project a deterministic sample of
    # the data's own points into each candidate, compare the planar pairwise
    # distances with the geodesic ones, and keep whichever candidate distorts
    # least.  That is exactly the quantity the choice exists to protect --
    # estimate_sac_range() returns a range in CRS units, make_folds() sizes
    # blocks in CRS units, and both the GWR bandwidth and the GP length-scale
    # read projected coordinates.
    lat1 <- as.numeric(bb["ymin"]) + span_lat / 6
    lat2 <- as.numeric(bb["ymax"]) - span_lat / 6
    if (!is.finite(lat1) || !is.finite(lat2) || isTRUE(all.equal(lat1, lat2))) {
      lat1 <- lat - 5; lat2 <- lat + 5
    }

    cands <- list(
      list(name = sprintf("UTM zone %d", cand_zone), crs = sf::st_crs(utm_epsg)),
      list(name = sprintf("Lambert azimuthal equal-area centred on (%.1f, %.1f)",
                          lon, lat),
           crs = sf::st_crs(sprintf(
             "+proj=laea +lat_0=%f +lon_0=%f +datum=WGS84 +units=m +no_defs",
             lat, lon)))
    )
    # A conic whose parallels straddle the equator is not merely poor, it is
    # degenerate: |lat_1 + lat_2| = 0 is rejected by PROJ outright.  Fallback
    # parallels that pass a pole (a centre within 5 degrees of it) are
    # rejected too.  Leave such a conic out of the comparison rather than
    # letting st_crs() raise.
    if (.albers_parallels_ok(lat1, lat2)) {
      cands <- c(cands, list(list(
        name = sprintf("Albers equal-area (lat_1=%.1f, lat_2=%.1f, lon_0=%.1f)",
                       lat1, lat2, lon),
        crs = sf::st_crs(sprintf(
          paste0("+proj=aea +lat_1=%f +lat_2=%f +lat_0=%f +lon_0=%f ",
                 "+datum=WGS84 +units=m +no_defs"),
          lat1, lat2, lat, lon)))))
    }

    # A candidate that cannot place every located vertex is scored NA and
    # not chosen; the zone is no longer kept by default when it is such a
    # candidate.
    placed <- vapply(cands, places, logical(1))
    if (!any(placed)) return(none_placed(cands))
    err <- vapply(seq_along(cands), function(i)
      if (placed[i]) .crs_distance_error(x_ll, cands[[i]]$crs) else NA_real_,
      numeric(1))
    best <- which.min(ifelse(is.finite(err), err, Inf))
    # Nothing measured: the zone when it places the layer, else the first
    # candidate that does.
    if (!length(best) || !is.finite(err[best])) best <- which(placed)[1L]

    if (identical(cands[[best]]$name, cands[[1L]]$name)) {
      # The figures are only quotable when the comparison actually ran; a
      # candidate that could not be scored comes back NA, and a message
      # reporting "NA% vs NA%" asserts a comparison that never happened.
      measured <- all(is.finite(err[placed]))
      .log_warn(
        paste0(".pick_local_projected_crs(): extent reaches %.1f deg from the ",
               "central meridian of UTM zone %d (%.1f deg of longitude in ",
               "total); the zone is kept%s.%s Pass target_crs to ",
               "ensure_projected() to override."),
        lon_off, cand_zone, span_lon,
        if (!any(placed[-1L]))
          " because no other candidate can place every location of the layer"
        else if (measured)
          sprintf(", because on this extent every equal-area candidate distorts distances more than it does (%.2f%% vs %.2f%% worst-case over sampled pairs)",
                  100 * min(err[-1L][placed[-1L]]), 100 * err[1L])
        else " because the candidate projections could not be scored on this layer",
        not_placed(cands, placed)
      )
      return(scored(sf::st_crs(utm_epsg), vapply(cands, `[[`, character(1), "name"),
                    lapply(cands, `[[`, "crs"), err, 1L))
    }

    .log_warn(
      paste0(".pick_local_projected_crs(): extent reaches %.1f deg from the ",
             "central meridian of UTM zone %d (%.1f deg of longitude in ",
             "total). Using %s instead: %s%s%s%s Pass target_crs to ",
             "ensure_projected() to override."),
      lon_off, cand_zone, span_lon, cands[[best]]$name,
      if (is.finite(err[best]))
        sprintf("measured worst-case distance error %.2f%%", 100 * err[best])
      else "its worst-case distance error could not be measured",
      if (placed[1L]) sprintf(" against the zone's %.2f%%", 100 * err[1L]) else "",
      if (is.finite(err[best]))
        paste0(", and that error propagates into variogram ranges, block sizes, ",
               "GWR bandwidth and GP length-scales.")
      else ".",
      not_placed(cands, placed)
    )
    return(scored(cands[[best]]$crs, vapply(cands, `[[`, character(1), "name"),
                  lapply(cands, `[[`, "crs"), err, best))
  }

  # Reuse the candidate zone computed above so the zone named in the messages
  # and the EPSG code returned here can never diverge.  The zone's own error
  # is measured here as well -- about 20 ms, bounded by the 40-point sample --
  # so the ordinary path reports the figure the comparison paths quote.
  zone <- sf::st_crs(utm_epsg)
  scored(zone, sprintf("UTM zone %d", cand_zone), list(zone),
         .crs_distance_error(x_ll, zone), 1L)
}


#' Worst-case relative distance error of a projection on a point layer
#'
#' Projects a deterministic sample of \code{x_ll} (lon/lat) into \code{crs} and
#' compares the planar pairwise distances with the geodesic ones, returning the
#' largest relative discrepancy.  Used by \code{.pick_local_projected_crs()} to
#' choose between candidate projections by measurement rather than by rule of
#' thumb.
#'
#' The sample is taken at even spacing along the points sorted by coordinate
#' (no RNG, and no dependence on the order of the rows), so the result is
#' reproducible; \code{max_n} keeps the pairwise work bounded.  Copies of one
#' location count once, and rows without a finite location are left out with
#' the empty ones, so the sample does not depend on how many rows list a
#' place.  A detailed outline, more than \code{4 * max_n} distinct vertices,
#' is thinned the same way first, along its distinct vertices sorted by
#' coordinate.
#'
#' @param x_ll An sf/sfc object in a geographic CRS.  Non-POINT geometry is
#'   reduced to representative points first, so the two distance vectors are
#'   the same length (\code{st_coordinates()} yields one row per vertex).
#'   With fewer than \code{max_n} distinct points the outline's vertices,
#'   densified along its edges, are added to those points, so that a single
#'   study-area polygon is measured across its extent rather than not at
#'   all, however many rows repeat it.  Each
#'   edge is filled from the same end whichever way its ring runs, and an
#'   added point within about 1e-9 degrees of a point listed before it is
#'   left out, so an edge two features share, or a vertex on another
#'   feature's edge, adds no pair of points a few bits apart.  A MULTIPOINT
#'   adds its member points and nothing between them.  The layer is read in
#'   x and y, and a layer of mixed types or of collections is read feature
#'   by feature (\code{.vertex_coords()}).
#' @param crs Candidate \code{sf::crs}.
#' @param max_n Maximum number of points to sample.  Default 40 (780 pairs).
#' @return Numeric worst-case \code{|d_planar / d_geodesic - 1|} over the
#'   sampled pairs 1 mm or more apart on the ellipsoid, or \code{NA} when it
#'   cannot be computed, no pair is that long, or \code{crs} cannot place a
#'   sampled point that has a location in degrees (which the caller treats
#'   as "unusable").
#' @keywords internal
#' @noRd
.crs_distance_error <- function(x_ll, crs, max_n = 40L) {
  tryCatch({
    # Empty parts are dropped before empty features: sf::st_is_empty() calls
    # a GEOMETRYCOLLECTION, MULTIPOLYGON or MULTILINESTRING empty when its
    # first part is empty, and a box listed after an empty line in one
    # GEOMETRYCOLLECTION was left out, so every candidate scored NA.  An
    # empty part inside a line feature also segfaults GEOS below (see
    # .drop_empty_parts()), and tryCatch() cannot catch a crash, so any
    # lon/lat line layer with a null part took ensure_projected() down.
    g <- .drop_empty_parts(sf::st_geometry(x_ll))
    g <- g[!sf::st_is_empty(g)]
    # Scored in x and y.  With Z or M kept, the ring key read Z and M, so the
    # edges of a POLYGON Z whose vertices differ in Z were not filled (a box
    # over the conterminous United States chose another CRS than its XY
    # copy); the interior point of a LINESTRING Z kept its Z beside XY
    # vertices, so sf::st_transform() stopped, and GEOS refuses M: every
    # candidate scored NA and the UTM zone was kept.
    if (any(.geom_dims(g) != "XY")) g <- sf::st_zm(g, drop = TRUE, what = "ZM")
    # Representative POINTS, not the geometries themselves.  st_coordinates()
    # returns one row per VERTEX, so for a polygon or line layer the projected
    # distance vector was a different length from the geodesic one: the
    # comparison recycled, R raised "longer object length is not a multiple of
    # shorter object length" at the caller, every candidate scored NA, and the
    # selection silently fell back to the UTM zone while the log line reported
    # "NA% vs NA%".  Every county-polygon layer took that path.
    if (!all(sf::st_geometry_type(g, by_geometry = TRUE) == "POINT")) {
      g_full <- g
      g <- suppressWarnings(sf::st_point_on_surface(g_full))
      # GEOS reads a feature that crosses +-180 the long way round, so its
      # interior point landed on the far side of the globe ((-0.5, -17) for a
      # box around Fiji) and the error reported for a projection accurate to
      # 0.02% on the box was 25%.  Such a feature spans more than 180 degrees
      # of raw longitude; take its spherical centroid instead.  When s2
      # refuses one of these features, the centroids are taken feature by
      # feature (.s2_centroids()): a feature s2 refuses for a repeated vertex
      # gets the centroid of the same ring, one with crossing edges that of
      # its rebuild, and only one s2 refuses after both keeps GEOS's point.
      # Taken in one call, one refusal kept GEOS's point for every wide
      # feature, and a box around Fiji with one vertex listed twice scored
      # 25% where the same box without the repeat scores 0.02%.
      bb_all <- sf::st_bbox(g_full)
      if (isTRUE(sf::st_is_longlat(g_full)) && all(is.finite(bb_all)) &&
          bb_all[["xmax"]] - bb_all[["xmin"]] > 180) {
        wide <- which(vapply(g_full, function(s) {
          b <- sf::st_bbox(s)
          isTRUE(b[["xmax"]] - b[["xmin"]] > 180)
        }, logical(1)))
        ctr <- if (length(wide))
          tryCatch(.with_s2(.s2_centroids(g_full[wide], split = TRUE)),
                   error = function(e) NULL)
        if (!is.null(ctr)) {
          took <- setdiff(seq_along(wide), ctr$refused)
          if (length(took)) g[wide[took]] <- ctr$points[took]
        }
      }
      # One point per distinct location.  A long-format layer lists one
      # polygon over many rows, and each row gave a copy of one point: from
      # 40 rows no outline was added and every pair had zero length, so every
      # candidate scored NA and the UTM zone was kept (a box over the
      # conterminous United States, 1.76% in the Lambert azimuthal CRS on one
      # row); below that the copies took places in the sample.
      g <- .distinct_located_points(g)
      # One point per feature is nothing to measure on a study-area outline:
      # a single polygon gave one point, every candidate scored NA, and the
      # selector kept the UTM zone at any extent -- a CONUS outline got zone
      # 15 (13.7% worst-case error) where its vertices score Albers at 2.4%,
      # and prep_model_data(boundary =) moved a whole analysis into it.  A
      # handful of features gives a handful of pairs, none near the edges
      # where a zone distorts most.  So below `max_n` points, add the
      # outline's own vertices, densified along each edge until there are
      # about `max_n` of them (a box has only its four corners).  Layers with
      # `max_n` distinct points or more are measured on those points.  A
      # layer of mixed types or of collections is read feature by feature
      # (.vertex_coords()): sf::st_coordinates() refuses it, and a box listed
      # as one GEOMETRYCOLLECTION scored NA for every candidate.  Exact
      # copies of a feature are read once: they add no
      # vertex, and each copy's ring was densified again, which cost 0.9 s
      # per candidate on 10,000 copies of a box.
      xy <- if (length(g) < max_n)
        tryCatch(.vertex_coords(g_full[!duplicated(unclass(g_full))]),
                 error = function(e) NULL)
      # Only about `max_n` of these points are measured (the evenly spaced
      # subsample below), so thin a detailed outline to a few times that
      # first, at even spacing along its distinct vertices sorted by
      # coordinate.  The rows of st_coordinates() run feature by feature in
      # the order of the layer, and thinned along them the vertices kept
      # changed with that order: five detailed outlines over the conterminous
      # United States got an Albers CRS in three of eight feature orders and
      # a Lambert azimuthal one in the other five.  A vertex listed twice (a
      # ring's closing vertex, a border two features share) counts once, so
      # a ring listed from another vertex is thinned the same.  unique() on
      # the whole vertex matrix, twice, and a ring key pasted for every
      # vertex made the score cost 2.8 s per candidate on a 300,000-vertex
      # outline (0.04 s before the outline was scored), and
      # ensure_projected() 14 s; one sort costs a few hundredths of a second
      # there.  A thinned outline is not densified: the rows kept are not
      # neighbours along a ring, so there is no edge between them to fill.
      # The outline is thinned when more than `4 * max_n` distinct vertices
      # remain.  Counted by row, 33 copies of a box listed 165 rows of 4
      # vertices, and the box was thinned to its corners and not filled.
      # `%in% TRUE` drops the comparisons that are NA, at non-finite
      # vertices, which the `ok` filter below would drop anyway.
      thinned <- FALSE
      if (!is.null(xy) && nrow(xy) > 0L) {
        o  <- order(xy[, 1L], xy[, 2L])
        s  <- xy[o, 1:2, drop = FALSE]
        o  <- o[c(TRUE, s[-1L, 1L] != s[-nrow(s), 1L] |
                        s[-1L, 2L] != s[-nrow(s), 2L]) %in% TRUE]
        thinned <- length(o) > 4L * max_n
        if (thinned)
          xy <- xy[sort(o[unique(round(seq(1, length(o), length.out = 4L * max_n)))]), ,
                   drop = FALSE]
      }
      if (!is.null(xy)) {
        # The ring key is read from the L columns alone, so that no other
        # coordinate can end an edge.
        lc   <- grepl("^L[0-9]+$", colnames(xy))
        ring <- if (any(lc))
          do.call(paste, as.data.frame(xy[, lc, drop = FALSE])) else rep("1", nrow(xy))
        xy <- xy[, 1:2, drop = FALSE]
        ok <- is.finite(xy[, 1L]) & is.finite(xy[, 2L])
        xy <- xy[ok, , drop = FALSE]; ring <- ring[ok]
        if (nrow(xy) > 0L) {
          # A MULTIPOINT has no edges: its member points are added as they
          # are, and nothing is filled between them.  st_coordinates() gives
          # the members of a feature one L1 value, which the ring key read as
          # a ring, and points were added on the segments between consecutive
          # members, at places the layer does not have, moving with the order
          # of the members: two MULTIPOINTs of five points scored 0.75% in
          # UTM zone 14 in one order and 0.78% in another.  The points of a
          # POINT or MULTIPOINT inside a layer of mixed types each get a ring
          # key of their own (.vertex_coords()).
          per_edge <- if (thinned || inherits(g_full, "sfc_MULTIPOINT")) 0L else
            max(0L, ceiling(max_n / max(1L, nrow(unique(xy)))) - 1L)
          if (per_edge > 0L && nrow(xy) > 1L) {
            same <- ring[-1L] == ring[-length(ring)]
            a <- xy[-nrow(xy), , drop = FALSE][same, , drop = FALSE]
            b <- xy[-1L, , drop = FALSE][same, , drop = FALSE]
            # Each edge is filled from the end with the smaller longitude (the
            # smaller latitude when the two are equal), whichever way its ring
            # runs.  An edge two features share is listed once by each, from
            # opposite ends.  Filled from each end in turn, some copies of an
            # added point differed in their last bits; unique() kept both,
            # and the pair, about 1e-9 m apart, set every candidate's score.
            # Two boxes of 12 by 15 degrees, one above the other, scored 76.9%
            # in UTM zone 13 and 86.8% in EPSG:5070, where their outline as
            # one box scores 0.5% and 10.9%, and ensure_projected() kept the
            # zone with "76.92% vs 76.92%".  Filled from the same end, the two
            # copies are the same point.
            sw <- a[, 1L] > b[, 1L] | (a[, 1L] == b[, 1L] & a[, 2L] > b[, 2L])
            ab <- a[sw, , drop = FALSE]
            a[sw, ] <- b[sw, ]
            b[sw, ] <- ab
            f <- rep(seq_len(per_edge) / (per_edge + 1), each = nrow(a))
            a <- a[rep(seq_len(nrow(a)), per_edge), , drop = FALSE]
            b <- b[rep(seq_len(nrow(b)), per_edge), , drop = FALSE]
            # Along the edge as it runs on the globe, the short way round.
            # Interpolated in raw degrees, the edge of an outline from 177 to
            # -178 was filled with points near longitude 0, and a box around
            # Fiji reported a 164% distance error for a projection accurate to
            # 0.02% on it.
            dl <- b[, 1L] - a[, 1L]
            dl <- ((dl + 180) %% 360) - 180
            lon <- ((a[, 1L] + f * dl + 180) %% 360) - 180
            lat <- a[, 2L] + f * (b[, 2L] - a[, 2L])
            # An added point can still fall on a point listed before it, with
            # other last bits: a vertex of another feature that lies on this
            # edge (a T-junction, or a corner touching the edge), or a point
            # added along an edge that overlaps this one in part.  Rounding
            # the added points alone moved them off such vertices.  An added
            # point is left out when it shares a cell of 1e-9 degrees (about
            # 0.1 mm) with an earlier point, the cells taken in each
            # coordinate from either of two grids half a cell apart.  Two
            # points less than half a cell apart in both coordinates share a
            # cell under one of the four pairings of the grids, so copies a
            # few bits apart are never kept either side of a cell's border;
            # points 1e-9 degrees or more apart in one coordinate are both
            # kept.  The vertices stay as they are: two that differ in their
            # last bits are left to the floor on a pair's length below.  The
            # added points go in
            # sorted by coordinate, so the copy kept does not depend on the
            # order of the features.
            add <- cbind(lon, lat)
            add <- add[order(add[, 1L], add[, 2L]), , drop = FALSE]
            p <- rbind(xy, add)
            near <- logical(nrow(p))
            for (kx in list(round(p[, 1L] * 1e9), floor(p[, 1L] * 1e9)))
              for (ky in list(round(p[, 2L] * 1e9), floor(p[, 2L] * 1e9)))
                near <- near | duplicated(paste(kx, ky))
            xy <- rbind(xy, add[!near[-seq_len(nrow(xy))], , drop = FALSE])
          }
          xy <- unique(xy)
          g <- c(sf::st_geometry(g), sf::st_geometry(sf::st_as_sf(
            data.frame(x = xy[, 1L], y = xy[, 2L]), coords = c("x", "y"),
            crs = sf::st_crs(g))))
        }
      }
    } else {
      # One point per distinct location, as for the points of other layers.
      # The sample of `max_n` was taken over rows: 39 stations with station
      # 1 listed 1,001 times (repeat visits) sampled 4 of the 39, and the
      # zone's error read 2.32% where the stations score 5.07%.  A row at a
      # coordinate that is not finite made .geod_distance() stop, and every
      # candidate scored NA.
      g <- .distinct_located_points(g)
    }
    n <- length(g)
    if (n < 2L) return(NA_real_)
    if (n > max_n) {
      # Evenly spaced along the points sorted by coordinate, not along the
      # rows as they come.  By row, the 40 points measured changed with the
      # order of the layer, the candidates' errors with them, and near a tie
      # the projection chosen: 400 points over the conterminous United States
      # got an Albers CRS in some row orders and a Lambert azimuthal one in
      # others, and everything measured in that CRS afterwards (a variogram
      # range, the blocks sized from it) moved with the order of the rows.
      cc  <- sf::st_coordinates(g)[, 1:2, drop = FALSE]
      ord <- order(cc[, 1L], cc[, 2L])
      g   <- g[ord[unique(round(seq(1, n, length.out = max_n)))]]
    }
    # Ellipsoidal geodesics, not sf's s2 sphere: the sphere is itself
    # 0.24-0.56% off WGS84, which is the size of the errors being ranked.
    ll  <- sf::st_coordinates(sf::st_transform(g, 4326))[, 1:2, drop = FALSE]
    ij  <- which(lower.tri(matrix(0, nrow(ll), nrow(ll))), arr.ind = TRUE)
    d_geo <- .geod_distance(ll[ij[, 2], 1], ll[ij[, 2], 2],
                            ll[ij[, 1], 1], ll[ij[, 1], 2])
    # A point placed in degrees that `crs` cannot place makes the score NA.
    # Its pairs were left out, so a UTM zone was scored on the points it
    # can place: on LINESTRING (0 0, 180 0) zone 46 scored without both
    # ends of the line, and was kept.
    # A point at a latitude beyond 90 has no place on the Earth, which no
    # CRS places, and its pairs are left out as before
    # (.located_vertices()).
    pp <- sf::st_coordinates(sf::st_transform(g, crs))[, 1:2, drop = FALSE]
    if (nrow(pp) != nrow(ll) ||
        any(is.finite(ll[, 1L]) & is.finite(ll[, 2L]) & abs(ll[, 2L]) <= 90 &
            !(is.finite(pp[, 1L]) & is.finite(pp[, 2L]))))
      return(NA_real_)
    d_prj <- as.numeric(stats::dist(pp))
    # Pairs under 1 mm are left out.  Two listings of one place that are not
    # the same double (a corner two features share, written -107.2 in one
    # and -110.6 + 3.4 in the other; a point listed twice a few bits apart;
    # (180, y) and (-180, y)) made a pair about 1e-9 m long whose planar
    # length is rounding noise, or 40,075 km in Web Mercator, and that one
    # ratio set the score of every candidate: two boxes side by side, their
    # shared corners typed that way, scored 13.7% in UTM zone 13, where
    # their outline as one box scores 0.26%.  Planar coordinates up to 2e7 m
    # from the origin carry rounding of a few 1e-9 m, a few parts in 1e6 of
    # 1 mm.  A layer with no pair 1 mm or longer scores NA, as a layer of
    # one location does.
    keep  <- is.finite(d_geo) & is.finite(d_prj) & d_geo >= 1e-3
    if (!any(keep)) return(NA_real_)
    max(abs(d_prj[keep] / d_geo[keep] - 1))
  }, error = function(e) NA_real_)
}


#' The vertices of a layer of any geometry class, with their ring keys
#'
#' \code{sf::st_coordinates()} for a layer of one geometry type.  A layer
#' that mixes types (class \code{sfc_GEOMETRY}) or holds collections
#' (\code{sfc_GEOMETRYCOLLECTION}), which \code{sf::st_coordinates()}
#' refuses, is read part by part: each collection is unpacked into its
#' members, and every part that is not a collection is a leaf, numbered in
#' the order of the layer.  The leaves are read one geometry type at a time
#' and put back in that order.  \code{L1} is the leaf, \code{L2} numbers the
#' points of a POINT or MULTIPOINT leaf (0 for other leaves), so that no two
#' of them share a ring key and nothing is filled between them, and
#' \code{L3} and \code{L4} are the leaf's own ring and part (0 where it has
#' none).  Empty parts and empty leaves are left out, and Z and M are
#' dropped from such a layer.
#'
#' @param g An sfc.
#' @return A numeric matrix with columns \code{X} and \code{Y} first, then
#'   the columns of \code{sf::st_coordinates()} or \code{L1} to \code{L4};
#'   one row per vertex.
#' @keywords internal
#' @noRd
.vertex_coords <- function(g) {
  if (!inherits(g, c("sfc_GEOMETRY", "sfc_GEOMETRYCOLLECTION")))
    return(sf::st_coordinates(g))
  if (any(.geom_dims(g) != "XY")) g <- sf::st_zm(g, drop = TRUE, what = "ZM")
  # Empty parts first: sf::st_is_empty() calls a MULTIPOLYGON or
  # MULTILINESTRING leaf empty when its first part is empty.
  g <- .drop_empty_parts(g)
  leaves_of <- function(s)
    if (inherits(s, "GEOMETRYCOLLECTION"))
      unlist(lapply(unclass(s), leaves_of), recursive = FALSE)
    else list(s)
  leaves <- unlist(lapply(unclass(g), leaves_of), recursive = FALSE)
  leaves <- leaves[!vapply(leaves, sf::st_is_empty, logical(1))]
  cols   <- c("X", "Y", "L1", "L2", "L3", "L4")
  if (!length(leaves)) return(matrix(numeric(0), 0L, length(cols), dimnames = list(NULL, cols)))
  ty   <- vapply(leaves, function(s) class(s)[2L], character(1))
  out  <- lapply(unique(ty), function(t) {
    idx <- which(ty == t)
    cc  <- sf::st_coordinates(sf::st_sfc(leaves[idx]))
    lc  <- which(grepl("^L[0-9]+$", colnames(cc)))
    # The last L column numbers the leaves of this type; those before it
    # are the leaf's own rings and parts.
    leaf <- if (length(lc)) idx[cc[, lc[length(lc)]]] else idx
    own  <- cbind(cc[, lc[-length(lc)], drop = FALSE], matrix(0, nrow(cc), 2L))[, 1:2, drop = FALSE]
    pt   <- if (t %in% c("POINT", "MULTIPOINT")) seq_len(nrow(cc)) else rep(0L, nrow(cc))
    cbind(cc[, 1L], cc[, 2L], leaf, pt, own)
  })
  out <- do.call(rbind, out)
  out <- out[order(out[, 3L]), , drop = FALSE]
  dimnames(out) <- list(NULL, cols)
  out
}


#' One point per distinct location, rows without a finite one left out
#'
#' Keyed on exact coordinates through a sort on x and then y, not
#' \code{unique()} on the coordinate matrix.  The rows kept keep their
#' order, and of the copies of one location the first is kept.  An object
#' whose coordinates are not one row per point is returned as it came.
#'
#' @param g An sfc of non-empty points.
#' @return \code{g} without copies and without rows at a coordinate that is
#'   not finite.
#' @keywords internal
#' @noRd
.distinct_located_points <- function(g) {
  cc <- tryCatch(sf::st_coordinates(g), error = function(e) NULL)
  if (is.null(cc) || nrow(cc) != length(g)) return(g)
  ok <- which(is.finite(cc[, 1L]) & is.finite(cc[, 2L]))
  if (!length(ok)) return(g[0L])
  o <- ok[order(cc[ok, 1L], cc[ok, 2L])]
  s <- cc[o, 1:2, drop = FALSE]
  keep <- o[c(TRUE, s[-1L, 1L] != s[-nrow(s), 1L] | s[-1L, 2L] != s[-nrow(s), 2L])]
  if (length(keep) == length(g)) g else g[sort(keep)]
}


#' The distinct located vertices of a layer in longitude and latitude
#'
#' Read with \code{.vertex_coords()}, so a layer of mixed types or of
#' collections is read feature by feature.  A vertex with a coordinate that
#' is not finite or lies beyond \code{.POOL_XY_MAX} is left out, and so is
#' one at a latitude beyond 90, which no CRS places; copies of one vertex
#' count once.  Left in, a swapped row at (40, -96) among 39 stations over
#' the conterminous United States failed every candidate, and the layer got
#' Web Mercator, which cannot place that row either.
#'
#' @param x An sf or sfc object in longitude and latitude.
#' @return A two-column matrix of x and y; \code{NULL} when the vertices
#'   cannot be read.
#' @keywords internal
#' @noRd
.located_vertices <- function(x) {
  xy <- tryCatch(.vertex_coords(sf::st_geometry(x)), error = function(e) NULL)
  if (is.null(xy)) return(NULL)
  xy <- xy[, 1:2, drop = FALSE]
  ok <- is.finite(xy[, 1L]) & is.finite(xy[, 2L]) &
    abs(xy[, 1L]) <= .POOL_XY_MAX & abs(xy[, 2L]) <= 90
  xy <- xy[ok, , drop = FALSE]
  if (nrow(xy) < 2L) return(unname(xy))
  o <- order(xy[, 1L], xy[, 2L])
  s <- xy[o, , drop = FALSE]
  unname(s[c(TRUE, s[-1L, 1L] != s[-nrow(s), 1L] | s[-1L, 2L] != s[-nrow(s), 2L]), ,
           drop = FALSE])
}


#' Which features have a vertex at a latitude beyond 90
#'
#' Such a vertex has no place on the Earth, and no CRS places it.  Read on
#' the second coordinate of each vertex, in degrees; a coordinate that is
#' not finite does not count here (\code{.unlocated_features()} reads it).
#' The features are read one by one only when some finite coordinate of the
#' layer lies beyond 90.  That test reads the coordinates themselves, not
#' \code{sf::st_bbox()}: sf keeps the box it stored on the column when a row
#' is replaced with \code{[[<-}, so a row edited to latitude 95 passed.
#'
#' @param g An sfc in longitude and latitude, in degrees.
#' @return A logical vector, one element per feature.
#' @keywords internal
#' @noRd
.beyond_pole_features <- function(g) {
  n   <- length(g)
  out <- logical(n)
  if (!n) return(out)
  v <- unlist(unclass(g), use.names = FALSE)
  if (!length(v) || !any(is.finite(v) & abs(v) > 90)) return(out)
  far <- function(y) any(is.finite(y) & abs(y) > 90)
  # A POINT is a vector, a LINESTRING or MULTIPOINT a matrix, and the other
  # types (collections included) lists of those.
  bad <- function(s) {
    if (is.list(s)) return(any(vapply(s, bad, logical(1))))
    if (is.matrix(s)) return(nrow(s) > 0L && far(s[, 2L]))
    length(s) >= 2L && far(s[2L])
  }
  vapply(unclass(g), bad, logical(1))
}

#' The rows of a lon/lat layer that only a latitude beyond 90 leaves without
#' a location
#'
#' The rows \code{.unlocated_features(lat = TRUE)} adds to those it marks
#' by default: rows of a layer in a geographic CRS with a vertex at a
#' latitude beyond 90 degrees and no coordinate that is not finite or lies
#' beyond 1e150.  Empty for a layer in any other CRS or none.
#'
#' @param x An sf or sfc object.
#' @return The positions of those rows, possibly none.
#' @keywords internal
#' @noRd
.beyond_pole_rows <- function(x) {
  g <- sf::st_geometry(x)
  if (!length(g) || !.is_longlat(g)) return(integer(0))
  which(.beyond_pole_features(g) & !.unlocated_features(g))
}

#' Warn that rows of a lon/lat layer have a latitude beyond 90
#'
#' @param rows The rows (\code{.beyond_pole_rows()}).
#' @param n The number of rows of the caller's layer.
#' @param caller,arg The function and its argument the warning names.
#' @param done What the call does with such rows, one clause for one row
#'   and one for several.
#' @return \code{NULL}, invisibly.  The warning, of class
#'   \code{"spatialkit_lat_beyond_90"}, carries \code{rows} and \code{n}.
#' @keywords internal
#' @noRd
.warn_beyond_pole <- function(rows, n, caller, arg, done) {
  if (!length(rows)) return(invisible(NULL))
  one <- length(rows) == 1L
  .warn_classed(
    "spatialkit_lat_beyond_90",
    paste0("%s(): %s of the %d of `%s` %s a vertex at a latitude beyond 90 ",
           "degrees, which is no place on the Earth, so %s. Coordinates in ",
           "metres stamped with a geographic CRS, or x and y swapped, are the ",
           "usual cause: check the CRS of `%s` (sf::st_crs()) and the order ",
           "of its coordinates."),
    caller, .rows_text(rows), n, arg, if (one) "has" else "have",
    if (one) done[[1L]] else done[[2L]], arg,
    data = list(rows = rows, n = n))
  invisible(NULL)
}


#' Whether a CRS places every one of a set of points
#'
#' The points are moved from \code{from} to \code{crs} with
#' \code{sf::st_transform()} as one MULTIPOINT.  GDAL returns a MULTIPOINT
#' with a member it cannot move as an empty geometry, and drops such a
#' vertex from a line or a ring; either way the count or a coordinate tells.
#'
#' @param xy A two-column matrix (\code{.located_vertices()}); \code{NULL}
#'   when the vertices could not be read, which places nothing that can be
#'   tested and gives \code{TRUE}.
#' @param from The CRS of \code{xy}.
#' @param crs The candidate CRS.
#' @return \code{TRUE} when every point comes back with finite coordinates.
#' @keywords internal
#' @noRd
.places_vertices <- function(xy, from, crs) {
  if (is.null(xy) || !nrow(xy)) return(TRUE)
  pp <- tryCatch(
    sf::st_coordinates(sf::st_transform(sf::st_sfc(sf::st_multipoint(xy), crs = from), crs)),
    error = function(e) NULL)
  !is.null(pp) && nrow(pp) == nrow(xy) && all(is.finite(pp[, 1:2]))
}


#' The rows of a layer that a move left without some of their location
#'
#' Compares a layer before a move between CRSs with the layer after it.  A
#' row that had a location (not empty, and no coordinate that is not finite
#' or lies beyond \code{.POOL_XY_MAX}; \code{.unlocated_features()}) and
#' comes back empty, with fewer vertices, or with an x or y that is no
#' longer finite was not placed by the move: \code{sf::st_transform()}
#' returns a point it cannot move as an empty point and drops such a vertex
#' from a line or a ring.
#'
#' @param before,after The layer before and after the move, row for row.
#' @return The positions of those rows, possibly none.
#' @keywords internal
#' @noRd
.rows_unplaced <- function(before, after) {
  gb  <- sf::st_geometry(before)
  ga  <- sf::st_geometry(after)
  if (length(gb) != length(ga) || !length(gb)) return(integer(0))
  had <- !sf::st_is_empty(.drop_empty_parts(gb)) & !.unlocated_features(gb)
  if (!any(had)) return(integer(0))
  gone <- sf::st_is_empty(.drop_empty_parts(ga)) & had
  lost <- function(b, a) length(a) != length(b) || any(is.finite(b) & !is.finite(a))
  # One pass over the whole layer when nothing is lost, which is nearly
  # always; row by row otherwise.
  if (!any(gone) && !lost(unlist(unclass(gb)[had]), unlist(unclass(ga)[had])))
    return(integer(0))
  # Row by row, the vertices and their x and y are compared: a layer that
  # mixes XY and XYZ is moved in the dimension of its first geometry, and
  # an XYZ point among XY points comes back placed, without its Z.  They
  # are read off the geometry list, which reads a collection as well
  # (sf::st_coordinates() does not).
  xy <- function(s) {
    if (is.matrix(s)) return(s[, 1:2, drop = FALSE])
    if (is.list(s)) {
      parts <- lapply(s, xy)
      return(if (length(parts)) do.call(rbind, parts) else matrix(numeric(0), 0L, 2L))
    }
    if (length(s) >= 2L) matrix(s[1:2], 1L) else matrix(numeric(0), 0L, 2L)
  }
  lost_xy <- function(b, a) {
    cb <- xy(b); ca <- xy(a)
    nrow(cb) != nrow(ca) || any(is.finite(cb) & !is.finite(ca))
  }
  rows <- which(had)
  rows[gone[rows] | vapply(rows, function(i) lost_xy(gb[[i]], ga[[i]]), logical(1))]
}


#' Warn that a move to another CRS left rows unplaced
#'
#' Every move of a caller's layer through \code{.transform_keep_unlocated()}
#' calls this with the layer before and after the move:
#' \code{ensure_projected()}, \code{harmonize_crs()},
#' \code{.transform_or_stamp()}, \code{.align_crs()}, \code{.cover_follow()},
#' the moves of \code{assign_features_to_polygons()} and the free cells of
#' \code{cell_values_at()}.  The warning names the function the caller
#' called, the argument it passed and the CRS the layer was in.
#'
#' @param before,after As for \code{.rows_unplaced()}.  \code{before} carries
#'   the CRS the layer was moved from.
#' @param caller,arg The function and the argument the warning names.
#' @param label The layer as the message names it; the argument in
#'   backticks by default.
#' @param remedy The sentence that ends the message: what the caller can
#'   change.
#' @param at,n When \code{before} holds some of the rows of the caller's
#'   layer: their positions in it, and how many rows it has.
#' @return \code{NULL}, invisibly.  The warning, of class
#'   \code{"spatialkit_rows_unplaced"}, carries \code{rows} and \code{n}.
#'   Inside a span opened by \code{.unplaced_in_words_of()} for \code{arg},
#'   it names the function and the argument of that span, and its rows.
#' @keywords internal
#' @noRd
.warn_rows_unplaced <- function(before, after, caller = "ensure_projected", arg = "x",
                                label = sprintf("`%s`", arg),
                                remedy = "Pass a target_crs that holds every location of the layer.",
                                at = NULL, n = NULL) {
  rows <- .rows_unplaced(before, after)
  if (!length(rows)) return(invisible(NULL))
  if (!is.null(at)) rows <- at[rows]
  n <- n %||% length(sf::st_geometry(before))
  outer <- .unplaced_words$span
  if (!is.null(outer) && !is.null(outer$args[[arg]])) {
    a <- outer$args[[arg]]
    caller <- outer$caller; label <- sprintf("`%s`", a$arg); remedy <- .UNPLACED_REMEDY
    if (!is.null(a$at)) rows <- a$at[rows]
    n <- a$n %||% n
  }
  .warn_classed("spatialkit_rows_unplaced",
                paste0("%s(): the move of %s to %s cannot place every vertex of %s ",
                       "of its %d, which %s a location in %s; ",
                       "%s back empty or without the vertices it cannot place. %s"),
                caller, label, .fold_crs_label(after), .rows_text(rows), n,
                if (length(rows) == 1L) "has" else "have",
                .crs_of_location(before),
                if (length(rows) == 1L) "it comes" else "they come",
                remedy,
                data = list(rows = rows, n = n))
  invisible(NULL)
}


#' The CRS a layer's locations are in, as a message names it
#'
#' @param x An sf or sfc object.
#' @return "longitude and latitude" for a geographic CRS; otherwise its EPSG
#'   code ("EPSG:3857"), else its name, else "its CRS"; "its coordinates"
#'   for a layer without a CRS.
#' @keywords internal
#' @noRd
.crs_of_location <- function(x) {
  cr <- sf::st_crs(x)
  if (is.na(cr)) return("its coordinates")
  if (isTRUE(sf::st_is_longlat(cr))) return("longitude and latitude")
  epsg <- cr$epsg
  if (length(epsg) == 1L && !is.na(epsg)) return(paste0("EPSG:", epsg))
  nm <- tryCatch(cr$Name, error = function(e) NULL)
  if (is.character(nm) && length(nm) == 1L && !is.na(nm) && nzchar(nm) &&
      !identical(nm, "unknown")) return(nm)
  "its CRS"
}


# A function that hands its layers to another exported function, which
# moves them, opens a span here so that the warning names the function the
# user called and the argument the layer came from, and its rows:
# cell_values_at() gives assign_features_to_polygons() the rows of
# `newdata` that have a location and the polygons of `values` that carry an
# ID.
.unplaced_words <- new.env(parent = emptyenv())

#' A layer without a CRS as harmonize_crs() read it before a move
#'
#' harmonize_crs() takes a layer without a CRS whose coordinates look like
#' longitude and latitude for EPSG:4326 and moves it; one that does not look
#' so is only given the other layer's CRS, and nothing is moved.  A caller
#' that compares the layer it passed with the one returned
#' (\code{.warn_rows_unplaced()}) compares the first as EPSG:4326, so the
#' warning names longitude and latitude, as harmonize_crs()'s does.
#'
#' @param before The layer passed to harmonize_crs().
#' @param after The layer it returned.
#' @return \code{before}, given EPSG:4326 when it has no CRS, \code{after}
#'   has one, and its coordinates look like longitude and latitude.
#' @keywords internal
#' @noRd
.as_harmonize_read <- function(before, after) {
  if (is.na(sf::st_crs(before)) && !is.na(sf::st_crs(after)) &&
      isTRUE(.looks_like_lonlat(before)$lonlat))
    sf::st_set_crs(before, 4326)
  else before
}


#' Open a span in which the movers' warning speaks for the calling function
#'
#' @param caller The function the user called.
#' @param args Named list, one entry per argument of the inner function to
#'   translate: \code{arg}, the caller's argument; \code{at}, the rows of it
#'   the inner layer holds, in order (\code{NULL} for all); \code{n}, its
#'   number of rows.
#' @return A function that closes the span.
#' @keywords internal
#' @noRd
.unplaced_in_words_of <- function(caller, args) {
  outer <- .unplaced_words$span
  .unplaced_words$span <- list(caller = caller, args = args)
  function() {
    .unplaced_words$span <- outer
    invisible(NULL)
  }
}


#' The sentence a mover's warning ends with where the caller names no CRS
#'
#' The layer goes to a CRS the call takes from its other inputs, so only
#' the rows can change.
#' @keywords internal
#' @noRd
.UNPLACED_REMEDY <- "Correct or drop those rows."


#' Rows named in a message
#'
#' @param r Row numbers.
#' @return "row 3", "rows 2, 5 and 7", or the first six and how many more.
#' @keywords internal
#' @noRd
.rows_text <- function(r) {
  k <- length(r)
  if (k == 1L) sprintf("row %d", r)
  else if (k <= 6L) sprintf("rows %s and %d", paste(r[-k], collapse = ", "), r[k])
  else sprintf("rows %s and %d more", paste(r[1:6], collapse = ", "), k - 6L)
}


#' Sort keys of polygons, read off their coordinates
#'
#' One row per polygon of \code{g}: the bounding box (\code{xmin},
#' \code{ymin}, \code{xmax}, \code{ymax}), then the means of the vertices'
#' x, y, x^2, y^2 and x * y.  The means are taken over each ring's vertices
#' without its closing vertex, so they do not depend on where a ring starts
#' or which way it runs, and they tell apart polygons that share a bounding
#' box: the two triangles of a split square, or a square and the diamond
#' inscribed in it.  Two polygons agree on all nine when they are copies of
#' one polygon, which measure the same, and otherwise only in constructed
#' cases, such as a polygon whose vertices average to the centre of its box
#' and the same polygon turned half a circle about that centre; such a pair
#' keeps its row order.  The coordinates are read off the geometry lists in
#' one pass per geometry type, about 2 microseconds a polygon.
#'
#' @param g An sfc of POLYGON and MULTIPOLYGON geometries, none empty.
#' @return A numeric matrix, \code{length(g)} rows and nine columns.
#' @keywords internal
#' @noRd
.polygon_sort_keys <- function(g) {
  nm    <- c("xmin", "ymin", "xmax", "ymax", "mx", "my", "mxx", "myy", "mxy")
  out   <- matrix(NA_real_, length(g), length(nm), dimnames = list(NULL, nm))
  types <- as.character(sf::st_geometry_type(g, by_geometry = TRUE))
  for (ty in unique(types)) {
    w <- which(types == ty)
    # The rings as one list of coordinate matrices, and the feature each
    # belongs to.  Read off the lists directly: sf::st_coordinates() alone
    # costs about 7 microseconds a polygon.
    gw    <- unclass(g)[w]
    polys <- if (ty == "MULTIPOLYGON") unlist(gw, recursive = FALSE) else gw
    feat  <- if (ty == "MULTIPOLYGON") rep(seq_along(w), lengths(gw)) else seq_along(w)
    rings <- unlist(polys, recursive = FALSE)
    f_r   <- rep(feat, lengths(polys))
    d     <- vapply(rings, dim, integer(2))
    from  <- cumsum(c(1L, d[1L, ] * d[2L, ]))[seq_len(ncol(d))]
    # A matrix unlists column by column: a ring's x, then its y.  The last
    # row of each ring is its closing vertex, a repeat of its first.
    nk <- pmax(d[1L, ] - 1L, 0L)
    v  <- unlist(rings, use.names = FALSE)
    x  <- v[sequence(nk, from = from)]
    y  <- v[sequence(nk, from = from + d[1L, ])]
    f  <- rep(f_r, nk)
    s  <- rowsum(cbind(x, y, x * x, y * y, x * y), f)
    k  <- as.integer(rownames(s))
    out[w[k], 5:9] <- s / tabulate(f, nbins = length(w))[k]
    # The box: each feature's first and last vertex in the order of x, then
    # of y.
    for (j in 1:2) {
      z  <- if (j == 1L) x else y
      o  <- order(f, z)
      fo <- f[o]
      lo <- !duplicated(fo); hi <- !duplicated(fo, fromLast = TRUE)
      out[w[fo[lo]], j]      <- z[o][lo]
      out[w[fo[hi]], j + 2L] <- z[o][hi]
    }
  }
  out
}


#' Worst-case relative area distortion of a projection over a layer
#'
#' The counterpart of \code{.crs_distance_error()} for the property a density
#' or a rate depends on.  Probe polygons are measured twice: their planar
#' area in \code{crs} and their geodesic area on the globe.  The probes are the
#' layer's own polygons when it has them, otherwise an \code{n x n} grid over
#' its bounding box.  Copies of a polygon are one probe: the probes are the
#' distinct polygons, the first copy of each kept, so a layer that lists a
#' polygon once per period, or one cell twice, gives the figure of its
#' distinct polygons.  Above \code{max_n} polygons, \code{max_n} are taken at
#' even spacing along the polygons sorted by \code{.polygon_sort_keys()} (the
#' bounding box in the layer's CRS, then the means of the vertices), and the
#' polygons with the smallest \code{xmin} and \code{ymin} and the largest
#' \code{xmax} and \code{ymax} are added, so the figure does not depend on the
#' order of the rows.  An equal-area projection makes the ratio of the two the
#' same for every probe (up to the
#' sphere-versus-ellipsoid factor of the s2 areas, which drifts slowly with
#' latitude and stays within a few tenths of a percent), so the figure
#' returned is the spread of that ratio: the largest relative departure from
#' its median.  A conformal projection such as a UTM zone gives a ratio that
#' varies as the square of its scale factor: 0.25 percent across a zone,
#' 14 percent when the conterminous United States is forced into one.
#'
#' @param x An sf/sfc object with a CRS.
#' @param crs The projection to score; default the CRS of \code{x}.
#' @param n Probe grid size when \code{x} has no polygons.
#' @param max_n Number of the layer's own polygons to measure at even spacing
#'   when it has more; up to three more are added at the extremes.
#' @param grid Logical; probe with the \code{n x n} grid over the bounding box
#'   even when \code{x} has polygons.  A single study-area polygon is one
#'   probe, and one ratio has no spread to measure.
#' @param one_by_grid Logical; a layer of one distinct polygon whose planar
#'   and geodesic areas are measured is measured on the \code{n x n} grid
#'   over its bounding box instead of giving \code{NA}.
#' @return Numeric worst-case \code{|ratio / median(ratio) - 1|}, or
#'   \code{NA} when it cannot be computed (no CRS, fewer than two probes
#'   with an area, a probe whose geodesic area is unavailable, a probe
#'   polygon \code{sf::st_is_valid()} rejects in a projected \code{crs}, a
#'   probe with a coordinate beyond \code{.LONLAT_MOVE_MAX} in a projected
#'   \code{crs}).  A probe
#'   with two vertices that fall on one point in degrees is measured there
#'   without the repeat; a probe s2 refuses even then makes the figure
#'   \code{NA}.  With \code{one_by_grid}, a layer of one distinct polygon
#'   that is measured gets the grid's figure.
#' @keywords internal
#' @noRd
.crs_area_error <- function(x, crs = NULL, n = 6L, max_n = 200L, grid = FALSE,
                            one_by_grid = FALSE) {
  tryCatch({
    if (is.null(crs)) crs <- sf::st_crs(x)
    if (is.na(crs) || is.na(sf::st_crs(x))) return(NA_real_)
    # In x and y: GEOS refuses the planar area of a polygon that carries M,
    # so a layer of such polygons measured NA.
    g <- .xy_if_mixed_or_m(sf::st_geometry(x))
    g <- g[!sf::st_is_empty(g)]
    if (!length(g)) return(NA_real_)
    types <- as.character(sf::st_geometry_type(g, by_geometry = TRUE))
    own   <- !isTRUE(grid) && all(types %in% c("POLYGON", "MULTIPOLYGON"))
    probe <- if (own) {
      # One probe per distinct polygon.  Counted by row, copies of a polygon
      # weighted the median by their number, took places in the sample above
      # `max_n`, and two copies of one polygon passed as two probes: three
      # 50 km squares of a UTM zone measured 0.93% once each and 1.04% with
      # the left one listed three times (a warning, and a refused density),
      # and one Web Mercator box listed twice measured 0 where alone it is
      # unmeasured.  Copies agree on every sort key, so only polygons whose
      # keys tie with a neighbour's are compared, exactly, and the first
      # copy of each is kept; polygons that tie on the keys without being
      # copies are both kept.  Below `max_n` polygons a failure to read the
      # keys leaves the layer as it is, as before the keys were read there.
      k <- if (length(g) > max_n) .polygon_sort_keys(g)
           else tryCatch(.polygon_sort_keys(g), error = function(e) NULL)
      tie <- FALSE
      if (!is.null(k)) {
        rk <- order(k[, 1L], k[, 2L], k[, 3L], k[, 4L], k[, 5L], k[, 6L], k[, 7L],
                    k[, 8L], k[, 9L])
        ks <- k[rk, , drop = FALSE]
        tie <- c(FALSE, rowSums(ks[-1L, , drop = FALSE] != ks[-nrow(ks), , drop = FALSE]) == 0) %in% TRUE
      }
      if (any(tie)) {
        cand <- which(tie | c(tie[-1L], FALSE))
        dup  <- logical(length(rk))
        dup[cand] <- duplicated(unclass(g)[rk[cand]])
        if (any(dup)) {
          keep <- sort(rk[!dup])
          g  <- g[keep]
          k  <- k[keep, , drop = FALSE]
          rk <- order(k[, 1L], k[, 2L], k[, 3L], k[, 4L], k[, 5L], k[, 6L], k[, 7L],
                      k[, 8L], k[, 9L])
        }
      }
      if (length(g) > max_n) {
        # Evenly spaced along the polygons sorted by their bounding boxes, not
        # along the rows: by row, which polygons were measured changed with
        # the order of the layer, and with it the figure and whether
        # summarize_by_cell(area = TRUE) refused the cells (300 cells of a
        # UTM zone, one of them 700 km east of its central meridian, were
        # refused in five of eight row orders).  The keys are read off the
        # coordinates and never fail, where st_point_on_surface() or
        # st_centroid() can fail on a polygon GEOS or s2 rejects, and a
        # failure here would make summarize_by_cell(area = TRUE) refuse the
        # cells as unmeasurable.  Polygons that share a bounding box are
        # ordered by the means of their vertices: on the box alone they kept
        # their row order, and 300 Delaunay triangles of gridded points, each
        # sharing its box with the other half of its square, were refused in
        # 2 of 21 row orders and given a density in the other 19.  The
        # polygons with the smallest xmin and ymin and the largest xmax and
        # ymax are always measured: even spacing along the sorted polygons
        # can pass over the one that reaches furthest in y, and under a conic
        # CRS 300 cells whose ratios spread by 7.5 percent, one of them far
        # north of the rest, got a density.  The keys cost about 2
        # microseconds a polygon; sf::st_bbox() on each polygon cost 8.
        ks <- k[rk, , drop = FALSE]
        at <- c(round(seq(1, length(g), length.out = max_n)),
                which.min(ks[, "xmin"]), which.min(ks[, "ymin"]),
                which.max(ks[, "xmax"]), which.max(ks[, "ymax"]))
        g[rk[sort(unique(at))]]
      } else g
    } else {
      bb <- sf::st_bbox(sf::st_transform(g, crs))
      sf::st_make_grid(sf::st_as_sfc(bb), n = c(n, n), what = "polygons")
    }
    probe  <- sf::st_transform(probe, crs)
    # A polygon GEOS calls invalid in a projected CRS has a planar area that
    # is not the area it encloses (a hole outside its shell is subtracted,
    # the lobes of a bowtie cancel), while s2 may measure it in degrees: the
    # ratio then measures the polygon, not the CRS.  Three 10 km squares of
    # UTM zone 15 beside a square with a hole outside its shell measured 40
    # percent, and ensure_projected(purpose = "area") logged it.  Such a
    # layer is left unmeasured here; ensure_projected() then measures the
    # grid over the extent, and summarize_by_cell(area = TRUE) refuses the
    # invalid cells before it gets here.
    if (own && !isTRUE(sf::st_is_longlat(crs)) &&
        !all(sf::st_is_valid(probe) %in% TRUE)) return(NA_real_)
    # A probe of a projected CRS with a coordinate beyond .LONLAT_MOVE_MAX is
    # not on the Earth and has no geodesic area, so the figure is NA, as for
    # a probe s2 refuses below.  Moved to EPSG:4326 from Web Mercator at
    # x = 1e20, it never came back from PROJ.
    if (!isTRUE(sf::st_is_longlat(crs)) && any(.beyond_lonlat_move(probe)))
      return(NA_real_)
    # Densify before going to lon/lat: s2 reads each edge as a great circle,
    # and over a continental probe that is not the straight edge the planar
    # area was measured on -- an Equal Earth grid over a near-global extent
    # measured 10% "distortion".  A projected CRS only; densifying lon/lat
    # needs lwgeom.
    if (!isTRUE(sf::st_is_longlat(crs))) {
      pb  <- sf::st_bbox(probe)
      ext <- max(as.numeric(pb["xmax"] - pb["xmin"]), as.numeric(pb["ymax"] - pb["ymin"]))
      if (is.finite(ext) && ext > 0) probe <- sf::st_segmentize(probe, dfMaxLength = ext / 100)
    }
    planar <- as.numeric(sf::st_area(probe))
    # Geodesic areas on the sphere whatever sf_use_s2() says: with it off, sf
    # asks lwgeom for them, which is not a dependency, the error became NA
    # here, and summarize_by_cell(area = TRUE) then refused every grid while
    # ensure_projected(purpose = "area") skipped its distortion check.
    # When the one call fails, each probe is measured on its own, and a probe
    # s2 refuses is measured again without the vertices that repeat the one
    # before them in degrees.  Two corners a fraction of a nanometre apart in
    # the layer's CRS can fall on one point in degrees, and s2 refuses the
    # ring ("duplicate vertex"); an exact repeated vertex, which GEOS
    # accepts, does the same.  4 of 133 k-means cells kept in EPSG:32615 for
    # rows in degrees did, the one call made the figure NA, and
    # summarize_by_cell(area = TRUE) refused cells that are valid in their
    # own CRS.  Dropping a repeat leaves the ring's points in degrees as
    # they were, so no area moves.  st_make_valid() is not used: it snaps
    # the vertices to 1e-7 degrees, which moves an area by up to about the
    # perimeter times a centimetre, and on cells a few metres across moves
    # the ratio by more than the tolerance.
    p_ll <- sf::st_transform(probe, 4326)
    geod <- .with_s2(tryCatch(as.numeric(sf::st_area(p_ll)), error = function(e)
      vapply(seq_along(p_ll), function(i)
        tryCatch(as.numeric(sf::st_area(p_ll[i])), error = function(e)
          tryCatch(as.numeric(sf::st_area(.drop_repeated_vertices(p_ll[i]))),
                   error = function(e) NA_real_)),
        numeric(1))))
    # A probe s2 refuses even then (crossing edges, a spike) leaves the
    # figure unmeasured.  Leaving it out let the probes that carry the
    # distortion drop out of the spread: 20 Web Mercator cells from 30N to
    # 67N, 18 of them with a repeated vertex, measured 7e-15 over the two
    # left, where all twenty give 1.87.
    if (anyNA(geod)) return(NA_real_)
    ratio  <- planar / geod
    ok <- is.finite(ratio) & is.finite(geod) & geod > 0
    if (sum(ok) < 2L) {
      # One polygon is one ratio, with no spread to measure.  With
      # one_by_grid, a layer of one distinct polygon whose areas are both
      # measured is measured on the grid over its bounding box, as a layer
      # without polygons is; a polygon s2 refuses stays unmeasured above.
      if (isTRUE(one_by_grid) && own && length(g) == 1L && sum(ok) == 1L)
        return(.crs_area_error(x, crs = crs, n = n, max_n = max_n, grid = TRUE))
      return(NA_real_)
    }
    max(abs(ratio[ok] / stats::median(ratio[ok]) - 1))
  }, error = function(e) NA_real_)
}

#' A polygon without the vertices that repeat the one before them
#'
#' Each ring keeps its first vertex and every vertex whose x or y differs from
#' the one before it, so the ring's points and the area it encloses are as
#' they were, and the ring stays closed.  Other coordinates (z, m) are kept
#' and not compared.  In a GEOMETRYCOLLECTION the rings of each polygon
#' member are treated so, and the other members are kept as they were.  Used
#' by \code{.crs_area_error()} on a probe s2 refuses in degrees, and by
#' \code{.s2_mend()}.
#'
#' With \code{tol} above 0 a vertex is also dropped when neither its x nor
#' its y differs by more than \code{tol} from the last vertex kept, and a
#' vertex that close to the ring's last vertex is dropped before it; the
#' last vertex is kept, so the ring stays closed.  No vertex moves, and the
#' area changes by less than the ring's length times \code{tol}.  A ring
#' that would keep fewer than four vertices is kept as it was.  Used by
#' create_grid_polygons() on clipped cells s2 refuses in degrees.
#'
#' @param g An sfc of one POLYGON, MULTIPOLYGON or GEOMETRYCOLLECTION.
#' @param tol How far apart, in the units of the coordinates, two vertices
#'   are read as one; 0 for exact repeats only.
#' @return The same sfc with each ring's repeats dropped.
#' @keywords internal
#' @noRd
.drop_repeated_vertices <- function(g, tol = 0) {
  ring <- function(r) {
    if (nrow(r) < 2L) return(r)
    if (!(tol > 0)) {
      moved <- r[-1L, 1L] != r[-nrow(r), 1L] | r[-1L, 2L] != r[-nrow(r), 2L]
      return(r[c(TRUE, moved), , drop = FALSE])
    }
    n <- nrow(r)
    apart <- function(i, j) max(abs(r[i, 1:2] - r[j, 1:2])) > tol
    keep <- 1L
    for (k in seq_len(max(0L, n - 2L)) + 1L)
      if (apart(k, keep[length(keep)])) keep <- c(keep, k)
    while (length(keep) > 1L && !apart(keep[length(keep)], n))
      keep <- keep[-length(keep)]
    if (length(keep) + 1L < 4L) return(r)
    r[c(keep, n), , drop = FALSE]
  }
  one <- function(geom) {
    cls <- class(geom)
    out <- if (inherits(geom, "GEOMETRYCOLLECTION")) lapply(unclass(geom), one)
    else if (inherits(geom, "MULTIPOLYGON"))
      lapply(unclass(geom), function(p) lapply(p, ring))
    else if (inherits(geom, "POLYGON")) lapply(unclass(geom), ring)
    else return(geom)
    class(out) <- cls
    out
  }
  sf::st_sfc(one(g[[1L]]), crs = sf::st_crs(g))
}

#' Features of a lon/lat layer that s2 refuses, repaired one by one
#'
#' The features s2 refuses (\code{.s2_refused()}) are tried again, each on
#' its own: first without the vertices that repeat the one before them
#' (\code{.drop_repeated_vertices()}, also for the polygons inside a
#' collection), which leaves the ring's points in degrees as they were, and
#' then, with \code{split}, rebuilt with crossing
#' edges split (\code{.split_crossing_edges()}).  Every feature s2 accepts is
#' returned as it was.  Run with s2 on (\code{.with_s2()}): the rebuild is
#' s2's.
#'
#' @param g An sfc in a geographic CRS.
#' @param split Logical; try the rebuild with crossing edges split for a
#'   feature s2 still refuses without its repeated vertices.
#' @return A list: \code{g}, the layer with each feature repaired that a
#'   retry made s2 accept; \code{refused}, the positions s2 refuses after
#'   every retry (left as they were); \code{mended}, the positions repaired.
#' @keywords internal
#' @noRd
.s2_mend <- function(g, split = TRUE) {
  bad <- .s2_refused(g)
  refused <- integer(0)
  for (i in bad) {
    polygonal <- inherits(g[[i]], c("POLYGON", "MULTIPOLYGON", "GEOMETRYCOLLECTION"))
    if (polygonal) {
      d <- tryCatch(.drop_repeated_vertices(g[i]), error = function(e) NULL)
      if (!is.null(d) && !length(.s2_refused(d))) {
        g[i] <- d
        next
      }
    }
    if (isTRUE(split)) {
      f <- .split_crossing_edges(g[i])
      if (!is.null(f)) {
        g[i] <- f
        next
      }
    }
    refused <- c(refused, i)
  }
  list(g = g, refused = refused, mended = setdiff(bad, refused))
}

#' Spherical centroids of a lon/lat layer, feature by feature where s2
#' refuses one
#'
#' \code{sf::st_centroid()} of the whole layer, under the engine sf uses in
#' the session.  When that stops because s2 refuses a feature, the features
#' are repaired one by one (\code{.s2_mend()}) and the centroids taken again:
#' a feature s2 accepts as it is keeps the centroid it has, a feature s2
#' refuses only for a repeated vertex gets the centroid of the same ring, and
#' with \code{split} a feature with crossing edges gets the centroid of its
#' rebuild.  A feature s2 refuses after every retry gets an empty point and
#' its position in \code{refused}; one refusal no longer takes the centroids
#' of the other features with it.
#'
#' @param g An sfc.
#' @param split As for \code{.s2_mend()}.
#' @return A list: \code{points}, an sfc of points row for row with \code{g};
#'   \code{refused}, the positions s2 refuses after every retry; \code{error},
#'   s2's error for the features still refused (for the whole layer when
#'   none is), or \code{NULL}.  An error that is not s2's refusal of a
#'   feature of \code{g} is raised as it came.
#' @keywords internal
#' @noRd
.s2_centroids <- function(g, split = TRUE) {
  pts <- tryCatch(suppressWarnings(sf::st_centroid(g)), error = function(e) e)
  if (!inherits(pts, "error"))
    return(list(points = pts, refused = integer(0), error = NULL))
  if (!isTRUE(sf::st_is_longlat(g)) || !isTRUE(sf::sf_use_s2()) ||
      !.is_s2_ring_error(pts))
    stop(pts)
  m <- .s2_mend(g, split)
  if (!length(m$mended) && !length(m$refused)) stop(pts)
  keep <- setdiff(seq_along(g), m$refused)
  out  <- rep(list(sf::st_point()), length(g))
  if (length(keep))
    out[keep] <- as.list(suppressWarnings(sf::st_centroid(m$g[keep])))
  # The error quoted is that of the features still refused: s2's error for
  # the whole layer named the first feature it refused, which may be one a
  # retry mended (a repeated vertex beside a bowtie).
  err <- pts
  if (length(m$refused)) {
    e2 <- tryCatch(suppressWarnings(sf::st_centroid(m$g[m$refused])),
                   error = function(e) e)
    if (inherits(e2, "error")) err <- e2
  }
  list(points = sf::st_sfc(out, crs = sf::st_crs(g)), refused = m$refused,
       error = err)
}

#' The features whose planar centroid lies outside their bounding box
#'
#' GEOS weights each part of a ring by its signed area.  Where a ring's
#' edges cross (a bowtie), or a hole lies outside its shell, parts of the
#' feature count with opposite signs, and the point \code{sf::st_centroid()}
#' gives is not a centroid of the feature: a bowtie 10 km across in a
#' projected CRS, one corner 1 m off symmetric, got a point over 33,000 km
#' away.
#' The centroid of a feature lies in its bounding box, so a point outside
#' the box of a feature GEOS reports invalid is such a point.  Only the
#' centroids GEOS takes are read (a projected CRS, no CRS, or degrees with
#' s2 off): a spherical centroid can lie outside the box of its vertices in
#' degrees.
#'
#' @param g An sfc.
#' @param pts The centroids \code{sf::st_centroid()} gave, row for row with
#'   \code{g}.
#' @return A list: \code{at}, the positions in \code{g} of the features
#'   whose point lies outside their box, and \code{reasons}, GEOS's reason
#'   for each (\code{sf::st_is_valid(reason = TRUE)}).
#' @keywords internal
#' @noRd
.centroids_off_box <- function(g, pts) {
  none <- list(at = integer(0), reasons = character(0))
  if (!length(g) || (isTRUE(sf::st_is_longlat(g)) && isTRUE(sf::sf_use_s2())))
    return(none)
  ok <- tryCatch(suppressWarnings(sf::st_is_valid(g)), error = function(e) NULL)
  if (length(ok) != length(g)) return(none)
  bad <- which(!(ok %in% TRUE))
  if (!length(bad)) return(none)
  xy <- suppressWarnings(sf::st_coordinates(pts[bad]))
  if (nrow(xy) != length(bad)) {
    # An empty point has no coordinates; read the rows one by one.
    xy <- t(vapply(bad, function(i) {
      p <- unclass(pts[[i]])
      if (length(p) >= 2L) as.numeric(p[1:2]) else c(NA_real_, NA_real_)
    }, numeric(2)))
  }
  off <- vapply(seq_along(bad), function(j) {
    x <- xy[j, 1L]; y <- xy[j, 2L]
    if (!is.finite(x) || !is.finite(y)) return(FALSE)
    b <- as.numeric(sf::st_bbox(g[[bad[j]]]))
    if (!all(is.finite(b))) return(FALSE)
    tol <- 1e-9 * max(b[3L] - b[1L], b[4L] - b[2L])
    x < b[1L] - tol || x > b[3L] + tol || y < b[2L] - tol || y > b[4L] + tol
  }, logical(1))
  at <- bad[off]
  if (!length(at)) return(none)
  why <- tryCatch(suppressWarnings(sf::st_is_valid(g[at], reason = TRUE)),
                  error = function(e) NULL)
  if (length(why) != length(at)) why <- rep("invalid geometry", length(at))
  why[is.na(why)] <- "invalid geometry"
  list(at = at, reasons = unname(why))
}

#' Refuse the centroids GEOS puts outside their features
#'
#' Raises the error of class \code{"spatialkit_features_degenerate"} for
#' the features \code{.centroids_off_box()} found, with \code{site =
#' "geos_centroid"}, so a caller that raises it again in its own words
#' (\code{.pointize_refused()}) can tell it from s2's refusal.
#'
#' @param rows The rows of \code{arg}.
#' @param reasons GEOS's reason for each.
#' @param n The number of rows of \code{arg}.
#' @param caller The function the error names.
#' @param arg The argument the error names, with its backquotes.
#' @param remedy The closing sentence.
#' @return Does not return.  The condition carries \code{rows}, \code{n},
#'   \code{reasons}, \code{parent} (\code{NULL}) and \code{site}.
#' @keywords internal
#' @noRd
.raise_centroids_off <- function(rows, reasons, n, caller, arg, remedy) {
  k <- length(rows)
  shown <- seq_len(min(k, 6L))
  named <- paste0(paste(sprintf("row %d: \"%s\"", rows[shown], reasons[shown]),
                        collapse = "; "),
                  if (k > 6L) sprintf("; and %d more", k - 6L) else "")
  msg <- sprintf(paste0(
    "%s(): the %s GEOS takes of %d of the %d features of %s %s outside %s ",
    "bounding box (%s). GEOS weights each part of a ring by its signed area, so where ",
    "the edges of a ring cross, or a hole lies outside its shell, parts of the ",
    "feature count with opposite signs and the point is not a centroid of it. %s"),
    caller, if (k == 1L) "centroid" else "centroids", k, n, arg,
    if (k == 1L) "lies" else "lie", if (k == 1L) "the feature's" else "each feature's",
    named, remedy)
  stop(errorCondition(msg, class = "spatialkit_features_degenerate", call = NULL,
                      rows = rows, n = n, reasons = reasons, parent = NULL,
                      repaired = FALSE, s2_forced = FALSE, site = "geos_centroid"))
}

#' Refuse the lines the temporary projection cannot place
#'
#' Raises the error of class \code{"spatialkit_features_degenerate"} for
#' the rows of \code{arg} whose line the temporary projection of
#' \code{coerce_to_points()} returned empty, without some of its vertices,
#' or with a coordinate that is not finite.  \code{sf::st_line_sample()}
#' segfaults on an empty line, and a crash cannot be caught, so such a line
#' is never sampled.  \code{site = "projection"} lets a caller that raises
#' it again in its own words (\code{.pointize_refused()}) tell it from the
#' other refusals.
#'
#' @param rows The rows of \code{arg}.
#' @param n The number of rows of \code{arg}.
#' @param caller The function the error names.
#' @param arg The argument the error names, with its backquotes.
#' @param crs_label The CRS of the temporary projection, as
#'   \code{.fold_crs_label()} gives it.
#' @param remedy The closing sentence.
#' @return Does not return.  The condition carries \code{rows}, \code{n},
#'   \code{reasons}, \code{parent} (\code{NULL}), \code{site} and
#'   \code{crs} (\code{crs_label}).
#' @keywords internal
#' @noRd
.raise_unplaced_lines <- function(rows, n, caller, arg, crs_label, remedy) {
  k <- length(rows)
  msg <- sprintf(paste0(
    "%s(): the temporary projection to %s, which takes the midpoints of lines, ",
    "cannot place every vertex of %s of the %d features of %s: %s back empty or ",
    "without the vertices it cannot place, so no midpoint is taken. %s"),
    caller, crs_label, .rows_text(rows), n, arg,
    if (k == 1L) "it comes" else "they come", remedy)
  stop(errorCondition(msg, class = "spatialkit_features_degenerate", call = NULL,
                      rows = rows, n = n,
                      reasons = rep(sprintf("not placed in %s", crs_label), k),
                      parent = NULL, repaired = FALSE, s2_forced = FALSE,
                      site = "projection", crs = crs_label))
}

#' The vertices of a layer with each ring's closing vertex counted once
#'
#' Read feature by feature off the geometry lists, for a layer of any type,
#' mixed types and collections included.  A ring, or a line, whose last
#' vertex repeats its first gives that vertex once, so a mean of the
#' vertices does not depend on where a ring starts.  Coordinates beyond x
#' and y are not read; rows that are not finite are left out.
#'
#' @param g An sfc.
#' @return A two-column matrix of x and y.
#' @keywords internal
#' @noRd
.open_ring_xy <- function(g) {
  none <- matrix(numeric(0), 0L, 2L)
  stack <- function(l) do.call(rbind, c(list(none), l))
  xy2 <- function(m) {
    m <- unclass(m)
    if (!is.matrix(m) || ncol(m) < 2L) return(none)
    m <- m[, 1:2, drop = FALSE]
    dimnames(m) <- NULL
    m
  }
  open <- function(m) {
    m <- xy2(m)
    k <- nrow(m)
    if (k >= 2L && isTRUE(m[1L, 1L] == m[k, 1L] && m[1L, 2L] == m[k, 2L]))
      m[-k, , drop = FALSE] else m
  }
  leaf <- function(s) {
    if (inherits(s, "GEOMETRYCOLLECTION")) return(stack(lapply(unclass(s), leaf)))
    if (inherits(s, "MULTIPOLYGON"))
      return(stack(lapply(unclass(s), function(p) stack(lapply(p, open)))))
    if (inherits(s, c("POLYGON", "MULTILINESTRING"))) return(stack(lapply(unclass(s), open)))
    if (inherits(s, "LINESTRING")) return(open(s))
    if (inherits(s, "MULTIPOINT")) return(xy2(s))
    v <- as.numeric(unclass(s))
    if (length(v) >= 2L) matrix(v[1:2], 1L) else none
  }
  xy <- stack(lapply(g, leaf))
  xy[is.finite(xy[, 1L]) & is.finite(xy[, 2L]), , drop = FALSE]
}

#' The area-distortion tolerance below which a CRS is taken as equal-area
#'
#' One percent.  Measured with .crs_area_error(): a UTM zone edge to edge
#' 0.25%, a 2.5-degree extent inside one 0.04%, an equal-area projection a
#' few tenths of a percent (the s2 sphere against the WGS84 ellipsoid), the
#' conterminous US in one zone 13.9%, Web Mercator over 2.5 degrees of
#' latitude at 48N 4.1%.  The tolerance sits in the gap.
#' @keywords internal
#' @noRd
.area_error_tol <- 0.01

# -----------------------------------------------------------------------------
# Projection Enforcement
# -----------------------------------------------------------------------------

#' Return sampled points to the coordinate space of the input
#'
#' The line-midpoint branches project temporarily so that "halfway along the
#' line" is measured in a length unit, then bring the midpoints back.  When
#' the input had NO CRS and \code{ensure_projected()} interpreted it as
#' lon/lat, "back" is EPSG:4326 (the space the input's numbers were in), with
#' the CRS then stripped again so the output matches the input.
#' \code{sf::st_transform(x, NA_crs_)} is an error ("crs not found"), which
#' is what every CRS-less LINESTRING layer inside the lon/lat envelope used
#' to die with.
#'
#' @param pts sfc of points in the projected CRS.
#' @param proj_obj The object \code{ensure_projected()} returned (carries
#'   \code{attr(, "crs_assumed")} when an assumption was made).
#' @param crs The input's \code{sf::st_crs()}, possibly \code{NA}.
#' @return \code{pts} in the input's coordinate space.
#' @keywords internal
#' @noRd
.back_to_input_crs <- function(pts, proj_obj, crs) {
  pcrs <- sf::st_crs(proj_obj)
  if (identical(pcrs, crs)) return(pts)
  if (is.na(crs)) {
    assumed <- attr(proj_obj, "crs_assumed")
    if (!is.null(assumed) && !is.na(pcrs))
      pts <- sf::st_transform(pts, sf::st_crs(assumed))
    return(sf::st_set_crs(pts, NA))
  }
  sf::st_transform(pts, crs)
}


#' Do CRS-less coordinates look like longitude/latitude?
#'
#' The single heuristic behind every "assume EPSG:4326" decision in the
#' package, so that the decision is the SAME wherever it is taken.  It used
#' to live only in the no-target branch of \code{ensure_projected()}: fitting
#' assumed lon/lat and projected, while every \code{predict()} method (which
#' passes a target) stamped the fit's projected CRS onto the raw numbers.
#' The same CRS-less rows then sat in two different places at fit and at
#' predict time, and \code{predict(fit, newdata = training_rows)} disagreed
#' with \code{fitted(fit)} by up to the response's standard deviation.
#'
#' Coordinates are taken to be lon/lat when the bounding box fits the
#' \code{[-180, 180] x [-90, 90]} envelope AND the data look \emph{positively}
#' geographic: an extent above one degree on some axis, OR fractional
#' coordinates with the precision of decimal degrees.
#'
#' The two tests are a disjunction, and the extent test is evaluated first, so
#' any CRS-less planar layer that fits inside the envelope and is more than one
#' unit across is treated as lon/lat, a 50 m site survey included.  That is a
#' deliberate trade: a CRS-less layer is ambiguous by construction, and the
#' failure modes are not symmetric.  Reading true degrees as planar metres
#' makes every distance in the package meaningless with no way to notice;
#' reading a small planar survey as degrees produces coordinates that are
#' obviously wrong and a warning that names the assumption.  Requiring BOTH
#' tests would not help: a genuine study area 0.01 degrees across passes only
#' the precision test, and a \code{[0, 1]}-normalised planar layer passes it too.
#' When the data are planar, set the CRS explicitly, as the warning says.
#'
#' The precision test reads the coordinates of a layer that mixes XY and XYZ
#' (or XYM) geometries in XY: \code{sf::st_coordinates()} reads such a layer
#' in the dimension of its first geometry and stops on it, which made a
#' layer in degrees look planar.  It leaves empty geometries out: an empty
#' polygon stops \code{sf::st_coordinates()} too.  Empty parts go first, as
#' \code{sf::st_is_empty()} calls a GEOMETRYCOLLECTION, MULTIPOLYGON or
#' MULTILINESTRING empty when its first part is empty.  A layer that mixes
#' geometry types or holds collections, which \code{sf::st_coordinates()}
#' refuses, is read feature by feature (\code{.vertex_coords()}): the
#' refusal made a layer in degrees that mixes types look planar.
#'
#' Both tests read the coordinates that have a location: a coordinate that is
#' not finite or lies beyond \code{.POOL_XY_MAX} (the test
#' \code{.values_at_xy()} applies) is left out.  One such row made the
#' layer's box infinite or put it off the envelope, and the whole layer was
#' then read as planar.  The coordinates are read for the box only when the
#' layer's own box is not finite or reaches beyond the bound.
#'
#' A layer without a CRS whose \code{crs_assumed} attribute is \code{"none"}
#' has been read as planar already, and is not judged again: the points that
#' stand for polygons or lines can fit the lon/lat envelope where the shapes
#' do not.
#'
#' @param x An sf/sfc object with no CRS.
#' @return A list: \code{lonlat} (logical) and \code{bb} (the bounding box
#'   of the coordinates that have a location, or \code{NULL} when it could
#'   not be taken or no coordinate has one).
#' @keywords internal
#' @noRd
.looks_like_lonlat <- function(x) {
  bb <- try(sf::st_bbox(x), silent = TRUE)
  if (inherits(bb, "try-error")) return(list(lonlat = FALSE, bb = NULL))
  # Settled already, on the shapes the points stand for (.points_for_xy()) or
  # on the layer these rows came from.
  settled <- identical(attr(x, "crs_assumed"), "none") && is.na(sf::st_crs(x))
  # The coordinates of the layer in XY, without its empty geometries, the
  # ones without a location left out; NULL when they cannot be read.
  located_xy <- function() {
    xc <- x
    if (inherits(x, c("sf", "sfc"))) {
      xc <- sf::st_geometry(x)
      xc <- .drop_empty_parts(xc)
      xc <- .xy_if_mixed(xc[!sf::st_is_empty(xc)])
    }
    cc <- try(.vertex_coords(xc), silent = TRUE)
    if (inherits(cc, "try-error")) return(NULL)
    keep <- is.finite(cc[, 1L]) & is.finite(cc[, 2L]) &
            abs(cc[, 1L]) <= .POOL_XY_MAX & abs(cc[, 2L]) <= .POOL_XY_MAX
    cc[keep, 1:2, drop = FALSE]
  }
  xy <- NULL
  if (!all(is.finite(bb)) || any(abs(bb) > .POOL_XY_MAX)) {
    xy <- located_xy()
    if (is.null(xy) || !nrow(xy)) return(list(lonlat = FALSE, bb = NULL))
    bb <- sf::st_bbox(c(xmin = min(xy[, 1L]), ymin = min(xy[, 2L]),
                        xmax = max(xy[, 1L]), ymax = max(xy[, 2L])),
                      crs = sf::st_crs(bb))
  }
  in_env <- bb["xmin"] >= -180 && bb["xmax"] <= 180 &&
            bb["ymin"] >= -90  && bb["ymax"] <= 90
  if (!in_env || settled) return(list(lonlat = FALSE, bb = bb))

  x_range <- bb["xmax"] - bb["xmin"]
  y_range <- bb["ymax"] - bb["ymin"]
  has_large_extent <- (x_range > 1) || (y_range > 1)
  has_geo_precision <- FALSE
  if (!has_large_extent) {
    coords_mat <- if (is.null(xy)) located_xy() else xy
    if (!is.null(coords_mat) && nrow(coords_mat) > 0) {
      frac <- abs(c(coords_mat[, 1], coords_mat[, 2]) %% 1)
      has_geo_precision <- any(frac > 0.001 & frac < 0.999)
    }
  }
  list(lonlat = isTRUE(has_large_extent || has_geo_precision), bb = bb)
}

#' Refuse a CRS in longitude and latitude for coordinates that cannot be in it
#'
#' A layer without a CRS is not stamped with a target CRS in longitude and
#' latitude when its coordinates lie outside that envelope: an x outside
#' -180 to 360, or a y beyond \code{lat_max} north or south.  The text is the
#' one \code{.transform_or_stamp()} gives (R/utils.R), for the stamp paths of
#' \code{harmonize_crs()}, \code{ensure_projected(target_crs =)},
#' \code{assign_features_to_polygons()}, \code{.replay_crs_assumption()}
#' (the predict methods and \code{predict_surface()}) and
#' \code{cell_values_at()}, which do not go through that helper.
#'
#' @param bb The box \code{.looks_like_lonlat()} read: of the coordinates
#'   that have a location, or \code{NULL} when none has one.
#' @param crs The target CRS (anything \code{sf::st_crs()} reads).
#' @param caller,what The function and the argument the refusal names.
#' @param geo_remedy \code{NULL}, or words added after "Set the CRS of
#'   `what` with sf::st_crs()".
#' @param lat_max The largest latitude, north or south, read as possible.
#' @return \code{invisible(NULL)}; stops when the coordinates cannot be in
#'   \code{crs}.  A target that is not in longitude and latitude, one
#'   \code{sf::st_crs()} cannot read, a box inside the envelope and a layer
#'   with no located coordinate pass.
#' @keywords internal
#' @noRd
.refuse_lonlat_stamp <- function(bb, crs, caller, what, geo_remedy = NULL,
                                 lat_max = 90) {
  tcrs <- tryCatch(sf::st_crs(crs), error = function(e) NULL)
  if (is.null(tcrs) || is.na(tcrs) || !.is_longlat(tcrs)) return(invisible(NULL))
  if (is.null(bb) || !all(is.finite(bb))) return(invisible(NULL))
  if (!(bb[["xmin"]] < -180 || bb[["xmax"]] > 360 ||
        bb[["ymin"]] < -lat_max || bb[["ymax"]] > lat_max))
    return(invisible(NULL))
  lbl <- tcrs$input
  lbl <- if (is.character(lbl) && length(lbl) == 1L && !is.na(lbl) && nzchar(lbl))
    sprintf("the target CRS ('%s')", lbl) else "the target CRS"
  stop(sprintf(paste0(
    "%s(): `%s` has no CRS and its coordinates lie outside longitude -180 ",
    "to 360 and latitude -90 to 90 (xmin=%.6g, xmax=%.6g, ymin=%.6g, ",
    "ymax=%.6g), so they cannot be in %s, which is in longitude and ",
    "latitude. Set the CRS of `%s` with sf::st_crs()%s."),
    caller, what, bb[["xmin"]], bb[["xmax"]], bb[["ymin"]], bb[["ymax"]],
    lbl, what, if (is.null(geo_remedy)) "" else paste0(", ", geo_remedy)),
    call. = FALSE)
}


#' Re-apply the CRS assumption a fit was built under to CRS-less new data
#'
#' \code{ensure_projected()} records \code{attr(, "crs_assumed")} on data it
#' interpreted as lon/lat.  A prediction frame with no CRS is given that same
#' interpretation before being aligned to the fit, so that newdata drawn from
#' the training rows (even a subset whose own bounding box would not have
#' triggered the heuristic) lands where the training rows did.
#'
#' @param newdata sf, possibly CRS-less.
#' @param training_sf The fit's \code{data_sf}.
#' @param caller Name for the log line.
#' @param what Name of the argument \code{newdata} came from, for the warning.
#'   \code{predict_surface()} replays the assumption on \code{grid} and
#'   \code{boundary} too, and a message naming \code{newdata} there sends the
#'   reader looking for an argument they did not pass.
#' @return \code{newdata}: with a CRS set when a POSITIVE assumption was
#'   replayed (refused, by \code{.refuse_lonlat_stamp()}, when its coordinates
#'   lie outside longitude -180 to 360 and latitude -90 to 90); marked \code{crs_assumed = "none"} when the fit itself had no
#'   CRS, so that \code{ensure_projected()} leaves it in the space the fit used;
#'   unchanged otherwise.
#' @keywords internal
#' @noRd
.replay_crs_assumption <- function(newdata, training_sf, caller = "predict",
                                   what = "newdata") {
  if (!inherits(newdata, "sf") && !inherits(newdata, "sfc")) return(newdata)
  if (!is.na(sf::st_crs(newdata))) return(newdata)
  assumed <- attr(training_sf, "crs_assumed")

  # A NEGATIVE decision has to be replayed too, and it is the harder half.
  # When the training data had no CRS and the heuristic declined to call them
  # lon/lat, the fit works in the raw input space.  Nothing was recorded, so
  # every predict() re-ran the heuristic on `newdata` ALONE -- and a subset of
  # those same training rows whose own bounding box happens to sit inside the
  # lon/lat envelope is judged differently from the whole: the subset is taken
  # as degrees, reprojected, and predicted about 1e6 m from where it was
  # fitted.  predict(fit, training_subset) then disagreed with
  # fitted(fit)[subset] by more than the response's standard deviation while
  # predict(fit, full_training_set) agreed exactly.  Mark the newdata so
  # ensure_projected() leaves it in the same untouched space the fit used.
  if ((is.null(assumed) || identical(assumed, "none")) &&
      is.na(sf::st_crs(training_sf))) {
    attr(newdata, "crs_assumed") <- "none"
    return(newdata)
  }

  if (is.null(assumed) || identical(assumed, "none")) return(newdata)
  # The assumption is not given to coordinates that cannot be in it (x
  # outside -180 to 360, y beyond 90 north or south): newdata at x 5e5, y
  # 4e6 after a fit on degrees was labelled EPSG:4326, and every prediction
  # came back NA with ensure_projected()'s warning that its rows have a
  # location in longitude and latitude.
  .refuse_lonlat_stamp(.looks_like_lonlat(newdata)$bb, assumed, caller = caller,
                       what = what)
  .warn_and_log(paste0("%s(): `%s` has no CRS; interpreting it as %s, the ",
                   "assumption the model was fitted under, so that it is placed ",
                   "where the training data were. Set the CRS explicitly to ",
                   "suppress this."), caller, what, assumed)
  sf::st_set_crs(newdata, sf::st_crs(assumed))
}


#' Move a layer to another CRS with its rows without a location left empty
#'
#' A row with a coordinate that is not finite or lies beyond
#' \code{.POOL_XY_MAX} (\code{.unlocated_features()}) is read as given,
#' before the move, and comes back empty, in its own type and dimension
#' (\code{.empty_unlocated()}).  Moved as it is, a polygon or line with one
#' such vertex lost that vertex in \code{sf::st_transform()} and came back
#' as a smaller finite shape: a square with a vertex at longitude 1e200 came
#' back as a triangle.  From a projected CRS such a vertex can also come
#' back finite: a northing of 1e200 in EPSG:32616 lands at a finite point in
#' EPSG:32617.  Every reader that moves a caller's layer moves it here:
#' \code{ensure_projected()}, \code{harmonize_crs()},
#' \code{.transform_or_stamp()}, \code{.align_crs()}, \code{.cover_follow()}
#' (the builders' `cover`), the move of the polygons into a scored record's
#' CRS in \code{assign_features_to_polygons()}, and
#' \code{.values_at_free_cells()}.  Each of them compares the rows before
#' and after the move and warns, in the words of the function the user
#' called, about a row with a location that the move left empty or without
#' some of its vertices (\code{.warn_rows_unplaced()}).  The move itself is
#' \code{.lonlat_of_placed()}: a row of a projected layer with a coordinate
#' beyond \code{.LONLAT_MOVE_MAX} is emptied before a move to a CRS in
#' degrees, which from Web Mercator at x = 1e20 never came back from PROJ.
#' Any other layer whose rows all have a location is moved by
#' \code{sf::st_transform()} alone.  Points held in a column of the general
#' class \code{sfc_GEOMETRY} are moved in \code{sfc_POINT}
#' (\code{.typed_points()}): \code{sf::st_transform()} stops with "Not
#' compatible with STRSXP" on the column \code{sf::st_cast(x, "GEOMETRY")}
#' returns, and such a layer comes back in \code{sfc_POINT}.
#'
#' @param x An sf or sfc object with a CRS.
#' @param crs The CRS to move it to.
#' @return \code{x} in \code{crs}, with those rows empty.
#' @keywords internal
#' @noRd
.transform_keep_unlocated <- function(x, crs) {
  x <- .typed_points(x)
  rows <- which(.unlocated_features(sf::st_geometry(x)))
  .empty_unlocated(.lonlat_of_placed(x, crs), rows)
}

#' Project an sf object to a CRS suited to its extent
#'
#' Returns a spatial object in a projected CRS, so that distances and areas
#' computed on it are close to true.  Without `target_crs`, an object that
#' already has a projected CRS is returned as it is, and lon/lat input is
#' moved to a CRS chosen from its extent; with `target_crs`, the object is
#' moved to that CRS.
#'
#' @details
#' Without `target_crs`, only geographic (lon/lat) input is transformed, and
#' the CRS chosen depends on the extent of the data:
#'
#' \describe{
#'   \item{Local extents}{The UTM zone containing the data's centre
#'     (EPSG:326xx north of the equator, EPSG:327xx south). Distances and areas
#'     are close to true over a few degrees of longitude, which is the case
#'     this package is usually in. The centre is the centroid on the sphere,
#'     computed with s2 whatever [sf::sf_use_s2()] is set to, so data near a
#'     zone edge get the same zone in every session.}
#'   \item{Wide extents}{Once the data reach well beyond the roughly 3 degrees
#'     a UTM zone is designed for, a single zone can distort distances by
#'     several percent, and that error propagates into variogram ranges,
#'     block sizes, GWR bandwidths and GP length-scales. The projection used
#'     is then the one with the smallest measured distortion among the zone,
#'     a Lambert azimuthal equal-area centred on the data and (where its
#'     standard parallels do not degenerate or pass a pole) an Albers conic.
#'     Each is scored by projecting representative points of the data and
#'     comparing planar with geodesic distances over the pairs at least 1 mm
#'     apart. A non-POINT layer is reduced to one point per feature, plus the
#'     vertices of its outline when fewer than 40 distinct points remain, so
#'     a single study-area polygon is scored too, however many rows repeat
#'     it; copies of one location count once, and rows without a finite
#'     location are left out. A candidate must place every location of the
#'     layer to be used: one under which a vertex of the layer has no
#'     coordinates (a UTM zone about 90 degrees or more from its central
#'     meridian) gets `distance_error` `NA` and is not chosen, and the log
#'     line names it. A vertex at a latitude beyond 90, which no CRS places,
#'     takes no part in this test. When no candidate places every vertex,
#'     Web Mercator (Equal Earth for `purpose = "area"`) is used. The choice,
#'     its distance error and the zone's, and this argument are logged (see
#'     [spatialkit_quiet()]); they are not R warnings, so
#'     `tryCatch(warning = )` does not see them.}
#'   \item{Antimeridian}{Data straddling longitude 180 have a bounding box
#'     wider than a hemisphere. The wrap is detected from the coordinates (one
#'     very large gap in the sorted longitudes) and an equal-area projection
#'     centred on the true extent is used.}
#'   \item{Around a pole}{Data spanning more than 180 degrees of longitude
#'     with no such gap surround a pole. When every point also lies on one
#'     side of the equator (Antarctic stations, a pan-Arctic network), a
#'     Lambert azimuthal equal-area centred on that pole is used, provided it
#'     measures a smaller distance error than the global fallback. Web
#'     Mercator splits such a layer at longitude 180 and stretches it
#'     towards the pole. Only the coverage left over, spanning both
#'     hemispheres or a low-latitude belt the polar projection fits worse,
#'     falls back to EPSG:3857 (Equal Earth for `purpose = "area"`).}
#'   \item{Missing CRS}{A layer without a CRS is read by the lon/lat test of
#'     [spatialkit-geometry] ("Layers without a CRS"). With no `target_crs`,
#'     coordinates the test takes for degrees are read as EPSG:4326, with a
#'     warning, and the rules above then apply; coordinates it declines are
#'     left as they are. With `target_crs`, coordinates the test takes for
#'     degrees are read as EPSG:4326 and reprojected to the target, with a
#'     warning, and any others have the target stamped on without
#'     reprojection. A stamp is a relabel, logged only, so check that the
#'     coordinates are in that CRS. Set the CRS on `x` to avoid either. A
#'     `target_crs` in longitude and latitude is not stamped on coordinates
#'     that cannot be in it: an x outside -180 to 360 or a y beyond 90 north
#'     or south, in the box of the coordinates that have a location, stops
#'     the call with an error that gives the box.}
#'   \item{Rows without a location}{Such rows (see [spatialkit-geometry],
#'     "Rows without a location") take no part in the lon/lat test or the
#'     choice of a projection. The lon/lat test reads the coordinates that
#'     have a location vertex by vertex, so a polygon with one vertex beyond
#'     1e150 is read on its other vertices. A layer in which no row has a
#'     location, or each row of which is empty, has no location or has a
#'     vertex at a latitude beyond 90, gets Web Mercator (Equal Earth for
#'     `purpose = "area"`). Moved to another CRS, a row without a location
#'     comes back empty, in its own geometry type. A row that has a location
#'     and that the move cannot place in full comes back empty, or without
#'     the vertices the CRS cannot place, with a warning of class
#'     `spatialkit_rows_unplaced` that names the rows (`rows` on the
#'     condition). With the projection chosen here that happens only at a
#'     coordinate no CRS places, such as a latitude beyond 90; with a
#'     `target_crs`, wherever that CRS cannot place the layer.}
#' }
#'
#' `target_crs` overrides all of this. Pass it whenever you need a specific,
#' reproducible projection: comparing runs, matching an existing layer, or
#' fixing the units that [make_folds()]'s `block_size` will be interpreted in.
#'
#' A layer that mixes XY and XYZ (or XYM) geometries is returned in XY when
#' it is transformed, with a warning of class `spatialkit_zm_dropped`, and
#' the projection is chosen from the layer in XY; see [spatialkit-geometry],
#' "Mixed dimensions, Z and M".  A layer that is not transformed is returned
#' with its own geometry.
#'
#' @section Equal-area check:
#' Under `purpose = "area"`, input that already has a projected CRS is
#' returned as it is, but its area distortion over the extent is measured
#' and logged as a warning when it exceeds 1 percent.  The measure is the
#' spread of planar-to-geodesic area ratios over probe polygons.  The probes
#' are the layer's distinct polygons (exact copies of a polygon count once).
#' A 6 by 6 grid over the bounding box is used instead for a layer without
#' polygons, a layer of one distinct polygon, which gives one ratio and no
#' spread, and a layer with a polygon s2 cannot measure in degrees (edges
#' that cross, a spike) or that [sf::st_is_valid()] rejects in its
#' CRS (a hole outside its shell), whose planar area is not the area it
#' encloses.  When the grid gives no figure either (a single point, a line
#' along one axis), a warning says that the distortion could not be
#' measured.  An equal-area projection still shows some spread, from the
#' sphere the geodesic areas are computed on against the ellipsoid the
#' projection uses.  [summarize_by_cell()] applies the
#' same check before it computes a density.
#'
#' @param x An sf or sfc object (other objects are returned unchanged).
#' @param target_crs Optional target CRS (sf object, integer EPSG, or crs).
#'   Must resolve to a usable CRS via [sf::st_crs()]; an unusable value (one
#'   that resolves to `NA_crs_`) raises an error, so `x` is never left
#'   unprojected without a word.
#' @param purpose `"distance"` (default): the candidate that distorts
#'   pairwise distances least, which is what ranges, block sizes, bandwidths
#'   and length-scales read off the coordinates.  `"area"`: an equal-area
#'   projection, for densities or rates per cell.  For lon/lat input the
#'   choice is then made among a Lambert azimuthal centred on the data and
#'   an Albers conic (where its parallels do not degenerate or pass a pole),
#'   whichever distorts distances less; a UTM zone, which is not equal-area,
#'   never enters that comparison, and global coverage gets Equal Earth in
#'   place of Web Mercator.  For input already projected, the area
#'   distortion is measured and a warning is logged above 1 percent; see
#'   "Equal-area check".  Ignored when `target_crs` is given.
#' @return `x` in `target_crs` when one is given.  Otherwise `x` in the
#'   projected CRS chosen here, as it came when it already had a projected
#'   CRS, or without a CRS when it had none and the lon/lat test declined it
#'   (see "Missing CRS").
#'   Two attributes record how the CRS was reached:
#'   \describe{
#'     \item{`crs_choice`}{Present when a projection was chosen here (lon/lat
#'       input, no `target_crs`): a data.frame with one row per projection
#'       considered, holding `name`, `crs` (its definition), the measured
#'       worst-case `distance_error` (relative, over sampled pairs; `NA`
#'       where it could not be measured) and `chosen`.  The figure is
#'       measured for the single candidate on the paths where no comparison
#'       runs (a UTM zone on a local extent, the equal-area projection chosen
#'       for a layer straddling the antimeridian).  `NULL` when no local
#'       projection was chosen here: input that already had a projected
#'       CRS, a `target_crs` you supplied, or an extent no local projection
#'       fits, which falls back to Web Mercator or Equal Earth.}
#'     \item{`crs_assumed`}{On input without a CRS: `"EPSG:4326"` when the
#'       lon/lat test took the coordinates for degrees, `"none"` when it
#'       declined.  The attribute is also read on the way in: an object
#'       already carrying `"none"` is returned as it is, without the test,
#'       which is how a `predict()` method replays a fit's decision so that
#'       a subset of the training rows is not judged differently from the
#'       whole.  An object given `target_crs` without reprojection gets no
#'       new record: one it already carries becomes `"none"` under a
#'       projected target and is kept under one in longitude and latitude.}
#'   }
#' @family data preparation
#' @seealso [spatialkit-geometry] for how input geometry and CRSs are read.
#' @examples
#' library(sf)
#' pts_ll <- st_as_sf(
#'   data.frame(lon = c(9.1, 9.2), lat = c(48.7, 48.8)),
#'   coords = c("lon", "lat"), crs = 4326
#' )
#' # A local extent gets the containing UTM zone; the zone's measured
#' # distance error over the extent travels with the result.
#' st_crs(ensure_projected(pts_ll))$epsg  # 32632
#' attr(ensure_projected(pts_ll), "crs_choice")
#'
#' # A continental extent is scored against the zone and may get an
#' # equal-area projection instead.  The choice is logged with its distance
#' # error and the zone's, not raised as an R warning (see ?spatialkit_quiet);
#' # crs_choice holds every candidate scored.
#' wide <- st_as_sf(
#'   data.frame(lon = c(-120, -70), lat = c(30, 48)),
#'   coords = c("lon", "lat"), crs = 4326
#' )
#' wide_p <- ensure_projected(wide)
#' st_crs(wide_p)$proj4string
#' attr(wide_p, "crs_choice")[, c("name", "distance_error", "chosen")]
#'
#' # target_crs overrides the choice.
#' st_crs(ensure_projected(pts_ll, target_crs = 3035))$epsg  # 3035
#'
#' # For densities per cell the CRS has to be equal-area.  Two candidates are
#' # scored, an Albers conic and a Lambert azimuthal, both centred on the data,
#' # and whichever distorts distance less over the extent is used: here Albers.
#' st_crs(ensure_projected(pts_ll, purpose = "area"))$proj4string
#' @export
ensure_projected <- function(x, target_crs = NULL, purpose = c("distance", "area")) {
  purpose <- match.arg(purpose)
  if (!(inherits(x, "sf") || inherits(x, "sfc"))) return(x)

  if (!is.null(target_crs)) {
    tcrs <- sf::st_crs(target_crs)
    if (is.na(tcrs)) {
      # Silently returning `x` here would make ensure_projected() a no-op and
      # let unprojected coordinates flow into distance/area computations.
      stop(sprintf(
        paste0("ensure_projected(): `target_crs` does not resolve to a usable ",
               "CRS (sf::st_crs() returned NA for an object of class %s). Pass ",
               "an EPSG code, a proj string, an sf::crs object, or an sf/sfc ",
               "object that carries a CRS -- or omit `target_crs` to let a ",
               "local projected CRS be chosen automatically."),
        paste(class(target_crs), collapse = "/")
      ), call. = FALSE)
    }
    xcrs <- sf::st_crs(x)
    if (is.na(xcrs)) {
      # No source CRS: we cannot reproject, only assume -- and the assumption
      # must be the SAME one the no-target branch below makes, or the same
      # rows land in different places at fit time (no target) and at predict
      # time (target = the fit's CRS).  Measured: predict(fit, newdata =
      # training rows) differed from fitted(fit) by up to one response SD.
      ll <- .looks_like_lonlat(x)
      if (isTRUE(ll$lonlat) && !isTRUE(sf::st_is_longlat(tcrs))) {
        .warn_and_log(
          "ensure_projected(): input has no CRS; its coordinates look like lon/lat (xmin=%.2f, xmax=%.2f, ymin=%.2f, ymax=%.2f), so they are taken as EPSG:4326 and reprojected to the target CRS ('%s'). Set the CRS explicitly to suppress this.",
          ll$bb["xmin"], ll$bb["xmax"], ll$bb["ymin"], ll$bb["ymax"],
          tcrs$input %||% "unknown"
        )
        sf::st_crs(x) <- sf::st_crs(4326)
        x0 <- .xy_if_mixed_warn(x, "ensure_projected", "x")
        x  <- .transform_keep_unlocated(x0, tcrs)
        .warn_rows_unplaced(x0, x)
        attr(x, "crs_assumed") <- "EPSG:4326"
        return(x)
      }
      # A target in longitude and latitude is not stamped on coordinates
      # that cannot be in it (x outside -180 to 360, y beyond 90 north or
      # south): x 5e5, y 4e6 came back as EPSG:4326 with a log line only.
      .refuse_lonlat_stamp(ll$bb, tcrs, caller = "ensure_projected", what = "x",
                           geo_remedy = "or pass a projected `target_crs`")
      .log_warn(
        "ensure_projected(): input has no CRS; stamping the supplied target CRS ('%s') WITHOUT reprojection. Verify the coordinates are already expressed in that CRS, or set the input CRS explicitly with sf::st_crs().",
        tcrs$input %||% "unknown"
      )
      sf::st_crs(x) <- tcrs
      # A record of an earlier call, before the layer's CRS was removed, does
      # not hold for coordinates stamped as planar.  Under a target in
      # longitude and latitude they are degrees, as the record says, and
      # predict() needs it to read a few rows of them as it read them all.
      if (!is.null(attr(x, "crs_assumed")) && !.is_longlat(tcrs))
        attr(x, "crs_assumed") <- "none"
      return(x)
    }
    if (!identical(xcrs, tcrs)) {
      x0 <- .xy_if_mixed_warn(x, "ensure_projected", "x")
      x  <- .transform_keep_unlocated(x0, tcrs)
      # A move that leaves a located row empty, or without some of its
      # vertices, is said, from lon/lat or from a projected CRS: from
      # EPSG:3857 to UTM zone 46 a line lost its vertex at longitude 10.
      .warn_rows_unplaced(x0, x)
    }
    return(x)
  }

  xcrs <- sf::st_crs(x)
  if (is.na(xcrs)) {
    # A predict() method has already replayed the fit's decision: the training
    # data had no CRS and were NOT taken for lon/lat, so these coordinates
    # belong in the same untouched space.  Re-running the heuristic here would
    # judge a subset differently from the whole (see .replay_crs_assumption()).
    if (identical(attr(x, "crs_assumed"), "none")) return(x)

    ll <- .looks_like_lonlat(x)
    if (isTRUE(ll$lonlat)) {
      .warn_and_log(
        "ensure_projected(): CRS is missing; assuming EPSG:4326 because bbox looks like lon/lat (xmin=%.2f, xmax=%.2f, ymin=%.2f, ymax=%.2f). Set CRS explicitly to suppress this warning.",
        ll$bb["xmin"], ll$bb["xmax"], ll$bb["ymin"], ll$bb["ymax"]
      )
      sf::st_crs(x) <- sf::st_crs(4326)
      # A layer that mixes dimensions is read in XY before the CRS is chosen
      # from it, as below.
      x <- .xy_if_mixed_warn(x, "ensure_projected", "x")
      tr <- .pick_local_projected_crs(x, purpose = purpose)
      x0 <- x
      x  <- .transform_keep_unlocated(x0, tr$crs)
      .warn_rows_unplaced(x0, x)
      attr(x, "crs_choice") <- tr$candidates
      # Recorded so a predict() on CRS-less newdata can replay the same
      # interpretation (see .replay_crs_assumption()).
      attr(x, "crs_assumed") <- "EPSG:4326"
    } else if (!is.null(ll$bb) &&
               ll$bb["xmin"] >= -180 && ll$bb["xmax"] <= 180 &&
               ll$bb["ymin"] >= -90  && ll$bb["ymax"] <= 90) {
      .log_warn(
        "ensure_projected(): CRS is missing and coordinates fall within the lon/lat envelope, but they lack the decimal precision or extent typical of geographic coordinates (xmin=%.2f, xmax=%.2f, ymin=%.2f, ymax=%.2f). Not assuming EPSG:4326. Set CRS explicitly with sf::st_crs(x) <- sf::st_crs(...).",
        ll$bb["xmin"], ll$bb["xmax"], ll$bb["ymin"], ll$bb["ymax"]
      )
    }
    # Record the NEGATIVE decision as well, so a predict() on CRS-less newdata
    # replays "these are planar, leave them alone" instead of re-deciding from
    # newdata's own bounding box.  A record the layer arrived with is of an
    # earlier call, before its CRS was removed, and is replaced: left at
    # "EPSG:4326", it had predict() read the fit's own rows as degrees.
    if (!isTRUE(ll$lonlat)) attr(x, "crs_assumed") <- "none"
    return(x)
  }

  if (.is_longlat(x)) {
    # The projections considered and their measured distance errors ride on
    # the result as `crs_choice`: the number the warning above quotes for
    # the winner and the zone is kept for every candidate, and on the
    # ordinary path -- a zone kept without a comparison -- for the zone.
    # A layer that mixes XY and XYZ (or XYM) geometries is read in XY before
    # the CRS is chosen from it: sf reads the layer in the dimension of its
    # first geometry, so the centre and the scores read a mangled ring (a
    # layer in Missouri got UTM zone 25 South), and the transform returns it.
    x <- .xy_if_mixed_warn(x, "ensure_projected", "x")
    tr <- .pick_local_projected_crs(x, purpose = purpose)
    # Where candidates are compared, one is chosen only if it places every
    # located vertex.  A located row can still come back empty, or without
    # some of its vertices, from the paths that compare nothing (a zone on a
    # local extent, the global fallback) at a coordinate no CRS places, such
    # as a latitude beyond 90.  sf::st_transform() does that without a
    # word; it is said here.
    x0 <- x
    x  <- .transform_keep_unlocated(x0, tr$crs)
    .warn_rows_unplaced(x0, x)
    attr(x, "crs_choice") <- tr$candidates
  } else if (purpose == "area") {
    # Projected input is never reprojected, but when areas are what matter
    # the caller should know whether this CRS can deliver them.  Measured, as
    # the distance choice is: the spread of planar-to-geodesic area ratios
    # over probe polygons on the extent.
    # Measured on the layer in XY when it mixes dimensions; the layer is
    # returned as it came.  A layer of one distinct polygon gives one ratio
    # and no spread, and a polygon s2 refuses in degrees (edges that cross,
    # a spike) leaves the polygons unmeasured; the CRS is then measured on
    # the grid over the extent, as for a layer without polygons.  So is a
    # layer with a polygon GEOS calls invalid in its CRS, whose planar area
    # is not the area it encloses.  The first two were
    # passed over without a word: a box from 100W to 90W and 30N to 60N in
    # Web Mercator logged nothing, where split in two it logs 26.2%.
    xy  <- .xy_if_mixed(x)
    err <- .crs_area_error(xy)
    if (!is.finite(err)) err <- .crs_area_error(xy, grid = TRUE)
    if (!is.finite(err))
      .log_warn(
        paste0("ensure_projected(purpose = \"area\"): the area distortion of the ",
               "input's CRS (%s) across this extent could not be measured: no two ",
               "probes, among its polygons or the cells of a 6 by 6 grid over its ",
               "bounding box, have both a planar and a geodesic area. It is ",
               "returned as it is."),
        .fold_crs_label(x))
    else if (err > .area_error_tol)
      .log_warn(
        paste0("ensure_projected(purpose = \"area\"): the input's CRS (%s) ",
               "distorts areas across this extent by up to %.1f%% (planar ",
               "against geodesic, spread over probe polygons); densities and ",
               "rates computed in it are not comparable between cells. It is ",
               "returned as it is. Pass an equal-area target_crs, or start ",
               "from lon/lat input and let purpose = \"area\" choose one."),
        .fold_crs_label(x), 100 * err)
  }
  x
}

# -----------------------------------------------------------------------------
# CRS Harmonization
# -----------------------------------------------------------------------------

#' Bring two spatial objects to one CRS
#'
#' Brings two sf or sfc objects to one CRS: the CRS of `a` or `b`, as
#' `prefer` says, or `target_crs` when it is given.  Without `target_crs`,
#' two objects that both lack a CRS are returned unchanged.
#'
#' When one input has no CRS, the lon/lat test that [ensure_projected()]
#' uses decides what happens (see [spatialkit-geometry], "Layers without a
#' CRS"), so both functions place the same data in the same place:
#' coordinates the test takes for degrees are read as EPSG:4326 and
#' reprojected to the other object's CRS (or `target_crs`); other
#' coordinates are stamped with that CRS by [sf::st_set_crs()], which
#' relabels them without moving them.  Either way a warning says so.  A CRS
#' in longitude and latitude is not stamped on coordinates that cannot be
#' in it: a layer with an x outside -180 to 360 or a y beyond 90 north or
#' south, read on the coordinates that have a location, stops the call with
#' an error that names `a` or `b`, its box and the target CRS.
#'
#' A layer that is transformed is read as [spatialkit-geometry] describes:
#' a layer that mixes XY and XYZ (or XYM) geometries comes back in XY, with
#' a warning of class `spatialkit_zm_dropped`, and a row without a location
#' comes back empty, in its own geometry type.  So does a row of a projected
#' layer moved to a CRS in degrees with a coordinate beyond 1e10 in its
#' CRS's own unit, further out than any projected CRS places a point of the
#' Earth.  A row that has a location and that the target CRS cannot place
#' in full, such as a point far outside a UTM zone or a ring with a vertex
#' at a latitude beyond 90, comes back empty, or without the vertices the
#' CRS cannot place, and a warning of class `spatialkit_rows_unplaced` names
#' such rows of `a` or `b` (`rows` on the condition).
#'
#' @param a,b Objects of class sf or sfc.
#' @param prefer Which object's CRS both are brought to when they differ:
#'   `"a"` (default) or `"b"`.  Ignored when `target_crs` is given.
#' @param target_crs Optional target CRS to apply to both: anything
#'   [sf::st_crs()] accepts, including an sf or sfc object, whose CRS is used.
#' @param on_transform_error What to do when [sf::st_transform()] fails:
#'   `"stop"` (default) raises an error; `"set_crs"` relabels the CRS with
#'   [sf::st_set_crs()] without moving the coordinates.  Use `"set_crs"` only
#'   when the coordinates are already in the target CRS.
#' @return A named list with components `a` and `b`, each of the class it
#'   came in.  A layer that is not transformed is returned as it came.
#' @family data preparation
#' @seealso [spatialkit-geometry] for how input geometry and CRSs are read.
#' @examples
#' library(sf)
#' a <- st_as_sf(data.frame(x = c(500000, 500100), y = c(4000000, 4000100)),
#'               coords = c("x", "y"), crs = 32632)
#' b <- st_transform(a, 4326)                 # same points, lon/lat
#' h <- harmonize_crs(a, b)                    # b is brought into a's CRS
#' c(a = st_crs(h$a)$epsg, b = st_crs(h$b)$epsg)
#' st_crs(h$a) == st_crs(h$b)
#' @export
harmonize_crs <- function(a, b, prefer = c("a", "b"), target_crs = NULL,
                          on_transform_error = c("stop", "set_crs")) {
  if (!inherits(a, c("sf", "sfc"))) stop("harmonize_crs(): `a` must be sf or sfc.")
  if (!inherits(b, c("sf", "sfc"))) stop("harmonize_crs(): `b` must be sf or sfc.")
  prefer <- match.arg(prefer)
  on_transform_error <- match.arg(on_transform_error)
  # A layer as the target means its CRS, as it does for ensure_projected().
  # Passed through as it was, st_transform() read a multi-row sf as a list of
  # candidate CRSs ("the condition has length > 1") and refused a one-row one.
  # Only sf/sfc are converted here: st_crs() on a string it cannot parse
  # throws before st_transform() runs, which would bypass on_transform_error.
  if (inherits(target_crs, c("sf", "sfc"))) target_crs <- sf::st_crs(target_crs)

  crs_a <- sf::st_crs(a)
  crs_b <- sf::st_crs(b)

  # A layer that mixes XY and XYZ (or XYM) geometries is transformed, and
  # returned, in XY, with a warning: sf reads the layer in the dimension of
  # its first geometry, so its transform returns an XYZ ring among XY rows
  # as a ring of other points, or stops with "OGR error".
  .safe_transform <- function(x, to, which_obj) {
    x <- .xy_if_mixed_warn(x, "harmonize_crs", which_obj)
    # A row with a coordinate that is not finite or lies beyond 1e150 comes
    # back empty (.transform_keep_unlocated()): moved as it is, a polygon
    # lost that vertex and came back as a smaller finite shape.  A row of a
    # projected layer with a coordinate beyond .LONLAT_MOVE_MAX comes out
    # empty when the target is in degrees (.lonlat_of_placed(), which that
    # helper moves with): moved from Web Mercator at x = 1e20 it never came
    # back from PROJ.
    # A row with a location that `to` cannot place in full comes back empty,
    # or without the vertices it cannot place, and a warning of class
    # "spatialkit_rows_unplaced" names it; not after the set_crs stamp,
    # which moves nothing.
    moved <- TRUE
    out <- tryCatch(
      .transform_keep_unlocated(x, to),
      error = function(e) {
        moved <<- FALSE
        if (identical(on_transform_error, "set_crs")) {
          .warn_and_log(
            "harmonize_crs(): st_transform() failed (%s); falling back to st_set_crs(). WARNING: coordinates are NOT reprojected -- downstream distances, joins, and areas may be wrong. Set on_transform_error='stop' (the default) to surface this error instead.",
            conditionMessage(e)
          )
          sf::st_set_crs(x, to)
        } else {
          stop(sprintf(
            "harmonize_crs(): st_transform() failed: %s. If you are certain the coordinates already match the target CRS, pass on_transform_error='set_crs' to override (not recommended).",
            conditionMessage(e)
          ), call. = FALSE)
        }
      }
    )
    if (moved)
      .warn_rows_unplaced(x, out, caller = "harmonize_crs", arg = which_obj,
                          remedy = paste0("Pass a target_crs that holds every location ",
                                          "of both layers."))
    out
  }

  # st_set_crs() only stamps a label: the coordinates are NOT moved.  Stamping
  # is therefore the LAST resort: ensure_projected() runs the lon/lat
  # heuristic first and reprojects when the coordinates look like degrees, and
  # this function's Details said it matched that behaviour while in fact
  # always stamping -- placing identical input 5,400 km apart depending on
  # which entry point a caller used.  .resolve_crsless() closes the gap: it
  # reprojects lon/lat-looking coordinates and only stamps otherwise, warning
  # either way.
  .resolve_crsless <- function(x, which_obj, to) {
    lbl <- tryCatch({
      inp <- sf::st_crs(to)$input
      if (is.null(inp) || length(inp) != 1L || is.na(inp) ||
          !nzchar(as.character(inp))) "unknown" else as.character(inp)
    }, error = function(e) "unknown")
    ll <- .looks_like_lonlat(x)
    if (isTRUE(ll$lonlat)) {
      .warn_and_log(
        paste0("harmonize_crs(): `%s` has no CRS; its coordinates look like ",
               "lon/lat (xmin=%.2f, xmax=%.2f, ymin=%.2f, ymax=%.2f), so they ",
               "are taken as EPSG:4326 and reprojected to '%s'. Set the CRS ",
               "explicitly with sf::st_crs() to suppress this."),
        which_obj, ll$bb[["xmin"]], ll$bb[["xmax"]], ll$bb[["ymin"]],
        ll$bb[["ymax"]], lbl)
      return(.safe_transform(sf::st_set_crs(x, 4326), to, which_obj))
    }
    # A CRS in longitude and latitude is not stamped on coordinates that
    # cannot be in it (x outside -180 to 360, y beyond 90 north or south):
    # x 5e5, y 4e6 came back as EPSG:4326, and sf added its bare "bounding
    # box has potentially an invalid value range for longlat data" later.
    .refuse_lonlat_stamp(ll$bb, to, caller = "harmonize_crs", what = which_obj,
                         geo_remedy = if (!is.null(target_crs))
                           "or pass a projected `target_crs`")
    .warn_and_log(
      "harmonize_crs(): `%s` has no CRS and its coordinates do not look like lon/lat; stamping '%s' onto it WITHOUT reprojection. Verify the coordinates are already expressed in that CRS, or set it explicitly with sf::st_crs().",
      which_obj, lbl
    )
    # A record ensure_projected() left before the layer's CRS was removed does
    # not hold for coordinates stamped as planar here, as in that function.
    if (!is.null(attr(x, "crs_assumed")) && !.is_longlat(sf::st_crs(to)))
      attr(x, "crs_assumed") <- "none"
    sf::st_set_crs(x, to)
  }

  if (!is.null(target_crs)) {
    if (is.na(crs_a)) {
      a <- .resolve_crsless(a, "a", target_crs)
    } else {
      a <- .safe_transform(a, target_crs, "a")
    }
    if (is.na(crs_b)) {
      b <- .resolve_crsless(b, "b", target_crs)
    } else {
      b <- .safe_transform(b, target_crs, "b")
    }
    return(list(a = a, b = b))
  }

  if (is.na(crs_a) && is.na(crs_b)) return(list(a = a, b = b))

  if (is.na(crs_a) && !is.na(crs_b)) {
    a <- .resolve_crsless(a, "a", crs_b)
    return(list(a = a, b = b))
  }
  if (!is.na(crs_a) && is.na(crs_b)) {
    b <- .resolve_crsless(b, "b", crs_a)
    return(list(a = a, b = b))
  }

  if (identical(sf::st_crs(a), sf::st_crs(b))) return(list(a = a, b = b))

  if (prefer == "a") {
    b <- .safe_transform(b, crs_a, "b")
  } else {
    a <- .safe_transform(a, crs_b, "a")
  }
  list(a = a, b = b)
}

# -----------------------------------------------------------------------------
# Geometry Helpers
# -----------------------------------------------------------------------------

#' The coordinate dimensions of a layer's geometries
#'
#' Read from each geometry: sf takes the dimension of a layer from its first
#' geometry, so its own test cannot tell a layer that mixes XY and XYZ
#' geometries from one that does not.  An empty geometry has a dimension
#' too.  \code{.drop_zm()} counts the values of a point layer instead, which
#' cannot tell a mixed layer from a uniform one either.
#'
#' @param x An sf or sfc object.
#' @return The distinct dimensions, among \code{"XY"}, \code{"XYZ"},
#'   \code{"XYM"} and \code{"XYZM"}, in the order they first occur.
#' @keywords internal
#' @noRd
.geom_dims <- function(x) {
  g <- if (inherits(x, "sfc")) x else sf::st_geometry(x)
  unique(vapply(g, function(s) class(s)[1L], character(1), USE.NAMES = FALSE))
}

#' Whether a layer mixes geometries of different dimensions
#' @param x An sf or sfc object.
#' @return \code{TRUE} when its geometries do not all have one dimension.
#' @keywords internal
#' @noRd
.mixes_zm <- function(x) length(.geom_dims(x)) > 1L

#' A layer read in x and y when it mixes dimensions
#'
#' sf reads a layer that mixes XY and XYZ (or XYM) geometries in the
#' dimension of its first: \code{sf::st_coordinates()} of such a point layer
#' lays the values out of step or stops on its \code{dimnames}, and
#' \code{sf::st_transform()} of one with an XYZ point first stops with "OGR
#' error".  Z and M are then dropped from every geometry.  A layer in one
#' dimension is returned as it came.
#'
#' @param x An sf or sfc object.
#' @return \code{x}, or its copy in XY when it mixes dimensions.
#' @keywords internal
#' @noRd
.xy_if_mixed <- function(x) {
  if (.mixes_zm(x)) sf::st_zm(x, drop = TRUE, what = "ZM") else x
}

#' A layer only read for its x and y, in XY when it mixes dimensions or
#' carries M
#'
#' For the layers a builder or a seeder reads and does not return (the
#' tessellation builders' \code{boundary}, points and cover, the seeders'
#' \code{boundary}): the cells and seeds made from them are defined in x and
#' y.  A layer that mixes dimensions is read in XY, as by
#' \code{.xy_if_mixed()}, and so is one whose geometries carry M (XYM or
#' XYZM), which GEOS refuses ("GEOS does not support XYM or XYZM
#' geometries").  A layer XY or XYZ throughout is returned as it came.
#'
#' @param x An sf or sfc object.
#' @return \code{x}, or its copy in XY.
#' @keywords internal
#' @noRd
.xy_if_mixed_or_m <- function(x) {
  d <- .geom_dims(x)
  if (length(d) > 1L || any(d %in% c("XYM", "XYZM")))
    sf::st_zm(x, drop = TRUE, what = "ZM")
  else x
}

#' A layer about to be transformed and returned, read in x and y when it
#' mixes dimensions, with a warning
#'
#' \code{sf::st_transform()} reads a layer in the dimension of its first
#' geometry: an XYZ ring among XY rows comes back as a ring of other points,
#' and an XY geometry among XYZ-first rows stops it with "OGR error".  A
#' function that returns its transformed copy of the caller's layer hands
#' it over in XY when the layer mixes dimensions, and says so with a warning
#' of class \code{"spatialkit_zm_dropped"}, which carries the rows that held
#' Z or M as \code{rows}.  A layer in one dimension is returned as it came,
#' and is transformed with its Z.  So is a layer whose only geometries of
#' another dimension than the first are empty and not points: they have no
#' coordinates to misplace, and sf transforms the rest with their Z.  An
#' empty point holds \code{NA} coordinates, which sf misreads as any other.
#'
#' @param x An sf or sfc object.
#' @param caller The function whose result it is, for the message.
#' @param arg The argument that holds the layer, for the message.
#' @param why The end of the message: what reads the layer wrongly and what
#'   comes back.
#' @return \code{x}, or its copy in XY when it mixes dimensions.
#' @keywords internal
#' @noRd
.xy_if_mixed_warn <- function(x, caller, arg,
                              why = paste0("which sf::st_transform() reads ",
                                           "wrongly, so Z and M are dropped and ",
                                           "the layer is returned in XY")) {
  g <- if (inherits(x, "sfc")) x else sf::st_geometry(x)
  d <- vapply(g, function(s) class(s)[1L], character(1), USE.NAMES = FALSE)
  if (length(unique(d)) < 2L) return(x)
  # sf writes every geometry in the dimension of the first; an empty one
  # after it has no coordinates to be written wrongly, save an empty point,
  # whose NA coordinates are written as values.
  bare <- sf::st_is_empty(g) & !vapply(g, inherits, logical(1), "POINT")
  if (!any(d[-1L] != d[1L] & !bare[-1L])) return(x)
  zm <- which(d != "XY")
  .warn_classed("spatialkit_zm_dropped",
                paste0("%s(): `%s` mixes geometries with and without Z or M ",
                       "coordinates (%d of its %d geometries carry them), %s. ",
                       "Drop them with sf::st_zm() first to silence this."),
                caller, arg, length(zm), length(d), why, data = list(rows = zm))
  sf::st_zm(x, drop = TRUE, what = "ZM")
}

#' A layer about to be reduced to points, in XY when a geometry the mode
#' reduces carries M
#'
#' For \code{coerce_to_points()}, after its flatten of a layer that mixes
#' dimensions.  GEOS does not read M, so its centroid and interior point
#' stop on a geometry that carries it.  When the mode reduces such a
#' geometry to a point (any under \code{"centroid"},
#' \code{"point_on_surface"} and \code{"line_midpoint"}; any that is not a
#' POINT under \code{"auto"}), Z and M are dropped from the whole layer
#' with a warning of class \code{"spatialkit_zm_dropped"}, which carries the
#' rows whose geometry carries M as \code{rows}.  Empty geometries are not
#' counted.  When the only geometries the mode reduces that carry M are
#' empty, Z and M are dropped from those alone, without a warning: they hold
#' no coordinates, so nothing is lost, and GEOS refuses them all the same.
#' Any other layer is returned as it came.
#'
#' @param x An sf object.
#' @param mode The mode of \code{coerce_to_points()}, after
#'   \code{"surface"} is read as \code{"point_on_surface"}.
#' @return \code{x}, or its copy in XY.
#' @keywords internal
#' @noRd
.xy_if_reduced_m <- function(x, mode) {
  g <- sf::st_geometry(x)
  d <- vapply(g, function(s) class(s)[1L], character(1), USE.NAMES = FALSE)
  has_m <- d %in% c("XYM", "XYZM")
  if (!any(has_m)) return(x)
  reduced <- if (identical(mode, "auto"))
    has_m & !vapply(g, inherits, logical(1), "POINT")
  else has_m
  if (!any(reduced)) return(x)
  has_m <- has_m & !sf::st_is_empty(g)
  if (!any(reduced & has_m)) {
    lst <- as.list(g)
    lst[reduced] <- lapply(lst[reduced], sf::st_zm, drop = TRUE, what = "ZM")
    return(sf::st_set_geometry(x, sf::st_sfc(lst, crs = sf::st_crs(g),
                                             precision = sf::st_precision(g))))
  }
  rows <- which(has_m)
  .warn_classed("spatialkit_zm_dropped",
                paste0("coerce_to_points(): %d of the %d geometries of `x` ",
                       "carry M coordinates, which GEOS does not read, so Z ",
                       "and M are dropped and the points are returned in XY. ",
                       "Drop them with sf::st_zm() first to silence this."),
                length(rows), length(d), data = list(rows = rows))
  sf::st_zm(x, drop = TRUE, what = "ZM")
}

#' The points of a layer in one dimension
#'
#' For \code{coerce_to_points()}, whose points are taken type by type: from a
#' layer XYZ throughout, a POINT kept and the midpoint of a line have a Z,
#' and GEOS's point of a polygon, a multipoint or a collection is XY.  sf
#' reads a layer in the dimension of its first geometry, so
#' \code{sf::st_coordinates()} laid the values of such a column out of step.
#' When the points with a location do not have one dimension, Z and M are
#' dropped from all of them, with a warning of class
#' \code{"spatialkit_zm_dropped"} that carries as \code{rows} the rows whose
#' point held one.  An empty point holds no coordinates: it takes the
#' dimension of the others, without a word.  Beside points that carry M it
#' stays in XY, as \code{.xy_if_reduced_m()} reads such a row.
#'
#' @param pts An sfc of POINTs, or a list of them.
#' @param crs The CRS of the points.
#' @return An sfc of POINTs in one dimension, save for empty points beside
#'   ones that carry M; \code{pts} itself when it is an sfc in one dimension
#'   already.
#' @keywords internal
#' @noRd
.points_one_dim <- function(pts, crs) {
  d <- vapply(pts, function(p) class(p)[1L], character(1), USE.NAMES = FALSE)
  if (length(unique(d)) > 1L) {
    pts   <- lapply(seq_along(pts), function(i) pts[[i]])
    empty <- vapply(pts, function(p) all(is.na(p[1:2])), logical(1))
    held  <- unique(d[!empty])
    if (length(held) == 1L && held %in% c("XYM", "XYZM"))
      return(sf::st_sfc(pts, crs = crs))
    to    <- if (length(held)) held[1L] else d[1L]
    if (length(held) > 1L) {
      to   <- "XY"
      rows <- which(!empty & d != "XY")
      .warn_classed("spatialkit_zm_dropped",
                    paste0("coerce_to_points(): the points of %d of the %d ",
                           "geometries of `x` have Z or M coordinates and those ",
                           "of others do not (GEOS takes the points of some ",
                           "geometry types in x and y), so Z and M are dropped ",
                           "and the points are returned in XY. Drop them with ",
                           "sf::st_zm() first to silence this."),
                    length(rows), length(d), data = list(rows = rows))
    }
    pts[empty] <- list(sf::st_point(rep(NA_real_, nchar(to)), dim = to))
    pts[!empty & d != to] <- lapply(pts[!empty & d != to], sf::st_zm,
                                    drop = TRUE, what = "ZM")
  }
  if (inherits(pts, "sfc")) pts else sf::st_sfc(pts, crs = crs)
}

#' Fast center points of per-feature bounding boxes
#'
#' @param x An sf object.
#' @return An sfc (POINT) vector.
#' @keywords internal
#' @noRd
.bbox_center_sfc <- function(x) {
  stopifnot(inherits(x, "sf"))
  pts <- lapply(sf::st_geometry(x), function(g) {
    bb <- sf::st_bbox(g)
    sf::st_point(unname(c((bb[["xmin"]] + bb[["xmax"]]) / 2,
                          (bb[["ymin"]] + bb[["ymax"]]) / 2)))
  })
  sf::st_sfc(pts, crs = sf::st_crs(x))
}


#' Drop the EMPTY parts of multi-part geometries
#'
#' Every call to [sf::st_point_on_surface()] in the package goes through this
#' first.  GEOS (3.12.1, which sf 1.0.x links) SEGFAULTS computing the
#' interior point of a non-empty geometry that holds an EMPTY line: a
#' MULTILINESTRING with an empty part beside a real one, or a
#' GEOMETRYCOLLECTION with an empty LINESTRING among its members.  The R
#' session is lost, not merely the call.  An empty POLYGON member does not
#' crash but is worse in its way: GEOS takes the interior point from the
#' highest dimension present, finds that dimension empty, and returns
#' POINT EMPTY for a geometry that has a line in it.
#'
#' An empty part adds no points to the geometry, so dropping it changes
#' nothing but those two failures.  A feature left with no parts is EMPTY as
#' a whole, which GEOS handles (it gives POINT EMPTY).  Features are never
#' removed, so the result stays aligned row for row with the input, and a
#' feature with no empty part is returned exactly as it was.
#'
#' @param x An sf or sfc object.
#' @return \code{x}, with the empty parts removed from MULTILINESTRING,
#'   MULTIPOLYGON and GEOMETRYCOLLECTION features (recursively for a
#'   collection's members).
#' @keywords internal
#' @noRd
.drop_empty_parts <- function(x) {
  if (inherits(x, "sf")) {
    g  <- sf::st_geometry(x)
    g2 <- .drop_empty_parts(g)
    return(if (identical(g2, g)) x else sf::st_set_geometry(x, g2))
  }
  multi <- c("MULTILINESTRING", "MULTIPOLYGON", "GEOMETRYCOLLECTION")
  idx   <- which(as.character(sf::st_geometry_type(x, by_geometry = TRUE)) %in% multi)
  # Points in an sfc_GEOMETRY column come back in sfc_POINT, whose
  # coordinates sf::st_coordinates() and sf::st_transform() read.
  if (!length(idx)) return(.typed_points(x))

  # Emptiness read off the structure, without a GEOS call per part: a matrix
  # with no rows (a LINESTRING or a ring; sf refuses NA in one), a POINT with
  # no coordinates, or a list with no non-empty element (a POLYGON's rings,
  # the parts of a multi-geometry, a collection's members).
  is_empty <- function(s) {
    if (is.list(s)) return(all(vapply(s, is_empty, logical(1))))
    length(s) == 0L || (!is.matrix(s) && all(is.na(s)))
  }
  has_empty <- function(s) {
    if (!inherits(s, multi)) return(FALSE)
    for (k in unclass(s)) if (is_empty(k) || has_empty(k)) return(TRUE)
    FALSE
  }
  strip <- function(s) {
    if (!inherits(s, multi)) return(s)
    kids <- unclass(s)
    if (inherits(s, "GEOMETRYCOLLECTION")) kids <- lapply(kids, strip)
    structure(kids[!vapply(kids, is_empty, logical(1))], class = class(s))
  }

  # Only features that hold an empty part are rebuilt; the rest, which is
  # nearly always all of them, are left exactly as they were.
  for (i in idx[vapply(unclass(x)[idx], has_empty, logical(1))])
    x[[i]] <- strip(x[[i]])
  x
}

#' Longitudes read across 180
#'
#' \code{.lon_span()}: the span of the first coordinate of each geometry,
#' over its finite values (0 for an empty one).  \code{.unwrap_lon()}: a
#' geometry with the first coordinates below 0 read from 180 to 360.
#' \code{.rewrap_lon()}: one with those above 180 read from -180 to 0.
#' \code{.wrap_lon()}: a point brought back into -180 to 180.
#' \code{.across_180()}: the geometries of a lon/lat layer, or of a layer
#' without a CRS read as degrees, that span more than 180 degrees of
#' longitude written as given and no more than 180 with their longitudes
#' read from 0 to 360, such as a polygon written across longitude 180 from
#' 179.5 to -179.5, or read from -180 to 180, such as one written across
#' longitude 0 from 359 to 1; with those geometries read so.  A geometry wider than
#' 180 degrees in both readings (one around a pole) is not among them.
#'
#' @param g An sfc.
#' @param s A geometry (sfg), or its unclassed list or matrix.
#' @param p A POINT.
#' @param assume_ll As for \code{.surface_points()}.
#' @return \code{.lon_span()}: a numeric vector, one element per geometry.
#'   \code{.across_180()}: a list with \code{rows}, the positions of those
#'   geometries in \code{g}, and \code{unwrapped}, an sfc without a CRS
#'   holding them in the reading that is narrow.
#' @keywords internal
#' @noRd
.lon_span <- function(g) {
  xs <- function(s)
    if (is.list(s)) unlist(lapply(s, xs), use.names = FALSE)
    else if (is.matrix(s)) s[, 1L] else s[1L]
  vapply(unclass(g), function(s) {
    x <- xs(s)
    x <- x[is.finite(x)]
    if (length(x)) max(x) - min(x) else 0
  }, numeric(1))
}

.unwrap_lon <- function(s) {
  if (is.list(s)) return(structure(lapply(unclass(s), .unwrap_lon), class = class(s)))
  if (is.matrix(s)) { s[, 1L] <- ifelse(s[, 1L] < 0, s[, 1L] + 360, s[, 1L]); return(s) }
  if (length(s) && isTRUE(s[1L] < 0)) s[1L] <- s[1L] + 360
  s
}

.rewrap_lon <- function(s) {
  if (is.list(s)) return(structure(lapply(unclass(s), .rewrap_lon), class = class(s)))
  if (is.matrix(s)) { s[, 1L] <- ifelse(s[, 1L] > 180, s[, 1L] - 360, s[, 1L]); return(s) }
  if (length(s) && isTRUE(s[1L] > 180)) s[1L] <- s[1L] - 360
  s
}

.wrap_lon <- function(p) {
  if (isTRUE(p[1L] > 180)) p[1L] <- p[1L] - 360
  p
}

.across_180 <- function(g, assume_ll = NULL) {
  none <- list(rows = integer(0), unwrapped = NULL)
  crs_given <- !is.na(sf::st_crs(g))
  if (!length(g) || (crs_given && !.is_longlat(g)) ||
      (!crs_given && is.null(assume_ll)))
    return(none)
  wide <- which(.lon_span(g) > 180)
  if (!length(wide)) return(none)
  if (!crs_given && !isTRUE(assume_ll())) return(none)
  un <- lapply(unclass(g[wide]), .unwrap_lon)
  # One written from 0 to 360 across longitude 0 (from 359 to 1) is narrow
  # with the longitudes above 180 read below 0 instead.
  still <- which(.lon_span(un) > 180)
  un[still] <- lapply(unclass(g[wide[still]]), .rewrap_lon)
  ok <- .lon_span(un) <= 180
  if (!any(ok)) return(none)
  list(rows = wide[ok], unwrapped = sf::st_sfc(un[ok]))
}

#' The frame of longitudes in which a layer across 180 lies in one piece
#'
#' s2 writes longitudes from -180 to 180 and reads each edge the short way
#' round, so the box read from the coordinates of a polygon from 175 to 185
#' runs from -175 to 175: every longitude but the polygon's.  sf draws points
#' and lays grids in that box.  A turn about the poles changes no distance,
#' area or great circle, so such a layer is turned to stand clear of 180
#' (\code{.turn_lon()}), worked on there, and the result turned back
#' (\code{.unturn_lon()}).
#'
#' 180 and -180 are one meridian, and s2 writes a vertex on it with either
#' sign (a ring from 180 to 190 as 180 and -170).  So a layer is across 180,
#' or its written box is not its extent, when a ring, its edges read the
#' short way, passes 180; when an edge as written is wider than 180 degrees
#' (175 to -180); when rings reach 180 from both sides (a polygon cut there),
#' within 0.001 degrees, as Natural Earth cuts at 179.99999; or when its
#' longitudes as written span more than 360 degrees (-170 beside 200).
#'
#' @param g An sfc of polygons in a geographic CRS.
#' @param off The longitude that is turned to 0.
#' @param given The layer as it was before its repair.
#' @return \code{.lon_frame()}: \code{NULL} for a layer that is not across
#'   180, or that has no width when read so (a box from -180 to 180);
#'   otherwise a list with \code{off}, the longitude to turn to 0, 180
#'   wherever longitude 0 is clear of the layer, and \code{NA} where the
#'   layer leaves no longitude clear (round the globe or a pole); and
#'   \code{width}, the degrees of longitude it spans.
#'   \code{.turn_lon()}: the polygons of \code{g}, one per element, so two
#'   parts cut at 180 are features that share an edge, which s2 joins.
#'   \code{.globe_box()}: the box of a layer whose \code{off} is \code{NA}:
#'   all longitudes, and each pole the layer holds.
#'   \code{.unturn_lon()}: \code{g} with longitudes from -180 to 180.  Only
#'   a polygon across 180 has vertices on both sides (179.5 to -179.5).
#' @keywords internal
#' @noRd
.lon_frame <- function(g) {
  rings <- function(s) if (is.matrix(s)) list(s[, 1L])
                       else if (is.list(s)) unlist(lapply(unclass(s), rings), recursive = FALSE)
  x <- unlist(lapply(unclass(sf::st_geometry(g)), rings), recursive = FALSE)
  x <- x[vapply(x, function(v) length(v) > 1L && all(is.finite(v)), logical(1))]
  if (!length(x)) return(NULL)
  eps <- 1e-9
  arc <- vapply(x, function(v) {
    d <- diff(v)
    k <- round(d / 360)
    u <- v[1L] + c(0, cumsum(d - 360 * k))
    c(min(u), max(u), abs(u[length(u)] - u[1L]) < 1, any(k != 0))
  }, numeric(4))
  lo <- arc[1L, ]; hi <- arc[2L, ]
  passes <- any(ceiling((lo + eps - 180) / 360) * 360 + 180 < hi - eps)
  at_180 <- function(v) any(abs(v %% 360 - 180) <= 1e-3 + eps)
  cut    <- at_180(hi) && at_180(lo)
  long   <- any(arc[4L, ] == 1) || diff(range(unlist(x))) > 360 + eps
  # A ring that does not come back to its own longitude goes round a pole.
  round  <- any(arc[3L, ] == 0)
  if (!passes && !cut && !long && !round) return(NULL)
  none <- list(off = NA_real_, width = 360)
  if (round || any(hi - lo >= 360)) return(none)
  # The longitudes no ring covers, read on the circle from the start of the
  # first arc.
  from <- lo %% 360
  o    <- order(from)
  from <- from[o]
  to   <- cummax(from + (hi - lo)[o])
  # An arc that runs past the start covers the first ones too.
  to   <- pmax(to, max(to) - 360)
  gap  <- c(from[-1L], from[1L] + 360) - to
  k    <- which.max(gap)
  if (gap[k] <= 1e-6) return(none)
  width <- 360 - gap[k]
  if (width <= eps) return(NULL)
  clear0 <- any(vapply(c(0, 360, 720), function(z)
    any(z > to + eps & z < c(from[-1L], from[1L] + 360) - eps), logical(1)))
  list(off = if (clear0) 180 else (to[k] + gap[k] / 2 + 180) %% 360, width = width)
}

.turn_lon <- function(g, off) {
  g <- suppressWarnings(sf::st_cast(
    sf::st_collection_extract(sf::st_geometry(g), "POLYGON", warn = FALSE), "POLYGON"))
  turn <- function(s) {
    if (is.list(s)) return(structure(lapply(unclass(s), turn), class = class(s)))
    d <- s[, 1L] - off
    s[, 1L] <- d - 360 * floor((d + 180) / 360)
    s
  }
  sf::st_sfc(lapply(unclass(g), turn), crs = sf::st_crs(g))
}

.globe_box <- function(g, given = g) {
  bb  <- sf::st_bbox(g)
  bb[c("xmin", "xmax")] <- c(-180, 180)
  # s2 leaves out the vertices at a pole the polygons hold.  A band given from
  # -180 to 180 holds none as written, but s2 reads it as the ground beyond
  # it, so a pole counts when a ring as given goes round it or reaches it.
  xy <- function(s) if (is.matrix(s)) list(s[, 1:2, drop = FALSE])
                    else if (is.list(s)) unlist(lapply(unclass(s), xy), recursive = FALSE)
  rings <- unlist(lapply(unclass(sf::st_geometry(given)), xy), recursive = FALSE)
  goes_round <- any(vapply(rings, function(r) {
    d <- diff(r[, 1L])
    isTRUE(abs(sum(d - 360 * round(d / 360))) >= 1)
  }, logical(1)))
  lat <- unlist(lapply(rings, function(r) r[, 2L]))
  at <- sf::st_sfc(sf::st_point(c(0, -90)), sf::st_point(c(0, 90)), crs = sf::st_crs(g))
  pole <- lengths(suppressMessages(sf::st_intersects(at, sf::st_geometry(g)))) > 0L
  if (pole[1L] && (goes_round || any(lat <= -90 + 1e-9, na.rm = TRUE))) bb[["ymin"]] <- -90
  if (pole[2L] && (goes_round || any(lat >= 90 - 1e-9, na.rm = TRUE))) bb[["ymax"]] <- 90
  bb
}

.unturn_lon <- function(g, off) {
  back <- function(s) {
    if (inherits(s, c("MULTIPOLYGON", "GEOMETRYCOLLECTION")))
      return(structure(lapply(unclass(s), function(p)
        if (inherits(p, "sfg")) back(p) else unclass(back(sf::st_polygon(p)))),
        class = class(s)))
    if (!length(s)) return(s)
    # On its own side of 180 when it lies wholly there; vertex by vertex
    # otherwise.
    lon <- function(m) if (is.matrix(m)) m[, 1L] else m[1L]
    r <- range(if (is.list(s)) lapply(s, lon) else lon(s)) + off
    k <- 360 * round(sum(r) / 720)
    wrap <- function(m) {
      v <- lon(m) + off - k
      v <- ifelse(v > 180, v - 360, ifelse(v < -180, v + 360, v))
      if (is.matrix(m)) m[, 1L] <- v else m[1L] <- v
      m
    }
    if (is.list(s)) structure(lapply(unclass(s), wrap), class = class(s)) else wrap(s)
  }
  sf::st_sfc(lapply(unclass(sf::st_geometry(g)), back), crs = sf::st_crs(g))
}

#' Warn that rows of a layer without a CRS were read as EPSG:4326 across 180
#'
#' @param rows The rows of `x` that reading moves.
#' @param given What each row is given, for one row and for several.
#' @keywords internal
#' @noRd
.warn_crsless_across_180 <- function(rows, given) {
  one <- length(rows) == 1L
  .warn_and_log(
    paste0("coerce_to_points(): `x` has no CRS and its coordinates look ",
           "like lon/lat, so %s of `x`, which %s more than 180 degrees ",
           "of longitude, %s read as EPSG:4326 and given %s. Set the CRS of ",
           "`x` explicitly to say how to read it."),
    .rows_text(rows), if (one) "spans" else "span",
    if (one) "is" else "are", if (one) given[[1L]] else given[[2L]])
}

#' Points on the surface of geometries, read the same way by every caller
#'
#' GEOS's interior point of each geometry, after \code{.drop_empty_parts()}.
#' GEOS reads a geometry in longitude and latitude on the plane in degrees,
#' under either s2 setting, and sf warns "st_point_on_surface may not give
#' correct results for longitude/latitude data" for every such layer.  That
#' warning is not passed on: the point lies on the geometry read on the
#' plane in degrees, the reading \code{coerce_to_points()} states (on the
#' sphere too when its edges are short).  A geometry that spans more than
#' 180 degrees of longitude (a polygon written across longitude 180, from
#' 179.5 to -179.5) GEOS reads the long way round the globe, and its point
#' lay about 12,000 km from it.  For those rows the point is tested on the
#' geometry read on the sphere with s2.  A point that does not lie on it is
#' taken again with the longitudes below 0 read from 180 to 360, and brought
#' back into -180 to 180; a row whose point lies on it neither way, or that
#' s2 cannot read, keeps GEOS's point and is listed in \code{off}.  Every
#' other row gets GEOS's point, to the bit.
#'
#' A layer without a CRS is read so only when \code{assume_ll()} says its
#' coordinates are taken for degrees (\code{coerce_to_points()} passes the
#' test \code{ensure_projected()} applies, \code{.looks_like_lonlat()}); the
#' test is called only when some row spans more than 180 units.  The rows
#' are then read as EPSG:4326, and the points keep the layer's missing CRS.
#'
#' @param g An sfc.
#' @param assume_ll \code{NULL}, or a function of no argument that returns
#'   \code{TRUE} when \code{g} has no CRS and is to be read as EPSG:4326.
#' @return A list: \code{points}, an sfc of POINTs row for row with
#'   \code{g}; \code{off}, the rows whose point is not known to lie on
#'   their geometry; \code{moved}, the rows whose point was taken again with
#'   the longitudes read from 0 to 360.
#' @keywords internal
#' @noRd
.surface_points <- function(g, assume_ll = NULL) {
  g   <- .drop_empty_parts(g)
  pos <- withCallingHandlers(
    sf::st_point_on_surface(g),
    warning = function(w)
      if (grepl("st_point_on_surface may not give correct results",
                conditionMessage(w), fixed = TRUE))
        invokeRestart("muffleWarning"))
  off <- integer(0)
  none <- list(points = pos, off = off, moved = integer(0))
  crs_given <- !is.na(sf::st_crs(g))
  # .is_longlat() reads the CRS alone: sf::st_is_longlat() of the geometries
  # warns "bounding box has potentially an invalid value range for longlat
  # data" in sf's words when a latitude lies beyond 90.
  if (!length(g) || (crs_given && !.is_longlat(g)) ||
      (!crs_given && is.null(assume_ll)))
    return(none)
  wide <- which(.lon_span(g) > 180)
  if (!length(wide)) return(none)
  if (!crs_given && !isTRUE(assume_ll())) return(none)
  # Whether point i of `p` lies on geometry i of `s`, read on the sphere;
  # NA where s2 cannot read the geometry.  A layer without a CRS is read in
  # EPSG:4326 (see assume_ll).
  ll <- function(s) if (crs_given) s else sf::st_set_crs(s, 4326)
  on_own <- function(p, s) {
    p <- ll(p); s <- ll(s)
    vapply(seq_along(s), function(i) tryCatch(
      .with_s2(suppressMessages(lengths(sf::st_intersects(p[i], s[i])) > 0L)),
      error = function(e) NA), logical(1))
  }
  redo <- wide[!on_own(pos[wide], g[wide]) %in% TRUE]
  if (!length(redo)) return(none)
  # From 0 to 360, or, for a row that is no narrower so (one written from
  # 359 to 1 across longitude 0), from -180 to 180.
  un    <- lapply(unclass(g[redo]), .unwrap_lon)
  still <- which(.lon_span(un) > 180)
  un[still] <- lapply(unclass(g[redo[still]]), function(s) {
    r <- .rewrap_lon(s)
    if (.lon_span(list(r)) <= 180) r else .unwrap_lon(s)
  })
  alt <- sf::st_point_on_surface(sf::st_sfc(un))
  alt <- sf::st_sfc(lapply(unclass(alt), .wrap_lon), crs = sf::st_crs(g))
  took <- on_own(alt, g[redo]) %in% TRUE
  if (any(took)) pos[redo[took]] <- alt[took]
  list(points = pos, off = redo[!took], moved = redo[took])
}

#' Planar lengths and midpoints of lines, in the unit of their CRS
#'
#' \code{sf::st_length()} gives a projected line's length in its CRS's unit
#' when sf can name that unit (\code{st_crs()$ud_unit}), and in metres when
#' it cannot and the CRS carries a \code{+to_meter} (a unit of 1000 km, or
#' of 3.28 m).  \code{sf::st_line_sample()} hands that length to GDAL as a
#' distance along the line in the CRS's unit, so a line in a unit of 2 m got
#' its "midpoint" at its end, and one in a unit of 0.5 m a quarter of the way
#' along.  Both are taken here with the CRS set aside, so GEOS measures and
#' GDAL samples the planar line in the CRS's own unit, and the CRS is put
#' back on the points.  Lines in metres, in a named unit or with no CRS get
#' the numbers \code{sf::st_length()} and \code{sf::st_line_sample()} give
#' them, to the bit.
#'
#' @param x An sfc of non-empty LINESTRINGs in a projected CRS or none.
#' @return \code{.planar_line_lengths()}: a plain numeric vector, one length
#'   per line.  \code{.planar_line_midpoints()}: an sfc of POINTs in the CRS
#'   of \code{x}, one per line.
#' @keywords internal
#' @noRd
.planar_line_lengths <- function(x) {
  if (.is_longlat(x)) stop(".planar_line_lengths(): lines in degrees.", call. = FALSE)
  as.numeric(sf::st_length(sf::st_set_crs(x, NA)))
}

# The midpoints of .planar_line_lengths(): see there.
.planar_line_midpoints <- function(x) {
  if (.is_longlat(x)) stop(".planar_line_midpoints(): lines in degrees.", call. = FALSE)
  mp <- sf::st_line_sample(sf::st_set_crs(x, NA), sample = 0.5)
  sf::st_set_crs(sf::st_cast(mp, "POINT"), sf::st_crs(x))
}

# -----------------------------------------------------------------------------
# Point Coercion
# -----------------------------------------------------------------------------

#' Reduce each geometry to one representative point
#'
#' Replaces the geometry of each row of an sf object with a point, by the
#' rule `mode` names.  The result has one row per row of `x`, in the same
#' order.
#'
#' @section Modes:
#' \describe{
#'   \item{`"auto"` (default)}{POINT rows are kept.  POLYGON and MULTIPOLYGON
#'     rows get a point on the surface.  A LINESTRING gets its midpoint, and
#'     a MULTILINESTRING the midpoint of its longest part (see "Lines").
#'     MULTIPOINT rows and rows of other types, such as geometry
#'     collections, get their centroid.}
#'   \item{`"centroid"`}{The centroid of every row.}
#'   \item{`"point_on_surface"` (alias `"surface"`)}{A point that lies on
#'     each geometry, taken with GEOS.}
#'   \item{`"line_midpoint"`}{The midpoint of each LINESTRING, taken in a
#'     temporary projection (with `tmp_project = FALSE` on lon/lat data, its
#'     centroid).  Rows of other types (points, polygons and their MULTI
#'     forms) get their centroid.  A MULTILINESTRING or GEOMETRYCOLLECTION
#'     row is an error: cast it to LINESTRING first, or use `"auto"`, which
#'     takes the midpoint of a MULTILINESTRING's longest part.}
#'   \item{`"bbox_center"`}{The centre of each row's bounding box.}
#' }
#'
#' @section Empty geometries and rows without a location:
#' An empty geometry of any type, lines included, becomes an empty POINT in
#' its own row; [prep_model_data()] and [make_folds()] then drop such rows,
#' as they drop any other empty geometry.  An empty part inside a non-empty
#' feature is ignored, so the feature gets the point its other parts give.
#'
#' A geometry with no location (see [spatialkit-geometry], "Rows without a
#' location") gets an empty POINT in every mode, as an empty geometry does.
#' So does a geometry of a layer in a geographic CRS with a vertex at a
#' latitude beyond 90 degrees, and a warning of class
#' `spatialkit_lat_beyond_90` gives its rows of `x` (`rows`).
#'
#' @section Lines:
#' Modes `"auto"` and `"line_midpoint"` take the midpoint of a line in a
#' temporary projection (`tmp_project`), the one [ensure_projected()]
#' chooses for the lines.  A line that projection returns empty or without
#' some of its vertices is not sampled: the call stops with an error of
#' class `spatialkit_features_degenerate` (see "Errors").
#'
#' In mode `"auto"` a MULTILINESTRING gets the midpoint of its longest part.
#' When several parts share the greatest length (to one part in ten
#' million, measured in the projection used), their midpoints are taken
#' and the one lowest in x, then in y, is kept, so the point does not depend
#' on the order in which the feature lists its parts.  x values within one
#' part in ten million of the diagonal of the midpoints' bounding box count
#' as one, so y decides between midpoints whose x differ only in their last
#' bits, and the point does not move with the origin of the coordinates.
#'
#' @section Longitude and latitude:
#' Modes `"auto"` (for polygons) and `"point_on_surface"` take the point
#' with GEOS, which reads a layer in longitude and latitude on the plane in
#' degrees, under either [sf::sf_use_s2()] setting. sf's warning that such a
#' point "may not give correct results for longitude/latitude data" is not
#' passed on. A polygon that spans more than 180 degrees of longitude (one
#' written across longitude 180, from 179.5 to -179.5) GEOS reads the long
#' way round the globe, so its point is tested on the polygon read on the
#' sphere with s2; when it does not lie on it, the point is taken again
#' with the longitudes below 0 read from 180 to 360, and brought back into
#' -180 to 180. One written across longitude 0 from 359 to 1 is read with
#' the longitudes above 180 below 0 instead, here and below. A polygon whose point lies on it neither way, or that s2
#' cannot read, keeps GEOS's point, and a warning of class
#' `spatialkit_surface_point_off` gives its rows of `x` (`rows`). When `x`
#' has no CRS and the lon/lat test of [ensure_projected()] takes its
#' coordinates for degrees, its polygons that span more than 180 units are
#' read so too, as EPSG:4326, and a warning names the rows whose point that
#' reading moves; the points keep the missing CRS.
#'
#' Mode `"bbox_center"`, and the centroids that GEOS takes on the plane in
#' degrees (a lon/lat layer with s2 off) under `"centroid"`, for the rows
#' other than LINESTRINGs under `"line_midpoint"`, and for MULTIPOINTs and
#' collections under `"auto"`, read a geometry written across longitude 180
#' the same way: one that spans more than 180 degrees of longitude as
#' written, and no more than 180 with the longitudes below 0 read from 180
#' to 360, gets the centre of that box, or GEOS's centroid of the geometry
#' so read, brought back into -180 to 180. A layer without a CRS that the
#' lon/lat test takes for degrees is read so too, with the same warning. A
#' geometry wider than 180 degrees in both readings, such as one around a
#' pole, keeps the centre of its box on the plane, or GEOS's planar
#' centroid. The centroids s2 takes on the sphere are not changed.
#'
#' With s2 on, sf takes the centroids of a lon/lat layer with s2 (under
#' `"centroid"`, for the rows other than LINESTRINGs under
#' `"line_midpoint"`, and for collections under `"auto"`), and s2 refuses
#' some polygons GEOS accepts.  A polygon s2 refuses because a vertex
#' repeats the one before it, on its own or inside a collection, gets the
#' centroid of the same ring without the repeat; the ring's points are
#' unchanged.  A polygon s2 refuses for another reason (edges that cross, a
#' figure eight) is an error (see "Errors").  With s2 off, the centroids
#' are GEOS's, planar in degrees.
#'
#' @section Z and M coordinates:
#' A layer whose geometries do not all have the same dimensions (XY beside
#' XYZ or XYM, as `rbind()` of an XY and an XYZ layer gives) is read in x
#' and y, and its points come back in XY with a warning of class
#' `spatialkit_zm_dropped` whose `rows` are the rows that carried Z or M
#' (see [spatialkit-geometry], "Mixed dimensions, Z and M").  A layer in one
#' dimension, XY or XYZ throughout, is read as it is, and so is a layer
#' whose only geometries of another dimension than the first are empty and
#' not points.
#'
#' The points of one layer have one dimension, with one exception, for M,
#' given at the end of this section.  In a layer XYZ
#' throughout, a POINT kept under `"auto"` and the midpoint of a line have a
#' Z, and the points of polygons, multipoints and collections are XY.  When
#' `x` gives points of both kinds, they all come back in XY, with a warning
#' of the same class whose `rows` are the rows whose point had a Z.
#'
#' GEOS does not read M coordinates.  When the mode reduces a geometry that
#' carries M (XYM or XYZM) to a point (any such geometry under
#' `"centroid"`, `"point_on_surface"` and `"line_midpoint"`, any that is
#' not a POINT under `"auto"`), the layer is reduced in x and y: Z and M
#' are dropped from every geometry, the points come back in XY, and a
#' warning of class `spatialkit_zm_dropped` says so, with the rows whose
#' geometry carries M as its `rows`.  Empty geometries are not counted.  A
#' POINT layer that carries M is returned as it is under `"auto"`.  Mode
#' `"bbox_center"` reads the box of each geometry and gives XY points for
#' any layer, with no warning about Z or M.
#'
#' The exception: under `"auto"`, POINT rows that carry M keep it beside an
#' empty geometry of another type, whose point is an empty one in XY.  The
#' points of such a layer mix dimensions, without a warning, so
#' `sf::st_coordinates()` and `sf::st_distance()` can misread them and
#' `sf::st_transform()` can stop.  Pass `sf::st_zm(x)`, or leave the empty
#' rows out, before using the points.
#'
#' @section Errors:
#' Each of these is an error of class `spatialkit_features_degenerate` that
#' gives the rows of `x` (`rows` on the condition):
#' \describe{
#'   \item{A polygon s2 refuses}{In longitude and latitude with s2 on, a
#'     polygon whose centroid s2 cannot take even without its repeated
#'     vertices.  The message quotes s2 and says to transform `x` to a
#'     projected CRS or to use another `mode`.}
#'   \item{A centroid outside its feature}{GEOS, which takes the centroids
#'     in a projected CRS, without a CRS, and in degrees with s2 off,
#'     weights each part of a ring by its signed area.  Where the edges of a
#'     ring cross (a bowtie), or a hole lies outside its shell, parts of the
#'     feature count with opposite signs, and the point can lie far outside
#'     the feature.  A centroid outside the bounding box of a feature GEOS
#'     reports invalid is refused: the condition carries
#'     `site = "geos_centroid"` and GEOS's reason for each row
#'     (`reasons`), and the message says to pass
#'     `mode = "point_on_surface"` or to repair the features with
#'     [sf::st_make_valid()].  A centroid inside the box is returned as GEOS
#'     gives it.}
#'   \item{A line the temporary projection cannot place}{A line that the
#'     projection returns empty or without some of its vertices.  The
#'     condition carries `site = "projection"`, and the message says to pass
#'     `mode = "centroid"` or `tmp_project = FALSE`, which take the point in
#'     longitude and latitude, without the projection.}
#' }
#' The functions that reduce a layer they are given to points this way
#' ([prep_model_data()], [make_folds()], [fold_separation()],
#' [estimate_sac_range()], [resolution_profile()],
#' [determine_optimal_levels()], [cell_values_at()], [summarize_by_cell()],
#' [select_features_forward()], [compare_models_cv()],
#' [area_of_applicability()], [predict_surface()]) raise each of these
#' errors in their own name, with the same class and fields, naming their
#' argument and its rows.  [spatialkit-conditions] lists every class.
#'
#' @param x An sf object.
#' @param mode How each geometry becomes a point: `"auto"` (default),
#'   `"centroid"`, `"point_on_surface"`, `"surface"` (an alias for
#'   `"point_on_surface"`), `"line_midpoint"` or `"bbox_center"`.  See
#'   "Modes".
#' @param tmp_project Logical; take line midpoints in a temporary
#'   projection.  Default `TRUE`.  With `FALSE`, lines in longitude and
#'   latitude get their centroid.  When `x` has no CRS and the lon/lat test
#'   of [ensure_projected()] takes its coordinates for degrees, the temporary
#'   projection reads them as EPSG:4326 (with a warning), and the midpoints
#'   returned are geodesic ones brought back to the input's numbers, not
#'   planar midpoints.  Set the CRS, or pass `tmp_project = FALSE`, for
#'   planar data.  The test reads all of `x`, and is not run on a layer whose
#'   `crs_assumed` attribute is `"none"` (see [ensure_projected()]), which
#'   is read as planar in every mode.
#' @return An sf object with its geometry reduced to POINTs, row for row
#'   with `x`; an empty input geometry gives an empty POINT.
#' @family data preparation
#' @seealso [spatialkit-geometry] for how input geometry and CRSs are read.
#' @examples
#' library(sf)
#' poly <- st_sf(
#'   id = 1,
#'   geometry = st_sfc(st_polygon(list(rbind(
#'     c(0, 0), c(2, 0), c(2, 2), c(0, 2), c(0, 0)
#'   ))), crs = 32632)
#' )
#' coerce_to_points(poly, "auto")  # a point on the polygon's surface
#' @export
coerce_to_points <- function(
    x,
    mode = c("auto", "centroid", "point_on_surface", "surface",
             "line_midpoint", "bbox_center"),
    tmp_project = TRUE
) {
  stopifnot(inherits(x, "sf"))
  mode <- match.arg(mode)
  if (identical(mode, "surface")) mode <- "point_on_surface"
  if (nrow(x) == 0L) return(x)

  crs <- sf::st_crs(x)

  # A geometry of any type with a coordinate that is not finite (NA, NaN,
  # Inf) or lies beyond .POOL_XY_MAX has no location, and is emptied before
  # the mode reads it, so it gets an EMPTY POINT in every mode.  Only lines
  # were read so: a polygon with such a vertex got a ring vertex under
  # "auto" and "point_on_surface", (Inf, y) or (5e199, y) under
  # "bbox_center", and (Inf, y) under "centroid" at 1e200.  So is a
  # geometry of a layer in a geographic CRS with a vertex at a latitude
  # beyond 90 degrees, which is no place on the Earth, and the warning of
  # class spatialkit_lat_beyond_90 names its rows: the box centre of a
  # square at 35 N with one vertex at 95 was put at 65 N without a word, and
  # the other modes passed on sf's bare "bounding box has potentially an
  # invalid value range for longlat data".
  far <- .beyond_pole_rows(x)
  x <- .empty_unlocated(x, lat = TRUE)
  .warn_beyond_pole(far, nrow(x), "coerce_to_points", "x",
                    c("it has no location and gets an EMPTY POINT",
                      "they have no location and get an EMPTY POINT"))

  # A layer without a CRS is read as degrees across longitude 180 only when
  # the test ensure_projected() applies takes it for lon/lat; the test is
  # run only when some row spans more than 180 units (.across_180()) or a
  # line is projected for its midpoint, and once: every step reads the one
  # answer for the whole layer.  A layer ensure_projected() or a predict()
  # method marked "none" is not in degrees, as ensure_projected() reads it:
  # a few rows of a planar layer, tested alone, were read as degrees.
  layer_ll  <- NULL
  planar    <- identical(attr(x, "crs_assumed"), "none")
  assume_ll <- if (is.na(crs)) function() {
    if (planar) return(FALSE)
    if (is.null(layer_ll)) layer_ll <<- .looks_like_lonlat(x)
    isTRUE(layer_ll$lonlat)
  }

  # -- bbox_center ---
  # Read geometry by geometry, so a layer that mixes dimensions gives the
  # boxes of its rows; the points are XY whatever the input.  A geometry
  # written across longitude 180 (from 179.5 to -179.5) has a box that spans
  # the globe on the plane, and its centre lay near longitude 0, about
  # 17,600 km from it at latitude 10, without a word.  Such a row of a
  # lon/lat layer, or of a layer without a CRS read as degrees, gets the
  # centre of its box with the longitudes below 0 read from 180 to 360,
  # brought back into -180 to 180, when that box spans no more than 180
  # degrees (.across_180()), as the points on the surface are read.
  if (mode == "bbox_center") {
    pts <- .bbox_center_sfc(x)
    am  <- .across_180(sf::st_geometry(x), assume_ll)
    if (length(am$rows)) {
      pts[am$rows] <- sf::st_sfc(lapply(am$unwrapped, function(s) {
        bb <- sf::st_bbox(s)
        .wrap_lon(sf::st_point(unname(c((bb[["xmin"]] + bb[["xmax"]]) / 2,
                                        (bb[["ymin"]] + bb[["ymax"]]) / 2))))
      }), crs = crs)
      if (is.na(crs))
        .warn_crsless_across_180(am$rows,
                                 c("the centre of its box read across longitude 180",
                                   "the centres of their boxes read across longitude 180"))
    }
    return(sf::st_set_geometry(x, pts))
  }

  # A layer that mixes XY and XYZ (or XYM) geometries is read in x and y:
  # sf hands GEOS and s2 every geometry in the dimension of the first, so an
  # XYZ ring among XY rows (or the reverse) stopped GEOS or was read as a
  # ring of other points, and st_transform() of the lines stopped with "OGR
  # error".  The points come back in XY, with the warning of class
  # spatialkit_zm_dropped.  A layer whose geometry types each keep one
  # dimension (XY polygons beside a POINT Z) is read in x and y too: the
  # types are read apart below, but the points would come back mixed.  The
  # warning therefore says what is done, not that the layer was misread.  A
  # layer in one dimension takes the path below as it did, and so does one
  # whose only geometries of another dimension than the first are empty and
  # not points (see .xy_if_mixed_warn()).
  x <- .xy_if_mixed_warn(x, "coerce_to_points", "x",
                         why = paste0("so it is read in x and y: Z and M are ",
                                      "dropped and the points are returned ",
                                      "in XY"))
  # GEOS does not read M: its centroid, interior point and the rest stopped
  # with sf's "GEOS does not support XYM or XYZM geometries" on a layer whose
  # geometries carry M.  When the mode reduces such a geometry to a point
  # (every one under "centroid", "point_on_surface" and "line_midpoint",
  # every one that is not a POINT under "auto"), Z and M are dropped from
  # the whole layer and the points come back in XY, with the warning of
  # class spatialkit_zm_dropped.  GEOS's points of a POLYGON Z are XY too,
  # so no measure is lost that a point could carry.  POINT rows under
  # "auto" are returned as they are, with their M.  Empty geometries hold no
  # coordinates and are not counted; when they are the only ones the mode
  # reduces that carry M, Z and M are dropped from them alone, without a
  # word, since GEOS refuses an empty XYM polygon too.
  x <- .xy_if_reduced_m(x, mode)
  g <- sf::st_geometry(x)

  # Centroids of the rows `rows` (positions in g; sub is g[rows]).  On
  # lon/lat input with s2 on, s2 takes them, and a polygon s2 refuses
  # stopped the call with s2's bare message ("Loop 0 is not valid: Edge 1 is
  # degenerate (duplicate vertex)"), which names neither the row nor a way
  # on, even for a polygon GEOS accepts.  A polygon s2 refuses for a vertex
  # that repeats the one before it, also inside a collection, gets the
  # centroid of the same ring without the repeat (.s2_centroids()); a
  # collection was not retried, so under "auto" and "centroid" it stopped
  # the call.  One s2 refuses even then (crossing
  # edges, a figure eight) stops the call with the features' class, naming
  # its rows of `x`.  It is not repaired: its centroid would be that of
  # another shape.  The message offers mode "auto" only when every row
  # refused is a POLYGON or MULTIPOLYGON, which "auto" reduces with a point
  # on the surface; "auto" takes the centroid of a collection, through this
  # function, and refuses the same row again.  The case is kept on the
  # condition (auto_helps) for the callers that raise it again.
  centroids_of <- function(sub, rows) {
    sc <- .s2_centroids(sub, split = FALSE)
    if (length(sc$refused)) {
      bad  <- rows[sc$refused]
      why  <- .s2_refused_rows(sub[sc$refused])
      auto_helps <- all(as.character(sf::st_geometry_type(
        sub[sc$refused], by_geometry = TRUE)) %in% c("POLYGON", "MULTIPOLYGON"))
      .raise_cells_degenerate(
        sc$error, bad,
        if (!is.null(why) && length(why$reasons) == length(bad)) why$reasons
        else rep(conditionMessage(sc$error), length(bad)),
        length(g), "coerce_to_points", "`x`", "sf::st_centroid()",
        "call coerce_to_points() again; the centroids are then taken in that CRS",
        of = sprintf("the %d features of `x`", length(g)), kind = "features",
        more = if (mode == "auto" || !auto_helps)
          "Or pass mode = \"point_on_surface\", which takes a point on each geometry with GEOS."
        else
          "Or pass mode = \"auto\", which takes a point on the surface of each polygon with GEOS.",
        auto_helps = auto_helps)
    }
    # A centroid GEOS puts outside its feature (a ring whose edges cross,
    # a hole outside its shell) is refused, naming its rows of `x`; it was
    # returned without a word, for a bowtie over 33,000 km away.
    off <- .centroids_off_box(sub, sc$points)
    if (length(off$at))
      .raise_centroids_off(
        rows[off$at], off$reasons, length(g), "coerce_to_points", "`x`",
        paste0("Pass mode = \"point_on_surface\", which takes a point on each geometry ",
               "with GEOS, or repair the features with sf::st_make_valid() and call ",
               "coerce_to_points() again."))
    # GEOS takes the centroid on the plane in degrees (a lon/lat layer with
    # s2 off, a layer without a CRS read as degrees), so a geometry written
    # across longitude 180 got its centroid near longitude 0, about 17,600
    # km from it at latitude 10, without a word.  Such a row gets GEOS's
    # centroid of the geometry with the longitudes below 0 read from 180 to
    # 360, brought back into -180 to 180, when it spans no more than 180
    # degrees so (.across_180()).  s2 takes the centroid on the sphere, and
    # its points are kept.
    pts <- sc$points
    if (is.na(crs) || !isTRUE(sf::sf_use_s2())) {
      am <- .across_180(sub, assume_ll)
      if (length(am$rows)) {
        pts[am$rows] <- sf::st_sfc(lapply(unclass(sf::st_centroid(am$unwrapped)), .wrap_lon),
                                   crs = crs)
        if (is.na(crs))
          .warn_crsless_across_180(rows[am$rows],
                                   c("its centroid read across longitude 180",
                                     "their centroids read across longitude 180"))
      }
    }
    pts
  }

  # Points on the surface of the rows `rows` (positions in g; sub is
  # g[rows]), with GEOS, planar in degrees on lon/lat input under either s2
  # setting.  sf's warning that such a point "may not give correct results
  # for longitude/latitude data" is not passed on: it reached the caller in
  # sf's words from every function but the summaries, which muffled it.  A
  # row that spans more than 180 degrees of longitude, whose point GEOS
  # took on the far side of the globe, gets the point of its ring with the
  # longitudes read from 0 to 360 (.surface_points()); one whose point lies
  # on it neither way is said, naming its rows of `x`.  A layer without a
  # CRS whose coordinates ensure_projected() takes for degrees is read the
  # same way, as EPSG:4326, and the rows that reading moves are said: the
  # callers that project such a layer read it as EPSG:4326, and a polygon
  # across 180 kept GEOS's point on the far side of the globe.
  surface_of <- function(sub, rows) {
    no_crs <- is.na(crs)
    sp <- .surface_points(sub, assume_ll = assume_ll)
    if (no_crs && length(sp$moved))
      .warn_crsless_across_180(rows[sp$moved],
                               c("a point on it read on the sphere",
                                 "a point on them read on the sphere"))
    if (length(sp$off)) {
      one <- length(sp$off) == 1L
      .warn_classed(
        "spatialkit_surface_point_off",
        paste0("coerce_to_points(): %s of `x` %s more than 180 degrees of ",
               "longitude, and the point GEOS takes on %s surface in degrees ",
               "does not lie on %s read on the sphere, or s2 cannot read %s to ",
               "tell. %s a projected CRS that holds %s and call ",
               "coerce_to_points() again."),
        .rows_text(rows[sp$off]), if (one) "spans" else "span",
        if (one) "its" else "their", if (one) "it" else "them",
        if (one) "it" else "them",
        if (no_crs) "Set the CRS of `x`, transform it to" else "Transform `x` to",
        if (one) "it" else "them",
        data = list(rows = rows[sp$off]))
    }
    sp$points
  }

  # -- direct ops ---
  # Not spherical-safe, whatever this heading used to say.  On lon/lat input
  # st_centroid() is spherical only while sf_use_s2() is TRUE: with it FALSE
  # it is planar in degrees (a box -120..-60 x 50..75 got a centre 155 km
  # from the s2 one) and its warning is suppressed here.  st_point_on_surface()
  # is GEOS, planar in degrees under either setting (see surface_of()).
  if (mode == "centroid") {
    return(sf::st_set_geometry(x, centroids_of(g, seq_along(g))))
  }
  if (mode == "point_on_surface") {
    # Empty parts dropped first: GEOS segfaults on an empty line inside a
    # non-empty feature (see .drop_empty_parts()).
    return(sf::st_set_geometry(x, .points_one_dim(surface_of(g, seq_along(g)), crs)))
  }

  is_ll <- .is_longlat(x)

  # Backstop for any other way the sampled count could diverge from the number
  # of LINESTRING rows being filled.
  .check_midpoint_alignment <- function(midps, idx_ls) {
    if (length(midps) == length(idx_ls)) return(invisible(NULL))
    stop(sprintf(
      paste0("coerce_to_points(): st_line_sample() returned %d midpoint(s) for ",
             "%d LINESTRING feature(s); the result would be misaligned."),
      length(midps), length(idx_ls)
    ), call. = FALSE)
  }

  # Midpoints of the LINESTRING rows `idx_ls`, one per row, batched: project
  # once, sample all, back-transform once.  An EMPTY line has no midpoint:
  # st_line_sample() yields an empty MULTIPOINT that st_cast(, "POINT")
  # silently drops (and in sf 1.0.x the call can segfault outright), so the
  # samples would no longer align 1:1 with the rows they are scattered back
  # into.  Empty rows never reach the sampler.  They get an EMPTY POINT, as an
  # empty polygon, point or collection already does, so the rows stay aligned
  # and prep_model_data() and make_folds() drop them like any empty geometry.
  # This used to be an error, which made a line layer with one null geometry
  # the only kind of layer those "drop empty rows" paths could not clean.
  # The temporary projection of the lines whose midpoints are taken, rows
  # `rows` of `x`.  A line it returns empty, without some of its vertices,
  # or with a coordinate that is not finite is refused, naming its rows of
  # `x`: st_line_sample() segfaults on an empty line, and a crash cannot be
  # caught.  LINESTRING (0 0, 180 0) in UTM zone 46 ended the R session.
  # ensure_projected()'s warning about such rows would name the rows of this
  # subset, so it is not given; the refusal names them.
  # Whether lines without a CRS are in degrees is what the test says of the
  # whole layer.  ensure_projected() tests what it is handed, the rows of one
  # line type: a short line beside a point at (1000, 1000) was read as
  # degrees on its own, and its midpoint lay off the middle of the line.
  projected_lines <- function(lines_sf, rows) {
    assumed <- NULL
    if (is.na(sf::st_crs(lines_sf)) &&
        !identical(assume_ll(), isTRUE(.looks_like_lonlat(lines_sf)$lonlat))) {
      if (assume_ll()) {
        bb <- layer_ll$bb
        .warn_and_log(
          paste0("coerce_to_points(): `x` has no CRS and its coordinates look like ",
                 "lon/lat (xmin=%.2f, xmax=%.2f, ymin=%.2f, ymax=%.2f), so its lines ",
                 "are read as EPSG:4326. Set the CRS of `x` explicitly to say how to ",
                 "read it."),
          bb[["xmin"]], bb[["xmax"]], bb[["ymin"]], bb[["ymax"]])
        sf::st_crs(lines_sf) <- 4326
        assumed <- "EPSG:4326"
      } else {
        attr(lines_sf, "crs_assumed") <- "none"
      }
    }
    done <- .answer_for_classed("spatialkit_rows_unplaced")
    proj <- tryCatch(ensure_projected(lines_sf), finally = done())
    bad  <- .rows_unplaced(lines_sf, proj)
    if (length(bad))
      .raise_unplaced_lines(
        rows[bad], length(g), "coerce_to_points", "`x`", .fold_crs_label(proj),
        paste0("Pass mode = \"centroid\", or tmp_project = FALSE, which take the ",
               "point in longitude and latitude, without the projection."))
    # What .back_to_input_crs() reads to return to degrees.
    if (!is.null(assumed)) attr(proj, "crs_assumed") <- assumed
    proj
  }

  # A line with a coordinate that is not finite or lies beyond .POOL_XY_MAX
  # has no location: it is read as an empty line, as elsewhere.  In lon/lat
  # the temporary projection emptied it, and st_line_sample() segfaulted on
  # the empty copy.
  .line_midpoints <- function(idx_ls) {
    res  <- rep(list(sf::st_point()), length(idx_ls))
    full <- which(!sf::st_is_empty(g[idx_ls]) & !.unlocated_features(g[idx_ls]))
    if (!length(full)) return(res)
    res[full] <- line_points(g[idx_ls[full]], idx_ls[full], function(proj) {
      midps <- .planar_line_midpoints(sf::st_geometry(proj))
      midps <- .back_to_input_crs(midps, proj, crs)
      .check_midpoint_alignment(midps, seq_len(nrow(proj)))
      as.list(midps)
    })
    res
  }

  # The longitudes and latitudes of a line, and two measures of it: whether
  # EPSG:3857 would move its midpoint by more than about 1% of its length (see
  # line_points()), and whether a chord between its ends would.
  lonlat_of <- function(l)
    if (is.list(l)) do.call(rbind, lapply(unclass(l), function(m) m[, 1:2, drop = FALSE]))
    else unclass(l)[, 1:2, drop = FALSE]
  is_long <- function(m, chord = FALSE) {
    if (is.null(m) || !nrow(m) || !all(is.finite(m))) return(FALSE)
    m   <- m * pi / 180
    lat <- min(max(abs(m[, 2L])), 1.55)
    diff(range(m[, 2L])) * tan(lat) > 0.08 ||
      (chord && diff(range(m[, 1L])) * sin(lat) > 0.08)
  }

  # Such a line with a vertex at least every degree: its edges are straight in
  # degrees, and in a projection the chord between two far vertices is not.
  follow_degrees <- function(l) {
    along <- function(m) {
      k <- nrow(m)
      if (is.null(k) || k < 2L) return(m)
      step <- m[-1L, , drop = FALSE] - m[-k, , drop = FALSE]
      n <- pmax(1, ceiling(sqrt(rowSums(step[, 1:2, drop = FALSE]^2))))
      i <- rep.int(seq_along(n), n)
      rbind(m[i, , drop = FALSE] + step[i, , drop = FALSE] * ((sequence(n) - 1) / n[i]),
            m[k, , drop = FALSE], deparse.level = 0)
    }
    at <- class(l)
    out <- if (is.list(l)) lapply(unclass(l), along) else along(unclass(l))
    structure(out, class = at)
  }

  # The points `reduce` takes of the lines `lines` (rows `rows` of `x`) in
  # their temporary projection.  A layer that covers the globe has no local
  # projection and gets EPSG:3857, which is cut at longitude 180: a line
  # written from 179.5 to -179.5 ran the other way round the globe there, and
  # its midpoint came out at longitude 0, without a word.  Such a row
  # (.across_180()) is projected about its own middle, with the others whose
  # middle is in the same 5 degree square: one projection takes 50 ms, and
  # one per line took 8 seconds over 150 lines.  So is a line whose midpoint
  # EPSG:3857 moves by more than about 1% of its length, which it does along
  # the meridian by (length in radians) x tan(latitude) / 8: that of (0, 0) to
  # (0, 60) came out at latitude 35.3.  Few lines are that long, so few need a
  # projection of their own.
  line_points <- function(lines, rows, reduce) {
    over <- integer(0)
    # is_ll first: assume_ll() reads a layer without a CRS alone.
    if (tmp_project && (is_ll || (is.na(crs) && isTRUE(assume_ll())))) {
      # A line across longitude 180 is measured and followed the short way
      # round (from 179.5 to 180.5).
      am   <- .across_180(lines, assume_ll)
      flat <- unclass(lines)
      flat[am$rows] <- unclass(am$unwrapped)
      attributes(flat) <- NULL
      ll   <- lapply(flat, lonlat_of)
      far  <- which(vapply(ll, is_long, logical(1), chord = TRUE))
      lines[far] <- lapply(flat[far], follow_degrees)
      # So is one written past 180 itself (179 to 181), which EPSG:3857 cuts.
      past <- vapply(ll, function(m) !is.null(m) && nrow(m) > 0L &&
        (any(m[, 1L] > 180) && any(m[, 1L] < 180) ||
           any(m[, 1L] < -180) && any(m[, 1L] > -180)), logical(1))
      over <- unique(c(am$rows, which(past | vapply(ll, is_long, logical(1)))))
    }
    sfd  <- sf::st_sf(geometry = lines)
    proj <- if (tmp_project) projected_lines(sfd, rows) else sfd
    pts  <- reduce(proj)
    if (tmp_project && is.null(attr(proj, "crs_choice"))) {
      # The first projection has said that the layer has no CRS.
      if (length(over) && is.na(sf::st_crs(sfd))) sf::st_crs(sfd) <- 4326
      square <- vapply(lines[over], function(l) {
        xy <- sf::st_coordinates(l)
        paste(floor(mean(range(xy[, 1L] %% 360)) / 5), floor(mean(range(xy[, 2L])) / 5))
      }, character(1))
      for (i in split(over, square)) {
        own <- projected_lines(sfd[i, ], rows[i])
        # What .back_to_input_crs() reads to return to degrees.
        attr(own, "crs_assumed") <- attr(proj, "crs_assumed")
        pts[i] <- reduce(own)
      }
    }
    pts
  }

  # The midpoint of the longest part of each MULTILINESTRING of `proj`, a
  # list of POINTs; an EMPTY POINT for one with no part that has a midpoint.
  #
  # st_cast() turns an EMPTY MULTILINESTRING into ONE empty LINESTRING, not
  # zero parts, and a MULTILINESTRING can also carry an empty part beside
  # real ones.  Either would reach st_line_sample(), which segfaults on an
  # empty line in sf 1.0.x and took the R session with it (the usual source:
  # a null geometry in a line layer, which GeoPackage and st_read()'s
  # promote_to_multi return as MULTILINESTRING EMPTY).  So the parts are read
  # off the structure, and those without a vertex are left out.  All parts of
  # the layer are measured, sampled and moved back in one call each: a call
  # per feature took 20 ms or more, minutes on a layer of 10,000 roads.
  longest_part_midpoints <- function(proj) {
    geom  <- sf::st_geometry(proj)
    res   <- rep(list(sf::st_point()), length(geom))
    mats  <- lapply(unclass(geom), function(s)
      Filter(function(m) is.matrix(m) && nrow(m) > 0L, unclass(s)))
    of    <- rep(seq_along(mats), lengths(mats))
    if (!length(of)) return(res)
    parts <- sf::st_sfc(lapply(unlist(mats, recursive = FALSE), sf::st_linestring),
                        crs = sf::st_crs(proj))
    lens  <- .planar_line_lengths(parts)
    # Parts of equal greatest length are all sampled, and the midpoint lowest
    # in x, then in y, is kept: which.max() alone took the first in the
    # feature's part order, so the same geometry with its parts listed the
    # other way round got another point.  Lengths within .TIE_TOL of the
    # greatest are equal: congruent parts differ in their last bits after a
    # shift of the origin.  So do midpoints of one x reached from other
    # coordinates, and x values within .TIE_TOL of the diagonal of the
    # midpoints' box are one column (.near_columns()), so y decides between
    # them.
    keep  <- which(lens >= stats::ave(lens, of, FUN = max) * (1 - .TIE_TOL))
    mp    <- .back_to_input_crs(.planar_line_midpoints(parts[keep]), proj, crs)
    .check_midpoint_alignment(mp, keep)
    for (k in split(seq_along(keep), of[keep])) {
      if (length(k) > 1L) {
        # The column of x, then y, then Z or M where the parts carry them,
        # then x.
        xy <- unname(as.data.frame(sf::st_coordinates(mp[k])))
        k  <- k[do.call(order, c(list(.near_columns(xy[[1L]], xy[[2L]])),
                                 xy[-1L], xy[1L]))[1L]]
      }
      res[[of[keep[k]]]] <- mp[[k]]
    }
    res
  }

  if (mode == "line_midpoint") {
    gtypes <- as.character(sf::st_geometry_type(g, by_geometry = TRUE))
    if (any(gtypes %in% c("MULTILINESTRING", "GEOMETRYCOLLECTION"))) {
      stop("coerce_to_points(): mode \"line_midpoint\" only supports LINESTRING; cast MULTILINESTRING first.", call. = FALSE)
    }
    idx_ls <- which(gtypes == "LINESTRING")
    idx_other <- which(gtypes != "LINESTRING")
    out <- vector("list", length(g))

    if (length(idx_ls)) {
      if (is_ll && !tmp_project) {
        out[idx_ls] <- as.list(centroids_of(g[idx_ls], idx_ls))
      } else {
        out[idx_ls] <- .line_midpoints(idx_ls)
      }
    }
    # Non-LINESTRING fallback to centroid
    if (length(idx_other)) {
      ctr <- centroids_of(g[idx_other], idx_other)
      out[idx_other] <- as.list(ctr)
    }
    return(sf::st_set_geometry(x, .points_one_dim(out, crs)))
  }

  # ---- mode == "auto" ----
  # Batch by geometry type for performance instead of per-feature loop
  g   <- sf::st_geometry(x)
  out <- vector("list", length(g))
  gtypes <- as.character(sf::st_geometry_type(g, by_geometry = TRUE))

  # --- POINT: passthrough ---
  idx_pt <- which(gtypes == "POINT")
  if (length(idx_pt)) out[idx_pt] <- as.list(g[idx_pt])

  # --- MULTIPOINT: centroid of sub-points ---
  idx_mpt <- which(gtypes == "MULTIPOINT")
  if (length(idx_mpt)) {
    out[idx_mpt] <- as.list(suppressWarnings(sf::st_centroid(g[idx_mpt])))
    # Where GEOS takes the centroid on the plane in degrees, a MULTIPOINT
    # written across longitude 180 is read as centroids_of() reads such a
    # row: its two points at 179.5 and -179.5 got a centroid at longitude
    # 0, about 17,700 km from either, without a word.
    if (is.na(crs) || !isTRUE(sf::sf_use_s2())) {
      am <- .across_180(g[idx_mpt], assume_ll)
      if (length(am$rows)) {
        out[idx_mpt[am$rows]] <- lapply(unclass(sf::st_centroid(am$unwrapped)), .wrap_lon)
        if (is.na(crs))
          .warn_crsless_across_180(idx_mpt[am$rows],
                                   c("its centroid read across longitude 180",
                                     "their centroids read across longitude 180"))
      }
    }
  }

  # --- POLYGON / MULTIPOLYGON: vectorized point_on_surface ---
  idx_poly <- which(gtypes %in% c("POLYGON", "MULTIPOLYGON"))
  if (length(idx_poly)) {
    pos <- surface_of(g[idx_poly], idx_poly)
    out[idx_poly] <- as.list(pos)
  }

  # --- LINESTRING: midpoint via line_sample (batched) ---
  idx_ls <- which(gtypes == "LINESTRING")
  if (length(idx_ls)) {
    if (is_ll && !tmp_project) {
      out[idx_ls] <- as.list(centroids_of(g[idx_ls], idx_ls))
    } else {
      out[idx_ls] <- .line_midpoints(idx_ls)
    }
  }

  # --- MULTILINESTRING: longest part midpoint (batched projection) ---
  idx_mls <- which(gtypes == "MULTILINESTRING")
  if (length(idx_mls)) {
    if (is_ll && !tmp_project) {
      out[idx_mls] <- as.list(centroids_of(g[idx_mls], idx_mls))
    } else {
      # Empty parts are stripped before anything else sees them (see
      # .drop_empty_parts()): how st_transform() and st_cast() treat an empty
      # part varies across sf, GDAL and GEOS versions -- on macOS builds a
      # feature holding one came back EMPTY as a whole, losing its real part.
      g_mls     <- .drop_empty_parts(g[idx_mls])
      # A located row the projection cannot place is refused, as for a
      # LINESTRING; it came back as an empty point.  A row without a
      # location comes back empty from the projection and gets an empty
      # point.
      out[idx_mls] <- line_points(g_mls, idx_mls, longest_part_midpoints)
    }
  }

  # --- Anything else: centroid fallback ---
  idx_other <- which(!gtypes %in% c("POINT", "MULTIPOINT", "POLYGON",
                                     "MULTIPOLYGON", "LINESTRING", "MULTILINESTRING"))
  if (length(idx_other)) {
    ctr <- centroids_of(g[idx_other], idx_other)
    out[idx_other] <- as.list(ctr)
  }

  sf::st_set_geometry(x, .points_one_dim(out, crs))
}
