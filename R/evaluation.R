# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

#' Filter a named argument list to only parameters accepted by a function
#' @keywords internal
#' @noRd
.filter_args <- function(fun, args_list) {
  fml <- try(formals(fun), silent = TRUE)
  if (inherits(fml, "try-error")) return(list())
  if ("..." %in% names(fml)) return(args_list)
  args_list[names(args_list) %in% names(fml)]
}


#' Merge caller-supplied extras onto compare_models_cv()'s base arguments
#'
#' `c(base, extra)` would produce two entries of the same name whenever an
#' extra collides with a base argument, and `do.call()` then fails with
#' "formal argument ... matched by multiple actual arguments".  A user passing
#' `rf_args = list(seed = 3)` hits this immediately, so extras replace base
#' entries by name instead of being appended alongside them.
#'
#' The four arguments that define *what is being compared* are protected: a
#' per-model override of the data, the response, the predictors or the folds
#' would silently make the models incomparable, which is the whole point of the
#' function.
#'
#' @param base Named list of arguments built by `compare_models_cv()`.
#' @param extra Named list supplied by the caller (`gwr_args` etc.).
#' @param arg_label Name of the caller-facing argument, for messages.
#' @return A named list with no duplicate names.
#' @keywords internal
#' @noRd
.merge_args <- function(base, extra, arg_label) {
  if (is.null(extra) || length(extra) == 0L) return(base)
  if (is.null(names(extra)) || any(!nzchar(names(extra))))
    stop(sprintf("compare_models_cv(): every element of `%s` must be named.",
                 arg_label), call. = FALSE)

  # Everything that DECIDES THE SPLIT is protected, not just `folds`.  The
  # documented guarantee is that every model is cross-validated on the same
  # folds, and with folds = NULL each cv_*() built its own from k, seed,
  # block_size, auto_range, boundary and pointize -- so a per-model block_size
  # or seed silently gave the models different splits and the comparison table
  # then ranked models scored on different data.  (compare_models_cv() now
  # builds one fold set up front when folds = NULL, so these would be ignored
  # in any case; saying so is better than ignoring them quietly.)
  # `metrics` too: a per-model scoring function would put numbers computed
  # differently into the same column of `overall`.
  protected <- c("data_sf", "response_var", "predictor_vars", "folds",
                 "k", "seed", "block_size", "auto_range", "boundary",
                 "pointize", "metrics")
  clash <- intersect(names(extra), protected)
  if (length(clash) > 0L) {
    warning(sprintf(
      paste0("compare_models_cv(): ignoring %s in `%s` -- these are set by ",
             "compare_models_cv() itself so that every model is scored on the ",
             "same data and the same folds."),
      paste(sQuote(clash), collapse = ", "), arg_label), call. = FALSE)
    extra <- extra[setdiff(names(extra), protected)]
  }
  utils::modifyList(base, extra)
}


#' Check whether a model backend is available
#' @keywords internal
#' @noRd
.model_available <- function(model_name) {
  switch(model_name,
    # The GWR is solved by this package; sp holds the fit's Spatial table.
    "GWR" = requireNamespace("sp", quietly = TRUE),
    "Bayesian" = requireNamespace("brms", quietly = TRUE),
    "RF" = requireNamespace("ranger", quietly = TRUE),
    "GAM" = requireNamespace("mgcv", quietly = TRUE),
    FALSE
  )
}


#' Warn about argument-list entries a CV wrapper will silently discard
#'
#' \code{.filter_args()} drops anything the target function has no formal for
#' (and no \code{...} to absorb it), which is correct but silent: a mistyped or
#' misplaced entry then simply has no effect.  This names the casualties.
#'
#' @param fun The function the arguments are destined for.
#' @param args_list The user-supplied argument list.
#' @param arg_name Name of the parameter it arrived as, for the message.
#' @param fun_name Name of \code{fun}, for the message.
#' @return \code{NULL}, invisibly.  Called for the warning.
#' @keywords internal
#' @noRd
.warn_dropped_args <- function(fun, args_list, arg_name, fun_name) {
  if (!length(args_list)) return(invisible(NULL))
  fml <- try(formals(fun), silent = TRUE)
  if (inherits(fml, "try-error") || "..." %in% names(fml))
    return(invisible(NULL))
  dropped <- setdiff(names(args_list), names(fml))
  if (length(dropped) == 0L) return(invisible(NULL))
  warning(sprintf(
    paste0("compare_models_cv(): ignoring %s entr%s %s -- %s() has no such ",
           "argument. Only arguments of %s() are forwarded from `%s`; pass ",
           "anything else by calling %s() yourself."),
    arg_name, if (length(dropped) == 1L) "y" else "ies",
    paste(sQuote(dropped), collapse = ", "), fun_name, fun_name,
    arg_name, fun_name), call. = FALSE)
  invisible(NULL)
}


# ---------------------------------------------------------------------------
# Post-fit residual spatial autocorrelation check (Moran's I)
# ---------------------------------------------------------------------------

#' Nearest-neighbour pairs and weights that depend on the geometry alone
#'
#' Returns, for every observation, its \code{k} nearest \emph{other}
#' observations as \code{(i, j, w)} triples whose weights already sum to one
#' per row.  The point of returning weights rather than a bare index set is
#' TIES.  A k-nearest-neighbour set is only well defined when the k-th and
#' (k+1)-th distances differ; when they do not (every regular sampling grid
#' at most \code{k}, every site with repeat visits, every pair of co-located
#' points), "the k nearest" is a choice, and any rule that makes it
#' (row index, kd-tree order, \code{order()}'s stability) makes Moran's I a
#' function of something other than the data.  Measured before this change:
#' shuffling the rows of 40 sites x 5 repeats moved I from -0.079 to -0.009
#' at k = 2 (p 0.24 to 0.96); on a 10 x 10 grid at k = 6, the kd-tree and the
#' dense fallback disagreed for 76 of 100 rows (I 0.027 vs 0.051), and
#' \code{spdep::knearneigh()} gave a third answer.
#'
#' The rule here has no tie-break at all.  With \eqn{m} neighbours strictly
#' closer than the k-th distance and \eqn{t} candidates tied at it, each of
#' the \eqn{m} receives \eqn{1/k} and each of the \eqn{t} receives
#' \eqn{(k - m) / (t k)}: the tied candidates share the slots they tie for.
#' Rows still sum to one, the diagonal is still zero, and the result is
#' invariant to row order, to which backend found the neighbours, and to
#' translation, rotation and rescaling of the coordinates.  Co-located twins
#' are the \eqn{d = 0} case of the same rule and need no special handling.
#' A candidate is tied at the k-th distance when the squares of the two
#' distances lie within \code{.TIE_TOL} (one part in ten million) of each
#' other, the package's one tie rule.  The rule reads the distances alone,
#' with no term in the size of the coordinates, so the weights are the same
#' at any origin and in any unit wherever the doubles hold the coordinates
#' to better than about one part in 1e8 of the distances between
#' neighbours.  At an offset whose rounding is coarser than that, a lattice
#' can lose its ties: each row's k-th distance and the next one past the tie
#' are handed to \code{.tie_note()}, which flags a pair the rounding can
#' have parted, and the exported call warns (\code{.tie_watch()}).  The
#' weights do not change.
#'
#' The kd-tree path asks \pkg{FNN} for more than \code{k} neighbours, drops
#' any self-match (FNN returns a point's own index among exact duplicates),
#' and then checks whether the tie group at the k-th distance could extend
#' past what was returned; the few rows where it might (a site with more
#' repeats than the query width) are answered from a dense row instead.
#' The dense path applies the same rule to a full distance row, so the two
#' backends produce identical weights, ties included.
#'
#' @param coords Numeric matrix (n x 2) of projected coordinates.
#' @param k Integer neighbour count, already clamped to \code{n - 1}.
#' @param use_fnn Logical; whether the neighbour lookup uses \pkg{FNN}'s
#'   kd-tree or a dense \code{dist()} scan.
#' @param rnd The rounding the ties are compared with
#'   (\code{.tie_rounding()}): by default that of \code{coords} in their
#'   own units, \code{NULL} when no watch is open.
#' @return A list with integer vectors \code{i}, \code{j} and a numeric
#'   vector \code{w} of equal length; \code{tapply(w, i, sum)} is 1 for every
#'   row.
#' @keywords internal
#' @noRd
.knn_pairs <- function(coords, k, use_fnn, rnd = .tie_rounding(coords)) {
  n <- nrow(coords)
  k <- as.integer(k)
  # Each row's k-th distance and the next one past its tie, for .tie_note().
  t_k <- t_next <- rep(NA_real_, n)

  # Floating-point ties, by the package's one tie rule (.TIE_TOL): two
  # distances whose squares lie within .TIE_TOL of each other are one
  # distance.  Distances computed from coordinates that differ only by their
  # rounding differ by far less than that, so a lattice ties the same way in
  # any unit and at any origin the doubles hold.  The rule reads the
  # distances alone.  A term in the coordinates' size tied distances up to
  # 1e-9 of the largest coordinate apart: 4 mm at a UTM northing, 1000 m at
  # an offset of 1e12, every distance at 1e15, so the neighbours moved with
  # the origin.  Compared as distances, against sqrt(1 + .TIE_TOL), so that
  # no square overflows.  Distances of 0 tie only with each other.
  tie_r  <- sqrt(1 + .TIE_TOL)
  # "within tolerance of dk" -- used both to extend the candidate set past the
  # k-th slot and to decide which candidates share it.
  tie_of <- function(d, dk) d <= dk * tie_r & dk <= d * tie_r

  # Weights for one row from its candidate distances/indices (any order).
  row_weights <- function(js, ds) {
    o  <- order(ds)
    js <- js[o]; ds <- ds[o]
    dk    <- ds[k]
    tied  <- tie_of(ds, dk)
    close <- !tied & ds < dk
    m     <- sum(close)
    t     <- sum(tied)
    w     <- numeric(length(ds))
    w[close] <- 1 / k
    w[tied]  <- (k - m) / (t * k)
    keep  <- close | tied
    past  <- ds[!keep]
    list(j = js[keep], w = w[keep], dk = dk,
         nx = if (length(past)) past[1L] else Inf)
  }

  dense_row <- function(i) {
    d <- sqrt((coords[, 1L] - coords[i, 1L])^2 + (coords[, 2L] - coords[i, 2L])^2)
    d[i] <- Inf
    dk   <- sort(d, partial = k)[k]
    cand <- which(d < dk | tie_of(d, dk))          # at or within the k-th distance
    cand <- cand[cand != i]
    rw   <- row_weights(cand, d[cand])
    if (!is.null(rnd)) {
      past  <- d[-c(cand, i)]
      rw$nx <- if (length(past)) min(past) else Inf
    }
    rw
  }

  out_i <- vector("list", n); out_j <- vector("list", n); out_w <- vector("list", n)

  # Complete graph: every other point is a neighbour with equal weight.  No
  # lookup can add anything, and the tie rule reduces to 1/(n-1) each.
  if (k >= n - 1L) {
    for (i in seq_len(n)) {
      out_i[[i]] <- rep.int(i, n - 1L)
      out_j[[i]] <- seq_len(n)[-i]
      out_w[[i]] <- rep.int(1 / (n - 1L), n - 1L)
    }
    return(list(i = as.integer(unlist(out_i)), j = as.integer(unlist(out_j)),
                w = as.numeric(unlist(out_w))))
  }

  need_dense <- rep(TRUE, n)
  if (isTRUE(use_fnn)) {
    # FNN's kd-tree is unreliable on EXACT duplicates: with five points at one
    # location a k = 12 query returned self plus three of the four twins for
    # 160 of 200 rows, silently dropping one.  So the tree is queried on the
    # distinct LOCATIONS, which cannot tie against themselves, and each
    # location's members are expanded afterwards -- every co-located twin is
    # then a candidate at distance 0, as it must be.
    #
    # "%.17g" round-trips a double exactly, so two rows share a location iff
    # they are bit-identical; `+ 0` folds -0 into 0.  Points a few ulps apart
    # are distinct locations here, as they are in the dense path.
    key     <- paste(sprintf("%.17g", coords[, 1L] + 0),
                     sprintf("%.17g", coords[, 2L] + 0), sep = "\r")
    gid     <- match(key, unique(key))            # 1..G
    members <- split(seq_len(n), gid)
    G       <- length(members)
    reps    <- vapply(members, `[`, integer(1), 1L)

    if (G > 1L) {
      kq  <- min(G - 1L, 2L * k + 8L)
      nn  <- FNN::get.knn(coords[reps, , drop = FALSE], k = kq)
      idx <- matrix(nn$nn.index, nrow = G, ncol = kq)
      dst <- matrix(nn$nn.dist,  nrow = G, ncol = kq)
    }

    # A location with more than k others at it is its own neighbourhood: every
    # row there has the rest at distance 0, all tied, whatever k is.  That is
    # m(m - 1) weights for m visits, which the limit on n * k does not see
    # (9000 rows at 4 stations made 20 million), so it is counted here.
    if (!is.null(why <- .knn_colocated_excess(lengths(members), k)))
      stop(why, call. = FALSE)

    for (g in seq_len(G)) {
      mem <- members[[g]]
      if (length(mem) - 1L >= k && (G == 1L || dst[g, 1L] > 0)) {
        t <- length(mem) - 1L
        near <- if (G > 1L) dst[g, 1L] else Inf
        for (i in mem) {
          out_i[[i]] <- rep.int(i, t); out_j[[i]] <- mem[mem != i]
          out_w[[i]] <- rep.int(k / (t * k), t)
          t_k[i] <- 0; t_next[i] <- near
          need_dense[i] <- FALSE
        }
        next
      }
      # Candidates shared by every member of the group: the other members at
      # distance 0, then the members of the nearest other locations in order.
      cj <- integer(0); cd <- numeric(0)
      if (G > 1L) {
        for (h in seq_len(kq)) {
          hg <- idx[g, h]
          if (hg == g) next                         # defensive; reps are distinct
          cj <- c(cj, members[[hg]])
          cd <- c(cd, rep.int(dst[g, h], length(members[[hg]])))
        }
      }
      # Enough candidates, and the last one clear of the k-th distance?  If the
      # tie group might extend past the query width, answer densely instead.
      for (i in mem) {
        own <- mem[mem != i]
        js  <- c(own, cj); ds <- c(rep.int(0, length(own)), cd)
        if (length(js) < k) next
        dk  <- sort(ds, partial = k)[k]
        if (length(js) < n - 1L && G > 1L && tie_of(cd[length(cd)], dk)) next
        rw  <- row_weights(js, ds)
        out_i[[i]] <- rep.int(i, length(rw$j)); out_j[[i]] <- rw$j; out_w[[i]] <- rw$w
        t_k[i] <- rw$dk; t_next[i] <- rw$nx
        need_dense[i] <- FALSE
      }
    }
  }

  if (any(need_dense)) {
    for (i in which(need_dense)) {
      rw <- dense_row(i)
      out_i[[i]] <- rep.int(i, length(rw$j)); out_j[[i]] <- rw$j; out_w[[i]] <- rw$w
      t_k[i] <- rw$dk; t_next[i] <- rw$nx
    }
  }
  # The squares of the distances, for the rule of .tie_lost_by_rounding().
  .tie_note(t_k^2, t_next^2, rnd)

  list(i = as.integer(unlist(out_i, use.names = FALSE)),
       j = as.integer(unlist(out_j, use.names = FALSE)),
       w = as.numeric(unlist(out_w, use.names = FALSE)))
}


# The most observations the dense fallback of .build_knn_weights() takes: it
# holds an n x n matrix.  resolution_profile() reads the same number to know
# at which levels Moran's z cannot be computed without FNN and Matrix.
.KNN_DENSE_MAX <- 5000L

# The most weights .knn_pairs() makes between rows that share a location: 50
# million of them take about 2 GB while the sparse matrix is built.
.KNN_COLOCATED_MAX <- 5e7

#' Why the weights between rows that share a location are too many to hold
#'
#' @param m The number of rows at each location.
#' @param k The number of neighbours.
#' @return A sentence, or \code{NULL} when they are not.
#' @keywords internal
#' @noRd
.knn_colocated_excess <- function(m, k) {
  co <- as.numeric(m[m - 1L >= k])
  w  <- sum(co * (co - 1))
  if (w <= .KNN_COLOCATED_MAX) return(NULL)
  sprintf(paste0("the %d observations are at only %d distinct locations, and as ",
                 "every observation at a location is a neighbour of the others ",
                 "there, that is %s weights, above the limit of %s"),
          sum(m), length(m), format(w, big.mark = ",", scientific = FALSE),
          format(.KNN_COLOCATED_MAX, big.mark = ",", scientific = FALSE))
}


#' Build a row-standardised k-nearest-neighbour sparse weight matrix
#'
#' For each observation the \code{k} closest \emph{other} observations receive
#' weight 1; all other pairs, and the diagonal, receive weight 0.
#' The resulting matrix is then row-standardised so that each row sums to 1.
#' This is the standard default in spatial statistics (Anselin, 1988) and
#' copes far better with irregularly-spaced or clustered data than an
#' inverse-distance scheme, which gives enormous weight to very close pairs
#' and can inflate Moran's I significance.
#'
#' The neighbour lookup itself is \code{.knn_pairs()}, which is where the
#' zero-diagonal guarantee lives (see the note there on duplicate
#' coordinates).
#'
#' Uses \pkg{FNN} for O(n·k) kd-tree nearest-neighbour lookup when available,
#' avoiding the O(n²) full distance matrix.  Returns a
#' \code{Matrix::sparseMatrix} (dgCMatrix), which keeps memory proportional to
#' O(n·k) instead of O(n²).  Falls back to the dense brute-force path when
#' \pkg{FNN} or \pkg{Matrix} are not installed.
#'
#' @param coords Numeric matrix (n x 2) of projected coordinates.
#' @param k Integer number of nearest neighbours (default 8).
#' @param use_fnn Logical; use \pkg{FNN}'s kd-tree for the neighbour lookup.
#'   Defaults to whether \pkg{FNN} is installed.  Exposed so the dense
#'   brute-force fallback is reachable on a machine that has FNN.
#' @param use_matrix Logical; whether the return value is a \pkg{Matrix}
#'   sparse matrix or a dense base matrix.  Defaults to whether
#'   \pkg{Matrix} is installed.
#'   Exposed for the same reason as \code{use_fnn}.  The fast sparse path
#'   requires both backends; with either disabled the dense path runs.
#' @return A row-standardised weight matrix W: sparse (dgCMatrix) when
#'   \pkg{Matrix} is available, otherwise a dense base matrix.
#' @keywords internal
#' @noRd
.build_knn_weights <- function(coords, k = 8L,
                              use_fnn    = requireNamespace("FNN",    quietly = TRUE),
                              use_matrix = requireNamespace("Matrix", quietly = TRUE)) {
  n <- nrow(coords)
  k <- min(as.integer(k), n - 1L)
  if (k < 1L) k <- 1L

  # Backend availability is a parameter rather than a direct requireNamespace()
  # call so the dense fallback -- and its size guard -- can be exercised on a
  # machine that has FNN installed.  Defaults preserve the previous behaviour.
  has_fnn    <- isTRUE(use_fnn)
  has_matrix <- isTRUE(use_matrix)

  # --- Fallback: dense O(n²) path when packages are missing ----
  # The guard has to test BOTH backends, not just FNN: the dense branch is
  # entered whenever either is missing and always allocates W <- matrix(0,n,n),
  # so keying it on FNN alone let an unbounded n x n allocation through whenever
  # FNN was present but Matrix was not (or use_matrix = FALSE).
  # The way on names what is missing.  FNN is in Imports, so it is there and
  # could not be loaded; Matrix is suggested, so it may not be installed.
  if (!(has_fnn && has_matrix) && n > .KNN_DENSE_MAX)
    stop("n = ", n, " requires FNN for k-NN weights, and Matrix to hold them sparsely ",
         "(the dense fallback would allocate an n*n matrix).",
         if (!has_fnn) " FNN, which installs with spatialkit, could not be loaded: reinstall it.",
         if (!has_matrix) " Matrix could not be loaded: install it with install.packages(\"Matrix\").",
         call. = FALSE)

  # The sparse path is bounded too.  k >= n - 1 is a complete graph -- n(n-1)
  # weights however they are stored -- and the guard above only covered the
  # dense fallback, so with FNN and Matrix present n = 6000, k = n built
  # 36 million non-zeros (1.5 GB) without a word.
  if (as.numeric(n) * k > 2e7)
    stop("k = ", k, " neighbours over n = ", n, " observations is ",
         format(as.numeric(n) * k, big.mark = ",", scientific = FALSE),
         " weights; that is not a sparse matrix. Use a smaller `k`.",
         call. = FALSE)

  # Both backends share one neighbour lookup AND one tie rule, so the zero
  # diagonal, the row sums and the handling of tied distances cannot drift
  # apart between them.  The two paths differ only in how W is stored.
  pr    <- .knn_pairs(coords, k = k, use_fnn = has_fnn)

  if (has_fnn && has_matrix) {
    # --- Fast path: O(n*k) kd-tree lookup + sparse matrix ----
    W <- Matrix::sparseMatrix(i = pr$i, j = pr$j, x = pr$w,
                              dims = c(n, n), repr = "C")
  } else {
    W <- matrix(0, n, n)
    W[cbind(pr$i, pr$j)] <- pr$w
  }

  W
}


#' The response a fit's residuals are of, scaled and taken about its centre
#'
#' The tests of the residuals read the response on a scale where its largest
#' absolute value lies in [1, 2): divided by a power of two, which is exact,
#' so that no sum of squares overflows or underflows and the tests give the
#' same answer in any unit.  The centre is that of
#' \code{.residual_centre()}: residuals do not change under a shift of the
#' response, and a response at a large offset regressed on its raw values
#' leaves residuals that carry the rounding of the offset.
#'
#' @param fit A \code{spatial_fit}.
#' @param keep Logical vector over the rows of \code{fit$data_sf} marking the
#'   observations that survived the finite-residual filter.
#' @return \code{NULL} when the response cannot be read as finite numbers on
#'   those rows, otherwise a list: \code{y}, the response on the kept rows;
#'   \code{s}, the power of two at or below its largest absolute value (1
#'   for a response of zeros); \code{ys}, \code{y / s}; \code{yc}, the centre
#'   of \code{ys}; and \code{yd}, \code{ys - yc}.
#' @keywords internal
#' @noRd
.morans_response <- function(fit, keep) {
  d  <- fit$data_sf
  rv <- fit$response_var
  if (!inherits(d, "sf")) return(NULL)
  if (!is.character(rv) || length(rv) != 1L || is.na(rv)) return(NULL)
  df <- tryCatch(sf::st_drop_geometry(d), error = function(e) NULL)
  if (is.null(df) || nrow(df) != length(keep) || !rv %in% names(df)) return(NULL)
  y <- df[[rv]][keep]
  if (!is.numeric(y) || length(y) < 2L || !all(is.finite(y))) return(NULL)
  y  <- as.numeric(y)
  s  <- .pow2_below(max(abs(y)))
  ys <- y / s
  yc <- .residual_centre(ys, bounded = FALSE)
  list(y = y, s = s, ys = ys, yc = yc, yd = ys - yc)
}


#' The power of two at or below a positive number, or 1
#'
#' @param a A number.
#' @return \code{2^floor(log2(a))}, kept within the doubles, or 1 when
#'   \code{a} is not a positive finite number.
#' @keywords internal
#' @noRd
.pow2_below <- function(a) {
  if (!is.finite(a) || !(a > 0)) return(1)
  # As in .spread_scaled(): log2() of the largest doubles rounds up to 1024,
  # and of a value just below a power of two can round up to it.
  p <- 2^max(min(floor(log2(a)), 1023), -1022)
  if (p > a) p <- p / 2
  p
}


#' Rebuild a fitted model's design matrix and test whether its residuals are
#' the OLS residuals on it
#'
#' The Cliff & Ord residual moments are exact for \eqn{e = My} with
#' \eqn{M = I - X(X'X)^{-1}X'} and nothing else.  The fit's class does not
#' settle whether that holds, so this checks it directly: rebuild
#' \code{X} from \code{predictor_vars} and \code{data_sf}, regress the response
#' on it, and compare the result with the residuals actually supplied.  The
#' test is exactly the condition the formula needs, and it degrades
#' gracefully: a GWR whose bandwidth is wide enough to be global OLS passes,
#' the same GWR at a small bandwidth does not.
#'
#' The regression reads the response of \code{.morans_response()}, scaled
#' and taken about its centre, and the design with its predictor columns at
#' an offset taken about their centres (\code{.lm_fit_centred()}): a
#' predictor whose spread is under about 1e-7 of its size is otherwise
#' dropped by the QR as collinear with the intercept, and a response at an
#' offset leaves the rounding of the offset in the residuals.  The OLS
#' residuals do not change under either shift.  The same centred design goes
#' to \code{.morans_residual_moments()}.
#'
#' The residuals supplied are OLS residuals when they lie within 1e-7 of the
#' response's standard deviation of those of the fit here, or within the
#' rounding of a regression on the size of its terms: a root mean square of
#' \code{.FIT_EPS} \code{.Machine$double.eps} times that of the terms, as
#' \code{.residuals_rounding()} takes it, the terms being those of the
#' predictors as given and of the offset the fit regressed the response at.
#' A backend that regressed the raw response at an offset returns residuals
#' that carry that rounding.  A GWR that took the response about its centre
#' returns the residuals of the centred response, which do not
#' (\code{.morans_fit_centre()}): its offset is the response's centre less
#' that centre.  The rounding of \code{lm()} grows with the rows, so the
#' residuals also pass where they lie within 1e-7 of the response's standard
#' deviation of the OLS residuals of the raw columns (\code{qr.resid()}, the
#' arithmetic of \code{lm.fit()}), where the raw design has the rank of the
#' centred one.
#'
#' @param fit A \code{spatial_fit}.
#' @param resid The residual vector already extracted and subset by \code{keep}.
#' @param keep Logical vector over the rows of \code{fit$data_sf} marking the
#'   observations that survived the finite-residual filter.
#' @param resp \code{.morans_response(fit, keep)}.
#' @return \code{NULL} when the design cannot be rebuilt, otherwise a list with
#'   \code{X} (the model matrix, rows subset by \code{keep}, predictor columns
#'   at an offset taken about their centres), \code{is_ols}, \code{b} (the
#'   coefficients of \code{resp$yd} on \code{X}) and \code{centres} (for
#'   \code{.rounding_design()}).
#' @keywords internal
#' @noRd
.morans_ols_design <- function(fit, resid, keep, resp) {
  if (is.null(resp)) return(NULL)
  d  <- fit$data_sf
  pv <- fit$predictor_vars
  if (is.null(pv)) pv <- character(0)
  if (!is.character(pv)) return(NULL)

  df <- tryCatch(sf::st_drop_geometry(d), error = function(e) NULL)
  if (is.null(df) || nrow(df) != length(keep)) return(NULL)
  if (!all(pv %in% names(df))) return(NULL)

  df <- df[keep, pv, drop = FALSE]
  if (length(resp$y) != length(resid) || anyNA(df)) return(NULL)

  X <- if (length(pv) == 0L) {
    # An intercept-only model.  tr(MW) = -S0/n for any W with a zero diagonal,
    # so the residual moments reduce to E[I] = -1/(n - 1) exactly -- the
    # classical value -- which is a useful sanity check on the general path.
    matrix(1, length(resid), 1L, dimnames = list(NULL, "(Intercept)"))
  } else {
    tryCatch(
      stats::model.matrix(~ ., data = df),
      error = function(e) NULL
    )
  }
  if (!is.matrix(X) || nrow(X) != length(resid) || !all(is.finite(X))) return(NULL)

  cf <- .lm_fit_centred(X, resp$yd)
  if (inherits(cf$fit, "try-error")) return(NULL)
  e_ols <- as.numeric(cf$fit$residuals)
  if (length(e_ols) != length(resid) || !all(is.finite(e_ols))) return(NULL)
  b <- cf$fit$coefficients

  # The test reads the residuals on the scale of the response it was fitted
  # on, so it gives the same answer in any unit.  The rounding a regression
  # of the raw response leaves is bounded on the size of its terms: the
  # predictors as given (.rounding_design()) and the intercept with the
  # response's offset put back: the offset the fit regressed the response
  # at, which is the response's centre less any centre the fit took off it
  # and whose residuals it returns about that centre (.morans_fit_centre()).
  dif <- resid / resp$s - e_ols
  rd  <- .rounding_design(cf$X, b, cf$centres)
  br  <- as.numeric(rd$b)
  br[!is.finite(br)] <- 0
  fc  <- .morans_fit_centre(fit)
  br[1L] <- br[1L] + if (fc == 0) resp$yc else resp$yc - fc / resp$s
  size <- drop(abs(rd$X) %*% abs(br))
  tol <- 1e-7 * .cell_sd(resp$ys)
  is_ols <- max(abs(dif)) <= tol ||
    sum(dif^2) <= (.FIT_EPS * .Machine$double.eps)^2 * sum(size^2)
  if (!isTRUE(is_ols)) {
    # The rounding lm() and lm.fit() leave on the raw columns grows with the
    # rows (10 to 30 eps times the terms on 10,000 rows, 500 on 30,000), so
    # a backend that regressed them is read against the same regression:
    # qr() and qr.resid() are lm.fit()'s arithmetic, and the division by a
    # power of two commutes with it.  Only where the raw design keeps the
    # rank of the centred one: a backend that dropped a predictor at an
    # offset does not return the OLS residuals on the design.
    qx <- tryCatch(qr(X), error = function(e) NULL)
    if (!is.null(qx) && identical(qx$rank, cf$fit$rank)) {
      e_raw <- tryCatch(qr.resid(qx, resp$ys), error = function(e) NULL)
      is_ols <- length(e_raw) == length(resid) && all(is.finite(e_raw)) &&
        max(abs(resid / resp$s - e_raw)) <= tol
    }
  }
  list(X = cf$X, is_ols = isTRUE(is_ols), b = b, centres = cf$centres)
}


#' The centre a fit regressed its response about
#'
#' \code{fit_gwr_model()} takes a response at a large offset about a centre
#' (\code{engine$centres$response}) and \code{residuals.gwr_fit()} returns
#' the residuals of the centred response, which carry no rounding of that
#' centre.  The rounding \code{.morans_ols_design()} allows such residuals
#' is that of a regression at the offset left after the centre.  The scores
#' of the fit read the values less the same centre (\code{.scored_fitted()},
#' \code{.scored_predictions()}).
#'
#' @param fit A \code{spatial_fit}.
#' @return The centre, in the response's units, for a \code{gwr_fit} that
#'   records a finite non-zero one and keeps the residuals about it (the
#'   case in which \code{residuals.gwr_fit()} returns them); 0 for any other
#'   fit.
#' @keywords internal
#' @noRd
.morans_fit_centre <- function(fit) {
  if (!inherits(fit, "gwr_fit")) return(0)
  fc <- tryCatch(fit$engine$centres$response, error = function(e) NULL)
  if (!(is.numeric(fc) && length(fc) == 1L && is.finite(fc) && fc != 0)) return(0)
  r <- tryCatch(fit$engine$SDF@data$residual, error = function(e) NULL)
  if (is.numeric(r) && length(r) == nrow(fit$data_sf)) fc else 0
}


#' Why a set of residuals leaves Moran's I unidentified
#'
#' Moran's I is a ratio of sums of the centred residuals, unchanged by
#' their unit.  Residuals that do not vary, or vary by no more than the
#' rounding of the response they are of, leave it a ratio of rounding.  The
#' bound is that of \code{.residuals_rounding()}, read on the response and
#' residuals of \code{.morans_response()}'s scale: where the residuals are
#' the OLS residuals on the rebuilt design (\code{des$is_ols}), on the size
#' of that fit's terms with the predictors as given, so that the residuals
#' of an exact fit are refused at every scale and the reason names the exact
#' fit; for any other residuals, on the response alone.  Without a response,
#' or where the residuals divided by the response's power of two pass the
#' largest double (so they are not its rounding), the residuals are read
#' against their own rounding.
#'
#' @param resid The residuals.
#' @param resp \code{.morans_response()}, or \code{NULL}.
#' @param des \code{.morans_ols_design()}, or \code{NULL}.
#' @return \code{NA} when the residuals vary, otherwise the reason as a
#'   phrase.
#' @keywords internal
#' @noRd
.morans_no_spread <- function(resid, resp, des) {
  if (!is.null(resp) && !all(is.finite(resid / resp$s))) {
    resp <- NULL
    des  <- NULL
  }
  s  <- if (is.null(resp)) .pow2_below(max(abs(resid))) else resp$s
  e  <- resid / s
  ys <- if (is.null(resp)) e else resp$ys
  yd <- if (is.null(resp)) e - mean(e) else resp$yd
  if (!any(e - mean(e) != 0))
    return("the residuals do not vary (zero residual variance)")
  what <- if (is.null(resp)) "their own rounding" else
    "the rounding of the response"
  if (!is.null(des) && isTRUE(des$is_ols)) {
    # OLS residuals within rounding: the design fits the response exactly.
    rd <- .rounding_design(des$X, des$b, des$centres)
    if (!.residuals_rounding(e, ys, yd, rd$X, rd$b)) return(NA_character_)
    return(if (ncol(des$X) > 1L)
      "the residuals are the rounding of an exact fit of the response on the predictors"
    else "the response does not vary beyond its rounding")
  }
  if (.residuals_rounding(e, ys, yd))
    return(paste("the residuals do not vary beyond", what))
  NA_character_
}


#' Cliff & Ord (1981) sec. 8.3 moments of Moran's I for regression residuals
#'
#' For \eqn{e = M\varepsilon} with \eqn{M = I - X(X'X)^{-1}X'} and
#' \eqn{\varepsilon \sim N(0, \sigma^2 I)}:
#' \deqn{E[I] = (n/S_0)\,\mathrm{tr}(MW)/(n-p)}
#' \deqn{Var[I] = (n/S_0)^2 [\mathrm{tr}(MWMW') + \mathrm{tr}((MW)^2) +
#'   (\mathrm{tr}MW)^2]/[(n-p)(n-p+2)] - E[I]^2}
#'
#' \eqn{M} is never formed.  With \eqn{Q} an orthonormal basis of
#' \eqn{col(X)} (so \eqn{P = QQ'}), every trace reduces to a \eqn{q \times q}
#' one plus Frobenius norms of the \eqn{n \times q} products \eqn{WQ} and
#' \eqn{W'Q}, which keeps the sparse weight matrix sparse:
#' \deqn{\mathrm{tr}(MW) = \mathrm{tr}(W) - \mathrm{tr}(Q'WQ)}
#' \deqn{\mathrm{tr}((MW)^2) = \mathrm{tr}(W^2) - 2\,\mathrm{tr}(PW^2) +
#'   \mathrm{tr}((Q'WQ)^2)}
#' \deqn{\mathrm{tr}(MWMW') = \mathrm{tr}(WW') - \mathrm{tr}(PW'W) -
#'   \mathrm{tr}(PWW') + \mathrm{tr}((Q'WQ)(Q'WQ)')}
#'
#' Verified to agree with \code{spdep::lm.morantest()} and with an explicit
#' dense \eqn{M} to machine precision.
#'
#' @param W The weight matrix (base or \pkg{Matrix}).
#' @param X The design matrix.
#' @param S0 \code{sum(W)}, already computed by the caller.
#' @param is_sparse Whether \code{W} is a \pkg{Matrix} object.
#' @return \code{NULL} when the residual degrees of freedom are too small to
#'   support the formula, otherwise a list with \code{EI}, \code{VI},
#'   \code{df} and \code{p}.
#' @keywords internal
#' @noRd
.morans_residual_moments <- function(W, X, S0, is_sparse) {
  n   <- nrow(X)
  qrX <- tryCatch(qr(X), error = function(e) NULL)
  if (is.null(qrX)) return(NULL)
  q  <- qrX$rank
  df <- n - q
  # (n - p + 2) sits in the denominator and the normal approximation is
  # meaningless with a handful of residual degrees of freedom either way.
  if (!is.finite(q) || q < 1L || df < 4L) return(NULL)

  Q  <- qr.Q(qrX)[, seq_len(q), drop = FALSE]
  Wt <- if (is_sparse) Matrix::t(W) else t(W)
  WQ <- as.matrix(W  %*% Q)                     # n x q
  HQ <- as.matrix(Wt %*% Q)                     # n x q  (= W' Q)
  G  <- crossprod(Q, WQ)                        # q x q  (= Q' W Q)

  trW   <- sum(if (is_sparse) Matrix::diag(W) else diag(W))
  trMW  <- trW - sum(diag(G))
  trWWt <- sum(W * W)                           # tr(W W')
  trW2  <- sum(W * Wt)                          # tr(W^2)

  trMWMWt <- trWWt - sum(WQ * WQ) - sum(HQ * HQ) + sum(G * G)
  trMWMW  <- trW2  - 2 * sum(HQ * WQ)           + sum(G * t(G))

  EI <- (n / S0) * trMW / df
  VI <- (n / S0)^2 * (trMWMWt + trMWMW + trMW^2) / (df * (df + 2)) - EI^2
  if (!is.finite(EI) || !is.finite(VI)) return(NULL)
  list(EI = EI, VI = VI, df = df, p = q)
}


#' Test the residuals of a fitted model for spatial autocorrelation
#'
#' Takes the residuals and the observation coordinates of a
#' \code{spatial_fit}, builds a spatial weight matrix, and computes Moran's I
#' with its expectation and variance under a stated null.  A z-score and a
#' p-value say whether spatial autocorrelation remains after fitting.  The
#' default weights are the row-standardised k-nearest-neighbour matrix
#' described under \code{weights}.
#'
#' @section Which null, and when it is approximate:
#' Two nulls are available, and the one used is reported in the \code{null}
#' element of the return value.
#'
#' \code{"randomisation"} is the classical exchangeable null:
#' \eqn{E[I] = -1/(n-1)} with the Cliff and Ord randomisation variance,
#' conditioning on the observed kurtosis.  These are the moments of I for a
#' vector whose elements are equally likely in any order.
#'
#' Model residuals are not exchangeable.  They are orthogonal to the design
#' matrix, which pushes \eqn{E[I]} below \eqn{-1/(n-1)} whenever the
#' covariates are spatially smooth, and further the more covariates there
#' are.  Under the exchangeable null the z-score of OLS residuals is then
#' shifted below 0, and the test loses power.
#'
#' \code{"residual"} therefore uses the Cliff and Ord (1981, section 8.3)
#' moments for regression residuals, with \eqn{M = I - X(X'X)^{-1}X'} rebuilt
#' from \code{predictor_vars} and \code{data_sf}:
#' \deqn{E[I] = (n/S_0)\,\mathrm{tr}(MW)/(n-p)}
#' \deqn{Var[I] = (n/S_0)^2[\mathrm{tr}(MWMW') + \mathrm{tr}((MW)^2) +
#'   (\mathrm{tr}MW)^2]/[(n-p)(n-p+2)] - E[I]^2}
#' These assume normal errors and do not condition on the observed
#' kurtosis.  They agree with \code{spdep::lm.morantest()} to machine
#' precision.
#'
#' The residual moments are exact for \eqn{e = My} and for nothing else, so
#' \code{null = "auto"} does not guess from the fit's class: it rebuilds
#' \code{X}, regresses the response on it, and uses the residual moments only
#' when the supplied residuals are those OLS residuals to numerical
#' tolerance.  A GWR wide enough to have collapsed to global OLS passes that
#' test; the same GWR at a working bandwidth does not.  The response, and
#' each predictor whose centre is more than 1000 times its spread, are taken
#' about their centres before the regression, which leaves its residuals as
#' they are, so a timestamp or a response at 1e10 gives the null, moments and
#' rank \eqn{p} of the same columns at 0.  The supplied residuals pass where
#' none differs from the OLS residuals by more than 1e-7 of the response's
#' standard deviation, or where the differences are no more than the
#' rounding a regression of the raw columns leaves: a root mean square of
#' \eqn{10\epsilon} (\eqn{\epsilon} = \code{.Machine$double.eps}) times
#' that of the fit's terms, among them the offset the fit regressed the
#' response at (for a GWR that took the response about its centre, the
#' offset left after that centre).  They also
#' pass where none differs by more than 1e-7 of the response's standard
#' deviation from the residuals \code{lm()} gives on the raw columns, where
#' the raw design keeps the rank of the centred one: that rounding grows
#' with the number of rows.
#'
#' For the flexible backends neither null is exact, and \code{"auto"} leaves
#' them on \code{"randomisation"}: forcing the OLS moments on them does not
#' correct them, and for a forest it raises the false-positive rate.  A
#' random forest's residuals here are the out-of-bag ones
#' (\link{spatial_fit-residuals}).  The random forest is anticonservative
#' under both: its residuals are not a linear projection of the response and
#' they are spatially heteroscedastic, so neither set of moments describes
#' their null distribution and the variance is understated whichever is
#' used.  GWR is conservative under both, because it removes far more
#' structure than a rank-\eqn{p} projection does.  Treat the p-value from
#' those backends as a rough indicator, and prefer spatially blocked
#' cross-validated residuals or an explicit spatial covariance model when the
#' answer has to carry weight.
#'
#' A permutation null does not help: permuting the residual vector destroys
#' the orthogonality that causes the bias, so its mean is the exchangeable
#' \eqn{-1/(n-1)} by construction and it reproduces the randomisation null.
#'
#' @section Reading a large I:
#' A large positive I with a small p-value means the residuals keep spatial
#' structure the model did not capture (for a forest, read the p-value as
#' rough; see above): a covariate it lacks, or a scale it cannot represent.
#' Add the missing covariate if there is one, compare a backend
#' that models space (\code{\link{fit_gwr_model}()} or
#' \code{\link{fit_bayesian_spatial_model}()}), and score the model with
#' blocked folds (\code{\link{cv_spatial}()}).  A z near 0 with a large p-value
#' means the test found no structure left.
#'
#' @param fit A \code{spatial_fit} object (from \code{fit_gwr_model},
#'   \code{fit_bayesian_spatial_model} or \code{fit_rf_model}).  The
#'   locations are read from its \code{data_sf}, a feature that is not a
#'   point reduced to one as \code{\link{coerce_to_points}(, "auto")}
#'   does.  A layer whose geometries mix XY with XYZ or XYM, or carry M
#'   (XYM or XYZM), is read in x and y, with no warning (see
#'   \link{spatialkit-geometry}).
#' @param alternative Character: \code{"two.sided"} (default),
#'   \code{"greater"} (positive autocorrelation), or \code{"less"}.
#' @param weights Optional user-supplied n x n weight matrix: a base
#'   matrix or a \pkg{Matrix}-package matrix (e.g. a sparse dgCMatrix).
#'   When \code{NULL} (the default), a row-standardised k-nearest-neighbour
#'   weight matrix (k = 8) is built from the observation coordinates.  Ties
#'   at the k-th distance (every regular grid, every site with repeat
#'   visits) share that slot's weight equally, with no tie-break by
#'   row order or by which backend found them, so the matrix is a function
#'   of the geometry alone.  A distance is tied with the k-th when their
#'   squares are within one part in ten million of each other, so the
#'   matrix is the same in any unit and at any origin where the doubles
#'   hold the coordinates to better than about one part in 1e8 of the
#'   distances between neighbours.  Farther from the origin the doubles
#'   round the coordinates more coarsely, and a lattice whose coordinates
#'   are not on that rounding can lose its ties.  Where a distance lies
#'   past a tie by less than that rounding, the call warns, with class
#'   \code{"spatialkit_xy_imprecise"}, naming the rounding and the
#'   distance; the matrix is the one the coordinates as stored give.  On
#'   distinct, untied
#'   coordinates it equals
#'   \pkg{spdep}'s \code{knearneigh()} + \code{nb2listw(style = "W")}
#'   exactly.
#'   If a non-row-standardised matrix is supplied (i.e. rows do not all sum
#'   to 1), the Cliff & Ord variance formula is still valid for general W
#'   and the computation proceeds; a note is logged (not raised as an R
#'   warning) because the magnitude of I is not directly comparable to
#'   results obtained with row-standardised weights.  A \code{weights}
#'   argument that is not an n x n matrix is an error.
#' @param k Integer number of nearest neighbours used when building the
#'   default weight matrix (ignored when \code{weights} is supplied).
#'   Default 8.  \code{k >= n - 1} is a complete graph (\eqn{n(n-1)}
#'   weights however they are stored) and is refused above 20 million of
#'   them.
#' @param null Which null distribution the expectation, variance and p-value
#'   are computed against.  One of:
#'   \describe{
#'     \item{\code{"auto"} (default)}{\code{"residual"} when the design matrix
#'       can be rebuilt \emph{and} the fit's residuals are the OLS residuals on
#'       it, \code{"randomisation"} otherwise.}
#'     \item{\code{"randomisation"}}{Always the exchangeable moments.}
#'     \item{\code{"residual"}}{Always the Cliff & Ord residual moments.  Falls
#'       back to \code{"randomisation"} with a logged warning if the design
#'       cannot be rebuilt, and logs a warning (but proceeds) if the residuals
#'       are not the OLS residuals on it, in which case the moments are
#'       approximate.}
#'   }
#'   Both \code{"auto"} and \code{"residual"} also fall back to
#'   \code{"randomisation"} when the residual degrees of freedom
#'   \eqn{n - p} are below 4 (the residual variance divides by
#'   \eqn{(n-p)(n-p+2)} and the normal approximation means nothing there);
#'   \code{"residual"} logs a warning when it does, \code{"auto"} does not,
#'   and \code{df} in the result is then \eqn{n - 1}.  Read \code{null} in
#'   the result to see which it was.
#'   See the section "Which null, and when it is approximate".
#' @param keep_weights Logical. Return the \eqn{n \times n} weight matrix in
#'   the result?  Defaults to \code{FALSE}: the matrix makes up most of the
#'   object's size, while most uses read only the statistic and its moments,
#'   and
#'   \code{weights_summary} says what it was. Set \code{TRUE} when you need
#'   the matrix itself.
#' @return A list with components:
#'   \describe{
#'     \item{observed}{Numeric scalar, Moran's I statistic.}
#'     \item{expected}{Expected I under the null named by \code{null}:
#'       \eqn{-1/(n-1)} for \code{"randomisation"},
#'       \eqn{(n/S_0)\mathrm{tr}(MW)/(n-p)} for \code{"residual"}.}
#'     \item{sd}{Standard deviation of I under that same null.}
#'     \item{z}{Standardised z-score, \eqn{(I - E[I]) / sd(I)}.}
#'     \item{p_value}{Two-sided (or one-sided) p-value from the
#'       normal approximation.}
#'     \item{n}{Number of observations used.}
#'     \item{null}{The null actually used, \code{"randomisation"} or
#'       \code{"residual"}.  Check it, since \code{"auto"} chooses per fit
#'       and \code{"residual"} can fall back.}
#'     \item{df}{Residual degrees of freedom behind the moments:
#'       \eqn{n - p} for \code{"residual"} (where \eqn{p} is the rank of the
#'       design matrix), \eqn{n - 1} for \code{"randomisation"}.}
#'     \item{weights}{The \eqn{n \times n} weight matrix the statistic was
#'       computed with, either the row-standardised k-nearest-neighbour
#'       matrix built here (sparse when \pkg{Matrix} is installed) or the
#'       supplied \code{weights} after the diagonal was zeroed.  It is
#'       \code{NULL} unless \code{keep_weights = TRUE}.}
#'     \item{kurtosis}{The residual kurtosis \eqn{m_4 / m_2^2}, which the
#'       randomisation variance conditions on and which says how far the
#'       residuals sit from the Gaussian case the residual moments assume
#'       (3 for a normal sample).}
#'     \item{p}{The rank of the rebuilt design matrix behind the
#'       \code{"residual"} moments; \code{NA} under
#'       \code{"randomisation"}.}
#'     \item{exact}{Logical: \code{TRUE} when the moments are exact for
#'       these residuals (the residual null on OLS residuals of the response
#'       on the rebuilt design), \code{FALSE} when they are an approximation
#'       (the residual null forced onto a non-OLS backend, or the
#'       randomisation null, whose exchangeable moments model residuals do
#'       not satisfy).}
#'     \item{weights_summary}{What the weight matrix was, present whether or
#'       not the matrix itself was kept: \code{n}, \code{storage} (its class),
#'       \code{neighbours} (the smallest and largest number of neighbours any
#'       row has, and \code{NA} for a dense matrix, where counting them would
#'       allocate a second one), \code{kept} (whether \code{weights} holds
#'       the matrix) and \code{desc}, the one line \code{print()} shows.}
#'   }
#'   The list is classed \code{"morans_i"} and has a \code{print()} method,
#'   so the console shows the statistic and its null without printing the
#'   \eqn{n \times n} \code{weights} matrix; \code{[} drops the class, and
#'   \code{$}, \code{[[} and \code{unlist()} are unaffected.
#'   A custom fit whose class has no \code{residuals()} method (which
#'   \code{\link{new_spatial_fit}} calls optional) is scored on the
#'   observed response minus \code{fitted()}, as \code{plot()} does for it.
#'   Returns \code{NULL} with a warning if computation fails, saying why:
#'   \code{residuals()} raised an error (its message is quoted), or returned
#'   \code{NULL} and the response minus \code{fitted()} could not be
#'   formed either (the reason is quoted), fewer than 4 valid
#'   residuals, a residual vector whose length does not match the fit's
#'   \code{data_sf}, weights that sum to less than
#'   \code{.Machine$double.eps} times the sum of their absolute values, or residuals that leave I a ratio of
#'   rounding: they do not vary, or vary by no more than the rounding of the
#'   response (a standard deviation of 3 units in the last place of its
#'   largest value, or a root mean square of \eqn{10\epsilon} times that of
#'   the response about its centre), or are the OLS residuals of an exact fit
#'   of the response on the predictors (a root mean square of
#'   \eqn{10\epsilon} times that of the fit's terms).
#'   The test reads the residuals against the response, so residuals in
#'   any unit are scored or refused alike, and I, z and the p-value do not
#'   depend on the unit.
#' @references Cliff, A. D. and Ord, J. K. (1981) \emph{Spatial Processes:
#'   Models and Applications}. Pion, London. Section 8.3.
#' @seealso \code{\link{compare_models}()}, which adds the statistic to a
#'   comparison of fits.
#' @family in-sample checks
#' @examplesIf requireNamespace("ranger", quietly = TRUE)
#' # Works on any spatial_fit; a forest keeps the example free of the
#' # optional GWR and Stan backends.
#' library(sf)
#' set.seed(1)
#' n <- 120
#' dat <- st_as_sf(
#'   data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000),
#'              elev = rnorm(n)),
#'   coords = c("x", "y"), crs = 32632
#' )
#' # An east-west trend the predictor cannot explain.
#' dat$price <- 10 + 0.02 * (st_coordinates(dat)[, 1] - 5e5) +
#'   2 * dat$elev + rnorm(n)
#' fit <- fit_rf_model(dat, "price", "elev", num_trees = 100, seed = 1)
#' # A large positive I and z: the residuals carry the east-west trend the
#' # forest could not see.  A z near 0 with a large p-value would mean no
#' # structure was left.
#' residual_morans_i(fit)
#' @export
residual_morans_i <- function(fit,
                              alternative = c("two.sided", "greater", "less"),
                              weights = NULL,
                              k = 8L,
                              null = c("auto", "randomisation", "residual"),
                              keep_weights = FALSE) {
  # A tie of a neighbour search that the rounding of the coordinates can
  # have parted is said once, when the call returns (.tie_watch()).
  tie_end <- .tie_watch("residual_morans_i", "the data of `fit`")
  on.exit(tie_end(returnValue(tie_end), if (inherits(fit, "spatial_fit")) fit$data_sf), add = TRUE)
  alternative <- match.arg(alternative)
  # `k` reached .build_knn_weights() unvalidated, where min() collapses a
  # vector: k = c(4, 8) silently built the k = 4 matrix and returned a
  # statistic for neighbours the caller never asked for, with no condition
  # raised, and k = NA aborted on "missing value where TRUE/FALSE needed".
  .check_scalar(k, "k", "residual_morans_i", min = 1,
                max = .Machine$integer.max,
                what = "a single number of neighbours")
  null        <- match.arg(null)

  if (!inherits(fit, "spatial_fit")) {
    .warn_and_log("residual_morans_i(): `fit` is not a spatial_fit object.")
    return(NULL)
  }

  # --- Extract residuals & coordinates ---
  # Three failures told apart, each with its own reason.  They all used to
  # read "could not extract enough residuals (n < 4)" -- on a 100-row fit --
  # or, for a residual vector of the wrong length, "coordinate extraction
  # failed", and the error residuals() raised was thrown away.
  resid <- tryCatch(residuals(fit), error = function(e) e)
  if (inherits(resid, "error")) {
    .warn_and_log("residual_morans_i(): residuals() failed on this fit: %s",
                  conditionMessage(resid))
    return(NULL)
  }
  # A custom subclass without a residuals.<subclass>() method -- which
  # ?new_spatial_fit calls optional -- gets residuals.default(), i.e.
  # fit$residuals, i.e. NULL.  plot.spatial_fit() falls back to the observed
  # response minus fitted() there, which is what the built-in backends'
  # residuals are; this returned NULL instead, so compare_models() reported
  # all-NA Moran's I columns for a fit whose residuals were strongly
  # autocorrelated.  Only when that cannot be formed either is there nothing
  # to test.
  if (is.null(resid) && is.character(fit$response_var) &&
      length(fit$response_var) == 1L && inherits(fit$data_sf, "sf")) {
    resid <- tryCatch({
      y <- sf::st_drop_geometry(fit$data_sf)[[fit$response_var]]
      if (is.null(y))
        stop(sprintf("the fit's data_sf has no column '%s'.", fit$response_var),
             call. = FALSE)
      as.numeric(y) -
        as.numeric(.fitted_checked(fit, .caller = "residual_morans_i"))
    }, error = function(e) e)
    if (inherits(resid, "error")) {
      .warn_and_log(paste0("residual_morans_i(): residuals() returned NULL for ",
                           "a fit of class %s, which has no residuals() method, ",
                           "and the observed response minus fitted() could not ",
                           "be formed either: %s"),
                    class(fit)[1L],
                    sub("^residual_morans_i\\(\\): ", "", conditionMessage(resid)))
      return(NULL)
    }
  }
  if (is.null(resid)) {
    .warn_and_log(paste0("residual_morans_i(): residuals() returned NULL for a ",
                         "fit of class %s, which has no residuals() method; see ",
                         "?new_spatial_fit for the methods a custom fit needs."),
                  class(fit)[1L])
    return(NULL)
  }
  if (length(resid) < 4L) {
    .warn_and_log("residual_morans_i(): could not extract enough residuals (n < 4).")
    return(NULL)
  }

  # The fit's layer is read in x and y when it mixes XY and XYZ (or XYM)
  # geometries or its geometries carry M (.xy_if_mixed_or_m()), and so are
  # the points reduced from it when they mix dimensions: sf reads a layer in
  # the dimension of its first geometry, and GEOS does not read M.  No
  # points are returned, so nothing is said.
  coords <- tryCatch({
    pts <- ensure_projected(.xy_if_mixed(.points_for_xy(
      .xy_if_mixed_or_m(fit$data_sf))))
    sf::st_coordinates(pts)[, 1:2, drop = FALSE]
  }, error = function(e) NULL)

  if (is.null(coords)) {
    .warn_and_log("residual_morans_i(): coordinate extraction failed.")
    return(NULL)
  }
  if (nrow(coords) != length(resid)) {
    .warn_and_log(paste0("residual_morans_i(): residuals() returned %d value(s) ",
                         "for the %d row(s) of the fit's data_sf, so they cannot ",
                         "be matched to locations."),
                  length(resid), nrow(coords))
    return(NULL)
  }

  # Drop any non-finite residual OR non-finite coordinate.  Filtering on the
  # residual alone left a row with an empty POINT geometry in place (its
  # residual is perfectly finite), and st_coordinates() gives that row an
  # all-NA pair: FNN::get.knn() then aborts with "Data include NAs" and the
  # dense fallback with "index k outside bounds", neither of which names the
  # geometry.  make_folds() and estimate_sac_range() both drop such rows with
  # a count; this is the sibling that did not.
  ok <- is.finite(resid) & stats::complete.cases(coords) &
        is.finite(coords[, 1L]) & is.finite(coords[, 2L])
  n_bad_geom <- sum(is.finite(resid) & !ok)
  if (n_bad_geom > 0L)
    .warn_and_log(sprintf(paste0("residual_morans_i(): dropping %d row(s) with ",
                                 "an empty or non-finite geometry."), n_bad_geom))
  if (sum(ok) < 4L) {
    .warn_and_log("residual_morans_i(): fewer than 4 finite residuals.")
    return(NULL)
  }
  resid  <- resid[ok]
  coords <- coords[ok, , drop = FALSE]
  n      <- length(resid)

  # --- Weight matrix ---
  if (!is.null(weights)) {
    # Accept base matrices AND Matrix-package sparse/dense matrices
    # (is.matrix() is FALSE for e.g. dgCMatrix, which previously caused a
    # misleading "wrong dimensions" warning and a silent kNN fallback).
    # A data.frame of weights is accepted as a matrix; anything else that is
    # not an n x n matrix is an ERROR.  It used to be a logged line and a
    # silent fall-back to the default kNN(8) matrix -- so a user who supplied
    # their own weights with one row too few, or as a data.frame, got the
    # statistic for a weight matrix they never chose, with no R condition
    # raised (measured: I = 0.874 returned for four malformed shapes, against
    # 0.805 for the weights actually supplied).
    if (is.data.frame(weights)) weights <- as.matrix(weights)
    is_mat_like <- is.matrix(weights) || inherits(weights, "Matrix")
    if (!is_mat_like || nrow(weights) != n || ncol(weights) != n) {
      stop(sprintf(paste0("residual_morans_i(): `weights` must be an n x n matrix ",
                          "(base matrix or Matrix), with n = %d the number of ",
                          "finite residuals; got %s of dimension %s. Omit ",
                          "`weights` to use the default k-nearest-neighbour ",
                          "matrix."),
                   n, paste(class(weights), collapse = "/"),
                   if (is_mat_like) paste(dim(weights), collapse = " x ")
                   else paste0("length ", length(weights))),
           call. = FALSE)
    } else {
      W <- weights
      # Every moment below sums W.  One NA anywhere makes S0 NA, and the
      # `S0 < eps` guard then fails with "missing value where
      # TRUE/FALSE needed" after a log line reading "row sums range from NA to
      # NA".  The shape, diagonal and row-standardisation are all checked
      # above; finiteness was the one property that was not.
      # The stored values only: as.numeric() of a sparse matrix is all n^2 of
      # them, 1.7 GB at n = 12,000.  A pattern matrix stores none.
      wv <- if (is.matrix(W)) as.numeric(W)
            else if (methods::is(W, "sparseMatrix"))
              if (methods::.hasSlot(W, "x")) as.numeric(W@x) else 1
            else as.numeric(W)
      if (!all(is.finite(wv)))
        stop(sprintf(paste0("residual_morans_i(): `weights` holds %d non-finite ",
                            "value(s) (NA, NaN or Inf). Every weight must be a ",
                            "finite number."),
                     sum(!is.finite(wv))), call. = FALSE)
      # A non-zero diagonal breaks the null distribution, not just the
      # interpretation.  Every moment formula in this file -- E[I], Var[I]
      # under randomisation, and the regression-residual moments -- assumes
      # w_ii = 0, so a self-inclusive weights matrix (an easy mistake when
      # building one by hand) rejected the null on 75% of white-noise
      # residuals at a nominal 5%, with no warning, error or log line: the
      # permutation E[I] for such a W is +0.10 where the function reported
      # -0.01.  Zero the diagonal and say so; the alternative is a p-value
      # that means nothing.
      w_diag <- if (inherits(W, "Matrix")) Matrix::diag(W) else diag(W)
      if (any(is.finite(w_diag) & w_diag != 0)) {
        .warn_and_log(paste0("residual_morans_i(): `weights` has %d non-zero ",
                             "diagonal entr(y/ies). Moran's I and every moment ",
                             "of its null distribution assume no observation is ",
                             "its own neighbour, so the diagonal is set to zero ",
                             "(rows are NOT re-standardised)."),
                      sum(is.finite(w_diag) & w_diag != 0))
        if (inherits(W, "Matrix")) Matrix::diag(W) <- 0 else diag(W) <- 0
      }
      # Validate row-standardisation: each row should sum to 1 (or 0 for
      # isolates).  If not, the Moran's I statistic is still computed
      # correctly for a general W via the Cliff & Ord formula, but the
      # interpretation differs from the row-standardised case.
      # (rowSums() does not S4-dispatch for Matrix classes from package
      # code when Matrix is loaded but not attached — same as the
      # variance block below.)
      rs <- if (inherits(W, "Matrix")) Matrix::rowSums(W) else rowSums(W)
      non_zero <- rs[rs != 0]
      if (length(non_zero) > 0 && !isTRUE(all.equal(non_zero, rep(1, length(non_zero)), tolerance = 1e-8))) {
        .log_warn(
          paste0("residual_morans_i(): user-supplied `weights` is not row-standardised ",
                 "(row sums range from %.4g to %.4g). The Moran's I statistic and ",
                 "variance are computed using the general Cliff & Ord formula, which ",
                 "remains valid, but the magnitude of I is not directly comparable to ",
                 "results from row-standardised weights."),
          min(non_zero), max(non_zero)
        )
      }
    }
  } else {
    # Said and NULL, as the other cases that cannot be computed are: as an
    # error it took the whole table of compare_models() with it.
    at  <- paste(sprintf("%.17g", coords[, 1L] + 0), sprintf("%.17g", coords[, 2L] + 0))
    why <- .knn_colocated_excess(tabulate(match(at, unique(at))), k)
    if (!is.null(why)) {
      .warn_and_log(paste0("residual_morans_i(): Moran's I is not computed: %s. ",
                           "Pass `weights`, or fit to one row per location."), why)
      return(NULL)
    }
    W <- .build_knn_weights(coords, k = k)
  }
  # Moran's I, its null variance and z do not change with the unit of W, so a
  # caller's W is taken on a scale where its largest weight lies in [1, 2):
  # an exact division by a power of two.  An absolute floor on the sum refused
  # weights of 1/d^4 in metres and took the same ones in kilometres.  The W
  # handed back is the one given.
  W_out <- W
  if (!is.null(weights)) {
    w_big <- max(abs(W))
    if (w_big > 0) W <- W / .pow2_below(w_big)
  }
  S0 <- sum(W)

  if (S0 <= .Machine$double.eps * sum(abs(W))) {
    .warn_and_log(paste0("residual_morans_i(): degenerate weights: the weight ",
                         "matrix sums to %s, so Moran's I is not defined."),
                  format(sum(W_out), digits = 3))
    return(NULL)
  }

  # The response and the rebuilt design, read for the test below whatever
  # the null, so that the residuals are refused or scored the same way
  # under each.
  resp <- tryCatch(.morans_response(fit, ok), error = function(e) NULL)
  des  <- tryCatch(.morans_ols_design(fit, resid, ok, resp),
                   error = function(e) NULL)

  # Moran's I is a ratio of sums of the CENTRED residuals, unchanged by their
  # unit, and is not identified where they do not vary beyond rounding.  The
  # test was an absolute floor on their sum of squares, so residuals of real
  # spread in small units were refused as "zero residual variance", and the
  # residuals of an exact fit in large units were scored.  It now reads the
  # rounding of the response, and of an exact fit where the residuals are
  # the OLS residuals on the rebuilt design (.morans_no_spread()).  Constant
  # residuals are refused there too: centred they are all zero, and the
  # kurtosis below would be NaN.
  why <- .morans_no_spread(resid, resp, des)
  if (!is.na(why)) {
    .warn_and_log("residual_morans_i(): %s, so Moran's I is not identified.", why)
    return(NULL)
  }

  # The sums below are taken on the residuals divided by the power of two at
  # or below their largest absolute value, which is exact and leaves I as
  # it is, so that the squares and fourth powers neither underflow nor
  # overflow, and the residuals in any power-of-two unit give the same
  # numbers.  The kurtosis can move in the last bit against the unscaled
  # residuals: x^4 is pow(), which does not commute with the division.
  resid   <- resid / .pow2_below(max(abs(resid)))
  resid_c <- resid - mean(resid)
  ss_c    <- sum(resid_c^2)

  # --- Moran's I ---
  # sum(resid_c * (W %*% resid_c)) rather than crossprod(): see the dispatch
  # note in the variance block below.  The two are numerically identical.
  I <- (n / S0) * sum(resid_c * (W %*% resid_c)) / ss_c

  # NOTE for everything below: t(), rowSums(), colSums() and crossprod() are
  # plain base functions that do NOT dispatch to Matrix's S4 methods when
  # called from package code with Matrix loaded-but-not-attached, so sparse W
  # needs the Matrix:: generics explicitly (or, for crossprod, the
  # primitive-only rewrite used for I above).  Only primitives -- *, %*%, and
  # sum() -- dispatch on their own; crossprod is neither a primitive nor an
  # internal generic, which is why it belongs on this list and not with them.
  is_sparse <- inherits(W, "Matrix")

  # --- Choose the null -------------------------------------------------------
  # The exchangeable moments below are the moments of I for a vector whose
  # elements are equally likely in any order.  Model residuals are not such a
  # vector: they are orthogonal to the design matrix, which drags the true
  # E[I] well below -1/(n - 1) once the covariates are spatially smooth.  See
  # ?residual_morans_i, section "Which null, and when it is approximate", for
  # the measured size and power cost and for why "auto" refuses to apply the
  # OLS residual moments to a backend whose residuals are not OLS residuals.
  if (identical(null, "randomisation")) des <- NULL

  use_residual <- switch(null,
    randomisation = FALSE,
    auto          = !is.null(des) && isTRUE(des$is_ols),
    residual      = !is.null(des)
  )
  if (identical(null, "residual")) {
    if (is.null(des)) {
      .log_warn(paste0("residual_morans_i(): null = \"residual\" needs the design ",
                       "matrix, which cannot be rebuilt from this fit's ",
                       "`predictor_vars` and `data_sf`; using the randomisation ",
                       "null instead. The returned `null` element says which was used."))
    } else if (!isTRUE(des$is_ols)) {
      .log_warn(paste0("residual_morans_i(): null = \"residual\" was requested, but ",
                       "these residuals are not the OLS residuals of the response on ",
                       "the rebuilt design matrix, so the Cliff & Ord residual ",
                       "moments are an approximation here rather than exact."))
    }
  }

  mom <- NULL
  if (use_residual) {
    mom <- .morans_residual_moments(W = W, X = des$X, S0 = S0,
                                    is_sparse = is_sparse)
    if (is.null(mom) && !identical(null, "auto"))
      .log_warn(paste0("residual_morans_i(): the residual moments are not usable ",
                       "here (too few residual degrees of freedom); using the ",
                       "randomisation null instead."))
  }

  # The residual kurtosis the randomisation variance conditions on: reported
  # under both nulls, since it is what says how far the residuals are from
  # the Gaussian case the residual moments assume.
  m2 <- ss_c / n
  m4 <- sum(resid_c^4) / n
  b2 <- m4 / (m2^2)                            # kurtosis
  p_rank <- NA_integer_
  if (!is.null(mom)) {
    # --- Cliff & Ord (1981) sec. 8.3 residual moments ---
    null_used <- "residual"
    EI   <- mom$EI
    VI   <- mom$VI
    df_I <- mom$df
    p_rank <- as.integer(mom$p)
  } else {
    # --- Analytical expectation & variance (randomisation assumption) ---
    null_used <- "randomisation"
    EI   <- -1 / (n - 1)
    df_I <- n - 1

    # Cliff & Ord variance under randomisation
    # S1 = 0.5 * sum((W + t(W))^2) rewritten via the identity
    #    = sum(W^2) + sum(W * t(W))
    # so that sparse W never materialises the denser (W + t(W)) intermediate.
    Wt <- if (is_sparse) Matrix::t(W) else t(W)
    S1 <- sum(W * W) + sum(W * Wt)
    rs <- if (is_sparse) Matrix::rowSums(W) else rowSums(W)
    cs <- if (is_sparse) Matrix::colSums(W) else colSums(W)
    S2 <- sum((rs + cs)^2)

    A  <- n * ((n^2 - 3 * n + 3) * S1 - n * S2 + 3 * S0^2)
    D  <- (n - 1) * (n - 2) * (n - 3) * S0^2
    C  <- (n^2 - n) * S1 - 2 * n * S2 + 6 * S0^2
    VI <- (A - b2 * C) / D - EI^2
  }

  # is.finite() as well as > 0: a degenerate kurtosis (b2) can make VI NaN,
  # and `if (NaN > 0)` is an error rather than FALSE.
  sd_I <- if (is.finite(VI) && VI > 0) sqrt(VI) else NA_real_
  z    <- if (is.finite(sd_I) && sd_I > 0) (I - EI) / sd_I else NA_real_

  p <- if (is.finite(z)) {
    switch(alternative,
      two.sided = 2 * stats::pnorm(abs(z), lower.tail = FALSE),
      greater   = stats::pnorm(z, lower.tail = FALSE),
      less      = stats::pnorm(z, lower.tail = TRUE)
    )
  } else {
    NA_real_
  }

  # Whether the moments used are exact for these residuals: the residual
  # moments are exact for OLS residuals on the rebuilt design and an
  # approximation otherwise; the randomisation moments are exact for an
  # exchangeable vector, which model residuals are not.
  exact <- identical(null_used, "residual") && isTRUE(des$is_ols)
  # Classed so that printing the result shows the diagnostics rather than the
  # weight matrix.  `weights` is an n x n object, and a bare list autoprints
  # every element: the documented example `residual_morans_i(fit)` emitted
  # 1246 lines at n = 120.  `[` drops the class, so every existing way of
  # reading the result -- $, [[, unlist(), subsetting a few names -- is
  # unchanged.
  # The weight matrix is the one large thing here, and by default it is
  # described rather than carried: it is n x n, so at the n = 5000 the dense
  # fallback is capped at it is 191 MB, and even the sparse form at n = 500 is
  # 50.3 KB against the 3.2 KB everything else in this list occupies.  Most
  # uses of the result read the statistic and its moments, and a list of fits
  # scored one at a time used to pin one matrix per fit for as long as the
  # results were held.  `keep_weights = TRUE` returns it for the uses that
  # need the matrix itself -- recomputing I by hand, feeding the same
  # neighbours to another statistic, inspecting who neighbours whom.
  structure(
    list(observed = I, expected = EI, sd = sd_I, z = z,
         p_value = p, n = n, null = null_used, df = df_I,
         # What the moments were built from, which used to be discarded: the
         # weight matrix (row-standardised, k nearest neighbours by default),
         # the residual kurtosis, the design rank behind the residual null,
         # and whether the moments are exact for these residuals.
         weights = if (isTRUE(keep_weights)) W_out else NULL,
         kurtosis = as.numeric(b2), p = p_rank, exact = exact,
         # Always present, so that a NULL `weights` still says what the
         # statistic was computed with -- and why it is NULL.
         weights_summary = .morans_weights_summary(W_out, keep_weights)),
    class = c("morans_i", "list"))
}


#' Print a residual Moran's I result
#'
#' Prints the statistic, the null its moments come from and the evidence
#' behind them.  The weight matrix the result carries is described in one
#' line instead of printed.
#'
#' @param x An object of class \code{morans_i}, from
#'   \code{\link{residual_morans_i}()}.
#' @param ... Not used.
#' @return \code{x}, invisibly.
#' @seealso \code{\link{residual_morans_i}()}, which makes the object.
#' @family in-sample checks
#' @examplesIf requireNamespace("ranger", quietly = TRUE)
#' library(sf)
#' set.seed(1)
#' dat <- st_as_sf(
#'   data.frame(x = 5e5 + runif(80, 0, 1000), y = 5e6 + runif(80, 0, 1000),
#'              elev = rnorm(80)),
#'   coords = c("x", "y"), crs = 32632
#' )
#' dat$price <- 10 + 2 * dat$elev + rnorm(80)
#' fit <- fit_rf_model(dat, "price", "elev", num_trees = 100, seed = 1)
#' print(residual_morans_i(fit))
#' @export
print.morans_i <- function(x, ...) {
  cat(sprintf("Residual Moran's I = %.4f   (E[I] = %.4f, sd = %.4f)\n",
              x$observed, x$expected, x$sd))
  cat(sprintf("  z = %.3f, p = %.4g\n", x$z, x$p_value))
  cat(sprintf("  null: %s moments, %s for these residuals; n = %d, df = %d%s\n",
              x$null, if (isTRUE(x$exact)) "exact" else "approximate",
              x$n, x$df,
              if (is.finite(x$p)) sprintf(", design rank %d", x$p) else ""))
  cat(sprintf("  residual kurtosis %.3f (3 = Gaussian)\n", x$kurtosis))
  wsum <- x$weights_summary
  desc <- if (!is.null(wsum)) wsum$desc else .morans_weights_desc(x$weights)
  if (!is.null(wsum) && !isTRUE(wsum$kept))
    desc <- paste0(desc, "; not retained, keep_weights = TRUE to keep it")
  cat(sprintf("  weights: %s\n", desc))
  invisible(x)
}


#' One-line description of a Moran weight matrix
#'
#' Dimensions and storage always; the neighbours per row only for the sparse
#' representation, where the count is a cheap \code{tabulate()} on the row
#' indices.  Counting non-zeros on a DENSE n x n matrix would allocate
#' another one (100 MB at the n = 5000 the dense fallback is capped at), which
#' is not something a print method should do.
#'
#' @keywords internal
#' @noRd
.morans_weights_desc <- function(W) {
  if (is.null(W) || length(dim(W)) != 2L) return("not available")
  dims <- sprintf("%d x %d %s", nrow(W), ncol(W), class(W)[1L])
  if (inherits(W, "dgCMatrix")) {
    per <- tabulate(W@i + 1L, nrow(W))
    rng <- range(per)
    dims <- sprintf("%s, %s neighbour(s) per row", dims,
                    if (rng[1L] == rng[2L]) format(rng[1L])
                    else sprintf("%d-%d", rng[1L], rng[2L]))
  }
  dims
}


#' Structured description of a Moran weight matrix
#'
#' What \code{residual_morans_i()} keeps in place of the matrix itself when
#' \code{keep_weights = FALSE}: enough to say what the statistic was computed
#' with, at a fixed few hundred bytes against the matrix's \eqn{n^2} doubles.
#' The neighbour range comes from the sparse row indices and is \code{NA} for
#' a dense matrix, for the reason given above.
#'
#' @keywords internal
#' @noRd
.morans_weights_summary <- function(W, kept) {
  if (is.null(W) || length(dim(W)) != 2L)
    return(list(n = NA_integer_, storage = NA_character_,
                neighbours = c(NA_integer_, NA_integer_),
                kept = isTRUE(kept), desc = "not available"))
  nb <- if (inherits(W, "dgCMatrix")) range(tabulate(W@i + 1L, nrow(W)))
        else c(NA_integer_, NA_integer_)
  list(n = nrow(W), storage = class(W)[1L], neighbours = as.integer(nb),
       kept = isTRUE(kept), desc = .morans_weights_desc(W))
}


#' Compute residual Moran's I for every model in a named list of fits
#'
#' Convenience wrapper that calls \code{residual_morans_i()} on each
#' element and returns a data.frame suitable for joining to the metrics
#' table produced by \code{compare_models()}.
#'
#' @param fits Named list of \code{spatial_fit} objects.
#' @return A data.frame with columns \code{model}, \code{resid_morans_I},
#'   \code{resid_morans_z}, \code{resid_morans_p}, \code{resid_morans_null}
#'   (which null the p-value was computed against, per model) and
#'   \code{resid_morans_basis} (which residuals the statistic was computed
#'   on: \code{"out-of-bag"} for a fit whose \code{residuals()} are
#'   out-of-bag, \code{"in-sample"} otherwise, \code{NA} when no statistic
#'   was computed).  The residuals are always the fit's own, so the basis is
#'   never \code{"newdata"}.
#' @keywords internal
#' @noRd
.residual_morans_table <- function(fits) {
  # seq_along() rather than names(): fits[[nm]] returns the FIRST element of
  # that name, so duplicated names scored one fit repeatedly.  evaluate_insample()
  # now rejects duplicates outright, but positional indexing means this cannot
  # silently mis-report even if it is called directly.
  nms  <- names(fits)
  rows <- lapply(seq_along(fits), function(i) {
    mi <- residual_morans_i(fits[[i]])
    if (is.null(mi)) {
      data.frame(model = nms[i], resid_morans_I = NA_real_,
                 resid_morans_z = NA_real_, resid_morans_p = NA_real_,
                 resid_morans_null = NA_character_,
                 resid_morans_basis = NA_character_,
                 stringsAsFactors = FALSE)
    } else {
      # residual_morans_i() reads residuals(fit): the rows the model was
      # fitted to, whatever `newdata` compare_models() was given.  The same
      # rule as evaluate_insample()'s metric_basis without newdata: a
      # forest's are out-of-bag, every other backend's in-sample.
      data.frame(model = nms[i], resid_morans_I = mi$observed,
                 resid_morans_z = mi$z, resid_morans_p = mi$p_value,
                 resid_morans_null = mi$null,
                 resid_morans_basis =
                   if (isTRUE(fits[[i]]$info$fitted_are_oob)) "out-of-bag"
                   else "in-sample",
                 stringsAsFactors = FALSE)
    }
  })
  do.call(rbind, rows)
}


# ---------------------------------------------------------------------------
# evaluate_insample: metrics from already-fit spatial_fit objects
# ---------------------------------------------------------------------------

#' Compute the metrics of several fitted models
#'
#' Runs \code{\link{model_metrics}()} on each fit in a list and binds the
#' rows, with a \code{model} column and a \code{metric_basis} column saying
#' whether each row is in-sample, out-of-bag or on \code{newdata}.  It takes
#' a single \code{spatial_fit} too.  No model is refitted: the fitted values
#' are read with \code{fitted()}, and \code{newdata} is scored with
#' \code{predict()}.  \code{\link{compare_models}()} adds information criteria
#' and residual Moran's I to the same table.
#'
#' The metrics are those of \code{\link{model_metrics}()}: see its sections
#' "What the metrics are computed on" and "Percentage errors on responses
#' with zeros".
#'
#' @param fits A \code{spatial_fit} object, or a named list of them
#'   (e.g. \code{list(GWR = gwr_obj, Bayesian = bayes_obj)}).  The names are
#'   used as the model labels and every element must have one; an unnamed
#'   list is an error, and so are duplicated names.  \code{model} is the key
#'   the comparison table is assembled on, so two fits sharing a name cannot be
#'   told apart in the output.
#' @param newdata Optional sf object for out-of-sample evaluation.
#'   Must contain the response variable and all predictors.
#'   If NULL, in-sample metrics are computed.
#' @param ... Passed to \code{predict()} when \code{newdata} is given.
#'   Without \code{newdata} nothing reads them, so any argument here is an
#'   error, which catches a misspelt \code{newdata}.
#' @return A data.frame with one row per model and columns for
#'   model name, all regression metrics, and \code{metric_basis}: what the
#'   row's metrics were computed on, \code{"in-sample"} (fitted values),
#'   \code{"out-of-bag"} (an \code{rf_fit}'s fitted values, see "What the
#'   metrics are computed on") or \code{"newdata"}.  Rows with different
#'   bases do not compare like for like.  Nor do rows with different
#'   \code{n}, which a model gets where it cannot predict every row, and a
#'   warning gives the counts.  An element that is not a
#'   \code{spatial_fit} is skipped, with a logged warning, and has no row;
#'   a list in which no element is a \code{spatial_fit} is an error.
#' @family in-sample checks
#' @examplesIf requireNamespace("ranger", quietly = TRUE)
#' library(sf)
#' set.seed(1)
#' pts <- st_as_sf(
#'   data.frame(x = 5e5 + runif(60, 0, 1000), y = 5e6 + runif(60, 0, 1000),
#'              a = rnorm(60)),
#'   coords = c("x", "y"), crs = 32632
#' )
#' # An offset keeps the response away from zero, where MAPE is undefined.
#' pts$z <- 10 + 2 * pts$a + rnorm(60, 0, 0.3)
#' # Fit on 40 rows and keep 20 back, so the second call is out of sample.
#' fit <- fit_rf_model(pts[1:40, ], "z", "a", num_trees = 50, seed = 1)
#' evaluate_insample(fit)                           # out-of-bag for a forest
#' evaluate_insample(fit, newdata = pts[41:60, ])   # on the 20 held-out rows
#' @export
evaluate_insample <- function(fits, newdata = NULL, ...) {
  .check_dots_newdata(list(...), newdata, "evaluate_insample")
  # Accept a single fit

  if (inherits(fits, "spatial_fit")) {
    fits <- stats::setNames(list(fits), class(fits)[1L])
  }
  if (!is.list(fits) || length(fits) == 0L)
    stop("evaluate_insample(): `fits` must be a spatial_fit or a named list of them.")

  # The loop below is over names(fits), which is NULL for an unnamed list --
  # so lapply() would iterate zero times and this function would return NULL,
  # silently, having passed the check above.  compare_models() then turns that
  # NULL into a plain list and dies in seq_len(nrow(met_df)) with "argument
  # must be coercible to non-negative integer", nowhere near the real cause.
  nms <- names(fits)
  if (is.null(nms) || anyNA(nms) || !all(nzchar(nms)))
    stop("evaluate_insample(): `fits` must be a NAMED list of spatial_fit ",
         "objects -- the names label the models in the output. Supply them, ",
         "e.g. list(GWR = gwr_fit, Bayesian = bayes_fit).", call. = FALSE)

  # Duplicated names are silently WRONG rather than merely ambiguous.  `model`
  # is the join key compare_models() merges the metric and Moran's I tables on,
  # so two fits called "GWR" produced a 2 x 2 cross-join: four rows, every one
  # of them carrying the first fit's numbers (fits[[nm]] returns the first
  # match, so the second fit was never scored at all).
  dup <- unique(nms[duplicated(nms)])
  if (length(dup) > 0L)
    stop(sprintf(
      paste0("evaluate_insample(): `fits` has duplicated name(s) %s. The names ",
             "label the models and are the key the comparison table is built ",
             "on, so they must be unique -- give the fits distinct names, e.g. ",
             "list(GWR_bw50 = ..., GWR_bw80 = ...)."),
      paste(sQuote(dup), collapse = ", ")), call. = FALSE)

  # seq_along() rather than the names themselves: fits[[nm]] returns the first
  # element of that name, which is the other half of the duplicate-name bug.
  rows <- lapply(seq_along(fits), function(i) {
    obj <- fits[[i]]
    nm  <- nms[i]
    if (!inherits(obj, "spatial_fit")) {
      .log_warn("evaluate_insample(): '%s' is not a spatial_fit; skipping.", nm)
      return(NULL)
    }
    met <- model_metrics(obj, newdata = newdata, ...)
    # What the numbers were computed on, per row.  Without newdata a forest's
    # fitted() values are out-of-bag and every other backend's are in-sample,
    # and a table that set the two side by side unlabelled could rank the
    # models the wrong way round (GWR 0.77 in-sample against RF 0.82
    # out-of-bag, where RF's in-sample RMSE was 0.40).
    basis <- if (!is.null(newdata)) "newdata"
             else if (isTRUE(obj$info$fitted_are_oob)) "out-of-bag"
             else "in-sample"
    cbind(data.frame(model = nm, stringsAsFactors = FALSE), met,
          data.frame(metric_basis = basis, stringsAsFactors = FALSE))
  })

  # With every element skipped this returned NULL, not the documented
  # data.frame, and said so only in the log, which spatialkit_quiet() and
  # tryCatch(warning =) never see.
  out <- do.call(rbind, Filter(Negate(is.null), rows))
  if (is.null(out)) .stop_no_spatial_fit("evaluate_insample", "evaluate")
  # A model that predicts fewer rows is scored on fewer, often the easier
  # ones: a noisy proxy missing on the hard rows read RMSE 1.42 on 71 rows
  # beside the true driver's 2.45 on 100, where on those 71 the driver has
  # 0.72.  Only the `n` column said so.
  if (length(unique(out$n)) > 1L)
    .warn_and_log(paste0(
      "evaluate_insample(): the models are scored on different numbers of ",
      "rows (%s), so their errors do not compare: a model that leaves the ",
      "hard rows out looks better. Compare them on rows all of them predict, ",
      "or with compare_models_cv()."),
      paste(sprintf("%s: n = %s", out$model, out$n), collapse = ", "))
  # As many rows, but other ones: the counts agree and the errors still do not
  # compare.
  else if (nrow(out) > 1L && .scored_rows_differ(
             fits[match(out$model, nms)], newdata, out$n[1L], list(...)))
    .warn_and_log(paste0(
      "evaluate_insample(): the models are scored on the same number of rows ",
      "(%s) but not on the same rows, so their errors do not compare. Compare ",
      "them on rows all of them predict, or with compare_models_cv()."),
      out$n[1L])
  out
}


#' Were fits with equal row counts scored on different rows?
#'
#' On \code{newdata}, whether the fits have predictions for different rows of
#' it; asked only when some row was left out, since it predicts again.
#' Without it, whether the fits were trained on different rows.
#'
#' @param fits A list of \code{spatial_fit} objects.
#' @param newdata,predict_args As \code{evaluate_insample()} got them.
#' @param n The number of rows each was scored on.
#' @return \code{TRUE} or \code{FALSE}; \code{FALSE} when it cannot be told.
#' @keywords internal
#' @noRd
.scored_rows_differ <- function(fits, newdata, n, predict_args) {
  if (is.null(newdata)) {
    rs <- lapply(fits, .fit_rowset)
    if (any(vapply(rs, is.null, logical(1)))) return(FALSE)
    return(!all(vapply(rs[-1L], .same_rowset_xy, logical(1), rs[[1L]])))
  }
  if (!isTRUE(n < nrow(newdata))) return(FALSE)
  newdata <- .int64_to_double(
    newdata, unlist(lapply(fits, function(f) c(f$response_var, f$predictor_vars))))
  d <- sf::st_drop_geometry(newdata)
  scored <- lapply(fits, function(f) tryCatch({
    y <- suppressWarnings(as.numeric(d[[f$response_var]]))
    yh <- suppressWarnings(.scored_one_per_row(f, newdata, predict_args)$yhat)
    which(is.finite(y) & is.finite(yh))
  }, error = function(e) NULL))
  if (any(vapply(scored, is.null, logical(1)))) return(FALSE)
  !all(vapply(scored[-1L], identical, logical(1), scored[[1L]]))
}


#' Refuse a list of fits in which nothing is a spatial_fit
#'
#' @param caller The exported function's name, for the message.
#' @param verb What there is nothing to do ("evaluate", "compare").
#' @keywords internal
#' @noRd
.stop_no_spatial_fit <- function(caller, verb) {
  stop(sprintf(paste0("%s(): no element of `fits` is a spatial_fit, so there ",
                      "is nothing to %s. Pass fits from fit_rf_model(), ",
                      "fit_gwr_model(), fit_bayesian_spatial_model() or ",
                      "new_spatial_fit()."), caller, verb), call. = FALSE)
}


# ---------------------------------------------------------------------------
# compare_models: pure comparison from a list of fit objects
# ---------------------------------------------------------------------------

#' Compare fitted models in sample
#'
#' The table from \code{\link{evaluate_insample}()}, plus AICc (GWR), LOOIC
#' (Bayesian GP), convergence and GP-adequacy flags and the residual Moran's
#' I of each fit.  No model is refitted.  For scores on held-out blocks use
#' \code{\link{compare_models_cv}()}.
#'
#' The metrics are those of \code{\link{model_metrics}()}: see its sections
#' "What the metrics are computed on" and "Percentage errors on responses
#' with zeros".
#'
#' @param fits A \code{spatial_fit}, or a named list of them.  The names
#'   label the rows and must be unique (see \code{\link{evaluate_insample}()});
#'   a single fit is labelled by its class.
#' @param newdata Optional sf object of held-out rows, carrying the response
#'   and the predictors.
#' @param ... Passed to \code{predict()} when \code{newdata} is given.
#'   Without \code{newdata} nothing reads them, so any argument here is an
#'   error, which catches a misspelt \code{newdata}.
#' @return A data.frame with one row per model and these columns:
#'   \describe{
#'     \item{\code{model} and the metric columns}{As in
#'       \code{\link{evaluate_insample}()}.}
#'     \item{\code{metric_basis}}{What each row's metrics were computed on
#'       (see \code{\link{evaluate_insample}}).  A table that mixes
#'       \code{"out-of-bag"} and \code{"in-sample"} rows does not rank the
#'       models, and says so in the log.}
#'     \item{\code{AICc} (GWR) and \code{LOOIC} (Bayesian)}{Sums over the
#'       rows a model was fitted to, so each column is set to \code{NA}, with
#'       a warning, when the fits carrying it were fitted to different rows
#'       (a predictor with missing values drops rows, for example) or to
#'       different responses (a transformed response on the same rows), and
#'       the warning says which.}
#'     \item{\code{convergence_ok}}{\code{TRUE} or \code{FALSE} for a
#'       Bayesian fit whose convergence was checked (see
#'       \code{\link{fit_bayesian_spatial_model}}) and for a GAM, and
#'       \code{NA} otherwise.  A
#'       fit that did not converge is ranked like the others, so it also
#'       raises a warning.}
#'     \item{\code{gp_adequacy}}{What the posterior of a Bayesian fit said
#'       about its Gaussian-process basis (\code{"ok"},
#'       \code{"below_resolution"}, \code{"unresolved_short_range"},
#'       \code{"no_signal_above_floor"} or \code{"not_checked"}; see "What the
#'       basis resolves" in \code{\link{fit_bayesian_spatial_model}}) and
#'       \code{NA} for the other backends.  A basis found too coarse scores
#'       like one that was adequate, so read the column beside the metrics.}
#'     \item{\code{resid_morans_I}, \code{resid_morans_z},
#'       \code{resid_morans_p}}{Moran's I of the residuals, from
#'       \code{\link{residual_morans_i}()}.}
#'     \item{\code{resid_morans_null}}{The null each model was scored
#'       against, since that choice is per fit and governs how much the
#'       p-value is worth.}
#'     \item{\code{resid_morans_basis}}{Which residuals the statistic was
#'       computed on: always those of the rows the model was fitted to, also
#'       when \code{newdata} is given, so the column reads
#'       \code{"in-sample"}, or \code{"out-of-bag"} for a forest, and never
#'       \code{"newdata"}.  Beside \code{metric_basis = "newdata"} the Moran
#'       columns describe the training residuals, not the prediction errors
#'       on \code{newdata}, and the two can differ in sign.}
#'   }
#'   A significant p-value is noted in the log (not raised as an R warning):
#'   positive autocorrelation as structure the model may have missed,
#'   negative (\code{resid_morans_z < 0}) as the alternating residuals of a
#'   model that tracks its data closely.  Read the caveats in
#'   \code{\link{residual_morans_i}()} before treating silence as evidence of
#'   no residual structure.
#' @family in-sample checks
#' @examplesIf requireNamespace("ranger", quietly = TRUE)
#' library(sf)
#' set.seed(1)
#' pts <- st_as_sf(
#'   data.frame(x = 5e5 + runif(60, 0, 1000), y = 5e6 + runif(60, 0, 1000),
#'              a = rnorm(60), b = rnorm(60)),
#'   coords = c("x", "y"), crs = 32632
#' )
#' # An offset keeps the response away from zero, where MAPE is undefined.
#' pts$z <- 10 + 2 * pts$a - pts$b + rnorm(60, 0, 0.3)
#' # Two predictor sets for the same learner: the model that leaves `b` out
#' # against the one that has it.  These are out-of-bag numbers;
#' # compare_models_cv() scores the same question on spatial folds.
#' fits <- list(
#'   a_only  = fit_rf_model(pts, "z", "a", num_trees = 100, seed = 1),
#'   a_and_b = fit_rf_model(pts, "z", c("a", "b"), num_trees = 100, seed = 1))
#' cmp <- compare_models(fits)
#' cmp[, c("model", "RMSE", "R2", "metric_basis", "resid_morans_I",
#'         "resid_morans_p")]
#' @export
compare_models <- function(fits, newdata = NULL, ...) {
  .check_dots_newdata(list(...), newdata, "compare_models")
  # Wrap a bare fit exactly as evaluate_insample() does.  Without this, a
  # single spatial_fit passes the is.list() check below (a fit *is* a list),
  # and every downstream loop then iterates the fit's own components instead
  # of a set of models -- yielding all-NA Moran's I columns and one
  # "'fit' is not a spatial_fit object" log line per component.
  if (inherits(fits, "spatial_fit"))
    fits <- stats::setNames(list(fits), class(fits)[1L])
  if (!is.list(fits) || length(fits) == 0L)
    stop("compare_models(): `fits` must be a spatial_fit or a non-empty named list of them.")
  # evaluate_insample() warns-and-skips any element that is not a spatial_fit,
  # and when EVERY element is skipped it now stops -- in its own name.  Say it
  # here in this function's, before the call.  (It used to return NULL, which
  # `met_df$AICc <- NA_real_` turned into a bare list, and seq_len(nrow(NULL))
  # aborted with "argument must be coercible to non-negative integer".)
  if (!any(vapply(fits, inherits, logical(1), what = "spatial_fit")))
    .stop_no_spatial_fit("compare_models", "compare")

  met_df <- evaluate_insample(fits, newdata = newdata, ...)

  # Append model-specific information criteria
  met_df$AICc  <- NA_real_
  met_df$LOOIC <- NA_real_
  met_df$bandwidth_is_fallback <- NA
  # TRUE / FALSE as fit_bayesian_spatial_model() judged the sampler, NA for
  # other backends and for a Bayesian fit whose checks were not run.
  met_df$convergence_ok <- NA
  # What the posterior said about the GP basis ($info$gp_adequacy$status),
  # NA for other backends and for a fit saved before the status existed.  A
  # basis found too coarse scores like one that was adequate, so the table
  # has to say which rows those are.
  met_df$gp_adequacy <- NA_character_
  for (i in seq_len(nrow(met_df))) {
    nm <- met_df$model[i]
    # By index, not fits[[nm]]: name lookup returns the FIRST match, so with two
    # fits of one name every row read the same object.  evaluate_insample() now
    # rejects duplicate names outright, and match() keeps this loop correct
    # rather than merely lucky.  met_df can be shorter than `fits` when a
    # non-spatial_fit element was skipped, so the mapping is by name, not order.
    obj <- fits[[match(nm, names(fits))]]
    if (inherits(obj, "gwr_fit")) {
      met_df$AICc[i] <- obj$info$AICc %||% NA_real_
      is_fb <- isTRUE(obj$info$bandwidth_is_fallback)
      met_df$bandwidth_is_fallback[i] <- is_fb
      if (is_fb) {
        warning(
          sprintf(
            "compare_models(): GWR model '%s' used a fallback bandwidth (%s). Metrics may be unreliable; consider re-fitting with an explicit bandwidth.",
            nm, .fmt_bw(obj$info$bandwidth, obj$info$adaptive)
          ),
          call. = FALSE
        )
      }
    }
    if (inherits(obj, "bayesian_fit")) {
      met_df$LOOIC[i] <- obj$info$looic %||% NA_real_
      ok <- obj$info$convergence_ok
      met_df$convergence_ok[i] <- if (is.logical(ok) && length(ok) == 1L) ok else NA
      st <- obj$info$gp_adequacy$status
      met_df$gp_adequacy[i] <- if (is.character(st) && length(st) == 1L) st
                               else NA_character_
      # The fit raised its own warning (class spatialkit_convergence) when
      # it was made, naming the checks that failed: divergent transitions,
      # R-hat, effective sample size, E-BFMI.  That was another call, and
      # the row is ranked here like the others, so it is said again.
      if (isFALSE(ok))
        .warn_and_log(paste0("compare_models(): the sampler of Bayesian model ",
                             "'%s' did not converge (see print() on the fit, ",
                             "or its $info$convergence_diagnostics); its ",
                             "metrics and LOOIC come from an unreliable ",
                             "posterior."), nm)
    }
    if (inherits(obj, "gam_fit")) {
      ok <- isTRUE(obj$info$converged)
      met_df$convergence_ok[i] <- ok
      if (!ok)
        .warn_and_log(paste0("compare_models(): GAM '%s' did not converge; its ",
                             "metrics come from a fit that should not be ",
                             "interpreted."), nm)
    }
  }

  # AICc and LOOIC are sums over the observations a model was fitted to, so
  # they compare only between fits of the SAME rows: a predictor with missing
  # values drops rows, and model B on 50 rows showed LOOIC 32.2 against A's
  # 54.8 on 70, where on B's 50 rows A scored 30.9 -- the better model read as
  # 22.6 worse.  loo::loo_compare() refuses that comparison; here a column
  # whose fits differ in their rows is blanked, with a warning.
  for (ic in c("AICc", "LOOIC")) {
    has <- which(is.finite(met_df[[ic]]))
    if (length(has) < 2L) next
    rs <- lapply(has, function(i) .fit_rowset(fits[[match(met_df$model[i], names(fits))]]))
    if (any(vapply(rs, is.null, logical(1)))) next
    if (all(vapply(rs[-1L], .same_rowset, logical(1), rs[[1L]]))) next
    # The fingerprint includes the response, so two fits of the same rows with
    # different responses (price and log(price)) fail it too.  Blanking is
    # right there as well, but the warning said "different rows" and advised
    # refitting on the same rows, which they already were.
    if (all(vapply(rs[-1L], .same_rowset_xy, logical(1), rs[[1L]]))) {
      resp <- vapply(has, function(i) {
        rv <- fits[[match(met_df$model[i], names(fits))]]$response_var
        if (is.character(rv) && length(rv) >= 1L) rv[1L] else NA_character_
      }, character(1))
      .warn_and_log(paste0(
        "compare_models(): %s is a sum over the rows a model was fitted to, ",
        "and the models carrying it were fitted to the same rows but to ",
        "different responses (%s), so it is set to NA: an information ",
        "criterion compares models of the same response only."),
        ic,
        if (length(unique(resp)) > 1L)
          paste(sprintf("%s: %s", met_df$model[has], resp), collapse = ", ")
        else sprintf("the values of '%s' differ between %s", resp[1L],
                     paste(met_df$model[has], collapse = ", ")))
      met_df[[ic]] <- NA_real_
      next
    }
    .warn_and_log(paste0(
      "compare_models(): %s is a sum over the rows a model was fitted to, and ",
      "the models carrying it were fitted to different rows (%s), so it is ",
      "set to NA: compared across different rows it can rank the models the ",
      "wrong way round. Refit them on the same rows to compare them."),
      ic, paste(sprintf("%s: n = %d", met_df$model[has],
                        vapply(rs, `[[`, integer(1), "n")), collapse = ", "))
    met_df[[ic]] <- NA_real_
  }

  # A table mixing out-of-bag and in-sample rows (a forest beside anything
  # else, without newdata) compares unlike numbers; metric_basis says which is
  # which, and this says that it matters.
  if (length(unique(met_df$metric_basis)) > 1L)
    .log_warn(paste0("compare_models(): the metrics mix bases (%s); ",
                     "out-of-bag and in-sample errors are not comparable, so ",
                     "use newdata or compare_models_cv() to rank these models."),
              paste(sprintf("%s: %s", met_df$model, met_df$metric_basis),
                    collapse = ", "))

  # --- Post-fit residual spatial autocorrelation check ---
  # Computed on each fit's own residuals, whatever `newdata` is.  With
  # newdata the row's metric_basis reads "newdata", and the Moran columns
  # beside it used to carry no basis of their own: a GWR row showed newdata
  # RMSE beside I = -0.097 from its training residuals, where the newdata
  # errors had I = +0.111.  resid_morans_basis says which they are.
  moran_df <- .residual_morans_table(fits)
  met_df   <- merge(met_df, moran_df, by = "model", all.x = TRUE, sort = FALSE)

  # Log a caution for models whose residuals still show significant spatial
  # autocorrelation (alpha = 0.05, two-sided).  The direction decides what it
  # means, and it is read from z, not from I: E[I] is negative, so an I just
  # below 0 can still be positive autocorrelation.  Negative z -- residuals
  # anti-correlated with their neighbours -- is what in-sample residuals of a
  # GP or GWR fit that tracks the data closely look like, the opposite of
  # structure the model missed, and was reported as the latter.
  for (i in seq_len(nrow(met_df))) {
    p_val <- met_df$resid_morans_p[i]
    I_val <- met_df$resid_morans_I[i]
    z_val <- met_df$resid_morans_z[i]
    # Which residuals, said in the line: with `newdata` the reader would
    # otherwise take them for the prediction errors on it.
    basis <- met_df$resid_morans_basis[i]
    basis <- if (is.character(basis) && !is.na(basis)) basis else "in-sample"
    if (is.finite(p_val) && p_val < 0.05) {
      if (is.finite(z_val) && z_val < 0)
        .log_warn(
          paste0("compare_models(): the %s residuals of '%s' show significant ",
                 "negative spatial autocorrelation (Moran's I = %.4f, ",
                 "p = %.4g): neighbouring residuals alternate in sign, as ",
                 "in-sample residuals of a model that tracks the data closely ",
                 "(a GP, a small-bandwidth GWR) do. That points to ",
                 "over-fitting, not to missed spatial structure."),
          basis, met_df$model[i], I_val, p_val)
      else
        .log_warn(
          paste0("compare_models(): the %s residuals of '%s' show significant ",
                 "spatial autocorrelation (Moran's I = %.4f, p = %.4g). ",
                 "The model may not fully capture the spatial structure."),
          basis, met_df$model[i], I_val, p_val
        )
    }
  }

  met_df
}


#' The rows a fit was fitted to, as a comparable fingerprint
#'
#' For \code{compare_models()}'s information-criterion check.  Fits do not
#' reliably carry \code{..row_id}, so the fingerprint is the row count, the
#' sorted response and the sorted coordinates (in EPSG:4326 when the data
#' has a CRS).  Sorting each margin separately keeps the comparison stable
#' under the last-digit noise of a reprojection.  A row of a projected CRS
#' with a coordinate beyond \code{.LONLAT_MOVE_MAX} is not moved and gives
#' \code{NA} (\code{.lonlat_of_placed()}).  \code{own} holds the rows in the
#' CRS they were given in, unsorted.
#'
#' @param fit A \code{spatial_fit}.
#' @return A list, or \code{NULL} when the fit's data cannot be read.
#' @keywords internal
#' @noRd
.fit_rowset <- function(fit) {
  tryCatch({
    d <- fit$data_sf
    y <- as.numeric(sf::st_drop_geometry(d)[[fit$response_var]])
    g <- sf::st_geometry(d)
    if (!all(sf::st_geometry_type(g, by_geometry = TRUE) == "POINT"))
      g <- suppressWarnings(sf::st_centroid(g))
    lonlat <- !is.na(sf::st_crs(g))
    own_g  <- g
    # A projected row with a coordinate beyond .LONLAT_MOVE_MAX is emptied
    # before the move and gives NA, which matches NA: moved from Web
    # Mercator at x = 1e20 it never came back from PROJ.
    if (lonlat) g <- suppressWarnings(.lonlat_of_placed(g))
    xy <- sf::st_coordinates(g)
    if (!length(y) || nrow(xy) != length(y)) return(NULL)
    own <- .get_row_record(d, "read_in")
    if (is.null(own) || !identical(nrow(own$xy), length(y)))
      own <- list(crs = sf::st_crs(d), xy = sf::st_coordinates(own_g)[, 1:2, drop = FALSE])
    # Such a row is NA here too, and is not moved by .same_rowset_xy() either.
    if (!is.na(own$crs) && !.is_longlat(own$crs))
      own$xy[!is.finite(rowSums(own$xy)) |
               rowSums(abs(own$xy) > .LONLAT_MOVE_MAX) > 0, ] <- NA_real_
    list(n = length(y), y = sort(y, na.last = TRUE),
         x1 = sort(xy[, 1L], na.last = TRUE), x2 = sort(xy[, 2L], na.last = TRUE),
         lonlat = lonlat, own = own)
  }, error = function(e) NULL)
}

#' Do two \code{.fit_rowset()} fingerprints describe the same rows?
#'
#' The same rows with the same response: \code{.same_rowset_xy()} compares
#' the locations alone, so that a caller can tell a different response on the
#' same rows from different rows.
#' @keywords internal
#' @noRd
.same_rowset <- function(a, b) {
  # The tolerance is a part of the response's spread plus its rounding
  # (.same_values_tol()), with no floor in its units: a floor of 1 read two
  # responses below 1e-10 as one, and a part of the response's size read a
  # response at 1e12 and the same plus 50 as one.
  .same_rowset_xy(a, b) &&
    .rowset_close(a$y, b$y, .same_values_tol(a$y, rel = 1e-10))
}

#' Do two \code{.fit_rowset()} fingerprints sit at the same locations?
#'
#' Within 1e-6 degrees when the data has a CRS (the fingerprint is then in
#' EPSG:4326), otherwise within 1e-9 of the coordinates' spread plus their
#' rounding (\code{.same_values_tol()}), in any unit and at any origin.
#'
#' Two copies of a layer on different datums can lie metres apart in EPSG:4326:
#' PROJ picks the path between two datums by place, by CRS and by direction, so
#' the way back is not always the way there.  Rows that differ there are
#' compared again from the coordinates each layer was given with, and may differ
#' by as much as PROJ's own paths between the two CRSs part for them.  Between
#' CRSs on one datum the paths agree and the tolerance stays 1e-6 degrees.
#' @keywords internal
#' @noRd
.same_rowset_xy <- function(a, b) {
  if (a$n != b$n || !identical(a$lonlat, b$lonlat)) return(FALSE)
  tol_xy <- if (a$lonlat) 1e-6
            else .same_values_tol(a$x1, a$x2, rel = 1e-9)
  if (.rowset_close(a$x1, b$x1, tol_xy) && .rowset_close(a$x2, b$x2, tol_xy))
    return(TRUE)
  if (!a$lonlat || is.null(a$own) || is.null(b$own) ||
      identical(a$own$crs, b$own$crs))
    return(FALSE)
  # Where the rows lie in EPSG:4326, by the direct path and by way of the
  # other layer's CRS and back, and how far those paths part for these rows.
  placed <- function(from, via) {
    ll <- sf::st_crs(4326)
    g  <- sf::st_geometry(sf::st_as_sf(as.data.frame(from$xy), coords = 1:2,
                                       crs = from$crs, na.fail = FALSE))
    to  <- function(g, crs) if (sf::st_crs(g) == crs) g else suppressWarnings(
      if (crs == ll) .lonlat_of_placed(g) else .transform_keep_unlocated(g, crs))
    one <- to(g, ll)
    xy  <- sf::st_coordinates(one)[, 1:2, drop = FALSE]
    apart <- vapply(list(to(to(g, via), ll), to(to(one, via), ll), to(to(one, from$crs), ll)),
                    function(p) {
                      d <- sf::st_coordinates(p)[, 1:2] - xy
                      # 180 and -180 are one meridian.
                      max(abs(d - 360 * round(d / 360)), na.rm = TRUE)
                    }, numeric(1))
    list(xy = xy, apart = max(apart))
  }
  tryCatch({
    p <- placed(a$own, b$own$crs)
    q <- placed(b$own, a$own$crs)
    tol <- 1e-6 + p$apart + q$apart
    is.finite(tol) && all(vapply(1:2, function(j)
      .rowset_close(sort(p$xy[, j], na.last = TRUE), sort(q$xy[, j], na.last = TRUE), tol),
      logical(1)))
  }, error = function(e) FALSE)
}

#' A margin for reading two copies of the same values as one
#'
#' \code{rel} of the values' spread (the largest range of the vectors given)
#' plus eight units in the last place of their largest size.  The second term
#' covers the rounding of values held at a large offset; the margin does not
#' grow with the origin otherwise.  A part of the values' size was 1000 units
#' at an offset of 1e12, so data moved by 500 units passed as the same.
#' Values all equal give their rounding alone, and values all 0 give 0.
#'
#' @param ... Numeric vectors; values that are not finite are left out.
#' @param rel The part of the spread.
#' @return A single non-negative number.
#' @keywords internal
#' @noRd
.same_values_tol <- function(..., rel) {
  vs <- lapply(list(...), function(v) {
    v <- as.numeric(v)
    v[is.finite(v)]
  })
  vs <- vs[lengths(vs) > 0L]
  if (!length(vs)) return(0)
  # Halves first, so a spread near the largest double does not overflow.
  half <- max(vapply(vs, function(v) max(v) / 2 - min(v) / 2, numeric(1)))
  2 * rel * half + 8 * .Machine$double.eps * max(abs(unlist(vs)))
}

#' Two sorted margins equal within \code{tol}, \code{NA} matching \code{NA}
#' @keywords internal
#' @noRd
.rowset_close <- function(u, v, tol) {
  d <- abs(u - v)
  all((is.na(u) & is.na(v)) | (!is.na(d) & d <= tol))
}


# ---------------------------------------------------------------------------
# compare_models_cv: cross-validated comparison
# ---------------------------------------------------------------------------

#' Compare models on the same cross-validation folds
#'
#' Cross-validates one or more backends on one set of folds and returns a
#' comparison table.  Unlike \code{\link{compare_models}()}, this fits the
#' models, once per fold.
#'
#' @param data_sf An sf object.  When the folds are built here, a feature
#'   that is not a point is reduced to one, and the layer is read in x and y
#'   (see \link{spatialkit-geometry}).
#' @param response_var Response column name.
#' @param predictor_vars Predictor column names.
#' @param models Character vector: any subset of \code{c("GWR", "Bayesian",
#'   "RF", "GAM")}, in any order.  Each is cross-validated on the same \code{folds}.
#'   Names outside that set raise a warning and are dropped; if nothing
#'   recognised remains, this is an error.  A recognised model whose backend
#'   package is not installed is dropped with a message, so the call still
#'   returns the models that could run.  If none of the requested backends is
#'   installed, the call stops with \code{"no viable models."}.  Guard with
#'   \code{requireNamespace()} when the model set is not known in advance.
#' @param k Number of folds to build when \code{folds} is \code{NULL}; not
#'   read when \code{folds} is supplied.  Default 5.
#' @param seed RNG seed. Default 123.
#' @param folds Optional fold definitions, in any of three shapes: a
#'   \code{\link{make_folds}()} return value; a bare list of
#'   \code{list(train =, test =)} pairs of \code{..row_id} values; or a
#'   vector of fold labels, one per row, which becomes leave-that-label-out
#'   splits (\code{blockCV::cv_spatial()} returns one as
#'   \code{$folds_ids}).  Train and test must be disjoint (a fold that
#'   trains on its own test rows is not a cross-validation split and is refused
#'   with an error), a row named more than once in one fold's \code{test} is
#'   held out once there, with a warning, and IDs naming no row in the prepared data are dropped with
#'   a logged count (expected when rows were removed for missing values; a sign
#'   the folds came from other data when they were not).  When it is
#'   \code{NULL}, one set of \code{block_kfold} folds is built and every
#'   model is scored on it.
#'   With \code{folds = NULL} the score estimates the error at the distance
#'   the block grid built here puts between the held-out points and their
#'   training data, which overstates the error of a map where the samples
#'   cover the area it predicts over.  The excess is how much the model's
#'   error grows from the map's distances to the data to the block grid's,
#'   and is small for a model whose error changes little with the distance
#'   from the data.  \code{\link{fold_separation}()}
#'   with \code{prediction_points} compares the held-out distances with those
#'   of the locations the model will predict at, and
#'   \code{make_folds(method = "knndm", prediction_points = )} builds folds
#'   matched to them.
#' @param boundary Optional polygon sf/sfc.  When the folds are built here,
#'   the block grid is clipped to it, as in \code{\link{make_folds}()}.  It is
#'   also passed to each backend's \code{cv_*()} function, which reads it as
#'   \code{\link{cv_spatial}()} does, with supplied \code{folds} too: data
#'   without a CRS are aligned to it, and lon/lat data are projected to its CRS
#'   (or to the one \code{\link{ensure_projected}()} chooses for it).
#'   Projected data keep their CRS, whatever the boundary's, so a
#'   \code{block_size}, a fixed GWR \code{bandwidth} or a
#'   \code{gp_resolution} stays in the units of the data.
#' @param pointize How a feature that is not a point is reduced to one (see
#'   \code{\link{coerce_to_points}()}); default \code{"auto"}.  It also
#'   decides where a
#'   polygon or line row falls in the shared blocks, so each row is placed by
#'   the point every model is fitted at.
#' @param gwr_args Extra arguments for \code{\link{cv_gwr}}.  Only names that
#'   are formal arguments of \code{cv_gwr()} are forwarded (it has no
#'   \code{...}), so entries meant for \code{fit_gwr_model()} alone (e.g.
#'   \code{longlat}) cannot be passed this way.  Anything dropped is named in a
#'   warning; call \code{cv_gwr()} directly if you need it.
#' @param bayes_args Extra arguments for \code{fit_bayesian_spatial_model()}.
#'   Forwarded whole as \code{cv_bayes(fit_args = )}, so an unrecognised name
#'   raises an error from \code{fit_bayesian_spatial_model()} and is not
#'   dropped silently.  \code{compute_loo}, \code{boundary} and
#'   \code{pointize} are overridden by the CV internals.
#' @param rf_args Extra arguments for \code{\link{cv_rf}}, which passes
#'   anything it does not recognise on to \code{\link{fit_rf_model}} and thence
#'   to \code{ranger::ranger()}.
#' @param gam_args Extra arguments for \code{\link{cv_gam}()}, such as
#'   \code{list(family = "poisson")}.
#' @param summary \code{"mean"} or \code{"median"} for the Bayesian GP's
#'   predictions.
#' @param quiet Logical; suppress this function's progress \code{message()}s.
#'   It does not silence R warnings, nor the package's console log echo
#'   (see \code{\link{spatialkit_quiet}} for that). Default \code{FALSE}.
#' @param block_size Optional minimum block edge length for the shared spatial
#'   CV blocks (projected CRS units), passed to \code{\link{make_folds}()}
#'   when \code{folds} is \code{NULL}.  Default \code{NULL}.  Beside
#'   supplied \code{folds} it has nothing to size and raises a warning
#'   (class \code{spatialkit_fold_args_ignored}); so does
#'   \code{auto_range = TRUE}.
#' @param auto_range Logical.  If \code{TRUE} and \code{folds} is \code{NULL},
#'   the autocorrelation range of the response (detrended on
#'   \code{predictor_vars}) is estimated and used as the minimum block size of
#'   the shared folds, as in \code{\link{make_folds}()}.  Default
#'   \code{FALSE}: geometric blocks.  Either
#'   way the fold set is built once and every backend is scored on it.  When
#'   it cannot be built (a \code{block_size} or estimated range that leaves a
#'   single block, say) the call is an error, as it is for each backend on
#'   its own; no model is scored on a design other than the one asked for.
#' @param metrics Optional scoring function of your own, handed to every
#'   backend's \code{cv_*()}: a \code{function(y, yhat)} returning a named
#'   numeric vector, applied per fold and to each backend's pooled
#'   predictions, whose names become columns of \code{by_fold} and
#'   \code{overall} beside the built-in ones.  See "Your own metrics" on
#'   \code{\link{cv_spatial}()} for the contract.  Because the backends
#'   are scored on the same folds and, in \code{overall}, on the same rows
#'   (see Value), the columns are comparable across rows of \code{overall}.
#' @section Coverage and CRPS in the overall table:
#' A model can predict well on average and still be badly calibrated, so a
#' comparison read from RMSE alone can prefer the model whose uncertainty is
#' wrong.  Heaton et al. (2019) found good point prediction routinely
#' alongside poor interval coverage.  When \code{"Bayesian"} is among the
#' models that ran, \code{overall} therefore also carries the columns of
#' \code{cv_bayes()$predictive_coverage}: \code{coverage_50},
#' \code{coverage_80}, \code{coverage_95} (the share of held-out rows inside
#' the posterior predictive interval at each level, averaged across folds
#' weighted by each fold's \code{n_pred}) and \code{mean_CRPS} (the
#' continuous ranked probability score, lower is better).  They are \code{NA}
#' on the GWR, RF and GAM rows, which produce point predictions and no draws, and
#' absent when no Bayesian GP ran.  Read coverage against its nominal
#' level: 0.95 at \code{coverage_95} is calibrated, well below it is
#' overconfident, well above it is wider than it needs to be.
#' @section Rows the overall table is computed on:
#' Shared folds do not guarantee shared rows: a model that fails on a fold
#' (GWR with a fixed bandwidth across a gap in the data, say) or predicts
#' \code{NA} for some rows pools fewer rows, usually without the hardest
#' ones.  When the models predicted different rows, the function warns and
#' recomputes every model's pooled metrics, your own \code{metrics}
#' included, on the rows all of them predicted, so \code{n_pred} is the same
#' on every row that has predictions; a model that predicted nothing stays
#' an \code{NA} row.  Each model's metrics over all the rows it predicted
#' stay in its \code{*_cv} element and in \code{attr(overall, "all_rows")},
#' a table of the same shape.  \code{by_fold} and the Bayesian coverage and
#' CRPS columns are per fold and are not recomputed.
#'
#' Every model is cross-validated on the layer as passed, so the warnings
#' \code{\link{prep_model_data}()} raises about that layer (class
#' \code{spatialkit_rows_dropped}, counting the incomplete rows dropped,
#' and \code{spatialkit_constant_predictor}) are raised once for the
#' comparison, not once per model.
#'
#' Only the models that ran appear, so check which names are present: a
#' backend whose package is missing is dropped with a message.  When no
#' requested backend is available the function stops with
#' \code{"no viable models."} rather than returning an empty comparison.
#' @return A list with these elements:
#'   \describe{
#'     \item{\code{overall}}{One row per model with the pooled metrics,
#'       \code{n_pred} (the rows they are computed on, see "Rows the overall
#'       table is computed on"), the coverage and CRPS columns described in
#'       "Coverage and CRPS in the overall table" when a Bayesian GP ran,
#'       and \code{model} as its last column.  \code{MAPE} and \code{SMAPE}
#'       skip rows whose denominator is zero; \code{n_MAPE} and
#'       \code{n_SMAPE} count the rows they used, and for a count or other
#'       non-Gaussian response RMSE, MAE and the Bayesian GP's CRPS are the
#'       numbers to compare (see "Percentage errors on responses with zeros"
#'       and "Which metrics survive a non-Gaussian response" in
#'       \code{\link{model_metrics}()}).}
#'     \item{\code{by_fold}}{The \code{fold_metrics} of every model that
#'       ran, stacked, with a \code{model} column.}
#'     \item{\code{gwr_cv}, \code{bayes_cv}, \code{rf_cv}, \code{gam_cv}}{The
#'       full \code{\link{cv_gwr}()}, \code{\link{cv_bayes}()},
#'       \code{\link{cv_rf}()} and \code{\link{cv_gam}()} result of each model that ran.}
#'   }
#' @references
#' Heaton, M. J., Datta, A., Finley, A. O., Furrer, R., Guinness, J.,
#' Guhaniyogi, R., Gerber, F., Gramacy, R. B., Hammerling, D., Katzfuss, M.,
#' Lindgren, F., Nychka, D. W., Sun, F. and Zammit-Mangion, A. (2019). A case
#' study competition among methods for analyzing large spatial data.
#' \emph{Journal of Agricultural, Biological and Environmental Statistics},
#' 24(3), 398--425. \doi{10.1007/s13253-018-00348-w}
#' @seealso \code{\link{plot_cv_metrics}()} to draw the per-fold scores of
#'   every model, and \code{\link{plot_calibration}()} for the Bayesian GP's
#'   intervals.
#' @family cross-validation
#' @examplesIf requireNamespace("ranger", quietly = TRUE)
#' library(sf)
#' set.seed(1)
#' n <- 120
#' dat <- st_as_sf(
#'   data.frame(x = 5e5 + runif(n, 0, 1000), y = 5e6 + runif(n, 0, 1000),
#'              elev = rnorm(n)),
#'   coords = c("x", "y"), crs = 32632
#' )
#' dat$price <- 10 + 0.01 * (st_coordinates(dat)[, 1] - 5e5) +
#'   2 * dat$elev + rnorm(n)
#' # The random forest, and GWR beside it when sp is installed, on the same
#' # folds.  "Bayesian" is left out here because a Stan fit per fold takes
#' # minutes; add it to `models` for a run to report.
#' models <- c("RF", if (requireNamespace("sp", quietly = TRUE)) "GWR")
#' cmp <- compare_models_cv(dat, "price", "elev", models = models, k = 3,
#'                          rf_args = list(num_trees = 100),
#'                          gwr_args = list(bandwidth = 30))
#' cmp$overall[, c("model", "RMSE", "R2", "n_pred")]
#' @export
compare_models_cv <- function(
    data_sf, response_var, predictor_vars,
    models = c("GWR", "Bayesian"),
    k = 5, seed = 123, folds = NULL, boundary = NULL, pointize = "auto",
    gwr_args = list(), bayes_args = list(), rf_args = list(),
    summary = c("mean", "median"),
    quiet = FALSE, block_size = NULL, auto_range = FALSE, metrics = NULL,
    gam_args = list()
) {
  summary <- match.arg(summary)
  .msg <- function(...) if (!quiet) message(...)

  if (!inherits(data_sf, "sf"))
    stop("compare_models_cv(): `data_sf` must be an sf object.")
  metrics <- .check_metrics_fn(metrics, "compare_models_cv")

  # Unrecognised model names used to be dropped by a bare intersect(), so
  # models = "RF" silently ran GWR instead of what was asked for -- a wrong
  # answer presented as the right one.
  known    <- c("GWR", "Bayesian", "RF", "GAM")
  models   <- unique(as.character(models))
  unknown  <- setdiff(models, known)
  models   <- intersect(models, known)
  if (length(unknown) > 0L)
    warning(sprintf(
      "compare_models_cv(): ignoring unknown model(s) %s. Supported: %s.",
      paste(sQuote(unknown), collapse = ", "),
      paste(sQuote(known), collapse = ", ")), call. = FALSE)
  if (length(models) == 0L)
    stop(sprintf("compare_models_cv(): no recognised model requested. Supported: %s.",
                 paste(sQuote(known), collapse = ", ")), call. = FALSE)

  for (m in models) {
    if (!.model_available(m)) {
      .msg(sprintf("compare_models_cv(): dropping %s (package/function unavailable).", m))
      models <- setdiff(models, m)
    }
  }
  if (length(models) == 0L) stop("compare_models_cv(): no viable models.")

  data_sf <- .int64_row_ids(data_sf)
  folds   <- .int64_row_ids(folds)
  if (!("..row_id" %in% names(data_sf)))
    data_sf$`..row_id` <- seq_len(nrow(data_sf))

  cleanup <- .with_seed(seed)
  on.exit(cleanup(), add = TRUE)

  # Every backend's cv_*() prepares the layer for itself and finds the same
  # incomplete rows and the same constant predictors, so the warnings that
  # report them are raised by the first model and not repeated by the others.
  # So is the warning about a row a fold names twice in `test`.
  end_run <- .once_per_run(c(.prep_warning_classes, "spatialkit_fold_test_repeated"))
  on.exit(end_run(), add = TRUE)

  # Build the folds ONCE.  Leaving folds = NULL let each backend call
  # make_folds() for itself, and any difference in the arguments that reach it
  # -- or simply seed = NULL -- produced a different split per model: measured,
  # 104 of 150 rows sat in different folds for GWR and RF under a per-model
  # block_size, and 99 of 150 under seed = NULL with no overrides at all.  The
  # comparison is only a comparison if the splits are identical.
  # `response_var` and `predictor_vars` reach make_folds() for two things and
  # size nothing by themselves: the auto_range block size when asked for, and
  # the leakage diagnostic that compares the blocks to the estimated range.
  # Before they were forwarded, this -- the one function that compares models
  # -- was also the one whose folds could never be checked against the range.
  #
  # A failure to build them is an error.  It used to be a log line and a
  # fall-back to each backend's own DEFAULT folds, which none of them was
  # handed block_size or auto_range for: block_size = 1e6 (a single block,
  # which cv_rf() refuses) came back as a five-fold comparison on geometric
  # blocks, and auto_range = TRUE as the small, leaky blocks it exists to
  # prevent, with no R condition either way.  The backends would fail on the
  # same design, so say so once, here.
  #
  # Blocks are assigned to the points the models are fitted at.  make_folds()
  # reduces polygons and lines with pointize = "auto", so under another
  # `pointize` it placed rows by a different point than every backend fits
  # them at (119 of 150 L-shaped parcels changed fold against a standalone
  # cv_gwr(pointize = "centroid")).  The provenance probe stays on the geometry
  # as supplied, which is what each cv_*() checks it against.
  .warn_fold_args_ignored(folds, block_size, auto_range, "compare_models_cv")
  if (is.null(folds)) {
    # On the rows a model can use, as each cv_*() builds its own: laid over
    # the layer as passed, blocks were cut and balanced over rows with no
    # response, and 62 usable rows of 200 came out as four folds of 8 to 23
    # where cv_gwr() makes five of 12 or 13.
    if (!("..row_id" %in% names(data_sf)))
      data_sf$`..row_id` <- seq_len(nrow(data_sf))
    .check_row_ids(data_sf$`..row_id`, "compare_models_cv")
    boundary <- .cv_boundary_crs(boundary, "compare_models_cv", data = data_sf)
    fold_src <- tryCatch(
      prep_model_data(data_sf, response_var, predictor_vars,
                      .cv_prep_boundary(boundary, data_sf), pointize),
      spatialkit_features_degenerate = function(e)
        .pointize_refused(e, "compare_models_cv", pointize))
    .warn_global_distances(data_sf, fold_src, "compare_models_cv",
                           .block_distance_what(block_size, auto_range), boundary)
    folds <- tryCatch(
      make_folds(fold_src, k = k, method = "block_kfold",
                 seed = if (is.null(seed)) 123L else seed,
                 boundary = .cv_boundary_crs(boundary, "compare_models_cv",
                                             to = fold_src),
                 block_size = block_size,
                 auto_range = auto_range, response_var = response_var,
                 predictor_vars = predictor_vars),
      error = function(e)
        stop("compare_models_cv(): could not build the shared fold set, so no ",
             "model can be scored on the design asked for: ",
             conditionMessage(e), call. = FALSE))
    folds$params$row_probe <- .fold_row_probe(data_sf)
  }

  comparison_rows <- list(); by_fold_rows <- list(); cv_results <- list()

  if ("GWR" %in% models) {
    .msg("compare_models_cv(): running CV for GWR ...")
    .warn_dropped_args(cv_gwr, gwr_args, "gwr_args", "cv_gwr")
    base <- .merge_args(
      list(data_sf = data_sf, response_var = response_var,
           predictor_vars = predictor_vars, folds = folds,
           k = k, seed = seed, boundary = boundary, pointize = pointize,
           metrics = metrics),
      gwr_args, "gwr_args"
    )
    gwr_cv <- do.call(cv_gwr, .filter_args(cv_gwr, base))
    cv_results$gwr_cv <- gwr_cv
    ov <- try(as.data.frame(gwr_cv$overall), silent = TRUE)
    if (inherits(ov, "try-error") || nrow(ov) == 0L)
      ov <- data.frame(RMSE = NA_real_, MAE = NA_real_, MAPE = NA_real_, SMAPE = NA_real_,
                       R2 = NA_real_, Adj_R2 = NA_real_, n_pred = 0L)
    ov$model <- "GWR"
    comparison_rows[["GWR"]] <- ov
    bf <- try(as.data.frame(gwr_cv$fold_metrics), silent = TRUE)
    if (!inherits(bf, "try-error") && nrow(bf)) {
      bf$model <- "GWR"; by_fold_rows[["GWR"]] <- bf
    }
  }

  if ("Bayesian" %in% models) {
    .msg("compare_models_cv(): running CV for Bayesian ...")
    base <- list(data_sf = data_sf, response_var = response_var,
                 predictor_vars = predictor_vars, folds = folds,
                 k = k, seed = seed, boundary = boundary,
                 pointize = pointize, summary = summary,
                 fit_args = bayes_args, metrics = metrics)
    bayes_cv <- do.call(cv_bayes, .filter_args(cv_bayes, base))
    cv_results$bayes_cv <- bayes_cv
    ov <- try(as.data.frame(bayes_cv$overall), silent = TRUE)
    if (inherits(ov, "try-error") || nrow(ov) == 0L)
      ov <- data.frame(RMSE = NA_real_, MAE = NA_real_, MAPE = NA_real_, SMAPE = NA_real_,
                       R2 = NA_real_, Adj_R2 = NA_real_, n_pred = 0L)
    # The calibration of the one backend that has any: coverage at each level
    # and mean CRPS, already pooled across folds by cv_bayes().  bind_rows()
    # below leaves them NA on the point-prediction rows.
    ov <- .overall_with_coverage(ov, bayes_cv$predictive_coverage)
    ov$model <- "Bayesian"
    comparison_rows[["Bayesian"]] <- ov
    bf <- try(as.data.frame(bayes_cv$fold_metrics), silent = TRUE)
    if (!inherits(bf, "try-error") && nrow(bf)) {
      bf$model <- "Bayesian"; by_fold_rows[["Bayesian"]] <- bf
    }
  }

  if ("RF" %in% models) {
    .msg("compare_models_cv(): running CV for RF ...")
    # cv_rf() has `...` (forwarded to fit_rf_model() and on to ranger), so
    # nothing in rf_args is filtered out.  `pointize` IS passed: the comment
    # that used to sit here said cv_rf() had no such formal, which stopped
    # being true when it gained one -- so a documented argument was a no-op for
    # one of the compared models, and polygon input was scored on "auto" points
    # whatever the caller asked for.
    base <- .merge_args(
      list(data_sf = data_sf, response_var = response_var,
           predictor_vars = predictor_vars, folds = folds,
           k = k, seed = seed, boundary = boundary, pointize = pointize,
           metrics = metrics),
      rf_args, "rf_args"
    )
    rf_cv <- do.call(cv_rf, base)
    cv_results$rf_cv <- rf_cv
    ov <- try(as.data.frame(rf_cv$overall), silent = TRUE)
    if (inherits(ov, "try-error") || nrow(ov) == 0L)
      ov <- data.frame(RMSE = NA_real_, MAE = NA_real_, MAPE = NA_real_, SMAPE = NA_real_,
                       R2 = NA_real_, Adj_R2 = NA_real_, n_pred = 0L)
    ov$model <- "RF"
    comparison_rows[["RF"]] <- ov
    bf <- try(as.data.frame(rf_cv$fold_metrics), silent = TRUE)
    if (!inherits(bf, "try-error") && nrow(bf)) {
      bf$model <- "RF"; by_fold_rows[["RF"]] <- bf
    }
  }

  if ("GAM" %in% models) {
    .msg("compare_models_cv(): running CV for GAM ...")
    # As for cv_rf(): cv_gam() has `...`, so nothing is filtered out.
    base <- .merge_args(
      list(data_sf = data_sf, response_var = response_var,
           predictor_vars = predictor_vars, folds = folds,
           k = k, seed = seed, boundary = boundary, pointize = pointize,
           metrics = metrics),
      gam_args, "gam_args"
    )
    gam_cv <- do.call(cv_gam, base)
    cv_results$gam_cv <- gam_cv
    ov <- as.data.frame(gam_cv$overall)
    ov$model <- "GAM"
    comparison_rows[["GAM"]] <- ov
    bf <- as.data.frame(gam_cv$fold_metrics)
    if (nrow(bf)) {
      bf$model <- "GAM"; by_fold_rows[["GAM"]] <- bf
    }
  }

  # `model` last whatever order the backends ran in: a Bayesian row that came
  # after a GWR row would otherwise put its coverage columns after `model`.
  as_table <- function(rows) {
    tab <- as.data.frame(dplyr::bind_rows(rows))
    tab[, c(setdiff(names(tab), "model"), "model"), drop = FALSE]
  }

  # Shared folds are not shared rows.  Each backend's `overall` pools the rows
  # IT predicted, and a backend that loses a fold -- GWR with a fixed
  # bandwidth across a gap in the data, a factor level one block holds alone
  # -- loses the hardest rows, the extrapolation block, and looks better for
  # it: GWR RMSE 1.82 on 158 rows against RF 1.95 on 200, where RF scores 0.99
  # on the same 158.  When the row sets differ, every backend that predicted
  # anything is re-scored on the rows all of them predicted (an all-failed
  # backend stays an NA row), and the table as each reported it is kept.
  # A prediction is a row in a fold: folds may hold a row out more than once
  # (repeated k-fold), and a model that lost it in one of them still has the
  # row's ID.
  repeated <- any(vapply(cv_results, function(r)
    is.data.frame(r$predictions) && any(duplicated(r$predictions$`..row_id`)),
    logical(1)))
  pred_key <- function(pr)
    if (repeated) paste(pr$fold, .id_as_character(pr$`..row_id`)) else pr$`..row_id`
  ids <- lapply(cv_results, function(r) {
    pr <- r$predictions
    if (!is.data.frame(pr) || !nrow(pr)) return(NULL)
    pred_key(pr)[is.finite(pr$y) & is.finite(pr$yhat)]
  })
  ids <- ids[lengths(ids) > 0L]
  all_rows <- NULL
  if (length(ids) >= 2L) {
    common <- Reduce(intersect, ids)
    if (!all(vapply(ids, setequal, logical(1), common))) {
      lab <- c(gwr_cv = "GWR", bayes_cv = "Bayesian", rf_cv = "RF",
               gam_cv = "GAM")[names(ids)]
      all_rows <- as_table(comparison_rows)
      .warn_and_log(paste0(
        "compare_models_cv(): the models predicted different rows (%s), so ",
        "`overall` scores each of them on the %d rows they all predicted: the ",
        "rows a model fails on are usually the hardest, and leaving them out ",
        "flatters it. Each model's own pooled metrics are in ",
        "attr(overall, \"all_rows\") and its *_cv element; `by_fold` and the ",
        "Bayesian coverage and CRPS columns are not re-scored."),
        paste(sprintf("%s %d", lab, lengths(ids)), collapse = ", "),
        length(common))
      for (nm in names(ids)) {
        pr <- cv_results[[nm]]$predictions
        re <- .cv_overall_metrics(pr[pred_key(pr) %in% common, , drop = FALSE],
                                  metrics)
        for (cn in names(re)) comparison_rows[[lab[[nm]]]][[cn]] <- re[[cn]]
      }
    }
  }

  overall <- as_table(comparison_rows)
  if (!is.null(all_rows)) attr(overall, "all_rows") <- all_rows
  c(list(overall = overall,
         by_fold = dplyr::bind_rows(by_fold_rows)),
    cv_results)
}


#' Append a cv_bayes() predictive_coverage summary to an overall row
#'
#' \code{cv_bayes()} returns \code{predictive_coverage} as a named list
#' (\code{coverage_50}, \code{coverage_80}, \code{coverage_95},
#' \code{mean_CRPS}), or \code{NULL} when no fold produced draws.  Each
#' entry becomes a numeric column of \code{ov}; a \code{NULL} or empty
#' summary adds nothing, so a comparison in which the Bayesian backend failed
#' outright keeps the point-metric columns only.
#'
#' @param ov A one-row data.frame of pooled metrics.
#' @param pc The \code{predictive_coverage} element, or \code{NULL}.
#' @return \code{ov} with the coverage columns appended.
#' @keywords internal
#' @noRd
.overall_with_coverage <- function(ov, pc) {
  if (!is.list(pc) || length(pc) == 0L || is.null(names(pc))) return(ov)
  for (nm in names(pc)) {
    if (!nzchar(nm)) next
    v <- suppressWarnings(as.numeric(pc[[nm]]))
    ov[[nm]] <- if (length(v) == 1L) v else NA_real_
  }
  ov
}
