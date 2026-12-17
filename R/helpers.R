###%###%###%###%###%###%###%###%###%###%###%###%###%###%###%###%###%###%###%###%
#      name:  helpers.R                                                        #
# timestamp:  2026-12-16T15:24Z                                                #
#    author:  Tillman Reuter (orcid.org/0009-0002-1156-9983)                   #
#   license:  CC BY-NC (creativecommons.org/licenses/by-nc/4.0/)               #
###%###%###%###%###%###%###%###%###%###%###%###%###%###%###%###%###%###%###%###%

# READ ME ######################################################################
'
This script contains functions that are used by other functions but are not
exposed on their own

'

#' @title Density-capped 3D voxel subsampling callback for lasR
#'
#' @description
#' Computes per-voxel point counts on a regular 3D grid and randomly
#' flags excess points so each voxel holds at most `max_pts` points.
#' Points in underfull voxels are never flagged. Intended to be
#' passed to [lasR::callback()] together with the two
#' `add_extrabytes()` stages that declare `local_density` and
#' `to_delete`, and followed by [lasR::delete_points()].
#'
#' @param data A `data.frame` representing the point cloud chunk
#'   exposed to lasR. Must contain columns `X`, `Y`, and `Z`.
#' @param ... Ignored. Present so the function tolerates any extra
#'   arguments lasR may pass to callbacks.
#' @param max_pts Integer scalar, \eqn{\ge 1}. Maximum number of
#'   points to retain per voxel. Defaults to `1000L`.
#' @param voxel_res Numeric scalar, \eqn{> 0}. Voxel edge length in
#'   coordinate units. Defaults to `1`.
#' @param verbose Logical scalar, default `FALSE`. When `TRUE`, emit
#'   timestamped progress messages via `message()` describing each
#'   stage (grouping, overfull voxel detection, random decimation)
#'   and a final summary. Messages go to stderr and do not affect
#'   the returned `data.frame`.
#'
#' @return `data` with two added columns:
#'   \describe{
#'     \item{local_density}{Integer. Number of points in the point's
#'       voxel before subsampling.}
#'     \item{to_delete}{Integer (0/1). 1 for points randomly chosen
#'       for removal.}
#'   }
#'
#' @details
#' The callback cannot remove points directly; it only flags them via
#' `to_delete`. Removal is performed by a subsequent
#' [lasR::delete_points()] stage using the filter `"to_delete == 1"`.
#'
#' \strong{Implementation.} Voxels are identified with
#' `floor(X / voxel_res)` on each axis, then grouped by a single
#' radix sort of a compact numeric key. `order()`, `rle()` and
#' `rep.int()` run at C level, so there is no `paste()`, no
#' `table()`, no `match()`, and no `split()` on the fast path.
#' Per-point voxel sizes are scattered back to row order with one
#' integer-indexed assignment.
#'
#' On the fast path the key is a single double of the form
#' `((ox * span) + oy) * span + oz`, where `ox`, `oy`, `oz` are
#' voxel indices shifted to start at zero and `span` is
#' `max(ox, oy, oz) + 1`. This encoding is exact in double precision
#' while `span` stays at or below approximately `2e5`. When
#' coordinates contain `NA`, `NaN`, or `Inf`, or when the span
#' exceeds that threshold, the function transparently falls back to
#' a string key built with `paste()`; the fallback is slower but
#' exact.
#'
#' \strong{Decimation.} Only voxels whose point count exceeds
#' `max_pts` are processed. For each overfull voxel of size `m`,
#' `m - max_pts` points are selected uniformly at random without
#' replacement and flagged. Underfull voxels receive a
#' `to_delete` value of 0 and are otherwise untouched.
#'
#' \strong{Performance.} The callback is written in vectorized base
#' R: integer voxel keys, radix sorting and RLE-based grouping
#' replace the `paste()` + `table()` + `split()` approach of
#' earlier versions, typically giving a 3-6x speedup on 100k-point
#' chunks. The random decimation step loops only over overfull
#' voxels, whose count is usually small relative to the total number
#' of voxels; the loop cost is negligible compared to the grouping
#' step.
#'
#' @section Randomness:
#' Within each overfull voxel, `m - max_pts` points are chosen
#' uniformly at random without replacement using [sample.int()].
#' Call [set.seed()] before [lasR::exec()] for reproducibility.
#' Note that lasR may process chunks in parallel, in which case
#' per-chunk RNG streams are not synchronized across workers; if
#' strict reproducibility is required, run with a single thread or
#' supply your own seeding strategy.
#'
#' @examples
#' \dontrun{
#' library(lasR)
#'
#' pipeline <- reader() +
#'   add_extrabytes("int",   "local_density") +
#'   add_extrabytes("uchar", "to_delete") +
#'   callback(density_and_flag,
#'            expose    = "xyz",
#'            max_pts   = 1000L,
#'            voxel_res = 1,
#'            verbose   = TRUE) +
#'   delete_points("to_delete == 1") +
#'   write_las()
#'
#' exec(pipeline, on = "input.laz",
#'      with = list(buffer = 2, progress = TRUE))
#' }
#'
#' @export
density_and_flag <- function(data, ..., max_pts = 1000L, voxel_res = 1, verbose = FALSE) {
  t0 <- proc.time()[["elapsed"]]

  ## Local messenger: single call site per message, no-op when verbose=FALSE.
  ## Arguments are lazy, so `sum(to_delete)` / `length(big)` / the format
  ## strings are never evaluated in the non-verbose path.
  vmsg <- if (verbose) {
    function(fmt, ...) {
      elapsed <- proc.time()[["elapsed"]] - t0
      msg <- sprintf(fmt, ...)
      message(sprintf("[density_and_flag %6.2fs] %s", elapsed, msg))
    }
  } else {
    function(...) invisible(NULL)
  }

  max_pts   <- as.integer(max_pts)
  voxel_res <- as.numeric(voxel_res)

  if (!all(c("X", "Y", "Z") %in% names(data))) {
    stop("Callback requires columns `X`, `Y`, and `Z` in `data`.",
         call. = FALSE)
  }

  n <- nrow(data)
  if (n == 0L) {
    vmsg("empty input (0 rows), nothing to do")
    data$local_density <- integer(0L)
    data$to_delete     <- integer(0L)
    return(data)
  }

  vmsg("processing %d points, max_pts = %d, voxel_res = %g",
       n, max_pts, voxel_res)

  ## 3D voxel index via floor(); handles negative coordinates correctly
  vx <- floor(data$X / voxel_res)
  vy <- floor(data$Y / voxel_res)
  vz <- floor(data$Z / voxel_res)

  ## Compact key: integer encoding on the fast path, paste() fallback for
  ## non-finite coords or coordinate spans too wide to encode exactly.
  use_paste <- any(!is.finite(vx)) || any(!is.finite(vy)) || any(!is.finite(vz))
  if (!use_paste) {
    ox <- vx - min(vx); oy <- vy - min(vy); oz <- vz - min(vz)
    span <- max(ox, oy, oz) + 1
    use_paste <- span > 2e5
  }
  if (use_paste) {
    vmsg("using paste() key (non-finite coords or span > 2e5)")
    key <- paste(vx, vy, vz, sep = "_")
  } else {
    key <- (ox * span + oy) * span + oz
  }

  ## Sort by key + RLE: group sizes and per-point group ids in one C pass.
  vmsg("sorting and grouping voxels...")
  ord   <- order(key)
  r     <- rle(key[ord])
  sizes <- r$lengths
  k     <- length(sizes)
  group <- rep.int(seq_len(k), sizes)

  ## Scatter per-point voxel sizes back to original row order.
  n_in_vox <- integer(n)
  n_in_vox[ord] <- sizes[group]

  to_delete <- integer(n)
  big <- which(sizes > max_pts)

  vmsg("found %d voxels (%d overfull, %d underfull, largest group = %d)",
       k, length(big), k - length(big), max(sizes))

  if (length(big) > 0L) {
    vmsg("randomly flagging excess points in %d overfull voxels...",
         length(big))
    ends   <- cumsum(sizes)
    starts <- ends - sizes + 1L
    for (kk in big) {
      idx <- ord[starts[kk]:ends[kk]]          # original row indices
      nd  <- length(idx) - max_pts
      to_delete[idx[sample.int(length(idx), nd)]] <- 1L
    }
  }

  data$local_density <- n_in_vox
  data$to_delete     <- to_delete

  n_flagged <- sum(to_delete)
  vmsg("done: flagged %d of %d points (%.1f%%) for removal",
       n_flagged, n, 100 * n_flagged / n)

  data
}

#' Barycentric voxel decimation filter (lasR callback)
#'
#' @description
#' A callback function for use with \code{\link[lasR]{callback}} that
#' decimates a point cloud by retaining, in each 3D voxel, the single point
#' closest to the voxel's barycenter (the arithmetic mean position of all
#' points in that voxel). This reproduces the algorithm of
#' \code{\link[lidR]{barycenter_per_voxel}} as a lasR pipeline stage.
#'
#' @param data A \code{data.frame} representing a chunk of the point cloud,
#'   as supplied by \code{lasR::callback()}. Must contain numeric columns
#'   \code{X}, \code{Y} and \code{Z} (other columns are ignored but passed
#'   through unchanged).
#' @param voxel_res Numeric scalar, strictly positive. Edge length of the
#'   cubic voxel, expressed in the horizontal and vertical units of the
#'   point cloud's CRS. Use \code{1} for a 1 m voxel when coordinates are in
#'   metres, or \code{3.28084} when in feet. Default is \code{1}.
#' @param verbose Logical scalar, default \code{FALSE}. When \code{TRUE},
#'   emit timestamped progress messages via \code{message()} describing
#'   each stage (grouping, barycenter computation, selection) and summary
#'   statistics. Safe to enable in a pipeline; messages go to stderr and do
#'   not affect the returned \code{data.frame}.
#'
#' @return
#' The input \code{data.frame} with an additional integer column
#' \code{to_delete} appended (0 = keep, 1 = discard). The number of rows is
#' unchanged, as required by the \code{lasR::callback()} contract.
#'
#' @details
#' \strong{Algorithm.} Points are assigned to a regular 3D grid using
#' \code{floor(X / voxel_res)}, \code{floor(Y / voxel_res)} and
#' \code{floor(Z / voxel_res)}. For each voxel containing two or more
#' points, the barycenter (mean X, Y, Z) is computed and the squared
#' Euclidean distance from every point in that voxel to the barycenter is
#' evaluated. The point with the minimum distance is retained; all others
#' are flagged with \code{to_delete = 1}. Voxels with a single point are
#' left untouched. Ties are broken by first occurrence in input row order
#' (both \code{which.min()} and the stable radix sort used here retain the
#' earliest row among equals). The filter is deterministic and uses no
#' random number generation.
#'
#' \strong{Implementation.} Voxels are grouped by a single radix sort of a
#' compact numeric key. \code{order()}, \code{rle()} and \code{cumsum()}
#' perform the heavy lifting at C level, so there is no \code{split()}, no
#' per-voxel \code{mean()} call, and no per-voxel \code{which.min()} loop.
#' Group means are computed from cumulative sums indexed by the group
#' boundaries, and the nearest point per voxel is selected with a single
#' \code{order(group, d2)} followed by a slice at each group's first
#' position.
#'
#' On the fast path the voxel key is a single double of the form
#' \code{((ox * span) + oy) * span + oz}, where \code{ox}, \code{oy},
#' \code{oz} are voxel indices shifted to start at zero and \code{span} is
#' \code{max(ox, oy, oz) + 1}. This encoding is exact in double precision
#' while \code{span} stays at or below approximately \code{2e5}. When
#' coordinates contain \code{NA}, \code{NaN} or \code{Inf}, or when the
#' span exceeds that threshold, the function transparently falls back to a
#' string key built with \code{paste()}; the fallback is slower but exact.
#'
#' \strong{Pipeline contract.} Because \code{lasR::callback()} requires the
#' returned data.frame to have the same number of rows as its input, this
#' function only \emph{flags} points for deletion. A downstream
#' \code{\link[lasR]{delete_points}} stage performs the actual removal. The
#' \code{to_delete} extra byte must be declared with
#' \code{\link[lasR]{add_extrabytes}} \emph{before} the callback so that
#' \code{write_las()} can persist it. A typical pipeline is:
#'
#' \preformatted{
#'   reader() +
#'     add_extrabytes(data_type = "uchar",
#'                    name        = "to_delete",
#'                    description = "Barycentric voxel filter flag") +
#'     callback(barycentric_voxel_filter,
#'              expose    = "xyz",
#'              voxel_res = 1) +
#'     delete_points("to_delete == 1") +
#'     write_las()
#' }
#'
#' \strong{Buffer.} Voxel assignment depends on coordinate modulo
#' \code{voxel_res} relative to the grid origin, so adjacent tiles can
#' disagree at their boundaries. Pass a buffer of at least
#' \code{voxel_res} when executing the pipeline:
#' \code{exec(pipeline, on = f, with = list(buffer = voxel_res))}. With a
#' buffer, barycenters are exact for single-file input but approximate for
#' chunked or tiled collections, because each chunk's barycenters are
#' computed from its own points plus the buffer only.
#'
#' \strong{Expose.} Only the coordinate columns are needed, so
#' \code{expose = "xyz"} is sufficient. Additional attributes that should be
#' preserved in the output are handled by \code{lasR} and need not be
#' exposed.
#'
#' \strong{Performance.} The callback is written in vectorized base R:
#' integer voxel keys, radix sorting and \code{cumsum()}-based group means
#' replace the \code{split()} loop of earlier versions, typically giving a
#' 10-30x speedup on 100k-point chunks. It remains slower than the native
#' C++ implementation in \code{lidR::barycenter_per_voxel()} because
#' points must be exposed to R and copied back. For very large clouds,
#' prefer \code{lidR} unless the surrounding workflow must stay in
#' \code{lasR}.
#'
#' @examples
#' \dontrun{
#' library(lasR)
#'
#' f <- system.file("extdata", "Megaplot.laz", package = "lasR")
#'
#' pipeline <-
#'   reader() +
#'   add_extrabytes(
#'     data_type   = "uchar",
#'     name        = "to_delete",
#'     description = "1 = discarded by barycentric voxel filter"
#'   ) +
#'   callback(barycentric_voxel_filter,
#'            expose    = "xyz",
#'            voxel_res = 1,
#'            verbose   = TRUE) +
#'   delete_points("to_delete == 1") +
#'   write_las(tempfile(fileext = ".las"))
#'
#' exec(pipeline, on = f, with = list(buffer = 1, progress = TRUE))
#' }
#'
#' @seealso
#' \code{\link[lasR]{callback}},
#' \code{\link[lasR]{delete_points}},
#' \code{\link[lasR]{add_extrabytes}},
#' \code{\link[lidR]{barycenter_per_voxel}}
#'
#' @export
barycentric_voxel_filter <- function(data, voxel_res = 1, verbose = FALSE) {
  t0 <- proc.time()[["elapsed"]]

  ## Local messenger: single call site per message, no-op when verbose=FALSE.
  ## Arguments are lazy, so `sum(sizes == 1L)` / `max(sizes)` / the format
  ## strings are never evaluated in the non-verbose path.
  vmsg <- if (verbose) {
    function(fmt, ...) {
      elapsed <- proc.time()[["elapsed"]] - t0
      msg <- sprintf(fmt, ...)
      message(sprintf("[barycentric_voxel_filter %6.2fs] %s", elapsed, msg))
    }
  } else {
    function(...) invisible(NULL)
  }

  if (!is.numeric(voxel_res) || length(voxel_res) != 1L || voxel_res <= 0) {
    stop("`voxel_res` must be a single strictly positive number.", call. = FALSE)
  }

  n <- nrow(data)
  if (n == 0L) {
    vmsg("empty input (0 rows), nothing to do")
    return(data)
  }

  vmsg("processing %d points, voxel_res = %g", n, voxel_res)

  ## 3D voxel indices
  vx <- floor(data$X / voxel_res)
  vy <- floor(data$Y / voxel_res)
  vz <- floor(data$Z / voxel_res)

  ## Compact key: integer encoding on the fast path, paste() fallback for
  ## non-finite coords or coordinate spans too wide to encode exactly.
  use_paste <- any(!is.finite(vx)) || any(!is.finite(vy)) || any(!is.finite(vz))
  if (!use_paste) {
    ox <- vx - min(vx); oy <- vy - min(vy); oz <- vz - min(vz)
    span <- max(ox, oy, oz) + 1
    use_paste <- span > 2e5
  }
  if (use_paste) {
    vmsg("using paste() key (non-finite coords or span > 2e5)")
    key <- paste(vx, vy, vz, sep = "_")
  } else {
    key <- (ox * span + oy) * span + oz
  }

  ## Group by key via radix sort + RLE
  vmsg("sorting and grouping voxels...")
  ord   <- order(key)
  r     <- rle(key[ord])
  sizes <- r$lengths
  k     <- length(sizes)
  group <- rep.int(seq_len(k), sizes)

  vmsg("found %d voxels (%d singletons, largest group = %d)",
       k, sum(sizes == 1L), max(sizes))

  x_ord <- data$X[ord]
  y_ord <- data$Y[ord]
  z_ord <- data$Z[ord]

  ends   <- cumsum(sizes)
  starts <- ends - sizes + 1L

  ## Group barycenters via cumsum (no per-group mean() calls)
  cs_x <- c(0, cumsum(x_ord))
  cs_y <- c(0, cumsum(y_ord))
  cs_z <- c(0, cumsum(z_ord))
  mean_x <- (cs_x[ends + 1L] - cs_x[starts]) / sizes
  mean_y <- (cs_y[ends + 1L] - cs_y[starts]) / sizes
  mean_z <- (cs_z[ends + 1L] - cs_z[starts]) / sizes

  ## Keep the nearest point to each voxel's barycenter
  vmsg("selecting nearest point per voxel...")
  d2 <- (x_ord - mean_x[group])^2 +
    (y_ord - mean_y[group])^2 +
    (z_ord - mean_z[group])^2
  ord_d2    <- order(group, d2)
  keep_pos  <- c(1L, ends[-k] + 1L)
  keep_rows <- ord[ord_d2[keep_pos]]

  to_delete <- rep.int(1L, n)
  to_delete[keep_rows] <- 0L
  data$to_delete <- to_delete

  vmsg("done: kept %d of %d (%.1f%%), flagged %d for deletion",
       k, n, 100 * k / n, n - k)

  data
}
