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
#'
#' @section Randomness:
#' Within each overfull voxel, `n - max_pts` points are chosen
#' uniformly at random without replacement. Call [set.seed()] before
#' [lasR::exec()] for reproducibility.
#'
#'
#' @examples
#' \dontrun{
#' library(lasR)
#'
#' pipeline <- reader() +
#'   add_extrabytes("int",   "local_density") +
#'   add_extrabytes("uchar", "to_delete") +
#'   callback(density_and_flag, expose = "xyz") +
#'   delete_points("to_delete == 1") +
#'   write_las()
#'
#' exec(pipeline, on = "input.laz",
#'      with = list(buffer = 2, progress = TRUE))
#' }
#'
#' @export
density_and_flag <- function(data, ..., max_pts = 1000L, voxel_res = 1) {
  max_pts <- as.integer(max_pts)
  voxel_res     <- as.numeric(voxel_res)

  if (!all(c("X", "Y", "Z") %in% names(data))) {
    stop("Callback requires columns `X`, `Y`, and `Z` in `data`.",
         call. = FALSE)
  }

  n <- nrow(data)

  if (n == 0L) {
    data$local_density <- integer(0L)
    data$to_delete     <- integer(0L)
    return(data)
  }

  ## 3D voxel index via floor(); handles negative coordinates correctly
  vx <- floor(data$X / voxel_res)
  vy <- floor(data$Y / voxel_res)
  vz <- floor(data$Z / voxel_res)

  ## Compact voxel key. paste() is fast enough for typical chunks and
  ## avoids the overhead of factor() + interaction().
  vox <- paste(vx, vy, vz, sep = "_")

  ## Points per voxel. table() returns counts indexed by voxel key.
  counts   <- table(vox)
  n_in_vox <- as.integer(counts[vox])

  to_delete <- integer(n)

  ## Only overfull voxels need decimation; underfull voxels keep
  ## every point.
  overfull <- which(n_in_vox > max_pts)

  if (length(overfull) > 0L) {
    groups <- split(overfull, vox[overfull])
    for (idx in groups) {
      n_drop <- length(idx) - max_pts
      if (n_drop > 0L) {
        drop <- sample(idx, n_drop, replace = FALSE)
        to_delete[drop] <- 1L
      }
    }
  }

  data$local_density <- n_in_vox
  data$to_delete     <- to_delete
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
#' left untouched. Ties are broken arbitrarily by \code{which.min()}. The
#' filter is deterministic and uses no random number generation.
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
#' \strong{Performance.} The callback exposes points to R and loops over
#' voxels with \code{split()}, so it is considerably slower than the native
#' C++ implementation in \code{lidR::barycenter_per_voxel()}. For large
#' clouds, consider \code{lidR} unless the surrounding workflow must stay
#' in \code{lasR}.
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
#'   callback(barycentric_voxel_filter, expose = "xyz", voxel_res = 1) +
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
barycentric_voxel_filter <- function(data, voxel_res = 1) {
  if (!is.numeric(voxel_res) || length(voxel_res) != 1L || voxel_res <= 0) {
    stop("`voxel_res` must be a single strictly positive number.", call. = FALSE)
  }
  if (nrow(data) == 0L) return(data)

  vx  <- floor(data$X / voxel_res)
  vy  <- floor(data$Y / voxel_res)
  vz  <- floor(data$Z / voxel_res)
  vox <- paste(vx, vy, vz, sep = "_")

  to_delete <- integer(nrow(data))

  groups <- split(seq_len(nrow(data)), vox)
  for (idx in groups) {
    if (length(idx) <= 1L) next
    bc <- c(mean(data$X[idx]), mean(data$Y[idx]), mean(data$Z[idx]))
    d2 <- (data$X[idx] - bc[1])^2 +
      (data$Y[idx] - bc[2])^2 +
      (data$Z[idx] - bc[3])^2
    keep <- idx[which.min(d2)]
    to_delete[setdiff(idx, keep)] <- 1L
  }

  data$to_delete <- to_delete
  data
}
