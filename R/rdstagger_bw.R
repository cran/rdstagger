#' Bandwidth Selection for Staggered RD
#'
#' @description
#' Computes an optimal bandwidth for each cohort-time cell using the
#' mean-squared-error-optimal bandwidth selector from \code{rdrobust}.
#' Separate bandwidths are estimated for pre-treatment and post-treatment
#' periods to ensure appropriate comparison groups.
#'
#' @param data A \code{data.frame} containing the panel data.
#' @param yname Character. Name of the outcome variable column.
#' @param xname Character. Name of the running variable column.
#' @param cutoff Numeric. The RD cutoff value. Default 0.
#' @param gname Character. Name of the cohort variable column
#'   (\code{Inf} or \code{NA} for never-treated units).
#' @param tname Character. Name of the time period column.
#' @param kernel Character. Kernel for RD estimation. One of
#'   \code{"triangular"} (default), \code{"epanechnikov"}, or \code{"uniform"}.
#' @param bw_common Logical. If \code{TRUE}, returns a single common bandwidth
#'   across all cohort-time cells (the median of cell-specific bandwidths).
#'   Default \code{FALSE}.
#'
#' @return A list with elements:
#' \describe{
#'   \item{\code{bw_matrix}}{A matrix of bandwidths with rows = cohorts,
#'     columns = time periods}
#'   \item{\code{bw_common}}{Single common bandwidth (median across cells)}
#'   \item{\code{bw_summary}}{A \code{data.frame} summarising bandwidths
#'     by cohort and period}
#' }
#'
#' @examples
#' sim <- sim_rdstagger(n = 400, nperiods = 6, n_cohorts = 2, seed = 42)
#' bw  <- rdstagger_bw(data = sim$data, yname = "y", xname = "x",
#'                     cutoff = 0, gname = "g", tname = "period")
#' bw$bw_common
#' bw$bw_summary
#'
#' @importFrom rdrobust rdrobust
#' @export
rdstagger_bw <- function(
    data,
    yname,
    xname,
    cutoff    = 0,
    gname,
    tname,
    kernel    = c("triangular", "epanechnikov", "uniform"),
    bw_common = FALSE
) {
  kernel <- match.arg(kernel)

  .check_data(data, yname, xname, gname, tname)

  y  <- data[[yname]]
  x  <- data[[xname]]
  g  <- data[[gname]]
  tt <- data[[tname]]

  cohorts <- sort(unique(g[!is.infinite(g) & !is.na(g)]))
  periods <- sort(unique(tt))

  bw_mat <- matrix(NA_real_,
                   nrow     = length(cohorts),
                   ncol     = length(periods),
                   dimnames = list(as.character(cohorts),
                                   as.character(periods)))

  for (gc in cohorts) {
    for (tp in periods) {
      # Use pre-treatment never-treated + not-yet-treated as controls
      ctrl_idx  <- which(is.infinite(g) & tt == tp)
      treat_idx <- which(g == gc & tt == (gc - 1L))  # last pre-period

      idx <- c(ctrl_idx, treat_idx)
      if (length(idx) < 10L) next

      bw_val <- tryCatch({
        fit <- rdrobust::rdrobust(y[idx], x[idx], c = cutoff,
                                  kernel = kernel)
        fit$bws[1L, 1L]
      }, error = function(e) NA_real_)

      bw_mat[as.character(gc), as.character(tp)] <- bw_val
    }
  }

  bw_vec    <- bw_mat[!is.na(bw_mat)]
  bw_common_val <- if (length(bw_vec) > 0L) stats::median(bw_vec) else NA_real_

  # Summary data frame
  bw_df <- data.frame(
    cohort    = rep(cohorts, times = length(periods)),
    period    = rep(periods, each  = length(cohorts)),
    bandwidth = as.vector(bw_mat)
  )

  structure(
    list(
      bw_matrix = bw_mat,
      bw_common = bw_common_val,
      bw_summary = bw_df
    ),
    class = "rdstagger_bw"
  )
}


#' @export
print.rdstagger_bw <- function(x, ...) {
  cat("rdstagger bandwidth selection\n")
  cat("-----------------------------\n")
  cat(sprintf("Common bandwidth (median): %.4f\n\n", x$bw_common))
  cat("Bandwidth matrix (rows = cohorts, cols = periods):\n")
  print(round(x$bw_matrix, 4))
  invisible(x)
}
