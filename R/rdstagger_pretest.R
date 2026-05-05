#' Pre-Treatment Falsification Tests for Staggered RD
#'
#' @description
#' Tests the pre-treatment parallel trends assumption within the RD
#' bandwidth. Performs a joint test across all pre-treatment cohort-time
#' cells and individual cell tests, analogous to \code{pretest} in the
#' \code{did} package but adapted for the staggered RD setting.
#'
#' @param x An object of class \code{"rdstagger_attgt"}.
#' @param method Character. Test method: \code{"joint"} (chi-squared joint
#'   test, default), \code{"individual"} (t-tests per cell), or
#'   \code{"both"}.
#'
#' @return A list with elements:
#' \describe{
#'   \item{\code{joint}}{Joint test statistic, df, and p-value (if requested)}
#'   \item{\code{individual}}{Data frame of per-cell tests (if requested)}
#'   \item{\code{passes}}{Logical. \code{TRUE} if joint test p-value > 0.05}
#' }
#'
#' @examples
#' sim <- sim_rdstagger(n = 400, nperiods = 8, n_cohorts = 2,
#'                      true_direct = 0.3, seed = 42)
#' res <- rdstagger_attgt(data = sim$data, yname = "y", xname = "x",
#'                        gname = "g", tname = "period", idname = "id",
#'                        bw = 1.5, boot = FALSE)
#' pt  <- rdstagger_pretest(res)
#' print(pt)
#'
#' @importFrom stats pchisq pnorm
#' @export
rdstagger_pretest <- function(
    x,
    method = c("joint", "individual", "both")
) {
  if (!inherits(x, "rdstagger_attgt"))
    stop("'x' must be an object of class 'rdstagger_attgt'.")

  method <- match.arg(method)

  pre <- x$attgt[x$attgt$pre_post == "pre" & !is.na(x$attgt$att), ]

  if (nrow(pre) == 0L) {
    message("No pre-treatment ATT(g,t) cells found.")
    return(invisible(NULL))
  }

  # Individual tests
  indiv <- data.frame(
    cohort   = pre$cohort,
    period   = pre$period,
    att      = pre$att,
    se       = pre$se,
    tstat    = pre$att / pre$se,
    pval     = 2 * stats::pnorm(-abs(pre$att / pre$se)),
    sig05    = abs(pre$att / pre$se) > stats::qnorm(0.975)
  )

  # Joint chi-squared test (Wald-type)
  valid   <- !is.na(indiv$tstat) & !is.infinite(indiv$tstat)
  tstats  <- indiv$tstat[valid]
  df_val  <- length(tstats)
  chi2    <- sum(tstats^2)
  pval_j  <- stats::pchisq(chi2, df = df_val, lower.tail = FALSE)

  joint <- list(
    statistic = chi2,
    df        = df_val,
    pval      = pval_j,
    test      = "Wald joint test of pre-treatment ATT(g,t) = 0"
  )

  out <- list(
    joint      = if (method %in% c("joint",      "both")) joint      else NULL,
    individual = if (method %in% c("individual", "both")) indiv      else NULL,
    passes     = pval_j > 0.05,
    n_pre_cells = nrow(pre)
  )

  class(out) <- "rdstagger_pretest"
  out
}


#' @export
print.rdstagger_pretest <- function(x, ...) {
  cat("\nrdstagger Pre-Treatment Falsification Test\n")
  cat("==========================================\n")
  cat(sprintf("Pre-treatment ATT(g,t) cells: %d\n\n", x$n_pre_cells))

  if (!is.null(x$joint)) {
    cat("Joint test (H0: all pre-treatment ATT = 0):\n")
    cat(sprintf("  Chi-squared(%d) = %.4f,  p-value = %.4f\n",
                x$joint$df, x$joint$statistic, x$joint$pval))
    cat(sprintf("  Result: %s\n\n",
                if (x$passes) "PASS (no evidence of pre-trends)"
                else "FAIL (evidence of pre-trends)"))
  }

  if (!is.null(x$individual)) {
    cat("Individual cell tests:\n")
    print(x$individual[, c("cohort", "period", "att", "se",
                            "tstat", "pval", "sig05")],
          row.names = FALSE, digits = 4)
  }

  invisible(x)
}
