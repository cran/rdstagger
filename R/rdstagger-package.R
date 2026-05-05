#' rdstagger: Staggered Regression Discontinuity with Network Interference
#'
#' @description
#' Implements a unified framework combining staggered difference-in-differences
#' with regression discontinuity designs and network interference. Extends
#' Callaway and Sant'Anna (2021) to settings where:
#' \enumerate{
#'   \item Treatment assignment is determined by a running variable crossing a cutoff (RD)
#'   \item Treatment adoption timing is heterogeneous across units (staggered DiD)
#'   \item Spillover effects operate through a known network structure (interference)
#' }
#'
#' @section Main functions:
#' \describe{
#'   \item{\code{\link{sim_rdstagger}}}{Simulate a staggered RD panel dataset with interference}
#'   \item{\code{\link{rdstagger_bw}}}{Optimal bandwidth selection per cohort-time cell}
#'   \item{\code{\link{rdstagger_attgt}}}{Estimate ATT(g,t) — direct and spillover effects}
#'   \item{\code{\link{rdstagger_spillover}}}{Estimate spillover effects at network distance d}
#'   \item{\code{\link{rdstagger_agg}}}{Aggregate ATT(g,t) into event-study or overall ATT}
#'   \item{\code{\link{rdstagger_pretest}}}{Pre-treatment parallel trends falsification tests}
#' }
#'
#' @section References:
#' Callaway, B., & Sant'Anna, P. H. C. (2021). Difference-in-differences with
#' multiple time periods. \emph{Journal of Econometrics}, 225(2), 200-230.
#'
#' Calonico, S., Cattaneo, M. D., & Titiunik, R. (2014). Robust nonparametric
#' confidence intervals for regression-discontinuity designs.
#' \emph{Econometrica}, 82(6), 2295-2326.
#'
#' Manski, C. F. (2013). Identification of treatment response with social
#' interactions. \emph{The Econometrics Journal}, 16(1), S1-S23.
#'
#' @docType package
#' @name rdstagger-package
#' @aliases rdstagger
"_PACKAGE"
