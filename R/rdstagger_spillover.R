#' Estimate Spillover Effects in Staggered RD
#'
#' @description
#' Estimates the spillover (indirect) treatment effects on network neighbors
#' of treated units within the RD bandwidth. Spillover effects are estimated
#' separately for each cohort-time cell.
#'
#' @param data A \code{data.frame} in long panel format.
#' @param yname Character. Outcome variable name.
#' @param xname Character. Running variable name.
#' @param cutoff Numeric. RD cutoff. Default \code{0}.
#' @param gname Character. Cohort variable name.
#' @param tname Character. Time period variable name.
#' @param idname Character. Unit identifier variable name.
#' @param network Matrix. \eqn{n \times n} adjacency matrix.
#' @param bw Numeric. Bandwidth around the cutoff.
#' @param kernel Character. RD kernel. Default \code{"triangular"}.
#' @param boot Logical. Bootstrap standard errors. Default \code{TRUE}.
#' @param nboot Integer. Bootstrap replications. Default \code{999}.
#' @param alpha Numeric. Significance level. Default \code{0.05}.
#'
#' @return A \code{data.frame} with columns:
#' \describe{
#'   \item{\code{cohort}}{Treatment cohort}
#'   \item{\code{period}}{Time period}
#'   \item{\code{spill_att}}{Spillover ATT estimate}
#'   \item{\code{se}}{Standard error}
#'   \item{\code{ci_lower}, \code{ci_upper}}{Confidence interval}
#'   \item{\code{pval}}{p-value}
#'   \item{\code{n_exposed}}{Number of exposed neighbors}
#' }
#'
#' @examples
#' sim <- sim_rdstagger(n = 300, nperiods = 6, n_cohorts = 2,
#'                      true_direct = 0.3, true_spill = 0.15, seed = 42)
#' sp  <- rdstagger_spillover(
#'   data    = sim$data,  yname = "y",   xname = "x",
#'   gname   = "g",       tname = "period", idname = "id",
#'   network = sim$network, bw = 1.5, boot = FALSE
#' )
#' head(sp)
#'
#' @importFrom stats weighted.mean qnorm pnorm sd var
#' @export
rdstagger_spillover <- function(
    data,
    yname,
    xname,
    cutoff = 0,
    gname,
    tname,
    idname,
    network,
    bw,
    kernel = c("triangular", "epanechnikov", "uniform"),
    boot   = TRUE,
    nboot  = 999L,
    alpha  = 0.05
) {
  kernel <- match.arg(kernel)

  y   <- data[[yname]]
  x   <- data[[xname]]
  g   <- data[[gname]]
  tt  <- data[[tname]]
  ids <- data[[idname]]

  units   <- sort(unique(ids))
  n_units <- length(units)
  cohorts <- sort(unique(g[!is.infinite(g) & !is.na(g)]))
  periods <- sort(unique(tt))

  w     <- .kernel_weights(x, cutoff, bw, kernel)
  in_bw <- abs(x - cutoff) <= bw

  # Map unit id to row index in network matrix
  id_to_idx <- match(ids, units)

  results <- vector("list", length(cohorts) * length(periods))
  counter <- 0L

  for (gc in cohorts) {
    for (tp in periods) {
      counter <- counter + 1L

      # Exposed neighbors: never-treated units whose treated neighbor
      # belongs to cohort gc and tp >= gc
      if (tp < gc) {
        # Pre-treatment spillover (should be ~0)
        exposed_flag <- vapply(seq_along(ids), function(i) {
          if (!is.infinite(g[i])) return(FALSE)
          unit_i   <- ids[i]
          idx_i    <- match(unit_i, units)
          nei_idxs <- which(network[idx_i, ] == 1L)
          if (length(nei_idxs) == 0L) return(FALSE)
          any(g[ids %in% units[nei_idxs]] == gc)
        }, logical(1L))
      } else {
        exposed_flag <- vapply(seq_along(ids), function(i) {
          if (!is.infinite(g[i])) return(FALSE)
          unit_i   <- ids[i]
          idx_i    <- match(unit_i, units)
          nei_idxs <- which(network[idx_i, ] == 1L)
          if (length(nei_idxs) == 0L) return(FALSE)
          any(g[ids %in% units[nei_idxs]] == gc)
        }, logical(1L))
      }

      # Pure controls: never-treated, no treated neighbors, in bandwidth
      pure_ctrl_flag <- is.infinite(g) & !exposed_flag

      exp_post  <- which(exposed_flag   & tt == tp & in_bw)
      exp_base  <- which(exposed_flag   & tt == (gc - 1L) & in_bw)
      ctrl_post <- which(pure_ctrl_flag & tt == tp & in_bw)
      ctrl_base <- which(pure_ctrl_flag & tt == (gc - 1L) & in_bw)

      min_obs <- 3L
      if (any(c(length(exp_post), length(exp_base),
                length(ctrl_post), length(ctrl_base)) < min_obs)) {
        results[[counter]] <- data.frame(
          cohort     = gc, period = tp, spill_att = NA_real_,
          se         = NA_real_, ci_lower = NA_real_,
          ci_upper   = NA_real_, pval = NA_real_,
          n_exposed  = length(exp_post),
          pre_post   = ifelse(tp < gc, "pre", "post")
        )
        next
      }

      # DiD on exposed neighbors vs pure controls
      spill_est <- stats::weighted.mean(y[exp_post],  w[exp_post])  -
        stats::weighted.mean(y[exp_base],  w[exp_base])  -
        (stats::weighted.mean(y[ctrl_post], w[ctrl_post]) -
           stats::weighted.mean(y[ctrl_base], w[ctrl_base]))

      # SE
      n_eff   <- length(exp_post) + length(ctrl_post)
      se_val  <- sqrt(stats::var(y[c(exp_post, ctrl_post)],
                                  na.rm = TRUE) / n_eff)

      if (boot) {
        all_boot <- c(exp_post, exp_base, ctrl_post, ctrl_base)
        boot_sp  <- vapply(seq_len(nboot), function(b) {
          bi  <- sample(all_boot, length(all_boot), replace = TRUE)
          yb  <- y[bi]; wb <- w[bi]
          nep <- sum(bi %in% exp_post);  neb <- sum(bi %in% exp_base)
          ncp <- sum(bi %in% ctrl_post); ncb <- sum(bi %in% ctrl_base)
          if (any(c(nep, neb, ncp, ncb) < 2L)) return(NA_real_)
          tryCatch({
            ep_b  <- bi[bi %in% exp_post];  eb_b  <- bi[bi %in% exp_base]
            cp_b  <- bi[bi %in% ctrl_post]; cb_b  <- bi[bi %in% ctrl_base]
            stats::weighted.mean(y[ep_b], w[ep_b]) -
              stats::weighted.mean(y[eb_b], w[eb_b]) -
              (stats::weighted.mean(y[cp_b], w[cp_b]) -
                 stats::weighted.mean(y[cb_b], w[cb_b]))
          }, error = function(e) NA_real_)
        }, numeric(1L))
        se_val <- stats::sd(boot_sp, na.rm = TRUE)
      }

      results[[counter]] <- data.frame(
        cohort    = gc,
        period    = tp,
        spill_att = spill_est,
        se        = se_val,
        ci_lower  = spill_est - stats::qnorm(1 - alpha / 2) * se_val,
        ci_upper  = spill_est + stats::qnorm(1 - alpha / 2) * se_val,
        pval      = 2 * stats::pnorm(-abs(spill_est / se_val)),
        n_exposed = length(exp_post),
        pre_post  = ifelse(tp < gc, "pre", "post")
      )
    }
  }

  out <- do.call(rbind, results)
  out[!is.na(out$spill_att), ]
}
