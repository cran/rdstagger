#' Estimate Group-Time Average Treatment Effects in Staggered RD
#'
#' @description
#' Main estimation function for the staggered RD framework with network
#' interference. Estimates ATT(g, t) — the average treatment effect for
#' cohort \eqn{g} at time \eqn{t} — separately for direct effects on
#' treated units and spillover effects on their network neighbors, within
#' an RD bandwidth around the cutoff.
#'
#' @param data A \code{data.frame} in long (panel) format.
#' @param yname Character. Outcome variable name.
#' @param xname Character. Running variable name.
#' @param cutoff Numeric. RD cutoff. Default \code{0}.
#' @param gname Character. Cohort variable name (\code{Inf}/\code{NA}
#'   for never-treated).
#' @param tname Character. Time period variable name.
#' @param idname Character. Unit identifier variable name.
#' @param network Matrix or \code{NULL}. \eqn{n \times n} adjacency matrix
#'   for spillover estimation. If \code{NULL}, spillovers are not estimated.
#' @param bw Numeric or \code{"optimal"}. Bandwidth around the cutoff.
#'   If \code{"optimal"}, calls \code{\link{rdstagger_bw}} internally.
#'   Default \code{"optimal"}.
#' @param control_group Character. Which units form the control group.
#'   \code{"nevertreated"} (default) or \code{"notyetreated"}.
#' @param xformla Formula or \code{NULL}. Covariate formula for outcome
#'   regression (e.g., \code{~ age + income}). Default \code{NULL}.
#' @param doubly_robust Logical. Use doubly-robust estimator. Default \code{TRUE}.
#' @param boot Logical. Compute bootstrap standard errors. Default \code{TRUE}.
#' @param nboot Integer. Number of bootstrap replications. Default \code{999}.
#' @param alpha Numeric. Significance level for confidence intervals.
#'   Default \code{0.05}.
#' @param kernel Character. RD kernel. Default \code{"triangular"}.
#'
#' @return An object of class \code{"rdstagger_attgt"}, a list with:
#' \describe{
#'   \item{\code{attgt}}{Data frame of ATT(g,t) estimates (direct effects)}
#'   \item{\code{spillgt}}{Data frame of spillover ATT(g,t) estimates
#'     (if \code{network} supplied)}
#'   \item{\code{args}}{List of call arguments}
#'   \item{\code{bandwidth}}{Bandwidth used}
#' }
#'
#' @examples
#' sim <- sim_rdstagger(n = 300, nperiods = 6, n_cohorts = 2,
#'                      true_direct = 0.3, true_spill = 0.1, seed = 42)
#'
#' res <- rdstagger_attgt(
#'   data    = sim$data,
#'   yname   = "y",
#'   xname   = "x",
#'   cutoff  = 0,
#'   gname   = "g",
#'   tname   = "period",
#'   idname  = "id",
#'   network = sim$network,
#'   bw      = 1.5,
#'   boot    = FALSE
#' )
#' print(res)
#'
#' @importFrom stats lm coef vcov weighted.mean
#' @importFrom sandwich vcovHC
#' @export
rdstagger_attgt <- function(
    data,
    yname,
    xname,
    cutoff        = 0,
    gname,
    tname,
    idname,
    network       = NULL,
    bw            = "optimal",
    control_group = c("nevertreated", "notyetreated"),
    xformla       = NULL,
    doubly_robust = TRUE,
    boot          = TRUE,
    nboot         = 999L,
    alpha         = 0.05,
    kernel        = c("triangular", "epanechnikov", "uniform")
) {
  control_group <- match.arg(control_group)
  kernel        <- match.arg(kernel)

  .check_data(data, yname, xname, gname, tname)
  if (!idname %in% names(data))
    stop(sprintf("'%s' not found in data.", idname))

  y   <- data[[yname]]
  x   <- data[[xname]]
  g   <- data[[gname]]
  tt  <- data[[tname]]
  ids <- data[[idname]]

  cohorts <- sort(unique(g[!is.infinite(g) & !is.na(g)]))
  periods <- sort(unique(tt))

  # ---- Bandwidth -------------------------------------------------------
  if (identical(bw, "optimal")) {
    bw_obj <- rdstagger_bw(data, yname, xname, cutoff, gname, tname, kernel)
    bw_use <- bw_obj$bw_common
    if (is.na(bw_use)) {
      warning("Optimal bandwidth could not be computed; using bw = 1.")
      bw_use <- 1
    }
  } else {
    bw_use <- as.numeric(bw)
  }

  # Bandwidth restriction
  in_bw <- abs(x - cutoff) <= bw_use

  # ---- Kernel weights ---------------------------------------------------
  w <- .kernel_weights(x, cutoff, bw_use, kernel)

  # ---- Loop over cohort x time cells ------------------------------------
  attgt_list <- vector("list", length(cohorts) * length(periods))
  idx_list   <- 0L

  for (gc in cohorts) {
    for (tp in periods) {
      idx_list <- idx_list + 1L

      # Define treated and control units within bandwidth
      if (control_group == "nevertreated") {
        ctrl_flag <- is.infinite(g)
      } else {
        ctrl_flag <- is.infinite(g) | (g > tp)
      }

      treat_flag  <- (g == gc)
      post_flag   <- (tt == tp)
      base_flag   <- (tt == (gc - 1L))   # base period = period before cohort g

      # Treated: cohort gc, in bandwidth
      treat_post  <- which(treat_flag & post_flag  & in_bw)
      treat_base  <- which(treat_flag & base_flag  & in_bw)
      ctrl_post   <- which(ctrl_flag  & post_flag  & in_bw)
      ctrl_base   <- which(ctrl_flag  & base_flag  & in_bw)

      # Need at least some observations in each cell
      min_obs <- 5L
      if (any(c(length(treat_post), length(treat_base),
                length(ctrl_post),  length(ctrl_base)) < min_obs)) {
        attgt_list[[idx_list]] <- .empty_attgt(gc, tp)
        next
      }

      att_est <- tryCatch(
        .did_estimator(
          y             = y,
          x             = x,
          w             = w,
          treat_post    = treat_post,
          treat_base    = treat_base,
          ctrl_post     = ctrl_post,
          ctrl_base     = ctrl_base,
          xformla       = xformla,
          data          = data,
          doubly_robust = doubly_robust
        ),
        error = function(e) list(att = NA_real_, se = NA_real_)
      )

      # Bootstrap SE
      se_val <- if (boot && !is.na(att_est$att)) {
        .bootstrap_se(
          y             = y,
          x             = x,
          g             = g,
          tt            = tt,
          w             = w,
          gc            = gc,
          tp            = tp,
          in_bw         = in_bw,
          control_group = control_group,
          xformla       = xformla,
          data          = data,
          doubly_robust = doubly_robust,
          nboot         = nboot
        )
      } else {
        att_est$se
      }

      attgt_list[[idx_list]] <- data.frame(
        cohort   = gc,
        period   = tp,
        att      = att_est$att,
        se       = se_val,
        ci_lower = att_est$att - stats::qnorm(1 - alpha / 2) * se_val,
        ci_upper = att_est$att + stats::qnorm(1 - alpha / 2) * se_val,
        pval     = 2 * stats::pnorm(-abs(att_est$att / se_val)),
        n_treat  = length(treat_post),
        n_ctrl   = length(ctrl_post),
        pre_post = ifelse(tp < gc, "pre", "post")
      )
    }
  }

  attgt_df <- do.call(rbind, attgt_list)
  attgt_df <- attgt_df[!is.na(attgt_df$att), ]

  # ---- Spillover estimates ----------------------------------------------
  spill_df <- NULL
  if (!is.null(network)) {
    spill_df <- rdstagger_spillover(
      data    = data,
      yname   = yname,
      xname   = xname,
      cutoff  = cutoff,
      gname   = gname,
      tname   = tname,
      idname  = idname,
      network = network,
      bw      = bw_use,
      kernel  = kernel,
      boot    = boot,
      nboot   = nboot,
      alpha   = alpha
    )
  }

  structure(
    list(
      attgt     = attgt_df,
      spillgt   = spill_df,
      bandwidth = bw_use,
      args      = list(
        yname         = yname,
        xname         = xname,
        cutoff        = cutoff,
        gname         = gname,
        tname         = tname,
        idname        = idname,
        control_group = control_group,
        doubly_robust = doubly_robust,
        kernel        = kernel,
        alpha         = alpha
      )
    ),
    class = "rdstagger_attgt"
  )
}


# -------------------------------------------------------------------------
# Internal: DiD estimator within bandwidth
# -------------------------------------------------------------------------
.did_estimator <- function(y, x, w, treat_post, treat_base,
                            ctrl_post, ctrl_base, xformla, data,
                            doubly_robust) {

  # Simple DiD means estimator (with kernel weights)
  delta_treat <- stats::weighted.mean(y[treat_post], w[treat_post]) -
    stats::weighted.mean(y[treat_base], w[treat_base])

  delta_ctrl  <- stats::weighted.mean(y[ctrl_post],  w[ctrl_post])  -
    stats::weighted.mean(y[ctrl_base],  w[ctrl_base])

  att_raw <- delta_treat - delta_ctrl

  # Doubly-robust correction
  if (doubly_robust && !is.null(xformla)) {
    att_raw <- tryCatch({
      .dr_correction(y, x, w, treat_post, treat_base,
                     ctrl_post, ctrl_base, xformla, data)
    }, error = function(e) att_raw)
  }

  # Analytic SE (sandwich)
  n_eff <- length(treat_post) + length(ctrl_post)
  se_val <- tryCatch({
    all_idx <- c(treat_post, ctrl_post, treat_base, ctrl_base)
    y_sub   <- y[all_idx]
    x_sub   <- x[all_idx]
    w_sub   <- w[all_idx]
    sqrt(stats::var(y_sub * w_sub, na.rm = TRUE) / n_eff)
  }, error = function(e) NA_real_)

  list(att = att_raw, se = se_val)
}


# -------------------------------------------------------------------------
# Internal: Doubly-robust correction
# -------------------------------------------------------------------------
.dr_correction <- function(y, x, w, treat_post, treat_base,
                             ctrl_post, ctrl_base, xformla, data) {

  all_idx  <- c(treat_post, ctrl_post, treat_base, ctrl_base)
  y_sub    <- y[all_idx]
  x_sub    <- x[all_idx]
  w_sub    <- w[all_idx]
  d_sub    <- as.integer(seq_along(all_idx) <= length(treat_post) +
                           length(ctrl_post) &
                           seq_along(all_idx) <= length(treat_post))

  rhs      <- paste(as.character(xformla)[2], "+ x_sub")
  fmla     <- stats::as.formula(paste("y_sub ~", rhs))

  fit_ctrl <- tryCatch(
    stats::lm(fmla,
               data    = data.frame(y_sub, x_sub),
               weights = w_sub),
    error = function(e) NULL
  )

  if (is.null(fit_ctrl)) {
    # fallback to raw DiD
    return(
      stats::weighted.mean(y[treat_post], w[treat_post]) -
        stats::weighted.mean(y[treat_base], w[treat_base]) -
        (stats::weighted.mean(y[ctrl_post], w[ctrl_post]) -
           stats::weighted.mean(y[ctrl_base], w[ctrl_base]))
    )
  }

  y_hat    <- stats::predict(fit_ctrl,
                              newdata = data.frame(x_sub = x[treat_post]))
  resid    <- y[treat_post] - y_hat

  stats::weighted.mean(resid, w[treat_post])
}


# -------------------------------------------------------------------------
# Internal: Bootstrap SE
# -------------------------------------------------------------------------
.bootstrap_se <- function(y, x, g, tt, w, gc, tp, in_bw,
                            control_group, xformla, data,
                            doubly_robust, nboot) {

  if (control_group == "nevertreated") {
    ctrl_flag <- is.infinite(g)
  } else {
    ctrl_flag <- is.infinite(g) | (g > tp)
  }

  treat_flag <- (g == gc)
  all_units  <- unique(c(
    which(treat_flag & in_bw),
    which(ctrl_flag  & in_bw)
  ))

  if (length(all_units) < 10L) return(NA_real_)

  boot_atts <- vapply(seq_len(nboot), function(b) {
    boot_units <- sample(all_units, length(all_units), replace = TRUE)

    yb  <- y[boot_units];  xb <- x[boot_units]
    gb  <- g[boot_units];  tb <- tt[boot_units]
    wb  <- w[boot_units]

    tp_post  <- which(tb == tp  & gb == gc)
    tp_base  <- which(tb == (gc - 1L) & gb == gc)
    ct_post  <- which(tb == tp  & (if (control_group == "nevertreated")
      is.infinite(gb) else is.infinite(gb) | gb > tp))
    ct_base  <- which(tb == (gc - 1L) & (if (control_group == "nevertreated")
      is.infinite(gb) else is.infinite(gb) | gb > tp))

    if (any(c(length(tp_post), length(tp_base),
              length(ct_post), length(ct_base)) < 2L))
      return(NA_real_)

    tryCatch(
      .did_estimator(yb, xb, wb, tp_post, tp_base, ct_post, ct_base,
                     xformla, data, doubly_robust)$att,
      error = function(e) NA_real_
    )
  }, numeric(1L))

  stats::sd(boot_atts, na.rm = TRUE)
}


# -------------------------------------------------------------------------
# Internal: Kernel weights
# -------------------------------------------------------------------------
.kernel_weights <- function(x, cutoff, bw, kernel) {
  u <- abs(x - cutoff) / bw
  w <- switch(kernel,
    triangular   = pmax(1 - u, 0),
    epanechnikov = pmax(0.75 * (1 - u^2), 0),
    uniform      = as.numeric(u <= 1)
  )
  w
}


# -------------------------------------------------------------------------
# Internal: Empty ATT row
# -------------------------------------------------------------------------
.empty_attgt <- function(gc, tp) {
  data.frame(cohort = gc, period = tp, att = NA_real_, se = NA_real_,
             ci_lower = NA_real_, ci_upper = NA_real_, pval = NA_real_,
             n_treat = 0L, n_ctrl = 0L, pre_post = NA_character_)
}


# -------------------------------------------------------------------------
# S3 methods
# -------------------------------------------------------------------------

#' @export
print.rdstagger_attgt <- function(x, ...) {
  cat("\nrdstagger ATT(g,t) Estimates\n")
  cat("============================\n")
  cat(sprintf("Bandwidth:     %.4f\n", x$bandwidth))
  cat(sprintf("Cohorts:       %s\n",
              paste(sort(unique(x$attgt$cohort)), collapse = ", ")))
  cat(sprintf("Periods:       %s\n",
              paste(sort(unique(x$attgt$period)), collapse = ", ")))
  cat(sprintf("Control group: %s\n\n", x$args$control_group))

  post <- x$attgt[x$attgt$pre_post == "post" & !is.na(x$attgt$att), ]
  if (nrow(post) > 0L) {
    cat("Post-treatment ATT(g,t):\n")
    print(post[, c("cohort", "period", "att", "se", "ci_lower",
                   "ci_upper", "pval")], row.names = FALSE, digits = 4)
  }

  if (!is.null(x$spillgt)) {
    cat("\nSpillover estimates available. Use x$spillgt to view.\n")
  }
  invisible(x)
}


#' @export
summary.rdstagger_attgt <- function(object, ...) {
  cat("\nrdstagger Summary\n")
  cat("=================\n")

  post <- object$attgt[object$attgt$pre_post == "post" &
                         !is.na(object$attgt$att), ]
  pre  <- object$attgt[object$attgt$pre_post == "pre"  &
                         !is.na(object$attgt$att), ]

  if (nrow(post) > 0L) {
    cat(sprintf("Overall ATT (simple avg): %.4f\n",
                mean(post$att, na.rm = TRUE)))
    cat(sprintf("Post-treatment cells:     %d\n", nrow(post)))
  }
  if (nrow(pre) > 0L) {
    cat(sprintf("Pre-treatment cells:      %d\n", nrow(pre)))
    cat(sprintf("Max |pre-trend|:          %.4f\n",
                max(abs(pre$att), na.rm = TRUE)))
  }

  invisible(object)
}
