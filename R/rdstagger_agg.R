#' Aggregate ATT(g,t) Estimates
#'
#' @description
#' Aggregates group-time average treatment effects ATT(g,t) from
#' \code{\link{rdstagger_attgt}} into summary estimands: event-study
#' (dynamic), cohort-level, calendar-time, or overall ATT.
#'
#' @param x An object of class \code{"rdstagger_attgt"} from
#'   \code{\link{rdstagger_attgt}}.
#' @param type Character. Aggregation type: \code{"dynamic"} (event-study),
#'   \code{"group"} (by cohort), \code{"calendar"} (by calendar period),
#'   or \code{"overall"}. Default \code{"dynamic"}.
#' @param min_periods Integer. Minimum number of cohort-time cells required
#'   to include an event-time bin. Default \code{1}.
#'
#' @return An object of class \code{"rdstagger_agg"}, a list with:
#' \describe{
#'   \item{\code{agg}}{Data frame of aggregated estimates}
#'   \item{\code{type}}{Aggregation type used}
#'   \item{\code{overall_att}}{Simple overall ATT (post-treatment average)}
#'   \item{\code{attgt}}{The original ATT(g,t) data frame}
#' }
#'
#' @examples
#' sim <- sim_rdstagger(n = 300, nperiods = 6, n_cohorts = 2,
#'                      true_direct = 0.3, seed = 42)
#' res <- rdstagger_attgt(data = sim$data, yname = "y", xname = "x",
#'                        gname = "g", tname = "period", idname = "id",
#'                        bw = 1.5, boot = FALSE)
#'
#' # Event study
#' agg_dyn <- rdstagger_agg(res, type = "dynamic")
#' print(agg_dyn)
#' plot(agg_dyn)
#'
#' # Overall ATT
#' agg_ov <- rdstagger_agg(res, type = "overall")
#' print(agg_ov)
#'
#' @export
rdstagger_agg <- function(x, type = c("dynamic", "group",
                                       "calendar", "overall"),
                           min_periods = 1L) {
  if (!inherits(x, "rdstagger_attgt"))
    stop("'x' must be an object of class 'rdstagger_attgt'.")

  type <- match.arg(type)
  df   <- x$attgt
  df   <- df[!is.na(df$att), ]

  agg <- switch(type,
    dynamic  = .agg_dynamic(df, min_periods),
    group    = .agg_group(df),
    calendar = .agg_calendar(df),
    overall  = .agg_overall(df)
  )

  overall_att <- mean(df$att[df$pre_post == "post"], na.rm = TRUE)

  structure(
    list(agg = agg, type = type,
         overall_att = overall_att, attgt = df),
    class = "rdstagger_agg"
  )
}


# ---- Dynamic (event-study) aggregation ----------------------------------
.agg_dynamic <- function(df, min_periods) {
  df$event_time <- df$period - df$cohort

  et_vals <- sort(unique(df$event_time))
  out <- lapply(et_vals, function(et) {
    sub <- df[df$event_time == et, ]
    if (nrow(sub) < min_periods) return(NULL)
    data.frame(
      event_time = et,
      att        = mean(sub$att, na.rm = TRUE),
      se         = sqrt(mean(sub$se^2, na.rm = TRUE)),
      n_cells    = nrow(sub),
      pre_post   = ifelse(et < 0, "pre", "post")
    )
  })
  out_df       <- do.call(rbind, Filter(Negate(is.null), out))
  out_df$ci_lower <- out_df$att - 1.96 * out_df$se
  out_df$ci_upper <- out_df$att + 1.96 * out_df$se
  out_df$pval     <- 2 * stats::pnorm(-abs(out_df$att / out_df$se))
  out_df
}


# ---- Group (cohort-level) aggregation -----------------------------------
.agg_group <- function(df) {
  cohorts <- sort(unique(df$cohort))
  out <- lapply(cohorts, function(gc) {
    sub <- df[df$cohort == gc & df$pre_post == "post", ]
    if (nrow(sub) == 0L) return(NULL)
    data.frame(
      cohort   = gc,
      att      = mean(sub$att, na.rm = TRUE),
      se       = sqrt(mean(sub$se^2, na.rm = TRUE)),
      n_cells  = nrow(sub)
    )
  })
  out_df          <- do.call(rbind, Filter(Negate(is.null), out))
  out_df$ci_lower <- out_df$att - 1.96 * out_df$se
  out_df$ci_upper <- out_df$att + 1.96 * out_df$se
  out_df$pval     <- 2 * stats::pnorm(-abs(out_df$att / out_df$se))
  out_df
}


# ---- Calendar-time aggregation ------------------------------------------
.agg_calendar <- function(df) {
  periods <- sort(unique(df$period))
  out <- lapply(periods, function(tp) {
    sub <- df[df$period == tp & df$pre_post == "post", ]
    if (nrow(sub) == 0L) return(NULL)
    data.frame(
      period  = tp,
      att     = mean(sub$att, na.rm = TRUE),
      se      = sqrt(mean(sub$se^2, na.rm = TRUE)),
      n_cells = nrow(sub)
    )
  })
  out_df          <- do.call(rbind, Filter(Negate(is.null), out))
  out_df$ci_lower <- out_df$att - 1.96 * out_df$se
  out_df$ci_upper <- out_df$att + 1.96 * out_df$se
  out_df$pval     <- 2 * stats::pnorm(-abs(out_df$att / out_df$se))
  out_df
}


# ---- Overall ATT --------------------------------------------------------
.agg_overall <- function(df) {
  sub <- df[df$pre_post == "post", ]
  data.frame(
    att      = mean(sub$att, na.rm = TRUE),
    se       = sqrt(mean(sub$se^2, na.rm = TRUE)),
    n_cells  = nrow(sub),
    ci_lower = mean(sub$att, na.rm = TRUE) - 1.96 *
      sqrt(mean(sub$se^2, na.rm = TRUE)),
    ci_upper = mean(sub$att, na.rm = TRUE) + 1.96 *
      sqrt(mean(sub$se^2, na.rm = TRUE))
  )
}


# ---- S3 methods ---------------------------------------------------------

#' @export
print.rdstagger_agg <- function(x, ...) {
  cat(sprintf("\nrdstagger Aggregation -- type: %s\n", x$type))
  cat(rep("=", 40), "\n", sep = "")
  cat(sprintf("Overall ATT: %.4f\n\n", x$overall_att))
  print(x$agg, row.names = FALSE, digits = 4)
  invisible(x)
}


#' Plot Aggregated ATT Estimates
#'
#' @description
#' Produces a \code{ggplot2} event-study or aggregation plot from an
#' \code{"rdstagger_agg"} object.
#'
#' @param x An object of class \code{"rdstagger_agg"}.
#' @param ... Additional arguments (currently unused).
#'
#' @return A \code{ggplot2} object.
#'
#' @examples
#' sim <- sim_rdstagger(n = 300, nperiods = 6, n_cohorts = 2,
#'                      true_direct = 0.3, seed = 42)
#' res <- rdstagger_attgt(data = sim$data, yname = "y", xname = "x",
#'                        gname = "g", tname = "period", idname = "id",
#'                        bw = 1.5, boot = FALSE)
#' agg <- rdstagger_agg(res, type = "dynamic")
#' plot(agg)
#'
#' @importFrom ggplot2 ggplot aes geom_point geom_errorbar geom_hline
#'   geom_vline labs theme_bw theme element_text element_blank
#'   scale_color_manual
#' @export
plot.rdstagger_agg <- function(x, ...) {
  df   <- x$agg
  type <- x$type

  # x-axis variable
  xvar <- switch(type,
    dynamic  = "event_time",
    group    = "cohort",
    calendar = "period",
    overall  = NULL
  )

  if (is.null(xvar)) {
    message("No plot available for type = 'overall'.")
    return(invisible(NULL))
  }

  # Color by pre/post for dynamic
  if (type == "dynamic" && "pre_post" %in% names(df)) {
    p <- ggplot2::ggplot(df,
           ggplot2::aes(x = .data[[xvar]], y = .data[["att"]],
                        color = .data[["pre_post"]])) +
      ggplot2::scale_color_manual(
        values = c(pre = "#E41A1C", post = "#377EB8"),
        name   = ""
      )
  } else {
    p <- ggplot2::ggplot(df,
           ggplot2::aes(x = .data[[xvar]], y = .data[["att"]]))
  }

  p <- p +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                        color = "grey50") +
    ggplot2::geom_point(size = 2.5) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = .data[["ci_lower"]], ymax = .data[["ci_upper"]]),
      width = 0.2
    ) +
    ggplot2::labs(
      title    = switch(type,
        dynamic  = "Event Study: Staggered RD ATT",
        group    = "ATT by Treatment Cohort",
        calendar = "ATT by Calendar Period"
      ),
      x        = switch(type,
        dynamic  = "Event Time (periods relative to treatment)",
        group    = "Cohort (first treated period)",
        calendar = "Calendar Period"
      ),
      y        = "ATT Estimate (95% CI)"
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      legend.position  = "bottom",
      plot.title       = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank()
    )

  if (type == "dynamic") {
    p <- p + ggplot2::geom_vline(xintercept = -0.5, linetype = "dotted",
                                  color = "black")
  }

  p
}
