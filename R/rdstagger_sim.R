#' Simulate a Staggered RD Panel Dataset with Network Interference
#'
#' @description
#' Generates synthetic panel data suitable for testing and demonstrating
#' the \code{rdstagger} estimators. The data generating process features
#' a running variable with a cutoff-based treatment assignment, staggered
#' adoption across cohorts, and network spillover effects.
#'
#' @param n Integer. Number of units. Default 500.
#' @param nperiods Integer. Number of time periods. Default 8.
#' @param n_cohorts Integer. Number of treatment cohorts. Default 3.
#' @param cutoff Numeric. RD cutoff value on the running variable. Default 0.
#' @param bw Numeric. True bandwidth around the cutoff. Default 1.
#' @param network_density Numeric. Probability of a network tie between
#'   any two units (Erdos-Renyi model). Must be in (0, 1). Default 0.1.
#' @param true_direct Numeric. True direct average treatment effect. Default 0.3.
#' @param true_spill Numeric. True spillover effect on network neighbors. Default 0.1.
#' @param outcome_type Character. One of \code{"continuous"}, \code{"binary"},
#'   or \code{"count"}. Default \code{"continuous"}.
#' @param heterogeneous_te Logical. If \code{TRUE}, treatment effects vary
#'   by cohort. Default \code{FALSE}.
#' @param seed Integer. Random seed for reproducibility. Default \code{NULL}.
#'
#' @return A list with three elements:
#' \describe{
#'   \item{\code{data}}{A \code{data.frame} with columns:
#'     \code{id}, \code{period}, \code{y}, \code{x} (running variable),
#'     \code{g} (cohort, \code{Inf} for never-treated),
#'     \code{treated}, \code{neighbor_treated}, \code{spillover_share}}
#'   \item{\code{network}}{An \eqn{n \times n} adjacency matrix}
#'   \item{\code{true_params}}{A list of the true parameter values used
#'     to generate the data}
#' }
#'
#' @examples
#' # Basic continuous outcome
#' sim <- sim_rdstagger(n = 300, nperiods = 6, n_cohorts = 2,
#'                      true_direct = 0.3, true_spill = 0.1, seed = 42)
#' head(sim$data)
#' sim$true_params
#'
#' # Binary outcome
#' sim_bin <- sim_rdstagger(n = 500, nperiods = 8, n_cohorts = 3,
#'                          outcome_type = "binary", seed = 123)
#' table(sim_bin$data$y)
#'
#' # Count outcome
#' sim_cnt <- sim_rdstagger(n = 400, nperiods = 6, n_cohorts = 2,
#'                          outcome_type = "count", true_direct = 0.5,
#'                          seed = 999)
#'
#' @importFrom stats rnorm runif rbinom rpois plogis
#' @export
sim_rdstagger <- function(
    n                = 500,
    nperiods         = 8,
    n_cohorts        = 3,
    cutoff           = 0,
    bw               = 1,
    network_density  = 0.1,
    true_direct      = 0.3,
    true_spill       = 0.1,
    outcome_type     = c("continuous", "binary", "count"),
    heterogeneous_te = FALSE,
    seed             = NULL
) {
  outcome_type <- match.arg(outcome_type)

  if (!is.null(seed)) set.seed(seed)
  if (n < 10)            stop("'n' must be at least 10.")
  if (nperiods < 3)      stop("'nperiods' must be at least 3.")
  if (n_cohorts < 1)     stop("'n_cohorts' must be at least 1.")
  if (network_density <= 0 || network_density >= 1)
    stop("'network_density' must be strictly between 0 and 1.")

  # -------------------------------------------------------------------------
  # 1. Running variable and cohort assignment
  # -------------------------------------------------------------------------
  x_i     <- stats::rnorm(n, mean = 0, sd = 1.5)
  eligible <- x_i < cutoff   # below cutoff = eligible

  first_period  <- max(2L, floor(nperiods / 3L))
  cohort_breaks <- seq(first_period, nperiods - 1L,
                       length.out = n_cohorts + 1L)
  cohort_breaks <- floor(cohort_breaks)

  g_i <- rep(Inf, n)
  for (k in seq_len(n_cohorts)) {
    lo <- cutoff - bw * (k / n_cohorts)
    hi <- cutoff - bw * ((k - 1L) / n_cohorts)
    in_cohort    <- eligible & (x_i >= lo) & (x_i < hi)
    g_i[in_cohort] <- cohort_breaks[k]
  }

  # -------------------------------------------------------------------------
  # 2. Network adjacency matrix (Erdos-Renyi)
  # -------------------------------------------------------------------------
  upper      <- stats::runif(n * (n - 1L) / 2L) < network_density
  adj        <- matrix(0L, nrow = n, ncol = n)
  adj[upper.tri(adj)] <- as.integer(upper)
  adj        <- adj + t(adj)

  # -------------------------------------------------------------------------
  # 3. Panel data
  # -------------------------------------------------------------------------
  id_vec     <- rep(seq_len(n), each = nperiods)
  period_vec <- rep(seq_len(nperiods), times = n)

  x_vec       <- x_i[id_vec]
  g_vec       <- g_i[id_vec]
  treated_vec <- as.integer(g_vec <= period_vec & !is.infinite(g_vec))

  # Share of neighbors treated at each t
  deg         <- rowSums(adj)
  deg[deg == 0L] <- 1L  # avoid division by zero for isolates

  spill_vec <- vapply(seq_len(n * nperiods), function(row) {
    i   <- id_vec[row]
    t   <- period_vec[row]
    nei <- which(adj[i, ] == 1L)
    if (length(nei) == 0L) return(0)
    mean(g_i[nei] <= t & !is.infinite(g_i[nei]))
  }, numeric(1L))

  neighbor_treated_vec <- as.integer(spill_vec > 0)

  # -------------------------------------------------------------------------
  # 4. Outcome model
  # -------------------------------------------------------------------------
  alpha_i  <- stats::rnorm(n, 0, 0.5)[id_vec]
  lambda_t <- stats::rnorm(nperiods, 0, 0.3)[period_vec]
  eps      <- stats::rnorm(n * nperiods, 0, 0.5)

  # Cohort-specific direct effect (optional heterogeneity)
  cohort_mult <- if (heterogeneous_te) {
    sapply(g_vec, function(g) {
      if (is.infinite(g)) 1 else 1 + 0.2 * which(cohort_breaks == g)[1L]
    })
  } else {
    rep(1, n * nperiods)
  }

  y_latent <- alpha_i + lambda_t + 0.2 * x_vec + eps +
    true_direct * cohort_mult * treated_vec +
    true_spill  * spill_vec

  y_vec <- switch(outcome_type,
    continuous = y_latent,
    binary     = as.integer(
      stats::plogis(y_latent) > stats::runif(n * nperiods)
    ),
    count      = stats::rpois(
      n * nperiods,
      exp(pmax(pmin(y_latent, 5), -5))
    )
  )

  # -------------------------------------------------------------------------
  # 5. Return
  # -------------------------------------------------------------------------
  list(
    data = data.frame(
      id               = id_vec,
      period           = period_vec,
      y                = y_vec,
      x                = x_vec,
      g                = g_vec,
      treated          = treated_vec,
      neighbor_treated = neighbor_treated_vec,
      spillover_share  = spill_vec
    ),
    network = adj,
    true_params = list(
      direct          = true_direct,
      spill           = true_spill,
      cutoff          = cutoff,
      bw              = bw,
      cohorts         = sort(unique(g_i[!is.infinite(g_i)])),
      n_never_treated = sum(is.infinite(g_i)),
      outcome_type    = outcome_type
    )
  )
}
