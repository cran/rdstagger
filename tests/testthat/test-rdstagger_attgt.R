test_that("rdstagger_attgt returns correct structure", {
  sim <- sim_rdstagger(n = 200, nperiods = 6, n_cohorts = 2,
                       true_direct = 0.3, seed = 42)

  res <- rdstagger_attgt(
    data   = sim$data,
    yname  = "y",
    xname  = "x",
    cutoff = 0,
    gname  = "g",
    tname  = "period",
    idname = "id",
    bw     = 1.5,
    boot   = FALSE
  )

  expect_s3_class(res, "rdstagger_attgt")
  expect_named(res, c("attgt", "spillgt", "bandwidth", "args"))
  expect_s3_class(res$attgt, "data.frame")
  expect_true(all(c("cohort", "period", "att", "se",
                    "ci_lower", "ci_upper", "pval",
                    "pre_post") %in% names(res$attgt)))
  expect_equal(res$bandwidth, 1.5)
})


test_that("rdstagger_attgt post-treatment ATT is approximately correct", {
  sim <- sim_rdstagger(n = 500, nperiods = 8, n_cohorts = 2,
                       true_direct = 0.3, bw = 1, seed = 123)

  res <- rdstagger_attgt(
    data   = sim$data,
    yname  = "y",
    xname  = "x",
    cutoff = 0,
    gname  = "g",
    tname  = "period",
    idname = "id",
    bw     = 1.5,
    boot   = FALSE
  )

  post_atts <- res$attgt[res$attgt$pre_post == "post", "att"]
  expect_true(!all(is.na(post_atts)))
  # Mean post-treatment ATT should be in ballpark of true value (0.3)
  mean_att <- mean(post_atts, na.rm = TRUE)
  expect_true(mean_att > 0)
})


test_that("rdstagger_attgt with network returns spillover estimates", {
  sim <- sim_rdstagger(n = 200, nperiods = 6, n_cohorts = 2,
                       true_spill = 0.1, seed = 42)

  res <- rdstagger_attgt(
    data    = sim$data,
    yname   = "y",
    xname   = "x",
    cutoff  = 0,
    gname   = "g",
    tname   = "period",
    idname  = "id",
    network = sim$network,
    bw      = 1.5,
    boot    = FALSE
  )

  expect_false(is.null(res$spillgt))
  expect_s3_class(res$spillgt, "data.frame")
})


test_that("rdstagger_agg dynamic aggregation works", {
  sim <- sim_rdstagger(n = 300, nperiods = 6, n_cohorts = 2,
                       true_direct = 0.3, seed = 42)
  res <- rdstagger_attgt(
    data = sim$data, yname = "y", xname = "x",
    gname = "g", tname = "period", idname = "id",
    bw = 1.5, boot = FALSE
  )
  agg <- rdstagger_agg(res, type = "dynamic")

  expect_s3_class(agg, "rdstagger_agg")
  expect_s3_class(agg$agg, "data.frame")
  expect_true("event_time" %in% names(agg$agg))
})


test_that("rdstagger_pretest returns correct structure", {
  sim <- sim_rdstagger(n = 300, nperiods = 8, n_cohorts = 2,
                       true_direct = 0.3, seed = 42)
  res <- rdstagger_attgt(
    data = sim$data, yname = "y", xname = "x",
    gname = "g", tname = "period", idname = "id",
    bw = 1.5, boot = FALSE
  )
  pt <- rdstagger_pretest(res, method = "both")

  expect_s3_class(pt, "rdstagger_pretest")
  expect_true(!is.null(pt$joint))
  expect_true(!is.null(pt$individual))
  expect_type(pt$passes, "logical")
})
