test_that("sim_rdstagger returns correct structure", {
  sim <- sim_rdstagger(n = 100, nperiods = 4, n_cohorts = 2, seed = 42)

  expect_type(sim, "list")
  expect_named(sim, c("data", "network", "true_params"))

  df <- sim$data
  expect_s3_class(df, "data.frame")
  expect_true(all(c("id", "period", "y", "x", "g",
                    "treated", "neighbor_treated",
                    "spillover_share") %in% names(df)))

  expect_equal(nrow(df), 100 * 4)
  expect_equal(dim(sim$network), c(100, 100))
  expect_true(all(sim$network %in% c(0L, 1L)))
  expect_equal(sim$network, t(sim$network))  # symmetric
})


test_that("sim_rdstagger binary outcome", {
  sim <- sim_rdstagger(n = 200, nperiods = 6, n_cohorts = 2,
                       outcome_type = "binary", seed = 1)
  expect_true(all(sim$data$y %in% c(0L, 1L)))
})


test_that("sim_rdstagger count outcome", {
  sim <- sim_rdstagger(n = 200, nperiods = 6, n_cohorts = 2,
                       outcome_type = "count", seed = 2)
  expect_true(all(sim$data$y >= 0))
  expect_true(is.integer(sim$data$y) || is.numeric(sim$data$y))
})


test_that("sim_rdstagger seed reproducibility", {
  s1 <- sim_rdstagger(n = 50, nperiods = 4, seed = 99)
  s2 <- sim_rdstagger(n = 50, nperiods = 4, seed = 99)
  expect_equal(s1$data$y, s2$data$y)
})


test_that("sim_rdstagger input validation", {
  expect_error(sim_rdstagger(n = 5), "at least 10")
  expect_error(sim_rdstagger(nperiods = 2), "at least 3")
  expect_error(sim_rdstagger(network_density = 1.5),
               "strictly between 0 and 1")
})
