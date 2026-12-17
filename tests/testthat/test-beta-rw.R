test_that("the random walk on log transmission is off by default", {
  m <- small_model()
  expect_equal(m$pars$beta_rw_sd, 0)
  res <- run_model(m, "stochastic", t_max = 30, n_sim = 3, dt = 0.25, seed = 1)
  expect_true(all(res$states$log_beta_rw == 0))
  expect_true(all(run_model(m, t_max = 30)$states$log_beta_rw == 0))
})

test_that("the random walk starts at beta_rw_start, is shared by all groups and has the right spread", {
  m <- small_model(beta_rw_sd = 0.05, beta_rw_start = 10)
  res <- run_model(m, "stochastic", t_max = 50, n_sim = 2000, dt = 0.25, seed = 1,
                   vars = "log_beta_rw")
  w <- res$states$log_beta_rw
  expect_true(all(w[, , , , as.character(0:10)] == 0))
  # the same value in every group
  expect_equal(w[1, 1, 1, , ], w[2, 2, 1, , ])
  # sd after 40 days: 0.05 * sqrt(40)
  expect_equal(sd(w[1, 1, 1, , "50"]), 0.05 * sqrt(40), tolerance = 0.05)
  expect_equal(mean(w[1, 1, 1, , "50"]), 0, tolerance = 0.02)
})

test_that("the random walk changes transmission; the ODE ignores it", {
  m0 <- small_model()
  m1 <- small_model(beta_rw_sd = 0.1)
  final <- function(m) {
    r <- run_model(m, "stochastic", t_max = 150, n_sim = 200, dt = 0.25, seed = 2,
                   vars = "cum_infections")
    d <- get_output(r, "cum_infections")[time == 150, .(v = sum(value)), by = sim]
    d$v
  }
  expect_gt(sd(final(m1)), 2 * sd(final(m0)))
  expect_equal(run_model(m1, t_max = 100)$states$cum_infections,
               run_model(m0, t_max = 100)$states$cum_infections)
})
