test_that("simulate_error_rates() is reproducible and reports both scenarios", {
  sim <- function() {
    simulate_error_rates(
      n_sim = 3, null_means = c(a = -2, b = -2), alt_means = c(a = 0, b = 2),
      psi2 = 0.5, seed = 1
    )
  }
  res <- sim()
  expect_identical(res$null$n_failed, 0L)
  expect_identical(res$alternative$n_failed, 0L)
  expect_equal(res$estimates$type1_hat, 0)
  expect_equal(res$estimates$power_hat, 1)
  expect_identical(sim(), res)
})
