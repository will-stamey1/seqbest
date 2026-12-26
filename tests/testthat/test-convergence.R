good <- list(h1 = 1, h2 = 1, d1 = 2, d2 = 2, alphaback = 0.05, betaback = 0.2, error = 0, error_message = "")

test_that("check_fit() warns when a target is missed or the solver fails", {
  expect_silent(ok <- check_fit(good, 0.05, 0.2))
  expect_true(ok)
  expect_silent(check_fit(modifyList(good, list(betaback = 0.2009)), 0.05, 0.2))

  expect_warning(
    ok <- check_fit(modifyList(good, list(betaback = 0.59)), 0.05, 0.2),
    "has power 0.41, but the target is 0.8"
  )
  expect_false(ok)
  expect_warning(
    check_fit(modifyList(good, list(alphaback = 0.08)), 0.05, 0.2),
    "has type I error 0.08, but the target is 0.05"
  )
  expect_warning(
    check_fit(modifyList(good, list(error = 1, error_message = "roundoff")), 0.05, 0.2),
    "solver reported a failure: roundoff"
  )
  expect_warning(ok <- check_fit(modifyList(good, list(alphaback = NaN)), 0.05, 0.2), "type I error NaN")
  expect_false(ok)
})

test_that("seqbest_start() passes the warning on and still returns a state", {
  set.seed(1)
  pilot <- draw_arms(c(a = 0, b = 0), 30)
  local_mocked_bindings(fit_h_d = function(...) modifyList(good, list(betaback = 0.59)))
  expect_warning(state <- seqbest_start(pilot, psi2 = 0.5), "has power 0.41")
  expect_false(state$fit$converged)
  expect_output(print(state), "did not converge")
})
