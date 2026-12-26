test_that("the code in Appendix D.2 of the paper runs and gives its design", {
  set.seed(1)
  mu <- c(A = 0, B = 0.5)
  initial_data <- draw_arms(mu, 30)
  expect_warning(
    state <- initialize_experiment(
      initial_data = initial_data, alpha = 0.05, beta = 0.2, psi1 = 0.25, psi2 = 0.5, mu0 = 0
    ),
    "seqbest_start"
  )
  paper <- c(h1 = 0.679814, h2 = 1.21582, d1 = 3.937859, d2 = 1.882612)
  expect_equal(unlist(state$params[names(paper)]), paper, tolerance = 0.02)

  new_batch <- data.frame(arm = c("A", "B"), outcome = c(-1.97, 2.90))
  expect_warning(out <- update_and_check(state = state, new_batch = new_batch), "seqbest_add")
  expect_identical(out$state, seqbest_add(state, new_batch))
  expect_identical(out$active_arms, c("A", "B"))
  expect_true(out$continue_sampling)

  state <- out$state
  suppressWarnings(
    while (out$continue_sampling) {
      out <- update_and_check(state = state, new_batch = draw_arms(mu[out$active_arms], 1))
      state <- out$state
    }
  )
  expect_identical(state$phase, "done")
  expect_identical(out$active_arms, character(0))
})
