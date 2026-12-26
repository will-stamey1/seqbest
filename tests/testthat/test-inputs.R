pilot <- function() {
  set.seed(1)
  draw_arms(c(a = 0, b = 0), 30)
}

test_that("seqbest_start() rejects bad pilot data", {
  expect_error(seqbest_start(), "initial_data is required")
  expect_error(seqbest_start(pilot()[-1, ]), "at least n0 = 30 observations per arm; too few for: a \\(29\\)")
  expect_error(seqbest_start(cbind(pilot(), extra = 1)), "unexpected column\\(s\\): extra")
  expect_error(seqbest_start(pilot()["outcome"]), "must contain 'arm' and 'outcome'")

  d <- pilot()
  d$outcome[3] <- NA
  expect_error(seqbest_start(d), "1 missing or non-finite outcome\\(s\\) \\(rows 3\\)")
  d$outcome <- "x"
  expect_error(seqbest_start(d), "outcome must be numeric")
})

test_that("seqbest_start() rejects bad settings", {
  expect_error(seqbest_start(pilot(), alpha = 0), "alpha must be in")
  expect_error(seqbest_start(pilot(), beta = 1), "beta must be in")
  expect_error(seqbest_start(pilot(), psi1 = 0.2, psi2 = 0.1), "0 <= psi1 < psi2")
  expect_error(seqbest_start(pilot(), n0 = 1), "n0 must be")
})

test_that("seqbest_add() rejects batches the procedure did not ask for", {
  state <- seqbest_start(pilot(), psi2 = 0.5)
  expect_error(seqbest_add(state, data.frame(arm = "z", outcome = 1)), "not in the experiment: z")

  # Arm a has almost no variance, so its pilot is already enough.
  d <- pilot()
  d$outcome[d$arm == "a"] <- rep(c(0, 0.01), 15)
  state <- seqbest_start(d, psi2 = 0.5)
  expect_error(seqbest_add(state, data.frame(arm = "a", outcome = 0)), "already met the phase 1 stopping rule: a")
  expect_identical(next_arms(seqbest_add(state)), "b")
})

test_that("seqbest_run() needs a state and a sampler", {
  expect_error(seqbest_run(list()), "seqbest_state")
  expect_error(seqbest_run(seqbest_start(pilot(), psi2 = 0.5)), "sampler is required")
})
