test_that("a clearly better arm is selected and H0 is rejected", {
  state <- run_trial(1, c(a = 0, b = 2, c = 0))
  expect_identical(state$phase, "done")
  expect_identical(state$selected, "b")
  expect_identical(state$decision$recommendation, "reject_null")
  expect_identical(next_arms(state), character(0))
})

test_that("phase 1 ends the experiment when every arm is clearly worse", {
  state <- run_trial(2, c(a = -2, b = -2))
  expect_identical(state$decision$recommendation, "accept_null")
  expect_identical(state$decision$reason, "phase1_gate_failed")
  expect_false("phase2" %in% state$data$phase)
})

test_that("each arm stops at the first n that meets its stopping rule", {
  state <- run_trial(3, c(a = 0, b = 2))
  p <- state$params
  met <- function(x, c2) length(x) >= c2 / p$psi2^2 * (var(x) + 1 / length(x))

  for (arm in c("a", "b")) {
    x <- arm_outcomes(state, arm, "phase1")
    expect_gt(length(x), p$n0)
    expect_true(met(x, (p$d1 * p$h1)^2))
    expect_false(met(head(x, -1), (p$d1 * p$h1)^2))
  }
  y <- arm_outcomes(state, state$selected, "phase2")
  expect_gt(length(y), p$m0)
  expect_true(met(y, (p$d2 * p$h2)^2))
  expect_false(met(head(y, -1), (p$d2 * p$h2)^2))
})

test_that("the weights give the means the variance the theory needs", {
  state <- run_trial(3, c(a = 0, b = 2))
  p <- state$params

  # Recover the pilot weight c from the weighted mean, then check
  # s^2 * sum(a_j^2) = psi2^2 / (d h)^2 (part ii of the Lemma 1 proof).
  weighted_var <- function(x, wmean, pilot) {
    first <- seq_len(pilot)
    m1 <- mean(x[first])
    m2 <- mean(x[-first])
    w <- (wmean - m2) / (m1 - m2)
    var(x) * (w^2 / pilot + (1 - w)^2 / (length(x) - pilot))
  }
  x <- arm_outcomes(state, "a", "phase1")
  y <- arm_outcomes(state, state$selected, "phase2")
  expect_equal(weighted_var(x, phase1_weighted_mean(state, "a"), p$n0), p$psi2^2 / (p$d1 * p$h1)^2)
  expect_equal(weighted_var(y, phase2_weighted_mean(state), p$m0), p$psi2^2 / (p$d2 * p$h2)^2)
})

test_that("the final test compares the mean of both phases with mu0 + psi2 / d2", {
  state <- run_trial(3, c(a = 0, b = 2))
  threshold <- state$params$psi2 / state$params$d2
  ybar <- phase2_weighted_mean(state)
  expect_equal(state$decision$threshold, threshold)
  expect_equal(state$decision$statistic, (state$decision$xbar[["b"]] + ybar) / 2)

  # Just above and just below the threshold give opposite decisions.
  expect_true(phase2_test(state, c(b = 2 * threshold - ybar + 1e-6))$passed)
  expect_false(phase2_test(state, c(b = 2 * threshold - ybar - 1e-6))$passed)
})

test_that("a batch-by-batch run gives the same result as seqbest_run()", {
  mu <- c(a = 0, b = 2)
  auto <- run_trial(4, mu)

  set.seed(4)
  state <- seqbest_add(seqbest_start(draw_arms(mu, 30), psi2 = 0.5))
  while (length(next_arms(state))) {
    state <- seqbest_add(state, draw_arms(mu[next_arms(state)], 1))
  }
  expect_equal(state$decision, auto$decision)
  expect_error(seqbest_add(state, data.frame(arm = "b", outcome = 1)), "finished")
})

test_that("phase 2 takes data for the selected arm only", {
  set.seed(5)
  mu <- c(a = 0, b = 2)
  state <- seqbest_add(seqbest_start(draw_arms(mu, 30), psi2 = 0.5))
  while (state$phase == "phase1") {
    state <- seqbest_add(state, draw_arms(mu[next_arms(state)], 1))
  }
  expect_identical(next_arms(state), "b")
  expect_error(seqbest_add(state, data.frame(arm = "a", outcome = 0)), "only the selected arm 'b'")
})

test_that("print() and summary() work in every phase", {
  set.seed(6)
  start <- seqbest_start(draw_arms(c(a = 0, b = 2), 30), psi2 = 0.5)
  done <- run_trial(6, c(a = 0, b = 2))

  expect_output(print(start), "phase 1, 0 of 2 arms stopped")
  expect_output(print(done), "reject H0 for arm b")

  s <- summary(done)
  expect_identical(s$arm, c("a", "b"))
  expect_identical(s$status, c("stopped", "selected"))
  expect_identical(sum(s$n1) + sum(s$n2), nrow(done$data))
})
