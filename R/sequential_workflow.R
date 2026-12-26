# The four decision rules of the paper's Algorithm 1. They read h1, h2, d1,
# d2, psi2, mu0, n0 and m0 from state$params, which seqbest_start() sets,
# and the observations from state$data.

#' Phase-I stopping rule for one arm (Sec. 3.3.1)
#'
#' @param state Current seqbest_state object.
#' @param arm Arm name.
#' @return TRUE once N_i >= (d1^2 h1^2 / psi2^2) (s_i^2 + 1 / N_i).
#' @noRd
phase1_arm_done <- function(state, arm) {
  x <- arm_outcomes(state, arm, "phase1")
  p <- state$params
  N <- length(x)
  if (N < 2L) {
    return(FALSE)
  }
  N >= (p$d1^2 * p$h1^2 / p$psi2^2) * (stats::var(x) + 1 / N)
}

#' Phase-I gate on the selected arm (Sec. 3.3.1.3)
#'
#' @param state Current seqbest_state object.
#' @param xbar Named phase-I weighted means of all arms.
#' @param best_arm Arm with the largest phase-I weighted mean.
#' @return A list: statistic (its weighted mean), threshold (mu0 + psi2 / d1),
#'   and passed (TRUE means go on to phase 2).
#' @noRd
phase1_gate <- function(state, xbar, best_arm) {
  p <- state$params
  statistic <- xbar[[best_arm]]
  threshold <- p$mu0 + p$psi2 / p$d1
  list(statistic = statistic, threshold = threshold, passed = statistic >= threshold)
}

#' Phase-II stopping rule (Sec. 3.3.2), including the m0 pilot
#'
#' @param state Current seqbest_state object (in phase 2).
#' @return TRUE once M >= m0 and M >= (d2^2 h2^2 / psi2^2) (s^2 + 1 / M).
#' @noRd
phase2_done <- function(state) {
  y <- arm_outcomes(state, state$selected, "phase2")
  p <- state$params
  M <- length(y)
  if (M < p$m0 || M < 2L) {
    return(FALSE)
  }
  M >= (p$d2^2 * p$h2^2 / p$psi2^2) * (stats::var(y) + 1 / M)
}

#' Final test against the standard (Sec. 3.3.2.3)
#'
#' @param state Current seqbest_state object (in phase 2).
#' @param xbar Named phase-I weighted means of all arms.
#' @return A list: ybar (phase-II weighted mean), statistic
#'   ((Xbar_(K) + Ybar_M) / 2), threshold (mu0 + psi2 / d2), and passed
#'   (TRUE means reject H0).
#' @noRd
phase2_test <- function(state, xbar) {
  p <- state$params
  ybar <- phase2_weighted_mean(state)
  statistic <- (xbar[[state$selected]] + ybar) / 2
  threshold <- p$mu0 + p$psi2 / p$d2
  list(ybar = ybar, statistic = statistic, threshold = threshold, passed = statistic >= threshold)
}

#' Stop early if the design parameters were never fit
#' @noRd
check_design <- function(state) {
  hd <- unlist(state$params[c("h1", "h2", "d1", "d2")])
  if (any(!is.finite(hd))) {
    stop("h1, h2, d1 and d2 are missing; create the state with seqbest_start(initial_data = ...)")
  }
}

#' Phase-I weighted mean for one arm (Eq. 4-5 of the paper)
#'
#' Weights the pilot mean by c1 and the post-pilot mean by (1 - c1), with c1
#' chosen so the weighted mean has variance psi2^2 / (d1^2 h1^2). This
#' constant variance is what Lemma 1 and Theorem 1 rely on. Uses the arm's
#' phase-I observations only.
#'
#' @param state Current seqbest_state object.
#' @param arm Arm name.
#' @return The weighted mean (the plain mean if the arm stopped at its pilot).
#' @noRd
phase1_weighted_mean <- function(state, arm) {
  x <- arm_outcomes(state, arm, "phase1")
  N <- length(x)
  n0 <- state$params$n0

  if (N <= n0) {
    return(mean(x))
  }

  h1 <- state$params$h1
  d1 <- state$params$d1
  psi2 <- state$params$psi2
  s2 <- stats::var(x)

  # Eq. 5: c1 = (n0/N) * (1 + sqrt(1 - (N/n0) * (1 - (N - n0) psi2^2 / (s2 d1^2 h1^2))))
  inner <- 1 - (N / n0) * (1 - (N - n0) * psi2^2 / (s2 * d1^2 * h1^2))
  c1 <- (n0 / N) * (1 + sqrt(max(inner, 0)))

  c1 * mean(x[seq_len(n0)]) + (1 - c1) * mean(x[-seq_len(n0)])
}

#' Phase-II weighted mean for the selected arm (Eq. 7-8 of the paper)
#'
#' Same construction as phase1_weighted_mean(), applied to the phase-II
#' observations only: weight c2 on the phase-II pilot mean and (1 - c2) on
#' the rest, so the mean has variance psi2^2 / (d2^2 h2^2).
#'
#' @param state Current seqbest_state object (in phase 2).
#' @return The weighted phase-II mean.
#' @noRd
phase2_weighted_mean <- function(state) {
  y <- arm_outcomes(state, state$selected, "phase2")
  M <- length(y)
  m0 <- state$params$m0

  if (M <= m0) {
    return(mean(y))
  }

  h2 <- state$params$h2
  d2 <- state$params$d2
  psi2 <- state$params$psi2
  s2 <- stats::var(y)

  # Eq. 8: c2 = (m0/M) * (1 + sqrt(1 - (M/m0) * (1 - (M - m0) psi2^2 / (s2 d2^2 h2^2))))
  inner <- 1 - (M / m0) * (1 - (M - m0) * psi2^2 / (s2 * d2^2 * h2^2))
  c2 <- (m0 / M) * (1 + sqrt(max(inner, 0)))

  c2 * mean(y[seq_len(m0)]) + (1 - c2) * mean(y[-seq_len(m0)])
}

#' Run the whole two-phase procedure automatically
#'
#' Repeatedly asks `sampler` for new observations and passes them to
#' seqbest_add() until a decision is reached. All stopping rules and tests
#' live in seqbest_add(); this function is only the loop. The rules are
#' checked on the pilot data first, so phase 1 can end at n0 (Sec. 3.3.1.1).
#'
#' @param state A seqbest_state object from seqbest_start().
#' @param sampler Required. The source of new draws from the data-generating
#'   process: a function(state, arms, round) returning a data frame (or list)
#'   with columns arm and outcome for the requested arms. `arms` is
#'   next_arms(state): the arms still sampling in phase 1, the selected arm
#'   in phase 2 (`state$phase` is "phase2" then, if batch sizes should differ).
#' @param max_rounds Safety cap on the number of batches.
#' @return The final seqbest_state object, with `$decision` filled in.
#' @examples
#' # Simulated outcomes: arm C is truly the best
#' set.seed(1)
#' means <- c(A = 0, B = 0.1, C = 0.6)
#' draw <- function(arms, n) {
#'   data.frame(
#'     arm = rep(arms, each = n),
#'     outcome = rnorm(n * length(arms), mean = rep(means[arms], each = n), sd = 2)
#'   )
#' }
#'
#' state <- seqbest_start(draw(names(means), 30), psi1 = 0, psi2 = 0.5, mu0 = 0)
#'
#' # Sample 5 at a time from each active arm until there is a decision
#' result <- seqbest_run(state, function(state, arms, round) draw(arms, 5))
#' result
#' result$decision$recommendation
#' @export
seqbest_run <- function(state, sampler, max_rounds = 2000L) {
  if (!inherits(state, "seqbest_state")) {
    stop("state must inherit from 'seqbest_state'")
  }
  if (missing(sampler)) {
    stop("sampler is required: it supplies the new observations")
  }

  # Check the stopping rules on the data already in hand before sampling.
  state <- seqbest_add(state)
  round <- 0L

  while (length(next_arms(state))) {
    round <- round + 1L
    if (round > max_rounds) {
      stop(sprintf("no decision after max_rounds = %d batches", as.integer(max_rounds)))
    }
    state <- seqbest_add(state, sampler(state, next_arms(state), round))
  }

  state
}

#' Add a batch of observations and apply the stopping rules
#'
#' Adds the batch to the state, applies the stopping rules and tests of the
#' current phase, and moves the procedure on when a phase ends. Call it with
#' no batch right after seqbest_start() to see whether the pilot is already
#' enough. Then sample next_arms(state) and pass the new data in, until
#' next_arms(state) is empty and state$decision is filled in.
#'
#' @param state A seqbest_state object.
#' @param new_batch A data frame/list with columns arm and outcome (and
#'   optionally batch_id; any other column is an error). Every outcome must
#'   be a finite number, and every arm must be one of next_arms(state): in
#'   phase 1 an arm that has met its stopping rule takes no more data, and
#'   in phase 2 only the selected arm does. Leave it out (NULL) to check the
#'   rules on the data already in the state.
#' @return The updated seqbest_state object. See next_arms(), state$decision
#'   and state$message, or print(state).
#' @examples
#' set.seed(1)
#' pilot <- data.frame(
#'   arm = rep(c("A", "B", "C"), each = 30),
#'   outcome = rnorm(90, mean = rep(c(0, 0.1, 0.6), each = 30), sd = 2)
#' )
#' state <- seqbest_start(pilot, psi1 = 0, psi2 = 0.5, mu0 = 0)
#'
#' # Check whether the pilot is already enough
#' state <- seqbest_add(state)
#' next_arms(state)
#'
#' # Add 5 new observations from each arm that still needs them
#' arms <- next_arms(state)
#' new_batch <- data.frame(
#'   arm = rep(arms, each = 5),
#'   outcome = rnorm(5 * length(arms), mean = 0.3, sd = 2)
#' )
#' state <- seqbest_add(state, new_batch)
#' state$message
#' @export
seqbest_add <- function(state, new_batch = NULL) {
  if (!inherits(state, "seqbest_state")) {
    stop("state must inherit from 'seqbest_state'")
  }
  check_design(state)

  if (identical(state$phase, "done")) {
    if (!is.null(new_batch)) {
      stop("the experiment is finished, so it takes no more data; see state$decision")
    }
    return(state)
  }

  if (!is.null(new_batch)) {
    new_batch <- check_batch(new_batch, known_arms = names(state$stopped))

    if (identical(state$phase, "phase1")) {
      # An arm takes no more data once its stopping rule is met. Check the
      # rule on the data in hand as well as the flags, so this also works
      # when the pilot was never checked with seqbest_add(state).
      done <- vapply(names(state$stopped), function(arm) {
        isTRUE(state$stopped[[arm]]) || isTRUE(phase1_arm_done(state, arm))
      }, logical(1))
      sent_done <- intersect(unique(new_batch$arm), names(done)[done])
      if (length(sent_done)) {
        stop(sprintf(
          "new_batch has data for arm(s) that already met the phase 1 stopping rule: %s. Arms still sampling: %s",
          paste(sent_done, collapse = ", "),
          paste(names(done)[!done], collapse = ", ")
        ))
      }
    } else if (!all(new_batch$arm == state$selected)) {
      stop(sprintf("In phase 2, new_batch must contain only the selected arm '%s'", state$selected))
    }

    state <- add_rows(state, new_batch)
  }

  if (identical(state$phase, "phase1")) advance_phase1(state) else advance_phase2(state)
}

#' Apply the phase-I rules, and end phase I when every arm has stopped
#' @noRd
advance_phase1 <- function(state) {
  arms <- names(state$stopped)
  for (arm in arms[!state$stopped]) {
    state$stopped[[arm]] <- isTRUE(phase1_arm_done(state, arm))
  }

  if (!all(state$stopped)) {
    state$next_arms <- arms[!state$stopped]
    state$message <- sprintf("Phase 1: sample arm(s) %s.", paste(state$next_arms, collapse = ", "))
    return(state)
  }

  xbar <- vapply(arms, function(arm) phase1_weighted_mean(state, arm), numeric(1))
  best_arm <- arms[which.max(xbar)]
  gate <- phase1_gate(state, xbar, best_arm)
  state$selected <- best_arm

  if (!gate$passed) {
    state$phase <- "done"
    state$next_arms <- character(0)
    state$decision <- list(
      recommendation = "accept_null",
      reason = "phase1_gate_failed",
      selected_arm = best_arm,
      xbar = xbar,
      statistic = gate$statistic,
      threshold = gate$threshold
    )
    state$message <- sprintf(
      "Done after phase 1: accept H0. Best arm %s has weighted mean %.4g < mu0 + psi2/d1 = %.4g.",
      best_arm, gate$statistic, gate$threshold
    )
    return(state)
  }

  state$phase <- "phase2"
  state$next_arms <- best_arm
  state$message <- sprintf(
    "Phase 1 ended: arm %s selected (weighted mean %.4g >= %.4g). Phase 2: sample at least %d from arm %s.",
    best_arm, gate$statistic, gate$threshold, state$params$m0, best_arm
  )
  state
}

#' Apply the phase-II rule, and run the final test when it is met
#' @noRd
advance_phase2 <- function(state) {
  best_arm <- state$selected

  if (!isTRUE(phase2_done(state))) {
    n_left_pilot <- state$params$m0 - length(arm_outcomes(state, best_arm, "phase2"))
    state$next_arms <- best_arm
    state$message <- if (n_left_pilot > 0) {
      sprintf("Phase 2 pilot: sample at least %d more from arm %s.", as.integer(n_left_pilot), best_arm)
    } else {
      sprintf("Phase 2: sample arm %s.", best_arm)
    }
    return(state)
  }

  arms <- names(state$stopped)
  xbar <- vapply(arms, function(arm) phase1_weighted_mean(state, arm), numeric(1))
  test <- phase2_test(state, xbar)

  state$phase <- "done"
  state$next_arms <- character(0)
  state$decision <- list(
    recommendation = if (test$passed) "reject_null" else "accept_null",
    reason = if (test$passed) "phase2_test_passed" else "phase2_test_failed",
    selected_arm = best_arm,
    xbar = xbar,
    ybar = test$ybar,
    statistic = test$statistic,
    threshold = test$threshold
  )
  state$message <- sprintf(
    "Done: %s for arm %s. (Xbar %.4g + Ybar %.4g) / 2 = %.4g %s mu0 + psi2/d2 = %.4g.",
    if (test$passed) "reject H0" else "accept H0", best_arm,
    xbar[[best_arm]], test$ybar, test$statistic,
    if (test$passed) ">=" else "<", test$threshold
  )
  state
}
