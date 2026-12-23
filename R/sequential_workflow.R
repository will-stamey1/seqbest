# The four decision rules of the paper's Algorithm 1. They read h1, h2, d1,
# d2, psi2, mu0, n0 and m0 from state$params, which seqbest_start() sets.

#' Phase-I stopping rule for one arm (Sec. 3.3.1)
#'
#' @param state Current seqbest_state object.
#' @param arm Arm name.
#' @return TRUE once N_i >= (d1^2 h1^2 / psi2^2) (s_i^2 + 1 / N_i).
#' @keywords internal
phase1_arm_done <- function(state, arm) {
  a <- state$arms[[arm]]
  p <- state$params
  if (is.na(a$var)) {
    return(FALSE)
  }
  a$n >= (p$d1^2 * p$h1^2 / p$psi2^2) * (a$var + 1 / a$n)
}

#' Phase-I gate on the selected arm (Sec. 3.3.1.3)
#'
#' @param state Current seqbest_state object.
#' @param best_arm Arm with the largest phase-I weighted mean.
#' @return TRUE (go on to phase 2) if its weighted mean >= mu0 + psi2 / d1.
#' @keywords internal
phase1_gate_passed <- function(state, best_arm) {
  p <- state$params
  phase1_weighted_mean(state, best_arm) >= p$mu0 + p$psi2 / p$d1
}

#' Phase-II stopping rule (Sec. 3.3.2), including the m0 pilot
#'
#' @param state Current seqbest_state object (in phase 2).
#' @return TRUE once M >= m0 and M >= (d2^2 h2^2 / psi2^2) (s^2 + 1 / M).
#' @keywords internal
phase2_done <- function(state) {
  s <- state$stopping$phase2$stats
  p <- state$params
  if (s$n < p$m0 || is.na(s$var)) {
    return(FALSE)
  }
  s$n >= (p$d2^2 * p$h2^2 / p$psi2^2) * (s$var + 1 / s$n)
}

#' Final test against the standard (Sec. 3.3.2.3)
#'
#' Uses the selected arm's phase-I weighted mean, frozen at the end of phase I
#' (the arm's outcome vector keeps growing in phase 2, so it isn't recomputed).
#'
#' @param state Current seqbest_state object (in phase 2).
#' @param best_arm Arm sampled in phase 2.
#' @return TRUE (reject H0) if (Xbar_(K) + Ybar_M) / 2 >= mu0 + psi2 / d2.
#' @keywords internal
phase2_reject_null <- function(state, best_arm) {
  p <- state$params
  xbar <- state$stopping$phase1$weighted_means[[best_arm]]
  ybar <- phase2_weighted_mean(state)
  (xbar + ybar) / 2 >= p$mu0 + p$psi2 / p$d2
}

#' Stop early if the design parameters were never fit
#' @keywords internal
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
#' constant variance is what Lemma 1 and Theorem 1 rely on.
#'
#' @param state Current seqbest_state object.
#' @param arm Arm name.
#' @return The weighted mean (the plain mean if the arm stopped at its pilot).
phase1_weighted_mean <- function(state, arm) {
  arm_state <- state$arms[[arm]]
  x <- arm_state$outcomes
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
phase2_weighted_mean <- function(state) {
  y <- state$stopping$phase2$history$outcome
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

#' Compute sample summary statistics
#'
#' @param x Numeric vector of outcomes.
#' @return A list with n, sum, sum_sq, mean, and var.
compute_sample_stats <- function(x) {
  x <- as.numeric(x)
  n <- length(x)

  if (n == 0) {
    return(list(n = 0L, sum = 0, sum_sq = 0, mean = NA_real_, var = NA_real_))
  }

  # Keep sufficient statistics explicit so downstream rules avoid recomputation.
  s <- sum(x)
  ss <- sum(x^2)
  m <- s / n
  v <- if (n > 1L) {
    (ss - (s^2 / n)) / (n - 1L)
  } else {
    NA_real_
  }

  list(n = as.integer(n), sum = s, sum_sq = ss, mean = m, var = v)
}

#' Run the whole two-phase procedure automatically
#'
#' Repeatedly asks `sampler` for new observations and passes them to
#' update_and_check() until a decision is reached. All stopping rules and
#' tests live in update_and_check(); this function is only the loop. The rules
#' are checked on the pilot data first, so phase 1 can end at n0 (Sec. 3.3.1.1).
#'
#' @param state A seqbest_state object from seqbest_start().
#' @param sampler Required. The source of new draws from the data-generating
#'   process: a function(state, arms, round) returning a data frame (or list)
#'   with columns arm and outcome for the requested arms. In phase 1, `arms`
#'   are the arms still sampling; in phase 2 it is the selected arm only
#'   (`state$stopping$phase` is "phase2" then, if batch sizes should differ).
#' @param max_rounds Safety cap on the number of batches.
#' @return The final seqbest_state object, with `$decision` filled in.
seqbest_run <- function(state, sampler, max_rounds = 2000L) {
  if (!inherits(state, "seqbest_state")) {
    stop("state must inherit from 'seqbest_state'")
  }
  if (missing(sampler)) {
    stop("sampler is required: it supplies the new observations")
  }

  # Check the stopping rules on the data already in hand before sampling.
  out <- update_and_check(state)
  round <- 0L

  while (isTRUE(out$continue_sampling)) {
    round <- round + 1L
    if (round > max_rounds) {
      stop(sprintf("no decision after max_rounds = %d batches", as.integer(max_rounds)))
    }
    batch <- sampler(out$state, out$active_arms, round)
    out <- update_and_check(out$state, batch)
  }

  out$state
}

#' Process one user-supplied batch in the two-phase workflow
#'
#' This function is intended for manual operation: user provides one new batch,
#' then receives an updated state plus guidance on whether sampling should
#' continue, which arms remain active, and whether a phase-end test occurred.
#'
#' @param state A seqbest_state object.
#' @param new_batch A data frame/list with at least arm and outcome columns.
#'   Leave it out (NULL) to check the rules on the data already in the state,
#'   e.g. right after seqbest_start() to see whether the pilot is enough.
#' @return A list with updated state, continue_sampling flag, active arms,
#'   phase label, and human-readable messages.
update_and_check <- function(state, new_batch = NULL) {
  if (!inherits(state, "seqbest_state")) {
    stop("state must inherit from 'seqbest_state'")
  }
  check_design(state)

  if (!is.null(new_batch)) {
    if (is.list(new_batch) && !is.data.frame(new_batch)) {
      new_batch <- data.frame(
        batch_id = new_batch$batch_id %||% 1,
        arm = new_batch$arm,
        outcome = new_batch$outcome,
        stringsAsFactors = FALSE
      )
    }

    if (!is.data.frame(new_batch) || !all(c("arm", "outcome") %in% names(new_batch))) {
      stop("new_batch must be a data frame (or list) containing 'arm' and 'outcome'")
    }

    if (nrow(new_batch) == 0L) {
      stop("new_batch must contain at least one row")
    }
  }

  if (!length(state$arms)) {
    stop("state$arms is empty; initialize with initial_data before manual updates")
  }

  if (is.null(state$stopping$phase)) {
    state$stopping <- list(
      status = "running",
      reached = FALSE,
      phase = "phase1",
      phase1 = list(),
      phase2 = list()
    )
  }

  if (identical(state$stopping$status, "completed")) {
    return(list(
      state = state,
      continue_sampling = FALSE,
      active_arms = character(0),
      phase = state$stopping$phase,
      rule_events = character(0),
      phase_result = "workflow_already_completed",
      messages = c("Workflow already completed; no further sampling required.")
    ))
  }

  phase <- state$stopping$phase %||% "phase1"
  messages <- character(0)
  rule_events <- character(0)
  phase_result <- NA_character_

  # Update global state history/arm summaries with the user-supplied batch.
  if (!is.null(new_batch)) {
    state <- update_state(state, new_batch)
  }

  if (identical(phase, "phase1")) {
    arm_names <- names(state$arms)
    arm_stopped <- state$stopping$phase1$arm_stopped

    if (is.null(arm_stopped)) {
      arm_stopped <- stats::setNames(rep(FALSE, length(arm_names)), arm_names)
      state$stopping$phase1$rounds <- 0L
    } else {
      if (is.list(arm_stopped)) {
        arm_stopped <- unlist(arm_stopped, use.names = TRUE)
      }
      arm_stopped <- as.logical(arm_stopped)
      if (any(is.na(arm_stopped))) {
        stop("state$stopping$phase1$arm_stopped must be coercible to logical")
      }

      # Include newly observed arms while preserving previous stop flags.
      missing_arms <- setdiff(arm_names, names(arm_stopped))
      if (length(missing_arms)) {
        arm_stopped <- c(arm_stopped, stats::setNames(rep(FALSE, length(missing_arms)), missing_arms))
      }
      arm_stopped <- arm_stopped[arm_names]
    }

    phase1_round <- as.integer(state$stopping$phase1$rounds %||% 0L) + 1L
    active_arms <- names(arm_stopped)[!arm_stopped]

    for (arm in active_arms) {
      stop_now <- phase1_arm_done(state, arm)
      if (isTRUE(stop_now) && !isTRUE(arm_stopped[arm])) {
        rule_events <- c(rule_events, sprintf("phase1_stop_met:%s", arm))
      }
      arm_stopped[arm] <- isTRUE(stop_now)
    }

    state$stopping$phase1$rounds <- phase1_round
    state$stopping$phase1$arm_stopped <- arm_stopped

    active_arms <- names(arm_stopped)[!arm_stopped]
    if (length(active_arms)) {
      messages <- c(messages, sprintf("Continue phase 1: sample active arms {%s}.", paste(active_arms, collapse = ", ")))
      return(list(
        state = state,
        continue_sampling = TRUE,
        active_arms = active_arms,
        phase = "phase1",
        rule_events = rule_events,
        phase_result = NA_character_,
        messages = messages
      ))
    }

    means <- vapply(arm_names, function(arm) phase1_weighted_mean(state, arm), numeric(1))
    if (all(is.na(means))) {
      stop("cannot select best arm because all sample means are NA")
    }

    best_arm <- arm_names[which.max(means)]
    phase1_pass <- phase1_gate_passed(state, best_arm)

    state$stopping$phase1$best_arm <- best_arm
    state$stopping$phase1$weighted_means <- means
    state$stopping$phase1$test_passed <- isTRUE(phase1_pass)

    if (!isTRUE(phase1_pass)) {
      state$stopping$status <- "completed"
      state$stopping$reached <- TRUE
      state$stopping$phase <- "concluded_after_phase1"
      state$decision <- list(
        recommendation = "accept_null",
        reason = "phase1_best_arm_test_failed",
        selected_arm = best_arm,
        mu0 = state$params$mu0
      )

      phase_result <- "phase1_test_failed"
      messages <- c(messages, sprintf("Phase 1 ended. Best arm '%s' failed phase-1 test; accept null.", best_arm))
      return(list(
        state = state,
        continue_sampling = FALSE,
        active_arms = character(0),
        phase = "concluded_after_phase1",
        rule_events = rule_events,
        phase_result = phase_result,
        messages = messages
      ))
    }

    state$stopping$phase <- "phase2"
    state$stopping$phase2 <- list(
      rounds = 0L,
      arm = best_arm,
      stopping_reached = FALSE,
      test_passed = NA,
      history = state$history[0, , drop = FALSE],
      stats = list(n = 0L, sum = 0, sum_sq = 0, mean = NA_real_, var = NA_real_)
    )

    phase_result <- "phase1_test_passed"
    messages <- c(messages, sprintf("Phase 1 ended. Best arm '%s' passed phase-1 test; proceed to phase 2 with a pilot of %d observations from it.", best_arm, as.integer(state$params$m0)))
    return(list(
      state = state,
      continue_sampling = TRUE,
      active_arms = best_arm,
      phase = "phase2",
      rule_events = rule_events,
      phase_result = phase_result,
      messages = messages
    ))
  }

  if (identical(phase, "phase2")) {
    best_arm <- state$stopping$phase2$arm
    if (is.null(best_arm) || !nzchar(best_arm)) {
      stop("state$stopping$phase2$arm is missing")
    }

    if (!is.null(new_batch) && !all(new_batch$arm == best_arm)) {
      stop(sprintf("In phase 2, new_batch must contain only the selected arm '%s'", best_arm))
    }

    phase2_history <- state$stopping$phase2$history
    if (is.null(phase2_history)) {
      phase2_history <- state$history[0, , drop = FALSE]
    }

    if (!is.null(new_batch)) {
      phase2_history <- rbind(phase2_history, new_batch)
    }
    phase2_stats <- compute_sample_stats(phase2_history$outcome)

    phase2_round <- as.integer(state$stopping$phase2$rounds %||% 0L) + 1L
    state$stopping$phase2$rounds <- phase2_round
    state$stopping$phase2$history <- phase2_history
    state$stopping$phase2$stats <- phase2_stats

    phase2_reached <- phase2_done(state)

    if (!isTRUE(phase2_reached)) {
      n_left_pilot <- state$params$m0 - phase2_stats$n
      messages <- c(messages, if (n_left_pilot > 0) {
        sprintf("Continue phase 2 pilot: sample at least %d more from arm '%s'.", as.integer(n_left_pilot), best_arm)
      } else {
        sprintf("Continue phase 2: sample arm '%s'.", best_arm)
      })
      return(list(
        state = state,
        continue_sampling = TRUE,
        active_arms = best_arm,
        phase = "phase2",
        rule_events = rule_events,
        phase_result = NA_character_,
        messages = messages
      ))
    }

    rule_events <- c(rule_events, sprintf("phase2_stop_met:%s", best_arm))
    state$stopping$phase2$stopping_reached <- TRUE

    final_pass <- phase2_reject_null(state, best_arm)

    state$stopping$phase2$test_passed <- isTRUE(final_pass)
    state$stopping$status <- "completed"
    state$stopping$reached <- TRUE
    state$stopping$phase <- "completed"
    state$decision <- list(
      recommendation = if (isTRUE(final_pass)) "reject_null" else "accept_null",
      reason = if (isTRUE(final_pass)) "phase2_superiority_test_passed" else "phase2_superiority_test_failed",
      selected_arm = best_arm,
      mu0 = state$params$mu0
    )

    phase_result <- if (isTRUE(final_pass)) "phase2_test_passed" else "phase2_test_failed"
    messages <- c(messages, sprintf("Phase 2 ended for arm '%s'. Final test result: %s.", best_arm, phase_result))
    return(list(
      state = state,
      continue_sampling = FALSE,
      active_arms = character(0),
      phase = "completed",
      rule_events = rule_events,
      phase_result = phase_result,
      messages = messages
    ))
  }

  stop(sprintf("Unsupported workflow phase '%s'", phase))
}
