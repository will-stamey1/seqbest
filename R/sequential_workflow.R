#' Initialize a sequential experiment state
#'
#' @param initial_data Optional initial data for the study.
#' @param alpha Type I error target used by the solver and decision rule.
#' @param beta Type II error target used by the solver and decision rule.
#' @param psi1 First effect-size margin used by the solver and decision rule.
#' @param psi2 Second effect-size margin used by the solver and decision rule.
#' @param mu0 Baseline mean that treatment arms are compared against.
#' @param fit_solver_params Logical; if TRUE and initial_data is supplied,
#'   estimate h1, h2, d1, and d2 using fit_h_d and store them in state$params.
#' @return A seqbest_state object. When the solver is fit, state$fit_quality
#'   reports the achieved alpha/beta and their gaps from the requested targets.
initialize_experiment <- function(initial_data = NULL,
                                  alpha = 0.05,
                                  beta = 0.2,
                                  psi1 = 0,
                                  psi2 = 0.1,
                                  mu0 = 0,
                                  fit_solver_params = TRUE) {
  if (!exists("initialize_state", mode = "function")) {
    stop("initialize_state is not available; source R/seqbest_state.R or load the seqbest package before initialize_experiment")
  }

  initialize_state(
    initial_data = initial_data,
    alpha = alpha,
    beta = beta,
    psi1 = psi1,
    psi2 = psi2,
    mu0 = mu0,
    fit_solver_params = fit_solver_params
  )
}

#' Placeholder arm-level stopping rule for phase 1
#'
#' Replace this with the actual phase-1 stopping condition for each arm.
#'
#' @param state Current seqbest_state object.
#' @param arm Arm name currently being evaluated.
#' @param round Current phase-1 round number.
#' @return TRUE if this arm should stop in phase 1, FALSE otherwise.
phase1_arm_stopping_placeholder <- function(state, arm, round) {
  # Pull current arm-level sufficient statistics.
  arm_state <- state$arms[[arm]]
  if (is.null(arm_state)) {
    stop(sprintf("Unknown arm '%s'", arm))
  }

  Ni <- as.numeric(arm_state$n %||% 0)
  if (Ni <= 0) {
    return(FALSE)
  }

  s2_i <- as.numeric(arm_state$var)
  if (is.na(s2_i)) {
    return(FALSE)
  }

  h1 <- state$params$h1 %||% state$params$h
  d1 <- state$params$d1 %||% state$params$d
  psi2 <- state$params$psi2

  if (is.null(h1) || is.null(d1) || is.null(psi2)) {
    stop("state$params must contain h1, d1, and psi2 for the phase-1 stopping rule")
  }

  h1 <- as.numeric(h1)
  d1 <- as.numeric(d1)
  psi2 <- as.numeric(psi2)

  if (!is.finite(h1) || !is.finite(d1) || !is.finite(psi2) || psi2 == 0) {
    stop("h1, d1, and psi2 must be finite, and psi2 must be non-zero")
  }

  # Phase-1 arm stopping boundary: Ni >= (d1^2 h1^2 / psi2^2) * (s_i^2 + 1/Ni)
  rhs <- ((d1^2 * h1^2) / (psi2^2)) * (s2_i + 1 / Ni)
  Ni >= rhs
}

#' Placeholder selection test after phase 1
#'
#' Replace this with the actual test applied to the arm with the largest
#' sample mean after all phase-1 arm stopping rules are met.
#'
#' @param state Current seqbest_state object.
#' @param best_arm Arm with the largest sample mean at phase-1 completion.
#' @return TRUE to proceed to phase 2, FALSE to accept the null and stop.
phase1_best_arm_test_placeholder <- function(state, best_arm) {
  # Evaluate phase-1 gate on the selected arm only.
  arm_state <- state$arms[[best_arm]]
  if (is.null(arm_state)) {
    stop(sprintf("Unknown arm '%s'", best_arm))
  }

  mean_i <- as.numeric(arm_state$mean)
  if (is.na(mean_i)) {
    return(FALSE)
  }

  mu0 <- state$params$mu0
  psi2 <- state$params$psi2
  d1 <- state$params$d1 %||% state$params$d

  if (is.null(mu0) || is.null(psi2) || is.null(d1)) {
    stop("state$params must contain mu0, psi2, and d1 for the phase-1 best-arm test")
  }

  mu0 <- as.numeric(mu0)
  psi2 <- as.numeric(psi2)
  d1 <- as.numeric(d1)

  if (!is.finite(mu0) || !is.finite(psi2) || !is.finite(d1) || d1 == 0) {
    stop("mu0, psi2, and d1 must be finite, and d1 must be non-zero")
  }

  # Proceed to phase 2 only if mean_i >= mu0 + psi2 / d1.
  mean_i >= (mu0 + psi2 / d1)
}

#' Placeholder stopping rule for phase 2
#'
#' Replace this with the actual phase-2 stopping condition for the selected arm.
#'
#' @param state Current seqbest_state object.
#' @param best_arm Arm sampled in phase 2.
#' @param round Current phase-2 round number.
#' @return TRUE if phase 2 should stop, FALSE otherwise.
phase2_stopping_placeholder <- function(state, best_arm, round) {
  phase2_stats <- state$stopping$phase2$stats
  if (is.null(phase2_stats)) {
    stop("state$stopping$phase2$stats is missing")
  }

  N2 <- as.numeric(phase2_stats$n %||% 0)
  if (N2 <= 0) {
    return(FALSE)
  }

  s2_2 <- as.numeric(phase2_stats$var)
  if (is.na(s2_2)) {
    return(FALSE)
  }

  h2 <- state$params$h2 %||% state$params$h
  d2 <- state$params$d2 %||% state$params$d
  psi2 <- state$params$psi2

  if (is.null(h2) || is.null(d2) || is.null(psi2)) {
    stop("state$params must contain h2, d2, and psi2 for the phase-2 stopping rule")
  }

  h2 <- as.numeric(h2)
  d2 <- as.numeric(d2)
  psi2 <- as.numeric(psi2)

  if (!is.finite(h2) || !is.finite(d2) || !is.finite(psi2) || psi2 == 0) {
    stop("h2, d2, and psi2 must be finite, and psi2 must be non-zero")
  }

  # Phase-2 arm stopping boundary: N2 >= (d2^2 h2^2 / psi2^2) * (s2_2 + 1/N2)
  rhs <- ((d2^2 * h2^2) / (psi2^2)) * (s2_2 + 1 / N2)
  N2 >= rhs
}

#' Placeholder superiority test after phase 2
#'
#' Replace this with the final superiority test against the baseline mu0.
#'
#' @param state Current seqbest_state object.
#' @param best_arm Arm sampled in phase 2.
#' @param mu0 Baseline mean to compare against.
#' @return TRUE if best_arm is declared superior to baseline, FALSE otherwise.
phase2_superiority_test_placeholder <- function(state, best_arm, mu0) {
  phase2_stats <- state$stopping$phase2$stats
  if (is.null(phase2_stats)) {
    stop("state$stopping$phase2$stats is missing")
  }

  mean_2 <- as.numeric(phase2_stats$mean)
  if (is.na(mean_2)) {
    return(FALSE)
  }

  psi2 <- state$params$psi2
  d2 <- state$params$d2 %||% state$params$d

  if (is.null(mu0) || is.null(psi2) || is.null(d2)) {
    stop("mu0, psi2, and d2 are required for the phase-2 superiority test")
  }

  mu0 <- as.numeric(mu0)
  psi2 <- as.numeric(psi2)
  d2 <- as.numeric(d2)

  if (!is.finite(mu0) || !is.finite(psi2) || !is.finite(d2) || d2 == 0) {
    stop("mu0, psi2, and d2 must be finite, and d2 must be non-zero")
  }

  # Same gate form as phase 1, but with d2 and phase-2-only mean.
  mean_2 >= (mu0 + psi2 / d2)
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

#' Default phase-1 sampler
#'
#' Draws one sample from each active arm by reusing the latest observed outcome.
#' This is a deterministic placeholder so the workflow can run end-to-end.
#' Replace with trial-specific sampling logic.
#'
#' @param state Current seqbest_state object.
#' @param active_arms Character vector of arms still active in phase 1.
#' @param round Current phase-1 round number.
#' @return Data frame with columns arm and outcome.
default_phase1_sampler <- function(state, active_arms, round) {
  if (!length(active_arms)) {
    return(data.frame(arm = character(), outcome = numeric(), stringsAsFactors = FALSE))
  }

  # Placeholder behavior: recycle each active arm's latest outcome.
  outcomes <- vapply(active_arms, function(arm_name) {
    arm_state <- state$arms[[arm_name]]
    if (is.null(arm_state) || !length(arm_state$outcomes)) {
      return(0)
    }
    utils::tail(arm_state$outcomes, 1)
  }, numeric(1))

  data.frame(
    arm = active_arms,
    outcome = as.numeric(outcomes),
    stringsAsFactors = FALSE
  )
}

#' Default phase-2 sampler
#'
#' Draws one sample from the selected best arm by reusing the latest observed
#' outcome. This is a deterministic placeholder so the workflow can run
#' end-to-end. Replace with trial-specific sampling logic.
#'
#' @param state Current seqbest_state object.
#' @param best_arm Selected arm for phase 2.
#' @param round Current phase-2 round number.
#' @return Data frame with columns arm and outcome.
default_phase2_sampler <- function(state, best_arm, round) {
  # Placeholder behavior: recycle latest outcome from the selected arm.
  arm_state <- state$arms[[best_arm]]
  outcome <- if (is.null(arm_state) || !length(arm_state$outcomes)) {
    0
  } else {
    utils::tail(arm_state$outcomes, 1)
  }

  data.frame(
    arm = best_arm,
    outcome = as.numeric(outcome),
    stringsAsFactors = FALSE
  )
}

#' Run the two-phase sequential treatment-selection workflow
#'
#' Phase 1 repeatedly samples active arms until all arm-level stopping rules are
#' met. It then tests the arm with the largest sample mean. If that test fails,
#' the procedure concludes by accepting the null. If it passes, phase 2 samples
#' only the selected arm until a second stopping rule is met, then runs a final
#' superiority test against baseline mu0.
#'
#' @param state A seqbest_state object.
#' @param phase1_sampler Function(state, active_arms, round) -> data frame/list.
#' @param phase1_arm_stopping_rule Function(state, arm, round) -> scalar logical.
#' @param phase1_best_arm_test Function(state, best_arm) -> scalar logical.
#' @param phase2_sampler Function(state, best_arm, round) -> data frame/list.
#' @param phase2_stopping_rule Function(state, best_arm, round) -> scalar logical.
#' @param phase2_superiority_test Function(state, best_arm, mu0) -> scalar logical.
#' @param max_phase1_rounds Safety cap on phase-1 rounds.
#' @param max_phase2_rounds Safety cap on phase-2 rounds.
#' @return Updated seqbest_state object with stopping and decision details.
run_two_phase_workflow <- function(
    state,
    phase1_sampler = default_phase1_sampler,
    phase1_arm_stopping_rule = phase1_arm_stopping_placeholder,
    phase1_best_arm_test = phase1_best_arm_test_placeholder,
    phase2_sampler = default_phase2_sampler,
    phase2_stopping_rule = phase2_stopping_placeholder,
    phase2_superiority_test = phase2_superiority_test_placeholder,
    max_phase1_rounds = 1000L,
    max_phase2_rounds = 1000L) {
  if (!inherits(state, "seqbest_state")) {
    stop("state must inherit from 'seqbest_state'")
  }

  if (!length(state$arms)) {
    stop("state$arms is empty; provide initial_data before running the workflow")
  }

  arm_names <- names(state$arms)
  # Each arm is sampled until its own phase-1 rule turns TRUE.
  arm_stopped <- stats::setNames(rep(FALSE, length(arm_names)), arm_names)
  phase1_round <- 0L

  # High-level workflow status tracked in-state for auditability.
  state$stopping <- list(
    status = "running",
    reached = FALSE,
    phase = "phase1",
    phase1 = list(),
    phase2 = list()
  )

  while (!all(arm_stopped)) {
    phase1_round <- phase1_round + 1L
    if (phase1_round > as.integer(max_phase1_rounds)) {
      stop("phase 1 exceeded max_phase1_rounds before all arms stopped")
    }

    # Sample only the phase-1 active arms this round.
    active_arms <- names(arm_stopped)[!arm_stopped]
    batch <- phase1_sampler(state = state, active_arms = active_arms, round = phase1_round)
    state <- update_state(state, batch)

    for (arm in active_arms) {
      # Arm exits phase 1 once its stopping rule is satisfied.
      stop_now <- phase1_arm_stopping_rule(state = state, arm = arm, round = phase1_round)
      if (!is.logical(stop_now) || length(stop_now) != 1L || is.na(stop_now)) {
        stop("phase1_arm_stopping_rule must return a single TRUE/FALSE value")
      }
      arm_stopped[arm] <- isTRUE(stop_now)
    }
  }

  # Select best arm by current sample mean at phase-1 completion.
  means <- vapply(arm_names, function(arm) state$arms[[arm]]$mean %||% NA_real_, numeric(1))
  if (all(is.na(means))) {
    stop("cannot select best arm because all sample means are NA")
  }
  best_arm <- arm_names[which.max(means)]

  phase1_pass <- phase1_best_arm_test(state = state, best_arm = best_arm)
  if (!is.logical(phase1_pass) || length(phase1_pass) != 1L || is.na(phase1_pass)) {
    stop("phase1_best_arm_test must return a single TRUE/FALSE value")
  }

  state$stopping$phase1 <- list(
    rounds = phase1_round,
    arm_stopped = arm_stopped,
    best_arm = best_arm,
    test_passed = isTRUE(phase1_pass)
  )

  if (!isTRUE(phase1_pass)) {
    # Early conclusion: phase-1 gate failed.
    state$stopping$status <- "completed"
    state$stopping$reached <- TRUE
    state$stopping$phase <- "concluded_after_phase1"
    state$decision <- list(
      recommendation = "accept_null",
      reason = "phase1_best_arm_test_failed",
      selected_arm = best_arm,
      mu0 = state$params$mu0
    )
    return(state)
  }

  state$stopping$phase <- "phase2"
  phase2_round <- 0L
  phase2_reached <- FALSE
  # Store phase-2 data separately from phase-1 observations.
  phase2_history <- state$history[0, , drop = FALSE]

  state$stopping$phase2 <- list(
    rounds = 0L,
    arm = best_arm,
    stopping_reached = FALSE,
    test_passed = NA,
    history = phase2_history,
    stats = list(n = 0L, sum = 0, sum_sq = 0, mean = NA_real_, var = NA_real_)
  )

  while (!phase2_reached) {
    phase2_round <- phase2_round + 1L
    if (phase2_round > as.integer(max_phase2_rounds)) {
      stop("phase 2 exceeded max_phase2_rounds before stopping rule was met")
    }

    # Track newly appended rows to maintain phase-2-only history.
    n_before <- nrow(state$history)
    batch <- phase2_sampler(state = state, best_arm = best_arm, round = phase2_round)
    state <- update_state(state, batch)

    if (nrow(state$history) > n_before) {
      new_rows <- state$history[(n_before + 1L):nrow(state$history), , drop = FALSE]
      phase2_history <- rbind(phase2_history, new_rows)
    }

    phase2_arm_rows <- phase2_history[phase2_history$arm == best_arm, , drop = FALSE]
    # Refresh phase-2-only sufficient statistics each round.
    phase2_stats <- compute_sample_stats(phase2_arm_rows$outcome)

    state$stopping$phase2$rounds <- phase2_round
    state$stopping$phase2$history <- phase2_history
    state$stopping$phase2$stats <- phase2_stats

    # Evaluate the user-specified phase-2 stopping rule.
    phase2_reached <- phase2_stopping_rule(state = state, best_arm = best_arm, round = phase2_round)
    if (!is.logical(phase2_reached) || length(phase2_reached) != 1L || is.na(phase2_reached)) {
      stop("phase2_stopping_rule must return a single TRUE/FALSE value")
    }
    phase2_reached <- isTRUE(phase2_reached)
  }

  # Final superiority test against baseline after phase-2 stopping.
  final_pass <- phase2_superiority_test(
    state = state,
    best_arm = best_arm,
    mu0 = state$params$mu0
  )
  if (!is.logical(final_pass) || length(final_pass) != 1L || is.na(final_pass)) {
    stop("phase2_superiority_test must return a single TRUE/FALSE value")
  }

  # Persist terminal phase-2 status and final decision.
  state$stopping$phase2$stopping_reached <- TRUE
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

  state
}

#' Process one user-supplied batch in the two-phase workflow
#'
#' This function is intended for manual operation: user provides one new batch,
#' then receives an updated state plus guidance on whether sampling should
#' continue, which arms remain active, and whether a phase-end test occurred.
#'
#' @param state A seqbest_state object.
#' @param new_batch A data frame/list with at least arm and outcome columns.
#' @param phase1_arm_stopping_rule Function(state, arm, round) -> scalar logical.
#' @param phase1_best_arm_test Function(state, best_arm) -> scalar logical.
#' @param phase2_stopping_rule Function(state, best_arm, round) -> scalar logical.
#' @param phase2_superiority_test Function(state, best_arm, mu0) -> scalar logical.
#' @return A list with updated state, continue_sampling flag, active arms,
#'   phase label, and human-readable messages.
update_and_check <- function(
    state,
    new_batch,
    phase1_arm_stopping_rule = phase1_arm_stopping_placeholder,
    phase1_best_arm_test = phase1_best_arm_test_placeholder,
    phase2_stopping_rule = phase2_stopping_placeholder,
    phase2_superiority_test = phase2_superiority_test_placeholder) {
  if (!inherits(state, "seqbest_state")) {
    stop("state must inherit from 'seqbest_state'")
  }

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
  state <- update_state(state, new_batch)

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
      stop_now <- phase1_arm_stopping_rule(state = state, arm = arm, round = phase1_round)
      if (!is.logical(stop_now) || length(stop_now) != 1L || is.na(stop_now)) {
        stop("phase1_arm_stopping_rule must return a single TRUE/FALSE value")
      }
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

    means <- vapply(arm_names, function(arm) state$arms[[arm]]$mean %||% NA_real_, numeric(1))
    if (all(is.na(means))) {
      stop("cannot select best arm because all sample means are NA")
    }

    best_arm <- arm_names[which.max(means)]
    phase1_pass <- phase1_best_arm_test(state = state, best_arm = best_arm)
    if (!is.logical(phase1_pass) || length(phase1_pass) != 1L || is.na(phase1_pass)) {
      stop("phase1_best_arm_test must return a single TRUE/FALSE value")
    }

    state$stopping$phase1$best_arm <- best_arm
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
    messages <- c(messages, sprintf("Phase 1 ended. Best arm '%s' passed phase-1 test; proceed to phase 2.", best_arm))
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

    if (!all(new_batch$arm == best_arm)) {
      stop(sprintf("In phase 2, new_batch must contain only the selected arm '%s'", best_arm))
    }

    phase2_history <- state$stopping$phase2$history
    if (is.null(phase2_history)) {
      phase2_history <- state$history[0, , drop = FALSE]
    }

    phase2_history <- rbind(phase2_history, new_batch)
    phase2_stats <- compute_sample_stats(phase2_history$outcome)

    phase2_round <- as.integer(state$stopping$phase2$rounds %||% 0L) + 1L
    state$stopping$phase2$rounds <- phase2_round
    state$stopping$phase2$history <- phase2_history
    state$stopping$phase2$stats <- phase2_stats

    phase2_reached <- phase2_stopping_rule(state = state, best_arm = best_arm, round = phase2_round)
    if (!is.logical(phase2_reached) || length(phase2_reached) != 1L || is.na(phase2_reached)) {
      stop("phase2_stopping_rule must return a single TRUE/FALSE value")
    }

    if (!isTRUE(phase2_reached)) {
      messages <- c(messages, sprintf("Continue phase 2: sample arm '%s'.", best_arm))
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

    final_pass <- phase2_superiority_test(
      state = state,
      best_arm = best_arm,
      mu0 = state$params$mu0
    )
    if (!is.logical(final_pass) || length(final_pass) != 1L || is.na(final_pass)) {
      stop("phase2_superiority_test must return a single TRUE/FALSE value")
    }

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

#' Submit a new batch of samples
#'
#' @param state The current experiment state.
#' @param new_batch A new batch of observations to add to the study.
#' @return An updated seqbest_state object.
submit_batch <- function(state, new_batch) {
  update_state(state, new_batch)
}

#' Check whether the stopping rule is satisfied
#'
#' @param state The current experiment state.
#' @return An updated seqbest_state object.
check_stopping_rule <- function(state) {
  check_stopping(state)
}
