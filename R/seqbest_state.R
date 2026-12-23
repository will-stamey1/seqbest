#' Helper for null-coalescing
#'
#' @keywords internal
"%||%" <- function(x, y) {
  if (is.null(x)) y else x
}

#' Create a new seqbest state object
#'
#' @param arms A named list of per-arm summaries.
#' @param history A data frame recording all observed outcomes.
#' @param params A list with solver parameters.
#' @param stopping A list describing the stopping status.
#' @param decision The current decision output.
#' @param fit_quality A list describing how well the solver met alpha/beta targets.
#' @return An object of class "seqbest_state".
new_seqbest_state <- function(arms = NULL, history = NULL, params = NULL,
                              stopping = NULL, decision = NULL, fit_quality = NULL) {
  if (is.null(arms)) {
    arms <- list()
  }

  if (is.null(history)) {
    history <- data.frame(
      batch_id = integer(),
      arm = character(),
      outcome = numeric(),
      stringsAsFactors = FALSE
    )
  }

  if (is.null(params)) {
    params <- list(
      h1 = NA_real_,
      h2 = NA_real_,
      d1 = NA_real_,
      d2 = NA_real_,
      alpha = 0.05,
      beta = 0.2,
      psi1 = 0,
      psi2 = 0.1,
      mu0 = 0
    )
  }

  if (is.null(stopping)) {
    stopping <- list(status = "not_started", reached = FALSE)
  }

  structure(
    list(
      arms = arms,
      history = history,
      params = params,
      stopping = stopping,
      decision = decision,
      fit_quality = fit_quality
    ),
    class = "seqbest_state"
  )
}

#' Start a sequential best-treatment experiment
#'
#' @param initial_data Optional initial batch of data.
#' @param alpha Type I error target used by the solver and decision rule.
#' @param beta Type II error target used by the solver and decision rule.
#' @param psi1 First effect-size margin used by the solver and decision rule.
#' @param psi2 Second effect-size margin used by the solver and decision rule.
#' @param mu0 Baseline mean that treatment arms are compared against.
#' @param n0 Phase-I pilot size per arm. initial_data must contain at least
#'   n0 observations for every arm; the first n0 of each arm form the pilot
#'   (paper default 30; use more for clearly non-normal outcomes).
#' @param m0 Phase-II pilot size: the selected arm gets at least m0 new
#'   observations in phase 2 before its stopping rule is checked (paper
#'   default 30; use more for clearly non-normal outcomes).
#' @param fit_solver_params Logical; if TRUE and initial_data is supplied,
#'   estimate h1, h2, d1, and d2 using fit_h_d and store them in state$params.
#' @return A seqbest_state object. When the solver is fit, state$fit_quality
#'   reports the achieved alpha/beta and their gaps from the requested targets.
seqbest_start <- function(initial_data = NULL,
                          alpha = 0.05,
                          beta = 0.2,
                          psi1 = 0,
                          psi2 = 0.1,
                          mu0 = 0,
                          n0 = 30L,
                          m0 = 30L,
                          fit_solver_params = TRUE) {
  for (nm in c("alpha", "beta", "psi1", "psi2", "mu0")) {
    val <- get(nm)
    if (!is.numeric(val) || length(val) != 1L || is.na(val)) {
      stop(sprintf("%s must be a single non-missing numeric value", nm))
    }
  }

  if (alpha <= 0 || alpha >= 1) {
    stop("alpha must be in (0, 1)")
  }

  if (beta <= 0 || beta >= 1) {
    stop("beta must be in (0, 1)")
  }

  if (psi1 < 0 || psi2 <= psi1) {
    stop("psi1 and psi2 must satisfy 0 <= psi1 < psi2")
  }

  for (nm in c("n0", "m0")) {
    val <- get(nm)
    if (!is.numeric(val) || length(val) != 1L || is.na(val) || val < 2) {
      stop(sprintf("%s must be a single number >= 2", nm))
    }
  }

  # Every arm needs a full pilot of n0 observations.
  if (!is.null(initial_data)) {
    arm_counts <- table(initial_data$arm)
    too_small <- arm_counts[arm_counts < n0]
    if (length(too_small)) {
      stop(sprintf(
        "initial_data needs at least n0 = %d observations per arm; too few for: %s",
        as.integer(n0),
        paste(sprintf("%s (%d)", names(too_small), as.integer(too_small)), collapse = ", ")
      ))
    }
  }

  h1 <- NA_real_
  h2 <- NA_real_
  d1 <- NA_real_
  d2 <- NA_real_
  fit_quality <- NULL

  if (!is.logical(fit_solver_params) || length(fit_solver_params) != 1L || is.na(fit_solver_params)) {
    stop("fit_solver_params must be a single TRUE/FALSE value")
  }

  if (isTRUE(fit_solver_params) && !is.null(initial_data)) {
    solver_fit <- fit_h_d(
      data = initial_data,
      psi1 = psi1,
      psi2 = psi2,
      alpha = alpha,
      beta = beta
    )

    h1 <- as.numeric(solver_fit$h1)
    h2 <- as.numeric(solver_fit$h2)
    d1 <- as.numeric(solver_fit$d1)
    d2 <- as.numeric(solver_fit$d2)

    achieved_alpha <- as.numeric(solver_fit$alphaback)
    achieved_beta <- as.numeric(solver_fit$betaback)

    fit_quality <- list(
      requested_alpha = as.numeric(alpha),
      achieved_alpha = achieved_alpha,
      alpha_gap = achieved_alpha - as.numeric(alpha),
      abs_alpha_gap = abs(achieved_alpha - as.numeric(alpha)),
      requested_beta = as.numeric(beta),
      achieved_beta = achieved_beta,
      beta_gap = achieved_beta - as.numeric(beta),
      abs_beta_gap = abs(achieved_beta - as.numeric(beta)),
      solve_loss = as.numeric(solver_fit$solve_loss),
      converged = identical(as.numeric(solver_fit$error), 0),
      error_message = as.character(solver_fit$error_message %||% "")
    )
  }

  state <- new_seqbest_state(
    params = list(
      h1 = h1,
      h2 = h2,
      d1 = d1,
      d2 = d2,
      alpha = as.numeric(alpha),
      beta = as.numeric(beta),
      psi1 = as.numeric(psi1),
      psi2 = as.numeric(psi2),
      mu0 = as.numeric(mu0),
      n0 = as.integer(n0),
      m0 = as.integer(m0)
    ),
    fit_quality = fit_quality
  )

  if (!is.null(initial_data)) {
    state <- update_state(state, initial_data)
  }

  state
}

#' Update a seqbest state with a new batch of observations
#'
#' @param state A seqbest_state object.
#' @param batch A data frame or list containing arm and outcome data.
#' @return An updated seqbest_state object.
update_state <- function(state, batch) {
  if (!inherits(state, "seqbest_state")) {
    stop("state must inherit from 'seqbest_state'")
  }

  if (is.list(batch) && !is.data.frame(batch)) {
    batch <- data.frame(
      batch_id = batch$batch_id %||% 1,
      arm = batch$arm,
      outcome = batch$outcome,
      stringsAsFactors = FALSE
    )
  }

  if (!is.data.frame(batch)) {
    stop("batch must be a data frame or list")
  }

  if (!all(c("arm", "outcome") %in% names(batch))) {
    stop("batch must contain 'arm' and 'outcome' columns")
  }

  if (!"batch_id" %in% names(batch)) {
    batch$batch_id <- max(c(0, state$history$batch_id)) + seq_len(nrow(batch))
  }

  for (arm_name in unique(batch$arm)) {
    arm_rows <- batch[batch$arm == arm_name, , drop = FALSE]
    outcomes <- as.numeric(arm_rows$outcome)

    if (!arm_name %in% names(state$arms)) {
      state$arms[[arm_name]] <- list(
        outcomes = numeric(0),
        n = 0L,
        sum = 0,
        sum_sq = 0,
        mean = NA_real_,
        var = NA_real_
      )
    }

    arm_state <- state$arms[[arm_name]]
    arm_state$outcomes <- c(arm_state$outcomes, outcomes)
    arm_state$n <- length(arm_state$outcomes)
    arm_state$sum <- sum(arm_state$outcomes)
    arm_state$sum_sq <- sum(arm_state$outcomes^2)

    if (arm_state$n > 1) {
      arm_state$mean <- arm_state$sum / arm_state$n
      arm_state$var <- (arm_state$sum_sq - (arm_state$sum^2 / arm_state$n)) / (arm_state$n - 1)
    } else {
      arm_state$mean <- arm_state$sum
      arm_state$var <- NA_real_
    }

    state$arms[[arm_name]] <- arm_state
  }

  state$history <- rbind(state$history, batch)
  state$stopping$status <- "updated"
  state$stopping$reached <- FALSE

  state
}

#' Summarize a seqbest state
#'
#' @param object A seqbest_state object.
#' @param ... Additional arguments.
#' @return A list with summary information.
summary.seqbest_state <- function(object, ...) {
  list(
    n_batches = length(unique(object$history$batch_id)),
    n_observations = nrow(object$history),
    arms = lapply(object$arms, function(x) x[c("n", "mean", "var")]),
    params = object$params,
    stopping = object$stopping,
    decision = object$decision
  )
}

#' Print a summary of a seqbest state
#'
#' @param x A seqbest_state object.
#' @param ... Additional arguments.
#' @export
print.seqbest_state <- function(x, ...) {
  s <- summary(x)
  cat("seqbest_state\n")
  cat("- batches:", s$n_batches, "\n")
  cat("- observations:", s$n_observations, "\n")
  cat("- stopping:", s$stopping$status, "\n")
  invisible(x)
}
