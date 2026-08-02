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
#' @return An object of class "seqbest_state".
new_seqbest_state <- function(arms = NULL, history = NULL, params = NULL,
                              stopping = NULL, decision = NULL) {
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
    params <- list(h = NA_real_, d = NA_real_)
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
      decision = decision
    ),
    class = "seqbest_state"
  )
}

#' Initialize a new sequential experiment state
#'
#' @param initial_data Optional initial batch of data.
#' @return A seqbest_state object.
initialize_state <- function(initial_data = NULL) {
  state <- new_seqbest_state()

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

#' Check whether the stopping rule is satisfied
#'
#' @param state A seqbest_state object.
#' @param ... Additional arguments for future stopping-rule logic.
#' @return An updated seqbest_state object.
check_stopping <- function(state, ...) {
  if (!inherits(state, "seqbest_state")) {
    stop("state must inherit from 'seqbest_state'")
  }

  state$stopping$status <- "not_reached"
  state$stopping$reached <- FALSE

  state
}

#' Make a treatment decision from the current state
#'
#' @param state A seqbest_state object.
#' @return A list describing the decision.
make_decision <- function(state) {
  if (!inherits(state, "seqbest_state")) {
    stop("state must inherit from 'seqbest_state'")
  }

  list(
    recommendation = "pending",
    params = state$params,
    arm_summaries = lapply(state$arms, function(x) x[c("n", "mean", "var")])
  )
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
