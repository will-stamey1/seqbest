#' Make a treatment decision from the current state
#'
#' @param state The current experiment state.
#' @return A decision object.
make_decision <- function(state) {
  if (!inherits(state, "seqbest_state")) {
    stop("state must inherit from 'seqbest_state'")
  }

  list(
    recommendation = "pending",
    state = state
  )
}

#' Summarize the current experiment state
#'
#' @param state The current experiment state.
#' @return A list with summary information.
summarize_state <- function(state) {
  if (!inherits(state, "seqbest_state")) {
    stop("state must inherit from 'seqbest_state'")
  }

  summary(state)
}
