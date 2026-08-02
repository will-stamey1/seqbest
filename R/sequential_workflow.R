#' Initialize a sequential experiment state
#'
#' @param initial_data Optional initial data for the study.
#' @return A seqbest_state object.
initialize_experiment <- function(initial_data = NULL) {
  initialize_state(initial_data)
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
