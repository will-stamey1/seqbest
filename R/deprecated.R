#' Function names used in the paper
#'
#' The example in Online Appendix D.2 of Stamey et al. (2026) uses the names
#' `initialize_experiment()` and `update_and_check()`. Those functions are now
#' called [seqbest_start()] and [seqbest_add()]. The old names still work, so
#' that the paper's code runs, but they give a warning. Please use the new names
#' in new code.
#'
#' The state no longer has the `arms` field that the paper mentions. Use
#' `summary(state)` for the numbers for each arm, `state$data` for the
#' observations, and `state$params` for h1, h2, d1 and d2.
#'
#' @param ... Arguments passed on to [seqbest_start()].
#' @param state A seqbest_state object.
#' @param new_batch A batch of new observations; see [seqbest_add()].
#' @return `initialize_experiment()` returns the same seqbest_state object as
#'   [seqbest_start()]. `update_and_check()` returns a list with `state` (the
#'   updated seqbest_state object), `continue_sampling` (TRUE until there is a
#'   decision), `active_arms` (the arms to sample next) and `messages`.
#' @name seqbest-deprecated
#' @keywords internal
#' @md
NULL

#' @rdname seqbest-deprecated
#' @export
initialize_experiment <- function(...) {
  .Deprecated("seqbest_start")
  seqbest_start(...)
}

#' @rdname seqbest-deprecated
#' @export
update_and_check <- function(state, new_batch = NULL) {
  .Deprecated("seqbest_add")
  state <- seqbest_add(state, new_batch)
  list(
    state = state,
    continue_sampling = length(next_arms(state)) > 0L,
    active_arms = next_arms(state),
    messages = state$message
  )
}
