#' seqbest: fast selection of the best of several treatments
#'
#' Implements the two-phase sequential procedure of Stamey et al. (2026),
#' "Fast Selection from Multiple Treatments: A Sequential Method for
#' Principled Digital Experimentation". Phase 1 samples every arm until its
#' stopping rule is met and selects the best arm; phase 2 samples the
#' selected arm and tests it against the standard mu0.
#'
#' The main functions are seqbest_start(), seqbest_add(), next_arms() and
#' seqbest_run(). simulate_seqbest_trial() and simulate_error_rates() check
#' the procedure's error rates by simulation.
#'
#' @keywords internal
"_PACKAGE"
