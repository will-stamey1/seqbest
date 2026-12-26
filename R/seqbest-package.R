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
#' @section Difference from the paper:
#' The design constants h1, h2, d1 and d2 minimize the expected total sample
#' size, subject to the type I error and power constraints. In Eq. 10 of the
#' paper, each arm's phase 2 cost is weighted by its probability of being
#' selected, estimated from the pilot data. This package gives every arm the
#' same weight, 1/K, where K is the number of arms. Pilot means are noisy, so
#' estimated weights can make the design change a lot from one pilot to the
#' next; equal weights keep it stable. The design then depends only on K,
#' psi1 / psi2, alpha and beta. The error constraints are the same as in the
#' paper. The observed variances still set the sample sizes, through the
#' stopping rules.
#'
#' @keywords internal
"_PACKAGE"
